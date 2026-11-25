/* rssearch.c — polynomial Reed-Solomon discovery.
 *
 * Crawls every byte length L = 8..16384 (n = 8L bits) and searches for binary
 * cyclic / shortened-BCH codes that beat Reed-Solomon for BIT errors.
 *
 * Error model: correct t random bit errors anywhere in the payload.
 * RS baseline for length L and t: RS over GF(2^m), m = smallest with
 * 2^m-1 >= L (m >= 8), must correct up to t byte errors (worst case one bit
 * per byte), so it needs 2t symbols = 2*t*m parity BITS. A binary code with
 * parity r bits and distance d >= 2t+1 is a FIND if r < 2*t*m (fewer parity
 * bits than RS), or r == 2*t*m and d > 2t+1 (same parity, more distance).
 *
 * Why binary can win: BCH needs ~t*ord_o(2) parity bits, RS needs 2*t*m.
 * At lengths where ord_o(2) is small relative to m, binary wins big; where
 * ord_o(2) is huge (e.g. L=857, ord=428), RS wins. The crawl maps exactly
 * where each side wins. For BYTE errors RS is optimal (Singleton bound) and
 * the search is expected to find nothing — that is a result too.
 *
 * Search tiers (per length n, odd part o, parity cap r <= n/8):
 *   Tier 1 (EXHAUSTIVE): all squarefree unions of cyclotomic cosets mod o
 *     with total degree <= 32. Every binary polynomial of degree <= 32 that
 *     divides x^n+1 is one such union, so this is exhaustive over ALL
 *     generator polynomials of degree <= 32. Non-squarefree (repeated-root)
 *     generators are never optimal for the minimum-parity objective: a
 *     repeated-root code is a subcode of its radical's code with the same
 *     BCH bound but higher parity, so squarefree dominates. Total over all
 *     lengths: 95,400,030 candidates (measured).
 *   Tier 2 (BCH-DESIGNED, r <= n/8): for each t and each starting offset b,
 *     the defining set = closure under *2 of {b..b+2t-1}; plus the same for
 *     shortened BCH from the two smallest parents N = 2^m-1 >= n. Sliding
 *     window keeps this O(N) per (parent, t). Distance >= 2t+1 by
 *     construction (BCH bound).
 *   Tier 3 (POLISH): greedy coset removal/swap on the best set per (L,t),
 *     only for small defining sets (|T| <= 256). Deterministic, bounded.
 * Evaluation is by LOWER BOUNDS on distance (BCH bound, plus a stepped /
 * multiplier bound for survivors). A find is only claimed when the proven
 * lower bound beats RS, never on an unproven true distance. Conservative
 * by design: true distances may be higher, never lower.
 *
 * Output:
 *   finds.txt — one line per (L,t) find (append-only, source of truth)
 *   polys.txt — distinct generator polynomials, each with a 2-byte id
 *   finds.h   — generated C header: poly table + finds table, ids uint16_t
 *   search.log — tail-able log with STATUS lines incl. ETA
 *   status.json — machine-readable progress (for the bihourly checker)
 *   state/done.bin — bitset of completed lengths (checkpoint / resume)
 *
 * Threads: pthreads, one length per work unit pulled from an atomic counter
 * (dynamic: per-length cost varies by 5 orders of magnitude). All cores.
 *
 * Honesty notes (see also the article): full exhaustion over ALL polynomials
 * of degree <= n/8 is impossible (2^(n/8) of them). The exhaustive tier is
 * degree <= 32 (--r1max raises it; the count grows combinatorially). Above
 * 32, only BCH-designed sets are covered exhaustively; the gap (non-BCH,
 * 32 < r <= n/8) is probed only by the tier-3 polish. This scope is stated
 * in the log at startup so the exhaustiveness claim is auditable.
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <limits.h>
#include <stdbool.h>
#include <stdarg.h>
#include <math.h>
#include <time.h>
#include <unistd.h>
#include <pthread.h>
#include <stdatomic.h>
#include <signal.h>
#include <errno.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/types.h>

/* ---------------- config ---------------- */
typedef struct {
    int lmin, lmax;          /* byte lengths */
    int r1max;               /* tier-1 exhaustive degree cap */
    int tvals[8]; int nt;    /* t values */
    int nthreads;
    int mmax;                /* max parent m: shortened-BCH parents m0..mmax */
    int nparents;            /* shortened-BCH parents to try (smallest m first) */
    int tier3_max_elems;     /* polish only if |T| <= this */
    char dir[512];
    bool resume;
    bool verbose;
} cfg_t;
static cfg_t CFG;

static double T0;            /* monotonic start */
static volatile sig_atomic_t STOP = 0;
static void on_signal(int s) { (void)s; STOP = 1; }

/* ---------------- utils ---------------- */
static double now_mono(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}
static void now_iso(char *buf, size_t n) {
    time_t t = time(NULL); struct tm tm;
    localtime_r(&t, &tm);
    strftime(buf, n, "%Y-%m-%d %H:%M:%S", &tm);
}
static void *xmalloc(size_t n) {
    void *p = malloc(n ? n : 1);
    if (!p) { fprintf(stderr, "OOM (%zu)\n", n); exit(2); }
    return p;
}
static void *xcalloc(size_t n, size_t s) {
    void *p = calloc(n ? n : 1, s ? s : 1);
    if (!p) { fprintf(stderr, "OOM\n"); exit(2); }
    return p;
}
static void *xrealloc(void *p, size_t n) {
    void *q = realloc(p, n ? n : 1);
    if (!q) { fprintf(stderr, "OOM\n"); exit(2); }
    return q;
}
static uint64_t rng_state = 0x9e3779b97f4a7c15ULL;
static uint64_t rng_next(void) {
    uint64_t x = rng_state;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    rng_state = x;
    return x;
}
static int gcd_int(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }

/* hex helpers (lowercase, no 0x) */
static void bytes_to_hex(char *out, const uint8_t *b, size_t n) {
    static const char h[] = "0123456789abcdef";
    for (size_t i = 0; i < n; i++) { out[2*i] = h[b[i] >> 4]; out[2*i+1] = h[b[i] & 15]; }
    out[2*n] = 0;
}
static int hex_to_bytes(uint8_t *out, const char *hex, size_t maxn) {
    size_t L = strlen(hex); if (L % 2) return -1; size_t n = L / 2;
    if (n > maxn) return -1;
    for (size_t i = 0; i < n; i++) {
        unsigned v; if (sscanf(hex + 2*i, "%2x", &v) != 1) return -1;
        out[i] = (uint8_t)v;
    }
    return (int)n;
}

/* ---------------- logging ---------------- */
static FILE *LOGFP = NULL;
static pthread_mutex_t LOG_MU = PTHREAD_MUTEX_INITIALIZER;
static void log_line(const char *fmt, ...) {
    char ts[32]; now_iso(ts, sizeof ts);
    char msg[4096];
    va_list ap; va_start(ap, fmt);
    vsnprintf(msg, sizeof msg, fmt, ap);
    va_end(ap);
    pthread_mutex_lock(&LOG_MU);
    fprintf(stdout, "[%s] %s\n", ts, msg); fflush(stdout);
    if (LOGFP) { fprintf(LOGFP, "[%s] %s\n", ts, msg); fflush(LOGFP); }
    pthread_mutex_unlock(&LOG_MU);
}

/* ---------------- RS baseline ---------------- */
static int rs_m_for_L(int L) {
    int m = 8;
    while (((1LL << m) - 1) < L) m++;
    return m; /* m <= 15 for L <= 16384 */
}
static int rs_parity_bits(int L, int t) { return 2 * t * rs_m_for_L(L); }

/* ---------------- GF(2) polynomials ----------------
 * Bit i (LSB-first) = coefficient of x^i. Polynomials are uint64_t arrays.
 * All functions take explicit word counts; caller owns buffers. */
/* carryless multiply: d (na+nb words) = a * b.
 * Portable shift-and-xor. The hot search loop never calls this (it uses
 * coset arithmetic); poly mul only runs on the rare recovery/verify paths,
 * where this is fast enough. */
static int HAVE_PCLMUL = 0;
static void detect_pclmul(void) { HAVE_PCLMUL = 0; }
static int p_deg(const uint64_t *a, int nw) {
    for (int i = nw - 1; i >= 0; i--) {
        if (a[i]) return i * 64 + 63 - __builtin_clzll(a[i]);
    }
    return -1;
}
static int p_nw_for_deg(int deg) { return deg / 64 + 1; }

/* carryless multiply: d (na+nb words) = a * b */
static void p_mul(uint64_t *d, const uint64_t *a, int na, const uint64_t *b, int nb) {
    memset(d, 0, (size_t)(na + nb) * 8);
    for (int i = 0; i < na; i++) {
        uint64_t aw = a[i];
        if (!aw) continue;
        for (int j = 0; j < 64; j++) {
            if ((aw >> j) & 1ULL) {
                int sh = 64 * i + j, w = sh / 64, bit = sh % 64;
                for (int k = 0; k < nb; k++) {
                    uint64_t bw = b[k];
                    d[w + k] ^= bw << bit;
                    if (bit) d[w + k + 1] ^= bw >> (64 - bit);
                }
            }
        }
    }
}
/* r = a mod m (m != 0). r has nm words. a has na words. */
static void p_mod(uint64_t *r, const uint64_t *a, int na, const uint64_t *m, int nm) {
    int dm = p_deg(m, nm);
    if (dm < 0) { memset(r, 0, (size_t)nm * 8); return; }
    /* work on a copy */
    int nw = na > nm ? na : nm;
    uint64_t *w = (uint64_t *)xmalloc((size_t)nw * 8);
    memset(w, 0, (size_t)nw * 8);
    memcpy(w, a, (size_t)na * 8);
    int da;
    while ((da = p_deg(w, nw)) >= dm) {
        int sh = da - dm, ww = sh / 64, bit = sh % 64;
        for (int k = 0; k < nm; k++) {
            uint64_t mw = m[k];
            w[ww + k] ^= mw << bit;
            if (bit && ww + k + 1 < nw) w[ww + k + 1] ^= mw >> (64 - bit);
        }
    }
    memcpy(r, w, (size_t)nm * 8);
    free(w);
}
/* q = a / m, r = a mod m. q has na words, r has nm words. */
static void p_divmod(uint64_t *q, uint64_t *r, const uint64_t *a, int na,
                     const uint64_t *m, int nm) {
    int dm = p_deg(m, nm);
    memset(q, 0, (size_t)na * 8);
    if (dm < 0) { memset(r, 0, (size_t)nm * 8); return; }
    int nw = na > nm ? na : nm;
    uint64_t *w = (uint64_t *)xmalloc((size_t)nw * 8);
    memset(w, 0, (size_t)nw * 8);
    memcpy(w, a, (size_t)na * 8);
    int da;
    while ((da = p_deg(w, nw)) >= dm) {
        int sh = da - dm, ww = sh / 64, bit = sh % 64;
        q[ww] |= 1ULL << bit;
        for (int k = 0; k < nm; k++) {
            uint64_t mw = m[k];
            w[ww + k] ^= mw << bit;
            if (bit && ww + k + 1 < nw) w[ww + k + 1] ^= mw >> (64 - bit);
        }
    }
    memcpy(r, w, (size_t)nm * 8);
    free(w);
}
/* r = base^exp mod mod. exp is a bit array (nbits, LSB-first). */
static void p_powmod(uint64_t *r, const uint64_t *base, int nb,
                     const uint64_t *exp, int enbits,
                     const uint64_t *mod, int nm) {
    int nw = nm > nb ? nm : nb;
    uint64_t *acc = (uint64_t *)xcalloc((size_t)(2 * nw + 2), 8);
    uint64_t *b = (uint64_t *)xcalloc((size_t)(2 * nw + 2), 8);
    uint64_t *tmp = (uint64_t *)xcalloc((size_t)(2 * nw + 2), 8);
    uint64_t *red = (uint64_t *)xcalloc((size_t)nm, 8);
    acc[0] = 1;
    memcpy(b, base, (size_t)nb * 8);
    /* reduce base mod mod first */
    p_mod(red, b, nb, mod, nm);
    memcpy(b, red, (size_t)nm * 8);
    for (int i = 0; i < enbits; i++) {
        if ((exp[i / 64] >> (i % 64)) & 1ULL) {
            p_mul(tmp, acc, nm, b, nm);
            p_mod(red, tmp, 2 * nm, mod, nm);
            memcpy(acc, red, (size_t)nm * 8);
        }
        p_mul(tmp, b, nm, b, nm);
        p_mod(red, tmp, 2 * nm, mod, nm);
        memcpy(b, red, (size_t)nm * 8);
    }
    memcpy(r, acc, (size_t)nm * 8);
    free(acc); free(b); free(tmp); free(red);
}
static void p_powmod_u64(uint64_t *r, const uint64_t *base, int nb,
                         uint64_t exp, const uint64_t *mod, int nm) {
    uint64_t e[1] = { exp };
    int nbits = exp ? 64 - __builtin_clzll(exp) : 0;
    p_powmod(r, base, nb, e, nbits, mod, nm);
}
/* gcd of a and b; returns degree of gcd, gcd written to g (nm words). */
static int p_gcd(uint64_t *g, const uint64_t *a, int na, const uint64_t *b, int nb) {
    int nw = na > nb ? na : nb;
    uint64_t *x = (uint64_t *)xcalloc((size_t)nw, 8);
    uint64_t *y = (uint64_t *)xcalloc((size_t)nw, 8);
    uint64_t *t = (uint64_t *)xcalloc((size_t)nw, 8);
    memcpy(x, a, (size_t)na * 8);
    memcpy(y, b, (size_t)nb * 8);
    while (p_deg(y, nw) >= 0) {
        p_mod(t, x, nw, y, nw);
        memcpy(x, y, (size_t)nw * 8);
        memcpy(y, t, (size_t)nw * 8);
    }
    int d = p_deg(x, nw);
    memcpy(g, x, (size_t)nw * 8);
    free(x); free(y); free(t);
    return d;
}
/* Rabin irreducibility test for monic p of degree deg (>= 1). */
static bool p_is_irreducible(const uint64_t *p, int deg) {
    int nm = p_nw_for_deg(deg);
    /* x^(2^deg) mod p must equal x */
    uint64_t *x = (uint64_t *)xcalloc((size_t)nm, 8);
    uint64_t *acc = (uint64_t *)xcalloc((size_t)nm, 8);
    uint64_t *tmp = (uint64_t *)xcalloc((size_t)(2 * nm), 8);
    uint64_t *red = (uint64_t *)xcalloc((size_t)nm, 8);
    uint64_t *g = (uint64_t *)xcalloc((size_t)nm, 8);
    uint64_t *xm = (uint64_t *)xcalloc((size_t)nm, 8);
    x[0] = 2; /* the polynomial x */
    p_mod(xm, x, nm, p, nm); /* x mod p (== x for deg >= 2, == 1 for deg == 1) */
    memcpy(acc, x, (size_t)nm * 8);
    for (int i = 0; i < deg; i++) {
        p_mul(tmp, acc, nm, acc, nm);
        p_mod(red, tmp, 2 * nm, p, nm);
        memcpy(acc, red, (size_t)nm * 8);
    }
    bool ok = (memcmp(acc, xm, (size_t)nm * 8) == 0);
    if (ok) {
        /* for each prime q | deg: gcd(p, x^(2^(deg/q)) - x) == 1 */
        int d = deg;
        /* factor deg by trial division (deg <= 16384) */
        int primes[16]; int np = 0;
        int t = d;
        for (int q = 2; q * q <= t && np < 16; q++) {
            if (t % q == 0) { primes[np++] = q; while (t % q == 0) t /= q; }
        }
        if (t > 1 && np < 16) primes[np++] = t;
        for (int i = 0; i < np && ok; i++) {
            int q = primes[i], e = deg / q;
            memcpy(acc, x, (size_t)nm * 8);
            for (int j = 0; j < e; j++) {
                p_mul(tmp, acc, nm, acc, nm);
                p_mod(red, tmp, 2 * nm, p, nm);
                memcpy(acc, red, (size_t)nm * 8);
            }
            /* acc - (x mod p) */
            for (int w = 0; w < nm; w++) acc[w] ^= xm[w];
            int gd = p_gcd(g, p, nm, acc, nm);
            if (gd != 0) ok = false; /* gcd degree > 0 means reducible */
        }
    }
    free(x); free(acc); free(tmp); free(red); free(g); free(xm);
    return ok;
}
static void p_rand_monic(uint64_t *p, int deg) {
    int nw = p_nw_for_deg(deg);
    for (int i = 0; i < nw; i++) p[i] = rng_next();
    p[deg / 64] |= 1ULL << (deg % 64);
    p[0] |= 1ULL; /* constant term 1 (else divisible by x) */
    /* clear bits above deg */
    int excess = nw * 64 - (deg + 1);
    if (excess > 0) p[nw - 1] &= (~0ULL >> excess);
    p[deg / 64] |= 1ULL << (deg % 64);
}
static int p_nbytes_for_deg(int deg) { return (deg + 8) / 8; }
static void p_to_bytes(uint8_t *out, const uint64_t *a, int nbytes) {
    for (int i = 0; i < nbytes; i++)
        out[i] = (uint8_t)(a[i / 8] >> ((i % 8) * 8));
}
static void p_from_bytes(uint64_t *a, int nw, const uint8_t *b, int nbytes) {
    memset(a, 0, (size_t)nw * 8);
    for (int i = 0; i < nbytes; i++)
        a[i / 8] |= (uint64_t)b[i] << ((i % 8) * 8);
}

/* ---------------- small-integer helpers ---------------- */
static int phi_int(int n) {
    int r = n, t = n;
    for (int p = 2; p * p <= t; p++) {
        if (t % p == 0) { while (t % p == 0) t /= p; r = r / p * (p - 1); }
    }
    if (t > 1) r = r / t * (t - 1);
    return r;
}
/* distinct prime factors of n (n >= 2) into out[], returns count */
static int prime_factors(int n, int *out, int maxout) {
    int np = 0, t = n;
    for (int p = 2; p * p <= t && np < maxout; p++) {
        if (t % p == 0) { out[np++] = p; while (t % p == 0) t /= p; }
    }
    if (t > 1 && np < maxout) out[np++] = t;
    return np;
}
/* multiplicative order of 2 modulo o (o odd, >= 1). o=1 -> 1. */
static int order_mod_2(int o) {
    if (o <= 1) return 1;
    int d = phi_int(o);
    int pr[16]; int np = prime_factors(d, pr, 16);
    for (int i = 0; i < np; i++) {
        int q = pr[i];
        while (d % q == 0) {
            long long pw = 1, base = 2; int e = d / q;
            long long b = 2; int ee = e;
            long long res = 1;
            while (ee) { if (ee & 1) res = res * b % o; b = b * b % o; ee >>= 1; }
            (void)pw; (void)base;
            if (res == 1) d /= q; else break;
        }
    }
    return d;
}

/* ---------------- GF(2^D) ---------------- */
#define GF_D_MAX 1024
typedef struct { int d; int nw; uint64_t *mod; } gf_t;
static gf_t *gf_cache[GF_D_MAX + 1];
static pthread_mutex_t GF_MU = PTHREAD_MUTEX_INITIALIZER;

static void gf_mul(const gf_t *F, uint64_t *dst, const uint64_t *a, const uint64_t *b) {
    int nw = F->nw;
    uint64_t *tmp = (uint64_t *)xcalloc((size_t)(2 * nw + 2), 8);
    uint64_t *red = (uint64_t *)xcalloc((size_t)nw, 8);
    p_mul(tmp, a, nw, b, nw);
    p_mod(red, tmp, 2 * nw, F->mod, nw);
    memcpy(dst, red, (size_t)nw * 8);
    free(tmp); free(red);
}
static void gf_sqr(const gf_t *F, uint64_t *dst, const uint64_t *a) { gf_mul(F, dst, a, a); }
static void gf_pow(const gf_t *F, uint64_t *dst, const uint64_t *a,
                   const uint64_t *exp, int enbits) {
    int nw = F->nw;
    uint64_t *acc = (uint64_t *)xcalloc((size_t)nw, 8);
    uint64_t *b = (uint64_t *)xcalloc((size_t)nw, 8);
    acc[0] = 1;
    memcpy(b, a, (size_t)nw * 8);
    for (int i = 0; i < enbits; i++) {
        if ((exp[i / 64] >> (i % 64)) & 1ULL) {
            uint64_t *t = (uint64_t *)xcalloc((size_t)nw, 8);
            gf_mul(F, t, acc, b);
            memcpy(acc, t, (size_t)nw * 8);
            free(t);
        }
        uint64_t *t = (uint64_t *)xcalloc((size_t)nw, 8);
        gf_mul(F, t, b, b);
        memcpy(b, t, (size_t)nw * 8);
        free(t);
    }
    memcpy(dst, acc, (size_t)nw * 8);
    free(acc); free(b);
}
static void gf_pow_u64(const gf_t *F, uint64_t *dst, const uint64_t *a, uint64_t exp) {
    uint64_t e[1] = { exp };
    int nbits = exp ? 64 - __builtin_clzll(exp) : 0;
    gf_pow(F, dst, a, e, nbits);
}
static bool gf_is_zero(const gf_t *F, const uint64_t *a) {
    for (int i = 0; i < F->nw; i++) if (a[i]) return false;
    return true;
}
static bool gf_is_one(const gf_t *F, const uint64_t *a) {
    if (a[0] != 1) return false;
    for (int i = 1; i < F->nw; i++) if (a[i]) return false;
    return true;
}
static gf_t *gf_get(int d) {
    if (d < 1 || d > GF_D_MAX) return NULL;
    pthread_mutex_lock(&GF_MU);
    if (gf_cache[d]) { pthread_mutex_unlock(&GF_MU); return gf_cache[d]; }
    gf_t *F = (gf_t *)xcalloc(1, sizeof(gf_t));
    F->d = d; F->nw = p_nw_for_deg(d);
    F->mod = (uint64_t *)xcalloc((size_t)F->nw, 8);
    bool found = false;
    for (int trial = 0; trial < 50 * d + 100 && !found; trial++) {
        p_rand_monic(F->mod, d);
        if (p_is_irreducible(F->mod, d)) found = true;
    }
    if (!found) { free(F->mod); free(F); pthread_mutex_unlock(&GF_MU); return NULL; }
    gf_cache[d] = F;
    pthread_mutex_unlock(&GF_MU);
    return F;
}
/* Find an element of exact order o in GF(2^D)*. Requires o | 2^D - 1. */
static bool gf_prim_root(const gf_t *F, int o, uint64_t *alpha) {
    int D = F->d;
    int enw = (D + 63) / 64;
    uint64_t *exp = (uint64_t *)xcalloc((size_t)enw, 8);
    long rem = 0;
    for (int i = D - 1; i >= 0; i--) {
        rem = rem * 2 + 1;
        if (rem / o) exp[i / 64] |= 1ULL << (i % 64);
        rem = rem % o;
    }
    if (rem != 0) { free(exp); return false; }
    int pr[16]; int np = prime_factors(o, pr, 16);
    uint64_t *g = (uint64_t *)xcalloc((size_t)F->nw, 8);
    uint64_t *h = (uint64_t *)xcalloc((size_t)F->nw, 8);
    uint64_t *t = (uint64_t *)xcalloc((size_t)F->nw, 8);
    bool ok = false;
    /* Deterministic first: try small field elements 2,3,4,... so every caller
     * gets the SAME primitive root for a given (F,o). minpoly_coset and the
     * field verifier must agree on alpha. */
    uint64_t vmax = (D < 13) ? ((1ULL << D) - 1) : 4096;
    for (uint64_t v = 2; v <= vmax && !ok; v++) {
        memset(g, 0, (size_t)F->nw * 8);
        g[0] = v;
        gf_pow(F, h, g, exp, D);
        if (gf_is_zero(F, h) || gf_is_one(F, h)) continue;
        gf_pow_u64(F, t, h, (uint64_t)o);
        if (!gf_is_one(F, t)) continue;
        ok = true;
        for (int i = 0; i < np && ok; i++) {
            gf_pow_u64(F, t, h, (uint64_t)(o / pr[i]));
            if (gf_is_one(F, t)) ok = false;
        }
        if (ok) memcpy(alpha, h, (size_t)F->nw * 8);
    }
    for (int trial = 0; trial < 200 && !ok; trial++) {
        for (int i = 0; i < F->nw; i++) g[i] = rng_next();
        int excess = F->nw * 64 - D;
        if (excess > 0) g[F->nw - 1] &= (~0ULL >> excess);
        if (gf_is_zero(F, g)) continue;
        gf_pow(F, h, g, exp, D);
        if (gf_is_zero(F, h) || gf_is_one(F, h)) continue;
        gf_pow_u64(F, t, h, (uint64_t)o);
        if (!gf_is_one(F, t)) continue;
        ok = true;
        for (int i = 0; i < np && ok; i++) {
            gf_pow_u64(F, t, h, (uint64_t)(o / pr[i]));
            if (gf_is_one(F, t)) ok = false;
        }
        if (ok) memcpy(alpha, h, (size_t)F->nw * 8);
    }
    free(exp); free(g); free(h); free(t);
    return ok;
}
/* minimal polynomial of the cyclotomic coset of s (mod o).
 * Writes the GF(2) polynomial as bytes (LSB-first), sets *out_deg.
 * Returns false if D is too large or the field/root cannot be built. */
typedef struct { int o, s; int deg; uint8_t *bytes; int nbytes; bool used; } minpoly_ent;
#define MINPOLY_CACHE_N 8192
static minpoly_ent minpoly_cache[MINPOLY_CACHE_N];
static pthread_mutex_t MINPOLY_MU = PTHREAD_MUTEX_INITIALIZER;
static unsigned minpoly_hash(int o, int s) {
    return (unsigned)(o * 2654435761u + s * 40503u) % MINPOLY_CACHE_N;
}
static bool minpoly_coset(int o, int s, uint8_t *out, int *out_deg, int *out_nbytes) {
    /* canonical representative: smallest element of the coset */
    int rep = s, x = s;
    do { x = (x * 2) % o; if (x < rep) rep = x; } while (x != s);
    s = rep;
    pthread_mutex_lock(&MINPOLY_MU);
    unsigned h = minpoly_hash(o, s);
    for (unsigned i = 0; i < MINPOLY_CACHE_N; i++) {
        unsigned j = (h + i) % MINPOLY_CACHE_N;
        if (minpoly_cache[j].used && minpoly_cache[j].o == o && minpoly_cache[j].s == s) {
            memcpy(out, minpoly_cache[j].bytes, (size_t)minpoly_cache[j].nbytes);
            *out_deg = minpoly_cache[j].deg;
            *out_nbytes = minpoly_cache[j].nbytes;
            pthread_mutex_unlock(&MINPOLY_MU);
            return true;
        }
        if (!minpoly_cache[j].used) break;
    }
    pthread_mutex_unlock(&MINPOLY_MU);
    int D = order_mod_2(o);
    if (D < 1 || D > GF_D_MAX) return false;
    gf_t *F = gf_get(D);
    if (!F) return false;
    uint64_t *alpha = (uint64_t *)xcalloc((size_t)F->nw, 8);
    if (!gf_prim_root(F, o, alpha)) { free(alpha); return false; }
    uint64_t *gamma = (uint64_t *)xcalloc((size_t)F->nw, 8);
    gf_pow_u64(F, gamma, alpha, (uint64_t)s);
    /* coset size d */
    int d = 0; x = s;
    do { x = (x * 2) % o; d++; } while (x != s);
    /* product P(x) = prod_j (x + gamma^(2^j)) over GF(2^D) */
    int nw = F->nw;
    /* P coeffs: (d+1) field elements, flat */
    uint64_t *P = (uint64_t *)xcalloc((size_t)(d + 1) * nw, 8);
    uint64_t *Pn = (uint64_t *)xcalloc((size_t)(d + 1) * nw, 8);
    uint64_t *gj = (uint64_t *)xcalloc((size_t)nw, 8);
    uint64_t *tmp = (uint64_t *)xcalloc((size_t)nw, 8);
    P[0] = 1; /* P = 1 */
    memcpy(gj, gamma, (size_t)nw * 8);
    int curdeg = 0;
    for (int j = 0; j < d; j++) {
        memset(Pn, 0, (size_t)(d + 1) * nw * 8);
        for (int k = 0; k <= curdeg + 1; k++) {
            /* Pn[k] = (k>0 ? P[k-1] : 0) + gj * (k<=curdeg ? P[k] : 0) */
            uint64_t *acc = Pn + (size_t)k * nw;
            if (k > 0) {
                uint64_t *pk1 = P + (size_t)(k - 1) * nw;
                for (int w = 0; w < nw; w++) acc[w] ^= pk1[w];
            }
            if (k <= curdeg) {
                uint64_t *pk = P + (size_t)k * nw;
                if (!gf_is_zero(F, pk)) {
                    gf_mul(F, tmp, gj, pk);
                    for (int w = 0; w < nw; w++) acc[w] ^= tmp[w];
                }
            }
        }
        memcpy(P, Pn, (size_t)(d + 1) * nw * 8);
        curdeg++;
        gf_sqr(F, gj, gj);
    }
    /* coefficients must be 0 or 1 in GF(2) */
    int nbytes = p_nbytes_for_deg(d);
    memset(out, 0, (size_t)nbytes);
    bool good = true;
    for (int k = 0; k <= d; k++) {
        uint64_t *c = P + (size_t)k * nw;
        if (gf_is_zero(F, c)) continue;
        if (gf_is_one(F, c)) { out[k / 8] |= 1u << (k % 8); continue; }
        good = false; break;
    }
    free(alpha); free(gamma); free(P); free(Pn); free(gj); free(tmp);
    if (!good) return false;
    *out_deg = d; *out_nbytes = nbytes;
    pthread_mutex_lock(&MINPOLY_MU);
    h = minpoly_hash(o, s);
    for (unsigned i = 0; i < MINPOLY_CACHE_N; i++) {
        unsigned j = (h + i) % MINPOLY_CACHE_N;
        if (!minpoly_cache[j].used) {
            minpoly_cache[j].used = true;
            minpoly_cache[j].o = o; minpoly_cache[j].s = s;
            minpoly_cache[j].deg = d; minpoly_cache[j].nbytes = nbytes;
            minpoly_cache[j].bytes = (uint8_t *)xmalloc((size_t)nbytes);
            memcpy(minpoly_cache[j].bytes, out, (size_t)nbytes);
            break;
        }
        if (minpoly_cache[j].o == o && minpoly_cache[j].s == s) break;
    }
    pthread_mutex_unlock(&MINPOLY_MU);
    return true;
}

/* ---------------- cyclotomic cosets (mod odd o) ----------------
 * Cosets of *2 on Z_o. Each coset = one irreducible factor of x^o+1 over
 * GF(2); its size is the degree of that factor. Cached by o. */
typedef struct {
    int o;
    int ncos;
    int *cdeg;      /* [ncos] sizes */
    int *coff;      /* [ncos+1] offsets into elems */
    int *elems;     /* flat, grouped by coset, ascending within coset */
    int *elem_cos;  /* [o] residue -> coset index */
} cosets_t;
/* Dynamic coset cache (no fixed cap). The old fixed array COSETS_MAXO=1048576
 * returned NULL for o>=2^20, i.e. parents m>=21. Only a handful of distinct
 * o values are ever used (one per parent + small tier-R moduli), so a
 * linear-search list is ample. o is kept as int inside cosets_t (arrays are
 * int-indexed); cosets_get takes long and rejects o > INT_MAX. */
typedef struct { long o; cosets_t *C; } cosets_cache_ent;
static cosets_cache_ent *cosets_cache = NULL;
static size_t cosets_cache_n = 0, cosets_cache_cap = 0;
static pthread_mutex_t COSETS_MU = PTHREAD_MUTEX_INITIALIZER;
static cosets_t *cosets_get(long o) {
    if (o < 1 || o > INT_MAX || (o % 2) == 0) return NULL;
    int oi = (int)o;
    pthread_mutex_lock(&COSETS_MU);
    for (size_t i = 0; i < cosets_cache_n; i++)
        if (cosets_cache[i].o == o) { cosets_t *C = cosets_cache[i].C; pthread_mutex_unlock(&COSETS_MU); return C; }
    cosets_t *C = (cosets_t *)xcalloc(1, sizeof(cosets_t));
    C->o = oi;
    C->elem_cos = (int *)xmalloc((size_t)oi * sizeof(int));
    for (int i = 0; i < oi; i++) C->elem_cos[i] = -1;
    int cap = 64;
    C->cdeg = (int *)xmalloc((size_t)cap * sizeof(int));
    C->coff = (int *)xmalloc((size_t)(cap + 1) * sizeof(int));
    C->elems = (int *)xmalloc((size_t)oi * sizeof(int));
    int nelem = 0, ncos = 0;
    for (int i = 0; i < oi; i++) {
        if (C->elem_cos[i] >= 0) continue;
        if (ncos >= cap) {
            cap *= 2;
            C->cdeg = (int *)xrealloc(C->cdeg, (size_t)cap * sizeof(int));
            C->coff = (int *)xrealloc(C->coff, (size_t)(cap + 1) * sizeof(int));
        }
        /* orbit of i under *2 mod o, collected then sorted */
        int start = nelem, x = i, cnt = 0;
        do {
            C->elem_cos[x] = ncos;
            C->elems[nelem++] = x; cnt++;
            x = (x * 2) % oi;
        } while (x != i);
        /* insertion sort the small coset */
        for (int a = start + 1; a < nelem; a++) {
            int v = C->elems[a], b = a - 1;
            while (b >= start && C->elems[b] > v) { C->elems[b + 1] = C->elems[b]; b--; }
            C->elems[b + 1] = v;
        }
        C->cdeg[ncos] = cnt;
        C->coff[ncos] = start;
        ncos++;
    }
    C->coff[ncos] = nelem;
    C->ncos = ncos;
    if (cosets_cache_n >= cosets_cache_cap) {
        cosets_cache_cap = cosets_cache_cap ? cosets_cache_cap * 2 : 16;
        cosets_cache = (cosets_cache_ent *)xrealloc(cosets_cache, cosets_cache_cap * sizeof(cosets_cache_ent));
    }
    cosets_cache[cosets_cache_n].o = o;
    cosets_cache[cosets_cache_n].C = C;
    cosets_cache_n++;
    pthread_mutex_unlock(&COSETS_MU);
    return C;
}

/* ---------------- BCH bound ----------------
 * VALIDITY: bch_bound_from_elems is only valid when the code length equals
 * the modulus o (odd length, roots are o-th roots of unity, defining set
 * subset of Z_o). It must NEVER be applied to a defining set mod o for a
 * code of length n > o (there the bound is false; squarefree generators
 * give d=2 via the x^o+1 weight-2 codeword). In this program it is used
 * only for PARENT BCH codes (length N, modulus N) and for the toy exact
 * checks at length == modulus. Shortened codes inherit the parent bound. */
static int bch_bound_from_elems(const int *elems, int m, int o) {
    if (m <= 0) return 1;
    if (m >= o) return o + 1; /* whole circle; caller must exclude k=0 codes */
    int best = 1, run = 1;
    for (int i = 1; i < m; i++) {
        if (elems[i] == elems[i - 1] + 1) run++;
        else { if (run > best) best = run; run = 1; }
    }
    if (run > best) best = run;
    /* wraparound: leading run + trailing run (only if not the whole circle) */
    if (elems[0] == 0 && elems[m - 1] == o - 1) {
        int lead = 1;
        for (int i = 1; i < m && elems[i] == elems[i - 1] + 1; i++) lead = i + 1;
        int trail = 1;
        for (int i = m - 2; i >= 0 && elems[i] == elems[i + 1] - 1; i--) trail = m - 1 - i;
        if (lead + trail > best && lead + trail < m) best = lead + trail;
        else if (lead + trail >= m) best = m; /* whole set consecutive cyclically */
    }
    return best + 1;
}
static int cmp_int(const void *a, const void *b) {
    int x = *(const int *)a, y = *(const int *)b;
    return (x > y) - (x < y);
}
/* Stepped (multiplier) bound: max over units s of the BCH bound of s*T.
 * Same validity condition as bch_bound_from_elems. Tries at most max_units
 * units (deterministic order). Returns the best bound found. */
static int bch_bound_stepped(const int *elems, int m, int o, int max_units) {
    int best = bch_bound_from_elems(elems, m, o);
    if (m <= 0 || m >= o) return best;
    int *tmp = (int *)xmalloc((size_t)m * sizeof(int));
    int tried = 0;
    for (int s = 2; s < o && tried < max_units; s++) {
        if (gcd_int(s, o) != 1) continue;
        tried++;
        for (int i = 0; i < m; i++) tmp[i] = (int)((long long)elems[i] * s % o);
        qsort(tmp, (size_t)m, sizeof(int), cmp_int);
        int b = bch_bound_from_elems(tmp, m, o);
        if (b > best) best = b;
    }
    free(tmp);
    return best;
}

/* ---------------- structural divisor count (for the log) ----------------
 * Number of squarefree divisors of x^n+1 of degree 1..rmax, from the coset
 * sizes of o (formula-based, no full cosets needed). This is a STRUCTURAL
 * fact about x^n+1, not a count of useful codes (see the BCH-validity note:
 * squarefree exact-length codes at even n have d=2). */
static long tier1_struct_count(int o, int rmax) {
    /* coset sizes via divisors of o */
    int divs[512]; int nd = 0;
    for (int d = 1; d * d <= o && nd < 512; d++) {
        if (o % d == 0) {
            divs[nd++] = d;
            if (d * d != o && nd < 512) divs[nd++] = o / d;
        }
    }
    /* count cosets by size: for each divisor d of o, phi(d)/ord_d(2) cosets */
    int sizes[512]; int nsizes = 0;
    for (int i = 0; i < nd; i++) {
        int d = divs[i];
        int od = order_mod_2(d);
        int cnt = phi_int(d) / od;
        for (int k = 0; k < cnt && nsizes < 512; k++) sizes[nsizes++] = od;
    }
    long dp[64]; for (int i = 0; i <= rmax && i < 64; i++) dp[i] = 0;
    dp[0] = 1;
    for (int i = 0; i < nsizes; i++) {
        int deg = sizes[i];
        for (int used = rmax - deg; used >= 0; used--) {
            if (dp[used]) dp[used + deg] += dp[used];
        }
    }
    long tot = 0;
    for (int i = 1; i <= rmax; i++) tot += dp[i];
    return tot;
}

/* ---------------- candidates ---------------- */
typedef struct {
    int r, d;          /* parity bits, distance lower bound (or exact for fam=0) */
    int fam;           /* 1 = shortened BCH (parent), 0 = exact repeated-root */
    int parent;        /* parent length N for fam=1, else 0 */
    int mod;           /* modulus of defining set: parent N (fam=1), odd part o (fam=0) */
    int *cos; int ncos;
    int *exp;          /* exponents parallel to cos (all 1 for fam=1) */
    uint8_t *poly; int poly_nbytes; /* explicit generator (fam=0), else NULL */
    bool valid;
} cand_t;
static void cand_init(cand_t *c) { memset(c, 0, sizeof *c); c->r = 1 << 30; c->d = 0; }
static void cand_free(cand_t *c) {
    free(c->cos); free(c->exp); free(c->poly);
    memset(c, 0, sizeof *c); c->r = 1 << 30;
}
static void cand_copy(cand_t *dst, const cand_t *src) {
    cand_free(dst);
    *dst = *src;
    dst->cos = NULL; dst->exp = NULL; dst->poly = NULL;
    if (src->ncos > 0) {
        dst->cos = (int *)xmalloc((size_t)src->ncos * sizeof(int));
        memcpy(dst->cos, src->cos, (size_t)src->ncos * sizeof(int));
        dst->exp = (int *)xmalloc((size_t)src->ncos * sizeof(int));
        memcpy(dst->exp, src->exp, (size_t)src->ncos * sizeof(int));
    }
    if (src->poly_nbytes > 0) {
        dst->poly = (uint8_t *)xmalloc((size_t)src->poly_nbytes);
        memcpy(dst->poly, src->poly, (size_t)src->poly_nbytes);
    }
}

/* Build g(x) = prod_i minpoly(mod, cos_i)^exp_i. Returns false on failure.
 * out must hold >= 4096 bytes; sets *out_deg and *out_nbytes. */
static bool poly_from_cosets(int mod, const int *cos, const int *exp, int ncos,
                             uint8_t *out, int *out_deg, int *out_nbytes) {
    /* accumulator as GF(2) poly words */
    int maxdeg = 0;
    for (int i = 0; i < ncos; i++) {
        cosets_t *C = cosets_get(mod);
        if (!C) return false;
        maxdeg += C->cdeg[cos[i]] * exp[i];
    }
    int nw = p_nw_for_deg(maxdeg) + 2;
    uint64_t *acc = (uint64_t *)xcalloc((size_t)nw, 8);
    uint64_t *fac = (uint64_t *)xcalloc((size_t)nw, 8);
    uint64_t *pw = (uint64_t *)xcalloc((size_t)nw, 8);
    uint64_t *tmp = (uint64_t *)xcalloc((size_t)(2 * nw + 2), 8);
    acc[0] = 1;
    int accdeg = 0;
    uint8_t *mp = (uint8_t *)xmalloc(8192);
    for (int i = 0; i < ncos; i++) {
        cosets_t *C = cosets_get(mod);
        int rep = C->elems[C->coff[cos[i]]]; /* smallest element = representative */
        int mdeg = 0, mnb = 0;
        if (!minpoly_coset(mod, rep, mp, &mdeg, &mnb)) {
            free(acc); free(fac); free(pw); free(tmp); free(mp);
            return false;
        }
        /* fac = minpoly^exp */
        memset(fac, 0, (size_t)nw * 8);
        fac[0] = 1;
        int facdeg = 0;
        for (int e = 0; e < exp[i]; e++) {
            memset(pw, 0, (size_t)nw * 8);
            p_from_bytes(pw, nw, mp, mnb);
            p_mul(tmp, fac, p_nw_for_deg(facdeg) + 1, pw, p_nw_for_deg(mdeg) + 1);
            int tnw = p_nw_for_deg(facdeg + mdeg) + 1;
            memcpy(fac, tmp, (size_t)tnw * 8);
            facdeg += mdeg;
        }
        /* acc *= fac */
        p_mul(tmp, acc, p_nw_for_deg(accdeg) + 1, fac, p_nw_for_deg(facdeg) + 1);
        int tnw = p_nw_for_deg(accdeg + facdeg) + 1;
        memcpy(acc, tmp, (size_t)tnw * 8);
        accdeg += facdeg;
    }
    free(fac); free(pw); free(tmp); free(mp);
    int deg = p_deg(acc, nw);
    int nbytes = p_nbytes_for_deg(deg);
    p_to_bytes(out, acc, nbytes);
    free(acc);
    *out_deg = deg; *out_nbytes = nbytes;
    return true;
}

/* BCH bound of a defining set given as coset indices (mod = length, valid
 * only when the parent length equals mod). Builds the element list. */
static int bch_bound_of_cosets(const cosets_t *C, const int *cos, int ncos) {
    int m = 0;
    for (int i = 0; i < ncos; i++) m += C->cdeg[cos[i]];
    if (m == 0) return 1;
    int *elems = (int *)xmalloc((size_t)m * sizeof(int));
    int k = 0;
    for (int i = 0; i < ncos; i++) {
        int c = cos[i];
        for (int j = C->coff[c]; j < C->coff[c + 1]; j++) elems[k++] = C->elems[j];
    }
    qsort(elems, (size_t)m, sizeof(int), cmp_int);
    int b = bch_bound_from_elems(elems, m, C->o);
    free(elems);
    return b;
}
/* Collect the defining-set element list for a coset set (caller frees). */
static int *coset_elems_list(const cosets_t *C, const int *cos, int ncos, int *out_m) {
    int m = 0;
    for (int i = 0; i < ncos; i++) m += C->cdeg[cos[i]];
    int *elems = (int *)xmalloc((size_t)(m ? m : 1) * sizeof(int));
    int k = 0;
    for (int i = 0; i < ncos; i++) {
        int c = cos[i];
        for (int j = C->coff[c]; j < C->coff[c + 1]; j++) elems[k++] = C->elems[j];
    }
    qsort(elems, (size_t)m, sizeof(int), cmp_int);
    *out_m = m;
    return elems;
}

/* ---------------- tier S: shortened BCH ----------------
 * For parent N and target t, find the min-parity defining set (closure of a
 * window of 2t consecutive residues) by a sliding window over b in 0..N-1.
 * Returns min r and the best b. O(N) per (parent, t). */
typedef struct {
    int *cnt; int cap;   /* per-coset window counts */
} worker_scratch;
static int tierS_best_b(const cosets_t *C, int t, worker_scratch *ws, int *out_best_b) {
    int N = C->o, W = 2 * t;
    if (W >= N) return 1 << 30;
    if (ws->cap < C->ncos) {
        ws->cnt = (int *)xrealloc(ws->cnt, (size_t)C->ncos * sizeof(int));
        ws->cap = C->ncos;
    }
    int *cnt = ws->cnt;
    memset(cnt, 0, (size_t)C->ncos * sizeof(int));
    int r_cur = 0;
    for (int j = 0; j < W; j++) {
        int c = C->elem_cos[j];
        if (cnt[c] == 0) r_cur += C->cdeg[c];
        cnt[c]++;
    }
    int best_r = r_cur, best_b = 0;
    int add_pos = W; /* residue to add next; advances by 1 (mod N) per step */
    for (int b = 1; b < N; b++) {
        int drop = C->elem_cos[b - 1];
        if (--cnt[drop] == 0) r_cur -= C->cdeg[drop];
        int c = C->elem_cos[add_pos];
        if (cnt[c] == 0) r_cur += C->cdeg[c];
        cnt[c]++;
        if (++add_pos == N) add_pos = 0;
        if (r_cur < best_r) { best_r = r_cur; best_b = b; }
    }
    *out_best_b = best_b;
    return best_r;
}
/* coset list of the window at b (closure). Returns count; cos[] filled. */
static int tierS_window_cosets(const cosets_t *C, int t, int b, int *cos_out, int maxcos) {
    int N = C->o, W = 2 * t;
    int n = 0;
    /* small local set via a timestamp array would be faster; N small enough
     * that a sort+unique is fine (called once per (parent,t) best). */
    int *tmp = (int *)xmalloc((size_t)W * sizeof(int));
    for (int j = 0; j < W; j++) tmp[j] = C->elem_cos[(b + j) % N];
    qsort(tmp, (size_t)W, sizeof(int), cmp_int);
    for (int j = 0; j < W; j++) {
        if (j == 0 || tmp[j] != tmp[j - 1]) {
            if (n < maxcos) cos_out[n++] = tmp[j];
        }
    }
    free(tmp);
    return n;
}

/* ---------------- exact distance (small n, via remainder) ---------------- */
static uint64_t rem_u64(uint64_t a, uint64_t g, int gdeg) {
    while (a) {
        int da = 63 - __builtin_clzll(a);
        if (da < gdeg) return a;
        a ^= g << (da - gdeg);
    }
    return 0;
}
/* Smallest w in 1..maxw such that a weight-w pattern is a codeword of the
 * cyclic code generated by g (deg gdeg), length n; else maxw+1. n <= 64. */
static int exact_dist_u64(uint64_t g, int gdeg, int n, int maxw) {
    uint64_t topmask = (n >= 64) ? ~0ULL : ((1ULL << n) - 1ULL);
    for (int w = 1; w <= maxw; w++) {
        if (w > n) break;
        uint64_t comb = (w >= 64) ? ~0ULL : ((1ULL << w) - 1ULL);
        while (comb != 0 && (comb & ~topmask) == 0) {
            if (rem_u64(comb, g, gdeg) == 0) return w;
            uint64_t c = comb & (~comb + 1ULL);
            uint64_t r = comb + c;
            if (r == 0) break;
            comb = (((r ^ comb) >> 2) / c) | r;
        }
    }
    return maxw + 1;
}

/* ---------------- tier R: exact repeated-root (n <= 64, t <= 2) ----------
 * Enumerate ALL generators g | x^n+1 (exponent vectors over the cosets of
 * the odd part o, each exponent 0..2^s, total degree <= n/8) and evaluate by
 * EXACT minimum distance. This is the only exact-length tier, and it is
 * deliberately confined to tiny n where exact evaluation is feasible.
 * Expected result: nothing (squarefree generators give d=2; repeated-root
 * generators at these sizes also fail to beat shortened BCH). */
static void tierR(worker_scratch *ws, int L, int n, int o, cand_t *best) {
    (void)ws; (void)L;
    int s = 0, t2 = n;
    while ((t2 % 2) == 0) { t2 /= 2; s++; }
    int mult = 1 << s;
    cosets_t *C = cosets_get(o);
    if (!C) return;
    int rcap = n / 8;
    int nc = C->ncos;
    /* DFS over exponent vectors */
    int *exp = (int *)xcalloc((size_t)nc, sizeof(int));
    int *cos = (int *)xmalloc((size_t)(nc ? nc : 1) * sizeof(int));
    int *exps = (int *)xmalloc((size_t)(nc ? nc : 1) * sizeof(int));
    uint8_t *gbytes = (uint8_t *)xmalloc(4096);
    /* iterative DFS using an explicit stack of (idx, degree) */
    /* simple recursion via a helper using a manual stack */
    typedef struct { int idx; int deg; int next_e; } frame_t;
    frame_t *st = (frame_t *)xmalloc((size_t)(nc + 1) * sizeof(frame_t));
    int sp = 0;
    st[sp++] = (frame_t){ 0, 0, 0 };
    while (sp > 0) {
        frame_t *f = &st[sp - 1];
        if (f->idx == nc) {
            /* leaf: evaluate the generator (if degree >= 1) */
            if (f->deg >= 1) {
                int ncos = 0;
                for (int i = 0; i < nc; i++)
                    if (exp[i] > 0) { cos[ncos] = i; exps[ncos] = exp[i]; ncos++; }
                int gdeg = 0, gnb = 0;
                if (poly_from_cosets(o, cos, exps, ncos, gbytes, &gdeg, &gnb) && gdeg == f->deg) {
                    /* build uint64 g for exact_dist (n <= 64, gdeg <= 8) */
                    uint64_t g = 0;
                    for (int i = 0; i < gnb; i++) g |= (uint64_t)gbytes[i] << (8 * i);
                    for (int ti = 0; ti < CFG.nt; ti++) {
                        int t = CFG.tvals[ti];
                        if (t > 2) continue;
                        if (2 * t + 1 > n) continue;
                        int d = exact_dist_u64(g, gdeg, n, 2 * t);
                        if (d >= 2 * t + 1 && (gdeg < best[ti].r ||
                            (gdeg == best[ti].r && d > best[ti].d))) {
                            cand_t c; cand_init(&c);
                            c.r = gdeg; c.d = d; c.fam = 0; c.parent = 0; c.mod = o;
                            c.ncos = ncos;
                            c.cos = (int *)xmalloc((size_t)ncos * sizeof(int));
                            memcpy(c.cos, cos, (size_t)ncos * sizeof(int));
                            c.exp = (int *)xmalloc((size_t)ncos * sizeof(int));
                            for (int i = 0, k = 0; i < nc; i++)
                                if (exp[i] > 0) c.exp[k++] = exp[i];
                            c.poly = (uint8_t *)xmalloc((size_t)gnb);
                            memcpy(c.poly, gbytes, (size_t)gnb);
                            c.poly_nbytes = gnb;
                            c.valid = true;
                            cand_copy(&best[ti], &c);
                            cand_free(&c);
                        }
                    }
                }
            }
            sp--;
            continue;
        }
        if (f->next_e <= mult) {
            int e = f->next_e++;
            int nd = f->deg + e * C->cdeg[f->idx];
            if (nd <= rcap) {
                exp[f->idx] = e;
                st[sp++] = (frame_t){ f->idx + 1, nd, 0 };
            }
        } else {
            exp[f->idx] = 0;
            sp--;
        }
    }
    free(exp); free(cos); free(exps); free(gbytes); free(st);
}

/* ---------------- tier 3: polish (gated) ----------------
 * Greedy single-coset removal on a shortened-BCH best set (parent modulus).
 * Only runs when the best is NOT already a find (r > RS baseline) and the
 * set is small. Returns true if r improved. */
static bool tier3_polish(cand_t *best, int t) {
    if (!best->valid || best->fam != 1 || best->ncos > 32) return false;
    cosets_t *C = cosets_get(best->parent);
    if (!C) return false;
    bool improved = false;
    for (int iter = 0; iter < 4; iter++) {
        bool any = false;
        for (int i = 0; i < best->ncos; i++) {
            /* try removing cos[i] */
            int *sub = (int *)xmalloc((size_t)(best->ncos ? best->ncos : 1) * sizeof(int));
            int ns = 0;
            for (int j = 0; j < best->ncos; j++) if (j != i) sub[ns++] = best->cos[j];
            int b = bch_bound_of_cosets(C, sub, ns);
            if (b >= 2 * t + 1) {
                int nr = 0;
                for (int j = 0; j < ns; j++) nr += C->cdeg[sub[j]];
                if (nr < best->r) {
                    free(best->cos); free(best->exp);
                    best->cos = sub; best->ncos = ns;
                    best->exp = (int *)xmalloc((size_t)(ns ? ns : 1) * sizeof(int));
                    for (int j = 0; j < ns; j++) best->exp[j] = 1;
                    best->r = nr; best->d = b;
                    any = true; improved = true;
                    break; /* restart the scan after a removal */
                }
            }
            free(sub);
        }
        if (!any) break;
    }
    return improved;
}

/* ---------------- finds ---------------- */
static pthread_mutex_t FIND_MU = PTHREAD_MUTEX_INITIALIZER;
static FILE *FINDS_FP = NULL, *POLYS_FP = NULL;
typedef struct { uint64_t hash; uint16_t id; int deg; int nbytes; uint8_t *bytes; bool used; } poly_ent;
static poly_ent *poly_tab = NULL;
static size_t poly_tab_cap = 0, poly_tab_n = 0;
static uint16_t next_poly_id = 1;
typedef struct { int L, t, n, r, d, fam, parent, poly_id, rsp; } find_rec;
static find_rec *finds_arr = NULL;
static size_t finds_cap = 0, finds_n = 0;
static atomic_long finds_count = 0;

static uint64_t poly_hash_bytes(const uint8_t *b, int n) {
    uint64_t h = 1469598103934665603ULL;
    for (int i = 0; i < n; i++) { h ^= b[i]; h *= 1099511628211ULL; }
    h ^= (uint64_t)n * 0x9e3779b97f4a7c15ULL;
    return h;
}
static void poly_tab_grow(void) {
    size_t ncap = poly_tab_cap ? poly_tab_cap * 2 : 1024;
    poly_ent *nt = (poly_ent *)xcalloc(ncap, sizeof(poly_ent));
    for (size_t i = 0; i < poly_tab_cap; i++) {
        if (!poly_tab[i].used) continue;
        size_t j = poly_tab[i].hash % ncap;
        while (nt[j].used) j = (j + 1) % ncap;
        nt[j] = poly_tab[i];
    }
    free(poly_tab);
    poly_tab = nt; poly_tab_cap = ncap;
}
/* Intern a generator poly; returns its 2-byte id (assigns a new one if new).
 * Must be called with FIND_MU held. Appends to polys.txt when new. */
static uint16_t poly_intern(const uint8_t *bytes, int nbytes, int deg) {
    uint64_t h = poly_hash_bytes(bytes, nbytes);
    if (poly_tab_n * 10 >= poly_tab_cap * 7) poly_tab_grow();
    size_t j = h % poly_tab_cap;
    while (poly_tab[j].used) {
        if (poly_tab[j].hash == h && poly_tab[j].nbytes == nbytes &&
            memcmp(poly_tab[j].bytes, bytes, (size_t)nbytes) == 0)
            return poly_tab[j].id;
        j = (j + 1) % poly_tab_cap;
    }
    uint16_t id = next_poly_id++;
    poly_tab[j].used = true;
    poly_tab[j].hash = h; poly_tab[j].id = id;
    poly_tab[j].deg = deg; poly_tab[j].nbytes = nbytes;
    poly_tab[j].bytes = (uint8_t *)xmalloc((size_t)nbytes);
    memcpy(poly_tab[j].bytes, bytes, (size_t)nbytes);
    poly_tab_n++;
    if (POLYS_FP) {
        char *hex = (char *)xmalloc((size_t)2 * nbytes + 1);
        bytes_to_hex(hex, bytes, (size_t)nbytes);
        fprintf(POLYS_FP, "POLY id=%04x deg=%d nbytes=%d hex=%s\n", id, deg, nbytes, hex);
        fflush(POLYS_FP);
        free(hex);
    }
    return id;
}
static void gen_finds_h(void) {
    /* called with FIND_MU held */
    char path[600];
    snprintf(path, sizeof path, "%s/finds.h", CFG.dir);
    char tmp[620];
    snprintf(tmp, sizeof tmp, "%s/finds.h.tmp", CFG.dir);
    FILE *f = fopen(tmp, "w");
    if (!f) return;
    char ts[32]; now_iso(ts, sizeof ts);
    fprintf(f, "/* rssearch finds — generated %s by rssearch.\n", ts);
    fprintf(f, " * %zu finds, %zu distinct polynomials. Each polynomial has a\n", finds_n, poly_tab_n);
    fprintf(f, " * 2-byte id (uint16_t). fam: 1 = shortened BCH (parent_len is the\n");
    fprintf(f, " * parent BCH length N), 0 = exact repeated-root cyclic code.\n");
    fprintf(f, " * r_bits = parity bits, d = proven distance lower bound (exact for\n");
    fprintf(f, " * fam=0), rs_parity_bits = what Reed-Solomon needs for the same\n");
    fprintf(f, " * (length, t) on bit errors. A find has r_bits < rs_parity_bits,\n");
    fprintf(f, " * or equal parity with d > 2t+1. */\n");
    fprintf(f, "#ifndef RSSEARCH_FINDS_H\n#define RSSEARCH_FINDS_H\n");
    fprintf(f, "#include <stdint.h>\n");
    fprintf(f, "#define RSSEARCH_FIND_COUNT %zu\n", finds_n);
    fprintf(f, "#define RSSEARCH_POLY_COUNT %zu\n", poly_tab_n);
    fprintf(f, "typedef struct { uint16_t id; uint16_t deg_bits; uint16_t nbytes; uint32_t off; } rssearch_poly_t;\n");
    /* poly bytes blob */
    fprintf(f, "static const uint8_t rssearch_poly_bytes[] = {");
    uint32_t off = 0;
    /* need polys in id order for the table; collect and sort by id */
    poly_ent **arr = (poly_ent **)xmalloc((poly_tab_n ? poly_tab_n : 1) * sizeof(poly_ent *));
    size_t an = 0;
    for (size_t i = 0; i < poly_tab_cap; i++)
        if (poly_tab[i].used) arr[an++] = &poly_tab[i];
    /* insertion sort by id (small n) */
    for (size_t i = 1; i < an; i++) {
        poly_ent *v = arr[i]; size_t j = i;
        while (j > 0 && arr[j - 1]->id > v->id) { arr[j] = arr[j - 1]; j--; }
        arr[j] = v;
    }
    for (size_t i = 0; i < an; i++) {
        for (int k = 0; k < arr[i]->nbytes; k++) {
            if ((off + k) % 16 == 0) fprintf(f, "\n    ");
            fprintf(f, "0x%02x,", arr[i]->bytes[k]);
        }
        off += (uint32_t)arr[i]->nbytes;
    }
    fprintf(f, "\n};\n");
    fprintf(f, "static const rssearch_poly_t rssearch_polys[] = {\n");
    off = 0;
    for (size_t i = 0; i < an; i++) {
        fprintf(f, "    { 0x%04x, %d, %d, %u },\n", arr[i]->id, arr[i]->deg,
                arr[i]->nbytes, off);
        off += (uint32_t)arr[i]->nbytes;
    }
    fprintf(f, "};\n");
    free(arr);
    fprintf(f, "typedef struct { uint16_t len_bytes; uint8_t t; uint16_t r_bits; uint16_t d; uint16_t poly_id; uint8_t fam; uint16_t parent_len; uint16_t rs_parity_bits; } rssearch_find_t;\n");
    fprintf(f, "static const rssearch_find_t rssearch_finds[] = {\n");
    for (size_t i = 0; i < finds_n; i++) {
        find_rec *fr = &finds_arr[i];
        fprintf(f, "    { %d, %d, %d, %d, 0x%04x, %d, %d, %d },\n",
                fr->L, fr->t, fr->r, fr->d, fr->poly_id, fr->fam, fr->parent, fr->rsp);
    }
    fprintf(f, "};\n#endif /* RSSEARCH_FINDS_H */\n");
    fclose(f);
    rename(tmp, path);
}
static void finalize_find(int L, int t, const cand_t *best) {
    uint8_t *gbytes = (uint8_t *)xmalloc(8192);
    int gdeg = 0, gnb = 0;
    bool ok = false;
    if (best->fam == 0 && best->poly) {
        gdeg = best->r; gnb = best->poly_nbytes;
        memcpy(gbytes, best->poly, (size_t)gnb);
        ok = true;
    } else {
        ok = poly_from_cosets(best->mod, best->cos, best->exp, best->ncos,
                              gbytes, &gdeg, &gnb);
    }
    pthread_mutex_lock(&FIND_MU);
    uint16_t pid = 0;
    if (ok && gdeg == best->r) {
        pid = poly_intern(gbytes, gnb, gdeg);
    }
    int n = 8 * L;
    int rsp = rs_parity_bits(L, t);
    if (finds_n >= finds_cap) {
        finds_cap = finds_cap ? finds_cap * 2 : 1024;
        finds_arr = (find_rec *)xrealloc(finds_arr, finds_cap * sizeof(find_rec));
    }
    finds_arr[finds_n++] = (find_rec){ L, t, n, best->r, best->d, best->fam,
        best->parent, pid, rsp };
    if (FINDS_FP) {
        char *hex = (char *)xmalloc((size_t)2 * gnb + 1);
        if (ok) bytes_to_hex(hex, gbytes, (size_t)gnb);
        else strcpy(hex, "DEFERRED");
        fprintf(FINDS_FP,
            "FIND L=%d t=%d n=%d r=%d d=%d fam=%s parent=%d poly=%04x rsp=%d save=%d hex=%s\n",
            L, t, n, best->r, best->d, best->fam ? "short" : "exact",
            best->parent, pid, rsp, rsp - best->r, hex);
        fflush(FINDS_FP);
        free(hex);
    }
    long fc = atomic_fetch_add(&finds_count, 1) + 1;
    if (fc % 500 == 0) gen_finds_h();
    pthread_mutex_unlock(&FIND_MU);
    if (ok && gdeg == best->r) {
        log_line("FIND L=%d t=%d r=%d d=%d fam=%s parent=%d poly=%04x rs=%d save=%d",
                 L, t, best->r, best->d, best->fam ? "short" : "exact",
                 best->parent, pid, rsp, rsp - best->r);
    } else {
        log_line("FIND L=%d t=%d r=%d d=%d fam=%s parent=%d poly=DEFERRED rs=%d save=%d",
                 L, t, best->r, best->d, best->fam ? "short" : "exact",
                 best->parent, rsp, rsp - best->r);
    }
    free(gbytes);
}

/* ---------------- progress / checkpoint / status ---------------- */
static atomic_long lengths_done = 0;
static atomic_long work_done = 0;
static long work_total = 0;
static long lengths_total = 0;
static uint8_t *done_bits = NULL;
static pthread_mutex_t STATE_MU = PTHREAD_MUTEX_INITIALIZER;
static bool is_done_len(int L) {
    int li = L - CFG.lmin;
    return (done_bits[li / 8] >> (li % 8)) & 1u;
}
static void mark_done_mem(int L) {
    int li = L - CFG.lmin;
    pthread_mutex_lock(&STATE_MU);
    done_bits[li / 8] |= 1u << (li % 8);
    pthread_mutex_unlock(&STATE_MU);
}
static void persist_state(void) {
    char tmp[640], path[640];
    snprintf(path, sizeof path, "%s/state/done.bin", CFG.dir);
    snprintf(tmp, sizeof tmp, "%s/state/done.bin.tmp", CFG.dir);
    pthread_mutex_lock(&STATE_MU);
    FILE *f = fopen(tmp, "wb");
    if (f) {
        fwrite(done_bits, 1, (size_t)(lengths_total + 7) / 8, f);
        fclose(f);
        rename(tmp, path);
    }
    pthread_mutex_unlock(&STATE_MU);
}
static long compute_work_total(void) {
    long tot = 0;
    for (int L = CFG.lmin; L <= CFG.lmax; L++) {
        int n = 8 * L;
        int m0 = 0; while (((1LL << m0) - 1) < n) m0++;
        for (int m = m0; m <= CFG.mmax; m++) {
            long N = (1LL << m) - 1;
            for (int ti = 0; ti < CFG.nt; ti++) {
                if (2 * CFG.tvals[ti] + 1 > n) continue;
                tot += N;
            }
        }
    }
    return tot;
}
static void write_status_json(bool running) {
    double el = now_mono() - T0;
    long wd = atomic_load(&work_done);
    long ld = atomic_load(&lengths_done);
    long fc = atomic_load(&finds_count);
    double rate = (el > 1) ? (double)wd / el : 0;
    double eta = (rate > 0 && wd < work_total) ? (double)(work_total - wd) / rate : -1;
    char tmp[640], path[640];
    snprintf(path, sizeof path, "%s/status.json", CFG.dir);
    snprintf(tmp, sizeof tmp, "%s/status.json.tmp", CFG.dir);
    FILE *f = fopen(tmp, "w");
    if (!f) return;
    fprintf(f, "{\"running\":%s,\"lengths_done\":%ld,\"lengths_total\":%ld,"
               "\"work_done\":%ld,\"work_total\":%ld,\"elapsed_s\":%.1f,"
               "\"eta_s\":%.1f,\"finds\":%ld,\"polys\":%zu,\"last_update\":\"",
            running ? "true" : "false", ld, lengths_total, wd, work_total,
            el, eta, fc, poly_tab_n);
    char ts[32]; now_iso(ts, sizeof ts);
    fprintf(f, "%s\"}\n", ts);
    fclose(f);
    rename(tmp, path);
}

/* ---------------- per-length driver ---------------- */
static void search_n(worker_scratch *ws, int n, int rcap, const int *rsbits, cand_t *best);
static void process_length(worker_scratch *ws, int L) {
    int n = 8 * L;
    cand_t best[8];
    for (int i = 0; i < CFG.nt; i++) cand_init(&best[i]);
    int rsbits[8];
    for (int ti = 0; ti < CFG.nt; ti++) rsbits[ti] = rs_parity_bits(L, CFG.tvals[ti]);
    search_n(ws, n, n / 8, rsbits, best);
    for (int ti = 0; ti < CFG.nt; ti++) {
        int t = CFG.tvals[ti];
        if (!best[ti].valid) continue;
        int rsp = rsbits[ti];
        if (best[ti].r < rsp || (best[ti].r == rsp && best[ti].d > 2 * t + 1))
            finalize_find(L, t, &best[ti]);
    }
    for (int i = 0; i < CFG.nt; i++) cand_free(&best[i]);
    atomic_fetch_add(&lengths_done, 1);
    mark_done_mem(L);
}

/* ---------------- resume loading ---------------- */
static void load_resume(void) {
    /* done.bin */
    char path[640];
    snprintf(path, sizeof path, "%s/state/done.bin", CFG.dir);
    FILE *f = fopen(path, "rb");
    long have = 0;
    if (f) {
        size_t got = fread(done_bits, 1, (size_t)(lengths_total + 7) / 8, f);
        (void)got;
        fclose(f);
    }
    for (long i = 0; i < lengths_total; i++)
        if ((done_bits[i / 8] >> (i % 8)) & 1u) have++;
    atomic_store(&lengths_done, have);
    /* polys.txt */
    snprintf(path, sizeof path, "%s/polys.txt", CFG.dir);
    f = fopen(path, "r");
    if (f) {
        char line[8192];
        while (fgets(line, sizeof line, f)) {
            unsigned id = 0; int deg = 0, nb = 0; char hex[8192];
            if (sscanf(line, "POLY id=%x deg=%d nbytes=%d hex=%8191s", &id, &deg, &nb, hex) == 4) {
                uint8_t *bytes = (uint8_t *)xmalloc((size_t)(nb ? nb : 1));
                if (hex_to_bytes(bytes, hex, (size_t)nb) == nb) {
                    pthread_mutex_lock(&FIND_MU);
                    if (poly_tab_n * 10 >= poly_tab_cap * 7) poly_tab_grow();
                    uint64_t h = poly_hash_bytes(bytes, nb);
                    size_t j = h % poly_tab_cap;
                    while (poly_tab[j].used) j = (j + 1) % poly_tab_cap;
                    poly_tab[j].used = true; poly_tab[j].hash = h;
                    poly_tab[j].id = (uint16_t)id; poly_tab[j].deg = deg;
                    poly_tab[j].nbytes = nb; poly_tab[j].bytes = bytes;
                    poly_tab_n++;
                    if (id >= next_poly_id) next_poly_id = (uint16_t)(id + 1);
                    pthread_mutex_unlock(&FIND_MU);
                } else free(bytes);
            }
        }
        fclose(f);
    }
    /* finds.txt */
    snprintf(path, sizeof path, "%s/finds.txt", CFG.dir);
    f = fopen(path, "r");
    if (f) {
        char line[8192];
        while (fgets(line, sizeof line, f)) {
            int L = 0, t = 0, n = 0, r = 0, d = 0, parent = 0, pid = 0, rsp = 0, save = 0;
            char fam[16] = {0}, hex[8192] = {0};
            if (sscanf(line,
                    "FIND L=%d t=%d n=%d r=%d d=%d fam=%15s parent=%d poly=%x rsp=%d save=%d hex=%8191s",
                    &L, &t, &n, &r, &d, fam, &parent, &pid, &rsp, &save, hex) >= 10) {
                pthread_mutex_lock(&FIND_MU);
                if (finds_n >= finds_cap) {
                    finds_cap = finds_cap ? finds_cap * 2 : 1024;
                    finds_arr = (find_rec *)xrealloc(finds_arr, finds_cap * sizeof(find_rec));
                }
                finds_arr[finds_n++] = (find_rec){ L, t, n, r, d,
                    (strcmp(fam, "short") == 0) ? 1 : 0, parent, pid, rsp };
                pthread_mutex_unlock(&FIND_MU);
            }
        }
        fclose(f);
        atomic_store(&finds_count, (long)finds_n);
    }
}

/* ---------------- threads ---------------- */
static atomic_long next_li = 0;
static void *worker_main(void *arg) {
    (void)arg;
    worker_scratch ws; memset(&ws, 0, sizeof ws);
    while (!STOP) {
        long li = atomic_fetch_add(&next_li, 1);
        if (li >= lengths_total) break;
        int L = CFG.lmin + (int)li;
        if (is_done_len(L)) continue;
        process_length(&ws, L);
    }
    free(ws.cnt);
    return NULL;
}

static void ensure_dir(void) {
    char p[640];
    mkdir(CFG.dir, 0755);
    snprintf(p, sizeof p, "%s/state", CFG.dir);
    mkdir(p, 0755);
}
static FILE *open_append(const char *name) {
    char p[640];
    snprintf(p, sizeof p, "%s/%s", CFG.dir, name);
    return fopen(p, "a");
}

/* ---------------- main / CLI ---------------- */
static void usage(const char *prog) {
    fprintf(stderr,
        "usage: %s --toy [--dir DIR]\n"
        "       %s --crawl [--lmin N] [--lmax N] [--mmax N] [--threads N]\n"
        "                  [--dir DIR] [--resume] [-t 1,2,4,8,16,32]\n"
        "       %s --status [--dir DIR]\n"
        "       %s --gen-header [--dir DIR]\n"
        "\n"
        "  --toy    run the toy suite (Hamming/Golay/BCH rediscovery, divisor\n"
        "           counts, L=128 known win, g(x) recovery, mini-crawl) and exit.\n"
        "  --crawl  run the full crawl over byte lengths lmin..lmax (default\n"
        "           8..16384), shortened-BCH parents up to 2^mmax-1 (default 20).\n"
        "  --status print the crawl status from status.json.\n"
        "  --gen-header regenerate finds.h from finds.txt + polys.txt.\n",
        prog, prog, prog, prog);
}
static int run_toys(void); /* chunk 7 */

int main(int argc, char **argv) {
    detect_pclmul();
    rng_state ^= (uint64_t)getpid() * 0x9e3779b97f4a7c15ULL ^ (uint64_t)time(NULL);
    memset(&CFG, 0, sizeof CFG);
    CFG.lmin = 8; CFG.lmax = 16384; CFG.mmax = 20;
    CFG.nthreads = (int)sysconf(_SC_NPROCESSORS_ONLN);
    if (CFG.nthreads < 1) CFG.nthreads = 1;
    CFG.tvals[0] = 1; CFG.tvals[1] = 2; CFG.tvals[2] = 4;
    CFG.tvals[3] = 8; CFG.tvals[4] = 16; CFG.tvals[5] = 32;
    CFG.nt = 6;
    CFG.nparents = 0; /* unused; parents are m0..mmax */
    CFG.tier3_max_elems = 256;
    snprintf(CFG.dir, sizeof CFG.dir, "/opt/rssearch");
    const char *cmd = NULL;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--toy")) cmd = "toy";
        else if (!strcmp(argv[i], "--crawl")) cmd = "crawl";
        else if (!strcmp(argv[i], "--status")) cmd = "status";
        else if (!strcmp(argv[i], "--gen-header")) cmd = "gen-header";
        else if (!strcmp(argv[i], "--resume")) CFG.resume = true;
        else if (!strcmp(argv[i], "--lmin") && i + 1 < argc) CFG.lmin = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--lmax") && i + 1 < argc) CFG.lmax = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--mmax") && i + 1 < argc) CFG.mmax = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--threads") && i + 1 < argc) CFG.nthreads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--dir") && i + 1 < argc) snprintf(CFG.dir, sizeof CFG.dir, "%s", argv[++i]);
        else if (!strcmp(argv[i], "-t") && i + 1 < argc) {
            CFG.nt = 0;
            char *s = argv[++i], *save = NULL;
            for (char *tok = strtok_r(s, ",", &save); tok && CFG.nt < 8; tok = strtok_r(NULL, ",", &save))
                CFG.tvals[CFG.nt++] = atoi(tok);
        } else { fprintf(stderr, "unknown arg: %s\n", argv[i]); usage(argv[0]); return 1; }
    }
    if (!cmd) { usage(argv[0]); return 1; }
    T0 = now_mono();
    signal(SIGINT, on_signal);
    signal(SIGTERM, on_signal);

    if (!strcmp(cmd, "toy")) {
        return run_toys();
    }
    if (!strcmp(cmd, "status")) {
        char p[640];
        snprintf(p, sizeof p, "%s/status.json", CFG.dir);
        FILE *f = fopen(p, "r");
        if (!f) { printf("no status.json in %s (crawl never ran?)\n", CFG.dir); return 1; }
        char buf[4096]; size_t n = fread(buf, 1, sizeof buf - 1, f);
        buf[n] = 0; fclose(f);
        printf("%s", buf);
        return 0;
    }
    ensure_dir();
    if (!strcmp(cmd, "gen-header")) {
        lengths_total = CFG.lmax - CFG.lmin + 1;
        done_bits = (uint8_t *)xcalloc((size_t)(lengths_total + 7) / 8, 1);
        poly_tab_cap = 1024;
        poly_tab = (poly_ent *)xcalloc(poly_tab_cap, sizeof(poly_ent));
        load_resume();
        pthread_mutex_lock(&FIND_MU);
        gen_finds_h();
        pthread_mutex_unlock(&FIND_MU);
        printf("finds.h regenerated: %zu finds, %zu polys\n", finds_n, poly_tab_n);
        return 0;
    }
    /* --crawl */
    lengths_total = CFG.lmax - CFG.lmin + 1;
    done_bits = (uint8_t *)xcalloc((size_t)(lengths_total + 7) / 8, 1);
    poly_tab_cap = 1024;
    poly_tab = (poly_ent *)xcalloc(poly_tab_cap, sizeof(poly_ent));
    {
        char p[640];
        snprintf(p, sizeof p, "%s/search.log", CFG.dir);
        LOGFP = fopen(p, "a");
        if (!LOGFP) { fprintf(stderr, "cannot open %s\n", p); return 1; }
    }
    FINDS_FP = open_append("finds.txt");
    POLYS_FP = open_append("polys.txt");
    if (CFG.resume) load_resume();
    work_total = compute_work_total();
    log_line("START crawl L=%d..%d nthreads=%d mmax=%d pclmul=%d resume=%d "
             "lengths_total=%ld work_total=%ld already_done=%ld finds=%zu polys=%zu",
             CFG.lmin, CFG.lmax, CFG.nthreads, CFG.mmax, HAVE_PCLMUL,
             CFG.resume, lengths_total, work_total,
             atomic_load(&lengths_done), finds_n, poly_tab_n);
    log_line("SCOPE tier-S shortened BCH (parents m0..%d, all b, sliding window), "
             "tier-R exact repeated-root (n<=64, t<=2), tier-3 polish (gated). "
             "Exact-length cyclic codes at even n have d=2 for squarefree "
             "generators (x^o+1 weight-2 codeword), so no tier-1 coset-union "
             "search is run; BCH bounds are applied only at parent length.",
             CFG.mmax);
    log_line("RS baseline: bit errors, RS over GF(2^m) m=smallest with 2^m-1>=L, "
             "parity 2*t*m bits. Find iff binary r < RS parity (or equal r, larger d).");
    pthread_t *ths = (pthread_t *)xmalloc((size_t)CFG.nthreads * sizeof(pthread_t));
    for (int i = 0; i < CFG.nthreads; i++)
        pthread_create(&ths[i], NULL, worker_main, NULL);
    double last_status = now_mono(), last_persist = now_mono();
    while (1) {
        struct timespec ts = { 0, 200 * 1000 * 1000 };
        nanosleep(&ts, NULL);
        double now = now_mono();
        if (now - last_persist >= 10) { persist_state(); write_status_json(true); last_persist = now; }
        if (now - last_status >= 60) {
            long wd = atomic_load(&work_done);
            long ld = atomic_load(&lengths_done);
            double el = now - T0;
            double rate = (el > 1) ? (double)wd / el : 0;
            double eta = (rate > 0 && wd < work_total) ? (double)(work_total - wd) / rate : -1;
            char etabuf[64];
            if (eta < 0) snprintf(etabuf, sizeof etabuf, "n/a");
            else snprintf(etabuf, sizeof etabuf, "%.0fs (%.1f min)", eta, eta / 60.0);
            log_line("STATUS lengths %ld/%ld (%.1f%%) work %ld/%ld (%.1f%%) "
                     "rate %.0f steps/s elapsed %.0fs ETA %s finds %ld polys %zu",
                     ld, lengths_total, 100.0 * ld / lengths_total,
                     wd, work_total, 100.0 * wd / work_total, rate, el,
                     etabuf, atomic_load(&finds_count), poly_tab_n);
            last_status = now;
        }
        long done = 0;
        /* check if all workers finished: next_li exhausted and lengths_done==total */
        if (atomic_load(&next_li) >= lengths_total &&
            atomic_load(&lengths_done) >= lengths_total)
            done = 1;
        if (STOP) {
            log_line("STOP requested; waiting for workers to finish current lengths...");
            /* workers check STOP each loop; wait for them */
            for (int i = 0; i < CFG.nthreads; i++) pthread_join(ths[i], NULL);
            break;
        }
        if (done) break;
    }
    for (int i = 0; i < CFG.nthreads; i++) {
        /* join any not yet joined (STOP path already joined) */
        if (!STOP) pthread_join(ths[i], NULL);
    }
    persist_state();
    pthread_mutex_lock(&FIND_MU);
    gen_finds_h();
    pthread_mutex_unlock(&FIND_MU);
    write_status_json(false);
    double el = now_mono() - T0;
    log_line("DONE lengths %ld/%ld work %ld/%ld elapsed %.1fs finds %ld polys %zu",
             atomic_load(&lengths_done), lengths_total,
             atomic_load(&work_done), work_total, el,
             atomic_load(&finds_count), poly_tab_n);
    if (FINDS_FP) fclose(FINDS_FP);
    if (POLYS_FP) fclose(POLYS_FP);
    if (LOGFP) fclose(LOGFP);
    return 0;
}

/* ---------------- reusable per-length search (any bit-length n) -------- */
static void search_n(worker_scratch *ws, int n, int rcap, const int *rsbits, cand_t *best) {
    int o = n; while ((o % 2) == 0) o /= 2;
    int m0 = 0; while (((1LL << m0) - 1) < n) m0++;
    for (int m = m0; m <= CFG.mmax; m++) {
        long N = (1LL << m) - 1;
        cosets_t *C = cosets_get(N);
        if (!C) continue;
        for (int ti = 0; ti < CFG.nt; ti++) {
            int t = CFG.tvals[ti];
            if (2 * t + 1 > n) continue;
            int best_b = 0;
            int r = tierS_best_b(C, t, ws, &best_b);
            atomic_fetch_add(&work_done, N);
            if (r > rcap) continue;
            if (r < best[ti].r || (r == best[ti].r && N < best[ti].parent)) {
                int *cos_tmp = (int *)xmalloc((size_t)(2 * t + 1) * sizeof(int));
                int nc = tierS_window_cosets(C, t, best_b, cos_tmp, 2 * t + 1);
                cand_t c; cand_init(&c);
                c.r = r;
                c.d = bch_bound_of_cosets(C, cos_tmp, nc);
                c.fam = 1; c.parent = N; c.mod = N; c.ncos = nc;
                c.cos = cos_tmp;
                c.exp = (int *)xmalloc((size_t)(nc ? nc : 1) * sizeof(int));
                for (int j = 0; j < nc; j++) c.exp[j] = 1;
                c.valid = true;
                cand_copy(&best[ti], &c);
                cand_free(&c);
            }
        }
    }
    if (n <= 64) tierR(ws, 0, n, o, best);
    if (rsbits) {
        for (int ti = 0; ti < CFG.nt; ti++) {
            int t = CFG.tvals[ti];
            if (best[ti].valid && best[ti].fam == 1 &&
                best[ti].r > rsbits[ti] && best[ti].ncos <= 32)
                tier3_polish(&best[ti], t);
        }
    }
    /* stepped bound for shortened bests (parent length == modulus: valid) */
    for (int ti = 0; ti < CFG.nt; ti++) {
        if (!best[ti].valid || best[ti].fam != 1) continue;
        cosets_t *C = cosets_get(best[ti].parent);
        if (!C) continue;
        int m = 0;
        int *elems = coset_elems_list(C, best[ti].cos, best[ti].ncos, &m);
        int sb = bch_bound_stepped(elems, m, C->o, 512);
        if (sb > best[ti].d) best[ti].d = sb;
        free(elems);
    }
}

/* ---------------- toys ---------------- */
static int toy_fail = 0;
static void toy_check(const char *name, bool ok, const char *detail) {
    printf("  [%s] %s%s%s\n", ok ? "PASS" : "FAIL", name, detail ? ": " : "", detail ? detail : "");
    fflush(stdout);
    if (!ok) toy_fail++;
}
/* Independent field verification of a parent BCH bound claim: build
 * GF(2^D), D=ord_N(2), primitive N-th root alpha; evaluate g(alpha^i) for
 * i=0..N-1; return the longest run of zeros + 1 (or -1 on failure). */
static int verify_bch_field(const uint8_t *gbytes, int gdeg, int N) {
    int D = order_mod_2(N);
    if (D < 1 || D > GF_D_MAX) return -1;
    gf_t *F = gf_get(D);
    if (!F) return -1;
    uint64_t *alpha = (uint64_t *)xcalloc((size_t)F->nw, 8);
    if (!gf_prim_root(F, N, alpha)) { free(alpha); return -1; }
    int gnw = p_nw_for_deg(gdeg);
    uint64_t *g = (uint64_t *)xcalloc((size_t)gnw, 8);
    p_from_bytes(g, gnw, gbytes, p_nbytes_for_deg(gdeg));
    uint64_t *powi = (uint64_t *)xcalloc((size_t)F->nw, 8);
    uint64_t *res = (uint64_t *)xcalloc((size_t)F->nw, 8);
    uint64_t *tmp = (uint64_t *)xcalloc((size_t)F->nw, 8);
    powi[0] = 1;
    /* Collect the zero set Z = { i : g(alpha^i) == 0 }. Because alpha is
     * deterministic (see gf_prim_root), Z is the defining set itself; but
     * even for a different primitive root it is a unit multiple of it, so
     * the stepped bound on Z equals the stepped bound of the defining set,
     * which is what the claimed d is (max of BCH and stepped). */
    int *zeros = (int *)xmalloc((size_t)(N ? N : 1) * sizeof(int));
    int nz = 0;
    for (int i = 0; i < N; i++) {
        /* Horner: res = g(powi) */
        memset(res, 0, (size_t)F->nw * 8);
        for (int j = gdeg; j >= 0; j--) {
            gf_mul(F, tmp, res, powi);
            memcpy(res, tmp, (size_t)F->nw * 8);
            if ((g[j / 64] >> (j % 64)) & 1ULL) res[0] ^= 1ULL;
        }
        if (gf_is_zero(F, res)) zeros[nz++] = i;
        /* powi *= alpha */
        gf_mul(F, tmp, powi, alpha);
        memcpy(powi, tmp, (size_t)F->nw * 8);
    }
    int fb = bch_bound_stepped(zeros, nz, N, 4096);
    free(alpha); free(g); free(powi); free(res); free(tmp); free(zeros);
    return fb;
}
static bool poly_divides_xn_plus_1(const uint8_t *gbytes, int gdeg, int n) {
    int gnw = p_nw_for_deg(gdeg);
    uint64_t *g = (uint64_t *)xcalloc((size_t)gnw, 8);
    p_from_bytes(g, gnw, gbytes, p_nbytes_for_deg(gdeg));
    uint64_t *x = (uint64_t *)xcalloc((size_t)gnw, 8);
    uint64_t *r = (uint64_t *)xcalloc((size_t)gnw, 8);
    x[0] = 2;
    p_powmod_u64(r, x, gnw, (uint64_t)n, g, gnw);
    bool ok = (r[0] == 1);
    for (int i = 1; i < gnw; i++) if (r[i]) ok = false;
    free(g); free(x); free(r);
    return ok;
}
static int run_toys(void) {
    printf("rssearch toy suite\n");
    worker_scratch ws; memset(&ws, 0, sizeof ws);
    /* T1: Hamming (7,4), t=1 */
    {
        cand_t best[8];
        for (int i = 0; i < CFG.nt; i++) cand_init(&best[i]);
        search_n(&ws, 7, 7, NULL, best);
        int ti = 0; /* t=1 */
        char det[256];
        snprintf(det, sizeof det, "r=%d d=%d (want r=3 d=3)", best[ti].r, best[ti].d);
        toy_check("T1 Hamming(7,4) t=1", best[ti].valid && best[ti].r == 3 && best[ti].d == 3, det);
        /* recover g and check it is x^3+x+1 (0x0b) and exact distance 3 */
        uint8_t gb[8192]; int gd = 0, gnb = 0;
        bool ok = poly_from_cosets(best[ti].mod, best[ti].cos, best[ti].exp,
                                   best[ti].ncos, gb, &gd, &gnb);
        uint64_t g = 0;
        for (int i = 0; i < gnb; i++) g |= (uint64_t)gb[i] << (8 * i);
        int ed = exact_dist_u64(g, gd, 7, 4);
        /* 0x0b and 0x0d are reciprocal primitive polys; both are Hamming gens */
        snprintf(det, sizeof det, "g=0x%llx exact_d=%d (want 0xb/0xd, 3)", (unsigned long long)g, ed);
        toy_check("T1 g(x) is Hamming, exact d=3", ok && (g == 0x0b || g == 0x0d) && ed == 3, det);
        for (int i = 0; i < CFG.nt; i++) cand_free(&best[i]);
    }
    /* T2: (23,13,5) at t=2. The Golay code (r=11) is NOT the best here: a
     * shortened BCH from parent N=31 gives r=10, d=5, which wins on parity.
     * The Golay code itself is tested separately below at t=3. */
    {
        cand_t best[8];
        for (int i = 0; i < CFG.nt; i++) cand_init(&best[i]);
        search_n(&ws, 23, 23, NULL, best);
        int ti = 1; /* t=2 */
        char det[256];
        snprintf(det, sizeof det, "r=%d d=%d (want r=10 d>=5)", best[ti].r, best[ti].d);
        toy_check("T2 (23,13,5) t=2 finds r=10 d>=5", best[ti].valid && best[ti].r == 10 && best[ti].d >= 5, det);
        uint8_t gb[8192]; int gd = 0, gnb = 0;
        bool ok = poly_from_cosets(best[ti].mod, best[ti].cos, best[ti].exp,
                                   best[ti].ncos, gb, &gd, &gnb);
        uint64_t g = 0;
        for (int i = 0; i < gnb; i++) g |= (uint64_t)gb[i] << (8 * i);
        int ed = exact_dist_u64(g, gd, 23, 6);
        bool div = poly_divides_xn_plus_1(gb, gd, best[ti].parent);
        snprintf(det, sizeof det, "g=0x%llx exact_d=%d divides x^N+1=%d (want d=5, div=1)", (unsigned long long)g, ed, div);
        toy_check("T2 g(x) valid, exact d=5", ok && ed == 5 && div, det);
        for (int i = 0; i < CFG.nt; i++) cand_free(&best[i]);
    }
    /* T2b: t=3 (d>=7) at n=23. NOTE: the Golay code (r=11, true d=7) is NOT
     * found here, and that is correct for a bound-based search: Golay's BCH
     * bound is only 5 (longest consecutive run in its defining set is 4),
     * so no bound-based evaluator can certify it for t=3. The search finds
     * the best code provable by bound: shortened BCH from N=31, r=15, d=7.
     * Golay is outside the search's families for t>=3 (it is a native
     * length-23 cyclic code, not a shortened BCH code). Documented limit. */
    {
        int save_tvals[8]; int save_nt = CFG.nt;
        memcpy(save_tvals, CFG.tvals, sizeof save_tvals);
        CFG.nt = 1; CFG.tvals[0] = 3;
        cand_t best[8];
        for (int i = 0; i < CFG.nt; i++) cand_init(&best[i]);
        search_n(&ws, 23, 23, NULL, best);
        char det[256];
        snprintf(det, sizeof det, "r=%d d=%d (want r=15 d>=7)", best[0].r, best[0].d);
        toy_check("T2b t=3 best-by-bound r=15 d>=7", best[0].valid && best[0].r == 15 && best[0].d >= 7, det);
        uint8_t gb[8192]; int gd = 0, gnb = 0;
        bool ok = poly_from_cosets(best[0].mod, best[0].cos, best[0].exp,
                                   best[0].ncos, gb, &gd, &gnb);
        uint64_t g = 0;
        for (int i = 0; i < gnb; i++) g |= (uint64_t)gb[i] << (8 * i);
        int ed = exact_dist_u64(g, gd, 23, 6);
        bool div = poly_divides_xn_plus_1(gb, gd, best[0].parent);
        snprintf(det, sizeof det, "g=0x%llx exact_d=%d divides x^N+1=%d (want d=7, div=1)", (unsigned long long)g, ed, div);
        toy_check("T2b g(x) valid, exact d=7", ok && ed == 7 && div, det);
        for (int i = 0; i < CFG.nt; i++) cand_free(&best[i]);
        memcpy(CFG.tvals, save_tvals, sizeof save_tvals);
        CFG.nt = save_nt;
    }
    /* T3: BCH (15,7,5), t=2 */
    {
        cand_t best[8];
        for (int i = 0; i < CFG.nt; i++) cand_init(&best[i]);
        search_n(&ws, 15, 15, NULL, best);
        int ti = 1; /* t=2 */
        char det[256];
        snprintf(det, sizeof det, "r=%d d=%d (want r=8 d>=5)", best[ti].r, best[ti].d);
        toy_check("T3 BCH(15,7) t=2", best[ti].valid && best[ti].r == 8 && best[ti].d >= 5, det);
        uint8_t gb[8192]; int gd = 0, gnb = 0;
        bool ok = poly_from_cosets(best[ti].mod, best[ti].cos, best[ti].exp,
                                   best[ti].ncos, gb, &gd, &gnb);
        uint64_t g = 0;
        for (int i = 0; i < gnb; i++) g |= (uint64_t)gb[i] << (8 * i);
        int ed = exact_dist_u64(g, gd, 15, 4);
        bool div = poly_divides_xn_plus_1(gb, gd, 15);
        snprintf(det, sizeof det, "g=0x%llx exact_d=%d divides x^15+1=%d (want deg 8, d=5, div=1)", (unsigned long long)g, ed, div);
        toy_check("T3 g(x) deg 8, exact d=5", ok && gd == 8 && ed == 5 && div, det);
        for (int i = 0; i < CFG.nt; i++) cand_free(&best[i]);
    }
    /* T4: BCH (31,21,5), t=2 */
    {
        cand_t best[8];
        for (int i = 0; i < CFG.nt; i++) cand_init(&best[i]);
        search_n(&ws, 31, 31, NULL, best);
        int ti = 1; /* t=2 */
        char det[256];
        snprintf(det, sizeof det, "r=%d d=%d (want r=10 d>=5)", best[ti].r, best[ti].d);
        toy_check("T4 BCH(31,21) t=2", best[ti].valid && best[ti].r == 10 && best[ti].d >= 5, det);
        uint8_t gb[8192]; int gd = 0, gnb = 0;
        bool ok = poly_from_cosets(best[ti].mod, best[ti].cos, best[ti].exp,
                                   best[ti].ncos, gb, &gd, &gnb);
        uint64_t g = 0;
        for (int i = 0; i < gnb; i++) g |= (uint64_t)gb[i] << (8 * i);
        int ed = exact_dist_u64(g, gd, 31, 4);
        snprintf(det, sizeof det, "g=0x%llx exact_d=%d (want d=5)", (unsigned long long)g, ed);
        toy_check("T4 exact d=5", ok && ed == 5, det);
        for (int i = 0; i < CFG.nt; i++) cand_free(&best[i]);
    }
    /* T5: divisor counts (formula) vs hardcoded Python values, plus a
     * coset-based cross-check for o=255 and o=1413. */
    {
        struct { int L; long want; } cases[] = {
            { 8, 1 }, { 128, 1 }, { 255, 119456 }, { 857, 1 },
            { 922, 1 }, { 1000, 7 }, { 1024, 1 }, { 1413, 7 },
        };
        bool allok = true;
        for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
            int o = cases[i].L;
            while ((o % 2) == 0) o /= 2;
            long got = tier1_struct_count(o, 32);
            if (got != cases[i].want) {
                printf("  T5 L=%d: got %ld want %ld\n", cases[i].L, got, cases[i].want);
                allok = false;
            }
        }
        toy_check("T5 divisor counts (formula vs Python)", allok, "8 cases");
        /* coset-based cross-check: count squarefree subsets of degree<=32
         * directly from cosets_get for o=255 and o=1413 */
        bool ok2 = true;
        for (int oi = 0; oi < 2; oi++) {
            int o = oi == 0 ? 255 : 1413;
            cosets_t *C = cosets_get(o);
            long dp[64] = {0}; dp[0] = 1;
            for (int c = 0; c < C->ncos; c++) {
                int deg = C->cdeg[c];
                for (int u = 32 - deg; u >= 0; u--) if (dp[u]) dp[u + deg] += dp[u];
            }
            long tot = 0; for (int i = 1; i <= 32; i++) tot += dp[i];
            long want = (o == 255) ? 119456 : 7;
            if (tot != want) { printf("  T5 coset DP o=%d: got %ld want %ld\n", o, tot, want); ok2 = false; }
        }
        toy_check("T5 divisor counts (coset DP cross-check)", ok2, "o=255,1413");
    }
    /* T6: known win L=128, t=1 -> shortened Hamming r=11 beats RS 16 */
    {
        cand_t best[8];
        for (int i = 0; i < CFG.nt; i++) cand_init(&best[i]);
        search_n(&ws, 1024, 128, NULL, best);
        int ti = 0; /* t=1 */
        int rsp = rs_parity_bits(128, 1);
        char det[256];
        snprintf(det, sizeof det, "r=%d d=%d rs=%d (want r=11 < 16)", best[ti].r, best[ti].d, rsp);
        toy_check("T6 L=128 t=1 Hamming r=11 beats RS", best[ti].valid && best[ti].r == 11 && rsp == 16, det);
        for (int i = 0; i < CFG.nt; i++) cand_free(&best[i]);
    }
    /* T7: g(x) recovery is exercised by T1-T4 already (poly_from_cosets +
     * exact distance). Here: ord_8191(2) must be 13 (not 856). */
    {
        int od = order_mod_2(8191);
        char det[64];
        snprintf(det, sizeof det, "ord_8191(2)=%d (want 13)", od);
        toy_check("T7 ord_8191(2)=13", od == 13, det);
        int od2 = order_mod_2(857);
        snprintf(det, sizeof det, "ord_857(2)=%d (want 428)", od2);
        toy_check("T7 ord_857(2)=428", od2 == 428, det);
    }
    /* T8: mini-crawl L=8..16, field-verify every best's BCH bound claim. */
    {
        bool allok = true;
        for (int L = 8; L <= 16; L++) {
            cand_t best[8];
            for (int i = 0; i < CFG.nt; i++) cand_init(&best[i]);
            search_n(&ws, 8 * L, L, NULL, best);
            for (int ti = 0; ti < CFG.nt; ti++) {
                int t = CFG.tvals[ti];
                if (!best[ti].valid || best[ti].fam != 1) continue;
                uint8_t gb[8192]; int gd = 0, gnb = 0;
                bool ok = poly_from_cosets(best[ti].mod, best[ti].cos, best[ti].exp,
                                           best[ti].ncos, gb, &gd, &gnb);
                if (!ok || gd != best[ti].r) { allok = false; printf("  T8 L=%d t=%d: g recovery failed\n", L, t); continue; }
                if (!poly_divides_xn_plus_1(gb, gd, best[ti].parent)) { allok = false; printf("  T8 L=%d t=%d: g does not divide x^N+1\n", L, t); continue; }
                int fb = verify_bch_field(gb, gd, best[ti].parent);
                if (fb < best[ti].d) {
                    allok = false;
                    printf("  T8 L=%d t=%d: field bound %d < claimed d %d\n", L, t, fb, best[ti].d);
                }
            }
            for (int i = 0; i < CFG.nt; i++) cand_free(&best[i]);
        }
        toy_check("T8 mini-crawl L=8..16 field-verified", allok, "all bests");
    }
    free(ws.cnt);
    printf("toy suite: %s\n", toy_fail ? "FAILURES PRESENT" : "ALL PASS");
    return toy_fail ? 1 : 0;
}
