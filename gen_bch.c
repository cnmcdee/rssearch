/* gen_bch.c -- direct narrow-sense primitive BCH generator polynomials.
 *
 * Orbit-only construction (no O(N) scan): for each (m,t) walk ONLY the
 * cyclotomic cosets of the odd residues 1,3,...,2t-1 under *2 mod N=2^m-1,
 * take each coset's minimal polynomial over GF(2^m), multiply them over GF(2).
 * Field GF(2^m) = GF(2)[x]/(P), P a primitive polynomial of degree m.
 * Elements are uint64_t arrays (5 words: field elements are < 2^m, but P
 * itself has bit m set, so m=256 needs a 5th word); shift-and-xor multiply.
 *
 * Modes:
 *   gen_bch single m t [prim_hex] [factors_file]
 *       one (m,t); prim_hex (LSB-first hex, as in finds.h) forces P.
 *   gen_bch verify
 *       reproduce m=18 (polys.txt ids 0035-003a) and m=21 (modified-rssearch
 *       values) for all 6 t, using each m's t=1 hex as P; PASS/FAIL per row.
 *   gen_bch sweep lo hi factors_file csv_out
 *       m=lo..hi, t in {1,2,4,8,16,32}; appends CSV rows; progress on stderr.
 *
 * Factors file (text, one line per m):
 *   m complete_flag nprimes p_hex ...
 * p_hex is the prime in plain hex (MSB first, no 0x), any size <= 256 bits.
 * complete_flag=1 means the distinct prime factors of 2^m-1 are complete;
 * 0 means only the known ones are listed -> P is "probable-primitive".
 */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <ctype.h>
#include <time.h>

#define MAXM 256
#define FW 5                 /* field words: 5*64 = 320 bits (P needs bit m) */
#define GW 136               /* g(x) words: 136*64 = 8704 bits > 8192 */
#define MAXPRIMES 64

typedef uint64_t fe[FW];     /* GF(2^m) element, bit i = coeff of x^i */
typedef uint64_t bw[GW];     /* binary polynomial, bit i = coeff of x^i */

static const fe FE_X = {2, 0, 0, 0, 0};
static const fe FE_ONE = {1, 0, 0, 0, 0};

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

/* ---------- small bigint helpers (LE uint64 arrays, FW words) ---------- */
static int bi_bits(const uint64_t *a, int nw) {
    for (int i = nw - 1; i >= 0; i--)
        if (a[i]) return i * 64 + 64 - __builtin_clzll(a[i]);
    return 0;
}
static int bi_cmp(const uint64_t *a, const uint64_t *b, int nw) {
    for (int i = nw - 1; i >= 0; i--) {
        if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
    }
    return 0;
}
/* d = a - b, assumes a >= b */
static void bi_sub(uint64_t *d, const uint64_t *a, const uint64_t *b, int nw) {
    uint64_t borrow = 0;
    for (int i = 0; i < nw; i++) {
        __uint128_t cur = (__uint128_t)a[i] - b[i] - borrow;
        d[i] = (uint64_t)cur;
        borrow = (cur >> 64) ? 1 : 0;
    }
}
/* quotient = (2^m - 1) / p, p a big int of FW words (p > 1). Bit-by-bit long
 * division; m <= 256 so at most 256 steps of FW-word compare/subtract. */
static void bi_div_Nminus1_by(const uint64_t *p, int m, uint64_t *q) {
    /* dividend N = 2^m - 1: bit i set for i < m */
    uint64_t rem[FW] = {0};
    memset(q, 0, FW * sizeof(uint64_t));
    for (int i = m - 1; i >= 0; i--) {
        /* rem = 2*rem + bit_i(N) = 2*rem + 1 */
        uint64_t carry = 1;
        for (int w = 0; w < FW; w++) {
            uint64_t nc = rem[w] >> 63;
            rem[w] = (rem[w] << 1) | carry;
            carry = nc;
        }
        if (bi_cmp(rem, p, FW) >= 0) {
            bi_sub(rem, rem, p, FW);
            q[i / 64] |= 1ULL << (i % 64);
        }
    }
}

/* ---------- GF(2^m) arithmetic mod P (P: fe, degree m) ---------- */
static void fe_mul(const fe a, const fe b, const fe P, int m, fe r) {
    /* carryless multiply into 8-word accumulator, then reduce */
    uint64_t acc[8] = {0};
    for (int i = 0; i < m; i++) {
        if ((b[i / 64] >> (i % 64)) & 1ULL) {
            int wshift = i / 64, bshift = i % 64;
            uint64_t carry = 0;
            for (int w = 0; w < FW; w++) {
                int t = w + wshift;
                if (t >= 8) break;
                uint64_t v = (a[w] << bshift) | carry;
                acc[t] ^= v;
                carry = bshift ? (a[w] >> (64 - bshift)) : 0;
            }
            if (wshift + FW < 8 && carry) acc[wshift + FW] ^= carry;
        }
    }
    /* reduce: for i = 2m-2 .. m: if bit i set, acc ^= P << (i-m).
     * P<<(i-m) has its top bit at i, so this clears bit i. */
    for (int i = 2 * m - 2; i >= m; i--) {
        if ((acc[i / 64] >> (i % 64)) & 1ULL) {
            int sh = i - m;
            int wshift = sh / 64, bshift = sh % 64;
            uint64_t carry = 0;
            for (int w = 0; w < FW; w++) {
                int t = w + wshift;
                if (t >= 8) break;
                uint64_t v = (P[w] << bshift) | carry;
                acc[t] ^= v;
                carry = bshift ? (P[w] >> (64 - bshift)) : 0;
            }
        }
    }
    memcpy(r, acc, FW * sizeof(uint64_t));
    int top = (m + 63) / 64;
    for (int w = top; w < FW; w++) r[w] = 0;
}
static void fe_sqr(const fe a, const fe P, int m, fe r) { fe_mul(a, a, P, m, r); }

/* r = base^e mod P; e is a big int of FW words */
static void fe_pow(const fe base, const uint64_t *e, const fe P, int m, fe r) {
    fe res = {0}, cur;
    res[0] = 1;
    memcpy(cur, base, sizeof(fe));
    int nb = bi_bits(e, FW);
    for (int i = 0; i < nb; i++) {
        if ((e[i / 64] >> (i % 64)) & 1ULL) {
            fe t; fe_mul(res, cur, P, m, t); memcpy(res, t, sizeof(fe));
        }
        if (i + 1 < nb) { fe t; fe_sqr(cur, P, m, t); memcpy(cur, t, sizeof(fe)); }
    }
    memcpy(r, res, sizeof(fe));
}
/* r = x^(2^k) mod P by repeated squaring */
static void fe_pow_x_2k(int k, const fe P, int m, fe r) {
    fe cur;
    memcpy(cur, FE_X, sizeof(fe));
    for (int i = 0; i < k; i++) { fe t; fe_sqr(cur, P, m, t); memcpy(cur, t, sizeof(fe)); }
    memcpy(r, cur, sizeof(fe));
}

/* ---------- binary polynomials (degree <= 256, FW words) ---------- */
static int poly_deg(const fe a) {
    for (int i = FW - 1; i >= 0; i--)
        if (a[i]) return i * 64 + 64 - __builtin_clzll(a[i]) - 1;
    return -1;
}
static void poly_mod(fe r, const fe a, const fe b) {
    /* r = a mod b (binary polynomials) */
    fe t; memcpy(t, a, sizeof(fe));
    int db = poly_deg(b);
    if (db < 0) { memset(r, 0, sizeof(fe)); return; }
    int dt;
    while ((dt = poly_deg(t)) >= db && dt >= 0) {
        int sh = dt - db;
        for (int w = 0; w < FW; w++) {
            uint64_t v = 0;
            int src = w - sh / 64;
            if (src >= 0 && src < FW) {
                v = b[src] << (sh % 64);
                if ((sh % 64) && src > 0) v |= b[src - 1] >> (64 - (sh % 64));
            }
            t[w] ^= v;
        }
    }
    memcpy(r, t, sizeof(fe));
}
static int poly_gcd_is_one(const fe a, const fe b) {
    fe u, v, t;
    memcpy(u, a, sizeof(fe)); memcpy(v, b, sizeof(fe));
    while (poly_deg(v) >= 0) {
        poly_mod(t, u, v);
        memcpy(u, v, sizeof(fe)); memcpy(v, t, sizeof(fe));
    }
    return poly_deg(u) == 0;   /* gcd == 1 */
}

/* ---------- primitivity ---------- */
static int prime_divisors_small(int m, int *qs) {
    int n = 0, t = m;
    for (int p = 2; p * p <= t; p++) {
        if (t % p == 0) { qs[n++] = p; while (t % p == 0) t /= p; }
    }
    if (t > 1) qs[n++] = t;
    return n;
}

/* P irreducible? x^(2^m)==x mod P and gcd(x^(2^(m/q))-x, P)==1 for q|m prime */
static int is_irreducible(const fe P, int m) {
    fe h;
    fe_pow_x_2k(m, P, m, h);
    if (memcmp(h, FE_X, sizeof(fe)) != 0) return 0;
    int qs[16];
    int nq = prime_divisors_small(m, qs);
    for (int i = 0; i < nq; i++) {
        fe_pow_x_2k(m / qs[i], P, m, h);
        h[0] ^= 2;   /* h - x in char 2 */
        if (!poly_gcd_is_one(h, P)) return 0;
    }
    return 1;
}

/* P primitive? irreducible and x^((2^m-1)/p) != 1 mod P for every prime p|N.
 * primes: array of big ints (FW words each), nprimes of them. */
static int is_primitive(const fe P, int m, const uint64_t *primes, int nprimes) {
    if (!is_irreducible(P, m)) return 0;
    for (int i = 0; i < nprimes; i++) {
        uint64_t e[FW];
        bi_div_Nminus1_by(primes + (size_t)i * FW, m, e);
        fe h; fe_pow(FE_X, e, P, m, h);
        if (memcmp(h, FE_ONE, sizeof(fe)) == 0) return 0;
    }
    return 1;
}

/* ---------- deterministic RNG (xorshift64*) ---------- */
static uint64_t rng_state;
static uint64_t rng_next(void) {
    uint64_t x = rng_state;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    rng_state = x;
    return x * 0x2545F4914F6CDD1DULL;
}
static int rng_below(int n) { return (int)(rng_next() % (uint64_t)n); }

/* find a primitive poly of degree m. Tries trinomials, then random
 * pentanomials, then random heptanomials. Returns 1 on success. */
static int find_primitive(int m, const uint64_t *primes, int nprimes,
                          fe Pout, long *tries_out) {
    long tries = 0;
    fe P;
    /* trinomials x^m + x^k + 1 */
    for (int k = 1; k < m; k++) {
        memset(P, 0, sizeof(fe));
        P[m / 64] |= 1ULL << (m % 64);
        P[k / 64] |= 1ULL << (k % 64);
        P[0] |= 1ULL;
        tries++;
        if (is_primitive(P, m, primes, nprimes)) {
            memcpy(Pout, P, sizeof(fe)); *tries_out = tries; return 1;
        }
    }
    rng_state = 0x9E3779B97F4A7C15ULL ^ (0xA0761D6478BD642FULL * (uint64_t)m);
    for (int nterms = 5; nterms <= 7; nterms += 2) {
        long cap = (nterms == 5) ? 200000L : 100000L;
        for (long it = 0; it < cap; it++) {
            memset(P, 0, sizeof(fe));
            P[m / 64] |= 1ULL << (m % 64);
            P[0] |= 1ULL;
            int need = nterms - 2, picked = 0, guard = 0;
            while (picked < need && guard++ < 1000) {
                int k = 1 + rng_below(m - 1);
                if ((P[k / 64] >> (k % 64)) & 1ULL) continue;
                P[k / 64] |= 1ULL << (k % 64);
                picked++;
            }
            if (picked < need) continue;
            tries++;
            if (is_primitive(P, m, primes, nprimes)) {
                memcpy(Pout, P, sizeof(fe)); *tries_out = tries; return 1;
            }
        }
    }
    *tries_out = tries;
    return 0;
}

/* ---------- narrow-sense generator ---------- */
/* double a residue mod N = 2^m - 1 (value < N, FW words).
 * 2x >= 2^m iff old bit m-1 set; then 2x - N = (2x mod 2^m) + 1. */
static void res_double(uint64_t *a, int m) {
    int overflow = (a[(m - 1) / 64] >> ((m - 1) % 64)) & 1ULL;
    uint64_t carry = 0;
    for (int w = 0; w < FW; w++) {
        uint64_t nc = a[w] >> 63;
        a[w] = (a[w] << 1) | carry;
        carry = nc;
    }
    int top = (m + 63) / 64;
    if (m % 64) a[top - 1] &= (1ULL << (m % 64)) - 1;
    for (int w = top; w < FW; w++) a[w] = 0;
    if (overflow) {
        uint64_t c = 1;
        for (int w = 0; w < FW && c; w++) {
            uint64_t s = a[w] + c;
            c = (s < a[w]) ? 1 : 0;
            a[w] = s;
        }
    }
}

/* binary poly multiply: r = a*b over GF(2); degrees da, db */
static void bw_mul(const bw a, int da, const bw b, int db, bw r) {
    memset(r, 0, GW * sizeof(uint64_t));
    for (int i = 0; i <= db; i++) {
        if ((b[i / 64] >> (i % 64)) & 1ULL) {
            int wshift = i / 64, bshift = i % 64;
            uint64_t carry = 0;
            for (int w = 0; w <= da / 64; w++) {
                int t = w + wshift;
                if (t >= GW) break;
                uint64_t v = (a[w] << bshift) | carry;
                r[t] ^= v;
                carry = bshift ? (a[w] >> (64 - bshift)) : 0;
            }
            if (carry) {
                int t = (da / 64) + wshift + 1;
                if (t < GW) r[t] ^= carry;
            }
        }
    }
}
static int bw_deg(const bw a) {
    for (int i = GW - 1; i >= 0; i--)
        if (a[i]) return i * 64 + 64 - __builtin_clzll(a[i]) - 1;
    return -1;
}

/* minima of the distinct cosets, kept across calls within one process run */
static uint64_t g_minima[32][FW];

/* g(x) for (m,t); returns degree r, g in bits. Also returns ncosets. */
static int narrow_g(int m, int t, const fe P, bw g, int *ncos_out) {
    /* distinct cosets of odd residues 1,3,...,2t-1 */
    int ncos = 0;
    int osz[32];
    for (int a = 1; a < 2 * t; a += 2) {
        uint64_t cur[FW] = {0}, start[FW] = {0};
        cur[0] = (uint64_t)a; start[0] = (uint64_t)a;
        uint64_t minv[FW];
        memcpy(minv, cur, sizeof(minv));
        int n = 0;
        while (1) {
            if (bi_cmp(cur, minv, FW) < 0) memcpy(minv, cur, sizeof(minv));
            n++;
            res_double(cur, m);
            if (memcmp(cur, start, sizeof(uint64_t) * FW) == 0) break;
            if (n >= MAXM) { fprintf(stderr, "orbit overflow m=%d a=%d\n", m, a); exit(1); }
        }
        int dup = 0;
        for (int i = 0; i < ncos; i++)
            if (memcmp(g_minima[i], minv, sizeof(minv)) == 0) dup = 1;
        if (dup) continue;
        memcpy(g_minima[ncos], minv, sizeof(minv));
        osz[ncos] = n;
        ncos++;
    }
    /* g = product of minpolys */
    bw gg; memset(gg, 0, sizeof(bw)); gg[0] = 1;
    int dg = 0;
    for (int c = 0; c < ncos; c++) {
        int s_orb = osz[c];
        /* betas: alpha^(s*2^j), s = min of orbit = g_minima[c];
         * e starts at s, doubles (mod N) each step */
        uint64_t e[FW];
        memcpy(e, g_minima[c], sizeof(e));
        fe coef[MAXM + 1];
        int dc = 0;
        memset(coef, 0, sizeof(coef));
        coef[0][0] = 1;
        for (int j = 0; j < s_orb; j++) {
            fe beta;
            fe_pow(FE_X, e, P, m, beta);
            /* multiply coef by (X + beta) */
            fe ncoef[MAXM + 1];
            memset(ncoef, 0, sizeof(ncoef));
            for (int i = 0; i <= dc + 1; i++) {
                fe t1 = {0}, t2 = {0};
                if (i <= dc) fe_mul(coef[i], beta, P, m, t1);
                if (i > 0) memcpy(t2, coef[i - 1], sizeof(fe));
                for (int w = 0; w < FW; w++) ncoef[i][w] = t1[w] ^ t2[w];
            }
            dc++;
            memcpy(coef, ncoef, sizeof(coef));
            res_double(e, m);
        }
        /* minpoly must be binary: extract bits */
        bw mp; memset(mp, 0, sizeof(bw));
        int dm = -1;
        for (int i = 0; i <= dc; i++) {
            if (coef[i][0] == 1 && coef[i][1] == 0 && coef[i][2] == 0 &&
                coef[i][3] == 0 && coef[i][4] == 0) {
                mp[i / 64] |= 1ULL << (i % 64);
                dm = i;
            } else if (coef[i][0] || coef[i][1] || coef[i][2] || coef[i][3] || coef[i][4]) {
                fprintf(stderr, "non-binary minpoly coeff m=%d t=%d coset=%d i=%d\n",
                        m, t, c, i);
                exit(1);
            }
        }
        bw ng;
        bw_mul(gg, dg, mp, dm, ng);
        memcpy(gg, ng, sizeof(bw));
        dg += dm;
    }
    memcpy(g, gg, sizeof(bw));
    *ncos_out = ncos;
    return bw_deg(gg);
}

/* ---------- hex / decimal helpers ---------- */
/* parse LSB-first hex: byte i (2 hex chars) = bits 8i..8i+7. */
static void parse_hex_lsb(const char *s, uint64_t *out, int maxwords) {
    memset(out, 0, maxwords * sizeof(uint64_t));
    int len = strlen(s), nbytes = (len + 1) / 2;
    for (int i = 0; i < nbytes; i++) {
        char c0 = s[2 * i], c1 = (2 * i + 1 < len) ? s[2 * i + 1] : '0';
        int hi = isdigit((unsigned char)c0) ? c0 - '0' : (tolower((unsigned char)c0) - 'a' + 10);
        int lo = isdigit((unsigned char)c1) ? c1 - '0' : (tolower((unsigned char)c1) - 'a' + 10);
        int byte = hi * 16 + lo;
        int bit = 8 * i;
        out[bit / 64] |= (uint64_t)byte << (bit % 64);
    }
}
/* LSB-first hex string of a bit array (nbits bits), malloc'd */
static char *to_hex_lsb(const uint64_t *a, int nbits) {
    int nbytes = (nbits + 7) / 8;
    char *s = malloc(2 * nbytes + 1);
    static const char *H = "0123456789abcdef";
    for (int i = 0; i < nbytes; i++) {
        int bit = 8 * i;
        int byte = (int)((a[bit / 64] >> (bit % 64)) & 0xffULL);
        s[2 * i] = H[byte >> 4]; s[2 * i + 1] = H[byte & 15];
    }
    s[2 * nbytes] = 0;
    return s;
}
/* decimal string of 2^m - 1, malloc'd */
static char *dec_Nminus1(int m) {
    uint32_t d[16] = {1}; int nd = 1;
    for (int i = 0; i < m; i++) {
        uint64_t c = 0;
        for (int j = 0; j < nd; j++) { uint64_t v = (uint64_t)d[j] * 2 + c; d[j] = v % 1000000000U; c = v / 1000000000U; }
        if (c) d[nd++] = (uint32_t)c;
    }
    d[0] -= 1;   /* 2^m - 1; lowest limb is nonzero (2^m not divisible by 5^9) */
    char *s = malloc(nd * 9 + 2);
    int pos = 0;
    pos += sprintf(s + pos, "%u", d[nd - 1]);
    for (int j = nd - 2; j >= 0; j--) pos += sprintf(s + pos, "%09u", d[j]);
    return s;
}
/* parse plain MSB-first hex into FW words (LE). Returns 1 on success. */
static int parse_hex_msb(const char *s, uint64_t *out) {
    memset(out, 0, FW * sizeof(uint64_t));
    int len = strlen(s);
    if (len == 0 || len > 64) return 0;
    int bit = 0;
    for (int i = len - 1; i >= 0; i--) {
        char c = s[i];
        int v = isdigit((unsigned char)c) ? c - '0' : (tolower((unsigned char)c) - 'a' + 10);
        if (v < 0 || v > 15) return 0;
        out[bit / 64] |= (uint64_t)v << (bit % 64);
        bit += 4;
    }
    return 1;
}

/* ---------- factors file ---------- */
static int load_factors(const char *path, int m, uint64_t *primes, int *complete_out) {
    FILE *f = fopen(path, "r");
    if (!f) return -1;
    char line[8192];
    int found = -1;
    while (fgets(line, sizeof(line), f)) {
        int mm, comp, np;
        if (sscanf(line, "%d %d %d", &mm, &comp, &np) != 3) continue;
        if (mm != m) continue;
        char *p = line;
        for (int k = 0; k < 3; k++) { while (*p && !isspace((unsigned char)*p)) p++; while (*p && isspace((unsigned char)*p)) p++; }
        int ok = 1;
        for (int i = 0; i < np; i++) {
            char tok[128]; int ti = 0;
            while (*p && !isspace((unsigned char)*p) && ti < 120) tok[ti++] = *p++;
            tok[ti] = 0;
            while (*p && isspace((unsigned char)*p)) p++;
            if (!parse_hex_msb(tok, primes + (size_t)i * FW)) ok = 0;
        }
        *complete_out = comp;
        found = ok ? np : -2;
        break;
    }
    fclose(f);
    return found;
}

/* RS baseline: m_RS = smallest k with 2^k - 1 >= floor((2^m-1)/8) */
static int rs_m(int m) {
    uint64_t L[FW] = {0};
    for (int i = 0; i < m - 3; i++) L[i / 64] |= 1ULL << (i % 64);
    for (int k = 1; k <= m; k++) {
        uint64_t two_k_1[FW] = {0};
        for (int i = 0; i < k; i++) two_k_1[i / 64] |= 1ULL << (i % 64);
        if (bi_cmp(two_k_1, L, FW) >= 0) return k;
    }
    return m;
}

/* ---------- expected verification data ---------- */
static const char *exp18[6] = {
    "cff004",
    "1108139d1b",
    "9178324736002dfdc101",
    "41b8cf7fa2c8b959848b3fb06b3cb7d2475f01",
    "7da99ef844c1cc28a86c18a00e35ab8cbf387d421822bf1c17a4c67979accd5991cec2bd01",
    "bd1153c48f5ea88e8fd79d3fa0512406e2ef28951add2d3f7f7f329afdca7a842014e54ed7a55b184d5046f712fa89429bad6edba543c059bee559586eaccbc7ee10312480bad4b301"
};
static const char *exp21[6] = {
    "8f8230",
    "0d26009cac04",
    "379583a084558d8cb1321c",
    "a3fb5c65ecde67c431aac86b7676e39ad028bab98301",
    "23a37fd36b4b284b0ee76ba573c3a811f25942e884cddc17d6f45ee21f44a0740c3c9275d3d42b91e41a01",
    "6579dff16c87ad50e1dfa2f92a12d85a46ed565df57d79f7f2897478fd74a9c1f8ed7e310dabcf80526e4639b056c70ad08e80af12bd846a7f8e8681869e86341dd7589c4e18965f8a4f57878d49791e112552ba01"
};
static const int tvals[6] = {1, 2, 4, 8, 16, 32};

static int verify_one(int m, const char *prim_hex, const char **exp) {
    fe P;
    memset(P, 0, sizeof(fe));
    parse_hex_lsb(prim_hex, P, FW);
    int allok = 1;
    for (int i = 0; i < 6; i++) {
        bw g; int ncos;
        double t0 = now_s();
        int r = narrow_g(m, tvals[i], P, g, &ncos);
        double dt = now_s() - t0;
        char *hex = to_hex_lsb(g, r + 1);
        int ok = strcmp(hex, exp[i]) == 0;
        int rok = (r == tvals[i] * m);
        printf("m=%d t=%2d r=%4d (expect %4d) ncos=%d hex_match=%s %s  %.3fs\n",
               m, tvals[i], r, tvals[i] * m, ncos, ok ? "YES" : "NO",
               rok ? "" : "R-MISMATCH", dt);
        if (!ok) { printf("  got: %s\n  exp: %s\n", hex, exp[i]); allok = 0; }
        if (!rok) allok = 0;
        free(hex);
    }
    return allok;
}

int main(int argc, char **argv) {
    if (argc >= 2 && strcmp(argv[1], "verify") == 0) {
        printf("== m=18 (P = t=1 poly cff004) ==\n");
        int ok18 = verify_one(18, exp18[0], exp18);
        printf("== m=21 (P = t=1 poly 8f8230) ==\n");
        int ok21 = verify_one(21, exp21[0], exp21);
        printf("VERIFY m=18: %s   m=21: %s\n", ok18 ? "PASS" : "FAIL", ok21 ? "PASS" : "FAIL");
        return (ok18 && ok21) ? 0 : 1;
    }
    if (argc >= 2 && strcmp(argv[1], "checkprim") == 0) {
        if (argc < 5) { fprintf(stderr, "usage: checkprim m prim_hex factors\n"); return 2; }
        int m = atoi(argv[2]);
        fe P;
        memset(P, 0, sizeof(fe));
        parse_hex_lsb(argv[3], P, FW);
        uint64_t primes[MAXPRIMES * FW];
        int complete = 0;
        int nprimes = load_factors(argv[4], m, primes, &complete);
        if (nprimes < 0) { fprintf(stderr, "no factors for m=%d\n", m); return 1; }
        double t0 = now_s();
        int ok = is_primitive(P, m, primes, nprimes);
        printf("m=%d prim=%s %s (complete=%d, %.2fs)\n",
               m, argv[3], ok ? "PRIMITIVE" : "NOT-PRIMITIVE", complete, now_s() - t0);
        return ok ? 0 : 1;
    }
    if (argc >= 2 && strcmp(argv[1], "single") == 0) {
        if (argc < 4) { fprintf(stderr, "usage: single m t [prim_hex] [factors]\n"); return 2; }
        int m = atoi(argv[2]), t = atoi(argv[3]);
        fe P;
        memset(P, 0, sizeof(fe));
        int have_prim = 0;
        const char *fpath = "factors.txt";
        if (argc >= 5) {
            /* argv[4]: a hex string -> primitive poly; an existing file -> factors */
            FILE *probe = fopen(argv[4], "r");
            if (probe) { fclose(probe); fpath = argv[4]; }
            else { parse_hex_lsb(argv[4], P, FW); have_prim = 1; }
        }
        if (argc >= 6) fpath = argv[5];
        uint64_t primes[MAXPRIMES * FW];
        int nprimes = 0, complete = 0;
        if (!have_prim) {
            nprimes = load_factors(fpath, m, primes, &complete);
            if (nprimes < 0) { fprintf(stderr, "no factors for m=%d in %s\n", m, fpath); return 1; }
            long tries; double t0 = now_s();
            if (!find_primitive(m, primes, nprimes, P, &tries)) {
                fprintf(stderr, "no primitive poly found for m=%d\n", m); return 1;
            }
            fprintf(stderr, "m=%d primitive found in %.2fs (%ld tries, complete=%d)\n",
                    m, now_s() - t0, tries, complete);
        }
        bw g; int ncos;
        double t0 = now_s();
        int r = narrow_g(m, t, P, g, &ncos);
        double dt = now_s() - t0;
        char *hex = to_hex_lsb(g, r + 1);
        char *phex = to_hex_lsb(P, m + 1);
        printf("m=%d t=%d r=%d ncos=%d hex=%s prim=%s %.3fs\n", m, t, r, ncos, hex, phex, dt);
        free(hex); free(phex);
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "sweep") == 0) {
        if (argc < 6) { fprintf(stderr, "usage: sweep lo hi factors_file csv_out\n"); return 2; }
        int lo = atoi(argv[2]), hi = atoi(argv[3]);
        const char *fpath = argv[4], *csv = argv[5];
        FILE *out = fopen(csv, "w");
        if (!out) { perror("csv"); return 1; }
        fprintf(out, "m,N,t,r_bits,rs_parity_bits,saving_bits,saving_pct,hex,primitive_poly_hex,time_s\n");
        double t_all = now_s();
        for (int m = lo; m <= hi; m++) {
            uint64_t primes[MAXPRIMES * FW];
            int nprimes = 0, complete = 0;
            nprimes = load_factors(fpath, m, primes, &complete);
            if (nprimes < 0) {
                fprintf(stderr, "m=%d: NO FACTORS -- skipping (record as missing)\n", m);
                continue;
            }
            fe P; long tries = 0;
            double tp0 = now_s();
            int found = find_primitive(m, primes, nprimes, P, &tries);
            double tp = now_s() - tp0;
            if (!found) {
                fprintf(stderr, "m=%d: NO PRIMITIVE FOUND (%ld tries) -- skipping\n", m, tries);
                continue;
            }
            char *phex = to_hex_lsb(P, m + 1);
            char *Ndec = dec_Nminus1(m);
            int mrs = rs_m(m);
            for (int i = 0; i < 6; i++) {
                int t = tvals[i];
                bw g; int ncos;
                double t0 = now_s();
                int r = narrow_g(m, t, P, g, &ncos);
                double dt = now_s() - t0;
                int rs_par = 2 * t * mrs;
                int saving = rs_par - r;
                double pct = 100.0 * saving / rs_par;
                char *hex = to_hex_lsb(g, r + 1);
                fprintf(out, "%d,%s,%d,%d,%d,%d,%.4f,%s,%s,%.3f\n",
                        m, Ndec, t, r, rs_par, saving, pct, hex, phex, dt);
                fflush(out);
                free(hex);
                if (r != t * m)
                    fprintf(stderr, "m=%d t=%d: WARNING r=%d != t*m=%d (ncos=%d)\n",
                            m, t, r, t * m, ncos);
            }
            fprintf(stderr, "m=%d done prim=%.2fs tries=%ld complete=%d %s (elapsed %.1fs)\n",
                    m, tp, tries, complete, complete ? "" : "PROBABLE-PRIMITIVE",
                    now_s() - t_all);
            free(phex); free(Ndec);
        }
        fclose(out);
        fprintf(stderr, "SWEEP DONE lo=%d hi=%d total %.1fs -> %s\n", lo, hi, now_s() - t_all, csv);
        return 0;
    }
    fprintf(stderr, "usage: %s {verify|single m t [prim_hex] [factors]|sweep lo hi factors csv}\n", argv[0]);
    return 2;
}
