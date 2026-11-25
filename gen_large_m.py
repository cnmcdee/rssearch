#!/usr/bin/env python3
"""Direct narrow-sense BCH generators for large m (32, 256) -- orbit-only.
No O(N) scan, no full coset table: only the cosets of {1..2t} are walked.
Also prints the scaling numbers for a full exhaustive scan at m=256."""
import random, time

def pmul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1; a <<= 1
    return r
def pmod(a, P):
    dm = P.bit_length() - 1
    while a.bit_length() - 1 >= dm:
        a ^= P << (a.bit_length() - 1 - dm)
    return a
def pmodmul(a, b, P): return pmod(pmul(a, b), P)
def pmodpow(a, e, P):
    r = 1
    while e:
        if e & 1: r = pmodmul(r, a, P)
        a = pmodmul(a, a, P); e >>= 1
    return r
def pgcd(a, b):
    while b:
        a, b = b, pmod(a, b)
    return a

def prime_divisors_small(n):
    # distinct prime factors, n small enough for trial division
    f = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            f.append(d)
            while n % d == 0: n //= d
        d += 1 if d == 2 else 2
    if n > 1: f.append(n)
    return f

def is_primitive(P, m, N, N_factors):
    """P degree m. True iff P irreducible and x has order N=2^m-1 mod P."""
    x = 2
    if pmodpow(x, 1 << m, P) != x:
        return False
    for q in prime_divisors_small(m):
        if pgcd(pmodpow(x, 1 << (m // q), P) ^ x, P) != 1:
            return False
    for p in N_factors:
        if pmodpow(x, N // p, P) == 1:
            return False
    return True

def find_primitive(m, N, N_factors, tries=4000):
    rnd = random.Random(12345 + m)
    # try a few structured trinomials/pentanomials first, then random sparse polys
    cands = []
    for k in range(1, m):
        cands.append((1 << m) | (1 << k) | 1)
    for _ in range(tries):
        # random pentanomial: x^m + x^a + x^b + x^c + 1
        a, b, c = sorted(rnd.sample(range(1, m), 3))
        cands.append((1 << m) | (1 << a) | (1 << b) | (1 << c) | 1)
    for P in cands:
        if is_primitive(P, m, N, N_factors):
            return P
    return None

def narrow_g(N, t, P):
    """Narrow-sense BCH generator for parent N, capability t, field GF(2^m) mod P.
    Orbit-only: walks only the cosets of the odd residues 1..2t-1."""
    def gf_mul(a, b): return pmodmul(a, b, P)
    def gf_pow(a, e): return pmodpow(a, e, P)
    # distinct cosets of the odd residues 1,3,...,2t-1
    cosets = []
    seen_rep = set()
    for a in range(1, 2 * t, 2):
        # orbit of a under *2 mod N
        orb = []
        x = a
        while True:
            orb.append(x)
            x = (2 * x) % N
            if x == a: break
        rep = min(orb)
        if rep in seen_rep: continue
        seen_rep.add(rep)
        cosets.append(orb)
    # minpoly of each coset = prod (X + alpha^{s*2^j}); alpha = x (class of x)
    def minpoly(orb):
        s = min(orb)
        betas = []
        e = s
        for _ in range(len(orb)):
            betas.append(gf_pow(2, e)); e = (e * 2) % N
        poly = [1]
        for b in betas:
            new = [0] * (len(poly) + 1)
            for i, c in enumerate(poly):
                new[i] ^= gf_mul(c, b); new[i + 1] ^= c
            poly = new
        assert all(c in (0, 1) for c in poly), "non-binary minpoly coeff"
        v = 0
        for i, c in enumerate(poly):
            if c: v |= 1 << i
        return v
    def gf2_mul(a, b):
        r = 0
        while b:
            if b & 1: r ^= a
            b >>= 1; a <<= 1
        return r
    g = 1
    for orb in cosets:
        g = gf2_mul(g, minpoly(orb))
    return g, len(cosets)

def to_hex(v):
    nb = (v.bit_length() + 7) // 8
    return bytes((v >> (8 * i)) & 0xff for i in range(nb)).hex()

# --- m = 32 ---
m = 32; N = 2**m - 1
fac32 = [3, 5, 17, 257, 65537]
assert 3*5*17*257*65537 == N
t0 = time.time()
P32 = find_primitive(m, N, fac32)
print(f"m=32 primitive poly: {P32:#x} (found in {time.time()-t0:.1f}s)")
for t in [1, 2, 32]:
    t0 = time.time()
    g, ncos = narrow_g(N, t, P32)
    print(f"m=32 t={t}: r={g.bit_length()-1} bits, ncos={ncos}, hex={to_hex(g)[:80]}"
          f"{'...' if len(to_hex(g))>80 else ''} ({time.time()-t0:.2f}s)")

# --- m = 256 ---
m = 256; N = 2**m - 1
fac256 = [3, 5, 17, 257, 641, 65537, 274177, 6700417, 67280421310721,
          59649589127497217, 5704689200685129054721]
prod = 1
for p in fac256: prod *= p
print(f"\n2^256-1 factorisation check: product == 2^256-1 ? {prod == N}")
t0 = time.time()
P256 = find_primitive(m, N, fac256)
print(f"m=256 primitive poly: {P256:#x} (found in {time.time()-t0:.1f}s)")
for t in [1, 2, 32]:
    t0 = time.time()
    g, ncos = narrow_g(N, t, P256)
    print(f"m=256 t={t}: r={g.bit_length()-1} bits, ncos={ncos}, hex={to_hex(g)[:80]}"
          f"{'...' if len(to_hex(g))>80 else ''} ({time.time()-t0:.2f}s)")
print(f"\nRS parity at top of m=256 band: 2*t*253 = {[2*t*253 for t in [1,2,32]]} bits")
print(f"BCH parity: {256} bits/error; saving = 1 - 256/506 = {1-256/506:.1%}")
