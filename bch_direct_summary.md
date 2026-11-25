# Direct narrow-sense BCH generators, m = 23..256 — summary

Direct construction (orbit-only), **NOT exhaustively verified for optimality**:
the exhaustive proof covers only small m. Every row below was built by the
direct method: for each (m, t), walk only the cyclotomic cosets of the odd
residues 1, 3, …, 2t−1 under ×2 mod N = 2^m−1, take each coset's minimal
polynomial over GF(2^m), multiply them over GF(2). No O(N) scan anywhere.

## Files

- `gen_bch.c` — the C tool (GF(2^m) as uint64_t arrays, shift-and-xor
  multiply mod P; modes: `verify`, `single`, `checkprim`, `sweep`).
- `bch_direct_m23_256.csv` — the table: 1404 rows (234 m × 6 t),
  columns `m,N,t,r_bits,rs_parity_bits,saving_bits,saving_pct,hex,primitive_poly_hex,time_s`.
  Hex is LSB-first (bit i = coeff of x^i), same convention as `finds.h`.
  `time_s` is the narrow-sense computation for that (m, t) only.
- `factors.txt` — distinct prime factors of 2^m−1 per m (hex), built by
  `make_factors_txt.py` from `factors_2m1.json` + `factors_extra.json`.
- `factor_extra.py`, `factors_extra.json` — my own separate factoring of
  Phi_d(2) for d ∈ {251, 253, 254, 255, 256} (never touched `factor_2m1.py`
  or its output file except reading it).
- `verify_csv.py`, `verify_csv.log` — independent Python cross-check.
- Part files: `bch_direct_m23_250.csv`, `bch_direct_m251.csv`,
  `bch_direct_m252.csv`, `bch_direct_m253_256.csv` (merged into the main CSV).

## Verification (all passed)

- `gen_bch verify`: reproduces m = 18 (polys.txt ids 0035–003a) and m = 21
  (modified-rssearch values) for all 6 t, **12/12 hex-exact**, using each
  m's t = 1 poly as P.
- Independent Python re-check (`verify_csv.py`, reference arithmetic from
  `gen_large_m.py`): **primitivity 234/234 pass** (every primitive poly in
  the CSV re-tested with Python `is_primitive` against the complete prime
  factor lists) and **hex spot check 42/42 pass** (Python `narrow_g`
  recomputation: m ∈ {23, 32, 64, 100, 128} all 6 t; m ∈ {200, 251, 256}
  t ∈ {1, 2, 4, 8}).
- CSV identity validation: every row has r_bits = t·m, rs_parity_bits =
  2·t·(m−3) (since L = floor(N/8) = 2^(m−3)−1, so m_RS = m−3 exactly),
  saving_bits = rs − r, N = 2^m−1, hex/primitive-hex degrees exact, one
  primitive poly per m. The only `saving_pct` deviations are the two exact
  halves (m = 67: 47.65625, m = 195: 49.21875) rounded to 4 decimals.
- Cross-check vs Python reference: m = 32, t = 32 gives r = 1024 bits,
  matching `gen_large_m.py` (0.22 s in Python vs 0.017 s here with the same
  P = 0x100020481). Note the CSV's m = 32 primitive differs from Python's
  (this tool tries trinomials first): hexes depend on the P choice, while
  r_bits and all parameters do not.

## Factorisation / primitivity gaps: NONE at completion

Every m = 23..256 ended with a **complete** factorisation of 2^m−1
(product of prime powers == 2^m−1, every listed prime passes `isprime`),
so every primitive poly is rigorously verified — there are **no**
probable-primitive rows. History:

- m = 251 was incomplete at sweep start (Phi_251(2) = 2^251−1 unfactored).
  It was cracked during the run by `factor_extra.py` (sympy `factorint`,
  331.2 s):
  2^251−1 = 503 × 54217 × 178230287214063289511 × 61676882198695257501367
  × 12070396178249893039969681 (product and primality verified).
  m = 251 was then swept with the complete factor list (complete = 1).
- m = 253, 254, 255, 256 were completed by the background `factor_2m1.py`
  process (its output file only read, never written); Phi_256(2) = 2^128+1
  = 59649589127497217 × 5704689200685129054721 was also verified directly
  (both factors prime). The m = 256 candidate found earlier against the
  partial factor list was re-checked against the complete list: PRIMITIVE.

## Timing (total wall ≈ 1829 s ≈ 30.5 min)

- Sweep 23..250: 1663.7 s; 253..256: 112.6 s; m = 251: 27.4 s; m = 252: 25.4 s.
- Primitive search total: 30.3 s over 31,871 tries (trinomials first, then
  seeded random pentanomials; no heptanomials needed). Slowest search:
  m = 232, 1.91 s / 1231 tries. Primitive weights: 96 trinomials,
  138 pentanomials.
- Narrow-sense computation dominates: 1798.3 s summed over rows
  (mean 1.28 s/row, max 15.08 s for m = 256, t = 32).
- Slowest m overall: 256 (30.7 s), 253 (29.8 s), 251 (27.4 s), 245 (27.0 s).
  Fastest m: 25 (0.013 s), 24 (0.015 s), 28 (0.016 s).
- No (m, t) was unreasonably slow; nothing was skipped. (One range slip
  during the run — m = 252 fell between the two sweep ranges — was caught
  by the row-count check, 1398 vs 1404, and filled before merging.)

## Saving trend (t = 32; saving_pct is independent of t)

saving = 1 − m / (2(m−3)), rising monotonically toward the 50% asymptote:

| m | r_bits | RS parity | saving_bits | saving_pct |
|---|--------|-----------|-------------|------------|
| 23 | 736 | 1280 | 544 | 42.5000% |
| 24 | 768 | 1344 | 576 | 42.8571% |
| 32 | 1024 | 1856 | 832 | 44.8276% |
| 48 | 1536 | 2880 | 1344 | 46.6667% |
| 64 | 2048 | 3904 | 1856 | 47.5410% |
| 96 | 3072 | 5952 | 2880 | 48.3871% |
| 128 | 4096 | 8000 | 3904 | 48.8000% |
| 160 | 5120 | 10048 | 4928 | 49.0446% |
| 192 | 6144 | 12096 | 5952 | 49.2063% |
| 224 | 7168 | 14144 | 6976 | 49.3213% |
| 251 | 8032 | 15872 | 7840 | 49.3952% |
| 252 | 8064 | 15936 | 7872 | 49.3976% |
| 256 | 8192 | 16192 | 8000 | **49.4071%** |

Headline: at the top of the sweep (m = 256, t = 32) the narrow-sense BCH
code needs 8192 parity bits where Reed–Solomon needs 16192 — a saving of
8000 bits, 49.41%. Per error, BCH costs m bits vs RS 2(m−3) bits.

## Notes / caveats

- Untouched as required: `rssearch.c`, article #6, `finds.*`, `polys.txt`.
  Only new files were added.
- The background `factor_2m1.py` process was never run or modified by this
  task; its output file was only read. `factor_extra.py` (my own process)
  was stopped once it delivered d = 251.
- Primitive-polynomial choice is deterministic in this tool (trinomials
  k = 1..m−1, then xorshift-seeded pentanomials, seed depends on m only),
  so re-running the sweep reproduces the same table.
