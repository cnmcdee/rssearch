#!/usr/bin/env python3
"""Build factors.txt for gen_bch from factors_2m1.json (+ factors_extra.json
if present). One line per m:  m complete nprimes p_hex ...
p_hex is the prime in plain MSB-first hex. complete=1 iff every Phi_d(2),
d|m, was factored completely; otherwise only the known prime factors are
listed and the C tool treats P as probable-primitive."""
import json, os

BASE = "/home/hatch/workspace/rssearch/factors_2m1.json"
EXTRA = "/home/hatch/workspace/rssearch/factors_extra.json"
OUT = "/home/hatch/workspace/rssearch/factors.txt"

def divisors(m):
    return [d for d in range(1, m + 1) if m % d == 0]

def main():
    with open(BASE) as f:
        data = json.load(f)
    phi = dict(data.get("phi", {}))
    if os.path.exists(EXTRA):
        with open(EXTRA) as f:
            extra = json.load(f)
        for k, v in extra.items():
            # extras override only if complete, or if base lacks the entry
            if v.get("complete") or k not in phi:
                phi[k] = v
    lines = []
    for m in range(1, 257):
        primes = set()
        complete = True
        for d in divisors(m):
            e = phi.get(str(d))
            if not e:
                complete = False
                continue
            if not e.get("complete"):
                complete = False
            primes |= {int(p) for p in e["fac"]}
        primes = sorted(primes)
        hexs = [format(p, "x") for p in primes]
        lines.append(f"{m} {1 if complete else 0} {len(primes)}" +
                     ((" " + " ".join(hexs)) if hexs else ""))
    with open(OUT, "w") as f:
        f.write("\n".join(lines) + "\n")
    inc = [m for m in range(1, 257)
           if not all(phi.get(str(d), {}).get("complete") for d in divisors(m))]
    print(f"wrote {OUT}: 256 lines; incomplete m: {inc}")

if __name__ == "__main__":
    main()
