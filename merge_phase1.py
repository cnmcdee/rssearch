#!/usr/bin/env python3
"""Merge a Phase-1 (or later) rssearch run's finds/polys into the canonical
~/workspace/rssearch/ finds.txt / polys.txt.

KEY: the generator hex is NOT reproducible across runs -- the same binary
produces a different (equivalent) narrow-sense generator for the same
(parent,t) on different runs, because the primitive element alpha is chosen
by the run. So dedup is by (parent, t) [the code], NOT by hex bytes.
A re-found (parent,t) maps to the EXISTING poly id and the EXISTING hex
(the originals stay canonical); genuinely new (parent,t) pairs get
continuing ids. Finds are rewritten to the canonical poly id AND hex.
Usage: merge_phase1.py <new_run_dir>
Writes merged files to ~/workspace/rssearch/ (backs up originals first),
then regenerates finds.h via --gen-header.
"""
import os, re, shutil, subprocess, sys

ROOT = "/home/hatch/workspace/rssearch"
NEWDIR = sys.argv[1]

def read_polys(path):
    polys = {}
    pat = re.compile(r"POLY id=([0-9a-f]+) deg=(\d+) nbytes=(\d+) hex=([0-9a-f]+)")
    with open(path) as f:
        for line in f:
            m = pat.match(line.strip())
            if m:
                polys[int(m.group(1), 16)] = (int(m.group(2)), int(m.group(3)), m.group(4))
    return polys

def read_finds(path):
    pat = re.compile(r"FIND L=(\d+) t=(\d+) n=(\d+) r=(\d+) d=(\d+) fam=(\S+) parent=(\d+) poly=([0-9a-f]+) rsp=(\d+) save=(\d+) hex=([0-9a-f]+)")
    rows = []
    with open(path) as f:
        for line in f:
            m = pat.match(line.strip())
            if m:
                rows.append(m.groups())
    return rows

old_polys = read_polys(os.path.join(ROOT, "polys.txt"))
old_finds = read_finds(os.path.join(ROOT, "finds.txt"))
new_polys = read_polys(os.path.join(NEWDIR, "polys.txt"))
new_finds = read_finds(os.path.join(NEWDIR, "finds.txt"))
print(f"existing: {len(old_polys)} polys, {len(old_finds)} finds")
print(f"new run:  {len(new_polys)} polys, {len(new_finds)} finds")

# (parent, t) for each poly id, from the finds that reference it
def poly_key(polys, finds):
    key = {}
    for row in finds:
        L, t, n, r, d, fam, parent, pid, rsp, save, hx = row
        pid = int(pid, 16)
        k = (int(parent), int(t))
        if pid in key and key[pid] != k:
            raise SystemExit(f"poly {pid:04x} used by two (parent,t): {key[pid]} vs {k}")
        key[pid] = k
    missing = [p for p in polys if p not in key]
    if missing:
        raise SystemExit(f"polys with no find: {[hex(p) for p in missing]}")
    return key

old_key = poly_key(old_polys, old_finds)
new_key = poly_key(new_polys, new_finds)
by_key = {v: k for k, v in old_key.items()}  # (parent,t) -> existing id

id_map = {}
next_id = max(old_polys) + 1
added = []
for pid in sorted(new_polys):
    k = new_key[pid]
    if k in by_key:
        id_map[pid] = by_key[k]
    else:
        id_map[pid] = next_id
        by_key[k] = next_id
        added.append((next_id, k, new_polys[pid]))
        next_id += 1
print(f"re-used existing (parent,t): {len(new_polys)-len(added)}")
print(f"new (parent,t) added: {len(added)}")
for nid, k, (deg, nb, hx) in added:
    print(f"  new id={nid:04x} parent={k[0]} t={k[1]} deg={deg} hex={hx[:32]}...")

# merged polys: old + added (canonical hex = existing hex for re-used, new hex for added)
merged_polys = dict(old_polys)
for nid, k, (deg, nb, hx) in added:
    merged_polys[nid] = (deg, nb, hx)

# merged finds: old + new, remapped to canonical id AND canonical hex
merged_finds = list(old_finds)
for row in new_finds:
    L, t, n, r, d, fam, parent, pid, rsp, save, hx = row
    cid = id_map[int(pid, 16)]
    chx = merged_polys[cid][2]
    merged_finds.append((L, t, n, r, d, fam, parent, f"{cid:04x}", rsp, save, chx))
print(f"merged finds: {len(merged_finds)} (added {len(new_finds)})")

for fn in ("polys.txt", "finds.txt", "finds.h"):
    src = os.path.join(ROOT, fn)
    if os.path.exists(src):
        shutil.copy2(src, src + ".bak_phase1")
with open(os.path.join(ROOT, "polys.txt"), "w") as f:
    for pid in sorted(merged_polys):
        deg, nb, hx = merged_polys[pid]
        f.write(f"POLY id={pid:04x} deg={deg} nbytes={nb} hex={hx}\n")
with open(os.path.join(ROOT, "finds.txt"), "w") as f:
    for row in merged_finds:
        L, t, n, r, d, fam, parent, pid, rsp, save, hx = row
        f.write(f"FIND L={L} t={t} n={n} r={r} d={d} fam={fam} parent={parent} poly={pid} rsp={rsp} save={save} hex={hx}\n")
print("merged polys.txt / finds.txt written (originals backed up as .bak_phase1)")

r = subprocess.run(["/home/hatch/workspace/rssearch/rssearch", "--gen-header",
                    "--dir", ROOT], capture_output=True, text=True)
print(r.stdout.strip())
print(r.stderr.strip())
if r.returncode != 0:
    print("gen-header FAILED"); sys.exit(1)
polys2 = read_polys(os.path.join(ROOT, "polys.txt"))
finds2 = read_finds(os.path.join(ROOT, "finds.txt"))
print(f"final: {len(polys2)} polys, {len(finds2)} finds")
assert len(polys2) == len(merged_polys) and len(finds2) == len(merged_finds)
print("MERGE OK")
