#!/usr/bin/env python3
"""CONE1 note, verification V1: recomputed CONE1 grid points against the committed ones.

Before a re-run of the lane's unedited cone1_window.py (in a scratch copy of the lane, so the lane's files were not
touched), 240 of the 3838 committed grid points were taken out of the checkpoint file with random.seed(20261219);
random.sample(range(3838), 240) over its lines. The script then recomputed exactly those points. This file compares
them (rerun_recomputed_240.jsonl) with the same points in the lane's committed cone1_grid.jsonl. A point is identified
by (footing, u index, theta index). Mode counts, zero roots, unstable and ghost counts must be equal at all 11
wavenumbers; front speeds are compared as numbers. Footings are compared point by point and never pooled.
Post-run verification for the note; not pre-registered.

  python3 -I -B rerun_compare.py     exit 0 iff all 240 points are present and agree
"""
import json, os, sys
from mpmath import mp, mpf

mp.dps = 40
TOL = mpf("1e-18")
HERE = os.path.dirname(os.path.abspath(__file__))
COMMITTED = os.path.join(HERE, "..", "CONE1_subluminal_khronon_window", "cone1_grid.jsonl")
RECOMPUTED = os.path.join(HERE, "rerun_recomputed_240.jsonl")

def load(path):
    out = {}
    for ln in open(path):
        ln = ln.strip()
        if ln:
            d = json.loads(ln); out[(d["foot"], d["vi"], d["ti"])] = d
    return out

old, new = load(COMMITTED), load(RECOMPUTED)
missing = [key for key in new if key not in old]
bad, worst = [], mpf(0)
per_foot = {}
for key, b in new.items():
    a = old.get(key)
    if a is None:
        continue
    per_foot[key[0]] = per_foot.get(key[0], 0) + 1
    if a["k"] != b["k"]:
        bad.append(key)
    for name in ("front_v2", "expected_v2"):
        xa, xb = a[name], b[name]
        if (xa is None) != (xb is None) or (xa is not None and len(xa) != len(xb)):
            bad.append(key); continue
        for p, q in zip(xa or [], xb or []):
            p, q = mpf(p), mpf(q)
            worst = max(worst, abs(p - q) / max(abs(p), mpf("1e-300")))
out = [f"CONE1N V1  recomputed points: {len(new)} (per footing {dict(sorted(per_foot.items()))}); committed grid: {len(old)}",
       f"  recomputed points not in the committed grid: {len(missing)}",
       f"  points whose mode / zero-root / unstable / ghost counts differ at any wavenumber: {len(bad)}",
       f"  largest relative difference in any front speed squared: {mp.nstr(worst, 3)}  (tolerance {mp.nstr(TOL, 1)})"]
ok = len(new) == 240 and not missing and not bad and worst <= TOL
out.append("V1 PASS" if ok else "V1 FAIL")
print("\n".join(out))
open(os.path.join(HERE, "rerun_compare.out"), "w").write("\n".join(out) + "\n")
sys.exit(0 if ok else 1)
