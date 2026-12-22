#!/usr/bin/env python3
"""LDR2 post hoc, no word: lane MSS1 found that DESI's QUIESCENT, on which this lane's red or blue call was taught, is on another scale for galaxies with Z_ASSIGNED_FLAG -1. Here the call is taught on flag 0 only and the fresh sky read again. python3 -W ignore -B ldr2_labels.py prep | canonical | alt | join -> ldr2_labels.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import sys, os; sys.dont_write_bytecode = True; H0 = os.path.dirname(os.path.abspath(__file__)); a = sys.argv[1]
if a == "prep":
    s = open(os.path.join(H0, "ldr2_prep.py")).read()
    def r(o, n):
        global s
        assert s.count(o) == 1, o; s = s.replace(o, n)
    r('g = m & (w["WARNING"] == 0) & np.isfinite(B).all(1);', 'FL = np.array(D["Z_ASSIGNED_FLAG"]).astype(int); g0 = m & (w["WARNING"] == 0) & np.isfinite(B).all(1); g = g0 & (FL[i] == 0); P2(f"teachers: {g0.sum():,}, of which flag 0 {g.sum():,}");')
    r('for nm, v, iso, sh in (("fresh", 1, .5, 0.), ("old", 2, .5, 0.), ("fresh_iso3", 1, .3, 0.), ("fresh_iso7", 1, .7, 0.), ("fresh_shift", 1, .5, 6000.)):', 'for nm, v, iso, sh in (("fresh_label", 1, .5, 0.),):'); r('"ldr2_prep.out"), "w"', '"tmp", "labels_prep.txt"), "w"'); exec(compile(s, os.path.join(H0, "ldr2_prep.py"), "exec"), dict(__name__="__main__", __file__=os.path.join(H0, "ldr2_prep.py")))
elif a in ("canonical", "alt"):
    from ldr2_core import *; S = sky("fresh_label"); o = abc(S, a, json.load(open(os.path.join(T2, "ka.json")))["infl"], nb=100); w = word(o); T = open(os.path.join(T2, f"labels_{a}.txt"), "w"); T.write(f"[{a}] {w[0]} | A {w[1]} | B {w[2]} | C {w[3]:.1f} sigma, fast over slow {np.exp(o['C'][0]):.2f} | q " + ", ".join(f"{n} {np.exp(o[n]['q'][0]):.2f} ({o[n]['q'][1:].std():.2f}) pairs {o[n]['pairs']}" for n in CL) + "\n"); T.close()
else:
    t = "LDR2 post hoc, no word: the red or blue call taught on flag 0 galaxies only\n" + "".join(open(os.path.join(H0, "tmp", f"labels_{x}.txt")).read() for x in ("prep", "canonical", "alt")); print(t); open(os.path.join(H0, "ldr2_labels.out"), "w").write(t)
