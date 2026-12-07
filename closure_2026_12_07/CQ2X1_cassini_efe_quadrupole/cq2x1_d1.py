#!/usr/bin/env python3
"""CQ2X1 departure D1 (POST RESULT, written after C3 and C4 missed their frozen lines; see CQ2X1_DEPARTURE_D1_POST_RESULT.md).
(a) the independent second solver S-B on Milgrom's mu_2 rows, to tell a solver defect from a reference-precision gap;
(b) the standing-law Q2 with the worst control miss applied as a downward systematic. Reads cq2x1.json. Adopts nothing.
"""
import os, sys, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = [sys.argv[0]]
sys.path.insert(0, HERE)
import cq2x1 as L   # noqa: E402

R = json.load(open(os.path.join(HERE, "cq2x1.json")))
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(s)
P("CQ2X1 D1 (post result). kappa = 1/2 FITTED; footings never pooled; adopts nothing.")
mu2 = L.mu_n(2)
P("(a) mu_2, Milgrom 2009 Table 1 exact AQUAL (two significant digits) vs S-A (ARA2) vs S-B (f24's solver):")
agree = True
for eta, ref in ((1.0, 0.10), (2.0, 0.12)):
    qa = L.qA(mu2, eta)[0]; qb = L.qB(mu2, eta)[0]
    rel = abs(qb / qa - 1); agree &= rel <= 0.05
    P(f"  eta {eta}: Milgrom {ref}  S-A {qa:.4f}  S-B {qb:.4f}  S-A vs S-B {rel*100:.2f} %  S-A vs Milgrom {(qa/ref-1)*100:+.1f} %")
P(f"  two independent solvers agree within 5 %: {agree}")
P("(b) C4 reference check: Milgrom's own exact-AQUAL mu_inf entries over his surrogate entries (Table 1):")
for eta, ex, sur in ((1.0, 5.3e-2, 4.4e-2), (1.5, 1.1e-2, 8.8e-3), (2.0, 4.6e-3, 3.1e-3)):
    P(f"  eta {eta}: exact {ex:.1e} / surrogate {sur:.1e} = {ex/sur:.2f}")
P("  Eq. 26 is the surrogate's large-eta limit; CQ2X1 C4 found AQUAL mu_40 / Eq. 26 = 1.33 (eta 3), 1.39 (eta 5).")
worst = 1.39
P(f"(c) standing law at the primary field with |q| divided by the worst control miss ({worst}):")
W = {}
for foot in ("canonical", "alt"):
    r = [x for x in R["rows"] if x["kernel"] == "mu_1" and x["footing"] == foot and x["g_ext"] == L.GPRIM][0]
    q2 = r["Q2"] / worst
    W[foot] = "FAILS CASSINI, ROBUST TO THE CONTROL MISSES" if q2 > L.LINE else "NOT ROBUST"
    P(f"  [{foot}] {r['Q2']:.3e} / {worst} = {q2:.3e} s^-2 = {q2/L.LINE:.2f}x the 9.0e-27 line -> D1 WORD: {W[foot]}")
json.dump(dict(agree=bool(agree), words=W, worst=worst), open(os.path.join(HERE, "cq2x1_d1.json"), "w"), indent=1)
open(os.path.join(HERE, "cq2x1_d1.out"), "w").write("\n".join(OUT) + "\n")
