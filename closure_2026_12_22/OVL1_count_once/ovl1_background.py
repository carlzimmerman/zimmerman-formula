#!/usr/bin/env python3
"""OVL1 test T3: the expansion of the uniform universe, both equations.   python3 -B ovl1_background.py [MUTATE] -> ovl1_background.out
On uniform space all pulls vanish, so U and its derivatives vanish and only the range term is left: the background is SYN11A's. Its own function back() is executed read-only (credit SYN11A), with n = 8 and 10 for the first equation and n = 2, xi 30 to 30000, for the second.
Checks: H against the standard one within 0.5 per cent, z 0 to 1100; the slicing equation keeps the lapse at 1. MUTATE: xi = 0.3, a range term far too weak; exit 1. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True; MUT = "MUTATE" in sys.argv[1:]; OUT, BAD = [], []
def P(s=""): print(s, flush=True); OUT.append(str(s))
import numpy as np; from scipy.optimize import brentq
src = open(os.path.join(HERE, "..", "..", "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN11A_join", "syn11a_linear.py")).read(); G = dict(np=np, math=math, brentq=brentq, SC=1.0, MUT=False); exec(src[src.index("C, MPC = "):src.index('P(f"SYN11A linear')], G); exec(src[src.index("def back("):src.index("def matrix(")], G); back, H0, Om, Or, XI = (G[k] for k in ("back", "H0", "Om", "Or", "XI"))
P(f"OVL1 T3, expansion of the uniform universe{' MUTATE (range term far too weak)' if MUT else ''}. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); zz = np.concatenate([[0], np.geomspace(0.02, 1100, 60)])
def run(xi, n):
    dv, lp, et = [], [], []
    for z in zz:
        a = 1 / (1 + z); d = 1e-4; b = back(a, xi, n, rad=True); q = lambda a_: back(a_, xi, n, rad=True)["q"]; std = H0 * math.sqrt(Om * (1 + z) ** 3 + Or * (1 + z) ** 4 + 1 - Om - Or); dv.append(b["K"] / 3 / std - 1); et.append(b["eta"]); lp.append((q(a * (1 + d)) - q(a * (1 - d))) / (2 * d) * b["K"] / 3 / (1.5 * (b["rb"] + b["rc"] + 4 / 3 * b["rr"])))
    i = int(np.argmax(np.abs(dv))); return 100 * dv[i], zz[i], et[0], max(et), max(abs(v - 1) for v in lp)
for tag, cases in (("first equation", [(f"{f} n {n}", XI[f, n], n) for f in ("canonical", "alt") for n in (8, 10)]), ("second equation (the same on both footings: a0 does not enter)", [(f"n 2, xi {x:g}", x, 2) for x in ((0.3,) if MUT else (30.0, 100.0, 1e3, 1e4, 3e4))])):
    P(f"\n{tag}")
    for nm, xi, n in cases:
        dv, z, e0, em, l = run(xi, n); ok = abs(dv) < 0.5 and l < 1e-4
        if not ok: BAD.append(nm)
        P(f"{'PASS' if ok else 'FAIL'} T3 {nm}: largest departure of H from standard {dv:+.1e} per cent (z {z:.2g}); eta today {e0:.1e}, largest {em:.1e}; lapse 1 to {l:.0e}")
P(f"\nchecks failed: {BAD}"); open(os.path.join(HERE, f"ovl1_background{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
