#!/usr/bin/env python3
"""CHER1 post-run verification (information; written AFTER the graded run, not graded).

The graded run extrapolated each strength from kL* = 1e10, 1e12 by a power law (ADDENDUM_A1 step 6) and took C3 at
zero field. This script computes the strength directly at kL* up to 1e30, across the cosmic ray's own field y, and
derives the loss distance and the UV cutoff a survival would need.  python3 -B cher1_converged.py
"""
import os, sys, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = [os.path.join(HERE, "cher1_cherenkov.py")]
g = {"__name__": "cher1_converged", "__file__": sys.argv[0]}
exec(compile(open(sys.argv[0]).read(), sys.argv[0], "exec"), g)
mp, S_point, a0L, FOOT = g["mp"], g["S_point"], g["a0L"], g["FOOT"]
lines = []
def log(s):
    print(s, flush=True); lines.append(s)
E = mp.mpf("1.25")
log("1. k-convergence at fixed field (canonical, eta = 1.25 gamma_L, background angle 60 deg): S_tot")
for y in ("1", "1e4"):
    row = [mp.nstr(mp.mpf(S_point(("canonical", E, mp.mpf(y), mp.mpf("0.5"), mp.mpf(10) ** e))["Stot"]), 8) for e in (10, 12, 14, 18, 24)]
    log(f"   y={y}: kL* 1e10,1e12,1e14,1e18,1e24 -> {row}")
log("2. converged strength vs field y (kL* = 1e24 and 1e30)")
for y in ("0", "1e-2", "1", "1e2", "1e4", "1e8", "1e16"):
    a = [mp.nstr(mp.mpf(S_point(("canonical", E, mp.mpf(y), mp.mpf("0.5"), mp.mpf(10) ** e))["Stot"]), 8) for e in (24, 30)]
    log(f"   y={y}: {a}")
GLx = [(1 - mp.sqrt(mp.mpf(3) / 5)) / 2, mp.mpf(1) / 2, (1 + mp.sqrt(mp.mpf(3) / 5)) / 2]
GLw = [mp.mpf(5) / 18, mp.mpf(8) / 18, mp.mpf(5) / 18]
log("3. saturated strength S_inf (y = 1e8, kL* = 1e24, angle-averaged) / (a0 L*/c^2)^2")
Sinf = {}
for foot in ("canonical", "alt"):
    for ef in ("1.000001", "1.01", "1.25", "4"):
        Sb = sum(w * mp.mpf(S_point((foot, mp.mpf(ef), mp.mpf("1e8"), c, mp.mpf(10) ** 24))["Stot"]) for w, c in zip(GLw, GLx))
        Sinf[foot] = Sb
        log(f"   {foot} eta/gL={ef}: S_inf {mp.nstr(Sb, 8)}  ratio {mp.nstr(Sb / a0L(foot) ** 2, 10)}")
log("4. loss distance with S_inf up to k = p (coherent) and the cutoff survival would need")
hbarc, mpl, pc = 1.97327e-16, 1.2209e19, 3.0856775814913673e16
Gn = 1 / mpl ** 2
for foot in ("canonical", "alt"):
    S = float(Sinf[foot])
    for En, p in (("1e19 eV", 1e10), ("1e20 eV", 1e11)):
        D = 2 / (S * Gn * p ** 3) * hbarc
        cut = {pn: math.sqrt(2 / (S * Gn * p * (P / hbarc))) for pn, P in (("10 kpc", 1e4 * pc), ("100 Mpc", 1e8 * pc))}
        log(f"   {foot} {En}: D {D:.3g} m; survival needs coupling cut off below {cut['10 kpc']:.3g} GeV (10 kpc), "
            f"{cut['100 Mpc']:.3g} GeV (100 Mpc)")
open(os.path.join(HERE, "cher1_converged.out"), "w").write("\n".join(lines) + "\n")
