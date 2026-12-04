#!/usr/bin/env python3
"""ESC1 departure D1 (written after esc1.out was read): the C2 point mass through the sealed 1-kpc / 10-kpc grid with
V interpolated linearly in R (the path the sealed curve actually takes), and the sensitivity of form B's v_esc(R0) to
the interpolant (linear V against a cubic spline in R). Information only; changes no word by itself.
  caffeinate -i nice -n 17 python3 -I -B esc1_c2_grid.py -> esc1_c2_grid.out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import os, sys, math, importlib.util
sys.dont_write_bytecode = True
import numpy as np
from scipy.interpolate import CubicSpline
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
src = open(os.path.join(HERE, "esc1.py")).read()
cut = src.index("# ================================================================== checks C1, C2, C5")
NS = {"__file__": os.path.join(HERE, "esc1.py"), "__name__": "esc1_lib"}
exec(compile(src[:cut], "esc1_prefix", "exec"), NS)
FormB, integ, vesc, G_B, S, all_v = NS["FormB"], NS["integ"], NS["vesc"], NS["G_B"], NS["S"], None
R = S.Rc.copy()
# (a) point mass 1e12 through the grid, V linear in R
Vp = np.sqrt(G_B * 1e12 / R)
class PT:
    edge = 5000.0; breaks = list(R)
    def g(self, r):
        return (float(np.interp(r, R, Vp)) ** 2 / r) if r <= 60.0 else G_B * 1e12 / r ** 2
    def Gt(self): return G_B
    def Mtail(self, r): return 1e12
pt = PT()
worst = 0.0
for r0 in (5.0, 8.122, 20.0, 30.0):
    for b in (300.0, 1341.0, math.inf):
        got = vesc(pt, r0, b); want = math.sqrt(2 * G_B * 1e12 * (1 / r0 - (0 if math.isinf(b) else 1 / b))); worst = max(worst, abs(got / want - 1))
P(f"(a) point mass 1e12 through the sealed grid, V linear in R: largest deviation {worst:.2e} (C2's line 1e-3)")
# (b) form B: linear V against a cubic spline in R, v_esc(R0 = 8.122; b), s = 1
for ft in ("canonical", "alt"):
    m = FormB(ft, "B1_s1"); cs = CubicSpline(m.R, m.V)
    class SP(FormB):
        pass
    m2 = FormB(ft, "B1_s1")
    m2.g = (lambda r, m2=m2: (float(cs(r)) ** 2 / r) if r <= 60.0 else G_B * float(m2.out.M(r)) / r ** 2)
    line = []
    for bn, b in (("300 kpc", 300.0), ("r_ta", m.out.rta), ("infinity", math.inf)):
        a1, a2 = vesc(m, 8.122, b), vesc(m2, 8.122, b); line.append(f"{bn} {a1:.2f} / {a2:.2f} ({a2 / a1 - 1:+.1e})")
    P(f"(b) [{ft}] form B v_esc(R0) linear V / cubic spline: " + "; ".join(line))
P("Information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
open(os.path.join(HERE, "esc1_c2_grid.out"), "w").write("\n".join(OUT) + "\n")
