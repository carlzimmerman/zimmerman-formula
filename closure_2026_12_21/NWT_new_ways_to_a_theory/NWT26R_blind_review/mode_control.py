#!/usr/bin/env python3
"""NWT26R: the mode code against the closed form in a uniform ball of 20 Mpc: omega^2 = (2 k^2/W_L + m2)/(6 + 4/Lam), k = pi/R. -> mode_control.out"""
import sys, math, os; sys.dont_write_bytecode = True
import numpy as np, well_check as w
class U(w.Well):
    def fields(s, ec): r = np.exp(s.t); return r, np.full_like(r, ec), np.full_like(r, s.a0 * s.y), r[-1]
for y in (1., .01):
    for ec in (0., -1.5e-5, -3e-5):
        q = U("canonical", 10, 1.05e4, 1, None, flow=0., cold=0.); q.y = y; m, d = q.modes(ec, ls=(0,)); x = float(q.x(np.array([ec]), 0.)[0]); el = q.e * x**8; L = q.lam + 45 * el * ec**2; m2 = el * (q.K * x)**2 * (1 - 100 * el * ec**2 / L)
        an = (2 * (math.pi / 20)**2 / float(w.WL(y)) + m2) / (6 + 4 / L); w.P(f"y {y:g}, eta {ec:.1e}: omega^2/H^2 code {m[0][0]/q.H**2:.4g}, closed form {an/q.H**2:.4g}" + ("  (GROWS)" if an < 0 else ""))
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "mode_control.out"), "w").write("\n".join(w.OUT) + "\n")
