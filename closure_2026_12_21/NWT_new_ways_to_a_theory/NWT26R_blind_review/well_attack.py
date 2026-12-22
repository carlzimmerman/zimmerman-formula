#!/usr/bin/env python3
"""NWT26R: attacks on well_check.py's answer. python3 -B well_attack.py [1|2] -> well_attack_[1|2].out. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import sys, os, math; sys.dont_write_bytecode = True
import numpy as np, well_check as w
P, report, mass, CASES = w.P, w.report, w.mass, w.CASES; part = sys.argv[1]
big = ("cluster 3e14, z 1 (heavier than any expected)", 1, mass("beta", 3e14, .2, 1.5), .5); g11 = ("galaxy 1e11, z 2.5", 2.5, mass("hern", 1e11, .0015, 0), .01); proto = ("group 1e13, z 2.5", 2.5, mass("beta", 1e13, .05, .3), .1)
if part == "1":
    P("== Largest passing power, n = 10, at its lens edge (worst xi)")
    for f, xi in (("canonical", 1.05e4), ("alt", 9.5e3)):
        for cs in (CASES[0], CASES[1], CASES[2], CASES[4], g11, proto): report(f, 10, xi, cs)
    P("\n== Heaviest well, and the flow, collapse and lambda variants (canonical n 10; alt n 10)")
    for f, xi in (("canonical", 1.05e4), ("alt", 9.5e3)):
        report(f, 10, xi, big); P("  flow of the clock left out:"); report(f, 10, xi, CASES[1], flow=0.); P("  well deepening at 5 H (collapse):"); report(f, 10, xi, CASES[1], etadot=5.); P("  lambda 1.3e-3:"); report(f, 10, xi, CASES[1], lam=1.3e-3)
else:
    P("== Can the code find a growing mode at all? canonical n 10, cluster 1e14 at z 1, xi multiplied")
    for m in (3, 10, 30, 100, 1000): report("canonical", 10, 1.05e4 * m, CASES[1])
    P("\n== The lane's static tests with the cosmic eta, the clock's flow and K free")
    for f, wins in (("canonical", ((6, 1.45e4, 1.58e4), (8, 6.78e3, 1.29e4), (10, 3.61e3, 1.05e4))), ("alt", ((8, 7.06e3, 1.17e4), (10, 3.8e3, 9.52e3)))):
        for n, lo, hi in wins:
            for xi in (lo, hi):
                r = []
                for z, M, R in ((.2, 1e11, 1.0), (1, 1e10, .01), (2.5, 1e10, .01)):
                    q = w.Well(f, n, xi, z, mass("hern", M, 5e-5, 0)); so = q.solutions(); rr, eta, g, _ = q.fields(so[0]); i = np.searchsorted(rr, R); g0 = w.GM * M / rr[i]**2; W = w.W; r.append(f"{W(max(g[i], 1e-12)/q.a0)*g[i]/(W(g0/q.a0)*g0):.3f} ({len(so)} sol.)")
                P(f"[{f}] n {n} xi {xi:.3g}: extra pull over full, 1e11 at 1 Mpc z 0.2 / 1e10 at 10 kpc z 1 / z 2.5: " + " / ".join(r))
    P("\n== K near moving bodies: dK/3H = 2 v g_law/(3 H lam c^2), lam 9.2e-4 (NWT9's 1.2 / 1.4 per cent is for lam 8.1e-3, 300 km/s, g_law = a0, today)")
    for f, a in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
        for nm, v, gl, z in (("galaxy 300 km/s, a0, z 0", 3e5, a, 0), ("the Sun 370 km/s, 0.6 a0, z 0", 3.7e5, .6 * a, 0), ("galaxy 600 km/s, a0, z 0", 6e5, a, 0), ("cluster member 1000 km/s, a0, z 0", 1e6, a, 0), ("cluster member 1500, a0, z 1", 1.5e6, a, 1), ("disc 300 km/s, a0, z 2.5", 3e5, a, 2.5), ("lens galaxy 300 km/s, 1 Mpc, z 0.2", 3e5, 1.14e-12 if f == "canonical" else 1.25e-12, .2)):
            d = 2 * v * gl / (3 * w.H0 * w.C / w.MPC * 1e0 * w.E(z) * w.LAM * w.C**2); P(f"[{f}] {nm}: dK/3H = +-{d:.3f}; (K/K0)^10 changes by {max(1-d,0)**10:.2f} to {(1+d)**10:.2f}")
    e = 4.5 * 1.05e4 * (w.H0 * w.C / w.MPC)**2; P(f"\n== Planets: tide of the new term near the Sun 4.5 xi H0^2 (K/K0)^10 |eta| = {e*1e-5:.1e} s^-2 at |eta| 1e-5, times at most {1.10**10:.1f} for dK/3H = 0.1; line 5.2e-27. Shift of lambda n(n-1)/2 xi eta^2 = {45*1.05e4*1e-10:.1e} against 9.2e-4")
open(os.path.join(w.os.path.dirname(os.path.abspath(__file__)), f"well_attack_{part}.out"), "w").write("\n".join(w.OUT) + "\n")
