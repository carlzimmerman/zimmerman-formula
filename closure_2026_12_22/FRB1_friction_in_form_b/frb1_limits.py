#!/usr/bin/env python3
"""FRB1, the edges of the answer: (a) stiffness 0 to 3.5 per Mpc inside a dwarf; (b) the adopted stiffness (1e9 per Mpc): does anything hold a halo at rest?
(c) one single-valued clock: when do its streams first cross behind a cluster? (d) reading R-now of the rules: the mass that would have to travel with
the cluster, and the push that would need.   --planted: the mass term's sign turned round (must break the check on (b)).
kappa = 1/2 FITTED; footings never pooled. Adopts nothing."""
import os, sys
import numpy as np
from frb1_model import G, GYR, A0, GALS, SOFT, Gal
from frb1_global import Halo, graded, FG
PL = "--planted" in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__)); out = []; ok = []; P = lambda *a: (print(*a, flush=True), out.append(" ".join(map(str, a))))
def T(name, cond, note=""): ok.append(bool(cond)); P(("PASS " if cond else "FAIL ") + name, note)
g = Gal("D8", "canonical"); O = float(g.at(g.Vc, g.Re) / g.Re); a = []
for mu in (0.0, 2.0, 3.5): H = Halo(g, lmax=6, mu=mu * 1e-3); a.append((graded(H, 1.0, 1)[0].sum(), graded(H, 1.0, 3)[0].sum()))
T("(a) stiffness 2 and 3.5 per Mpc change the charge's friction in a dwarf by less than 1 per cent (l to 6, circle and elongated)", max(abs(np.array(q) / np.array(a[0]) - 1).max() for q in a[1:]) < 0.01, " ".join(f"{q[0] / a[0][0] - 1:+.1e} {q[1] / a[0][1] - 1:+.1e}" for q in a[1:]))
H = Halo(g, lmax=4, mu=0.0); r = g.Re; rho = float(g.at(g.rt, r)); mu = 1e6                                                                    # 1e9 per Mpc in 1/kpc
w = []
for l in (2, 3, 4):
    n = H.nd; one = np.ones(len(H.r) + 1); K1i = np.linalg.inv(H.K(l, one, one[:-1])); Kc = np.linalg.inv(H.K(l, H.cl, H.cp, mu)) * (-1 if PL else 1); U = FG * (Kc - K1i)[:n, :n]
    if PL: U = -U
    L = np.linalg.cholesky(H.K(l, H.rhoe, H.rhon, n=n)); w.append(np.linalg.eigvalsh(L.T @ U @ L).min())
gr = GYR / np.sqrt(np.maximum(-np.array(w), 1e-30)); T("(b) at 1e9 per Mpc a halo of charge at rest is not held: disturbances grow", max(w) < 0, "fastest growth times " + ", ".join(f"{q:.3f}" for q in gr) + f" Gyr (l = 2, 3, 4); orbit {2 * np.pi / O * GYR:.2f} Gyr")
P(f"    clock pressure at that stiffness: wave speed {np.sqrt(FG * rho) / mu:.1e} km/s; free-fall time of the charge at the effective radius {GYR * np.sqrt(3 * np.pi / (32 * G * rho * 1.0)):.2f} Gyr")
P("(c) one clock: matter passing at distance b behind a cluster is focused after b^2 V/(2 G M); its streams then cross")
for M in (1e5, 1e6): V = float(g.at(g.Vc, r)); P(f"    {M:.0e} Msun, V {V:.0f} km/s: b = 5, 20, 50 pc after " + ", ".join(f"{b * b * V / (2 * G * M) * GYR * 1e3:.2f}" for b in (0.005, 0.02, 0.05)) + f" Myr; the stiffness length 25 pc gives a wave speed of {np.sqrt(FG / 2 * rho) * 0.025:.2f} km/s, far below V")
P("(d) R-now: charge that would have to travel with a cluster to be 'the law's halo at every instant', in cluster masses, and the push it needs over the push there is (first order, pattern m at the orbit's frequency)")
for foot in A0:
    for n in GALS:
        q = Gal(n, foot); s = []
        for f in (0.5, 1.0, 2.0): r = f * q.Re; x = float(q.at(q.x, r)); c = np.linspace(0, 1, 201); m1 = 1 / (c ** 2 / (1 + x) ** 2 + (1 - c ** 2) / (1 + x)) - 1; own = np.trapz(1 / m1, c); w2 = FG * q.at(q.rt, r) * np.trapz(m1, c) / (q.at(q.Vc, r) / r) ** 2; s.append(f"r {f} R_e: {own:.1f} M, push x {1 / w2:.1f} (m=1), {4 / w2:.0f} (m=2), {25 / w2:.0f} (m=5)")
        P(f"    {foot:9s} {n:3s} " + ";  ".join(s))
P(f"{sum(ok)} of {len(ok)} checks pass"); open(os.path.join(HERE, "frb1_limits_PLANTED.out" if PL else "frb1_limits.out"), "w").write("\n".join(out) + "\n"); sys.exit(sum(ok) != len(ok))
