#!/usr/bin/env python3
"""CCT1, H1, H2 and the patch sabotage (FROZEN_CRITERIA.md 3e8d444f62): ripples in every direction on patches of a galaxy, the full action with c_a: all ten parts of the metric, y, P, calm, stirred and ordinary matter.
  python3 -B cct1_patch.py canonical | alt -> cct1_patch_<footing>.out
The second-order action is EWG1's program (its function second() holds c_a from the start). Stirred charge: 0.3 of the calm density. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "EWG1_extra_wave_around_a_galaxy"))
import numpy as np, mpmath as mp, sympy as sp
import ewg1_every_direction as E; from cct1_halo import Halo, GM, PI, YR, C_, KPC
from sympy import Rational as Q
LG, bad = [], []
def say(s=""): LG.append(s); print(s, flush=True)
def ok(name, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", name, s)); (None if c else bad.append(name))
ft = [f for f in E.FOOT if f in sys.argv][0]; L2 = E.second(); say("CCT1, patches, full action, %s" % ft); U = (C_ / KPC) ** 2
M3 = E.matrix(L2, E.NAMES); rnd = {E.G: 1, sp.pi: E.PI, E.s0: Q(2, 7), E.p0: Q(3, 11), E.K: Q(5, 13), E.F0: Q(1, 17), E.nu: Q(2, 19), E.rho[0]: Q(2, 19), E.rho[1]: Q(3, 23), E.rho[2]: Q(5, 29), E.k: Q(7, 3), E.lam: Q(1, 1000), E.ca: Q(1, 100)}
c = [E.count(M3, {**rnd, E.sn: S, E.cs: C})[0] - 11 for S, C in ((0, 1), (Q(5, 13), Q(12, 13)), (Q(12, 13), Q(5, 13)), (1, 0))]; ok("H1 count, exact fractions", c == [1, 1, 1, 1], "beyond two gravity waves and three motions for each of three kinds of matter: %s at 0, 23, 67, 90 degrees" % c)
v = E.patch(E.FOOT[ft], .3, 0, 0, 0, 1e-3, 1e-9, 30, 2 * mp.pi); r, _ = E.roots(E.matrix(L2, E.NAMES[:7]), v, 6); th = mp.mpf("1e-3") * (2 - mp.mpf("1e-9")) / (mp.mpf("1e-9") * (2 + 3 * mp.mpf("1e-3"))); s = [x.real / (2 * mp.pi) ** 2 for x in r]; ok("EWG1's known answer (b) at c_a = 1e-9", len(s) == 3 and min(abs(x / th - 1) for x in s) < 1e-6, "push off: omega^2/k^2 = %s; khronometric gravity %s" % (", ".join(mp.nstr(x, 8) for x in s), mp.nstr(th, 8)))
SETS = {True: E.matrix(L2, E.NAMES), False: E.matrix(L2, [n for n in E.NAMES if n[-1] not in "01"])}          # inside the calm edge: three kinds; beyond it ordinary matter alone
def slow(P, s, Kd, rh, k, cos):
    """slow limit: gravity of all matter against the push of the calm part, whose stiffness is Kd"""
    A = np.array([[4 * PI * rh[j] for j in range(3)] for _ in range(3)]); A[0, 0] -= rh[0] / Kd; return np.sort(-np.linalg.eigvals(A).real)
worst = [0, 0, 0]; n = 0; least = 9e9; sab = 0; nsab = 0; say("  mass    r/kpc    wave/kpc angle   clock's wave omega/k    matter: omega^2 over 4 pi G rho (all)      slow limit")
for Mb in (1e10, 3e11):
    h = Halo(Mb, ft)
    for f_ in (.05, .3, .8, .98, "shell"):
        r0 = f_ * h.re if f_ != "shell" else .5 * (h.r1 + h.rt); b = {k: float(x[0]) for k, x in h.at(np.array([r0])).items()}; inn = f_ != "shell"; ro = h.M * 2 * h.b / r0 / (r0 + h.b) ** 3 / (4 * PI); rc = b["rho"]; rs = .3 * rc; M = SETS[inn]; en = float(h.E(np.array([r0]))[0])
        for wl in (1., 10., h.re):
            for an in (0, 45, 80):
                v = E.patch(E.FOOT[ft], en, rc / GM, rs / GM, ro / GM, 1e-3, 1e-9, an, 2 * mp.pi / wl); kk = 2 * PI / wl; v[E.K] = E.fr(b["Kl"]); r, still = E.roots(M, v, 2 * (3 + (3 if not inn else 9))); x = [q.real for q in r]; cs = max(x); g = [q for q in x if abs(q / kk ** 2 - 1) < 1e-3]; mat = sorted(float(q) for q in x if abs(q) < .5 * kk ** 2)
                four = 4 * PI * (ro + rc + rs); Kd = b["Kl"] * np.cos(np.radians(an)) ** 2 + b["Kt"] * np.sin(np.radians(an)) ** 2; sl = [q for q in slow(b["P"], b["s"], Kd, (rc, rs, ro), kk, 0) if abs(q) > 1e-9 * four]; mat = [q for q in mat if abs(q) > 1e-9 * four]
                pos = cs > 10 * kk ** 2 and E.energy(M, v, mp.sqrt(cs)) > 0; d = max(abs(p / q - 1) for p, q in zip(mat, sl)) if len(mat) == len(sl) else 9; worst[0] = max([worst[0]] + [float(abs(q / kk ** 2 - 1)) for q in g]); worst[1] = max(worst[1], d); worst[2] = max(worst[2], -min(mat) / four); n += 1; least = min(least, float(mp.sqrt(cs) / kk))
                if not (pos and len(g) == 2): bad.append("clock at %g %s %g %d" % (Mb, f_, wl, an))
                say("  %-6.0e  %-7.1f  %-7.1f  %-2d      %-8.1f energy %s      %-38s  %s" % (Mb, r0, wl, an, mp.sqrt(cs) / kk, "+" if pos else "-", ", ".join("%.5f" % (q / four) for q in mat), ", ".join("%.5f" % (q / four) for q in sl)))
                if inn and an < 80 and wl > 1:
                    line = 8 * PI * (b["P"] * np.cos(np.radians(an))) ** 2 / Kd / kk ** 2; v[E.ca] = E.fr(line / 3); r, _ = E.roots(M, v, 24); nsab += 1; sab += min(q.real for q in r) < -100 * four
ok("H2 the clock's wave", not [q for q in bad if q.startswith("clock")], "%d patches: rings with positive energy in all, at %.0f times light or faster" % (n, least)); ok("H2 gravity waves", worst[0] < 1e-6, "omega = k to %.1e" % worst[0]); ok("H2 matter", worst[1] < .01 and worst[2] <= 1 + 1e-6, "the slow limit to %.1e; the fastest falling together at %.6f of sqrt(4 pi G rho) squared" % (worst[1], worst[2]))
ok("SABOTAGE c_a a third of the patch's own line", sab == nsab and nsab > 0, "grows faster than ten times matter's own falling in %d of %d" % (sab, nsab))
say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say("Termination line: CCT1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(os.path.join(HERE, "cct1_patch_%s.out" % ft), "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
