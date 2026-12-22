#!/usr/bin/env python3
"""SWP1, POST HOC (after the vote was seen): the star counts behind the 50 kpc mass of arXiv:2612.27403. Information only, no vote: the gate rule lets nobody's re-reading, ours included, replace a published number.
The paper draws its halo stars from rho ~ x^-1 (1 + x)^(1 - g), x = r / r_dens, g fixed at 4.55, r_dens uniform in 10 to 20 kpc (prior table: arXiv:2603.08788). That formula reaches a slope of 4.55 only far outside r_dens.
The counts it takes 4.55 from (arXiv:2404.09825) are a broken power law: 4.55 +0.11 -0.10 everywhere beyond 19 kpc. The twelve published counts found in one arXiv search and in the papers cited (COUNTS below) run from 2.9 to 6 at 30 to 60 kpc; all twelve are used, none is chosen.
Equilibrium (spherical Jeans, constant anisotropy b): V^2 = s^2 (slope of the counts - 2 b - d ln s^2 / d ln r). Same measured speeds s and b, steeper counts: V^2 goes up by s^2 times the difference in slope, whatever the shape of the halo.
Run: python3 -B swp1_counts.py   (about 20 s). kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing."""
import json, os, sys
import numpy as np
from scipy.optimize import brentq, minimize_scalar
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "MGR1_milky_way_gate_rescore"))
import g12_rule as R
from swp1_model import GK, halo, disc
S, MW, FT = R.S, R.MW, R.FT; A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
LOG, BAD, OUT = [], [], {}
COUNTS = [("1904.04966", "Subaru blue stars, 36 to 160 kpc", 2.92, .33), ("1711.10701", "Subaru blue stars, from 50 kpc", 3.5, None), ("2406.11923", "Subaru blue stars, 36 to 184 kpc", 3.90, .27), ("2205.14815", "LAMOST giants without the big merger", 4.25, .14),
          ("2402.00104", "blue stars, 20 to 70 kpc", 4.28, .13), ("2612.03531", "Gaia DR4 RR Lyrae, 22 to 40 kpc", 4.4, .3), ("2404.09825", "blue stars beyond 19 kpc: the paper's own source", 4.55, .11), ("2208.04327", "H3 giants beyond 28 kpc", 4.58, .11),
          ("1104.3220", "SDSS blue stars beyond 27 kpc", 4.6, None), ("1706.08650", "LAMOST giants", 5.03, .64), ("2011.13930", "DES RR Lyrae beyond 32 kpc", 5.42, .14), ("1403.7205", "SDSS blue stars beyond 50 kpc", 6.0, None)]
def say(s=""): print(s, flush=True); LOG.append(s)
def check(n, ok): say(f"  {'PASS' if ok else 'FAIL'}  {n}"); BAD.extend([] if ok else [n])
r = np.geomspace(15., 5000., 6001); lr = np.log(r); at = lambda y, x: float(np.interp(np.log(x), lr, y)); D = np.gradient
def sig2(slope, V2, b):                          # s^2(r) from the slope of the counts, V^2 and b: (1 / (rho r^2b)) x integral outward of rho r^(2b - 1) V^2 dr
    ln = -np.concatenate([[0.], np.cumsum(.5 * (slope[1:] + slope[:-1]) * np.diff(lr))]) + 2 * b * lr; f = np.exp(ln - ln[0]) * V2; seg = .5 * (f[1:] + f[:-1]) * np.diff(lr)
    tail = f[-1] / (slope[-1] - 2 * b); return (np.concatenate([np.cumsum(seg[::-1])[::-1], [0.]]) + tail) / np.exp(ln - ln[0])
def model(M200, c): return GK * (halo(M200, c, r) + 1.2e10 + disc(r)[0]) / r
paper = lambda rd, g=4.55: 1 + (g - 1) * (r / rd) / (1 + r / rd)
flat = lambda g: g + 0 * r
say("SWP1 post hoc: the star counts behind the 50 kpc mass. Information, no vote. kappa = 1/2, 5.41, L* FITTED; footings never pooled.\n")
check("known answer: counts r^-4.5, flat 200 km/s, b 0.65 give s = 200 / sqrt(3.2) = " + f"{200 / np.sqrt(3.2):.3f}: {np.sqrt(at(sig2(flat(4.5), 0 * r + 4e4, .65), 50.)):.3f}", abs(np.sqrt(at(sig2(flat(4.5), 0 * r + 4e4, .65), 50.)) - 200 / np.sqrt(3.2)) < .05)
say("\nslope of the paper's star counts at 35, 50 and 100 kpc: " + "; ".join(f"r_dens {rd:.0f} kpc: " + ", ".join(f"{at(paper(rd), x):.2f}" for x in (35., 50., 100.)) for rd in (10., 15., 20.)))
CUT = ((3.34, 5.41), (3.27, 5.19), (3.28, 5.23)); BASE = []
for M50, M200 in CUT: c = brentq(lambda c: halo(M200 * 1e11, c, 50.) - (M50 * 1e11 - 1.2e10 - disc(50.)[0]), 1, 400); BASE.append((M200 * 1e11, c, model(M200 * 1e11, c)))
sun = lambda M, c: float(np.sqrt(GK * (halo(M, c, 8.178) + 1.2e10) / 8.178 + disc(8.178)[1]))
def fam(M, v0): return brentq(lambda c: sun(M, c) - v0, .5, 300)
say("\n== the same star speeds with the counts as measured ==\n  route 1: the equation above, at 50 kpc, no halo shape assumed.  route 2: the paper's own family (its stars, a standard halo, its speed at the Sun) refitted so that the speeds at 30 to 160 kpc come out the same")
rows = []; W = np.geomspace(30., 160., 14); LIMIT = S.band("RMv", "alt", "P5_V50")[0] - 3 * 3.04
for ref, name, g, err in COUNTS:
    v1, v2 = [], []
    for rd in (10., 15., 20.):
        M, c, V2 = BASE[0]; s2 = sig2(paper(rd), V2, .65); v1.append(float(np.sqrt(at(V2, 50.) + at(s2, 50.) * (g - at(paper(rd), 50.))))); v0 = sun(M, c); tgt = np.array([at(s2, x) for x in W])
        def miss(lm): m = 10 ** lm; q = sig2(flat(g), model(m, fam(m, v0)), .65); return float((((np.array([at(q, x) for x in W]) / tgt) ** .5 - 1) ** 2).sum())
        o = minimize_scalar(miss, bounds=(11.0, 12.9), method="bounded", options=dict(xatol=2e-3)); m = 10 ** o.x; v2.append(float(np.sqrt(at(model(m, fam(m, v0)), 50.))))
    rows.append(dict(ref=ref, counts=name, slope=g, error=err, route1=v1, route2=v2, votes_kept=[sum(x <= LIMIT for x in v1), sum(x <= LIMIT for x in v2)]))
    say(f"  {name:<50} r^-{g:<4} (arXiv:{ref}): route 1 {', '.join(f'{x:.0f}' for x in v1)}; route 2 {', '.join(f'{x:.0f}' for x in v2)} km/s for r_dens 10, 15, 20 kpc; alt's vote stays in {rows[-1]['votes_kept'][0]} / {rows[-1]['votes_kept'][1]} of 3")
lohi = []
for M, c, V2 in BASE:                            # the other two ways of cutting the Sagittarius stream, and the two published anisotropies, with the paper's own source for the counts
    for b in (.61, .68):
        s2 = sig2(paper(15.), V2, b); v0 = sun(M, c); tgt = np.array([at(s2, x) for x in W]); miss2 = lambda lm: float((((np.array([at(sig2(flat(4.55), model(10 ** lm, fam(10 ** lm, v0)), b), x) for x in W]) / tgt) ** .5 - 1) ** 2).sum())
        m = 10 ** minimize_scalar(miss2, bounds=(11.4, 12.7), method="bounded", options=dict(xatol=2e-3)).x; lohi.append(float(np.sqrt(at(model(m, fam(m, v0)), 50.))))
say(f"  the other two stream cuts and anisotropy 0.61 or 0.68 move route 2 only between {min(lohi):.0f} and {max(lohi):.0f} km/s (counts r^-4.55, r_dens 15 kpc)")
back = [float(np.sqrt(at(V2, 50.) + 0.)) for _, _, V2 in BASE]; V2 = BASE[0][2]; s2 = sig2(paper(15.), V2, .65); inv = float(np.sqrt(at(s2 * (paper(15.) - 1.3 - D(np.log(s2), lr)), 50.)))
check(f"turned back with the paper's own counts the equation returns the paper's speed: {inv:.2f} for {back[0]:.2f}", abs(inv - back[0]) < .1)
a1, a2 = [x for q in rows for x in q["route1"]], [x for q in rows for x in q["route2"]]; own = [q for q in rows if q["ref"] == "2404.09825"][0]; OUT.update(rows=rows, route1=[min(a1), max(a1)], route2=[min(a2), max(a2)], votes_kept=[sum(q["votes_kept"][0] for q in rows), sum(q["votes_kept"][1] for q in rows), 3 * len(rows)])
say(f"\n  **the paper prints 169.5. With the counts it cites, as published: {min(own['route2']):.0f} to {max(own['route2']):.0f} km/s by its own method, {min(own['route1']):.0f} to {max(own['route1']):.0f} without a halo shape. Alt's vote needs {LIMIT:.1f} or less: it stays in {OUT['votes_kept'][0]} (route 1) and {OUT['votes_kept'][1]} (route 2) of {OUT['votes_kept'][2]} cases over all twelve counts.** DESI's own analysis: 197 +- 6.")
a1, a2 = own["route1"], own["route2"]
say("\n== form B at 50 kpc against the values from the paper's own source of counts (information, no vote; error 3.0 km/s as printed) ==")
for f in FT:
    F = S.band("RMv", f, "P5_V50")[:2]; d = lambda x: MW.dist(x, 3.04, *F); lo, hi = (min(a1 + a2), max(a1 + a2)); OUT[f] = dict(band=F, d_low=d(lo), d_high=d(hi)); say(f"  [{f}] band {F[0]:.1f} to {F[1]:.1f}: the lowest reading {lo:.0f} is {d(lo):.1f} sigma outside, the highest {hi:.0f} is {d(hi):.1f} outside; inside the band for {np.mean([F[0] <= x <= F[1] for x in a1 + a2]):.0%} of the readings")
say("\n== the other way round: form B's own field, counts r^-3.9 to r^-5.42 at every radius, against the star speeds of the paper's best model ==")
def lawV2(Mb, a0): gn = GK * Mb / r ** 2 * 1e6 / 3.0857e19; g = .5 * (gn + np.sqrt(gn ** 2 + 4 * a0 * gn)); return g * r * 3.0857e19 / 1e6
for f in FT:
    P = lambda k: np.array(S.d["predictions"][f]["RMv"][k]["P5"]["Vc_sph"]); mid = P("B1_s1"); Mb = brentq(lambda m: at(lawV2(m * 1e10, A0[f]), 60.) - mid[3] ** 2, 1, 40) * 1e10; V = lawV2(Mb, A0[f]); near = [float(np.sqrt(at(V, x))) for x in (30., 40., 50., 60.)]
    check(f"[{f}] the bare law of one mass ({Mb / 1e10:.2f}e10) follows the sealed spherical speeds at 30 to 60 kpc to {max(abs(np.array(near) - mid)):.1f} km/s", max(abs(np.array(near) - mid)) < 3)
    q = []
    for g in (3.9, 4.55, 5.42):
        for rd in (10., 15., 20.): q.append([np.sqrt(at(sig2(flat(g), V, .65), x) / at(sig2(paper(rd), BASE[0][2], .65), x)) for x in (35., 50., 80., 120.)])
    q = np.array(q); OUT[f]["star speeds, form B over the paper's model"] = dict(radii=[35, 50, 80, 120], low=q.min(0).tolist(), high=q.max(0).tolist()); say(f"  [{f}] form B over the paper's model at 35, 50, 80, 120 kpc: " + ", ".join(f"{x:.2f} to {y:.2f}" for x, y in zip(q.min(0), q.max(0))))
OUT["failed checks"] = BAD; say(f"\nfailed checks: {BAD or 'none'}")
json.dump(OUT, open(os.path.join(HERE, "swp1_counts.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "swp1_counts.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if BAD else 0)
