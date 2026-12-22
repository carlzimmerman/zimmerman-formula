#!/usr/bin/env python3
"""OMW1, looks taken AFTER the frozen fit: python3 -B omw1_posthoc.py. Writes omw1_posthoc.json / .out. No word of the lane rests on them.
P1 measured over model speed, row by row, at the census star mass, no fit. P2 which rows one form B field fits. P3 the a0 each part of the Galaxy asks for.
P4 a ring of further ordinary matter in the disc. Information only. Adopts nothing; kappa = 1/2 FITTED; not theory closed."""
import json, math, sys; sys.dont_write_bytecode = True
import numpy as np
import omw1 as O
from scipy.special import ellipk
from scipy.stats import chi2 as CHI2
from scipy.optimize import minimize
FT = ("canonical", "alt"); say, OUT = O.Out(), {}; O.sag_load(); q = json.load(open(O.os.path.join(O.HERE, "omw1_fit.json"))); EPS, TAU = q["errors"]["eps"], q["errors"]["tau"]; O.set_eps(EPS)
RI = json.load(open(O.os.path.join(O.REPO, "closure_2026_12_21", "MGR1_milky_way_gate_rescore", "mgr1.json")))["rings"]; own, cep = np.array(RI["e"]), np.array(RI["ceph"]); R1, V1 = O.D1["R"], O.D1["V"]
f = lambda V2, r: math.sqrt(np.interp(math.log(r), O.lnR, V2)); n = q["NFW2"]; NV = O.nfw_sph(n["s"], n["lM"], n["lc"])

# ---- P1
say("OMW1 after the fit (post hoc; no word rests on this)\nP1: measured speed over model speed, census star mass, nothing fitted (NFW2: its best fit). Rings: own error; all rings share a further 5 to 6 km/s"); P1 = []
B = {ft: O.law_sph(ft) for ft in FT}; pl = lambda V2, R, s: float(np.sqrt(O.plane(V2, np.array([R]), s))[0])
def line(nm, R, v, a, b, m): P1.append(dict(row=nm, R=R, V=v, lo=a, hi=b, over=dict(zip(("canonical", "alt", "NFW2"), [v / x for x in m])))); say(f"  {nm:28s} {R:6.1f} kpc  {v:6.1f} -{a:.1f} +{b:.1f}   " + "   ".join(f"{v / x:.3f}" for x in m))
say(f"  {'':28s} {'':10s}  measured          canonical  alt   rival")
for i in np.argsort(R1 + 100 * ~cep): line("Cepheid ring" if cep[i] else "giants' ring", float(R1[i]), float(V1[i]), own[i], own[i], [pl(B[ft], R1[i], 1.0) for ft in FT] + [pl(NV, R1[i], n["s"])])
for k, (R, v, a, b) in O.DISC.items(): line(O.NAMES[k], R, v, a, b, [pl(B[ft], R, 1.0) for ft in FT] + [pl(NV, R, n["s"])])
for r, y, c in zip(O.H2["r"], O.H2["y"], np.sqrt(np.diag(O.H2["C"]))): v = math.exp(y); line("DESI halo stars", r, v, v * c, v * c, [f(B[ft], r) for ft in FT] + [f(NV, r)])
for k, (r, y, a, b) in O.HALO.items(): v = math.exp(y); line(O.NAMES[k], r, v, v * a, v * b, [f(B[ft], r) for ft in FT] + [f(NV, r)])
OUT["P1"] = P1
# the step: how much the ratio jumps between the rings inside 11 kpc and those beyond 12; the shared error drops out
inn, out = R1 < 11, R1 > 12; w = 1 / (own ** 2 + EPS ** 2)
for ft in FT:
    d = V1 - np.sqrt(O.plane(B[ft], R1, 1.0)); a, b = [(d[k] * w[k]).sum() / w[k].sum() for k in (inn, out)]; e = math.sqrt(1 / w[inn].sum() + 1 / w[out].sum()); OUT.setdefault("step", {})[ft] = dict(inner=a, outer=b, step=b - a, err=e); say(f"  [{ft}] rings minus form B: {a:+.1f} km/s at 8 to 11 kpc, {b:+.1f} beyond 12; step {b - a:+.1f} +- {e:.1f} km/s (own errors and eps only; star mass fixed)")

# ---- P2, P3: rings cut by place
D0 = dict(V=O.D1["V"].copy(), R=O.D1["R"].copy(), C=O.D1["C"].copy(), iC=O.D1["iC"].copy())
def ring_cut(keep): O.D1["R"], O.D1["V"], O.D1["C"] = D0["R"][keep], D0["V"][keep], D0["C"][np.ix_(keep, keep)]; O.D1["iC"] = np.linalg.inv(O.D1["C"]); O.NDAT["D1"] = int(keep.sum())
def ring_all(): ring_cut(np.ones(17, bool))
HALO = ("H1", "H2", "H3", "H4", "H5", "H6", "H7"); near = ("H1", "H2", "H3", "H4", "H5"); allr = np.ones(17, bool)
SETS = [("everything", allr, O.ALL), ("30 to 220 kpc only", None, HALO), ("rings 8 to 11 kpc and 30 to 220", inn, ("D1",) + HALO), ("rings 12 to 17, both at 20, and 30 to 220", out, ("D1", "D2", "D3") + HALO), ("the disc only, 8 to 20", allr, ("D1", "D2", "D3")), ("rings 8 to 11 only", inn, ("D1",)), ("rings 12 to 17 and both at 20", out, ("D1", "D2", "D3"))]
say(f"\nP2 and P3: form B on parts of the data (star mass with its prior, eps {EPS:.1f} km/s, tau {100 * TAU:.1f} per cent). Unchanged law: chi^2 and p. Then with a0 free: the a0 that part asks for"); OUT["parts"] = {}
import omw1_fit as Z
for nm, keep, use in SETS:
    if keep is not None: ring_cut(keep)
    N = sum(O.NDAT[k] for k in use); t = []
    for ft in FT:
        x, c, g, v = O.fit_B(ft, TAU, use); y, ca, ga, va = O.fit_B(ft, TAU, use, free=("a",)); lo, hi = Z.ranges(ga, va, 1, ca, 0.05, 8.0); a0 = O.MOD.A0[ft] * 1e10; p = float(CHI2.sf(c, N)); OUT["parts"].setdefault(nm, {})[ft] = dict(N=N, chi2=c, p=p, star=x["s"], a0=y["a"] * a0, a0_lo=None if lo is None else lo * a0, a0_hi=None if hi is None else hi * a0, star_a0=y["s"], chi2_a0=ca)
        t.append(f"{ft} chi^2 {c:5.1f} (p {p:.2g}), star mass x {x['s']:.2f}; a0 wanted {y['a'] * a0:.2f} [{'open' if lo is None else f'{lo * a0:.2f}'}, {'open' if hi is None else f'{hi * a0:.2f}'}] e-10, star mass x {y['s']:.2f}")
    ring_all(); say(f"  {nm:42s} ({N:2d} numbers): " + "\n" .join([t[0], " " * 60 + t[1]]))

# ---- P4: a ring of further ordinary matter in the disc
def ring_pull(m, a0, wid, R):
    """V^2 in the plane of a ring of mass m (Msun), Gaussian in radius (centre a0, width wid), 0.3 kpc thick; and its mass inside r made round, on RG"""
    a = np.linspace(max(1.0, a0 - 4 * wid), a0 + 4 * wid, 121); s = a * np.exp(-0.5 * ((a - a0) / wid) ** 2); s = m * s / s.sum(); h = 0.3
    def phi(R): Q = (R[:, None] + a) ** 2 + h * h; return -(2 * O.G / math.pi) * (s * ellipk(4 * R[:, None] * a / Q) / np.sqrt(Q)).sum(1)
    d = 0.02; return R * (phi(R + d) - phi(R - d)) / (2 * d), np.array([s[a <= r].sum() for r in O.RG])
_law, _bar, _bp = O.law_sph, O.bar_sph, O.bar_plane
def with_ring(m, a0, wid):
    Mr = ring_pull(m, a0, wid, np.array([10.0]))[1]
    O.bar_sph = lambda s, hot=0.0: _bar(s, hot) + O.G * Mr / O.RG; O.bar_plane = lambda R, s: _bp(R, s) + ring_pull(m, a0, wid, np.atleast_1d(np.asarray(R, float)))[0]
def no_ring(): O.bar_sph, O.bar_plane = _bar, _bp
r = np.array([5.0, 11.0, 30.0]); v2, mr = ring_pull(1e10, 14.0, 1.0, r); say(f"\nP4: a ring of further ordinary matter (check: far away a ring of 1e10 Msun at 14 kpc pulls like a point: V^2 at 30 kpc {v2[2]:.0f} against {O.G * 1e10 / 30:.0f}; inside it pulls outward: {v2[1]:.0f} at 11 kpc)"); OUT["ring"] = {}
for ft in FT:
    base = q[ft]["chi2"]; best = []
    for a0 in (11.0, 11.5, 12.0, 13.0, 14.0, 15.0, 16.0):
        for wid in (0.7, 2.0):
            def g(x, parts=False):
                if x[1] < 0 or not 0.3 < x[0] < 3: return 1e6
                with_ring(x[1] * 1e10, a0, wid); V2 = O.law_sph(ft, x[0]); c = O.rows(V2, x[0], O.ALL, TAU, parts=parts); no_ring(); return (c[0] + O.star(x[0]), c[1]) if parts else c + O.star(x[0])
            m = minimize(g, [1.0, 0.8], method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-3, maxiter=300, initial_simplex=[[1.0, 0.8], [1.05, 0.8], [1.0, 1.2]])); best.append((m.fun, a0, wid, m.x[1], m.x[0], g))
    best.sort(key=lambda t: t[0]); c, a0, wid, m, s, g = best[0]; lo, hi = Z.ranges(g, np.array([s, m]), 1, c, 0.2, 10.0); OUT["ring"][ft] = dict(chi2=c, gain=base - c, R=a0, width=wid, mass_e10=m, lo=lo, hi=hi, star=s, p=float(CHI2.sf(c, 27)), scan=[dict(chi2=b[0], R=b[1], width=b[2], mass_e10=b[3], star=b[4]) for b in best], parts=g([s, m], True)[1])
    say(f"  [{ft}] best ring: {m:.2f} [{lo:.2f}, {hi:.2f}] e10 Msun at {a0:.1f} kpc, width {wid} kpc, star mass x {s:.2f}: chi^2 {base:.1f} -> {c:.1f} (p {CHI2.sf(c, 27):.2g} for 30 - 3); others: " + "; ".join(f"{b[1]:.1f}/{b[2]}: {b[3]:.2f}e10, {b[0]:.1f}" for b in best[1:7])); say("     chi^2 by row: " + ", ".join(f"{k} {v:.1f}" for k, v in OUT["ring"][ft]["parts"].items()))
# the like-for-like rival with the same ring: is the ring wanted by any smooth halo?
nb = q["NFW2"]["chi2"]; best = []
for a0, wid in ((11.0, 2.0), (11.5, 2.0), (12.0, 2.0), (12.0, 0.7)):
    def g(x, parts=False):
        if x[1] < 0 or not 0.3 < x[0] < 3 or not (10.5 < x[2] < 13.5 and 0 < x[3] < 2): return 1e6
        with_ring(x[1] * 1e10, a0, wid); V2 = O.nfw_sph(x[0], x[2], x[3]); c = O.rows(V2, x[0], O.ALL, TAU, parts=parts); no_ring(); return (c[0] + O.star(x[0]), c[1]) if parts else c + O.star(x[0])
    x0 = [n["s"], 0.4, n["lM"], n["lc"]]; m = minimize(g, x0, method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-3, maxiter=900, initial_simplex=[x0] + [[x0[j] + (d if j == i else 0) for j in range(4)] for i, d in enumerate((0.05, 0.3, 0.1, 0.1))])); best.append((m.fun, a0, wid, m.x, g))
best.sort(key=lambda t: t[0]); c, a0, wid, x, g = best[0]; lo, hi = Z.ranges(g, np.array(x), 1, c, 0.2, 10.0); OUT["ring"]["NFW2"] = dict(chi2=c, gain=nb - c, R=a0, width=wid, mass_e10=x[1], lo=lo, hi=hi, star=x[0], lM=x[2], c=10 ** x[3], p=float(CHI2.sf(c, 25)))
say(f"  [rival NFW2] best ring: {x[1]:.2f} [{lo:.2f}, {hi:.2f}] e10 Msun at {a0:.1f} kpc, width {wid} kpc, star mass x {x[0]:.2f}, halo log M {x[2]:.2f}, c {10 ** x[3]:.1f}: chi^2 {nb:.1f} -> {c:.1f} (p {CHI2.sf(c, 25):.2g} for 30 - 5)")
MOD = O.MOD; say(f"  for scale: all gas of the census {MOD.M_parts(200.0)[1] / MOD.MSUN / 1e10:.2f}e10 Msun, all stars {MOD.M_parts(200.0)[0] / MOD.MSUN / 1e10:.2f}e10")
O.save(OUT, say, "omw1_posthoc")
