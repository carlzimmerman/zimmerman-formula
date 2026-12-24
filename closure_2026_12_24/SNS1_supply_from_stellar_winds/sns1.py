"""SNS1: discs (A line widths, B last rings) and the light of lone galaxies (C) with the winds' supply; programs of GWP18, only the supply is new.
python3 -W ignore -B sns1.py plant | A FT | B FT | C FT      -> _external_data/sns1/<part>_<FT>.json, sns1_plant.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; ARGS = sys.argv[1:]; from sns1_lib import *; import json, time; T0 = time.time(); sys.path.insert(0, os.path.join(D24, "GWP18_late_growth_and_gas_share")); sys.argv = ["gwp18.py", "none"]
import gwp18 as S; from gwp18 import S17, XS, AG, node, share, B16, B18, D23, D22; old = S17.supply; S17.supply = lambda Ms, Mg, eta, ft, *a: X(Ms, Mg, eta, ft) if isinstance(eta, str) else old(Ms, Mg, eta, ft, *a)
part, ft = ARGS[0], (ARGS + ["canonical"])[1]; R = {}; LG = []
def P(s): print(s, flush=True); LG.append(s)
def save(): json.dump(R, open(os.path.join(STORE, "%s_%s.json" % (part, ft)), "w"), default=float); print(part, ft, "%.0f s" % (time.time() - T0))
if part == "A":
    G = S.discs(); t = G.sample(); a0 = G.P.A0[ft]
    for n in ("law", "lensing", "moster"): j = G.judge(dict(t), n, a0, S.rng(), redraw=60); R[n] = {k: j[k] for k in ("beta", "err", "z", "thirds", "by_mass")}
    for n, e, kw in ROWS: kw = dict(kw); l = kw.pop("lam", 0.); j = G.judge(dict(t), ("g", ft, e, l, kw), a0, S.rng(), redraw=100 if n in ("main", "check, eta 2") else 20); R[n] = {k: j[k] for k in ("beta", "err", "z", "thirds", "by_mass")}
    save()
if part == "B":
    B = S.Edges(ft); G = S.discs(); a0 = G.P.A0[ft]
    for n in ("law", "lensing", "moster"): b, lv = B.slope(lambda T: G.old18(dict(T), n, a0)); R[n] = dict(beta=b, err=B.eb, z=b / B.eb, level=lv)
    for n, e, kw in ROWS: kw = dict(kw); l = kw.pop("lam", 0.); b, lv = B.slope(lambda T: S.logv(T, ft, e, l, **kw)); R[n] = dict(beta=b, err=B.eb, z=b / B.eb, level=lv)
    save()
if part == "C":
    sys.path.insert(0, os.path.join(D23, "GWP16_light_of_lone_galaxies")); sys.argv = ["x", "sight"]; import gwp16_lib as Q; from gwp16_lib import heights, bfit, jack, lawmass, ring, NEAR, OUT, ALL, SYS, RG as RAD, RM
    F = Q.Field(); m = F.tm(); s = F.s; Ms = 10 ** s.lms.values; Mg = np.where((s.kind == "radio").values, 1.33 * 10 ** s.lmhi.fillna(9).values, 10 ** s.lmg.fillna(9).values); M = 10 ** lawmass(s, ft); base = Q.WG.names(ft); w10 = np.clip(np.log10(M / 1e10), 0, 1); _l = {}
    def lit(M0, X_, a):
        if (M0, X_, a) not in _l: _l[M0, X_, a] = np.mean([RAD * Q.light(z["r"], z["m"], M0) for p in S.files(ft, M0, X_, a) for z in [np.load(p)]], 0)
        return _l[M0, X_, a]
    def lens(X_, a, mm):
        o = 0
        for M0, q in [(mm[0], np.ones(len(M)))] if len(mm) == 1 else ((1e10, 1 - w10), (1e11, w10)): x = RM[None] / np.sqrt(M / M0)[:, None]; o = o + q[:, None] * np.interp(np.log(x), np.log(RAD), lit(M0, X_, a)) / x
        return np.maximum(ring(o), 1e-4)
    n_ = np.arange(len(M)); _T = {}; keys = []
    for name, e, kw in ROWS:
        mm = kw.get("mm", S.MS); T3 = _T.setdefault(mm, None)
        if T3 is None: T3 = _T[mm] = np.array([[lens(x, a, mm) for x in XS] for a in AG])
        Xs = S17.supply(Ms, Mg, e, ft); j, h = node(Xs, XS); h = h[:, None]; at = lambda k: (1 - h) * T3[k, j, n_] + h * T3[k, j + 1, n_]; k, q = node(kw.get("am", .7) * 10 ** (kw.get("lam", 0.) * share(Ms, Mg)), AG); F.T["sns " + name] = F.spread((1 - q[:, None]) * at(k) + q[:, None] * at(k + 1)); keys.append(name)
        if name == "main": print("X of the lone lenses, 16, 50, 84 per cent:", np.percentile(Xs, (16, 50, 84)).round(1)); XL = np.percentile(Xs, (16, 50, 84))
    # ordinary halos by star mass, the ones CGS1 uses: cold NFW halo without an end, and the galaxy as a point
    sys.path.insert(0, os.path.join(D24, "CGS1_companions_by_gas_share")); import cgs1_lib as CL; h = CL.recipes()
    for rec in ("lensing", "moster"):
        Mh = 10 ** np.interp(np.log10(Ms), *h["TAB"][rec]); c = h["CC"](Mh); Rv = (3 * Mh / (800 * np.pi * h["RHOC"])) ** (1 / 3); mu = np.log(1 + c) - c / (1 + c); xg = np.geomspace(1e-4, 1e3, 4000)
        with np.errstate(all="ignore"): A_ = np.where(xg < 1, np.arccosh(np.maximum(1 / xg, 1)) / np.sqrt(np.abs(1 - xg ** 2)), np.arccos(np.minimum(1 / xg, 1)) / np.sqrt(np.abs(xg ** 2 - 1)))
        m2 = np.log(xg / 2) + A_; sig = np.gradient(m2, np.log(xg)) / (2 * xg ** 2); ds = m2 / xg ** 2 - sig; x = RM[None] / (Rv / c)[:, None]; y = CL.X5 / (1 + CL.X5) * (Mh / mu / np.pi / (Rv / c) ** 2)[:, None] * np.interp(np.log(x), np.log(xg), ds) / 1e6 + ((Ms + Mg)[:, None] / np.pi / RM[None] ** 2) / 1e6
        F.T["sns " + rec] = F.spread(np.maximum(ring(y), 1e-4)); keys.append(rec)
    B = F.sums(base + ["sns " + k for k in keys]); g = lambda q: jack(lambda x: heights(x, m, q, bfit(x, q), 0, ALL, (NEAR, OUT)), B); a_, _, c_ = g((0,)); n1, en, _ = g((0, 1)); hh = lambda q, k, r: (lambda t: (m[None] * t[..., 7 + k])[..., slice(*r)].sum() / (m[None] * t[..., 7])[..., slice(*r)].sum())(B.sum(0)[list(q)])
    for i, name in enumerate(["law"] + keys): k = 0 if name == "law" else len(base) + i - 1; N = hh((0, 1), k, NEAR); q = hh((0,), k, OUT) / hh((0,), k, NEAR); R[name] = dict(shape=float(q), height=float(N), zs=float((a_[1] - q * a_[0]) / np.hypot(np.sqrt(c_[1, 1] - 2 * q * c_[0, 1] + q * q * c_[0, 0]), SYS)), zh=float((n1[0] - N) / np.hypot(en[0], .12)))
    R["sky"] = dict(near=float(n1[0]), en=float(en[0]), X=list(map(float, XL))); save()
if part == "plant":
    G = S.discs(); t = G.sample(); ok = []
    for ft in FT:
        a0 = G.P.A0[ft]; W = ("g", ft, "muratov", 0., {}); o = {}
        for truth, mt in (("winds", W), ("the law alone", "law"), ("halos by star mass", "lensing")):
            rg = np.random.default_rng(7); q = []
            for _ in range(4): f = G.fore(dict(t, eg=t["eg"] * 0), mt, a0, e=1e-6); v = f + rg.normal(size=len(f)) * .06; u = dict(t, ms=t["ms"] + .12 * rg.normal(size=len(f)), mg=t["mg"] + .06 * rg.normal(size=len(f)), eg=np.full(len(f), .06)); u.pop("sl", None); u["mb"] = G.L10(10 ** u["ms"] + 10 ** u["mg"]); u["x"] = u["mg"] - u["ms"] - G.mid(np.clip(u["mb"], 8.5, 11.5)); q.append([G.beta(v - G.fore(u, z, a0), u["x"], u["mb"]) for z in (W, "law")])
            o[truth] = np.mean(q, 0), np.std(q, 0) / 2
            P("[%s] made-up line widths, truth %-20s: slope read with winds %+.4f +- %.4f, with the law alone %+.4f +- %.4f" % (ft, truth, o[truth][0][0], o[truth][1][0], o[truth][0][1], o[truth][1][1]))
        ok += [abs(o["winds"][0][0]) < .01, o["the law alone"][0][0] > .003 and abs(o["the law alone"][0][1]) < .01]; P("  check 2 %s" % ("PASS" if all(ok[-2:]) else "FAIL"))
    P(END); open(os.path.join(HERE, "sns1_plant.out"), "w").write("\n".join(LG) + "\n")
