# GWP18, part C, run by gwp18.py: the light of WLS1's lone galaxies, each lens with its own supply and growth. The reading is gwp17.py's part C, unchanged; the lens tables have growth as one more side.
sys.path.insert(0, os.path.join(D23, "GWP16_light_of_lone_galaxies")); sys.argv = ["x", "sight"]; import gwp16_lib as Q; from gwp16_lib import heights, bfit, jack, lawmass, ring, NEAR, OUT, ALL, SYS, RG as RAD, RM
F = Q.Field(); m = F.tm(); s = F.s; Ms = 10 ** s.lms.values; Mg = np.where((s.kind == "radio").values, 1.33 * 10 ** s.lmhi.fillna(9).values, 10 ** s.lmg.fillna(9).values); M = 10 ** lawmass(s, ft); base = Q.WG.names(ft); am, mm = kw.get("am", .7), kw.get("mm", MS)
def lit(M0, X, a): return np.mean([RAD * Q.light(z["r"], z["m"], M0) for p in files(ft, M0, X, a) for z in [np.load(p)]], 0)
tab = {(M0, X, a): lit(M0, X, a) for M0 in mm for X in XS for a in AG}; w10 = np.clip(np.log10(M / 1e10), 0, 1)
def lens(X, a):
    o = 0
    for M0, q in [(mm[0], np.ones(len(M)))] if len(mm) == 1 else ((1e10, 1 - w10), (1e11, w10)): x = RM[None] / np.sqrt(M / M0)[:, None]; o = o + q[:, None] * np.interp(np.log(x), np.log(RAD), tab[M0, X, a]) / x
    return np.maximum(ring(o), 1e-4)
T3 = np.array([[lens(X, a) for X in XS] for a in AG]); n = np.arange(len(M)); keys = [(e, l) for e in ETA for l in LAM] + ([("17", 0.), ("17", 2.)] if iv == 0 else [])
for e, l in keys:
    old = e == "17"; X = S17.supply(Ms, Mg, l if old else e, ft); j, h = node(X, XS); h = h[:, None]; at = lambda k: (1 - h) * T3[k, j, n] + h * T3[k, j + 1, n]
    if old: y = .5 * (at(np.full(len(M), AG.index(.5))) + at(np.full(len(M), AG.index(1.))))
    else: k, q = node(am * 10 ** (l * share(Ms, Mg)), AG); y = (1 - q[:, None]) * at(k) + q[:, None] * at(k + 1)
    F.T["g18 %s %g" % (e, l)] = F.spread(y)
B = F.sums(base + ["g18 %s %g" % k for k in keys]); g = lambda q: jack(lambda x: heights(x, m, q, bfit(x, q), 0, ALL, (NEAR, OUT)), B); a_, _, c_ = g((0,)); n_, en, _ = g((0, 1)); hh = lambda q, k, r: (lambda t: (m[None] * t[..., 7 + k])[..., slice(*r)].sum() / (m[None] * t[..., 7])[..., slice(*r)].sum())(B.sum(0)[list(q)])
for i, (e, l) in enumerate(keys): k = len(base) + i; N = hh((0, 1), k, NEAR); q = hh((0,), k, OUT) / hh((0,), k, NEAR); R["%s %g" % (e, l) if e == "17" else "%g %g" % (e, l)] = dict(shape=float(q), height=float(N), zs=float((a_[1] - q * a_[0]) / np.hypot(np.sqrt(c_[1, 1] - 2 * q * c_[0, 1] + q * q * c_[0, 0]), SYS)), zh=float((n_[0] - N) / np.hypot(en[0], .12)))
if iv == 0:
    s17 = json.load(open(os.path.join(D23, "GWP17_when_the_charge_runs_out", "gwp17_C.json")))[ft][""]; ok = [abs(R["17 %g" % e][k] - s17[str(float(e))][k]) < .1 for e in (0, 2) for k in ("zs", "zh")]; L_ = "[%s] known answer 1, C: %s; %s" % (ft, "; ".join("eta %g: shape %+.2f, height %+.2f, GWP17 %+.2f, %+.2f" % (e, R["17 %g" % e]["zs"], R["17 %g" % e]["zh"], s17[str(float(e))]["zs"], s17[str(float(e))]["zh"]) for e in (0, 2)), "PASS" if all(ok) else "FAIL"); print(L_); open(os.path.join(HERE, "gwp18_light_%s.out" % ft), "w").write(L_ + "\n")
