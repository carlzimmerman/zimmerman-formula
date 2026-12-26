"""TID1, the widths: the reading by the frozen rules, both footings side by side (never pooled). python3 -B -W ignore tid1_read.py [fake tide|law|more seed]. With "fake" every real motion is replaced by a made-up one (the real ones are then not opened)."""
import sys; from tid1_flow import *
FK = sys.argv[2:4] if len(sys.argv) > 2 and sys.argv[1] == "fake" else None; OUT, J = [], {}; FT = ("canonical", "alt")
def say(s): print(s, flush=True); OUT.append(s)
c, m = flowload(motions=FK is None); kF, sF = doubles(**FIT); tables(kF); TG = ("fore", "sizeup", "sizedown", "massup", "massdown", "calm", "loose", "tight", "wide", "other", "more"); AV = {t: asked(t) for t in TG}; C = c.set_index("id"); ml, mu = faint(c, m, pick(c, m)[0]); ml, mu = dict(zip(c.id, ml)), dict(zip(c.id, mu))
if FK: g = np.random.default_rng(6000 + int(FK[1])); L = Library("", tmin=15.); kern, sh = doubles(**OTHER)
def get(use=lambda U: U.id == U.id, along=False, **kw):
    s, U = pick(c, m, **kw); U = U[use(U) & U.id.isin(AV["fore"].index)]; Q = dict(tuple(s[s.id.isin(U.id)].groupby("id"))); ids, o = [], []
    for r in U.itertuples():
        q = Q[r.id]
        if FK:
            V = bulk(r.l, r.b, r.distance_50, r.pl, r.pb, np.nan_to_num(r.radial_velocity)); dm = 10 ** g.normal(0, .1); rr = r._replace(M=r.M * dm, RJ=r.RJ * dm ** (1 / 3), R=r.R * 10 ** g.normal(0, .07)); h = spread(rr.M, rr.R, A0["canonical"])[0] * 10 ** g.normal(0, .05) if FK[0] == "law" else None; a = copy(L, rr, q, V, g, mu[r.id], min(ml[r.id], .8), kern, sh, heap=h, more=.15 if FK[0] == "more" else 0.)
        else: a = (q.ra.values, q.dec.values, q.pmra.values, q.pmdec.values, q.pmra_error.values, q.pmdec_error.values, q.pmra_pmdec_corr.values, r.distance_50)
        v, vl, e, el, _ = across(*a); v, e = (vl, el) if along else (v, e)
        if (abs(v) < WIN).sum() >= (12 if FK else 20): ids.append(r.id); o.append((v, e))
    return C.loc[ids].reset_index(), o
def test(U, o, t="fore", col="s", mass=1., size=1., **kw): return Test(widths(o, **kw), U, AV[t].loc[U.id, col].values, mass, size)
def whole(lab, U, o):
    t0 = test(U, o); P = t0.Q; sy = {f: {} for f in FT}; B0 = {f: t0.B(f)[0] for f in FT}; dB = {f: t0.dB(f) for f in FT}; base = lambda f, T, k=(1., 1.): None
    for t, k in (("sizeup", (1., 1.259)), ("sizedown", (1., .794)), ("massup", (1.259, 1.)), ("massdown", (.794, 1.)), ("calm", (1., 1.)), ("loose", (1., 1.)), ("tight", (1., 1.)), ("wide", (1., 1.)), ("other", (1., 1.)), ("more", (1., 1.))):
        x = Test.__new__(Test); x.Q, x.U, x.T = P, U, AV[t].loc[U.id, "s"].values; x.N = np.log10(spread(U.M * k[0], U.R * k[1])); x.W = {f: np.log10(spread(U.M * k[0], U.R * k[1], A0[f])) for f in A0}
        for f in FT: sy[f][t] = x.B(f)[0] - B0[f]
    for n, gr in (("errors as quoted", 1.), ("errors 1.3", 1.3)):
        x = test(U, o, grow=gr)
        for f in FT: sy[f][n] = x.B(f)[0] - B0[f]
    mx = lambda y, *k: max(abs(y[i]) for i in k); m50 = 10 ** np.median([best(p)[0] for p in widths(o)]); J[lab] = dict(n=len(U)); say(f"{lab}: {len(U)} clusters, {sum(len(v) for v, _ in o)} stars | middle widths (km/s): read {m50:.3f}, Newton {10 ** np.median(t0.N):.3f}, Newton with tide and doubles {10 ** np.median(t0.T):.3f}, law {10 ** np.median(t0.W['canonical']):.3f} / {10 ** np.median(t0.W['alt']):.3f}")
    for f in FT:
        y = sy[f]; e = float(np.sqrt(dB[f] ** 2 + mx(y, "sizeup", "sizedown") ** 2 + mx(y, "massup", "massdown") ** 2 + mx(y, "calm", "loose", "tight", "wide") ** 2 + mx(y, "other", "more") ** 2 + mx(y, "errors as quoted", "errors 1.3") ** 2)); J[lab][f] = dict(B=B0[f], d=dB[f], e=e, moves=y); say(f"  {f}: B {B0[f]:+.3f} +- {dB[f]:.3f}, total error {e:.3f} | law's 0.97 lies {(.97 - B0[f]) / e:.1f} e above | on Newton alone A {t0.B(f, 'N')[0]:+.3f}"); say("     moves: " + ", ".join(f"{k} {v:+.3f}" for k, v in y.items()))
    s, ds = t0.slopes(30); Z = np.stack([0 * t0.T + 1, np.log10(U.M.values), np.log10(U.R.values), np.log10(U.distance_50.values)], 1); a = np.linalg.lstsq(Z, t0.T, rcond=None)[0][1:]; q = P.fit(t0.N, [t0.T - t0.N, 0 * t0.N + 1], c0=[.8, .02]); dq = P.draws(t0.N, [t0.T - t0.N, 0 * t0.N + 1], q, 30); v = t0.rivals(); b0 = v["Newton and tide (none)"][0]
    say(f"  slopes of log width: mass {s[0]:+.2f} +- {ds[0]:.2f} (asked by the tide {a[0]:+.2f}, by the law +0.26), size {s[1]:+.2f} +- {ds[1]:.2f} (asked {a[1]:+.2f}, law -0.03), distance {s[2]:+.2f} +- {ds[2]:.2f} (asked {a[2]:+.2f})"); say(f"  the tide's own pattern, beside a free factor: strength {q[0]:+.2f} +- {dq[0]:.2f} (1 = as asked, 0 = Newton times a number), factor {q[1]:+.3f} +- {dq[1]:.3f} dex"); say("  log likelihood less that of Newton with tide and doubles (no free number): " + ", ".join(f"{k} {x[0] - b0:+.1f}" + ("" if np.isnan(x[1]) else f" [{x[1]:+.2f}]") for k, x in v.items() if x[0] != b0)); J[lab].update(slopes=[list(map(float, s)), list(map(float, ds)), list(map(float, a))], pattern=[float(q[0]), float(dq[0]), float(q[1]), float(dq[1])], lnL={k: [float(x[0] - b0), float(x[1])] for k, x in v.items()})
def row(lab, U, o, i=None, **kw):
    if i is not None: i = np.flatnonzero(i); U, o = U.iloc[i].reset_index(drop=True), [o[j] for j in i]
    x = test(U, o, **kw); J[lab] = [len(U)] + [[x.B(f)[0], x.dB(f, n=20)] for f in FT]; r = J[lab]; say(f"{lab:46s} n {len(U):4d} | canonical B {r[1][0]:+.3f} +- {r[1][1]:.3f} | alt B {r[2][0]:+.3f} +- {r[2][1]:.3f}")
OLD = lambda U: (U.age > 8) & (U.NJ <= 250); U, o = get(OLD); se = U.seen.values
def part(k): i = np.flatnonzero(k); return U.iloc[i].reset_index(drop=True), [o[j] for j in i]
whole("ALL SMALL OLD", U, o); whole("not read before by OCL1", *part(~se)); whole("read before by OCL1", *part(se))
say("rows"); D, a, x = U.distance_50.values, U.age.values, (U.R / U.RJ).values
for lab, k in (("* nearer than 1.2 kpc", D < 1200), ("* beyond 1.2 kpc", D >= 1200), ("* over 250 million years", a > 8.4), ("* 100 to 250 million years", a <= 8.4), ("* size under 0.35 of the tidal radius", x < .35), ("* size over 0.35 of the tidal radius", x >= .35)): row(lab, U, o, k)
for lab, kw in (("* errors below 0.08 km/s", dict(emax=.08)), ("* RUWE below 1.15", dict(ruwe=1.15)), ("* membership above one half", dict(prob=.5))): row(lab, *get(OLD, **kw))
row("no doubles in the fit (asked widths unchanged)", U, o, f0=True)
row("along the clusters' own motion", *get(OLD, along=True), col="sl")
row("30 to 100 million years", *get(lambda U: (U.age > 7.5) & (U.age <= 8) & (U.NJ <= 250))); row("under 30 million years", *get(lambda U: (U.age <= 7.5) & (U.NJ <= 250))); row("more than 250 stars, over 100 million years", *get(lambda U: (U.age > 8) & (U.NJ > 250)))
nm = "tid1_read" + ("" if FK is None else "_fake_" + "_".join(FK)); P = HERE if FK is None else BIG; json.dump(J, open(os.path.join(P, nm + ".json"), "w"), indent=1); open(os.path.join(P, nm + ".out"), "w").write("\n".join(OUT) + "\n")
