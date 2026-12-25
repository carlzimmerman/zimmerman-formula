"""OCL2: the reading by the frozen rules. python3 -B -W ignore ocl2_read.py <canonical|alt> <main|rows1|rows2|other> -> ocl2_<part>_<footing>.out, .json
FAKE=<A put in>,<true errors over quoted>,<seed> in the environment replaces every DR4 speed by a made-up one and writes to OUT: a control of the whole program."""
import sys, ocl2_lib as T; from ocl2_lib import *
ft, part = sys.argv[1], sys.argv[2]; C, m = table(), members(); S = stars(C, m); V, X = bulk(C, m); J_ = {}; EM = float(os.environ.get("EMAX", T.EMAX)); law = lambda M, R: np.log10(spread(M, R, A0[ft])); New = lambda M, R: np.log10(spread(M, R))
if os.environ.get("FAKE"):
    a_, k_, s_ = os.environ["FAKE"].split(","); g = np.random.default_rng(700 + int(s_)); M, R = np.nan_to_num(C["MassJ"], nan=100.), np.nan_to_num(C["r50Jpc"], nan=3.); N_, W_ = New(M, R), np.log10(spread(M, R, A0["canonical"])); sg = 10 ** (N_ + float(a_) * (W_ - N_) + .1 * g.normal(size=len(M))); b, kp = doubles4(seed=50 + int(s_), med=4.8, wid=2.3, m1=1.2, qlo=.2, vis=1.8); n = len(m["c"]); VV = np.array([V.get(c, np.zeros(3)) for c in range(len(M))])[m["c"]]; a, d = np.radians(m["RA_ICRS"]), np.radians(m["DE_ICRS"]); U3 = np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], 1)
    S["RV"] = np.where(np.isfinite(S["RV"]), (U3 * VV).sum(1) + sg[m["c"]] * g.normal(size=n) + (g.random(n) < .5 * kp / (.5 * kp + .5)) * b[g.integers(0, len(b), n)] + np.array([.2, .1, 0, -.1, -.2, .3])[looks(C, m, np.arange(n))] + .1 * g.normal(size=n) + float(k_) * S["e"] * g.normal(size=n), np.nan); T.HERE = os.environ["OUT"]
def groups(U, J, off=None):
    o = np.zeros(6) if off is None else off; return [((S["RV"][j] - radial(m["RA_ICRS"][j], m["DE_ICRS"][j], V[c]) - o[looks(C, m, j)]), S["e"][j]) for c, j in zip(U, J)]
def sel(**kw): U, J = choose(C, m, S, **kw); q = [i for i, c in enumerate(U) if c in V]; return U[q], [J[i] for i in q]
_big = {}
def reading(U, J, mass=1., size=1., off=None, n=150, cut=None, alone=False, **kw):
    """strength A of these clusters; the share of doubles and the growth of the errors get the word of the big clusters, read with the same settings"""
    f = lambda U, J, a=1., b=1.: Line(groups(U, J, off), New(C["MassJ"][U] * a, C["r50Jpc"][U] * b), law(C["MassJ"][U] * a, C["r50Jpc"][U] * b), **kw); q = f(U, J, mass, size); cut = cut or dict(emax=EM); key = repr((cut, off is None, sorted(kw.items())))
    if not alone:
        if key not in _big: _big[key] = f(*sel(**{**cut, "small": "big"})).says()
        q.prior = _big[key]
    x = q.read(n); x["ratio"] = float(q.ratio(ASKY[ft], 1.)); return x
ASKY = dict(canonical=.507, alt=.491)   # OCL1's reading across the sky, small clusters
def sky(U):
    """OCL1's strength A across the sky, the same clusters"""
    M, R = C["MassJ"][U], C["r50Jpc"][U]; Q = L1.Many([L1.marg(L1.like(*X[c])[0]) for c in U]); N, W = New(M, R), law(M, R); q = Q.fit(N, [W - N]); return q[0], max(Q.draws(N, [W - N], q, 60)[0], .02)
def show(lab, U, J, r): J_[lab] = [float(r["A"]), float(r["e"]), len(U), int(sum(map(len, J)))]; say(f"{lab:46s} {len(U):3d} clusters {sum(map(len, J)):4d} stars  A {r['A']:+.2f} +- {r['e']:.2f}  doubles {r['f']:.2f}  errors x {r['k']:.2f}  law against OCL1's speed {r['ratio']:+.1f}"); J_[lab] += [r['ratio']]
OFF, nk = trend(C, m, S, V, emax=EM); U, J = sel(emax=EM)
if part == "main":
    say("offsets of the star classes, from the big clusters (km/s):", " ".join(f"{x:+.2f}" for x in OFF), "| stars", *nk); r = reading(U, J, off=OFF); show("MAIN small clusters, along the line of sight", U, J, r); show("   small clusters alone", U, J, reading(U, J, off=OFF, alone=True)); ub, jb = sel(emax=EM, small="big"); show("   the big clusters", ub, jb, reading(ub, jb, off=OFF, alone=True)); a, da = sky(ub); say(f"      the big ones across the sky: A {a:+.2f} +- {da:.2f}"); D = {}
    for lab, kw in (("masses 0.1 dex up", dict(mass=10 ** .1)), ("masses 0.1 dex down", dict(mass=10 ** -.1)), ("sizes 0.1 dex up", dict(size=10 ** .1)), ("sizes 0.1 dex down", dict(size=10 ** -.1)), ("other doubles", dict(recipe=dict(med=4.8, wid=2.3, m1=1.2, qlo=.2, vis=1.8))), ("no class offsets", dict(off=None))): x = reading(U, J, n=0, **{**dict(off=OFF), **kw}); D[lab] = x["A"] - r["A"]; say(f"   {lab:22s} {D[lab]:+.2f}")
    e = np.sqrt(r["e"] ** 2 + max(abs(D["masses 0.1 dex up"]), abs(D["masses 0.1 dex down"])) ** 2 + max(abs(D["sizes 0.1 dex up"]), abs(D["sizes 0.1 dex down"])) ** 2 + D["other doubles"] ** 2 + D["no class offsets"] ** 2); a, da = sky(U); J_["total"], J_["across"] = float(e), [float(a), float(da)]
    say(f"total error {e:.2f} | across the sky, the same clusters: A {a:+.2f} +- {da:.2f} | gap {r['A'] - a:+.2f}, {(r['A'] - a) / np.hypot(e, da):+.1f} errors | below the law's 1: {(1 - r['A']) / e:+.1f} errors")
elif part == "rows1":
    for lab, kw, rk in (("quoted errors believed", {}, dict(kk=[1.])), ("errors 1.6 times, held", {}, dict(kk=[1.6])), ("0.25 km/s of star-to-star offsets", {}, dict(extra=.25)), ("a quarter of the mass", {}, dict(mass=.25)), ("half the largest error", dict(emax=EM / 2), {}), ("one and a half times the largest error", dict(emax=EM * 1.5), {}), ("no cut on variable speeds", dict(gof=1e9), {}), ("stricter cut on variable speeds", dict(gof=2.), {})): ct = {**dict(emax=EM), **kw}; u, j = sel(**ct); show(lab, u, j, reading(u, j, off=OFF, n=80, cut=ct, **rk)) if len(u) > 2 else say(lab, "too few clusters")
elif part == "rows2":
    for lab, kw in (("membership above one half", dict(prob=.5)), ("eight stars or more", dict(need=8)), ("five stars or more", dict(need=5)), ("no colours left out", dict(col=(.3, 3.)))): ct = {**dict(emax=EM), **kw}; u, j = sel(**ct); show(lab, u, j, reading(u, j, off=OFF, n=80, cut=ct)); a, da = sky(u); say(f"      across the sky, the same clusters: A {a:+.2f} +- {da:.2f}")
    for lab, q in (("older than 100 million years", C["logAge50"][U] > 8), ("nearer than 500 pc", C["dist50"][U] < 500), ("beyond 500 pc", C["dist50"][U] >= 500)): i = np.flatnonzero(q); u, j = U[i], [J[t] for t in i]; show(lab, u, j, reading(u, j, off=OFF, n=80)) if len(u) > 2 else say(lab, "too few clusters")
else:
    sys.path.insert(0, os.path.join(T.O1, "second_program")); import s_lib as B; TB = B.clusters(); nm = {str(x).strip(): q for q, x in enumerate(TB["Name"])}; ids = np.array([nm[str(C["Name"][i]).strip()] for i in U]); sp = B.speeds(TB, ids)
    for k in (1., 1.3, 1.6): G = groups(U, J, OFF); r = B.fitA([v for v, e in G], [k * e for v, e in G], sp, los=True)[ft]; J_[f"tool B, errors x {k}"] = [float(r["A"]), float(r["e"])]; say(f"OCL1's second program's tool, errors x {k}: A {r['A']:+.2f} +- {r['e']:.2f}, share of doubles {r['f']:.2f}")
    b = B.fitA([X[c][0] for c in U], [1.1 * X[c][1] for c in U], sp)[ft]; J_["tool B across"] = [float(b["A"]), float(b["e"])]; say(f"the same tool across the sky, the same clusters: A {b['A']:+.2f} +- {b['e']:.2f}")
json.dump(J_, open(os.path.join(T.HERE, f"ocl2_{part}_{ft}.json"), "w"), indent=1); T.save(f"ocl2_{part}_{ft}.out")
