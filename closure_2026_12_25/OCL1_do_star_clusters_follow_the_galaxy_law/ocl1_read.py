"""OCL1: the reading by the frozen rules. python3 -B -W ignore ocl1_read.py canonical|alt main|rows1|rows2|table|los -> ocl1_<part>_<footing>.out, .json"""
import sys; import ocl1_lib as L; from ocl1_lib import *
ft, part = sys.argv[1], sys.argv[2]; C, m = table(), members(); J = {}; FK = os.environ.get("OCL1_FAKE")
if FK: C, m = fake(C, m, *FK.split(",")[:1], cut=float((FK.split(",") + ["0"])[1])); HERE = os.environ["OCL1_OUT"]; BIG = HERE; L.HERE = HERE   # control only: made-up motions, outputs elsewhere
def cache(**kw):
    """parts of the motions of all clusters with these cuts"""
    k, U = pick(m, C, **kw); o = []
    for i in U: j = np.flatnonzero(k & (m["c"] == i)); vx, vl, ex, el, V = across(m["RA_ICRS"][j], m["DE_ICRS"][j], m["pmRA"][j], m["pmDE"][j], m["e_pmRA"][j], m["e_pmDE"][j], m["pmRApmDECor"][j], C["dist50"][i]); o.append((vx, ex, vl, el, V, j))
    return U, o
def strength(U, o, use=None, grow=1.1, mass=1., size=1., f0=False, along=False, n=40, need=20):
    """A, error from clusters drawn again, own scatter, slopes with mass and size, points of each cluster"""
    M, R, NJ = C["MassJ"][U] * mass, C["r50Jpc"][U] * size, C["NJ"][U]; u = (NJ <= 250) if use is None else use(U); u &= np.array([(abs(q[2 if along else 0]) < WIN).sum() >= need for q in o]); I = np.flatnonzero(u); P = []
    for i in I: l, _ = like(*(o[i][2:4] if along else o[i][:2]), grow=grow); P.append(marg(l[:, :1] if f0 else l))
    N, W = np.log10(spread(M, R))[I], np.log10(spread(M, R, A0[ft]))[I]; Q = Many(P); q = Q.fit(N, [W - N]); d = Q.draws(N, [W - N], q, n)[0] if n else np.nan; B = np.array([best(p) for p in P]); return dict(A=q[0], d=float(d), tau=float(np.exp(q[1])), B=B, N=N, W=W, I=I, Q=Q, M=M[I], R=R[I])
def boxy(o, r, grow=1.1, nb=200):
    v = [(o[i][0][abs(o[i][0]) < WIN], o[i][1][abs(o[i][0]) < WIN], 10 ** b[0]) for i, b in zip(r["I"], r["B"])]; f = lambda ix: shape(np.concatenate([v[i][0] for i in ix]), np.concatenate([v[i][1] for i in ix]), np.concatenate([np.full(len(v[i][0]), v[i][2]) for i in ix]), grow); g = np.random.default_rng(4); return f(range(len(v))), np.std([f(g.integers(0, len(v), len(v))) for _ in range(nb)])
def show(lab, r): J[lab] = [float(r["A"]), float(r["d"]), int(len(r["I"]))]; say(f"{lab:46s} clusters {len(r['I']):3d}  A {r['A']:+.3f} +- {r['d']:.3f}, own scatter {r['tau']:.2f}")
if part == "main":
    U, o = cache(); r = strength(U, o); show("MAIN small clusters", r); sysd = {}
    for lab, kw in (("masses 0.1 dex up", dict(mass=10 ** .1)), ("masses 0.1 dex down", dict(mass=10 ** -.1)), ("sizes 0.1 dex up", dict(size=10 ** .1)), ("sizes 0.1 dex down", dict(size=10 ** -.1)), ("errors as quoted", dict(grow=1.)), ("errors 1.3 times", dict(grow=1.3))): x = strength(U, o, n=0, **kw); sysd[lab] = x["A"] - r["A"]; say(f"   {lab:22s} {x['A'] - r['A']:+.3f}")
    L.tables(doubles(500., seed=77, share=.5, med=4.8, wid=2.3, steep=4., m1=.7)[0]); x = strength(U, o, n=0); sysd["other doubles"] = x["A"] - r["A"]; say(f"   other recipe of doubles {x['A'] - r['A']:+.3f}"); L.tables(); v = sysd; e = np.sqrt(r["d"] ** 2 + max(abs(v["masses 0.1 dex up"]), abs(v["masses 0.1 dex down"])) ** 2 + max(abs(v["sizes 0.1 dex up"]), abs(v["sizes 0.1 dex down"])) ** 2 + max(abs(v["errors as quoted"]), abs(v["errors 1.3 times"])) ** 2 + v["other doubles"] ** 2)
    b, db = boxy(o, r); J["total error"], J["shape"], J["shape error"] = float(e), float(b), float(db); say(f"total error {e:.3f}: {(.95 - r['A']) / e:.1f} e below the law's 0.95, {r['A'] / e:.1f} e above Newton's 0 | shape {b:.2f} +- {db:.2f} (trimmed law sets: below 2.30)")
    s = r["B"][:, 0] + 3 * r["B"][:, 1] < r["W"]; s4 = r["B"][:, 0] + 3 * r["B"][:, 1] < np.log10(spread(r["M"] / 4, r["R"], A0[ft])); fa = r["B"][:, 0] - 3 * r["B"][:, 1] > r["N"]; J["slow"], J["slow4"], J["fast"] = float(s.mean()), float(s4.mean()), float(fa.mean()); say(f"clusters each 3 errors too slow for the law: {s.sum()} of {len(s)} ({s.mean():.2f}); with a quarter of the mass {s4.sum()} ({s4.mean():.2f}); too fast for Newton {fa.sum()} ({fa.mean():.2f})")
    say("middle speeds (km/s): read %.3f, law %.3f, Newton %.3f" % tuple(10 ** np.median(x) for x in (r["B"][:, 0], r["W"], r["N"]))); one = [0 * r["N"] + 1, np.log10(r["M"]) - 2.4, np.log10(r["R"]) - .5]; q = r["Q"].fit(0 * r["N"], one, c0=[-.5, .3, -.2]); d = r["Q"].draws(0 * r["N"], one, q, 30); J["slopes"] = [float(q[1]), float(d[1]), float(q[2]), float(d[2])]; say(f"slopes of log speed: with mass {q[1]:+.2f} +- {d[1]:.2f} (law +0.25, Newton +0.50), with size {q[2]:+.2f} +- {d[2]:.2f} (law 0, Newton -0.50)")
    x = np.log10(r["M"]); ed = np.quantile(x, [0, .25, .5, .75, 1])
    for i in range(4): u = (x >= ed[i]) & (x <= ed[i + 1]); say(f"   mass quarter {i + 1}: middle mass {10 ** np.median(x[u]):.0f}, read {10 ** np.median(r['B'][u, 0]):.3f}, law {10 ** np.median(r['W'][u]):.3f}, Newton {10 ** np.median(r['N'][u]):.3f} km/s")
    np.savez(os.path.join(BIG, f"points_{ft}.npz"), I=U[r["I"]], B=r["B"], N=r["N"], W=r["W"])
elif part in ("rows1", "rows2"):
    small = lambda U: C["NJ"][U] <= 250; U, o = cache()
    if part == "rows1":
        for lab, kw in (("* all clusters", dict(use=lambda U: C["NJ"][U] > 0)), ("clusters with more than 250 stars", dict(use=lambda U: C["NJ"][U] > 250)), ("* older than 100 million years", dict(use=lambda U: small(U) & (C["logAge50"][U] > 8))), ("younger than 30 million years", dict(use=lambda U: small(U) & (C["logAge50"][U] < 7.5))), ("* nearer than 500 pc", dict(use=lambda U: small(U) & (C["dist50"][U] < 500))), ("* beyond 500 pc", dict(use=lambda U: small(U) & (C["dist50"][U] >= 500))), ("* a quarter of the mass", dict(mass=.25)), ("half the mass", dict(mass=.5)), ("no doubles in the fit", dict(f0=True)), ("part along the motion", dict(along=True)), ("compact half", dict(use=lambda U: small(U) & (C["r50Jpc"][U] < 2.9)))): show(lab, strength(U, o, **kw))
    else:
        for lab, kw in (("* membership above one half, as in the claim", dict(prob=.5)), ("membership above 0.8", dict(prob=.8)), ("* speed errors below 0.1 km/s", dict(emax=.1)), ("speed errors up to 0.25 km/s", dict(emax=.25)), ("RUWE below 1.15", dict(ruwe=1.15)), ("stars brighter than G 14", dict(more=m["Gmag"] < 14)), ("* stars fainter than G 14", dict(more=m["Gmag"] >= 14))): U, o = cache(**kw); show(lab, strength(U, o, n=30));
        a, d = np.radians(m["RA_ICRS"]), np.radians(m["DE_ICRS"]); u = np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], 1); k = m["inrj"] == 1; cen = np.stack([np.bincount(m["c"][k], u[k, i], minlength=len(C["Name"])) for i in range(3)], 1); cen /= np.maximum(np.linalg.norm(cen, axis=1), 1e-9)[:, None]; rr = np.linalg.norm(u - cen[m["c"]], axis=1) * C["dist50"][m["c"]] / C["r50Jpc"][m["c"]]
        for lab, q in (("inner half of the stars", rr < 1), ("outer half of the stars", rr >= 1)): U, o = cache(more=q); show(lab, strength(U, o, n=30))
elif part == "table":
    t = (C["Type"] == "o") & (C["dist50"] < 3000) & (abs(C["Z"]) < 150) & (C["N"] <= 250) & (C["MassJ"] > 0) & (C["r50Jpc"] > 0); D = C["dist50"][t]; s = K * D / 1e3 * np.sqrt((C["s_pmRA"][t] ** 2 + C["s_pmDE"][t] ** 2) / 2); M, R = C["MassJ"][t], C["r50Jpc"][t]; y = np.log10(s); N, W = np.log10(spread(M, R)), np.log10(spread(M, R, A0[ft])); say("clusters of the claim's sample", t.sum()); say(f"their table's speed against the law's: middle {np.median(y - W):+.3f} dex, spread {1.4826 * np.median(abs(y - W - np.median(y - W))):.3f}")
    def fit(ix, w=None):
        X = np.c_[np.ones(len(ix)), np.log10(D[ix] / 1000), np.log10(M[ix]) - 2.4, np.log10(R[ix]) - .5]; h = np.ones(len(ix))
        for _ in range(12): b = np.linalg.lstsq(X * h[:, None] ** .5, y[ix] * h ** .5, rcond=None)[0]; r = y[ix] - X @ b; z = 1.4826 * np.median(abs(r)); h = np.minimum(1, 1.5 * z / np.maximum(abs(r), 1e-9))
        return b
    g = np.random.default_rng(5); n = len(y); b = fit(np.arange(n)); d = np.std([fit(g.integers(0, n, n)) for _ in range(300)], 0); J["distance"], J["mass"], J["size"] = [[float(b[i]), float(d[i])] for i in (1, 2, 3)]; say(f"slope of the table's log speed: with distance {b[1]:+.3f} +- {d[1]:.3f} (gravity 0), mass {b[2]:+.3f} +- {d[2]:.3f}, size {b[3]:+.3f} +- {d[3]:.3f}")
    ed = [0, 500, 1000, 1500, 2000, 2500, 3000]
    for a, c in zip(ed[:-1], ed[1:]): u = (D >= a) & (D < c); say(f"   {a}-{c} pc: {u.sum():4d} clusters, table {10 ** np.median(y[u]):.2f}, law {10 ** np.median(W[u]):.2f}, Newton {10 ** np.median(N[u]):.2f} km/s; strength A in the middle {np.median((y - N)[u] / (W - N)[u]):+.2f}")
    z = np.load(os.path.join(BIG, f"points_{ft}.npz")) if os.path.exists(os.path.join(BIG, f"points_{ft}.npz")) else None
    if z is not None: I = z["I"]; q = np.log10(K * C["dist50"][I] / 1e3 * np.sqrt((C["s_pmRA"][I] ** 2 + C["s_pmDE"][I] ** 2) / 2)); say(f"the same small near clusters: table {10 ** np.median(q):.3f} km/s, cleaned {10 ** np.median(z['B'][:, 0]):.3f}; table over cleaned {10 ** np.median(q - z['B'][:, 0]):.2f}")
else:
    U, o = cache(); k, W_ = los_stars(m, C, U); W_ = np.array([w for w in W_ if w in set(U)]); G = []
    for c in W_: j = np.flatnonzero(k & (m["c"] == c)); V = o[int(np.flatnonzero(U == c)[0])][4]; G.append((m["RV"][j] - radial(m["RA_ICRS"][j], m["DE_ICRS"][j], V) , m["e_RV"][j]))
    M, R = C["MassJ"][W_], C["r50Jpc"][W_]; N, W = np.log10(spread(M, R)), np.log10(spread(M, R, A0[ft])); Q = Los(G, N, W - N); a, d = Q.best(); d = max(d, Q.draws()); J["los"] = [a, d]; r = strength(U, o, use=lambda U: np.isin(U, W_)); say(f"{len(W_)} clusters, {sum(len(x[0]) for x in G)} stars. Along the line of sight A {a:+.2f} +- {d:.2f}; across the sky, same clusters, A {r['A']:+.2f} +- {r['d']:.2f}; both only bounds from above"); J["across, same clusters"] = [r["A"], r["d"]]
json.dump(J, open(os.path.join(HERE, f"ocl1_{part}_{ft}.json"), "w"), indent=1); save(f"ocl1_{part}_{ft}.out")
