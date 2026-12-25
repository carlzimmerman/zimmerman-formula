"""OCL3: the reading by the frozen rules, both footings side by side (never pooled). python3 -B -W ignore ocl3_read.py main|seen|rows1|rows2|rows3|table
Control: OCL3_FAKE=law|half|Newton OCL3_OUT=<folder> replaces every real motion by a made-up one (the real ones are then not opened); outputs go to that folder."""
import sys; from ocl3_lib import *
part = sys.argv[1]; FK = os.environ.get("OCL3_FAKE"); OD = os.environ["OCL3_OUT"] if FK else HERE; J, OUT = {}, []; FT = ("canonical", "alt")
def say(s): print(s, flush=True); OUT.append(s)
def fake(c, m):
    # gravity once per cluster, never per star (memory)
    g = np.random.default_rng(77); b, sh = doubles(**OTHER); n = len(m); C = c.set_index("id"); s, l = spread(C.M, C.R), spread(C.M, C.R, A0["canonical"]); C["s"] = dict(Newton=s, law=l, half=np.sqrt(s * l))[FK]; C = C.loc[m.id]; s = C.s.values; a, d = np.radians(m.ra.values), np.radians(m.dec.values); p = np.stack([-np.sin(a), np.cos(a), 0 * a], 1); q = np.stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], 1)
    V = g.normal(0, 22, (int(m.id.max()) + 1, 3))[m.id.values]; f = K * m.distance_50.values / 1e3; dep = 1 + g.normal(0, 1, n) * C.R.values / m.distance_50.values; o = g.integers(0, len(b), n); w = g.normal(0, 1, (2, n)) * s + (g.random(n) < sh) * np.stack([b[o], b[g.permutation(o)]])
    m["pmra"] = ((p * V).sum(1) / dep + w[0]) / f + 1.15 * m.pmra_error * g.normal(0, 1, n); m["pmdec"] = ((q * V).sum(1) / dep + w[1]) / f + 1.15 * m.pmdec_error * g.normal(0, 1, n); return m
c, m = load(motions=not FK); m = fake(c, m) if FK else m; tables(doubles(**FIT)[0]); DEF = lambda U: ~U.seen & (U.NJ <= 250)
def cache(use=DEF, **kw):
    s, U = pick(c, m, **kw); U = U[use(U)].reset_index(drop=True); G = dict(tuple(s[s.id.isin(U.id)].groupby("id"))); o = []
    for r in U.itertuples(): q = G[r.id]; o.append(across(q.ra.values, q.dec.values, q.pmra.values, q.pmdec.values, q.pmra_error.values, q.pmdec_error.values, q.pmra_pmdec_corr.values, r.distance_50))
    k = np.array([(abs(x[0]) < WIN).sum() >= 20 for x in o]); return U[k].reset_index(drop=True), [x for x, y in zip(o, k) if y]
def heaps(o, grow=1.1, f0=False, along=False): return [marg(l[:, :1] if f0 else l) for l in (like(x[1], x[3], grow=grow)[0] if along else like(x[0], x[2], grow=grow)[0] for x in o)]
def A(U, P, ft, mass=1., size=1., n=20):
    N, W = np.log10(spread(U.M * mass, U.R * size)), np.log10(spread(U.M * mass, U.R * size, A0[ft])); Q = Many(P); q = Q.fit(N, [W - N]); return float(q[0]), float(Q.draws(N, [W - N], q, n)[0]) if n else np.nan, float(np.exp(q[1]))
def row(lab, U, P, n=20, **kw):
    J[lab] = [len(U)] + [A(U, P, f, n=n, **kw)[:2] for f in FT]; r = J[lab]; say(f"{lab:44s} clusters {len(U):4d} | canonical A {r[1][0]:+.3f} +- {r[1][1]:.3f} | alt A {r[2][0]:+.3f} +- {r[2][1]:.3f}")
def full(lab, U, o):
    P = heaps(o); B = np.array([best(p) for p in P]); st = {f: A(U, P, f, n=40) for f in FT}; sy = {f: {} for f in FT}
    for k, kw in (("mass up", dict(mass=10 ** .1)), ("mass down", dict(mass=10 ** -.1)), ("size up", dict(size=10 ** .1)), ("size down", dict(size=10 ** -.1))):
        for f in FT: sy[f][k] = A(U, P, f, n=0, **kw)[0] - st[f][0]
    for k, gr in (("errors as quoted", 1.), ("errors 1.3", 1.3)):
        p = heaps(o, grow=gr)
        for f in FT: sy[f][k] = A(U, p, f, n=0)[0] - st[f][0]
    tables(doubles(**OTHER)[0]); p = heaps(o); tables(doubles(**FIT)[0])
    for f in FT: sy[f]["other doubles"] = A(U, p, f, n=0)[0] - st[f][0]
    v = [(x[0][abs(x[0]) < WIN], x[2][abs(x[0]) < WIN]) for x in o]; w = [np.full(len(y[0]), 10 ** b) for y, b in zip(v, B[:, 0])]; h = lambda ix: shape(np.concatenate([v[i][0] for i in ix]), np.concatenate([v[i][1] for i in ix]), np.concatenate([w[i] for i in ix]), 1.1); g = np.random.default_rng(4); n = len(U); sh, ds = h(range(n)), np.std([h(g.integers(0, n, n)) for _ in range(200)])
    z = [np.ones(n), np.log10(U.M.values) - 2.4, np.log10(U.R.values) - .5, np.log10(U.distance_50.values / 1000)]; Q = Many(P); q = Q.fit(np.zeros(n), z, c0=[-.5, .3, -.2, 0.]); d = Q.draws(np.zeros(n), z, q, 30); N = np.log10(spread(U.M, U.R)); J[lab] = dict(n=n, stars=int(sum(len(x[0]) for x in o)), shape=[float(sh), float(ds)], slopes=[[float(a), float(b)] for a, b in zip(q[1:4], d[1:4])])
    say(f"{lab}: {n} clusters, {J[lab]['stars']} stars | shape {sh:.2f} +- {ds:.2f}, {(sh - 2.4) / ds:+.1f} errors from 2.40"); say(f"  slopes of log speed: mass {q[1]:+.2f} +- {d[1]:.2f}, size {q[2]:+.2f} +- {d[2]:.2f} ({(-.1 - q[2]) / d[2]:.1f} errors below -0.10), distance {q[3]:+.2f} +- {d[3]:.2f}")
    for f in FT:
        y, a = sy[f], st[f]; mx = lambda *k: max(abs(y[i]) for i in k); e = float(np.sqrt(a[1] ** 2 + mx("mass up", "mass down") ** 2 + mx("size up", "size down") ** 2 + mx("errors as quoted", "errors 1.3") ** 2 + y["other doubles"] ** 2)); W = np.log10(spread(U.M, U.R, A0[f])); slow = (B[:, 0] + 3 * B[:, 1] < W).sum(); J[lab][f] = dict(A=a[0], d=a[1], e=e, tau=a[2], sys=y, slow=int(slow))
        ro = a[0] <= .95 - 3 * e and sh >= 2.4 + 3 * ds and q[2] <= -.1 - 2 * d[2]; w1 = "RULED OUT" if ro else "THE CLUSTERS FOLLOW THE LAW" if abs(a[0] - .95) <= 2 * e or a[0] > .85 else "CANNOT TELL"; w3 = "NOTHING EXTRA SEEN" if abs(a[0]) <= 2 * e else "SOMETHING EXTRA, OF ORDINARY SIZE" if a[0] > 2 * e and a[0] <= .7 - e else "CANNOT TELL"; J[lab][f]["words"] = [w1, w3]
        say(f"  {f}: A {a[0]:+.3f} +- {a[1]:.3f}, total error {e:.3f}, {(.95 - a[0]) / e:.1f} e below 0.95, own scatter {a[2]:.2f} | word 1 {w1} (before the starred rows) | word 3 {w3}"); say("     moves: " + ", ".join(f"{k} {x:+.3f}" for k, x in y.items())); say(f"     each 3 errors too slow for the law: {slow} of {n} | middle speeds: read {10 ** np.median(B[:, 0]):.3f}, law {10 ** np.median(W):.3f}, Newton {10 ** np.median(N):.3f} km/s")
if part == "main": full("FRESH small", *cache())
elif part == "seen": full("SEEN small", *cache(lambda U: U.seen & (U.NJ <= 250)))
elif part == "rows1":
    U, o = cache(); P = heaps(o); D, a = U.distance_50.values, U.age.values; R = U.R.values
    for lab, u in (("* nearer than 1.4 kpc", D < 1400), ("* beyond 1.4 kpc", D >= 1400), ("* older than 100 million years", a > 8), ("younger than 30 million years", a < 7.5), ("compact half", R < np.median(R)), ("wide half", R >= np.median(R))): i = np.flatnonzero(u); row(lab, U.iloc[i], [P[j] for j in i])
    row("* a quarter of the mass", U, P, mass=.25); row("half the mass", U, P, mass=.5); row("no doubles in the fit", U, heaps(o, f0=True)); row("part along the motion", U, heaps(o, along=True))
elif part == "rows2":
    for lab, kw in (("* errors below 0.05", dict(emax=.05)), ("* errors below 0.10", dict(emax=.1)), ("* membership above one half", dict(prob=.5)), ("RUWE below 1.15", dict(ruwe=1.15)), ("all distances to 3 kpc", dict(dmax=3000.))): U, o = cache(**kw); row(lab, U, heaps(o))
elif part == "rows3":
    s, U = pick(c, m); G0 = s.phot_g_mean_mag[s.id.isin(U.id[DEF(U)])].median(); say(f"brightness halves split at G {G0:.2f}"); R = c.set_index("id").R.loc[m.id].values
    for lab, kw in (("* brighter half of the stars", dict(more=m.phot_g_mean_mag < G0)), ("* fainter half of the stars", dict(more=m.phot_g_mean_mag >= G0)), ("inner half of the stars", dict(more=m.rho < R)), ("outer half of the stars", dict(more=m.rho >= R)), ("more than 250 stars", dict(use=lambda U: ~U.seen & (U.NJ > 250)))): U, o = cache(**kw); row(lab, U, heaps(o))
else:
    T = table(); t = c[(c.distance_50 >= 1500) & (c.distance_50 < 3000)]; i = t.o.values; k = (T["N"][i] <= 250) & (abs(T["Z"][i]) < 150); t, i = t[k], i[k]; old = np.sqrt((T["s_pmRA"][i] ** 2 + T["s_pmDE"][i] ** 2) / 2)
    if FK: new = old
    else: q = pq.read_table(os.path.join(BIG, "clusters.parquet"), columns=["id", "pmra_std", "pmdec_std"]).to_pandas().set_index("id").loc[t.id]; new = np.sqrt((q.pmra_std.values ** 2 + q.pmdec_std.values ** 2) / 2)
    r = np.log10(new / old); r = r[np.isfinite(r)]; g = np.random.default_rng(6); x, d = float(np.median(r)), float(np.std([np.median(g.choice(r, len(r))) for _ in range(1000)])); J["ratio"] = [len(r), x, d]; say(f"{len(r)} clusters of 1.5 to 3 kpc in both tables: log (new spread / old spread) {x:+.4f} +- {d:.4f}: word 2 " + ("YES, IN PART" if x <= -.05 and x <= -5 * d else "NO SIGN" if x >= -2 * d else "CANNOT TELL"))
    say(f"middle members: old {np.median(T['N'][i]):.0f}, new {t.n_stars.median():.0f}")
json.dump(J, open(os.path.join(OD, f"ocl3_{part}.json"), "w"), indent=1); open(os.path.join(OD, f"ocl3_{part}.out"), "w").write("\n".join(OUT) + "\n")
