"""SRT1 after the word, no votes: which numbers carry it, how far a slower rate is allowed, single discs, equal discs with short and long settling times, and the discs below 10^9 suns, which were outside the sample.
python3 -W ignore -B srt1_after.py FOOTING      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = HERE if os.path.exists(os.path.join(HERE, "FROZEN_CRITERIA.md")) else os.environ["SRT1_LANE"]; sys.path.insert(0, LANE); import srt1 as T, numpy as np; O, C, S, L10 = T.O, T.C, T.S, T.L10; OUT = []; ft = sys.argv[1]; a0 = T.A0[ft]
def P(s=""): print(s, flush=True); OUT.append(s)
W, D = T.skies(), O.get(); L, M, _ = T.lines(W, ft, "ALL"); fr = O.frame(D); z0 = np.zeros(len(D["r"])); N = T.nodes(D, a0, ft)
A = np.array([v["MEET"][0] for v in W[f"{ft}|LAW|ALL"]]); rng = np.random.default_rng(9); o = T.forecast(D, a0, fr, z0); n = len(o)
B = T.features(D, a0, np.repeat(o[None], 400, 0), np.array([np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(400)], float)).std(0); _, _, (z, Ci, e, g) = T.lines(W, ft, "ALL", B); K = np.linalg.inv(Ci)
XM, XT = T.XG["MEET"], T.XG["TURN"]; f = {c: T.fine(N, c) - z for c in T.CLOCKS}; at = lambda c, x: int(np.argmin(abs(T.XG[c] - x)))
P(f"== {ft}. Misfits as in the reading (its errors), for parts of the ten numbers. none = everything at rest; C = best with unsettled charge; G = plain loss by gas share, one free size")
for lab, k in (("all ten", range(10)), ("slopes only, no levels", (1, 2, 3, 5, 6, 8, 9)), ("edge gas and clock slopes only", (1, 3)), ("all but the clock slope", (0, 1, 2, 4, 5, 6, 7, 8, 9)), ("edge only", (0, 1, 2, 3)), ("all but the mass slopes", (0, 1, 3, 4, 5, 7, 8)), ("levels only", (0, 4, 7))):
    k = list(k); Q = np.linalg.inv(K[np.ix_(k, k)]); x = {c: ((f[c][:, k] @ Q) * f[c][:, k]).sum(1) for c in f}; d = f["MEET"][0][k]; h = g[k]; s = d @ Q @ h / (h @ Q @ h); u = d - s * h; b = min(x, key=lambda c: x[c].min())
    P(f"   {lab:32s} none {d @ Q @ d:4.0f} | C {x[b].min():4.0f} ({b} X {T.XG[b][x[b].argmin()]:.1f}) | G {u @ Q @ u:4.0f} | MEET X 1, 3, 5, 7, 10: " + " ".join(f"{x['MEET'][at('MEET', v)]:.0f}" for v in (1, 3, 5, 7, 10)) + " | TURN X 10, 20, 30, 60: " + " ".join(f"{x['TURN'][at('TURN', v)]:.0f}" for v in (10, 20, 30, 60)))
P("   clock slope read, less a true law's own: %+.3f +- %.3f; skies with MEET 7, MEET 12, TURN 30, TURN 60 have " % (f["MEET"][0][3], e[3]) + ", ".join(f"{np.mean([v['MEET'][0][3] for v in W[f'{ft}|{t}|ALL']]) - z[3]:+.3f}" for t in T.YES) + "; share of those skies as high as the discs: " + ", ".join(f"{np.mean([v['MEET'][0][3] - z[3] >= f['MEET'][0][3] for v in W[f'{ft}|{t}|ALL']]):.1%}" for t in T.YES))
a = T.answer(N, z, Ci, e[1], g)
P("How much slower may the rate be? 95 per cent range of X beside a free loss by gas share")
for c in T.CLOCKS: P(f"   {c}: discs {a['each'][c]['range'][0]:.1f} to {a['each'][c]['range'][1]:.1f}; made-up skies, median top of the range: " + ", ".join(f"{t} {np.median([v['each'][c]['range'][1] for v in M[t]]):.1f}" for t in ("LAW", "GAS")) + "; true X inside the range: " + ", ".join(f"{t} {np.mean([v['each'][c]['range'][0] <= T.TRUE[t][1] <= v['each'][c]['range'][1] for v in M[t]]):.0%}" for t in T.YES if T.TRUE[t][0] == c))
P("Equal discs: the edge miss (dex) by settling time beside gas share and mass, thirds. Rule = what the same rings would show if X were 7")
X = O.design(D)[0]; last = fr[4]; t = L10(C.clocks((D["st"] + D["gs"])[last], D["r"][last], a0)[0]["MEET"]); ok = np.isfinite(o[:, 0]) & (abs(o[:, 0]) < .6); res = lambda y: y - X @ S.robust(X[ok], y[ok])[0]; tr, yr = res(t), res(o[:, 0]); sp = T.speed((D["st"] + D["gs"])[last], D["r"][last], a0, "MEET", 7, T.DEEP) - T.speed((D["st"] + D["gs"])[last], D["r"][last], a0, "MEET", 0, T.DEEP); sr = res(sp); q = np.percentile(tr[ok], (33.3, 66.7))
for lab, k in (("short", tr <= q[0]), ("middle", (tr > q[0]) & (tr <= q[1])), ("long", tr > q[1])):
    k = k & ok; P(f"   {lab:6s} {k.sum():3d} discs, settling time {10 ** np.median(t[k]):.2f} Gyr ({10 ** np.median(tr[k]):.2f} of its equals): miss {np.median(yr[k]):+.3f} +- {1.2533 * 1.4826 * np.median(abs(yr[k] - np.median(yr[k]))) / k.sum() ** .5:.3f}; rule {np.median(sr[k]):+.3f}")
P("One disc left out at a time")
F = np.array([o] + [T.forecast(D, a0, fr, z0, c, x) for c in T.CLOCKS for x in T.XN[c][1:]]); m = len(F); nm = len(T.XN["MEET"]) - 1; R = []
for i in range(0, n, 40):
    j = np.arange(i, min(n, i + 40)); w = np.ones((len(j), n)); w[np.arange(len(j)), j] = 0; H = T.features(D, a0, np.tile(F, (len(j), 1, 1)), np.repeat(w, m, 0)).reshape(len(j), m, 10)
    for h in H: v = T.answer(dict(MEET=h[:1 + nm], TURN=np.r_[h[:1], h[1 + nm:]]), z, Ci, e[1], g); R.append((v["chi"], v["over"], v["none"], h[0][3] - z[3]))
R = np.array(R); i = np.argsort(R[:, 0]); P(f"   C with all {a['chi']:.1f}, line {L[0]:.1f}; lowest C without {D['name'][i[0]]} {R[i[0], 0]:.1f}, {D['name'][i[1]]} {R[i[1], 0]:.1f}, {D['name'][i[2]]} {R[i[2], 0]:.1f}; highest without {D['name'][i[-1]]} {R[i[-1], 0]:.1f}; discs that alone would take C under the line: {(R[:, 0] <= L[0]).sum()} of {n}; clock slope then {R[:, 3].min():+.3f} to {R[:, 3].max():+.3f}; C - G {R[:, 1].min():.0f} to {R[:, 1].max():.0f}")
E = S.get(); mt, _ = O.Z.mx(E); k = (E["inc"] >= 30) & (E["inter"] == 0) & (mt < 9); E = S.sub(E, k); E["re"] = np.hypot(np.minimum(E["eV"] / np.maximum(E["V"], 1) / np.log(10), .1), .03); fe = O.frame(E); ze = np.zeros(len(E["r"])); le = fe[4]
te, sh, _ = C.clocks((E["st"] + E["gs"])[le], E["r"][le], a0); P(f"Discs below 10^9 suns, outside the sample: {k.sum()}; settling time at the last ring by the theory's own rate {' / '.join('%.2g' % v for v in np.percentile(te['MEET'], (16, 50, 84)))} Gyr; the charge makes {np.median(sh):.2f} of the pull")
for c, x in (("MEET", 0), ("MEET", 1), ("MEET", 3), ("MEET", 7), ("MEET", 10), ("TURN", 30)):
    y = T.forecast(E, a0, fe, ze, c, x); v = y[np.isfinite(y[:, 0]), 0]; s = y[np.isfinite(y[:, 2]), 2]; dif = T.speed((E["st"] + E["gs"])[le], E["r"][le], a0, c, x, T.DEEP) - T.speed((E["st"] + E["gs"])[le], E["r"][le], a0, c, 0, T.DEEP)
    raw = L10(np.maximum(E["V"][le], 1)) - T.speed((E["st"] + E["gs"])[le], E["r"][le], a0, c, x, T.DEEP); er = lambda q: 1.2533 * 1.4826 * np.median(abs(q - np.median(q))) / len(q) ** .5
    P(f"   {c} X {x:2d}: rule slows the edge by {np.median(dif):+.3f}; edge less rule, listed stars {np.median(raw):+.3f} +- {er(raw):.3f} ({len(raw)}); weighed inside {np.median(v):+.3f} +- {er(v):.3f} ({len(v)}), star factor {np.median(s):+.2f}")
P(T.END); open(os.path.join(HERE, f"srt1_after_{ft}.out"), "w").write("\n".join(OUT) + "\n")
