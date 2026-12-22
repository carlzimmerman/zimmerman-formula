"""WFI2 addendum A4 (post hoc): speeds and places of companions together against halo worlds. stages: check, real. kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import json, os, sys, time, multiprocessing as mp
import wfi2_lib as L, numpy as np
from scipy.stats import chi2 as CH
from scipy.spatial import cKDTree
SM, NB, NR, C = L.SM, L.NB, L.NR, L.C; AG, BG = (0., .15, .3, .45, .6), (0., .3, .6); W0 = 1500.; E = L.edges(W0); nb = len(E) - 1
ROWS = {"main": {}, "no weights": dict(wt=False), "places inside 100 kpc": dict(rin=100.), "places inside 200 kpc": dict(rin=200.), "purer colours": dict(pure=True), "margin 0": dict(iso=0.)}
def weights():
    """per pair of the sky catalogue, in its order: 0.804 / share of targets with a redshift at that separation and crowding"""
    ra, de, z, lm, q, fl, gr, ap = L.cat(); ms = (fl == 0) | (fl == -1); u = np.c_[np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))]; DA = L.dist(z) / (1 + z); T = L.cached("data", L.data); s = np.radians(1 / 3600.); tr = cKDTree(u); cr = tr.query_ball_point(u, 100 * s, workers=6, return_length=True) - 1
    te, ce = np.array([0, 15, 30, 45, 60, 90, 120, 180, 300, 600]), np.array([0, 2, 3, 4, 6, 8, 11, 999]); g = np.random.default_rng(2).choice(np.flatnonzero(ms), 60000, False); N = np.zeros((2, len(te) - 1, len(ce) - 1))
    for a in range(0, len(g), 5000):
        nbr = tr.query_ball_point(u[g[a:a + 5000]], 600 * s, workers=6); n = [len(x) for x in nbr]; i = np.repeat(g[a:a + 5000], n); j = np.concatenate([np.array(x, int) for x in nbr]); k = i != j; i, j = i[k], j[k]; th = np.sqrt(((u[i] - u[j]) ** 2).sum(1)) / s; t = np.clip(np.searchsorted(te, th, "right") - 1, 0, len(te) - 2); c = np.clip(np.searchsorted(ce, cr[j], "right") - 1, 0, len(ce) - 2); np.add.at(N[0], (t, c), 1.); np.add.at(N[1], (t, c), ms[j].astype(float))
    c = N[1] / np.maximum(N[0], 1); H = np.flatnonzero(ms & (z > .02) & (z < .20) & (lm >= 10.15) & (lm < 11.85)); S = np.flatnonzero(ms & (z > .01) & (z < .22)); ts = cKDTree(u[S]); I, J = [], []
    for a in range(0, len(H), 4000):
        x = ts.query_ball_point(u[H[a:a + 4000]], 1. / DA[H[a:a + 4000]], workers=6); n = np.array([len(v) for v in x]); i = np.repeat(np.arange(a, a + len(n)), n); j = S[np.concatenate([np.array(v, int) for v in x])]; k = (j != H[i]) & (np.abs(C * (z[j] - z[H[i]]) / (1 + z[H[i]])) < 1500) & (lm[j] > 9.45); I.append(i[k]); J.append(j[k])
    I, J = np.concatenate(I), np.concatenate(J); assert np.array_equal(I, T["I"]) and np.array_equal(lm[J], T["lmj"]); th = T["R"] / 1e3 / DA[H[I]] / s; t = np.clip(np.searchsorted(te, th, "right") - 1, 0, len(te) - 2); return dict(w=(L.MEAS / np.maximum(c[t, np.clip(np.searchsorted(ce, cr[J], "right") - 1, 0, len(ce) - 2)], .05)).astype("f4"), c=c)
def growth():
    g = L.simcat(); lm = np.log10(g['obs_sm'].astype(float)); ms = np.random.default_rng(1).random(len(lm)) < L.MEAS; H = np.flatnonzero(ms & (lm >= 10.35)); return g['rank1'][H].astype(float)
def prep(T, s, o, sc=None, w=None, gr=None):
    I, sim = T["I"], sc is not None; lm, lmj = (L.remap(T["lms"], sc[s]), L.remap(T["lmjs"], sc[s])) if sim else (T["lm"], T["lmj"]); N = len(lm); near = np.zeros(N, bool); near[I[lmj - lm[I] > -o.get("iso", .15)]] = True; ok = ~near & (lm >= L.RED[0]) & (lm < L.RED[-1])
    if not sim:
        ok &= T["ok"] & (T["z"] > L.ZR[s][0]) & (T["z"] < L.ZR[s][1])
        if o.get("pure"): ok &= np.where(T["blue"], T["gr"] < .80, T["gr"] > .85)
    w = np.ones(len(I)) if w is None or not o.get("wt", True) else w; k = np.flatnonzero((lmj > L.LC[s]) & ok[I]); h, R, wk = I[k], T["R"][k], w[k]; ri = o.get("rin", 150.); f = lambda a, b: np.bincount(h[(R > a) & (R < b)], wk[(R > a) & (R < b)], N); F = f(700, 1e9) / (1000. ** 2 - 700. ** 2); keep = np.flatnonzero(ok); new = np.full(N, -1); new[keep] = np.arange(len(keep)); q = (R > 30) & (R < 300); l = lm[keep]
    P = dict(N=len(keep), Ka=(f(30, 500) - F * (500 ** 2 - 900))[keep], Ki=(f(30, ri) - F * (ri ** 2 - 900))[keep], I=new[h[q]], w=wk[q], b=np.clip(np.searchsorted(E, np.abs(T["dv"][k][q]), "right") - 1, 0, nb - 1), ib=np.searchsorted(L.BLUE, l, "right") - 1, ir=np.searchsorted(L.RED, l, "right") - 1, host=keep)
    if not sim: P["blue"] = T["blue"][keep]
    else:
        cen = T["cen"]; x, y = lm - 11., np.log10(T["Mv"]); G = {}; v = np.log(T["Vm"] / np.sqrt(L.A.G * T["Mv"] / T["Rv"]))
        for nm, X, Y in (("res", x, y), ("age", y, v), ("grow", y, gr)): r = Y - np.polyval(np.polyfit(X[cen], Y[cen], 2), X); G[nm] = (r / r[cen].std())[keep]
        P.update(G, cen=cen[keep], ss=T["ss"][keep].astype(float))
    return P
def colours(P, m, a, b, seed, sh):
    g = np.random.default_rng(seed).standard_normal(P["N"]); v = np.where(P["cen"], -m * P["res"] - a * P["age"] + b * P["grow"] + np.sqrt(max(1 - m * m - a * a - b * b, 0)) * g, np.where(P["ss"] > -11, 9., -9.) + 1e-3 * g); B = np.zeros(P["N"], bool)
    for i in range(NR): k = np.flatnonzero(P["ir"] == i); B[k[v[k] > np.quantile(v[k], 1 - sh[i])]] = True
    return B
def meas(PS, bl, mu, keep=None):
    """speed offset y, place p, ln company ratio q, for the three blue classes"""
    Hr, Hb = np.zeros((NR, nb)), np.zeros((NB, nb)); kr, kb, kx = np.zeros((2, NR)), np.zeros((3, NB)), np.zeros((3, NB))
    for P, b, m in zip(PS, bl, mu):
        r, u = ~b, P["ib"] >= 0; kr += [np.bincount(P["ir"][r], (m * P["Ka"])[r], NR), np.bincount(P["ir"][r], m[r], NR)]
        for c, K in ((b, kb), (r, kx)): s = u & c; K += [np.bincount(P["ib"][s], z[s], NB) for z in (m * P["Ka"], m * P["Ki"], m)]
        I, w = P["I"], P["w"] * m[P["I"]]; k = r[I]; Hr += np.bincount(P["ir"][I[k]] * nb + P["b"][k], w[k], NR * nb).reshape(NR, nb); k = (b & u)[I]; Hb += np.bincount(P["ib"][I[k]] * nb + P["b"][k], w[k], NB * nb).reshape(NB, nb)
    K = kr[0] / np.maximum(kr[1], 1e-9); g = K > .02 if keep is None else keep; n = Hr.sum(1); sr = np.array([L.fith(h, W0)[0] if g[i] else np.nan for i, h in enumerate(Hr)]); j = g & np.isfinite(sr); lk = np.log(np.maximum(kb[0] / np.maximum(kb[2], 1e-9), 1e-3)); cu = np.polyfit(np.log(np.maximum(K[j], 1e-3)), np.log(sr[j]), 2, w=np.sqrt(n[j])); y = np.log([L.fith(h, W0)[0] for h in Hb]) - np.polyval(cu, lk); f = lambda k: np.log(np.maximum(k[1] / k[0], .02)); return np.r_[y, f(kb) - f(kx)], lk - np.log(np.maximum(kx[0] / np.maximum(kx[2], 1e-9), 1e-3)), g
def init(rows):
    global SKY, SIM, SH, KS
    np.seterr(all="ignore"); T, (MK, sc) = L.cached("data", L.data), L.cached("mock", L.mock); w, gr = L.cached("a4w", weights)["w"], L.cached("a4g", growth); SKY, SIM, SH, KS = {}, {}, {}, {}
    for nm in rows:
        for s in SM: k = (nm, s); o = ROWS[nm]; P = SKY[k] = prep(T, s, o, None, w); SIM[k] = [prep(M, s, o, sc, None, gr) for M in MK]; SH[k] = np.array([P["blue"][P["ir"] == i].mean() for i in range(NR)]); KS[k] = meas(SIM[k], [colours(Q, .5, 0, 0, 1, SH[k]) for Q in SIM[k]], [np.ones(Q["N"]) for Q in SIM[k]])[2]
def j_line(z):
    k, a, b, m, d = z; PS = SIM[k]; return meas(PS, [colours(P, m, a, b, 1000 * d + i, SH[k]) for i, P in enumerate(PS)], [np.ones(P["N"]) for P in PS])[:2]
def ms_(a, b): return np.linspace(0, np.sqrt(1 - a * a - b * b) * .97, 6)
def j_fam(z):
    """lines of one family in one sample: 6 numbers x quadratic in q of their class; draw < 0: whole simulation, else a redraw of its hosts with one set of colours"""
    k, a, b, dr = z; PS = SIM[k]; q, v = [], []; mu = [np.ones(P["N"]) for P in PS]
    if dr >= 0: r = np.random.default_rng([77, dr]).poisson(1., max(int(P["host"].max()) for P in PS) + 60000).astype(float); mu = [r[P["host"]] for P in PS]
    for m in ms_(a, b):
        for d in range(3 if dr < 0 else 1): x = meas(PS, [colours(P, m, a, b, 1000 * d + i + 50 * max(dr, 0), SH[k]) for i, P in enumerate(PS)], mu, KS[k]); v.append(x[0]); q.append(x[1])
    q, v = np.array(q), np.array(v); return np.array([np.polyfit(q[:, i % 3], v[:, i], 2) for i in range(6)])
def ev(l, q): Q = np.r_[q, q]; return (l[:, 0] * Q + l[:, 1]) * Q + l[:, 2]
def j_sky(z):
    k, i = z; P = SKY[k]; b = P["blue"]; g = meas([P], [b], [np.ones(P["N"])])[2]; return [meas([P], [b], [np.ones(P["N"]) if n < 0 else np.random.default_rng([9, n]).poisson(1., P["N"]).astype(float)], g)[:2] for n in i]
def j_twin(z):
    k, i = z; PS = SIM[k]; m = [.5, .4, .4][SM.index(k[1])]; bl = [colours(P, m, .3, 0., 7000 + i * 3 + j, SH[k]) for j, P in enumerate(PS)]; S = SKY[k]; r = np.random.default_rng([13, i, SM.index(k[1])]); lam = np.array([np.bincount(S["ir"][S["blue"] == c], minlength=NR) / np.maximum(sum(np.bincount(P["ir"][b == c], minlength=NR) for P, b in zip(PS, bl)), 1) for c in (False, True)]); return meas(PS, bl, [r.poisson(lam[b.astype(int), P["ir"]]).astype(float) for P, b in zip(PS, bl)], KS[k])[:2]
def order(v): return np.r_[[v[j][i] for j in range(3) for i in range(3)], [v[j][i + 3] for j in range(3) for i in range(3)]]
def chi(v, q, l, C, use=slice(None)): d = (order(v) - order([ev(l[j], q[j]) for j in range(3)]))[use]; return float(d @ np.linalg.solve(C[use][:, use], d))
def cov(bt, l, sd=None):
    D = np.array([order(b[0]) - order([ev(l[j], b[1][j]) for j in range(3)]) for b in bt]); D = D[np.isfinite(D).all(1)]; X = np.cov(D.T); S = np.tile(np.repeat(range(3), 3), 2); X[S[:, None] != S] = 0; return X if sd is None else X + np.cov(np.array(sd).T)
FAM = [(a, b) for a in AG for b in BG]
if __name__ == "__main__":
    os.chdir(L.HERE); st = sys.argv[1]; t0 = time.time(); L.cached("a4w", weights); L.cached("a4g", growth); out = []; say = lambda t: (print(t, flush=True), out.append(t)); rows = ["main"] if st != "rows" else [r for r in ROWS if r not in ("main",)]
    with mp.get_context("spawn").Pool(5, init, (rows,)) as p:
        if st == "check":
            c = L.cached("a4w", weights)["c"]; say("share with a redshift by separation (0 15 30 45 60 90 120 180 300 600 arcsec), empty | crowded: " + "; ".join(f"{x[1]:.2f} | {x[-2]:.2f}" for x in c)); l = p.map(j_fam, [(("main", s), .3, 0., -1) for s in SM]); X = p.map(j_twin, [(("main", s), i) for i in range(160) for s in SM], 4); X = [([X[3 * i + j][0] for j in range(3)], [X[3 * i + j][1] for j in range(3)]) for i in range(160)]; Cv = cov(X[40:], l); cs = [chi(v, q, l, Cv) for v, q in X[:40]]; n = sum(CH.sf(c, 18) > .01 for c in cs); say(f"check: true family fits in {n} of 40, mean chi-square {np.mean(cs):.1f} for 18: {'PASS' if n >= 36 else 'FAIL'}"); json.dump(dict(ok=bool(n >= 36)), open("wfi2_a4_check.json", "w"))
        else:
            assert json.load(open("wfi2_a4_check.json"))["ok"]; res = {}
            nd = 300 if st == "real" else 120; J1 = [((r, s), list(range(i, i + 30))) for r in rows for s in SM for i in range(0, nd, 30)]; B = p.map(j_sky, J1 + [((r, s), [-1]) for r in rows for s in SM], 1); J2 = [((r, s), a, b, -1) for r in rows for a, b in FAM for s in SM]; F = dict(zip(J2, p.map(j_fam, J2, 1)))
            Jd = [(("main", s), a, 0., i) for a in (0., .3) for i in range(40) for s in SM] if st == "real" else []; Dr = dict(zip(Jd, p.map(j_fam, Jd, 1)))
            for r in rows:
                n = nd // 30; bs = {s: sum((B[J1.index(((r, s), list(range(i, i + 30))))] for i in range(0, nd, 30)), []) for s in SM}; o = [B[len(J1) + 3 * rows.index(r) + j][0] for j in range(3)]; v, q = [x[0] for x in o], [x[1] for x in o]; bt = [([bs[s][i][0] for s in SM], [bs[s][i][1] for s in SM]) for i in range(nd)]
                if st == "real": SC = {a: np.cov(np.array([order([ev(Dr[(("main", s), a, 0., i)], q[j]) for j, s in enumerate(SM)]) for i in range(40)]).T) for a in (0., .3)}; np.save(os.path.join(L.CACHE, "wfi2_a4_sc.npy"), np.array([SC[0.], SC[.3]]))
                else: z = np.load(os.path.join(L.CACHE, "wfi2_a4_sc.npy")); SC = {0.: z[0], .3: z[1]}
                Y = order(v); say(f"{r}: sky speeds " + " ".join(f"{x:+.3f}" for x in Y[:9]) + " | places " + " ".join(f"{x:+.3f}" for x in Y[9:])); ch = {}
                for a, b in FAM:
                    l = [F[((r, s), a, b, -1)] for s in SM]; Cv = cov(bt, l) + SC[0. if a < .2 else .3]; e = np.sqrt(np.diag(Cv)); c = chi(v, q, l, Cv); c1, c2 = chi(v, q, l, Cv, slice(0, 9)), chi(v, q, l, Cv, slice(9, 18)); ix = np.r_[0, 1, 3, 4, 6, 7, 9, 10, 12, 13, 15, 16]; d = Y - order([ev(l[j], q[j]) for j in range(3)]); c3 = float(d[ix] @ np.linalg.solve(Cv[np.ix_(ix, ix)], d[ix])); ch[(a, b)] = (c, c1, c2, c3)
                    if r == "main" and (a, b) == (0., 0.): say("   errors " + " ".join(f"{x:.3f}" for x in e))
                    if b == 0 or r == "main": say(f"   late {a} growth {b}: speeds {c1:.1f}, places {c2:.1f} (9 each), both {c:.1f} for 18, chance {CH.sf(c, 18):.1e}; mean line speeds {np.mean(order([ev(l[j], q[j]) for j in range(3)])[:9]):+.3f} places {np.mean(order([ev(l[j], q[j]) for j in range(3)])[9:]):+.3f}")
                k = min(ch, key=lambda z: ch[z][0]); k3 = min(ch, key=lambda z: ch[z][3]); say(f"   best family of {r}: late {k[0]} growth {k[1]}, chi-square {ch[k][0]:.1f} for 18, chance {CH.sf(ch[k][0], 18):.1e}" + (f"; without the class above 11.2: late {k3[0]} growth {k3[1]}, {ch[k3][3]:.1f} for 12, chance {CH.sf(ch[k3][3], 12):.1e}")); res[r] = {f"{a} {b}": x for (a, b), x in ch.items()}
            json.dump(res, open(f"wfi2_a4_{st}.json", "w"), indent=0)
    say(f"{time.time() - t0:.0f} s"); open(f"wfi2_a4_{st}.out", "w").write("\n".join(out) + "\n")
