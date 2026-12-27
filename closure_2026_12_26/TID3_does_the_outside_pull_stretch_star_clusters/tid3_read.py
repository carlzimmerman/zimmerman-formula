"""TID3: the reading, by the lines of FROZEN_CRITERIA.md.
python3 -B -W ignore tid3_read.py fake <newton | nb | cb | cr | ab | qb, each also with -edge or -mix (all, or three in ten, of the lists lose the thin edge)> <number> : a whole made-up sky at the real places, through the same reading ; python3 -B -W ignore tid3_read.py real yes : THE READING, once"""
import json, os, sys; HERE3 = os.path.dirname(os.path.abspath(__file__)); [sys.path.insert(0, os.path.join(HERE3, "..", d)) for d in ("TID1_does_the_tide_move_small_star_clusters", "TID2_the_shape_of_star_clusters")]
from tid2_lib import *
from tid3_ask import library as unevenlib, BIG3
OM_, R0_ = 27.2e-3, 8178.; UN = 1e6 / 3.0857e16; A0S = dict(c=9.3603e-11 / UN, a=1.1312e-10 / UN); stretch = lambda a0, R: (1 + 1 / (1 + OM_ ** 2 * R0_ ** 2 / R / a0)) ** .5 - 1
NAMES = dict(cb="AQUAL, canonical, born in balance", cr="AQUAL, canonical, born round", ab="AQUAL, alt, born in balance", qb="QUMOND, canonical, born in balance"); VOTE = ("cb", "cr", "ab")
total = lambda r, lib: {f: [r[f][0], float(np.hypot(r[f][1], lib.get(f, 0.))), *r[f][2:]] for f in r}
def rings(H, c): return np.array([[(H[i] < .25).sum(), ((H[i] >= .25) & (H[i] < .5)).sum(), (H[i] >= .5).sum()] for i in c.id], float)
def fitU(y, D, n, B=200, seed=1):
    """y, D: lists (one entry per ring) of the shapes less what Newton asks, and of the columns; n: stars in each ring. robust weighted fit, own scatter for each ring; errors by drawing the clusters again"""
    J = len(y); N = len(y[0]); ok = [np.isfinite(y[j]) & np.isfinite(D[j]).all(1) & (n[j] >= 1) for j in range(J)]; Y = np.concatenate([np.where(ok[j], y[j], 0) for j in range(J)]); X = np.concatenate([np.where(ok[j][:, None], D[j], 0) for j in range(J)]); g = np.repeat(np.arange(J), N); O = np.concatenate(ok).astype(float); V = np.concatenate([.5 / np.maximum(n[j], 1) for j in range(J)]); t2 = np.full(J, .004)
    def go(w, t2):
        q = w * O / (V + t2[g]); h = np.ones(len(Y))
        for _ in range(6): a = X * (q * h)[:, None]; b = np.linalg.solve(a.T @ X, a.T @ Y); r = Y - X @ b; z = abs(r) / np.sqrt(V + t2[g]); h = np.where(z < 3, 1, 3 / np.maximum(z, 1e-9))
        return b, r
    one = np.ones(len(Y))
    for _ in range(25):
        b, r = go(one, t2)
        for j in range(J): k = (g == j) & (O > 0); t2[j] = np.clip(t2[j] * np.mean(np.clip(r[k] ** 2 / (V[k] + t2[j]), 0, 9)) / .985, 1e-5, .2)
    e = np.random.default_rng(seed); S = np.array([go(np.tile(np.bincount(e.integers(0, N, N), minlength=N), J), t2)[0] for _ in range(B)]); return b, S.std(0)
def fits(O, N, M, P, E, n, k, cols=(4, 5), B=200):
    """K, the vote: heart and middle ring; the heart with nothing free, the middle ring with a free constant; the strength of the tide and the share of lists that lose the thin edge free. B: as K, with a free constant for the heart too. H: the heart alone, nothing free. A: a constant for each ring, nothing else free. C: both rings, nothing free. -> U and its error"""
    y, u, p, e = ([(a[:, j] - N[:, j])[k] for j in cols] for a in (O, M, P, E)); nn = [n[k, j - 4] for j in cols]; J = len(cols); I = lambda i: np.eye(J)[i] * np.ones((k.sum(), J)); r = {}; D = dict(A=[np.c_[u[i], I(i)] for i in range(J)], B=[np.c_[u[i], I(i), p[i], e[i]] for i in range(J)], C=[x[:, None] for x in u])
    if len(cols) == 2: D["K"] = [np.c_[u[i], i * np.ones(k.sum()), p[i], e[i]] for i in (0, 1)]
    for nm, d in D.items(): b, s = fitU(y, d, nn, B); r[nm] = [float(b[0]), float(s[0]), *([float(b[-1]), float(s[-1])] if nm in "KB" else [])]
    if 4 in cols: b, s = fitU([(O[:, 4] - N[:, 4])[k]], [(M[:, 4] - N[:, 4])[k][:, None]], [n[k, 0]], B); r["H"] = [float(b[0]), float(s[0])]
    return r
def word1(R, lines=(("K", 5), ("B", 3))):
    """R: one result of fits() for each set of made-up clusters that votes; lines: which fits, and by how many errors"""
    if all(r[f][0] < .5 and 1 - r[f][0] >= q * r[f][1] for r in R for f, q in lines): return "NOT STRETCHED"
    return "STRETCHED" if all(r[f][0] > .5 and r[f][0] >= q * r[f][1] for r in R for f, q in lines) else "CANNOT TELL"
def bins(O, N, M, n, c, k, say):
    a = np.degrees(np.arcsin(abs(np.sin(c.f.values)))); out = []
    for lo in range(0, 90, 15):
        q = k & (a >= lo) & (a <= lo + 15); r = [mean(O[q, j], .5 / np.maximum(n[q, j - 4], 1), n=100, also=(N[q, j], M[q, j])) for j in (4, 5, 6)]; out.append([lo + 7.5, int(q.sum()), *[float(x[0]) for y in r for x in y]]); say("   l direction %2d to %2d degrees from the line to the centre, %4d clusters: heart %.4f +- %.4f (Newton %.4f, MOND %.4f); middle ring %.4f +- %.4f (%.4f, %.4f); outer ring %.4f +- %.4f (%.4f, %.4f)" % (lo, lo + 15, *out[-1][1:]))
    return out
def made(c, H, lab, seed):
    from tid2_ask import library as nlib
    lost = lab.partition("-")[2]; lab = lab.split("-")[0]; g = np.random.default_rng([77, seed]); T, S = (nlib("newton", d) if lab == "newton" else unevenlib(lab, d) for d in (.0342, .1)); O = np.full((len(c), 9), np.nan)
    for i, r in enumerate(c.itertuples()):
        L = S if g.random() < np.clip(np.log(r.sq) / np.log(3.14), 0, 1) else T; age = 10 ** (r.age - 6); rho = H[r.id]; J, w = L.match(np.median(rho), r.M, age, r.faint, need=10, g=g); V = side(r.l, r.b, r.distance_50)
        for j in J[:12]:
            p, q = pool(L, [j], V, r.faint, age)
            if len(p) >= min(r.n, 25): break
        if len(p) < 15: continue
        q = q * g.choice([-1, 1]); x = np.hypot(p, q)
        if lost == "edge" or lost == "mix" and g.random() < .3: h = x > .4; e = np.clip((p[h].var() / q[h].var()) ** .25, .7, 1.6) if h.sum() > 9 else 1.; x = np.hypot(p / e, q * e)
        o = np.argsort(x); s = np.clip(np.searchsorted(x[o], rho) + g.integers(-2, 2, len(rho)), 0, len(o) - 1); O[i] = shape(p[o[s]], q[o[s]])
    return O
def main(O, c, m, H, say, clip=False, B=200):
    sq = np.clip(c.sq.values, 1, 3.14) if clip else None; T = lambda a: askedof(a, c, H, sq=sq); N1, N2 = T("base"), T("Mnb"); N = .5 * (N1 + N2); P, E = N + T("heavier") - N1, N + T("edge") - N1; n = rings(H, c); sc = {a: ((1. if clip else stretch(A0S[a], (1e3 * c.Rgal.values)) / stretch(A0S[a], R0_)) * np.ones(len(c)))[:, None] for a in "ca"}; M = {t: N + (T("M" + t) - N) * sc["a" if t == "ab" else "c"] for t in NAMES}; k = np.isfinite(O[:, 0]) & np.all([np.isfinite(A[:, 0]) for A in (N, P, E, *M.values())], 0); say("clusters %d; stars in hearts %d, in middle rings %d" % (k.sum(), n[k, 0].sum(), n[k, 1].sum())); R = {}
    d = lambda a, b: {f: abs(a[f][0] - b[f][0]) / 2 for f in a}; g = lambda N_, M_: fits(O, N_, N_ + (M_ - N_) * sc["c"], N_ + P - N, N_ + E - N, n, k, B=2); u, v = d(g(N1, T("Mcb")), g(N2, T("Mcb"))), d(g(N, T("Mcb1")), g(N, T("Mcb2"))); lib = {f: float(np.hypot(u[f], v[f])) for f in u}; R["library"] = lib; say("error of U from the made-up clusters themselves: %s (two sets of Newton's %s; two batches of MOND's %s); it is added to the errors below" % tuple(" ".join("%s %.3f" % (f, x[f]) for f in "KBHAC") for x in (lib, u, v)))
    for t in NAMES: R[t] = total(fits(O, N, M[t], P, E, n, k, B=B), lib); say("%-36s U %+.3f +- %.3f (K, the vote; share of the thin edge %+.2f +- %.2f); %+.3f +- %.3f (B: heart's constant free too); %+.3f +- %.3f (H: heart alone, nothing free); %+.3f +- %.3f (A); %+.3f +- %.3f (C)" % (NAMES[t], *R[t]["K"], *R[t]["B"][:2], *R[t]["H"], *R[t]["A"], *R[t]["C"]))
    A = word1([R[t] for t in VOTE]); W2 = "-" if A != "NOT STRETCHED" else "ROUND AS NEWTON SAYS" if all(abs(R[t][f][0]) <= 3 * R[t][f][1] for t in VOTE for f in "KB") else "NOT NEWTON'S EITHER"; X = np.stack([np.ones(len(c)), np.cos(2 * c.f.values), np.sin(2 * c.f.values)], 1)
    for j, nm in ((4, "heart"), (5, "middle ring"), (6, "outer ring")): v = .5 / np.maximum(n[k, j - 4], 1); r = mean(O[k, j], v, also=(N[k, j], *[M[t][k, j] for t in NAMES])); q = mean(O[k, j], v, X[k], also=(N[k, j], M["cb"][k, j])); R["mean " + nm] = [float(x[0]) for x in r]; R["direction " + nm] = [float(x[1]) for x in q]; say("%-12s mean %.4f +- %.4f; Newton %.4f, MOND %.4f %.4f %.4f %.4f (cb cr ab qb); change with direction %+.4f +- %.4f, Newton %+.4f, MOND %+.4f" % (nm, *R["mean " + nm], *R["direction " + nm]))
    v = noise(N, c.n.values)[k]; b, e = fitU([(O[:, 0] - N[:, 0])[k]], [np.c_[(M["cb"] - N)[k, 0], np.ones(k.sum())]], [.5 / v], B); R["D"] = [float(b[0]), float(e[0])]; say("no vote: the whole cluster's Q, a constant free: U %+.3f +- %.3f" % tuple(R["D"])); say("WORDS: %s; %s" % (A, W2)); R["words"] = [A, W2]; return R, N, M, P, E, n, k
if __name__ == "__main__":
    c, m = clusters(); H = radii(m); OUT = []; say = lambda s: (print(s, flush=True), OUT.append(s))
    if sys.argv[1] == "fake": lab, s = sys.argv[2], int(sys.argv[3]); O = made(c, H, lab, s); say("made-up sky, %s, %d" % (lab, s)); R = main(O, c, m, H, say, clip=True, B=100)[0]; json.dump(R, open(os.path.join(BIG3, "fake_%s_%d.json" % (lab, s)), "w")); open(os.path.join(BIG3, "fake_%s_%d.out" % (lab, s)), "w").write("\n".join(OUT) + "\n")
    elif sys.argv[1:3] == ["real", "yes"] or sys.argv[1] == "rehearse":
        real = sys.argv[1] == "real"; z = dict(np.load(os.path.join(BIG2, "real_shapes.npz"))) if real else dict(id=c.id.values, all=made(c, H, sys.argv[2], int(sys.argv[3]))); assert (z["id"] == c.id.values).all(); O = z["all"]; R, N, M, P, E, n, k = main(O, c, m, H, say, clip=not real)
        if real:        # control: sin 2a, needs the places of the stars again
            from tid2_after import real as places_of; T_ = np.full((len(c), 2), np.nan)
            for i, p, q in places_of(c, m):
                j = p * p + q * q < 1; p, q = p[j], q[j]; p, q = p - np.median(p), q - np.median(q); r2 = np.maximum(p * p + q * q, 1e-12); s = 2 * p * q / r2; r_ = np.sqrt(r2); T_[i] = [s[a].mean() if a.any() else np.nan for a in (r_ <= .25, (r_ > .25) & (r_ <= .5))]
            for j in (0, 1): t, e = mean(T_[k, j], .5 / np.maximum(n[k, j], 1)); R["tilt %d" % j] = [float(t[0]), float(e[0])]; say("control, mean of sin 2a in the %s: %+.4f +- %.4f" % (("heart", "middle ring")[j], t[0], e[0]))
            if any(abs(R["tilt %d" % j][0]) > 4 * R["tilt %d" % j][1] for j in (0, 1)): R["words"] = ["CANNOT TELL (tilted)", "-"]; say("WORDS: CANNOT TELL (tilted)")
        R["bins"] = bins(O, N, M["cb"], n, c, k, say); say("IS THE WORD FRAGILE?"); W = {}; new = ~c.seen664.values; age = 10 ** (c.age.values - 6); med = lambda a: np.asarray(a) > np.median(np.asarray(a)[k]); inner = 4.30091e-3 * .5 * c.M.values / np.maximum(np.array([np.median(H[i]) for i in c.id]) * c.RJ.values, .1) ** 2 / (OM_ ** 2 * R0_ ** 2 / (1e3 * c.Rgal.values))
        def put(nm, r, *lines): W[nm] = [r, word1(r, *([lines] if lines else []))]; f = lines[0][0] if lines else "K"; say("   %-46s U %s (%s, sets %s) -> %s" % (nm, ", ".join("%+.2f +- %.2f" % tuple(q[f][:2]) for q in r), f, "cb cr ab" if len(r) == 3 else "qb", W[nm][1]))
        three = lambda O_, N_, k_, cols=(4, 5): [total(fits(O_, N_, N_ + M[t] - N, N_ + P - N, N_ + E - N, n, k_, cols, B=100), R["library"]) for t in VOTE]; T = lambda a: askedof(a, c, H, sq=None if real else np.clip(c.sq.values, 1, 3.14))
        put("QUMOND's clusters", [R["qb"]]); [put(nm, three(O, N + T(a) - T("base"), k)) for a, nm in (("lighter", "masses 30 per cent lower"), ("heavier", "masses 40 per cent higher"), ("dirt", "one star in ten a stranger"), ("edge", "lists lose the thin edge"), ("calm", "Newton's clusters born at rest"), ("hot", "Newton's clusters born too fast"))]
        [put(nm, three(O, N, k & q), ("K", 2.5)) for nm, q in (("TID2's 1,696 only", new), ("the 664 others only", ~new), ("over 300 million years", age > 300), ("under 300 million years", age <= 300), ("nearer half", ~med(c.distance_50)), ("farther half", med(c.distance_50)), ("few stars", ~med(c.n)), ("many stars", med(c.n)), ("pull inside under a tenth of the outside pull", inner < .1))]
        if real: put("only stars listed with 0.5 or more", three(z["sure"], N, k))
        put("only the heart", three(O, N, k, (4,)), ("H", 2.5)); put("only the middle ring", three(O, N, k, (5,)), ("B", 2.5)); bad = [a for a, w in W.items() if w[1] != R["words"][0]]; R["fragile"] = bad; R["splits"] = W; say("the word changes in: %s -> %s" % (bad or "none", "FRAGILE" if bad else "not fragile in the first program"))
        if real: open(os.path.join(HERE3, "tid3_read.out"), "w").write("\n".join(OUT) + "\n"); json.dump(R, open(os.path.join(HERE3, "tid3_read.json"), "w"), indent=1)
