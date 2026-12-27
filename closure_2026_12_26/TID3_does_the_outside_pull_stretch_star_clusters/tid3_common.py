"""TID3, after the reading (no vote). For TID2 the paper's independent reader showed that a flattening ALIKE in all clusters at the same share of their tidal radius is not taken out by a free constant. The same question for the hearts, where the guard rests on free constants:
1. RIVAL: every star gets the direction of a star equally far out in some other cluster; what U do the fits read on such a sky?
2. SHARE: the fits K, B and C once more, each with a free share of that common flattening. On the real sky and on made-up skies whose truth is known (each with the common flattening of its own stars).
3. The thirds of the clusters by half-star radius, with and without that share: does the loosest third (U = 1.0 in the vote) still stand out, and how often does a third of a Newton sky read so high?
python3 -B -W ignore tid3_common.py run <part> <parts> -> _external_data/tid3/common/*.json ; python3 -B -W ignore tid3_common.py table -> tid3_common.out, tid3_common.json"""
import inspect, time, tid3_read; from tid3_read import *
def mixed(r, a, who, W, g):
    """as in ../TID2_the_shape_of_star_clusters/tid2_common.py: for every star the direction of a star of the sky that lies equally far out (one of the 400 next to it in distance, chosen by the weight of its cluster)"""
    n = np.bincount(who, minlength=len(W)); w = W[who] / n[who]; o = np.argsort(r); C = np.cumsum(w[o]); N = len(r); k = np.empty(N, int); k[o] = np.arange(N); lo, hi = np.clip(k - 200, 0, N - 401), np.clip(k + 200, 400, N - 1); b = np.where(lo > 0, C[lo - 1], 0.); return a[o[np.clip(np.searchsorted(C, b + g.random(N) * (C[hi] - b)), 0, N - 1)]]
COM = os.path.join(BIG3, "common"); os.makedirs(COM, exist_ok=True); JOBS = [("real", 0)] + [(k + m, s) for s in (201, 202, 203) for k in ("newton", "cb", "nb", "qb", "cr", "ab") for m in ("", "-mix")]
R3 = np.r_[np.arange(0, .5001, .05), .6, .7, .8, .9, 1.0001]; M3 = .5 * (R3[1:] + R3[:-1]); ALL = ("cb", "cr", "ab", "qb")
def places(kind, seed, c, m, H):
    P = [None] * len(c)
    if kind == "real":
        from tid2_after import real
        for i, p, q in real(c, m): P[i] = (p, q)
        return np.load(os.path.join(BIG2, "real_shapes.npz"))["all"], P
    s = inspect.getsource(tid3_read.made); a = "O[i] = shape(p[o[s]], q[o[s]])"; assert s.count(a) == 1; ns = dict(vars(tid3_read)); ns["P"] = P; exec(s.replace(a, "P[i] = (p[o[s]], q[o[s]]); " + a), ns); return ns["made"](c, H, kind, seed), P
def sky(kind, seed):
    c, m = clusters(); H = radii(m); O, PL = places(kind, seed, c, m, H); real = kind == "real"; lib = json.load(open(os.path.join(HERE3, "tid3_read.json")))["library"]
    # what is asked: the lines of tid3_read.main, word for word
    clip = not real; sq = np.clip(c.sq.values, 1, 3.14) if clip else None; T = lambda a: askedof(a, c, H, sq=sq); N1, N2 = T("base"), T("Mnb"); N = .5 * (N1 + N2); P, E = N + T("heavier") - N1, N + T("edge") - N1; n = rings(H, c); sc = {a: ((1. if clip else stretch(A0S[a], (1e3 * c.Rgal.values)) / stretch(A0S[a], R0_)) * np.ones(len(c)))[:, None] for a in "ca"}; M = {t: N + (T("M" + t) - N) * sc["a" if t == "ab" else "c"] for t in NAMES}; k = np.isfinite(O[:, 0]) & np.all([np.isfinite(A[:, 0]) for A in (N, P, E, *M.values())], 0)
    X = []
    for i in np.flatnonzero(k):
        p, q = PL[i]; j = p * p + q * q < 1; p, q = p[j] - np.median(p[j]), q[j] - np.median(q[j]); X.append(np.c_[np.full(len(p), i), np.hypot(p, q), np.arctan2(q, p)])
    X = np.concatenate(X); who, r, a = X[:, 0].astype(int), np.minimum(X[:, 1], 1.), X[:, 2]; W = np.where(k, 1 / (np.nan_to_num(noise(N, c.n.values), nan=1.) + .003), 0); cnt = np.bincount(who, minlength=len(c)); w = W[who] / cnt[who]; b = np.clip(np.searchsorted(R3, r, side="right") - 1, 0, len(M3) - 1); C = np.bincount(b, w * np.cos(2 * a), len(M3)) / np.bincount(b, w, len(M3)); at = np.interp(r, np.r_[0, M3, 1], np.r_[0, C, C[-1]]); U = np.full((len(c), 2), np.nan)
    for j, h in enumerate((r <= .25, (r > .25) & (r <= .5))): z = np.bincount(who[h], minlength=len(c)); U[:, j] = np.where(z > 0, np.bincount(who[h], at[h], len(c)) / np.maximum(z, 1), np.nan)
    def fit(O_, q, B, sets=ALL, only=None):
        res = {}
        for t in sets:
            y, u, pp, e = ([(A[:, j] - N[:, j])[q] for j in (4, 5)] for A in (O_, M[t], P, E)); nn = [n[q, j] for j in (0, 1)]; one = np.ones(q.sum()); z = [U[q, j] for j in (0, 1)]; I = lambda i: np.eye(2)[i] * one[:, None]
            D = dict(K=[np.c_[u[i], i * one, pp[i], e[i]] for i in (0, 1)], B=[np.c_[u[i], I(i), pp[i], e[i]] for i in (0, 1)], C=[u[i][:, None] for i in (0, 1)])
            for f in ("K", "B", "C"):
                for nm, d in ((f, D[f]), (f + "+", [np.c_[D[f][i], z[i]] for i in (0, 1)])):
                    if only is None or nm in only: b_, s_ = fitU(y, d, nn, B); res.setdefault(t, {})[nm] = [float(b_[0]), float(np.hypot(s_[0], lib[f])), *([float(b_[-1]), float(s_[-1])] if nm.endswith("+") else [])]
        return res
    res = dict(curve=C.tolist(), fit=fit(O, k, 200 if real else 40)); half = np.array([np.median(H[i]) for i in c.id]); e = np.quantile(half[k], [0, 1 / 3, 2 / 3, 1]); res["edges"] = e.tolist(); res["thirds"] = [fit(O, k & (half >= x) & (half <= y), 100 if real else 2, ("cb", "cr", "ab"), ("K", "K+", "B", "B+")) for x, y in zip(e[:-1], e[1:])]
    if real:
        G = np.split(np.arange(len(who)), np.flatnonzero(np.diff(who)) + 1); null = []
        for d in range(12):
            b = mixed(r, a, who, W, np.random.default_rng([5, d])); Y = np.full((len(c), 9), np.nan)
            for j in G: Y[who[j[0]]] = shape(r[j] * np.cos(b[j]), r[j] * np.sin(b[j]))
            null.append(fit(Y, k, 2))
        res["rival"] = {t: {f: [float(np.mean([x[t][f][0] for x in null])), float(np.std([x[t][f][0] for x in null], ddof=1))] for f in null[0][t]} for t in ALL}
    return res
if __name__ == "__main__":
    if sys.argv[1] == "run":
        w, W_ = int(sys.argv[2]), int(sys.argv[3])
        for kind, seed in JOBS[w::W_]:
            f = os.path.join(COM, "%s_%d.json" % (kind, seed)); t0 = time.time()
            if os.path.exists(f): continue
            r = sky(kind, seed); json.dump(r, open(f, "w")); print(kind, seed, " ".join("%s K %+.2f K+ %+.2f B %+.2f B+ %+.2f" % (t, *[r["fit"][t][x][0] for x in ("K", "K+", "B", "B+")]) for t in ("cb", "cr")), "%.0f s" % (time.time() - t0), flush=True)
    else:
        import glob; OUT, J = [], {}; say = lambda s: (print(s), OUT.append(s)); L = {os.path.basename(f)[:-5]: json.load(open(f)) for f in sorted(glob.glob(os.path.join(COM, "*.json")))}; R = L.pop("real_0"); S = {w: [L[x] for x in L if x.startswith(("nb", "newton")) == (w == "Newton")] for w in ("Newton", "MOND")}; own = {t: [L[x] for x in L if x.startswith(t)] for t in ALL}
        say("mean cos 2a in rings out to %s, every cluster with its weight: %s" % (" ".join("%.2f" % x for x in R3[1:]), " ".join("%.3f" % x for x in R["curve"]))); say("made-up skies: %d of Newton, %d of MOND" % (len(S["Newton"]), len(S["MOND"])))
        for f, nm in (("K", "the fit that votes"), ("B", "the guard"), ("C", "both rings, nothing free")):
            for t in ALL:
                r, a = R["fit"][t], R["rival"][t]; x = {(w, g): [y["fit"][t][g][0] for y in S[w]] for w in S for g in (f, f + "+")}; o = {g: [y["fit"][t][g][0] for y in own[t]] for g in (f, f + "+")}; J.setdefault(f, {})[t] = dict(real=r[f][:2], share=r[f + "+"], rival=a[f], **{w: [[float(np.mean(x[w, g])), float(np.std(x[w, g], ddof=1)), min(x[w, g]), max(x[w, g])] for g in (f, f + "+")] for w in S}, own=[[float(np.mean(o[g])), float(np.std(o[g], ddof=1)), min(o[g]), max(o[g])] for g in (f, f + "+")])
                v = J[f][t]; say("%-26s %s: real %+.2f +- %.2f, a sky with the common flattening alone %+.2f (scatter %.2f); WITH A FREE SHARE OF IT real %+.2f +- %.2f (share %.2f +- %.2f); Newton's skies %+.2f, scatter %.2f (%+.2f to %+.2f); MOND's %+.2f, scatter %.2f (%+.2f to %+.2f); that kind's own skies %+.2f, scatter %.2f" % (nm, t, *v["real"], *v["rival"], *v["share"], *v["Newton"][1], *v["MOND"][1], *v["own"][1][:2]))
        for i, nm in enumerate(("the most compact third", "the middle third", "the loosest third")):
            for t in ("cb", "cr", "ab"):
                r = R["thirds"][i][t]; x = {w: {g: [y["thirds"][i][t][g][0] for y in S[w]] for g in ("K", "K+", "B", "B+")} for w in S}; J.setdefault("thirds", {}).setdefault(nm, {})[t] = dict(real={g: r[g][:2] for g in r}, **{w: {g: [float(np.mean(x[w][g])), float(np.std(x[w][g], ddof=1)), min(x[w][g]), max(x[w][g])] for g in x[w]} for w in S}); v = J["thirds"][nm][t]
                say("%-24s %s: K %+.2f +- %.2f, with the share %+.2f +- %.2f; B %+.2f +- %.2f, with the share %+.2f +- %.2f; K in Newton's skies %+.2f, scatter %.2f, highest %+.2f; in MOND's %+.2f, scatter %.2f, lowest %+.2f" % (nm, t, *v["real"]["K"], *v["real"]["K+"], *v["real"]["B"], *v["real"]["B+"], *v["Newton"]["K"][:2], v["Newton"]["K"][3], *v["MOND"]["K"][:2], v["MOND"]["K"][2]))
        J["n"] = [len(S["Newton"]), len(S["MOND"])]; J["edges"] = R["edges"]; open(os.path.join(HERE3, "tid3_common.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(HERE3, "tid3_common.json"), "w"), indent=1)
