"""TID2, after both readings (no vote): why do the two programs differ? The real lists hold fewer stars near the edge than made-up clusters. The first program weights the made-up stars of every cluster by that cluster's own list. The second found one curve of lost stars for all clusters together. Here the first program is run again with one curve for all ("one"), and with four curves for four groups of spread ("four"), on the real shapes and on made-up skies whose truth is known.
python3 -B -W ignore tid2_onecurve.py ask <one|four> <newton|canonical> <far|edge> <part> <parts>
python3 -B -W ignore tid2_onecurve.py sky <tide|tide-edge|flat|law> <number>      a made-up sky, read in the three ways
python3 -B -W ignore tid2_onecurve.py real      the real shapes, read in the three ways"""
import inspect, json, time; import tid2_lib; from tid2_lib import *; from tid2_ask import library
SRC = inspect.getsource(tid2_lib.asked); MARK = 'if how == "table": u = np.ones(len(u))'; assert SRC.count(MARK) == 1; NS = dict(vars(tid2_lib)); NS["CURVE"], NS["SEEN"] = {}, []; exec(SRC.replace(MARK, 'SEEN.append((fr, fm)); u = CURVE.get("u", np.ones(len(fr)))'), NS); asked1 = NS["asked"]        # the same function, but the weights come from CURVE and not from the cluster's own list
def groups(c, H, kind): h = np.array([np.median(H[i]) for i in c.id]); return np.zeros(len(c), int) if kind == "one" else np.searchsorted(np.quantile(h, [.25, .5, .75]), h)
def curves(c, H, kind, lib, edge):
    """share of the stars asked at each distance that the lists hold, one curve for each group: real over made-up, summed over every sixth cluster of the group"""
    f = os.path.join(BIG2, "curve_%s_%s.json" % (kind, lib))
    if os.path.exists(f): return np.array(json.load(open(f)))
    q = groups(c, H, kind); L = {d: library(lib, d) for d in (.0342, .1)}; out = []
    for a in range(q.max() + 1):
        i = np.flatnonzero(q == a); i = i[::max(1, len(i) // 150)]; NS["SEEN"].clear(); NS["CURVE"].pop("u", None)
        for r in c.iloc[i].itertuples(): g = np.random.default_rng([77, int(r.id)]); asked1(L[.1 if np.log(r.sq) > .57 else .0342], r, g, H[r.id], draws=2)
        s = np.sum([x[0] for x in NS["SEEN"]], 0) / np.maximum(np.sum([x[1] for x in NS["SEEN"]], 0), 1e-9); out.append((s / s[:3].mean()).tolist())
    json.dump(out, open(f, "w")); return np.array(out)
def three(O, c, H, k, say=print, sq=None):
    """F in the three ways: each cluster's own list (the first program's), four curves, one curve"""
    from tid2_read import read
    for nm, t in (("each cluster's own list", ("base", "edge", "law", "lawedge")), ("four curves by spread", ("four_newton_far", "four_newton_edge", "four_canonical_far", "four_canonical_edge")), ("one curve for all", ("one_newton_far", "one_newton_edge", "one_canonical_far", "one_canonical_edge"))):
        N, NE, L, LE = (askedof(a, c, H, sq=sq) for a in t); g = k & np.all([np.isfinite(a[:, 0]) for a in (N, NE, L, LE)], 0); r = read(O, c, g, N, NE, L, LE, say=lambda s: None); say("   %-26s %-9s F %.3f +- %.3f nothing free; %.3f +- %.3f constant free (%+.3f); mean Q %.3f, asked %.3f, law %.3f; %s; %s" % (nm, r["lose"], *r["F"][:5], r["Q"][0], r["Q"][2], r["Q"][3], r["A"], r["C"]))
if __name__ == "__main__":
    c, m = clusters(); H = radii(m); t0 = time.time()
    if sys.argv[1] == "ask":
        kind, lib, way, w, W = sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), int(sys.argv[6]); C = curves(c, H, kind, lib, way); q = groups(c, H, kind); d0 = c.iloc[w::W]; q = q[w::W]; R = [d0.id.values]
        for d in (.0342, .1):
            L = library(lib, d); A = np.zeros((len(d0), 11))
            for i, r in enumerate(d0.itertuples()): g = np.random.default_rng([0, int(r.id)]); NS["CURVE"]["u"] = C[q[i]]; NS["SEEN"].clear(); a, wide, n = asked1(L, r, g, H[r.id], edge=way == "edge"); A[i] = np.r_[a, wide, n]
            R.append(A)
        np.savez(os.path.join(BIG2, "ask_%s_%s_%s_%d.npz" % (kind, lib, way, w)), id=R[0], thin=R[1], sun=R[2]); print(kind, lib, way, w, "%.0f s" % (time.time() - t0), C.round(2).tolist() if w == 0 else "", flush=True)
    elif sys.argv[1] == "sky":
        from tid2_read import fake
        kind, s = sys.argv[2], int(sys.argv[3]); O = fake(c, H, kind.split("-")[0], s, edge=kind.endswith("-edge")); np.save(os.path.join(BIG2, "sky_%s_%d.npy" % (kind, s)), O); k = ~c.seen664.values; L = []; three(O, c, H, k, say=L.append, sq=np.clip(c.sq.values, 1, 3.14)); print("\n".join(["made-up sky, truth %s, number %d" % (kind, s)] + L), flush=True)
    else: O = np.load(os.path.join(BIG2, "real_shapes.npz"))["all"]; print("THE REAL SHAPES, the 1,696 that vote"); three(O, c, H, ~c.seen664.values); print("the 664 seen before"); three(O, c, H, c.seen664.values)
