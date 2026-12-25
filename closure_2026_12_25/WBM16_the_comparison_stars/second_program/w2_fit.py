"""WBM16 second program, step 2: the finder on every star read, whole and in halves.   python3 -B w2_fit.py part parts
Nothing is counted here. Variants: base (blocks of 4 days), b10 (blocks of 10 days), nom (two-peaked and blended visits left out)."""
from w2_lib import *


def stars():
    """all visits read, as one Stars object"""
    P = [load(os.path.join(OUT, "visits_%d.npz" % i)) for i in range(3)]; return Stars({k: np.concatenate([p[k] for p in P]) for k in P[0]})


def fit(S, rows, days=4., drop=False, detail=False):
    """finder and halves for some stars; returns arrays in the order of rows, and flat arrays (left-overs without the pull of the path, visits used)"""
    S.set_blocks(days); n = len(rows); pos = np.full(len(S.ids), -1); pos[rows] = np.arange(n); O = {}; r = np.zeros(len(S.V["t"]), np.float32); u = np.zeros(len(r), bool)
    for q in S.pieces(rows):
        ok, X = S.design(q); _, w, e, blk, bad = S.pad(q, S.V["w"], S.V["e"], S.blk, S.V["multi"] | S.V["blend"]); ok0 = ok
        if drop: ok = ok & ~bad; few = ok.sum(1) < 20; ok = np.where(few[:, None], ok0, ok); w = np.where(ok, w, 0)
        o = whole(X, w, e, ok); k = pos[q]; res = dict(D=o["D"], nu=o["nu"], c9=o["c9"], s2=o["s2"], acc=o["acc"], cov=o["cov"], few=few if drop else np.zeros(len(q), bool))
        for h in (0, 1): res["D%d" % h], res["a%d" % h], res["ok%d" % h] = half(X, w, o["iv"], blk % 2 == h, o["c9"], o["nu"])
        R, d = o["R"], o["d"]; res["fall"] = (R[:, 5:9, 9] ** 2).sum(1); res["siv"] = o["iv"].sum(1); lev = leverage(X, o); fr = o["r9"] / np.sqrt(np.clip(1 - lev, .3, 1)); S.flat(q, np.where(o["use"], fr, 0), r); S.flat(q, o["use"], u)
        if detail:
            p5 = params(R[:, [0, 1, 2, 3, 4]][:, :, [0, 1, 2, 3, 4, 9]], d, 5); res["pm"] = p5[:, 3:5]; _, m, ss = S.pad(q, S.V["n"], S.V["ss"]); res["one"] = ((ss + m * o["r9"] ** 2) * o["use"]).sum(1) / np.maximum((m * o["use"]).sum(1) - 5, 1)
            f = np.full(len(q), np.nan)
            for i in np.flatnonzero(o["D"] > 9): f[i] = firmness(X, w, o, blk, i)
            res["firm"] = f; res["share_bad"] = (bad & ok0).sum(1) / ok0.sum(1)
        for a, v in res.items(): O.setdefault(a, np.zeros((n,) + v.shape[1:], v.dtype))[k] = v
    S.set_blocks(4.); return O, r, u


if __name__ == "__main__":
    part, parts = int(sys.argv[1]), int(sys.argv[2]); S = stars(); rows = np.arange(len(S.ids))[part::parts]; Z = dict(ids=S.ids[rows])
    if (S.cnt < 20).any(): say("  stars with under 20 visits:", int((S.cnt < 20).sum()))
    for v in VARS: days, drop = (10. if v == "b10" else 4.), v == "nom"; O, r, u = fit(S, rows, days, drop, v == "base"); mine = np.isin(S.row, rows); Z.update({v + "|" + a: x for a, x in O.items()}); Z[v + "|r"] = r[mine]; Z[v + "|use"] = u[mine]
    np.savez(os.path.join(OUT, "fit_%d.npz" % part), **Z); say("part", part, "stars", len(rows), "left with under 20 visits when two-peaked ones go:", int(Z["nom|few"].sum()) if "nom|few" in Z else "not asked")
