"""Second program of WBM14: the real pairs, read once: C.   python3 -B read_C.py -> read_C.out"""
from learn import *
from skiesD import ROWS, members
from testD import load
V = {l: np.log(real(l))[None] for l in ALL6}
own = lambda l, q: V[l if q != "close" else CL[l]]


def contrast(l, f, q, nb=200, **kw):
    K = Kind(l, f, **kw); S = K.base(q); v = own(l, q); return float(K.con(q, v)[0] - S.mean()), float(max(S.std(ddof=1), boots(K, q, v, nb).std(ddof=1)))


def explain(f, i, kp, pools, sets, n=64, nb=60):
    """first written with a full fit for every resampling and group: far too slow, stopped before it had printed anything of C. Same sums, done once."""
    T = Teach(f, kp, pools); K = {l: Kind(l, f, kp) for l in WIDE}; d = {l: K[l].w["strong"][0] / K[l].w["strong"][0].sum() - K[l].w["strong"][1] / K[l].w["strong"][1].sum() for l in WIDE}; Sk = data(rows=slice(0, n)); D = T.D.astype(float); y = T.ys({(q, l): np.concatenate([own(l, q), Sk[q, l]]) for q in ("mid", "close") for l in WIDE}); h = sum(wT[i][l] * (d[l] @ T.wide[l].astype(float)) for l in WIDE); pen = (.45 / SD) ** 2

    def sums(w): s_ = np.stack([(D * w[:, None])[T.lev == j].sum(0) / w[T.lev == j].sum() for j in range(T.nl)]); E_ = D - s_[T.lev]; return (E_.T * w) @ E_, E_.T * w

    def ex(A, b, a, use): c = np.flatnonzero(np.isin(T.col, range(8) if a is None else a)); u = np.isin(T.col[c], range(8) if use is None else use); B = np.linalg.solve(A[np.ix_(c, c)] + pen * np.eye(len(c)), b[c]); return h[c][u] @ B[u]
    A1, E1 = sums(np.ones(len(D))); b1 = E1 @ y.T; g = np.random.default_rng(17); BS = []
    for _ in range(nb): A_, E_ = sums(np.bincount(g.integers(0, len(D), len(D)), minlength=len(D)).astype(float)); BS.append((A_, E_ @ y[:1].T))

    def one(a, use): v = ex(A1, b1, a, use); r = [ex(A_, b_, a, use)[0] for A_, b_ in BS]; return float(v[0] - v[1:].mean()), float(max(v[1:].std(ddof=1), np.std(r, ddof=1)))
    o = {}
    for nm, a in sets.items():
        o[nm] = one(a, None)
        if a is not None: o[nm + " |joint"] = one(None, a)
    return o


def Tof(kp):
    r = []
    for f in FOOTS: t = {l: contrast(l, f, "strong", 200, row=kp) for l in WIDE}; r.append(dict(T=join({l: t[l][0] for l in WIDE}, {l: t[l][1] for l in WIDE})[0], Tl=t))
    return r


def wordC(E, T):
    big = lambda g: all(e[g][0] / t >= .5 and e[g][0] <= -3 * e[g][1] for e, t in zip(E, T)); named = [g for g in GROUPS if big(g)]
    if named: return "NAMED: " + ", ".join(named)
    if big("all groups"): return "SEVERAL TOGETHER"
    if all(abs(e["all groups"][0]) < 2 * e["all groups"][1] or e["all groups"][0] / t < .25 for e, t in zip(E, T)): return "NOT NAMED"
    return "CANNOT TELL"


m = Tof("main"); wT = [join({l: 0 for l in WIDE}, {l: m[i]["Tl"][l][1] for l in WIDE})[1] for i in (0, 1)]
print("C. the slowness of the partners that goes with each group (alone; as part of the joint fit). canonical / alt")
SE = {"all groups": None, **{g: [i] for i, g in enumerate(GROUPS)}}; E = [explain(f, i, "main", ("mid", "close"), SE) for i, f in enumerate(FOOTS)]
for g in SE: print("  %-24s" % g, " / ".join("%+.4f +- %.4f (%3.0f %% of T)" % (*E[i][g], 100 * E[i][g][0] / m[i]["T"]) for i in (0, 1)), "" if g == "all groups" else "   joint: " + " / ".join("%+.4f +- %.4f" % E[i][g + " |joint"] for i in (0, 1)))
print("  WORD C:", wordC(E, [x["T"] for x in m]), flush=True)
for r in ("middle", "close", "mg4", "doubles in"):
    kp, pools, n = ROWS[r]; e = [explain(f, i, kp, pools, SE, n, 30) for i, f in enumerate(FOOTS)]; t = [x["T"] for x in (m if kp == "main" else Tof(kp))]; print("  row %-12s all groups %+.4f +- %.4f / %+.4f +- %.4f  of T %+.4f / %+.4f  %s" % (r, *e[0]["all groups"], *e[1]["all groups"], *t, wordC(e, t)), flush=True)
