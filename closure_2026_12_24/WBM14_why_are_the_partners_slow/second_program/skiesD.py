"""Second program of WBM14: both readings of every made-up sky, before and after the taught speed is taken off. No real speed.  python3 -B skiesD.py ROW FOOT LIST   -> D_ROW_FOOT_LIST.npz
ROW: main, middle (taught by middle pairs alone), close, mg4, doubles in"""
from learn import *
import time
ROWS = {"main": ("main", ("mid", "close"), 64), "middle": ("main", ("mid",), 32), "close": ("main", ("close",), 32), "mg4": ("mg4", ("mid", "close"), 32), "doubles in": ("doubles in", ("mid", "close"), 32)}


def members(K): u = np.unique(K.A["strong"]); q = K.w["strong"][0]; return K.weak, u, q[u]


if __name__ == "__main__":
    row, f, l = sys.argv[1:4]; kp, pools, n = ROWS[row]; o = {}; t0 = time.time(); T = Teach(f, kp, pools); K = Kind(l, f, kp); M = members(K); k = keep(l, kp); L = get(l)["L"]
    for h, g in (("N", "N"), ("B", "B_" + f)):
        V = sky(l, g)[:n].astype(float); P = T.pred(l, T.fit(data(g, slice(0, n))))
        for w, X in (("0", V), ("1", V - P)): o["m" + h + w] = RD.matched(np.exp(X), M); o["f" + h + w] = RD.fitted(np.exp(X), L, f, k)
    np.savez(os.path.join(TMP, "D_%s_%s_%s.npz" % (row.replace(" ", ""), f, l)), **o); print(row, f, l, "%.0f s" % (time.time() - t0), {a: round(float(v.mean()), 4) for a, v in o.items()}, flush=True)
