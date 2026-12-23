"""KTP1 blind: error of P from the box itself: the 250 Mpc/h box cut into 8 blocks (by the pair's first member, starting place), one left out at a time, ten seeds together. python3 jack.py world base ..."""
from ptab import *
def tabs(fn):
    setworld(fn); S = [M1.sim(seed=k) for k in range(1, 6)]; T = {k: np.concatenate([s[k] for s in S]) for k in ("R", "dv", "l1", "l2", "a")}; o = (BASE["P"][T["a"]] % 250. > 125).astype(int); return T, o @ np.array([1, 2, 4])
def w8(T, k, D): t = dict({q: v[k] for q, v in T.items()}, W=1000.); return M1.widths(t, M1.weights(t, D))[0][0]
if __name__ == "__main__":
    D = desi(); q = sys.argv[1:]; mem = {}
    for w, b in zip(q[::2], q[1::2]):
        for f in (w, b):
            if f not in mem: T, o = tabs(f); mem[f] = np.array([w8(T, o != k, D) for k in range(8)] + [w8(T, o >= 0, D)])
        r = mem[w] / mem[b]; print(f"{w} / {b}: P (5 seeds as one sample) {np.round(r[8], 3).tolist()}, block jackknife error {np.round(np.sqrt(7 / 8 * ((r[:8] - r[:8].mean(0)) ** 2).sum(0)), 3).tolist()}", flush=True)
