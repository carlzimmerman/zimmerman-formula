"""KTP1 blind: section 6. 200 made-up DESI samples per world, real size per ring, drawn (with DESI's star-mass weights) from one half of the box in the planted world, compared with the other half of the sky without slow fall; halves swapped every second draw; weight measured as 1 +- 0.127; scored with MGP1's published p (main forecast row; and the weakest of its four rows). Error of each ring: MGP1's own (bootstrap) error. python3 alarm.py"""
from ptab import *; from grade import score, OLD, DD, word
MS = [None, 0, .5, .76, .95, 2, 3.5]; D = desi(); NR = np.histogram(D["R"], M1.RG)[0]; E = DD[0, 0, 1]
def pool(fn):
    setworld(fn); S = [M1.sim(seed=k) for k in range(1, 6)]; T = {k: np.concatenate([s[k] for s in S]) for k in ("R", "dv", "l1", "l2", "a")}; g = M1.simbase(); T["W"] = 1000.; T["half"] = (g["P"][T["a"], 0] % 250. > 125).astype(int); return T
def half(T, h): k = T["half"] == h; return dict({q: v[k] for q, v in T.items() if q != "W"}, W=1000.)
def draw(T, w, rng):
    i = []
    for r in range(4): k = np.flatnonzero((T["R"] >= M1.RG[r]) & (T["R"] < M1.RG[r + 1])); i.append(rng.choice(k, NR[r], True, w[k] / w[k].sum()))
    i = np.concatenate(i); return dict({q: v[i] for q, v in T.items() if q != "W"}, W=1000.)
if __name__ == "__main__":
    base = pool("main_canonical_none_k1"); BH = [half(base, h) for h in (0, 1)]; sb = [M1.widths(b, M1.weights(b, D))[0][0] for b in BH]; print("no slow fall, widths of the two halves", np.round(sb, 1).tolist())
    for f in M1.FT:
        lp = lambda t, row=0: np.log(OLD[M1.FT.index(f), row, t, 0] / OLD[M1.FT.index(f), row, 0, 0])
        for mu in [None, 0, {"canonical": .95, "alt": .76}[f], 2, 3.5]:
            fn = "main_canonical_none_k1" if mu is None else f"main_{f}_{mu}_k1".replace(".", "p")
            if (mu is None and f == "alt" and False) or not os.path.exists(f"{OUT}/world_{fn}.npz"): continue
            T = pool(fn); H = [half(T, h) for h in (0, 1)]; W = [M1.weights(h, D) for h in H]; rng = np.random.default_rng(11); t = MS.index(2 if mu is None else mu); S = []
            for q in range(200): h = q % 2; x = np.log(M1.widths(draw(H[h], W[h], rng))[0][0] / sb[1 - h]); al = rng.normal(1, .127); S.append([score(x, E, lp(t, r), al, .127) for r in range(4)])
            S = np.array(S); w = S.min(1); print(f"{f} true mu_K {mu}, tested at {MS[t]}: S median {np.median(S[:, 0]):.2f}; reads 5 or more {np.mean(S[:, 0] >= 5):.3f} (main p), {np.mean(w >= 5):.3f} (weakest of its rows); 3 or more {np.mean(S[:, 0] >= 3):.3f}", flush=True)
