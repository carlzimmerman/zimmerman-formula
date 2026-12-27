"""TID2, after the reading (no vote): the shape asked of every cluster of any age, by the same way of asking, with made-up clusters from 20 million years on (the reading used those over 80). Clusters under 15 million years are laid beside made-up ones of 20.
python3 -B -W ignore tid2_young_ask.py <newton | canonical> <edge 0|1> <part> <parts> -> _external_data/tid2/young_<lib>_<edge>_<part>.npz ; python3 -B -W ignore tid2_young_ask.py sum -> tid2_young_ask.out, .json"""
import json, time; from tid2_lib import *; import tid2_lib as T2
from tid2_ask import SETS
from tid2_young import sample
class Young(Made):
    def match(s, x, M, age, lim, need=14, most=60, g=None):
        a, b, c = abs(np.log(s.half(lim) / x)), abs(np.log(s.M / np.clip(M, s.low, s.top))), abs(np.log(s.t / np.clip(age, 20., 560.)))
        for w in (1., 1.5, 2.2, 3.3, 5.):
            k = np.flatnonzero((a < .08 * w) & (b < .69 * w) & (c < .3 * w))
            if len(k) >= need: break
        return (k, 99.) if len(k) < 5 else (g.permutation(k)[:most], w)
def library(kind, d):
    L = [Young(p, dens=d, tmin=15.) for p in SETS[kind] if glob.glob(os.path.join(BIG2, p))]; o = L[0]
    for a in L[1:]: o.X += a.X; o.m += a.m
    for k in ("M", "t", "d", "b", "h"): setattr(o, k, np.concatenate([getattr(a, k) for a in L]))
    o.top, o.low = np.quantile(o.M, .97), np.quantile(o.M, .03); return o
if __name__ == "__main__" and sys.argv[1] != "sum":
    kind, edge, w, W = sys.argv[1], sys.argv[2] == "1", int(sys.argv[3]), int(sys.argv[4]); t0 = time.time(); c, m = sample(); c = c.iloc[w::W]; H = radii(m[m.id.isin(c.id)]); R = [c.id.values]
    for d in (.0342, .1):
        L = library(kind, d); A = np.full((len(c), 11), np.nan)
        for i, r in enumerate(c.itertuples()): a, wide, n = asked(L, r, np.random.default_rng([7, int(r.id)]), H[r.id], edge=edge); A[i] = np.r_[a, wide, n]
        R.append(A)
    np.savez(os.path.join(BIG2, "young_%s_%d_%d.npz" % (kind, edge, w)), id=R[0], thin=R[1], sun=R[2]); print(kind, edge, w, "%.0f s" % (time.time() - t0))
elif __name__ == "__main__":
    c, m = sample(); O = places(c, m); n = c.n.values.astype(float); age = 10 ** (c.age.values - 6); OUT, J = [], []; say = lambda s: (print(s), OUT.append(s))
    def tab(kind, edge): z = [np.load(f) for f in sorted(glob.glob(os.path.join(BIG2, "young_%s_%d_[0-9]*.npz" % (kind, edge))))]; i = np.concatenate([a["id"] for a in z]); T, S = (np.concatenate([a[q] for a in z]) for q in ("thin", "sun")); j = np.argsort(i); j = j[np.searchsorted(i[j], c.id.values)]; assert (i[j] == c.id.values).all(); w = (np.log(np.clip(c.sq.values, .3, 5.5)) / np.log(3.14))[:, None]; w = np.where(w < 0, .65 * w, w); return T[j] + (S[j] - T[j]) * w
    N, NE, L = tab("newton", 0), tab("newton", 1), tab("canonical", 0); v = .5 * 1.25 / n
    for lo, hi in ((0, 10), (10, 20), (20, 40), (40, 60), (60, 100), (100, 200), (200, 500), (500, 5000)):
        q = (age >= lo) & (age < hi) & np.isfinite(O[:, 0]); s = q & np.isfinite(N[:, 0]) & np.isfinite(L[:, 0]) & np.isfinite(NE[:, 0]); a, e = mean(O[q, 0], v[q]); r = mean(O[s, 0], v[s], also=(N[s, 0], NE[s, 0], L[s, 0])); o = mean(O[s, 6], 2.5 / n[s], n=100, also=(N[s, 6], NE[s, 6], L[s, 6])); J.append([lo, hi, float(np.median(age[q])), int(q.sum()), float(a[0]), float(e[0]), int(s.sum()), *[float(x[0]) for x in r], *[float(x[0]) for x in o], float(np.median(c.sq[q])), float(np.mean(O[q, 0] > 0))]); say("%4d to %4d million years (middle %4.0f), %4d clusters, %.2f of them drawn out along the disc: mean Q %.3f +- %.3f | the %d with made-up partners: seen %.3f +- %.3f; Newton %.3f (thin edge lost %.3f), the law %.3f | outer ring %.3f +- %.3f; Newton %.3f (%.3f), the law %.3f" % (lo, hi, np.median(age[q]), q.sum(), np.mean(O[q, 0] > 0), a[0], e[0], s.sum(), *J[-1][7:17]))
    open(os.path.join(HERE, "tid2_young_ask.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(HERE, "tid2_young_ask.json"), "w"), indent=1)
