"""TID2: the shape asked of every real cluster (from its place in the Galaxy, listed size, tidal radius, mass, age, faintest listed star, and how far its listed stars lie from the middle; no direction is opened).
python3 -B -W ignore tid2_ask.py <tag> <part> <parts> [lib=newton|canonical|alt|smooth|old] [lam=1] [size=1] [dirt=0] [deep=99] [births=all|calm|hot|small|wide] [how=own|table] [edge=0|1] [seed=0] -> _external_data/tid2/ask_<tag>_<part>.npz
Two rows of shape() per cluster: where the disc is thin (squeeze equal to the stretch) and as near the Sun (3.14 times); the reading goes between them by the logarithm of the cluster's own squeeze."""
import time; from tid2_lib import *
SETS = dict(newton=["gx_small_*.npz", "gx_mid_*.npz", "gx_large_*.npz", "gx_huge_*.npz"], canonical=["law_canonical_*.npz"], alt=["law_alt_*.npz"], smooth=["law_newton_*.npz"]); BI = dict(all=None, calm=lambda b: b[2] == 1, hot=lambda b: b[2] > 1, small=lambda b: b[1] < .4, wide=lambda b: b[1] > .4)
class Join:
    """several files of made-up clusters as one library"""
    def __new__(cls, pats, **kw):
        L = [Made(p, **kw) for p in pats if glob.glob(os.path.join(kw.get("big", BIG2), p))]; o = L[0]
        for a in L[1:]: o.X += a.X; o.m += a.m
        for k in ("M", "t", "d", "b", "h"): setattr(o, k, np.concatenate([getattr(a, k) for a in L]))
        o.top, o.low = np.quantile(o.M, .97), np.quantile(o.M, .03); return o
def library(kind, d, births="all"): return Join(["lib_[0-9]*.npz", "libbig_*.npz"], big=BIG1, births=BI[births]) if kind == "old" else Join(SETS[kind], dens=d, births=BI[births])
if __name__ == "__main__":
    tag, w, W = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); O = dict(lib="newton", lam="1", size="1", dirt="0", deep="99", births="all", how="own", edge="0", seed="0"); O.update(a.split("=") for a in sys.argv[4:]); t0 = time.time(); c, m = clusters(); c = c.iloc[w::W]; H = radii(m[m.id.isin(c.id)]); R = [c.id.values]
    for d in (.0342, .1):
        L = library(O["lib"], d, O["births"]); A = np.zeros((len(c), 11))
        for i, r in enumerate(c.itertuples()): g = np.random.default_rng([int(O["seed"]), int(r.id)]); a, wide, n = asked(L, r, g, H[r.id], how=O["how"], edge=O["edge"] == "1", lam=float(O["lam"]), size=float(O["size"]), deep=float(O["deep"]), dirt=float(O["dirt"])); A[i] = np.r_[a, wide, n]
        R.append(A)
    np.savez(os.path.join(BIG2, "ask_%s_%d.npz" % (tag, w)), id=R[0], thin=R[1], sun=R[2]); print(tag, w, len(c), "clusters, widened beyond 2.2 in", int((R[2][:, 9] > 2.2).sum()), "none in", int((~np.isfinite(R[2][:, 0])).sum()), "%.0f s" % (time.time() - t0), flush=True)
