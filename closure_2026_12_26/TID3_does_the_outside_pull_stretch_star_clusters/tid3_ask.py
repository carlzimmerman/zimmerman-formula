"""TID3: the shape asked of every real cluster if MOND's uneven pull holds inside it; the same way of asking as TID2 (tid2_ask.py), with the made-up clusters of tid3_gpu.py. No direction of any real star is opened.
python3 -B -W ignore tid3_ask.py <cb|cr|ab|qb|nb>[1|2] <part> <parts> -> _external_data/tid2/ask_M<tag>_<part>.npz ; 1, 2: from the first or the second batch of made-up clusters alone"""
import os, sys, time; HERE3 = os.path.dirname(os.path.abspath(__file__)); [sys.path.insert(0, os.path.join(HERE3, "..", d)) for d in ("TID1_does_the_tide_move_small_star_clusters", "TID2_the_shape_of_star_clusters")]
from tid2_lib import *
BIG3 = os.path.join(HERE, "..", "..", "_external_data", "tid3")
def library(tag, d): return Made("ux_%s_%s*.npz" % (tag[:2], {"": "", "1": "[01]", "2": "[23]"}[tag[2:]]), big=BIG3, dens=d)
if __name__ == "__main__":
    tag, w, W = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); t0 = time.time(); c, m = clusters(); c = c.iloc[w::W]; H = radii(m[m.id.isin(c.id)]); R = [c.id.values]
    for d in (.0342, .1):
        L = library(tag, d); A = np.zeros((len(c), 11))
        for i, r in enumerate(c.itertuples()): a, wide, n = asked(L, r, np.random.default_rng([0, int(r.id)]), H[r.id]); A[i] = np.r_[a, wide, n]
        R.append(A)
    np.savez(os.path.join(BIG2, "ask_M%s_%d.npz" % (tag, w)), id=R[0], thin=R[1], sun=R[2]); print(tag, w, len(c), "clusters, widened beyond 2.2 in", int((R[2][:, 9] > 2.2).sum()), "none in", int((~np.isfinite(R[2][:, 0])).sum()), "%.0f s" % (time.time() - t0), flush=True)
