"""WBM26, afterwards, no vote: the share of companions too close to disturb the motion (tight) was assumed (0.04, rows 0 and 0.08) and carries most of the error. Such stars do not spoil the image, so they are as common in every RUWE class, while the hidden stars that A1 asks for are not. Here tight and phi are fitted together, for each law of weights, and the laws are compared by their likelihood.
argv: w LIST TIGHT MODEL | read [MODEL]      -> _external_data/wbm26/j_*.npz
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; MINE = sys.argv[1:]; sys.argv[1:] = ["none"]
from wbm26 import *; ARG = MINE
TI = ("0", "0.02", "0.04", "0.06", "0.08", "0.12", "0.16")


def both(z, D, ok, tight, name):
    """as weights(), and ln of the likelihood of the two colours with nothing hidden"""
    CM, q = model(name); tr = CM.track(); S = np.load(os.path.join(CM.EXT, "wbm11/stars.npz")); o = CM.stars(z, S, tr); x, M, BP = (o[a][ok] for a in ("x", "M", "BP")); n = len(x); out = np.ones((n, 2, len(CM.QC)), np.float32); l0 = np.zeros(n); good = np.isfinite(x).all(1)
    for c in range(0, n, 2000):
        k = np.arange(c, min(c + 2000, n)); k = k[good[k]]; (a0, ak), (b0, bk) = (densities(CM, q, x[k, j], M[k, j], BP[k, j], tight) for j in (0, 1)); L0 = (a0 * b0 * q.pt).sum(1); out[k, 0] = np.einsum("nit,nt,t->ni", ak, b0, q.pt) / L0[:, None]; out[k, 1] = np.einsum("nit,nt,t->ni", bk, a0, q.pt) / L0[:, None]; l0[k] = np.log(L0)
    return np.where(D["swap"][:, None, None], out[:, ::-1], out), l0


if ARG[0] == "w":
    for t in TI: D, ok = lists(ARG[1]); w, l0 = both(ARG[1], D, ok, float(t), ARG[2]); C = {}; [C.__setitem__("%s_%s" % (law, f), (w * np.load(O26 / ("s_%s_%s_%s.npz" % (ARG[1], law, f)))["P"]).sum((1, 2))) for law in LAWS for f in ("can", "alt")]; np.savez(O26 / ("j_%s_%s_%s.npz" % (ARG[1], t, ARG[2])), l0=l0, **C)
    print("done", ARG[1], ARG[2], flush=True)
if ARG[0] == "read":
    nm = ARG[1] if len(ARG) > 1 else "1"; J = {(z, t): np.load(O26 / ("j_%s_%s_%s.npz" % (z, t, nm))) for z in LISTS for t in TI}; t = np.array([float(x) for x in TI]); fine = np.linspace(0, .16, 161); top = {}
    from scipy.interpolate import CubicSpline
    def surface(law, foot, zs, lo=0, hi=1.1):
        A = np.zeros((len(TI), len(GRID)))
        for z in zs:
            c = np.load(O26 / ("s_%s_%s_%s.npz" % (z, law, foot))); k = (c["r"] >= lo) & (c["r"] < hi)
            for i, x in enumerate(TI): A[i] += J[z, x]["l0"][k].sum() + curve(c["S"][k], J[z, x]["%s_%s" % (law, foot)][k])
        return CubicSpline(t, A)(fine)
    for foot in ("can", "alt"):
        for law in LAWS:
            for tag, zs, lo, hi in (("all three lists", LISTS, 0, 1.1), ("near", "U", 0, 1.1), ("far", "R", 0, 1.1), ("never used", "N", 0, 1.1)):
                A = surface(law, foot, zs, lo, hi); i, j = np.unravel_index(A.argmax(), A.shape); q = A > A.max() - .5; w = np.exp(A - A.max()); top[foot, law, tag] = A.max(); print("model %s %-3s %-5s %-16s tight %.3f (%.3f to %.3f) | phi %.2f (%.2f to %.2f) | ln L %.1f" % (nm, foot, law, tag, fine[i], fine[q.any(1)].min(), fine[q.any(1)].max(), GRID[j], GRID[q.any(0)].min(), GRID[q.any(0)].max(), A.max()), flush=True)
        for tag in ("all three lists", "near", "far", "never used"): b = max(top[foot, l, tag] for l in LAWS); print("   %s %-16s ln L behind the best law:" % (foot, tag), {l: round(b - top[foot, l, tag], 1) for l in LAWS})
