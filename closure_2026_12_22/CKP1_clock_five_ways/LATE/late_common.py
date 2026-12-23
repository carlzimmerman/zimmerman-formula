"""CKP1 LATE, common parts. Imports MGP1's and KTP1's programs unchanged. Env: WGH1_TREE (as KTP1), LATE_TMP = a scratch folder. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(os.path.dirname(HERE)); REPO = os.path.dirname(UP)
os.environ.setdefault("WGH1_TREE", REPO + "/_external_data/ktp1/tree/closure_2026_12_22/MGP1_many_galaxy_pairs"); sys.path.insert(0, UP + "/KTP1_known_truth_pairs"); TMP = os.environ["LATE_TMP"]; os.makedirs(TMP, exist_ok=True)
import ktp1_lib as KL; from ktp1_lib import ML, np, math, T8, FT, WIN; from scipy.integrate import quad
XK = KL.X; KL.X = TMP                                                   # moved tables go to scratch, KTP1's folder is only read
Z = np.load(REPO + "/_external_data/wgh1/score.npz"); DD, PP = Z["D"], Z["p"]; AL, ER = .876, .127; DN = ("main", "z < 0.10", "third 0.6 dex", "|dv| < 1500", "DESI redshifts only"); word = ML.word
ZS = (.5, .3, .2, .1, .05, .02); MUS = lambda f: (0, WIN[f], 2, 3.5)
lb = lambda z, H=70., om=.3: quad(lambda x: 977.792 / H / ((1 + x) * math.sqrt(om * (1 + x) ** 3 + 1 - om)), 0, z)[0]   # Gyr since redshift z
def desi_z():
    """redshift of every real pair and its ring; the z < 0.10 row is the cut of it"""
    p = HERE + "/desi_z.npz"
    if not os.path.exists(p): D = ML.desi(); np.savez(p, z=D["z"], ring=np.digitize(D["R"], ML.RG[1:-1]))
    q = np.load(p); return q["z"], q["ring"]
def score(x, e, lp, a, s): e2 = e ** 2 + .05 ** 2; y = x - lp; A = ((y / e2).sum() + a / s ** 2) / ((1 / e2).sum() + 1 / s ** 2); return math.sqrt(((y - A) ** 2 / e2).sum() + ((A - a) / s) ** 2)
def tons(zs, reading):
    """(weights-free) list of times under slow fall per ring: M = median pair, S = every pair its own"""
    if reading == "M": return [np.array([max(T8 if zs == .5 else lb(zs) - lb(.098), 0.)])] * 4
    z, r = desi_z(); t = np.maximum(lb(zs) - np.interp(z, np.linspace(0, .2, 201), [lb(x) for x in np.linspace(0, .2, 201)]), 0); return [t[r == k] for k in range(4)]
def mean_P(tg, Pg, zs, reading):
    """Pg[t][ring] on the grid tg of times (tg[0] = 0 with P = 1), averaged over the pairs"""
    return np.array([np.interp(np.minimum(t, tg[-1]), tg, Pg[:, k]).mean() for k, t in enumerate(tons(zs, reading))])
