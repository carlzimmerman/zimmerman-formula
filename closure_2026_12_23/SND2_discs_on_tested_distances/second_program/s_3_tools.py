"""Crowding, the lone flag, cubes, and the reading of the discs."""
from s_0_common import *
from scipy.spatial import cKDTree
import json
G = 4.30091e-6                              # kpc (km/s)^2 / Msun
FOOT = {'canonical': 9.36e-11, 'alt': 1.13e-10}
KMS2KPC = 3.0857e19 / 1e6                   # m/s^2 to (km/s)^2 per kpc
NUM = json.load(open(os.path.join(ROOT, 'closure_2026_12_23/KMP3_fresh_radio_discs/second_program/numbers.json')))
_m = pd.read_csv(os.path.join(ROOT, 'real_research/data/2mrs_catalog.csv')).dropna()
_n = unit(_m.RAJ2000, _m.DEJ2000); _cz = _m.cz.values.astype(float); _D = to_cmb(_m.RAJ2000, _m.DEJ2000, _cz) / 70
_k = (_D > 5) & (_D < 140); _n, _cz, _D, _K = _n[_k], _cz[_k], _D[_k], _m.Ktmag.values[_k]
_MK = _K - 5 * np.log10(_D) - 25; _b = _MK < -24
BN, BCZ, BD, BMK = _n[_b], _cz[_b], _D[_b], _MK[_b]; TREE = cKDTree(BN * BD[:, None])

def crowd(ra, dec, D, czh, groups=None):
    """y = log10(1 + n); also the bare counts. Mean count: a curve of second order in D in each group."""
    n = unit(ra, dec); N = np.zeros(len(n))
    for i, l in enumerate(TREE.query_ball_point(n * np.asarray(D)[:, None], 8.0)):
        l = np.array(l, int)
        own = (BN[l] @ n[i] > np.cos(np.radians(1 / 60))) & (np.abs(BCZ[l] - czh[i]) < 300)
        N[i] = (~own).sum()
    g = np.zeros(len(n), int) if groups is None else groups; mean = np.empty(len(n))
    for k in np.unique(g):
        o = g == k; mean[o] = np.polyval(np.polyfit(D[o], N[o], 2), D[o])
    return np.log10(1 + N / np.maximum(mean, 0.1)), N

def lone(ra, dec, D, czh, lms):
    """No 2MRS galaxy heavier than the disc's stars within 1 Mpc across and 1000 km/s."""
    n = unit(ra, dec); lm = -0.4 * (BMK - 3.28) - 0.2; T = cKDTree(BN); out = np.ones(len(n), bool)
    for i, l in enumerate(T.query_ball_point(n, 2 * np.sin(0.5 / np.asarray(D)))):
        l = np.array(l, int); dv = np.abs(BCZ[l] - czh[i])
        own = (BN[l] @ n[i] > np.cos(np.radians(1 / 60))) & (dv < 300)
        out[i] = not np.any((dv < 1000) & ~own & (lm[l] > lms[i]))
    return out

def cubes(ra, dec, D):
    k = np.floor(unit(ra, dec) * np.asarray(D)[:, None] / 40).astype(int)
    return np.unique(k, axis=0, return_inverse=True)[1].ravel()

HX, HW = np.polynomial.hermite_e.hermegauss(9); HW = HW / HW.sum()
def reading(d, D, a0, width=None):
    """d: table; D: distance for the masses. Returns miss, S, mb, x (gas share less the usual)."""
    sh = 2 * np.log10(D / d.D.values); lms, lmhi = d.lms.values + sh, d.lmhi.values + sh
    lmg = lmhi + np.log10(1.33); mb = np.log10(10 ** lms + 10 ** lmg)
    x = lmg - lms - np.polyval(NUM['usual_gas_share'], np.clip(mb, 8.5, 11.5))
    W = np.fmax(d.W20.values, d.W50.values) if width is None else d[width].values
    q = NUM['width_fashi']
    lv = np.log10(150) + q['p0'] + q['p1'] * np.log10(W / 2 / np.sin(np.radians(d.inc.values)) / 150) + NUM['lean'] * x
    r = 1.10 * 10 ** (0.506 * lmhi - 3.293) / 2
    # speed squared = r times the pull g, with g = (b + sqrt(b^2 + 4 a0 b)) / 2 and b = G M / r^2
    def law(a):
        s = 0
        for h, w in zip(HX, HW):
            gb = G * (1.12 * 10 ** (lms + 0.12 * h) + 1.28 * 10 ** lmg) / r ** 2
            s = s + w * 0.5 * np.log10(r * (gb + np.sqrt(gb * gb + 4 * a * KMS2KPC * gb)) / 2)
        return s
    return lv - law(a0), (law(a0 * 10 ** 0.1) - law(a0 * 10 ** -0.1)) / 0.2, mb, x, lms
