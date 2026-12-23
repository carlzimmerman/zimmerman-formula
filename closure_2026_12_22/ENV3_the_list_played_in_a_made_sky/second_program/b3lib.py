"""ENV3 blind second program, common part. Own code. Lengths Mpc at H0 = 70, masses Msun at h = 0.7, stellar masses on the list's scale (V8, +0.056).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, ctypes, subprocess
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
np.seterr(all="ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); NWT = os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory")
LRD = os.path.join(REPO, "real_research", "data", "lensing_rar"); EXT = os.path.join(REPO, "_external_data")
W = os.environ.get("ENV3B_SCRATCH", os.path.join(HERE, "cache")); os.makedirs(W, exist_ok=True)
EDG = np.array([8.5, 10.3, 10.6, 10.8, 11.0]); OML = .2793                     # the list's own matter density for distances
RE = np.geomspace(.03, 3., 16); RR = np.loadtxt(os.path.join(LRD, "brouwer2021_rar", "Fig-3_Lensing-rotation-curves_Massbin-1.txt"))[:, 0]
G4C = 4 * np.pi * 6.674e-11 / 2.998e8 ** 2 * 1.989e30 / 3.0857e22 * 1e12       # 4 pi G / c^2, for surface densities in Msun / pc^2 and lengths in Mpc
_z = np.linspace(0, 6, 60001); _e = 1 / np.sqrt(OML * (1 + _z) ** 3 + 1 - OML); _c = np.r_[0, np.cumsum(.5 * (_e[1:] + _e[:-1]) * np.diff(_z))] * 2.998e5 / 70
chi = lambda z: np.interp(z, _z, _c)
zof = lambda c: np.interp(c, _c, _z)
DA = lambda z: chi(z) / (1 + z)
gasf = lambda lm: np.log10(1 + 10 ** (-.69 * lm + 6.63))
mbin = lambda l: np.where((l >= 8.5) & (l < 11), np.digitize(l, EDG) - 1, -1)
class Out:
    def __init__(s, n): s.n = n; s.l = []
    def __call__(s, *a): t = " ".join(str(x) for x in a); print(t, flush=True); s.l.append(t)
    def save(s): open(os.path.join(HERE, s.n + ".out"), "w").write("\n".join(s.l) + "\n")
fm = lambda v, n=2: " ".join(f"{x:.{n}f}" for x in np.ravel(v))
# ---- sources: calibrated n(z) of the source's own tomographic bin, sources with Z_B > z_l + 0.2, inverse critical density for physical lengths
def sources():
    from astropy.io import fits
    N = fits.open(os.path.join(REPO, "reviews", "claude_closure_review_2026_11_29", "rule6", "kids1000_inputs", "xipm_KIDS1000.fits"))["NZ_SOURCE"].data
    zm = np.asarray(N["Z_MID"], float); p = np.array([N[f"BIN{i}"] for i in range(1, 6)], float); p /= p.sum(1)[:, None]; return zm, p
TED = np.array([.1, .3, .5, .7, .9, 1.2]); MB = np.array([-.009, -.011, -.015, .002, .007])
tomo = lambda zb: np.clip(np.searchsorted(TED, zb, side="left") - 1, 0, 4)
def kbin(zl, zm, p):
    """k per (lens, tomographic bin)"""
    zl = np.atleast_1d(zl); c = chi(zl); return G4C * (c / (1 + zl))[:, None] * (np.clip(1 - c[:, None] / chi(zm)[None], 0, None) @ p.T)
def cc(name):
    so = os.path.join(W, name + ".so"); src = os.path.join(HERE, name + ".c")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src):
        t = so + str(os.getpid()); subprocess.check_call(["cc", "-O3", "-march=native", "-ffast-math", "-shared", "-fPIC", "-o", t, src]); os.replace(t, so)
    return ctypes.CDLL(so)
ptr = lambda a: a.ctypes.data_as(ctypes.c_void_p)
# ---- halos at the box's epoch, z 0.1865, Bolshoi-Planck
AB = .842842; ZB = 1 / AB - 1; OM0 = .307; HB = .7
_ez2 = OM0 * (1 + ZB) ** 3 + 1 - OM0; RHOC = 2.7754e11 * .49 * _ez2; RHOM = 2.7754e11 * .49 * OM0 * (1 + ZB) ** 3; _x = OM0 * (1 + ZB) ** 3 / _ez2 - 1; DVIR = 18 * np.pi ** 2 + 82 * _x - 39 * _x * _x
mu = lambda x: np.log1p(x) - x / (1 + x)
rvir = lambda M: (3 * M / (4 * np.pi * DVIR * RHOC)) ** (1 / 3)
cvir = lambda M: 7.85 * (M * HB / 2e12) ** -.081 * (1 + ZB) ** -.71             # Duffy et al. 2008, all halos, virial (from memory)
RS3 = np.geomspace(1e-4, 40, 600)
def halo_m3(M, cf=1., soft=True):
    """enclosed mass at RS3 of a halo of virial mass M with NWT31R's soft edge; exactly M inside the virial radius"""
    R = rvir(M); c = cf * cvir(M); y = RS3 * c / R; d = mu(y) / mu(c) * M / (4 * np.pi / 3 * RS3 ** 3) / RHOM; Rm = np.exp(np.interp(-np.log(200), -np.log(d), np.log(RS3)))
    if not soft: return M * mu(np.minimum(y, c)) / mu(c)
    nu = np.interp(np.log10(M), [11, 11.5, 12, 12.5, 13, 13.5, 14, 14.5], [.68, .76, .86, 1., 1.2, 1.48, 1.85, 2.35]); rt = (1.9 - .18 * nu) * Rm
    f = y * y / (1 + y) ** 2 / (1 + (RS3 / rt) ** 4) ** 2; m = mu(y[0]) + np.r_[0, np.cumsum(.5 * (f[1:] + f[:-1]) * np.diff(np.log(RS3)))]; return M * m / np.interp(np.log(R), np.log(RS3), m)
_mm = {}
def _mats(R):
    """matrices from enclosed masses at RS3 to (mass inside a cylinder / pi R^2, surface density at R), Msun/pc^2; dM/dr constant inside a shell"""
    k = tuple(R)
    if k not in _mm:
        R = np.array(R); e = np.r_[RS3[0] * 1e-3, RS3]; ns = 24; en = np.zeros((len(R), len(RS3))); sg = np.zeros_like(en)
        F = lambda t: np.where(t > R, np.arccos(np.minimum(R / np.maximum(t, 1e-300), 1)) / R, 0.)      # integral of dr / (r sqrt(r^2 - R^2))
        for i in range(len(RS3)):
            for q in np.linspace(e[i], e[i + 1], 2 * ns + 1)[1::2]: en[:, i] += np.where(R < q, 1 - np.sqrt(np.maximum(1 - (R / q) ** 2, 0)), 1.) / (np.pi * R ** 2) / ns
            sg[:, i] = (F(e[i + 1]) - F(e[i])) / (2 * np.pi) / (e[i + 1] - e[i])
        D = np.eye(len(RS3)) - np.eye(len(RS3), k=-1); _mm[k] = (en @ D / 1e12, sg @ D / 1e12)
    return _mm[k]
def esd3(m3, R): a, b = _mats(R); return np.asarray(m3) @ (a - b).T
def sig3(m3, R): return np.asarray(m3) @ _mats(R)[1].T
def enc3(m3, R): return np.asarray(m3) @ _mats(R)[0].T
