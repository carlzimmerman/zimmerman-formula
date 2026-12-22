"""BRC3 library: the law of 'balls round the centre' (H, H2 solved for a lone point mass), bodies as sums of Gaussians, and the engine brc3_balls.c.
Units kpc, Msun, m/s^2. The program is compiled into BRC3_SCRATCH (or the system's temporary folder). Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, ctypes, subprocess, tempfile
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import nnls
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); SC = os.environ.get("BRC3_SCRATCH", os.path.join(tempfile.gettempdir(), "brc3")); os.makedirs(SC, exist_ok=True)
FEET = ("canonical", "alt"); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; G, MSUN, KPC = 6.6743e-11, 1.98847e30, 3.0856775814913673e19; GK = G * MSUN / KPC ** 2; X5 = 5.41; SIGMA, XT1, XT2 = 0.05, 100., 1.
RHOB = 6.7; RHOC = X5 * RHOB; RHOM = RHOB + RHOC                                     # cosmic means of ordinary, cold and all matter, Msun/kpc^3 (the quick look's 6.7 and 6.7 x 6.41)
law = lambda b, a0: .5 * b + np.sqrt(.25 * b * b + a0 * b)
# ---- H and H2: a lone point mass must feel [target]_+ with D's own push counted. G = m = a0 = 1, y = 1/r^2
DLY = .025; LY = np.arange(math.log(1e-11), math.log(1e7), DLY); YY = np.exp(LY)
def cum(H, p): return np.concatenate([[0], np.cumsum(.5 * (H[1:] * YY[1:] + H[:-1] * YY[:-1]) * DLY)]) + H[0] * YY[0] / (1 + p)
def push(H, r=YY ** -.5):
    W = cum(H, .5) / YY; s = r * r / 3; dr = r * DLY / 2; x = r[:, None]; t = x * x / s[None]; return (W * dr * np.exp(-t / 2) * (x / s[None]) * (1 - t / 2)).sum(1)
def solve(target, n=400):
    H = target.copy(); ed = 80
    for k in range(n):
        N = np.maximum(target - push(H), 0); N[:ed] = target[:ed] * N[ed] / max(target[ed], 1e-300); N[-ed:] = target[-ed:] * (N[-ed - 1] / target[-ed - 1] if target[-ed - 1] > 0 else 0); d = np.abs(N - H).max() if target.min() <= 0 else (np.abs(N - H) / target).max(); H = .5 * (H + N)
        if d < 1e-7: break
    return H
_c = os.path.join(SC, "law_%g.npz" % SIGMA)
if os.path.exists(_c): _z = np.load(_c); HT, KT = _z["H"], _z["K"]
else:
    HT = solve(law(YY, 1.) - YY); KT = solve(np.maximum(law(SIGMA * YY, 1.) - YY, 0)); np.savez(_c + ".%d.npz" % os.getpid(), H=HT, K=KT); os.replace(_c + ".%d.npz" % os.getpid(), _c)
HI, KI = cum(HT, .5), cum(KT, .5)
_so = os.path.join(SC, "brc3_balls.so"); _src = os.path.join(HERE, "brc3_balls.c")
if not os.path.exists(_so) or os.path.getmtime(_so) < os.path.getmtime(_src): subprocess.check_call(["clang", "-O3", "-ffast-math", "-fno-finite-math-only", "-mcpu=native", "-shared", "-fPIC", "-o", _so + ".%d" % os.getpid(), _src]); os.replace(_so + ".%d" % os.getpid(), _so)
L = ctypes.CDLL(_so); _d = lambda a: a.ctypes.data_as(ctypes.POINTER(ctypes.c_double)); _i = lambda a: a.ctypes.data_as(ctypes.POINTER(ctypes.c_int)); _keep = [np.ascontiguousarray(q, float) for q in (HT, HI, KT, KI)]
L.setlaw.argtypes = [ctypes.c_int, ctypes.c_double, ctypes.c_double] + [ctypes.POINTER(ctypes.c_double)] * 4 + [ctypes.c_double]; L.setlaw(len(LY), LY[0], DLY, *[_d(q) for q in _keep], GK)
NB_, NF_, NMV = 6, 2, 12
def balls(x, mu, va, ty, mo, xb, term, X_=(100.,), offs=(0.,), means=(0., 0.), feet=FEET, h=.025, rmin=2., rmax=6000., xd=(0, 0, 0), hx=400., eps=.025, every=False, energy=False, life=False):
    """slopes of T, F[foot, case, mover, 3] in Msun m/s^2; cases = X times the mean + offs (Msun/kpc^3), pairs taken together. mo: mover of each Gaussian (-1: held). means: mean densities taken out of the ball masses."""
    x = np.ascontiguousarray(x, float); mu = np.ascontiguousarray(mu, float); va = np.ascontiguousarray(va, float); ty = np.ascontiguousarray(ty, np.int32); mo = np.ascontiguousarray(mo, np.int32); xb = np.ascontiguousarray(xb, float); xd = np.ascontiguousarray(xd, float); rm = RHOB if term == 1 else RHOM; bk = np.array([a * rm + o for a, o in zip(X_, offs)], float); az = np.array([A0[f] if isinstance(f, str) else f for f in feet], float); nm = int(mo.max()) + 1; F = np.zeros((NF_, NB_, NMV, 3)); T = np.zeros((NF_, NB_)); lf = np.zeros(len(xb)); assert nm <= NMV and len(bk) <= NB_
    d = ctypes.c_double; bad = L.balls(len(mu), _d(x), _d(mu), _d(va), _i(ty), _i(mo), max(nm, 0), term, len(bk), _d(bk), d(means[0]), d(means[1]), len(az), _d(az), d(h), d(rmin), d(rmax), len(xb), _d(xb), _d(xd), d(hx), d(eps), int(every), _d(F), _d(T) if energy else None, _d(lf) if life else None)
    o = [F[:len(az), :len(bk), :max(nm, 1)]]; o += [T[:len(az), :len(bk)]] if energy else []; o += [lf] if life else []; o += [bad]; return o
def peaks(x, mu, va, ty, term, r, start): p = np.ascontiguousarray(start, float).copy(); x, mu, va = (np.ascontiguousarray(q, float) for q in (x, mu, va)); ty = np.ascontiguousarray(ty, np.int32); L.peaks(len(mu), _d(x), _d(mu), _d(va), _i(ty), term, ctypes.c_double(r), len(p), _d(p)); return p
# ---- counted halos (NWT28, as OVL1) as sums of Gaussians
_J = json.load(open(os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory", "NWT28_halo_budget", "nwt28_budget.json"))); _LB, _LR = np.array(_J["lgMb"]), np.array(_J["lgM200"]["a"]) - np.array(_J["lgMb"]); mn = lambda x: np.log1p(x) - x / (1 + x); RHOCR = 3 * (70e3 / 3.0856775814913673e22) ** 2 / (8 * math.pi * G) * KPC ** 3 / MSUN
def halo(Mb): M = Mb * 10 ** np.interp(np.log10(Mb), _LB, _LR); c = 5.71 * (M / (2e12 / .7)) ** -.084; return M, c, (3 * M / (800 * math.pi * RHOCR)) ** (1 / 3)          # Msun, -, kpc
def cold(r, Mb): M, c, R = halo(Mb); return X5 / (1 + X5) * M * mn(np.minimum(r, R) * c / R) / mn(c)
KG = 7; SGK = np.geomspace(.012, .55, KG); _xx = np.geomspace(.004, 2.5, 90); _cg = np.linspace(2, 40, 77)
from scipy.special import erf
_GM = np.stack([erf(_xx / s / 2 ** .5) - (2 / math.pi) ** .5 * _xx / s * np.exp(-_xx ** 2 / 2 / s ** 2) for s in SGK], 1)
def _fit(c): t = mn(np.minimum(_xx, 1) * c) / mn(c); w = 1 / (t + .003); w[(_xx > .8) & (_xx < 1.3)] *= .5; A = np.vstack([_GM * w[:, None], 300 * np.ones((1, KG))]); return nnls(A, np.concatenate([t * w, [300.]]))[0]
_WG = np.maximum(np.array([_fit(c) for c in _cg]), 1e-5)                                 # no layer is quite empty, so each has a pull
def gauss(Mb):
    """layers (mass, variance) of the counted cold halo round ordinary mass Mb: [k, ...]"""
    M, c, R = halo(np.asarray(Mb, float)); w = np.stack([np.interp(c, _cg, _WG[:, k]) for k in range(KG)]); w = w / w.sum(0); return X5 / (1 + X5) * M * w, (SGK.reshape((KG,) + (1,) * np.ndim(M)) * R) ** 2
def rd(Mb): return 3.0 * (np.asarray(Mb, float) / 5e10) ** .3                         # disc length of a neighbour, kpc (its lump has variance 2 R_d^2 each way)
