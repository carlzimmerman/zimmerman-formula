"""TTG1 shared numbers. Information only; footings never pooled. kappa = 1/2, 5.41 and L* are FITTED.
Paths: TTG1_SCRATCH = any empty scratch folder (tables, CMB runs); nothing large is written in the repository."""
import os, sys, math, json
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np
np.seterr(all="ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../..")); SCR = os.environ.get("TTG1_SCRATCH", "")
C, MPC, G, MS = 2.99792458e8, 3.0856775814913673e22, 6.6743e-11, 1.98892e30
FOOT = ("canonical", "alt"); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; FB = 1 / 6.41
XI = {("canonical", 8): 1.29e4, ("alt", 8): 1.17e4, ("canonical", 10): 1.05e4, ("alt", 10): 9.5e3}      # SYN4 / NWT26, not re-tuned
H674 = 67400 / C                                                                                       # 1/Mpc; the theory's K0 = 3 x 67.4 km/s/Mpc, a constant of the action
WL = lambda y: np.sqrt(0.25 + 1 / y) - 0.5                                                              # law = (1 + WL) x Newton at Newtonian pull y a0
WM = lambda y: WL(y) - 1 / y / (6 * np.sqrt(0.25 + 1 / y))                                               # mean slope over directions (NWT9's web recipe)
def T4(E, foot, n):
    """T_eta_eta / 4 in 1/Mpc^2 (physical) at expansion rate E = H / (67.4 km/s/Mpc)"""
    return 0.5 * XI[foot, n] * (3 * H674) ** 2 * E ** n
def growth(Om, a):
    """linear growth of all matter, 1 today, flat"""
    x = np.linspace(math.log(1e-3), 0, 6001); E2 = Om * np.exp(-3 * x) + 1 - Om; q = np.cumsum(np.exp(-2 * x) * E2 ** -1.5) * (x[1] - x[0]); q += 0.4 * np.exp(2.5 * x[0]) / Om ** 1.5; D = np.sqrt(E2) * q; return np.interp(np.log(a), x, D / D[-1])
def web(pk, Om, h):
    """root mean square pull of the linear web today, all matter, m/s^2 : (3/2) H0^2 Om x displacement; pk = (k in 1/Mpc, P in Mpc^3)"""
    k, P = pk; return 1.5 * (h * 1e5 / MPC) ** 2 * Om * math.sqrt(float(np.sum(0.5 * (P[1:] + P[:-1]) * np.diff(k))) / (2 * math.pi ** 2)) * MPC
def web_pull(pk, Om, h, foot, n, a, w=1.0, fb=FB, xi=1.0, below=None, steps=60):
    """the pull at which the action reads the slope, in a0: |grad phi| of the linear web of ordinary matter, where lap phi = 4 pi G rho_b + (T/4) eta, so the range term weakens every wave by 1 + a^2 W T/(4 k^2),
    W being the slope at that same pull (one answer: the right side rises slower than the pull). a = array of scale factors; pk = (k, P today, standard growth) or (k, [P of ordinary matter at each a]); w multiplies the pull before W is read;
    below = only waves longer than this k, W still from all of them. Found by reviewer B: the first version read the slope at Newton's pull (range term left out)."""
    k, P = pk; a = np.atleast_1d(np.asarray(a, float)); P = np.asarray(P); own = P.ndim == 2; P = np.atleast_2d(P); j = np.unique(np.linspace(0, len(k) - 1, 500).astype(int)); q = np.concatenate([np.zeros((len(P), 1)), np.cumsum(0.5 * (P[:, 1:] + P[:, :-1]) * np.diff(k), 1)], 1); dq = np.diff(q[:, j], axis=1); km = np.sqrt(k[j][1:] * k[j][:-1]); Or = 4.18e-5 / h ** 2
    E = h / 0.674 * np.sqrt(Om / a ** 3 + Or / a ** 4 + 1 - Om - Or); t = a ** 2 * T4(E, foot, n) * xi; c = w * fb * 1.5 * (h * 1e5 / MPC) ** 2 * Om * MPC / math.sqrt(2 * math.pi ** 2) / a ** 2 / A0[foot] * (1 if own else np.maximum(growth(Om, np.minimum(a, 1.0)), 1e-9))
    y = c * np.sqrt(dq.sum(1)); sup = lambda y: (1 + (t * WM(y))[:, None] / km[None] ** 2) ** -2 * dq
    for _ in range(steps): y = np.maximum(np.sqrt(y * c * np.sqrt(sup(y).sum(1))), 1e-40)      # floor: far back the range term leaves nothing
    return y if below is None else c * np.sqrt(sup(y)[:, km < below].sum(1))
