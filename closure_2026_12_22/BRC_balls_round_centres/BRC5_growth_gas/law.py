"""BRC5 shared pieces: cosmology and units (PKW2's), H and H2 solved for a lone point mass with the centre factor's own push counted. Footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np, ctypes, subprocess, tempfile
from scipy.integrate import solve_ivp
from scipy.optimize import nnls
np.seterr(divide="ignore", over="ignore", invalid="ignore")      # the Accelerate library raises false flags in matmul
MUT = "MUTATE" in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__)); SC = 2 / 3 if MUT else 1.
G, MS, C, MPC = 6.6743e-11, 1.98892e30, 2.99792458e8, 3.0856775814913673e22
Om, Ob, h, Or = 0.315, 0.0493, 0.674, 9.2e-5; OL = 1 - Om - Or; fb = Ob / Om; H0 = h * 1e5 / MPC
RHOB = Ob * 3 * H0 ** 2 / (8 * math.pi * G); RHOM = RHOB / fb; FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; SIG0 = .05; X1, X2 = 100., 1.
E2 = lambda a: Or / a ** 4 + Om / a ** 3 + OL
law = lambda b, a0=1.: b / 2 + np.sqrt(b * b / 4 + a0 * b)
def lib(name):
    so = os.path.join(tempfile.gettempdir(), f"brc5_{name}.so"); src = os.path.join(HERE, name + ".c")
    if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): t = so + str(os.getpid()); subprocess.check_call(["cc", "-O3", "-ffast-math", "-shared", "-fPIC", "-o", t, src, "-lm"]); os.replace(t, so)
    return ctypes.CDLL(so)
fp = lambda a: a.ctypes.data_as(ctypes.POINTER(ctypes.c_float)); dp = lambda a: a.ctypes.data_as(ctypes.POINTER(ctypes.c_double)); I6, F_, D_ = ctypes.c_int64, ctypes.c_float, ctypes.c_double
# tables on L = ln y, y = G m / (r^2 a0), a0 = G = 1
L0, DL, NT = math.log(1e-13), .05, 876
LY = L0 + DL * np.arange(NT); Y = np.exp(LY)
def _push():
    """matrix P: push of the centre factor on a test mass at r_i from the bracket e_j (lone point mass, D = 1). W = Int e dy / y; pull = Int dr W (x/s) exp(-t/2)(1 - t/2), t = x^2/s, s = r^2/3"""
    r = Y ** -.5; dr = r * DL / 2; s = r * r / 3; T = r[:, None] ** 2 / s[None, :]; K = dr[None, :] * (r[:, None] / s[None, :]) * np.exp(-T / 2) * (1 - T / 2) / Y[None, :]
    J = np.tril(np.full((NT, NT), 1.)) * (Y * DL)[None, :]; J[np.arange(NT), np.arange(NT)] *= .5; J[1:, 0] *= .5; J[:, 0] += Y[0] * 2 / 3      # I_j = Int_0^y_j e dy
    return K @ J
_P = _push(); _memo = {}
class Law:
    """kind 1: H of the galaxy law on ordinary matter; kind 2: bracket e2 = [H2 - y]_+ of the far law at sigma"""
    def __init__(s, kind, sig=SIG0):
        s.kind, s.sig = kind, sig; t = law(Y) - Y if kind == 1 else np.maximum(law(sig * Y) - Y, 0); s.target = t
        if kind == 1:
            e = t.copy()
            for k in range(400): n = t - _P @ e; d = np.abs(n - e)[60:-60] / t[60:-60]; e = .5 * e + .5 * n
            e[:60] = t[:60] * e[60] / t[60]; e[-60:] = t[-60:] * e[-61] / t[-61]; e = np.maximum.accumulate(e); s.miss = float(np.max(np.abs(e + _P @ e - t)[190:600] / t[190:600]))
        else:
            yc = sig / (1 - sig); w = 1 / (t + Y); on = Y < 3 * yc; A = (np.eye(NT) + _P) * w[:, None]; e = np.zeros(NT); e[on] = nnls(A[:, on], t * w, maxiter=100000)[0]; k0 = 40; e[:k0] = t[:k0] * e[k0] / t[k0]
            q = e + _P @ e; b = slice(k0 + 20, int(np.searchsorted(Y, 1e3 * yc))); m = np.abs(q - t)[b] * w[b]; s.miss = float(m.max()); s.missy = float(Y[b][m.argmax()] / yc)
        s.e = e * SC; s.I = np.concatenate([[0], np.cumsum((s.e[1:] * Y[1:] + s.e[:-1] * Y[:-1]) / 2 * DL)]) + s.e[0] * Y[0] * 2 / 3
        if kind == 1:                                                              # inverse of H: ln y as a function of ln H, uniform
            le = np.log(s.e); j = int(np.argmax(le >= le[-1] - 1e-12)); s.LE0 = float(le[0]); s.NE = 1500; s.DE = (float(le[j]) - s.LE0) / (s.NE - 1); s.inv = np.interp(s.LE0 + s.DE * np.arange(s.NE), le[:j + 1], LY[:j + 1]); s.emax = float(s.e[-1])
    def at(s, y):
        """(bracket, its integral) at y > 0; deep law below the table"""
        L = np.log(np.maximum(y, 1e-300)); lo = L < L0; e = np.where(lo, s.e[0] * np.exp((L - L0) / 2), np.interp(L, LY, s.e)); I = np.where(lo, s.I[0] * np.exp(1.5 * (L - L0)), np.interp(L, LY, s.I)); return e, I
def LAW(kind, sig=SIG0):
    if (kind, sig) not in _memo: _memo[kind, sig] = Law(kind, sig)
    return _memo[kind, sig]
def plin():
    kv = np.geomspace(1e-4, 3e2, 4000); q = kv / (Om * h * h); T = np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** -.25; P = kv ** .965 * T * T; x = kv * 8 / h
    P *= .81 ** 2 / (np.sum(P * (3 * (np.sin(x) - x * np.cos(x)) / x ** 3) ** 2 * kv ** 3) / (2 * math.pi ** 2) * math.log(kv[1] / kv[0])); return kv, P
def growthD(a):
    r = lambda x, y: [y[1], 1.5 * Om * math.exp(-3 * x) / (E2(math.exp(x))) * y[0] - (2 - (4 * Or * math.exp(-4 * x) + 3 * Om * math.exp(-3 * x)) / (2 * E2(math.exp(x)))) * y[1]]
    s = solve_ivp(r, (-7, 0), [1, 1], t_eval=[math.log(a), 0], rtol=1e-8).y; return s[0, 0] / s[0, 1], s[1, 0] / s[0, 0]
if __name__ == "__main__":
    O = []; P = lambda s="": (print(s, flush=True), O.append(s)); P("BRC5 lone point mass: pull of the solved law over its target. y = Newton's pull / a0" + (" MUTATE" if MUT else ""))
    q = LAW(1); P(f"T1: worst miss {q.miss:.1e} of the law's extra for y 1e-9 to 1; H over the law's extra at y 1e-6, 1e-4, 1e-2, 1: " + ", ".join(f"{np.interp(math.log(v), LY, q.e / q.target):.3f}" for v in (1e-6, 1e-4, 1e-2, 1)))
    for sg in (.02, .03, .05, .08): q = LAW(2, sg); yc = sg / (1 - sg); t = q.e + _P @ q.e; P(f"T2 sigma {sg}: off above y {yc:.4f}; worst miss {q.miss:.1e} of the whole pull, at y/yc {q.missy:.2f}; bracket over target at y/yc 1e-4, 1e-2, 0.1, 0.5, 0.9: " + ", ".join(f"{np.interp(math.log(v*yc), LY, q.e / np.maximum(q.target, 1e-30)):.3f}" for v in (1e-4, 1e-2, .1, .5, .9)) + "; extra pull left over / Newton at y/yc 1, 2, 5, 20: " + ", ".join(f"{np.interp(math.log(v*yc), LY, t / Y):+.4f}" for v in (1, 2, 5, 20)))
    open(os.path.join(HERE, f"law{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(O) + "\n")
