"""BLW2 shared pieces: the window law, the threshold member T(D), cosmology. Footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp, cumulative_simpson
MUT = "MUTATE" in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__))
G, MS, C, MPC = 6.6743e-11, 1.98892e30, 2.99792458e8, 3.0856775814913673e22
Om, Ob, h, Or = 0.315, 0.0493, 0.674, 9.2e-5; OL = 1 - Om - Or; fb = Ob / Om; H0 = h * 1e5 / MPC
RHOB = Ob * 3 * H0 ** 2 / (8 * math.pi * G)                      # mean baryon density today
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
E2 = lambda a: Or / a ** 4 + Om / a ** 3 + OL
DTA = 9 * math.pi ** 2 / 16
def Dof(D, a): return E2(a) * a ** 3 / Ob if D == "crit" else D    # "crit": ordinary matter in the ball above the critical density
def Hx(u):
    """H - 1, extra slope factor (0 above u = 1e6, where it is below 1e-15). MUTATE: deep constant 3/4 -> 1/2"""
    u = np.maximum(np.asarray(u, float), 1e-30); q = np.sqrt(u + 16); s = np.sqrt(u)
    x = np.where(u > 1e6, 0.0, -.5 + q / (2 * s) - 4 / (s * q) - 16 / (s * q ** 3)); return x * (2 / 3 if MUT else 1)
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / y)
_lu = np.linspace(math.log(1e-14), math.log(1e10), 20001); _u = np.exp(_lu); _uH = _u * Hx(_u); _c = np.gradient(_uH, _u); CX = lambda u: np.interp(np.log(u), _lu, _c)   # d(u(H-1))/du
def frac(M, d, D, a, a0, mean=False):
    """extra pull at distance d (Mpc) from a lone point mass M (Msun) over the full law's extra pull, exact closed form (integrate twice by parts)"""
    m = M * MS; n = max(Dof(D, a) - (1 if mean else 0), 1e-9); sD = (3 * m * a ** 3 / (4 * math.pi * RHOB * n)) ** (2 / 3); s0 = (d * MPC) ** 2 / 4
    if sD <= s0: return 0.0
    gx = lambda s: (nu(G * m / (a0 * s) / 4) - 1) / (4 * s); e = 1e-5; gp = (gx(sD * (1 + e)) - gx(sD * (1 - e))) / (2 * e * sD)
    return float(1 - (gx(sD) - (sD - s0) * gp) / gx(s0))
