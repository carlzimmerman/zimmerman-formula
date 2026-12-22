"""PKW2 shared pieces: cosmology and units (BLW2's), e(u) of the peaked law as a table. Footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import BSpline
MUT = "MUTATE" in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "quick_look"))
import peak as PK
G, MS, C, MPC = 6.6743e-11, 1.98892e30, 2.99792458e8, 3.0856775814913673e22
Om, Ob, h, Or = 0.315, 0.0493, 0.674, 9.2e-5; OL = 1 - Om - Or; fb = Ob / Om; H0 = h * 1e5 / MPC
RHOB = Ob * 3 * H0 ** 2 / (8 * math.pi * G); FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
E2 = lambda a: Or / a ** 4 + Om / a ** 3 + OL
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / y)
class Tab:
    """e(u) = exp(-L/2) S(L), L = ln u; solved from one point mass by quick_look/peak.py. Below u = 1e-6 S is held (deep law), above 1e3 e = const/u"""
    L0, DL, NT = math.log(1e-6), .002, 14000
    def __init__(s, m):
        f = os.path.join(HERE, "e_table.npz"); s.m = m; Z = dict(np.load(f)) if os.path.exists(f) else {}
        if str(m) not in Z: Z[str(m)] = PK.solve(m, False); np.savez(f, **Z)
        X = Z[str(m)]; L = s.L0 + s.DL * np.arange(s.NT); B = BSpline(PK.T, X, 3); s.S = B(L); s.S1 = B.derivative()(L); s.L = L; j = np.searchsorted(L, math.log(1e3)); s.S[j:] = s.S[j] * np.exp(-(L[j:] - L[j]) / 2); s.S1[j:] = -s.S[j:] / 2
        ly = L / 2 + np.log(1.5 * s.S + s.S1); i = int(np.argmax(ly)); s.upk = math.exp(L[i]); s.mono = bool(np.all(np.diff(ly[:i]) > 0))      # y = u(2e+e') rises up to u = upk, then falls slowly to its end value
        s.ymax = float(ly[i]) - 1e-9; s.Y0 = float(ly[0]); s.NY = 6000; s.DY = (float(ly[i]) - s.Y0) / (s.NY - 1); s.inv = np.interp(s.Y0 + s.DY * np.arange(s.NY), ly[:i + 1], L[:i + 1])
    def e(s, u):
        """e and de/dln u"""
        L = np.log(np.maximum(u, 1e-300)); S = np.interp(L, s.L, s.S); S1 = np.where(L < s.L0, 0, np.interp(L, s.L, s.S1)); E = np.exp(-L / 2) * (2 / 3 if MUT else 1); return E * S, E * (S1 - S / 2)
