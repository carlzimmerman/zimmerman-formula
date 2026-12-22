"""LGF1: masses, laws, solvers. Equations: FROZEN_CRITERIA.md section 3. The C core is compiled into $LGF1_SCRATCH."""
import os, sys, math, ctypes, subprocess, numpy as np; sys.dont_write_bytecode = True
from scipy.optimize import brentq; from scipy.integrate import quad
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.environ["LGF1_SCRATCH"]; so = SC + "/lgf1_core.so"
if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(HERE + "/lgf1_core.c"): t = f"{so}.{os.getpid()}"; subprocess.check_call(["cc", "-O2", "-shared", "-fPIC", "-o", t, HERE + "/lgf1_core.c", "-lm"]); os.replace(t, so)
_a = ctypes.CDLL(so).age; _a.restype = ctypes.c_double; _a.argtypes = [ctypes.c_double] * 11
G = 4.30091727e-6; KPC = 3.0856775814913673e19; GYR = 3.15576e16 / (KPC / 1e3); H0 = 0.0674; OM = 0.3153; OL = 1 - OM; T0 = 13.80 * GYR; A0 = {f: a * KPC / 1e6 for f, a in (("canonical", 9.3603e-11), ("alt", 1.1312e-10))}; FT = ("canonical", "alt")
MU = (0, 0.25, 0.5, 0.76, 0.95, 1.5, 2, 2.5, 3.5, 6.3, 10); MCEN = 5.845e12; SIGN = -1.0 if os.environ.get("LGF1_MUTATE") else 1.0
back = lambda z: quad(lambda x: 1 / ((1 + x) * H0 * math.sqrt(OM * (1 + x) ** 3 + OL)), 0, z)[0]                      # look-back time
HIST = dict(always=1e6, late=back(0.5), z025=back(0.25), z1=back(1), z2=back(2))
def m6(b, foot): R = 52.7 * (b / 1e10) ** (1 / 3); n = G * b / R ** 2; return (n / 2 + math.sqrt(n * n / 4 + n * A0[foot])) * R * R / G / b - 1   # held charge of rule 6's halo over b
OPT = dict(rtol=1e-9, hfac=1.0)
def age(d, v, vt, M, K, mu, tl, lam=1.0, L=True): return _a(d, v, vt, lam * G * M, SIGN * K, mu / 1e3, OL * H0 ** 2 if L else 0.0, tl, 60 * GYR, OPT["rtol"], OPT["hfac"])
def speed(d, vt, M, K, mu, tl):
    """radial speed today, or nan if no orbit with its first closest approach at time 0 passes d with this sideways speed. A jump of the age at v = 0 (closest approach today) is not a root."""
    f = lambda v: age(d, v, vt, M, K, mu, tl) - T0; V = np.concatenate([np.linspace(-900, -20, 45), np.linspace(-15, 15, 13), np.linspace(20, 500, 49)]) + 1e-3; F = np.array([f(v) for v in V]); out = []
    for i in np.where(F[:-1] * F[1:] < 0)[0]:
        v = brentq(f, V[i], V[i + 1], xtol=1e-7)
        if abs(f(v)) < 1e-3 * T0: out.append(v)
    return min(out) if out else float("nan")
def lam(d, v, vt, M, K, mu, tl): f = lambda x: age(d, v, vt, M, K, mu, tl, 10 ** x) - T0; return 10 ** brentq(f, -1.5, 3, xtol=1e-10)
def edge(M, Kg, mu, tl): return brentq(lambda R: age(R, 0.0, 0.0, M, Kg, mu, tl) - T0, 30.0, 6000.0, xtol=1e-6)          # still distance; Kg = (Q/M) m_g/(1+m_g)
