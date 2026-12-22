"""SDA1 shared: three curves mu(x), x = |g|/a0, for AQUAL. Each gives mu, L = dln mu/dln x and the energy e(x) = Int_0^x t mu(t) dt. Also W(y) = nu(y) - 1 for the QUMOND form, y = |g_N|/a0."""
import os, sys, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.interpolate import CubicSpline
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10, "usual": 1.2e-10}          # "usual" is reported only, never pooled
class Simple:
    name = "simple"
    def mu(s, x): return x / (1 + x)
    def L(s, x): return 1 / (1 + x)
    def e(s, x): return np.where(x < 1e-3, x ** 3 / 3 - x ** 4 / 4 + x ** 5 / 5, x * x / 2 - x + np.log1p(x))
    def W(s, y): return np.sqrt(0.25 + 1 / y) - 0.5
class Standard:
    name = "standard"
    def mu(s, x): return x / np.sqrt(1 + x * x)
    def L(s, x): return 1 / (1 + x * x)
    def e(s, x): return np.where(x < 1e-2, x ** 3 / 3 - x ** 5 / 10 + 3 * x ** 7 / 56, 0.5 * (x * np.sqrt(1 + x * x) - np.arcsinh(x)))
    def W(s, y): return np.sqrt(0.5 + np.sqrt(0.25 + 1 / (y * y))) - 1
class Rar:
    """g = g_N/(1 - exp(-sqrt(g_N/a0))): with s = sqrt(y), x = s^2/(1 - exp(-s)), mu = 1 - exp(-s)"""
    name = "rar"
    def __init__(s):
        t = np.linspace(0, 60, 60001); h = t[1]; f = lambda u: np.where(u < 1e-6, u * u, u ** 3 / np.expm1(np.maximum(u, 1e-300))); a = 0.5 * h * (1 - math.sqrt(0.6)); m = 0.5 * h; b = 0.5 * h * (1 + math.sqrt(0.6))
        I = h * (5 * f(t[:-1] + a) + 8 * f(t[:-1] + m) + 5 * f(t[:-1] + b)) / 18; s.J = CubicSpline(t, np.concatenate([[0], np.cumsum(I)]))
    def s_(s, x):
        x = np.asarray(x, float); q = np.where(x < 1, x * (1 - x / 2 + x * x / 3), np.sqrt(np.maximum(x, 1e-300)))
        for _ in range(30):
            E = -np.expm1(-q); E = np.where(q > 0, E, 1); f = q * q / E - x; d = 2 * q / E - q * q * np.exp(-q) / E ** 2; st = f / np.where(d == 0, 1, d); q = np.maximum(q - st, q / 4)
            if np.all(np.abs(st) <= 1e-14 * (np.abs(q) + 1e-300)): break
        return q
    def mu(s, x): return -np.expm1(-s.s_(x))
    def L(s, x): q = s.s_(x); k = 0.5 * q / np.expm1(np.maximum(q, 1e-300)); return k / (1 - k)
    def e(s, x): q = s.s_(x); return np.where(q < 1e-3, x ** 3 / 3 * (1 - 0.75 * x), x * q * q - q ** 4 / 2 - 2 * s.J(q))
    def W(s, y): return 1 / np.expm1(np.sqrt(y))
LAW = {"simple": Simple(), "standard": Standard(), "rar": Rar()}
if __name__ == "__main__":
    bad = 0; from scipy.integrate import quad
    for n, l in LAW.items():
        for x in (0.003, 0.05, 0.7, 3.0, 25.0):
            m = float(l.mu(np.array(x))); num = quad(lambda t: t * float(l.mu(np.array(t))), 0, x, epsrel=1e-11)[0]; h = 1e-5; Ln = (math.log(float(l.mu(np.array(x * (1 + h))))) - math.log(float(l.mu(np.array(x * (1 - h)))))) / (math.log1p(h) - math.log1p(-h)); y = x * m; back = y * (1 + float(l.W(np.array(y))))
            ok = abs(float(l.e(np.array(x))) / num - 1) < 1e-6 and abs(float(l.L(np.array(x))) - Ln) < 1e-6 and abs(back / x - 1) < 1e-9; bad += not ok; print("PASS" if ok else "FAIL", n, x, f"mu {m:.6f}, energy {float(l.e(np.array(x))):.8g} against {num:.8g}, L {float(l.L(np.array(x))):.6f} against {Ln:.6f}, nu(y) y / x {back/x:.10f}")
    print("ALL PASS" if not bad else f"{bad} FAIL"); sys.exit(bad > 0)
