"""GLOBAL-076: is 'no work from a loop in mass and vacuum density' a condition on a0? python3 -B GLOBAL-076.py
Units G = c = 1. Horizon R = (8 pi rho/3)^(-1/2). Ordinary mass M on a small shell of radius b, whole law for its pull g(g_N, a0)."""
import numpy as np
from scipy.integrate import quad
b = .01; R = lambda rho: (8 * np.pi * rho / 3)**-.5
g = lambda N, a: (N + (N * N + 4 * a * N)**.5) / 2
def mu(M, rho, a0): return -quad(lambda l: g(M * np.exp(-2 * l), a0(rho)) * np.exp(l), np.log(b), np.log(R(rho)), epsabs=1e-14, epsrel=1e-10)[0]
def G1a(N, a): return quad(lambda t: 2 * t * t * t / (t * t * t * t + 4 * a * t * t)**.5, 0, N**.5, epsabs=1e-14, epsrel=1e-10)[0]  # d/da of Int_0^N g
def G1(N, a): return quad(lambda t: 2 * t * g(t * t, a), 0, N**.5, epsabs=1e-14, epsrel=1e-10)[0]
def X(M, rho, a0, full):
    h = 1e-5 * rho; da = (a0(rho + h) - a0(rho - h)) / (2 * h); r = R(rho); dR = -r / (2 * rho)
    edge = -r * r * G1(M / r / r, a0(rho)) * dR
    body = -da * quad(lambda l: np.exp(3 * l) * G1a(M * np.exp(-2 * l), a0(rho)), np.log(b), np.log(r), epsabs=1e-14, epsrel=1e-9)[0]
    return edge + (body if full else 0)
def loop(a0, full, M1=.001, M2=.003, r1=.05, r2=.12):
    u, wt = np.polynomial.legendre.leggauss(12); m = lambda p, q: ((q + p) / 2 + (q - p) / 2 * u, wt * (q - p) / 2)
    Ms, wM = m(M1, M2); rs, wr = m(r1, r2)
    A = sum(w * mu(M, r1, a0) for M, w in zip(Ms, wM)); B = sum(w * X(M2, r, a0, full) for r, w in zip(rs, wr))
    C = sum(w * mu(M, r2, a0) for M, w in zip(Ms, wM)); D = sum(w * X(M1, r, a0, full) for r, w in zip(rs, wr))
    return (A + B - C - D) / max(abs(A), abs(B), abs(C), abs(D))
print("Work round the loop / largest leg. 'all': work of stretching counts the horizon's step and the change of a0; 'edge': the horizon's step only")
for name, a0 in [(f"a0 = {k} c sqrt(G rho)", (lambda k: lambda r: k * r**.5)(k)) for k in (.1, .5, 1, 5)] + [("a0 = rho^2 (nonsense)", lambda r: r * r), ("a0 = constant", lambda r: .2)]:
    print(f"   {name:26s} all {loop(a0, True):10.1e}   edge {loop(a0, False):10.1e}")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
