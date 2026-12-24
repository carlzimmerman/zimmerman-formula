"""GLOBAL-067: outward force left by removing absolute size. Units G = H_L = c = 1. python3 -B GLOBAL-067.py"""
import numpy as np
from scipy.integrate import quad
K = (8 * np.pi / 3)**.5
print("A. a0 = (9/4) j^2 H^2 R, with I = j M R^2 and M = (4 pi/3) R^3 2 rho_DE = H^2 R^3/G")
print("   by profile, R = c/H_L, rho ~ r^-n: (n = 0 is the row)")
for n in (0, 1, 1.5, 2, 2.5):
    j = quad(lambda r: r**(4 - n), 0, 1)[0] / quad(lambda r: r**(2 - n), 0, 1)[0]; a = 2.25 * j * j
    v = quad(lambda r: (a * r**(3 - n))**.5 * (3 - n) * r**(2 - n), 0, 1)[0]
    print(f"   n = {n:3.1f}: j = {j:.4f}, a0 = {a:.4f} c H_L, kappa = {a*K:.3f}; check: H^2 I = {j:.4f}, deep virial by integral {v:.4f}; Newton pull at edge / a0 = {1/a:.2f}")
print(f"   thin shell: j = 1, a0 = 2.25 c H_L, kappa = {2.25*K:.3f}")
print("   by radius (uniform):", ", ".join(f"R = {R} c/H: kappa = {.81*R*K:.3f}" for R in (.25, .5, 1, 2, 3)))
print("\nB. The same balance with the whole law g_N = g^2/(a0 + g): virial / (H^2 I), must be 1")
for n in (0, 1, 2):
    j = (3 - n) / (5 - n); out = []
    for a in (0, .01, .1, .81, 5.):
        def g(r): N = r**(1 - n); return (N + (N * N + 4 * a * N)**.5) / 2
        out.append(quad(lambda r: g(r) * r * (3 - n) * r**(2 - n), 0, 1)[0] / j)
    print(f"   n = {n}: a0 = 0, .01, .1, .81, 5 c H_L:", *(f"{v:.4f}" for v in out))
print("   A ball that is uniform or denser inside: 1 only for uniform with a0 = 0. A hollow one has a solution, which moves with its shape:")
from scipy.optimize import brentq
def full(n, a):
    if n is None: return quad(lambda m: (m + (m * m + 4 * a * m)**.5) / 2, 0, 1)[0]
    def g(r): N = r**(1 - n); return (N + (N * N + 4 * a * N)**.5) / 2
    return quad(lambda r: g(r) * r * (3 - n) * r**(2 - n), 0, 1)[0] * (5 - n) / (3 - n)
for n in (-.1, -1, -3, None):
    a = brentq(lambda a: full(n, a) - 1, 1e-9, 10); print(f"   {'thin shell' if n is None else 'rho ~ r^' + str(-n):10s}: a0 = {a:.4f} c H_L, kappa = {a*K:.3f}")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
