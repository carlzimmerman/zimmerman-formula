"""COSMO-069: gain of long push waves, and what a refilled store does. python3 -B COSMO-069.py"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
D0, eps = .0741, .003
def E(D):
    if D <= D0: return 0.
    up = brentq(lambda e: max(D0, e / (1 + e)) + eps * e - D, 0, 1e6); return up
print("A. A layer of calm charge shifted by xi: gravity pushes it on by a0 D, the push pulls it back by a0 E(D), D = 4 pi G rho xi/a0")
for D in (.01, .05, .074, .0742, .1, .3, .6): print(f"   D = {D:6.4f}: net pull / (a0 D) = {(D-E(D))/D:9.4f}  ({'grows' if D > E(D) else 'held'})")
print("   time in 1/sqrt(4 pi G rho); growth from D = 1e-4, no expansion:")
r = solve_ivp(lambda t, u: [u[1], u[0] - E(u[0])], (0, 6), [1e-4, 1e-4], rtol=1e-10, atol=1e-14, t_eval=[1, 3, 5])
print("   measured rate", *(f"{v:.5f}" for v in np.diff(np.log(r.y[0])) / 2), "(formula 1; no wavelength and no a0 in it)")
print("\nB. Can this gain pay the loss? s^2 + 2 H s = 4 pi G rho = (3/2) Omega H^2, Omega <= 1")
s = -1 + 2.5**.5
t = solve_ivp(lambda t, u: [u[1], 1.5 * u[0] - 2 * u[1]], (0, 12), [1, 0], rtol=1e-10, t_eval=[8, 12])
print(f"   Omega = 1: s = {s:.4f} H (by integration {np.log(t.y[0][1]/t.y[0][0])/4:.4f}), energy gain 2 s = {2*s:.4f} H; needed 3 H")
print(f"   leaving out the drag of expansion: 2 s = {2*1.5**.5:.4f} H at Omega = 1; 3 H would need Omega = {2*1.5**2/3:.2f}; s = 3 H would need Omega = {2*9/3:.2f}")
print("\nC. A store kept constant from other matter (energy kept): d rho_d/dN = -3 rho_d - 3 rho_s")
for m in (.3 / .7, 1., 10.): print(f"   donor/store = {m:6.3f}: donor empty after {np.log(1+m)/3:.3f} e-folds; the sum thins as a^-3 all the time")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
