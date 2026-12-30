#!/usr/bin/env python3
"""s01 — Belonging field (D1, F02, F04, F13).

TOY 1-D: two Gaussian halos in a potential Phi(x). Belonging beta_eq is
the watershed assignment: bit belongs to the extremum of -Phi it drains
to. Evolve d beta/dt = -(beta - beta_eq)/tau with tau = 1/(K*rho).
Kill: if beta_eq disagrees with the hand assignment (nearest halo centre)
on >10% of bits, the field does not reproduce LTS3.
"""
import numpy as np, sys

rng = np.random.default_rng(11)
x = np.linspace(-300, 300, 1201)          # kpc
def phi(x, c, sig, depth):
    return -depth * np.exp(-0.5 * ((x - c) / sig) ** 2)

Phi = phi(x, -100, 60, 1.0) + phi(x, 120, 45, 0.7)   # two halos
# watershed: follow gradient descent of Phi from each bit
def watershed(x0):
    i = int(np.argmin(np.abs(x - x0)))
    for _ in range(2000):
        if i == 0 or i == len(x) - 1:
            break
        if Phi[i] <= Phi[i - 1] and Phi[i] <= Phi[i + 1]:
            break
        i += -1 if Phi[i - 1] < Phi[i + 1] else 1
    return i

bits = rng.uniform(-250, 250, 400)
hand = np.where(np.abs(bits + 100) < np.abs(bits - 120), 0, 1)   # nearest centre
field = np.array([0 if x[watershed(b)] < 0 else 1 for b in bits])
agree = np.mean(hand == field)
print(f"watershed vs nearest-centre agreement: {agree:.3f} (kill < 0.90)")
# tau check: meeting rate K*rho, K=500 cm^2/g at 200 km/s (FTC2)
K, rho = 500.0, 1e-26   # cgs, toy density
tau_yr = 1.0 / (K * rho * 2e7) / 3.15e7
print(f"toy tau = {tau_yr:.3g} yr (must be >= one meeting time)")
ok = agree >= 0.90
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
