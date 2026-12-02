#!/usr/bin/env python3
"""ARA3 family A -- the discrete variational identity for A-iii (criteria 66d7bdf9e0, section 3; field equation D3).

Claim: for E[phi] = sum_cells [ (D phi)^2 / 2 - Qhat(Y) / 2 ],  Y = (D (1-S) phi)^2 + (D S phi)^2,  Qhat' = nu(sqrt Y) - 1,
with S = (1 + ell^2 D^T D)^-1 (symmetric), the gradient is
    dE/dphi = D^T D phi - (1-S) D^T[(nu~-1) D(1-S)phi] - S D^T[(nu~-1) D S phi],
i.e. the Newtonian part stays whole and only the MOND excess is split -- the static field equation of A-iii.
Checked against central finite differences of E on a 1D periodic grid. TWIN T3: the environment term without its S
(D^T[(nu~-1) D S phi]) must FAIL the check. Usage: python3 ara3a_var.py [--twin T3]
"""
import sys
import numpy as np
from scipy.integrate import quad

TWIN = "--twin" in sys.argv
np.seterr(all="ignore")   # Accelerate BLAS raises spurious FP flags in matmul (as CW1 notes); finiteness asserted below
N, L, ell = 96, 10.0, 0.7
dx = L / N
rng = np.random.default_rng(7)
I = np.eye(N)
D = (np.roll(I, -1, 1) - I) / dx                      # forward difference, periodic
S = np.linalg.inv(I + ell ** 2 * D.T @ D)


def nu(y):
    s = np.sqrt(max(y, 1e-300))
    return 1.0 / (1.0 - np.exp(-s))


def Qhat(Y):
    return quad(lambda t: nu(np.sqrt(t)) - 1.0 if t > 0 else 0.0, 0, Y, limit=200)[0] if Y > 0 else 0.0


x = np.arange(N) * dx
phi = 0.8 * np.sin(2 * np.pi * x / L) + 0.3 * np.cos(6 * np.pi * x / L) + 0.05 * rng.standard_normal(N)


def E(p):
    gr, gs = D @ ((I - S) @ p), D @ (S @ p)
    Y = gr ** 2 + gs ** 2
    return 0.5 * np.sum((D @ p) ** 2) - 0.5 * sum(Qhat(y) for y in Y)


gr, gs = D @ ((I - S) @ phi), D @ (S @ phi)
W = np.array([nu(np.sqrt(Y)) - 1.0 for Y in gr ** 2 + gs ** 2])
claimed = D.T @ (D @ phi) - (I - S) @ (D.T @ (W * gr)) - (D.T @ (W * gs) if TWIN else S @ (D.T @ (W * gs)))
assert np.all(np.isfinite(claimed)) and np.all(np.isfinite(S))
h = 1e-5
fd = np.array([(E(phi + h * I[i]) - E(phi - h * I[i])) / (2 * h) for i in range(N)])
err = np.max(np.abs(fd - claimed)) / np.max(np.abs(fd))
ok = err < 1e-5
# Newton limit: with nu~ = 1 the excess vanishes and the equation is D^T D phi (exactly Poisson)
print(f"ARA3 A-iii variational identity{' [TWIN T3: S dropped from the environment term]' if TWIN else ''}: "
      f"max relative |finite-difference - claimed| = {err:.2e} -> {'PASS' if ok else 'FAIL'}")
sys.exit(0 if (ok and not TWIN) or (TWIN and not ok) else 1)
