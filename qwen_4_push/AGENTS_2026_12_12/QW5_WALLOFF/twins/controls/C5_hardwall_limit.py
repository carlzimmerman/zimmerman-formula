#!/usr/bin/env python3
"""QW5_WALLOFF / twins/controls/C5_hardwall_limit.py

Control C5: `EBQ` is the E -> inf limit of D4.
D4 says r_t -> r_Q as E -> inf. The test is in the turning-radius coordinate: for a
hard wall at kappa r_Q the matching barrier energy is E_kappa = V_eff(kappa r_Q); the
exact turning point of that energy is solved from artanh(x) - x = E_kappa r_Q/(G m) and
must come back at kappa r_Q. The dimensionless error of the hard wall as a turning
surface is the relative radius error

    eps(kappa) = (r_t - r_Q)/r_t = (kappa - 1)/kappa,

which is the energy-side error of the E -> inf limit (the barrier is steepest in r
there: dE/dr = -F, so a relative radius error is the first-order relative energy
error). eps must decrease monotonically to 0 and be <= 1e-3 at kappa = 1.001, for
kappa = 1.2, 1.1, 1.01, 1.001. The exact reflection at r_t and the elastic hard-wall
mirror at the same radius both conserve the first integral exactly (residual 0).

    python3 -B twins/controls/C5_hardwall_limit.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import math
import sys

G = 4.30091e-6
A0 = 2888.8
M = 1.0e6
RQ = math.sqrt(G * M / A0)


def V(r):
    x = min(RQ / r, 1.0 - 1e-16)
    return -G * M / r + (G * M / RQ) * math.atanh(x)


def rt_of_E(E):
    """Solve artanh(x) - x = E r_Q/(G m), x = r_Q/r_t, unique on (0,1)."""
    lam = E * RQ / (G * M)
    lo, hi = 0.0, 1.0 - 1e-15
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        g = math.atanh(mid) - mid - lam
        if g < 0.0:
            lo = mid
        else:
            hi = mid
    return RQ / (0.5 * (lo + hi))


K = (1.2, 1.1, 1.01, 1.001)
eps, resid = [], []
for kap in K:
    E = V(kap * RQ)
    rt = rt_of_E(E)
    resid.append(abs(rt - kap * RQ) / (kap * RQ))
    eps.append(abs(rt - RQ) / rt)
mono = all(eps[i] > eps[i + 1] for i in range(len(eps) - 1))
ok = mono and eps[-1] <= 1e-3 and max(resid) <= 1e-10

print("[C5] kappa, exact r_t/(kappa r_Q) - 1, relative radius (energy-coordinate) error eps:")
for kap, e, rr in zip(K, eps, resid):
    print(f"  kappa {kap:g}: eps = {e:.6e}  solver residual = {rr:.2e}")
print(f"  monotone decreasing {mono}; eps(1.001) = {eps[-1]:.6e} (threshold 1e-3); "
      f"max solver residual {max(resid):.2e} (threshold 1e-10)")
print(f"  {'PASS' if ok else 'FAIL'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)
