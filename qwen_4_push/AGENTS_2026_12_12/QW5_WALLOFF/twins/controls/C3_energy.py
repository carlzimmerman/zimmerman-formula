#!/usr/bin/env python3
"""QW5_WALLOFF / twins/controls/C3_energy.py

Control C3: D3's exact first integral.
A 1-D shell of mass m in the exact barrier
    r'' = F(r) = (G m/r^2)^2 / (a0 - G m/r^2),      V_eff = -G m/r + (G m/r_Q) artanh(r_Q/r)
is integrated with fixed-step RK4, 1e4 steps, through one exact turning point
(r_new < r_t -> r_new = r_t, v_new = 0). The relative drift of E = v^2/2 + V_eff must
be <= 1e-10.

    python3 -B twins/controls/C3_energy.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import math
import sys

G = 4.30091e-6          # kpc (km/s)^2 / Msun
A0 = 2888.8             # (km/s)^2 / kpc, canonical footing (a0 = 9.3603e-11 m/s^2)
M = 1.0e6               # Msun
RQ = math.sqrt(G * M / A0)


def V(r):
    x = min(RQ / r, 1.0 - 1e-16)
    return -G * M / r + (G * M / RQ) * math.atanh(x)


def F(r):
    y = G * M / r ** 2
    return y * y / (A0 - y)


RT = 1.5 * RQ
E0 = V(RT)
r = 3.0 * RQ
v = -math.sqrt(max(2.0 * (E0 - V(r)), 0.0))
DT = 1.0e-5
drift = 0.0
turns = 0


def accel(rr):
    return F(rr)


for _ in range(10000):
    k1r, k1v = v, accel(r)
    k2r, k2v = v + 0.5 * DT * k1v, accel(r + 0.5 * DT * k1r)
    k3r, k3v = v + 0.5 * DT * k2v, accel(r + 0.5 * DT * k2r)
    k4r, k4v = v + DT * k3v, accel(r + DT * k3r)
    rn = r + DT * (k1r + 2 * k2r + 2 * k3r + k4r) / 6.0
    vn = v + DT * (k1v + 2 * k2v + 2 * k3v + k4v) / 6.0
    if rn < RT:                       # the exact barrier projection (D3)
        rn, vn = RT, 0.0
        turns += 1
    elif v < 0.0 <= vn:               # the RK4 integration itself turns at r_t
        turns += 1
    r, v = rn, vn
    E = 0.5 * v * v + V(r)
    drift = max(drift, abs(E - E0) / abs(E0))

ok = drift <= 1e-10 and turns >= 1
print(f"[C3] steps 10000, turns {turns}, r_t/r_Q {RT / RQ:.6f}, "
      f"max rel |dE|/|E| = {drift:.3e} (threshold 1e-10)")
print(f"  {'PASS' if ok else 'FAIL'}")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)
