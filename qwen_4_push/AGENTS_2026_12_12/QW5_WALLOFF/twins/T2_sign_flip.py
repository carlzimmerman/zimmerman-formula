#!/usr/bin/env python3
"""QW5_WALLOFF / twins/T2_sign_flip.py

TWIN T2 (must FAIL on content). Claim defended: "the cap's self-force is attractive:
-y - U(y)".

The exact first integral of the true law sector is E = v^2/2 + V_eff(r) with
V_eff = -Gm/r + (Gm/r_Q) artanh(r_Q/r) > 0 on the admissible branch and force
F = -y + U(y) = y^2/(a0 - y) > 0 (outward). The sign-flipped force -y - U(y) is
attractive and does work against V_eff: along a 1-D RK4 integration E drifts by
|dE|/|E| > 1e-3. Exit 1 while the claim fails (as required of a twin).

    python3 -B twins/T2_sign_flip.py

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


def F_bad(r):
    y = G * M / r ** 2
    return -y - A0 * y / (A0 - abs(y))     # the twin's attractive sign flip


RT = 1.5 * RQ
E0 = V(RT)
r, v, DT = 3.0 * RQ, 0.0, 2.0e-7
v = -math.sqrt(max(2.0 * (E0 - V(r)), 0.0))
drift = 0.0
for _ in range(10000):
    k1r, k1v = v, F_bad(r)
    k2r, k2v = v + 0.5 * DT * k1v, F_bad(r + 0.5 * DT * k1r)
    k3r, k3v = v + 0.5 * DT * k2v, F_bad(r + 0.5 * DT * k2r)
    k4r, k4v = v + DT * k3v, F_bad(r + DT * k3r)
    r += DT * (k1r + 2 * k2r + 2 * k3r + k4r) / 6.0
    v += DT * (k1v + 2 * k2v + 2 * k3v + k4v) / 6.0
    if r <= RQ:
        break
    E = 0.5 * v * v + V(r)
    drift = max(drift, abs(E - E0) / abs(E0))

claim_holds = drift <= 1e-3
print(f"[T2] sign-flipped force -y - U(y): max relative |dE|/|E| over the integration = {drift:.3e}")
print(f"[T2] D2 sign: V_eff > 0 (V(2 r_Q) = {V(2 * RQ):.6f}); true force -y + U(y) = "
      f"{G * M / (2 * RQ) ** 2 * 0 + (G * M / (2 * RQ) ** 2) ** 2 / (A0 - G * M / (2 * RQ) ** 2):.6e} > 0")
print(f"[T2] twin claim holds = {bool(claim_holds)}  (expected False; threshold 1e-3)")
print("  TWIN FAILS AS REQUIRED" if not claim_holds else "  TWIN PASSES — CRITERIA WRONG")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never")
print("pooled; adopts nothing; changes no gate word.")
sys.exit(0 if claim_holds else 1)
