#!/usr/bin/env python3
"""QW6_BOLTZ3_RECONCILE correction module (development copy).

THE ONE-LINE EQUATION DIFF (as measured by QW5_TC_SWITCH section 4, reproduced here):

  tight coupling :  dTheta_0 = -theta/3 + Phi'        theta' = k^2 Theta_0            + k^2 Psi
  full hierarchy :  dTheta_0 = -theta   - Psi'        theta' = k^2(Theta_0-2Theta_2)/3 + k^2 Psi
  (theta = k Theta_1 in both, as the engine stores it)

PROVENANCE OF THE 3: the Legendre expansion Theta(k,mu) = sum_l (-i)^l (2l+1) Theta_l P_l(mu)
relates the dipole coefficient to the fluid velocity by v_gamma = 3 Theta_1, i.e.
theta_gamma = 3 k Theta_1.  The tight-coupling pair is the fluid conservation system
(continuity delta' = -(4/3)theta + 4Phi', Euler theta' = k^2 delta/4 + k^2 Psi) written for the
PHYSICAL velocity but stored in the slot the full hierarchy reads as the Legendre coefficient
Theta_1.  One slot, two variables, ratio exactly 3.

THE REPAIR: both phases in one normalisation -- the exact Legendre moments (the normalisation the
published full hierarchy already uses for k(Theta_0-2Theta_2)/3), with theta = 3 k Theta_1:
  l = 0 :  Theta_0' = -k Theta_1 + Phi'
  l = 1 :  Theta_1' = k(Theta_0-2Theta_2)/3 + k Psi/3 - Gamma (Theta_1 - v_b/3)
  baryon:  theta_b' = -H theta_b + c_b^2 k^2 delta_b + k^2 Psi + (Gamma/R)(3 k Theta_1 - theta_b)
The E sector is left exactly as published (it does not feed the temperature sector).
`repair="all"` additionally gives the collisionless neutrino l=0/l=1 the same metric couplings
(the published code carries none); `repair="photon"` leaves the neutrinos as published.
The record's published equations are NOT edited.  kappa = 1/2 FITTED; no a0 enters.
"""
import numpy as np

import qw5_tc_rhs_core as RHS


def dslip_of(dPhi, k, s, dTh, dNu, om, H):
    """slip' -> Psi' = Phi' - slip'  (the published algebra)."""
    w_tot = (om["gamma"] + om["nu"]) / 3.0
    Hp = -1.5 * H ** 2 * (1.0 + w_tot)
    q = om["gamma"] * s["Th"][:, 2] + om["nu"] * s["Nu"][:, 2]
    dq = (3.0 * H * om["gamma"] * (w_tot - 1.0 / 3.0)) * s["Th"][:, 2] + om["gamma"] * dTh[:, 2] \
        + (3.0 * H * om["nu"] * (w_tot - 1.0 / 3.0)) * s["Nu"][:, 2] + om["nu"] * dNu[:, 2]
    return 3.0 / k ** 2 * (2.0 * H * Hp * q + H ** 2 * dq)


def rhs_full(eta, k, y, cos, L, Lnu, repair="all", mutate="none"):
    Nk = y.shape[0]
    s, H, om, slip, Psi, dPhi, Phi = RHS.potentials(y, k, cos, L, Lnu, eta)
    Th, El, Nu = s["Th"], s["El"], s["Nu"]
    tp = cos.tauprime(eta)
    Pi = Th[:, 2] + El[:, 2]
    dTh = RHS._streaming(Th, k, L, Nk)
    dNu = RHS._streaming(Nu, k, Lnu, Nk)
    dEl = RHS._streaming(El, k, L, Nk)
    R = 3.0 * om["b"] / (4.0 * om["gamma"])
    # l = 1 (repaired normalisation)
    if mutate == "sign":                     # M1: the gravitational driving term flipped
        dTh[:, 1] += -k * Psi / 3.0 - tp * (Th[:, 1] - s["thb"] / (3.0 * k))
    elif mutate == "t3":                       # twin T3: the published full-hierarchy terms
        dTh[:, 1] += k * Psi - tp * (Th[:, 1] - s["thb"] / k)
    else:
        dTh[:, 1] += k * Psi / 3.0 - tp * (Th[:, 1] - s["thb"] / (3.0 * k))
    dTh[:, 2] += -tp * Th[:, 2] + tp * Pi / 10.0
    if L >= 3:
        dTh[:, 3:] += -tp * Th[:, 3:]
    # E sector: published, unchanged
    dEl[:, 0] += tp * np.sqrt(6.0) * Pi
    dEl[:, 1] += k * Psi
    dEl[:, 2] += -tp * El[:, 2] + tp * Pi / 10.0
    if L >= 3:
        dEl[:, 3:] += -tp * El[:, 3:]
    # Psi' (after the quadrupole derivatives are complete)
    dPsi = dPhi - dslip_of(dPhi, k, s, dTh, dNu, om, H)
    # l = 0 (repaired)
    dTh[:, 0] += (-dPsi if mutate == "t3" else (-dPhi if mutate == "sign" else dPhi))
    if repair == "all":
        dNu[:, 0] += dPhi
        dNu[:, 1] += k * Psi / 3.0
    ddc = -s["thc"] + 3.0 * dPhi
    dthc = -H * s["thc"] + k ** 2 * Psi
    ddb = -s["thb"] + 3.0 * dPhi
    drag = k * Th[:, 1] if mutate == "t3" else 3.0 * k * Th[:, 1]
    dthb = (-H * s["thb"] + cos.cb2(eta) * k ** 2 * s["db"] + k ** 2 * Psi
            + (tp / R) * (drag - s["thb"]))
    return dTh, dNu, dEl, ddc, dthc, ddb, dthb, dPhi, dPsi


def rhs_tc(eta, k, y, cos, L, Lnu, repair="all", mutate="none"):
    Nk = y.shape[0]
    s, H, om, slip, Psi, dPhi, Phi = RHS.potentials(y, k, cos, L, Lnu, eta)
    Th, Nu, El = s["Th"], s["Nu"], s["El"]
    k2 = k ** 2
    tp = max(cos.tauprime(eta), 1e-12)
    theta_b = s["thb"]
    R = 3.0 * om["b"] / (4.0 * om["gamma"])
    Th2 = 2.0 * k * Th[:, 1] / (5.0 * tp)
    Pi = 10.0 * Th2 / 9.0
    cb2 = cos.cb2(eta)
    dNu = RHS._streaming(Nu, k, Lnu, Nk)
    dTh = np.zeros_like(Th)
    dEl = np.zeros_like(El)
    dTh[:, 0] = (-k * Th[:, 1] / 3.0 + dPhi) if mutate == "t1" else (-k * Th[:, 1] + dPhi)
    A = k2 * (Th[:, 0] - 2.0 * Th2) + k2 * Psi
    B = -H * theta_b + cb2 * k2 * s["db"] + k2 * Psi
    S = (R / (1.0 + R)) * (A - B) / tp
    dTh[:, 1] = (k2 * Th[:, 0] + k2 * Psi) / k if mutate == "t5" else (A - tp * S) / (3.0 * k)
    ddb = -theta_b + 3.0 * dPhi
    dthb = B + (tp / R) * S
    ddc = -s["thc"] + 3.0 * dPhi
    dthc = -H * s["thc"] + k2 * Psi
    # E sector: published
    dEl[:, 0] = -k * El[:, 1] - dPhi + tp * np.sqrt(6.0) * Pi
    dEl[:, 1] = k * (El[:, 0] - 2.0 * El[:, 2]) / 3.0 + k * Psi
    if repair == "all":
        dNu[:, 0] += dPhi
        dNu[:, 1] += k * Psi / 3.0
    return dTh, dNu, dEl, ddc, dthc, ddb, dthb, dPhi

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
