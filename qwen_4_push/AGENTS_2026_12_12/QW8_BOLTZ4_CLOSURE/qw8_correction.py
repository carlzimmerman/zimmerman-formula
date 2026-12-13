#!/usr/bin/env python3
"""QW8 correction module: the QW6_BOLTZ3_RECONCILE correction RHS plus this lane's T3 switch.

The QW6 module is imported, not edited.  `mutate="mono_psi"` restores the PUBLISHED full-hierarchy
monopole potential term (-Psi' instead of +Phi') in the full phase; in the tight-coupling phase the
slip vanishes, so the published form there is -k Theta_1 - Phi'.  This is twin T3, nothing else.
The record's published equations are NOT edited; this is a mutation switch for the twin only.
kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import numpy as np

import qw5_tc_rhs_core as RHS
import qw6_b3_correction as C


def rhs_full(eta, k, y, cos, L, Lnu, repair="all", mutate="none"):
    if mutate != "mono_psi":
        return C.rhs_full(eta, k, y, cos, L, Lnu, repair=repair, mutate=mutate)
    Nk = y.shape[0]
    s, H, om, slip, Psi, dPhi, Phi = RHS.potentials(y, k, cos, L, Lnu, eta)
    Th, El, Nu = s["Th"], s["El"], s["Nu"]
    tp = cos.tauprime(eta)
    Pi = Th[:, 2] + El[:, 2]
    dTh = RHS._streaming(Th, k, L, Nk)
    dNu = RHS._streaming(Nu, k, Lnu, Nk)
    dEl = RHS._streaming(El, k, L, Nk)
    R = 3.0 * om["b"] / (4.0 * om["gamma"])
    dTh[:, 1] += k * Psi / 3.0 - tp * (Th[:, 1] - s["thb"] / (3.0 * k))
    dTh[:, 2] += -tp * Th[:, 2] + tp * Pi / 10.0
    if L >= 3:
        dTh[:, 3:] += -tp * Th[:, 3:]
    dEl[:, 0] += tp * np.sqrt(6.0) * Pi
    dEl[:, 1] += k * Psi
    dEl[:, 2] += -tp * El[:, 2] + tp * Pi / 10.0
    if L >= 3:
        dEl[:, 3:] += -tp * El[:, 3:]
    dPsi = dPhi - C.dslip_of(dPhi, k, s, dTh, dNu, om, H)
    dTh[:, 0] += -dPsi                      # the published monopole
    if repair == "all":
        dNu[:, 0] += dPhi
        dNu[:, 1] += k * Psi / 3.0
    ddc = -s["thc"] + 3.0 * dPhi
    dthc = -H * s["thc"] + k ** 2 * Psi
    ddb = -s["thb"] + 3.0 * dPhi
    dthb = (-H * s["thb"] + cos.cb2(eta) * k ** 2 * s["db"] + k ** 2 * Psi
            + (tp / R) * (3.0 * k * Th[:, 1] - s["thb"]))
    return dTh, dNu, dEl, ddc, dthc, ddb, dthb, dPhi, dPsi


def rhs_tc(eta, k, y, cos, L, Lnu, repair="all", mutate="none"):
    if mutate != "mono_psi":
        return C.rhs_tc(eta, k, y, cos, L, Lnu, repair=repair, mutate=mutate)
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
    dTh[:, 0] = -k * Th[:, 1] - dPhi        # the published monopole (slip = 0 here)
    A = k2 * (Th[:, 0] - 2.0 * Th2) + k2 * Psi
    B = -H * theta_b + cb2 * k2 * s["db"] + k2 * Psi
    S = (R / (1.0 + R)) * (A - B) / tp
    dTh[:, 1] = (A - tp * S) / (3.0 * k)
    ddb = -theta_b + 3.0 * dPhi
    dthb = B + (tp / R) * S
    ddc = -s["thc"] + 3.0 * dPhi
    dthc = -H * s["thc"] + k2 * Psi
    dEl[:, 0] = -k * El[:, 1] - dPhi + tp * np.sqrt(6.0) * Pi
    dEl[:, 1] = k * (El[:, 0] - 2.0 * El[:, 2]) / 3.0 + k * Psi
    if repair == "all":
        dNu[:, 0] += dPhi
        dNu[:, 1] += k * Psi / 3.0
    return dTh, dNu, dEl, ddc, dthc, ddb, dthb, dPhi


# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
