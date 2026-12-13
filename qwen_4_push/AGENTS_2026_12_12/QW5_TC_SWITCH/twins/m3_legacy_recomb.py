#!/usr/bin/env python3
"""TWIN M3 (must FAIL on content): substitute QW4_BOLTZ's recombination history.

QW4_BOLTZ's qw4_boltz_recomb.py (read-only reference, pin cited in SOURCES.md) combined
(copied from QW5_BOLTZ2/twins/m3_legacy_recomb.py; only the module import changed)
  * helium Saha with a 0.25 prefactor on the He II->He I ratio (a factor 16 low),
  * hydrogen Saha above z = 1500 and the Peebles ODE below with x^2 (not x_e x_H) and the
    escape-probability-alone C = 1/(1 + K Lambda_2s n_H (1-x)), f = 1.0,
  * no reionisation.
It measured z_rec = 1281.4, r_s = 129.47, l_A = 337.0, tau(1100) = 0.196.

This module reproduces that history exactly enough to be substituted into the solver and
returns the rec dict the solver expects.  FROZEN_CRITERIA section 7 predicts R1 and L2 FAIL
under it; if they pass, the criterion was wrong and DEPARTURES.md says so.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import qw5_tc_recomb as R


def legacy_recomb(bg, nz=24000, zmax=8000.0):
    C_LIGHT, MPC = R.C_LIGHT, R.MPC
    M_H, K_B, M_E, HP = R.M_H, R.K_B, R.M_E, R.H_PLANCK
    EV, SIG, T0, YP = R.EV, R.SIGMA_T_MPC2, R.T_CMB0, R.Y_P
    ob = bg.ob
    rho_b0 = ob * 1.8786e-26
    nH0 = rho_b0 * (1.0 - YP) / M_H
    he_ratio = YP / (4.0 * (1.0 - YP))
    lz = np.linspace(np.log(1.0), np.log(1.0 + zmax), nz)
    z = np.exp(lz) - 1.0
    T = T0 * (1.0 + z)
    nH = nH0 * (1.0 + z) ** 3
    Hz = bg.H_of_a(1.0 / (1.0 + z))
    Hs = Hz * C_LIGHT / MPC

    def nq(tt):
        return (2.0 * np.pi * M_E * K_B * tt / HP ** 2) ** 1.5

    # helium Saha with QW4's 0.25 prefactor on He II->I
    xe = np.ones_like(z)
    f2 = np.zeros_like(z)
    f3 = np.ones_like(z)
    xH = np.ones_like(z)
    for _ in range(30):
        ne = np.maximum(nH * xe, 1e-30)
        r32 = nq(T) * np.exp(-R.X_HE2 * EV / (K_B * T)) / ne
        r21 = 0.25 * nq(T) * np.exp(-R.X_HE1 * EV / (K_B * T)) / ne
        f2 = 1.0 / (1.0 + r32 + 1.0 / np.maximum(r21, 1e-300))
        f3 = r32 * f2
        he_e = he_ratio * (f2 + 2.0 * f3)
        rH = nq(T) * np.exp(-R.CHI_H * EV / (K_B * T)) / np.maximum(nH, 1e-30)
        xH = 0.5 * (-(he_e + rH) + np.sqrt((he_e + rH) ** 2 + 4.0 * rH))
        xn = xH + he_e
        if np.max(np.abs(xn - xe)) < 1e-12:
            xe = xn
            break
        xe = xn
    he_e = he_ratio * (f2 + 2.0 * f3)
    Tm = T.copy()
    i1500 = int(np.argmin(np.abs(z - 1500.0)))
    comp = 8.0 * SIG * R.A_RAD / (3.0 * M_E * C_LIGHT)
    for i in range(i1500 - 1, -1, -1):
        dz = z[i + 1] - z[i]
        zi = z[i + 1]
        Tri, Tmi = T[i + 1], Tm[i + 1]
        A = comp * Tri ** 4 * xe[i + 1] / (1.0 + xe[i + 1] + he_ratio) / ((1.0 + zi) * Hs[i + 1])
        Tm[i] = (Tmi * (1.0 - dz * 2.0 / (1.0 + zi)) + dz * A * Tri) / (1.0 + dz * A)
    Tm = np.maximum(Tm, 1e-3)

    from scipy.integrate import solve_ivp
    Hsg = lambda zz: float(bg.H_of_a(1.0 / (1.0 + zz)) * C_LIGHT / MPC)

    def peebles(zz, y):
        x = max(y[0], 1e-12)
        Ti = max(float(np.interp(zz, z, Tm)), 100.0)
        Tr = T0 * (1.0 + zz)
        aB = R.ALPHA_B0 * (Ti / 1e4) ** -0.79 * 1e-6          # fudge = 1.0, as QW4
        beta = aB * nq(Tr) * np.exp(-R.CHI_H * EV / (K_B * Tr))
        Hi = Hsg(zz)
        C = 1.0 / (1.0 + R.LAMBDA_ALPHA ** 3 / (8.0 * np.pi * Hi) * R.LAMBDA_2S
                   * nH0 * (1.0 + zz) ** 3 * (1.0 - x))
        rhs = aB * nH0 * (1.0 + zz) ** 3 * x * x - beta * (1.0 - x)
        return [rhs * C / ((1.0 + zz) * Hi)]
    zdesc = np.linspace(z[i1500], 0.0, 4000)
    sol = solve_ivp(peebles, (z[i1500], 0.0), [float(xH[i1500])], method="BDF",
                    t_eval=zdesc, rtol=1e-7, atol=1e-10)
    xH_p = np.maximum(sol.y[0], 1e-8)
    xe_p = np.interp(z, zdesc[::-1], xH_p[::-1])
    xe_h = np.where(z < z[i1500], xe_p, xH)
    xe_tot = np.where(z < 1500.0, xe_h + he_e, xe)
    xe_tot = np.maximum(xe_tot, 1e-8)

    nH_mpc = nH * MPC ** 3
    ig = SIG * nH_mpc * xe_tot / ((1.0 + z) * Hz)
    tau_z = np.concatenate([[0.0], np.cumsum(0.5 * (ig[1:] + ig[:-1]) * np.diff(z))])
    dtaudeta = SIG * nH_mpc * xe_tot / (1.0 + z)
    g = dtaudeta * np.exp(-tau_z)
    z_rec = float(z[int(np.argmax(g))])
    eta_rec = bg.eta_of_z(z_rec)
    eta_g = np.linspace(0.0, eta_rec, 6000)
    a_g = bg.a_of_eta(eta_g)
    rf = bg.rho_frac(a_g)
    Rr = 3.0 * rf["b"] / (4.0 * rf["gamma"])
    cs = 1.0 / np.sqrt(3.0 * (1.0 + Rr))
    rs = float(np.trapz(cs, eta_g))
    lA = float(np.pi * (bg.eta0 - eta_rec) / rs)
    return dict(z=z, xe=xe_tot, Tm=Tm, tau=tau_z, g=g, dtaudeta=dtaudeta, nH=nH,
                eta_rec=eta_rec, z_rec=z_rec, rs=rs, lA=lA, z_re=0.0, xe_recomb=xe_tot,
                xe_saha=xe_tot, he_e=he_e, f1=1.0 - f2 - f3, f2=f2, f3=f3,
                tau_added=0.0, fwhm_z=float("nan"), z_he3=float("nan"), z_he2=float("nan"),
                tau_total=float(tau_z[-1]), x_peeb=xH_p, z_switch=1500.0, blend_dev=0.0)


if __name__ == "__main__":
    pars = R.load_params()
    bg = R.Background(pars)
    rec = legacy_recomb(bg)
    print("TWIN M3: QW4_BOLTZ recombination reproduced from its committed algorithm")
    print(f"  z_rec = {rec['z_rec']:.1f} (QW4 REPORT 1281.4); eta_rec = {rec['eta_rec']:.2f} Mpc")
    print(f"  r_s = {rec['rs']:.2f} Mpc (QW4 129.47); l_A = {rec['lA']:.1f} (QW4 337.0)")
    print(f"  x_e(1100) = {np.interp(1100.0, rec['z'], rec['xe']):.5e} (QW4 1.36492e-02)")
    print(f"  tau(1100) = {np.interp(1100.0, rec['z'], rec['tau']):.4f} (QW4 0.1960)")
    print("Prediction (FROZEN_CRITERIA 7): R1 FAILS, L2 FAILS.")
    print()
    print("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    print("footings never pooled; adopts nothing; changes no gate word.")
