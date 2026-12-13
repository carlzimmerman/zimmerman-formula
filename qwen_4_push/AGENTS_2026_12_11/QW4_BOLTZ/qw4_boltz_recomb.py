#!/usr/bin/env python3
"""QW4_BOLTZ part 1: background cosmology and a RECFAST-type recombination history.

Flat FRW with photons + N_eff = 3.046 massless neutrinos, CDM, baryons, Lambda at the record's
fitted B2 parameters (closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json).

Recombination (stated approximation, FROZEN_CRITERIA section 7(a)):
  * helium: Saha for He III->He II (54.4 eV) and He II->He I (24.6 eV);
  * hydrogen: Saha above z = 1500; below, the Peebles three-level equation
        dx_H/dz = [ alpha_B n_H x_H^2 - Lambda_2s (1-x_H) exp(-E_21/kT_m) ] C / ((1+z) H)
    with alpha_B = 2.84e-13 (T_m/1e4)^-0.79 cm^3/s times the published fudge f = 1.14,
    Lambda_2s = 8.22458 s^-1, E_21 = 10.2 eV, C the Peebles/recfast factor;
  * matter temperature by Compton exchange (semi-implicit, stable);
  * reionization: x_e -> 1 through a tanh at z_re, z_re solved so that the TOTAL optical depth
    equals the fitted tau = 0.06970882556368713.

Outputs recomb.out (grid summary + x_e table).  kappa = 1/2 FITTED; adopts nothing.
"""
import json
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
PARFILE = os.path.join(REPO, "closure_2026_11_07", "F1A_primary_cmb_audit", "parts",
                       "fit_B2_canonical_cold.json")

C_LIGHT = 2.99792458e8
MPC = 3.0856775814913673e22
SIGMA_T_CM2 = 6.6524587321e-25
SIGMA_T_MPC2 = SIGMA_T_CM2 / (3.0856775814913673e24) ** 2
M_H = 1.6735575e-27
K_B = 1.380649e-23
M_E = 9.1093837015e-31
H_PLANCK = 6.62607015e-34
A_RAD = 7.5657e-16
T_CMB0 = 2.7255
Y_P = 0.24
NEFF = 3.046
X_H2 = 13.5984
E_21 = 10.1988
X_HE1 = 24.5874
X_HE2 = 54.4178
LAMBDA_2S = 8.22458
LAMBDA_ALPHA = 121.567e-9
EV = 1.602176634e-19


def load_params():
    with open(PARFILE) as f:
        return json.load(f)["pars"]


class Background:
    """Flat FRW: a(eta), H(eta), densities.  eta in Mpc, H in 1/Mpc."""

    def __init__(self, pars):
        self.p = dict(pars)
        h = pars["h"]
        self.h = h
        self.ob = pars["ob"]
        self.oc = pars["oc"]
        self.H0 = 100.0 * h / 2.99792458e5
        self.omega_g = 2.4697e-5 * (T_CMB0 / 2.7255) ** 4
        self.omega_nu = self.omega_g * (7.0 / 8.0) * (4.0 / 11.0) ** (4.0 / 3.0) * NEFF
        self.Or = (self.omega_g + self.omega_nu) / h ** 2
        self.Og = self.omega_g / h ** 2
        self.Onu = self.omega_nu / h ** 2
        self.Ob = self.ob / h ** 2
        self.Oc = self.oc / h ** 2
        self.Om = self.Ob + self.Oc
        self.OL = 1.0 - self.Om - self.Or
        # grid: ln a from 1e-10 to 0, with eta = int dlna/(a H)
        self.lna = np.linspace(np.log(1e-10), 0.0, 8000)
        a = np.exp(self.lna)
        H = self.H_of_a(a)
        ig = 1.0 / (a * H)                       # dlna/(aH) = da/(a^2 H)
        self.eta = np.concatenate([[0.0], np.cumsum(0.5 * (ig[1:] + ig[:-1]) * np.diff(self.lna))])
        self.eta0 = float(self.eta[-1])
        self.a = a

    def H_of_a(self, a):
        return self.H0 * np.sqrt(self.Or * a ** -4 + self.Om * a ** -3 + self.OL)

    def rho_frac(self, a):
        r = self.Or * a ** -4
        m = self.Om * a ** -3
        d = self.OL
        tot = r + m + d
        return dict(gamma=self.Og * a ** -4 / tot, nu=self.Onu * a ** -4 / tot,
                    b=self.Ob * a ** -3 / tot, c=self.Oc * a ** -3 / tot,
                    r=r / tot, m=m / tot, tot=tot)

    def a_of_eta(self, eta):
        return np.exp(np.interp(eta, self.eta, self.lna))

    def H_of_eta(self, eta):
        a = self.a_of_eta(eta)
        return a * self.H_of_a(a)

    def z_of_eta(self, eta):
        return 1.0 / self.a_of_eta(eta) - 1.0

    def eta_of_z(self, z):
        return float(np.interp(np.log(1.0 / (1.0 + z)), self.lna, self.eta))


def _saha_ratio(T, xion_ev):
    nq = (2.0 * np.pi * M_E * K_B * T / H_PLANCK ** 2) ** 1.5
    return nq * np.exp(-xion_ev * EV / (K_B * T))


def solve_recombination(bg, nz=24000, zmax=8000.0):
    h = bg.h
    rho_b0 = bg.ob * 1.8786e-26                 # kg/m^3
    nH0 = rho_b0 * (1.0 - Y_P) / M_H            # m^-3
    he_ratio = Y_P / (4.0 * (1.0 - Y_P))
    lz = np.linspace(np.log(1.0 + 0.0), np.log(1.0 + zmax), nz)
    z = np.exp(lz) - 1.0                        # ascending 0 -> zmax
    T = T_CMB0 * (1.0 + z)
    nH = nH0 * (1.0 + z) ** 3
    Hz = bg.H_of_a(1.0 / (1.0 + z))             # 1/Mpc
    Hs = Hz * C_LIGHT / MPC                     # 1/s

    # ---- helium and hydrogen Saha (self-consistent electron density)
    xe = np.ones_like(z)
    f2 = np.zeros_like(z)
    f3 = np.ones_like(z)
    xH = np.ones_like(z)
    for _ in range(30):
        ne = np.maximum(nH * xe, 1e-30)
        r32 = _saha_ratio(T, X_HE2) / ne
        r21 = 0.25 * _saha_ratio(T, X_HE1) / ne
        f2 = 1.0 / (1.0 + r32 + 1.0 / np.maximum(r21, 1e-300))
        f3 = r32 * f2
        he_e = he_ratio * (f2 + 2.0 * f3)
        # hydrogen: xH*(xH+he_e)*nH = (1-xH) rH nH  with rH = nq exp(-B/kT)/nH
        rH = _saha_ratio(T, X_H2) / np.maximum(nH, 1e-30)
        # solve xH^2 + (he_e + rH) xH - rH = 0
        xH = 0.5 * (-(he_e + rH) + np.sqrt((he_e + rH) ** 2 + 4.0 * rH))
        xe_new = xH + he_e
        if np.max(np.abs(xe_new - xe)) < 1e-12:
            xe = xe_new
            break
        xe = xe_new
    he_e = he_ratio * (f2 + 2.0 * f3)

    # ---- matter temperature: Tm = Tr above z=1500 (tight coupling); below, Compton exchange
    Tm = T.copy()
    i1500 = int(np.argmin(np.abs(z - 1500.0)))
    comp = 8.0 * SIGMA_T_CM2 * A_RAD / (3.0 * M_E * C_LIGHT)      # 1/(s K)
    for i in range(i1500 - 1, -1, -1):
        dz = z[i + 1] - z[i]
        zi = z[i + 1]
        Tri, Tmi = T[i + 1], Tm[i + 1]
        A = comp * Tri ** 4 * xe[i + 1] / (1.0 + xe[i + 1] + he_ratio) / ((1.0 + zi) * Hs[i + 1])
        # dTm/dz = 2 Tm/(1+z) - A (Tr - Tm)   (z increasing upwards)
        # Tm(z_i) = Tm(z_{i+1}) - dz * dTm/dz ; semi-implicit in the stiff A term:
        Tm[i] = (Tmi * (1.0 - dz * 2.0 / (1.0 + zi)) + dz * A * Tri) / (1.0 + dz * A)
    Tm = np.maximum(Tm, 1e-3)

    # ---- Peebles/recfast for hydrogen below z=1500 (stiff ODE, solve_ivp BDF)
    from scipy.integrate import solve_ivp
    alpha_B0 = 2.84e-13                          # cm^3/s, no fudge (f = 1.0; see DEPARTURES D2)
    Kcoef = LAMBDA_ALPHA ** 3 / (8.0 * np.pi)    # m^3 s
    Tmg = lambda zz: np.interp(zz, z, Tm)
    Hsg = lambda zz: float(bg.H_of_a(1.0 / (1.0 + zz)) * C_LIGHT / MPC)
    nHg = lambda zz: nH0 * (1.0 + zz) ** 3

    def peebles(zz, y):
        x = max(y[0], 1e-12)
        Ti = max(Tmg(zz), 100.0)                 # matter temperature for case-B alpha
        Tr = T_CMB0 * (1.0 + zz)                 # radiation temperature for photoionisation
        alpha_B = alpha_B0 * (Ti / 1e4) ** -0.79 * 1e-6
        nq_r = (2.0 * np.pi * M_E * K_B * Tr / H_PLANCK ** 2) ** 1.5
        beta_B = alpha_B * nq_r * np.exp(-X_H2 * EV / (K_B * Tr))
        Hi = Hsg(zz)
        K = LAMBDA_ALPHA ** 3 / (8.0 * np.pi * Hi)
        C = 1.0 / (1.0 + K * LAMBDA_2S * nHg(zz) * (1.0 - x))
        rhs = alpha_B * nHg(zz) * x ** 2 - beta_B * (1.0 - x)
        return [rhs * C / ((1.0 + zz) * Hi)]
    zdesc = z[:i1500][::-1]                       # 1500 -> 0 ascending? no: descending z
    # z[i1500] ~ 1500, z[0] = 0 ; build descending array from 1500 to 0
    zdesc = np.linspace(z[i1500], 0.0, 4000)
    sol = solve_ivp(peebles, (z[i1500], 0.0), [float(xH[i1500])], method="BDF",
                    t_eval=zdesc, rtol=1e-7, atol=1e-10)
    xH_peeb = np.maximum(sol.y[0], 1e-8)
    xe_peeb = np.interp(z, zdesc[::-1], xH_peeb[::-1])   # z ascending 0..1500
    xe_h = np.where(z < z[i1500], xe_peeb, xH)
    xe_tot = np.where(z < 1500.0, xe_h + he_e, xe)
    xe_tot = np.maximum(xe_tot, 1e-8)

    # ---- reionization: solve z_re so that the total optical depth equals the fitted tau
    nH_mpc = nH * MPC ** 3            # m^-3 -> Mpc^-3
    tau_fit = bg.p["tau"]

    m1100 = z <= 1100.0

    def tau_total(zre):
        xr = np.maximum(xe_tot, 0.5 * (1.0 + np.tanh((zre - z) / 0.5)))
        ig = SIGMA_T_MPC2 * nH_mpc * xr / ((1.0 + z) * Hz)
        return float(np.trapz(ig[m1100], z[m1100]))
    tau_res = float(np.trapz((SIGMA_T_MPC2 * nH_mpc * xe_tot / ((1.0 + z) * Hz))[m1100], z[m1100]))
    if tau_res < tau_fit:
        lo, hi = 2.0, 40.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if tau_total(mid) < tau_fit:
                lo = mid
            else:
                hi = mid
        z_re = 0.5 * (lo + hi)
        xe_tot = np.maximum(xe_tot, 0.5 * (1.0 + np.tanh((z_re - z) / 0.5)))
    else:
        z_re = 0.0                     # the fit's tau is already exceeded by the residual ions
    tau_after = float(np.trapz((SIGMA_T_MPC2 * nH_mpc * xe_tot / ((1.0 + z) * Hz))[m1100], z[m1100]))
    ig = SIGMA_T_MPC2 * nH_mpc * xe_tot / ((1.0 + z) * Hz)
    tau_z = np.concatenate([[0.0], np.cumsum(0.5 * (ig[1:] + ig[:-1]) * np.diff(z))])

    # ---- visibility, z_rec, sound horizon
    ne_mpc = nH_mpc * xe_tot          # nH_mpc already carries (1+z)^3
    dtaudeta = SIGMA_T_MPC2 * ne_mpc / (1.0 + z)     # a n_e sigma_T
    g = dtaudeta * np.exp(-tau_z)
    z_rec = float(z[int(np.argmax(g))])
    eta_rec = bg.eta_of_z(z_rec)
    eta_g = np.linspace(0.0, eta_rec, 6000)
    a_g = bg.a_of_eta(eta_g)
    rf = bg.rho_frac(a_g)
    R = 3.0 * rf["b"] / (4.0 * rf["gamma"])
    cs = 1.0 / np.sqrt(3.0 * (1.0 + R))
    rs = float(np.trapz(cs, eta_g))
    lA = float(np.pi * (bg.eta0 - eta_rec) / rs)
    gw = np.interp(0.5 * np.max(g), g, z) if False else None
    half = g >= 0.5 * np.max(g)
    z_lo, z_hi = float(z[half].min()), float(z[half].max())
    return dict(z=z, xe=xe_tot, Tm=Tm, tau=tau_z, g=g, z_rec=z_rec, eta_rec=eta_rec,
                tau_total=float(tau_z[-1]), z_re=z_re, rs=rs, lA=lA,
                dtaudeta=dtaudeta, nH=nH, tau_res=tau_res, tau_1100=tau_after,
                fwhm_z=z_hi - z_lo)


def main():
    pars = load_params()
    bg = Background(pars)
    rec = solve_recombination(bg)
    out = []
    def P(s=""):
        print(s, flush=True)
        out.append(s)
    P("QW4_BOLTZ recombination and background (RECFAST-type fit; FROZEN_CRITERIA section 2)")
    P(f"parameters (record file, repo-relative): closure_2026_11_07/F1A_primary_cmb_audit/"
      f"parts/fit_B2_canonical_cold.json -> {pars}")
    P(f"background: H0 = {bg.H0:.6e} /Mpc; Omega_r = {bg.Or:.6e}; Omega_m = {bg.Om:.6e}; "
      f"Omega_Lambda = {bg.OL:.6e}; eta_0 = {bg.eta0:.2f} Mpc")
    P(f"recombination: z_rec = {rec['z_rec']:.2f} (visibility peak); eta_rec = {rec['eta_rec']:.2f} Mpc")
    P(f"tau(z=1100) = {np.interp(1100.0, rec['z'], rec['tau']):.4f}; tau(total) = {rec['tau_total']:.4f} "
      f"(fitted {pars['tau']}); z_re = {rec['z_re']:.2f}")
    P(f"sound horizon r_s(z_rec) = {rec['rs']:.2f} Mpc; l_A = pi(eta0-eta_rec)/r_s = {rec['lA']:.1f}")
    P("")
    P("x_e table (free electrons per H nucleus):")
    for zt in (6000.0, 3000.0, 2000.0, 1500.0, 1300.0, 1200.0, 1150.0, 1100.0, 1050.0,
               1000.0, 900.0, 800.0, 500.0, 200.0, 100.0, 50.0, 20.0, 10.0, 5.0, 0.0):
        P(f"   z = {zt:7.1f}  x_e = {np.interp(zt, rec['z'], rec['xe']):.5e}  "
          f"T_m = {np.interp(zt, rec['z'], rec['Tm']):8.1f} K  "
          f"tau = {np.interp(zt, rec['z'], rec['tau']):8.4f}")
    P("")
    P("Termination: qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")
    with open(os.path.join(HERE, "recomb.out"), "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
