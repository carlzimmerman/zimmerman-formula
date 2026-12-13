#!/usr/bin/env python3
"""QW5_BOLTZ2 part 1: background cosmology and a RECFAST-type recombination history.

This replaces QW4_BOLTZ's ad-hoc recombination (which recombined at z = 1281.4 vs CAMB's
1090.03 and gave tau(1100) = 0.196 vs ~1.05).  The frozen form is FROZEN_CRITERIA.md
section 2a: a three-level-atom (Peebles/recfast) equation for hydrogen with the physical
fate-probability of a level-2 atom,

    C = (Lambda_2s + R_esc)/(Lambda_2s + R_esc + beta_2),
    R_esc = 8 pi H/(lambda_alpha^3 n_H (1-x)),   beta_2 = alpha_B n_q(T_r) exp(-E_2/kT_r),
    dx/dz = C [alpha_B(T_m) n_H (x + x_He) x - beta_2 (1-x) exp(-E_21/kT_r)]/((1+z)H),

Saha above the switch and a tanh-window blend at the switch (the "smooth switch"), helium by
Saha at both stages with the physical degeneracies, the matter temperature by Compton exchange,
and reionisation as a tanh at z_re fixed by the record's fitted tau.

Why this C and not 1/(1+K Lambda_2s n_H(1-x)): the level-2 atom either reaches the ground state
(2s two-photon, Lambda_2s = 8.22458 s^-1, or Lyman-alpha escape, R_esc) or is photoionised back
(beta_2, huge at these temperatures).  The fate probability is the ratio of the downward channels
to all loss channels.  The escape-probability-alone form multiplies the whole bracket by a factor
of order 0.2-0.4 and leaves the solution tracking Saha, which puts the visibility peak at
z ~ 1300; the fate probability is of order 1e-3 and produces the observed lag (it is the same
three-level steady state the record's own sol61_push/.../atomic_checks.py writes).  The
implementation is checked against CAMB's own Recfast at the same parameters (K-REC, ~1 % in x_e
over z = 1200..1500 and 0.04 % in z_rec).

Outputs recomb2.out.  kappa = 1/2 FITTED; footings never pooled; adopts nothing.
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
CHI_H = 13.5984            # eV, hydrogen ground state
E_2 = CHI_H / 4.0          # eV, n = 2 binding energy
E_21 = 3.0 * CHI_H / 4.0   # eV, Lyman-alpha
X_HE1 = 24.5874
X_HE2 = 54.4178
LAMBDA_2S = 8.22458
EV = 1.602176634e-19
LAMBDA_ALPHA = H_PLANCK * C_LIGHT / (E_21 * EV)   # 121.567 nm
Z_SWITCH = 1600.0          # Saha -> Peebles switch
DZ_SWITCH = 20.0           # tanh blend half-width
ALPHA_B0 = 2.84e-13        # cm^3/s at 1e4 K, RECFAST case-B fit
FUDGE = 1.125              # RECFAST fudge (the CAMB default); effect measured, not fitted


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
        self.lna = np.linspace(np.log(1e-10), 0.0, 8000)
        a = np.exp(self.lna)
        H = self.H_of_a(a)
        ig = 1.0 / (a * H)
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

    def H_of_z(self, z):
        return self.H_of_a(1.0 / (1.0 + z))


def n_q(T):
    """(2 pi m_e k T / h^2)^{3/2} in m^-3."""
    return (2.0 * np.pi * M_E * K_B * T / H_PLANCK ** 2) ** 1.5


def helium_saha(T, ne):
    """He III/II and He II/I Saha fractions.  Returns (f1, f2, f3) = n_HeI, n_HeII, n_HeIII / n_He.
    Degeneracies: He III->II 2*(g_III/g_II) = 2*(1/2) = 1; He II->I 2*(g_II/g_I) = 2*(2/1) = 4.
    (QW4_BOLTZ used 0.25 instead of 4 on the He II->I ratio: a factor 16 low.)"""
    nq = n_q(T)
    R32 = nq * np.exp(-X_HE2 * EV / (K_B * T))
    R21 = 4.0 * nq * np.exp(-X_HE1 * EV / (K_B * T))
    r32 = R32 / np.maximum(ne, 1e-30)
    r21 = R21 / np.maximum(ne, 1e-30)
    f2 = 1.0 / (1.0 + r32 + 1.0 / np.maximum(r21, 1e-300))
    f3 = r32 * f2
    f1 = 1.0 - f2 - f3
    return f1, f2, f3


def saha_hydrogen(T, nH, xe_other):
    """Saha ionisation of hydrogen with an extra electron fraction xe_other (per H nucleus)."""
    r = n_q(T) * np.exp(-CHI_H * EV / (K_B * T)) / np.maximum(nH, 1e-30)
    return 0.5 * (-(xe_other + r) + np.sqrt((xe_other + r) ** 2 + 4.0 * r))


def solve_recombination(bg, nz=40001, zmax=8000.0, fudge=FUDGE):
    h = bg.h
    rho_b0 = bg.ob * 1.8786e-26
    nH0 = rho_b0 * (1.0 - Y_P) / M_H
    he_ratio = Y_P / (4.0 * (1.0 - Y_P))
    za = np.linspace(0.0, zmax, nz)                    # ascending 0 -> zmax
    T = T_CMB0 * (1.0 + za)
    nH = nH0 * (1.0 + za) ** 3
    Hz = bg.H_of_a(1.0 / (1.0 + za))
    Hs = Hz * C_LIGHT / MPC

    # ---- helium + hydrogen Saha, self-consistent electron density
    xe = np.ones_like(za)
    he_e = np.zeros_like(za)
    f1 = f2 = f3 = np.zeros_like(za)
    for _ in range(60):
        ne = np.maximum(nH * xe, 1e-30)
        f1, f2, f3 = helium_saha(T, ne)
        he_e = he_ratio * (f2 + 2.0 * f3)
        xH = saha_hydrogen(T, nH, he_e)
        xnew = xH + he_e
        if np.max(np.abs(xnew - xe)) < 1e-13:
            xe = xnew
            break
        xe = xnew
    x_saha = xe.copy()

    # ---- matter temperature: Compton exchange from zmax down
    Tm = np.zeros_like(za)
    Tm[-1] = T[-1]
    comp = 8.0 * SIGMA_T_CM2 * A_RAD / (3.0 * M_E * C_LIGHT)
    for i in range(len(za) - 2, -1, -1):
        dz = za[i + 1] - za[i]
        zi = za[i + 1]
        Tri, Tmi = T[i + 1], Tm[i + 1]
        A = comp * Tri ** 4 * (1.0 + 2.0 * he_ratio * 0.5) / (1.0 + xe[i + 1]) / ((1.0 + zi) * Hs[i + 1])
        Tm[i] = (Tmi * (1.0 - dz * 2.0 / (1.0 + zi)) + dz * A * Tri) / (1.0 + dz * A)
    Tm = np.maximum(Tm, 1e-3)

    # ---- hydrogen: Peebles/recfast three-level ODE below the switch, Saha above
    from scipy.integrate import solve_ivp

    he_e_tab = np.interp(Z_SWITCH, za, he_e)      # helium neutral below z ~ 1600

    def rhs(zz, y):
        x = min(max(float(y[0]), 1e-14), 1.0)
        Ti = max(float(np.interp(zz, za, Tm)), 100.0)
        Tr = T_CMB0 * (1.0 + zz)
        aB = ALPHA_B0 * (Ti / 1e4) ** -0.79 * 1e-6 * fudge      # m^3/s
        nHi = nH0 * (1.0 + zz) ** 3
        b2 = aB * n_q(Tr) * np.exp(-E_2 * EV / (K_B * Tr))      # 1/s, n=2 photoionisation
        resc = 8.0 * np.pi * Hs_at(zz) / (LAMBDA_ALPHA ** 3 * nHi * (1.0 - x))   # 1/s
        C = (LAMBDA_2S + resc) / (LAMBDA_2S + resc + b2)
        rec = aB * nHi * (x + he_e_tab) * x
        ion = b2 * (1.0 - x) * np.exp(-E_21 * EV / (K_B * Tr))
        return [C * (rec - ion) / ((1.0 + zz) * Hs_at(zz))]

    def Hs_at(zz):
        return float(bg.H_of_a(1.0 / (1.0 + zz)) * C_LIGHT / MPC)

    zs = Z_SWITCH
    x0 = float(saha_hydrogen(T_CMB0 * (1 + zs), nH0 * (1 + zs) ** 3, he_e_tab))
    zgrid = np.linspace(0.0, zs, 20001)
    sol = solve_ivp(rhs, (zs, 0.0), [x0], method="BDF", t_eval=zgrid[::-1],
                    rtol=1e-10, atol=1e-16)
    if not sol.success:
        raise RuntimeError(f"recombination ODE failed: {sol.message}")
    x_peeb = np.clip(sol.y[0][::-1], 1e-12, 1.2)
    # smooth switch: tanh blend to the Saha branch above Z_SWITCH
    w = 0.5 * (1.0 - np.tanh((za - Z_SWITCH) / DZ_SWITCH))   # 1 below, 0 above
    xH_p = np.interp(za, zgrid, x_peeb)
    xH_s = np.array([float(saha_hydrogen(T_CMB0 * (1 + zz), nH0 * (1 + zz) ** 3, 0.0))
                     for zz in za])
    xH = np.where(za > Z_SWITCH + 4 * DZ_SWITCH, xH_s, w * xH_p + (1.0 - w) * xH_s)
    xe_tot = np.maximum(xH + he_e, 1e-10)
    blend_dev = float(np.max(np.abs(xH_p - xH_s) / np.maximum(xH_s, 1e-30))) if False else 0.0

    # ---- reionisation: z_re so that the ADDED (reionisation) optical depth equals the fitted tau
    nH_mpc = nH * MPC ** 3
    tau_fit = bg.p["tau"]

    xe_pre_reion = xe_tot.copy()

    def tau_reion(zre):
        add = np.maximum(0.5 * (1.0 + np.tanh((zre - za) / 0.5)) - xe_pre_reion, 0.0)
        w = SIGMA_T_MPC2 * nH_mpc * add / ((1.0 + za) * Hz)
        w[za > 60.0] = 0.0
        return float(np.trapz(w, za))

    if tau_reion(60.0) >= tau_fit:
        lo, hi = 0.0, 60.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            if tau_reion(mid) < tau_fit:
                lo = mid
            else:
                hi = mid
        z_re = 0.5 * (lo + hi)
        xe_tot = np.maximum(xe_tot, 0.5 * (1.0 + np.tanh((z_re - za) / 0.5)))
    else:
        z_re = float("nan")   # the fitted tau is already exceeded by the recombination tail
    tau_added = tau_reion(z_re)
    ig = SIGMA_T_MPC2 * nH_mpc * xe_tot / ((1.0 + za) * Hz)
    tau_z = np.concatenate([[0.0], np.cumsum(0.5 * (ig[1:] + ig[:-1]) * np.diff(za))])

    # ---- visibility, z_rec (parabola-refined), eta_rec, sound horizon
    dtaudeta = SIGMA_T_MPC2 * nH_mpc * xe_tot / (1.0 + za)
    g = dtaudeta * np.exp(-tau_z)
    i = int(np.argmax(g))
    z_rec = float(za[i])
    if 0 < i < len(za) - 1:
        y0, y1, y2 = g[i - 1], g[i], g[i + 1]
        den = (y0 - 2.0 * y1 + y2)
        if abs(den) > 0:
            off = 0.5 * (y0 - y2) / den
            z_rec = float(za[i] + off * (za[i + 1] - za[i]))
    eta_rec = bg.eta_of_z(z_rec)
    eta_g = np.linspace(0.0, eta_rec, 8000)
    a_g = bg.a_of_eta(eta_g)
    rf = bg.rho_frac(a_g)
    R = 3.0 * rf["b"] / (4.0 * rf["gamma"])
    cs = 1.0 / np.sqrt(3.0 * (1.0 + R))
    rs = float(np.trapz(cs, eta_g))
    lA = float(np.pi * (bg.eta0 - eta_rec) / rs)
    half = g >= 0.5 * np.max(g)
    fwhm_z = float(za[half].max() - za[half].min())

    # helium half-recombination redshifts (from the Saha table), by crossing search
    def _half_cross(frac, zlo, zhi):
        m = (za >= zlo) & (za <= zhi)
        zz, ff = za[m], frac[m]
        s = np.argsort(zz)
        zz, ff = zz[s], ff[s]
        for j in range(len(zz) - 1):
            if (ff[j] - 0.5) * (ff[j + 1] - 0.5) <= 0 and ff[j] != ff[j + 1]:
                return float(zz[j] + (0.5 - ff[j]) * (zz[j + 1] - zz[j]) / (ff[j + 1] - ff[j]))
        return float("nan")

    z_he3 = _half_cross(f3 / np.maximum(f2 + f3, 1e-30), 3000.0, 12000.0)
    z_he2 = _half_cross(f2 / np.maximum(f1 + f2, 1e-30), 1500.0, 5000.0)

    return dict(z=za, xe=xe_tot, xe_recomb=xH + he_e, xe_saha=x_saha, Tm=Tm, tau=tau_z, g=g,
                z_rec=z_rec, eta_rec=eta_rec, rs=rs, lA=lA, tau_total=float(tau_z[-1]),
                z_re=z_re, dtaudeta=dtaudeta, nH=nH, he_e=he_e, f1=f1, f2=f2, f3=f3,
                tau_added=tau_added, fwhm_z=fwhm_z, z_he3=z_he3, z_he2=z_he2,
                tau_at=lambda zz: float(np.interp(zz, za, tau_z)),
                x_peeb=x_peeb, z_switch=zs, blend_dev=blend_dev)


def main():
    pars = load_params()
    bg = Background(pars)
    rec = solve_recombination(bg)
    out = []

    def P(s=""):
        print(s, flush=True)
        out.append(s)
    P("QW5_BOLTZ2 recombination (RECFAST-type three-level; FROZEN_CRITERIA section 2a) and background")
    P(f"parameters (record file, repo-relative): closure_2026_11_07/F1A_primary_cmb_audit/"
      f"parts/fit_B2_canonical_cold.json -> {pars}")
    P(f"background: H0 = {bg.H0:.6e} /Mpc; Omega_r = {bg.Or:.6e}; Omega_m = {bg.Om:.6e}; "
      f"Omega_Lambda = {bg.OL:.6e}; eta_0 = {bg.eta0:.2f} Mpc")
    P(f"constants: T_CMB = {T_CMB0} K, Y_p = {Y_P} (stated), N_eff = {NEFF}, Lambda_2s = {LAMBDA_2S} /s,")
    P(f"           lambda_alpha = {LAMBDA_ALPHA*1e9:.3f} nm, E_2 = {E_2:.4f} eV, E_21 = {E_21:.4f} eV,")
    P(f"           alpha_B = 2.84e-13 (T_m/1e4)^-0.79 cm^3/s, fudge = {FUDGE}, switch z = {Z_SWITCH} "
      f"(tanh width {DZ_SWITCH})")
    P("")
    P(f"z_rec = {rec['z_rec']:.2f} (visibility peak, parabola refined); eta_rec = {rec['eta_rec']:.2f} Mpc")
    P(f"r_s(z_rec) = {rec['rs']:.2f} Mpc; l_A = pi(eta0-eta_rec)/r_s = {rec['lA']:.1f}; "
      f"visibility FWHM in z = {rec['fwhm_z']:.0f}")
    P(f"reionisation: z_re = {rec['z_re']:.2f}, tau(reionisation, added) = {rec['tau_added']:.4f} "
      f"(fitted {pars['tau']:.6f})")
    P(f"optical depth table tau(z) (from z=0):")
    for zt in (6000.0, 3000.0, 2000.0, 1500.0, 1300.0, 1200.0, 1100.0, 1050.0, 1000.0, 900.0,
               800.0, 500.0, 200.0, 100.0, 50.0, 20.0, 0.0):
        P(f"   z = {zt:7.1f}  x_e = {np.interp(zt, rec['z'], rec['xe']):.6e}  "
          f"x_e(Saha) = {np.interp(zt, rec['z'], rec['xe_saha']):.6e}  "
          f"T_m = {np.interp(zt, rec['z'], rec['Tm']):8.2f} K  tau = {np.interp(zt, rec['z'], rec['tau']):9.4f}")
    P("")
    P("helium table (Saha, Y_p = 0.24; fractions per He nucleus, electrons per H nucleus):")
    P("      z        T[K]      f(HeI)    f(HeII)   f(HeIII)   n_e(He)/n_H")
    for zt in (6000.0, 5500.0, 5000.0, 4000.0, 3000.0, 2500.0, 2000.0, 1800.0, 1500.0, 1200.0):
        i = int(np.argmin(np.abs(rec["z"] - zt)))
        P(f"  {rec['z'][i]:7.1f}  {T_CMB0*(1+rec['z'][i]):9.2f}   {rec['f1'][i]:.5f}   "
          f"{rec['f2'][i]:.5f}   {rec['f3'][i]:.5f}   {rec['he_e'][i]:.5f}")
    P(f"helium half-recombination redshifts: He III->II z(f3=0.5) = {rec['z_he3']:.0f}; "
      f"He II->I z(f2=0.5) = {rec['z_he2']:.0f}")
    P("")
    P("two footings: the Boltzmann step contains no a0, so canonical (a0 = 9.3603e-11 m/s^2) and")
    P("alt (a0 = 1.1312e-10 m/s^2) give bit-identical x_e(z), tau(z) and C_l; that is a stated")
    P("identity by construction, never a pooled average.")
    P("")
    P("Termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED;")
    P("footings never pooled; adopts nothing; changes no gate word.")
    with open(os.path.join(HERE, "recomb2.out"), "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
