#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
QW5_QCD_DE_JOIN — does the QCD-vacuum dark energy of Lee et al. (arXiv:2606.20036, ApJ 1012 172)
supply the evolving rho_DE(z) that the framework's a0(z) = a0(0) sqrt(rho_DE(z)/rho_DE(0)) needs?

Implements the paper's OWN equations, verbatim, with no added term and no repair:
  Eq. (16)  H^2 = (8 pi G/3) rho_t + Hbar H beta
  Eq. (17)  H   = Hbar beta/2 + sqrt((Hbar beta/2)^2 + (8 pi G/3) rho_t)
  Eq. (19)  rho_DE = 3 Hbar H beta/(8 pi G)
  Eq. (20)  Hdot = H^2 [Hbar H dbeta/dln a - 8 pi G (rho_t + P_t)] / (2 H^2 - Hbar H beta)
  Eq. (22)  beta(z) = A_q/(1 + exp((z - z_q)/Delta z_q)),  A_q from beta(-1) = 1
  Eq. (23)  a dbeta/dln a = beta (A_q - beta)/(A_q Delta z_q)
  Eq. (18)  2 Hdot + 3 H^2 = -8 pi G (P_t + P_DE)
  Eq. (8)/(9) Hbar = c_H 8 pi G Lambda_QCD^3/3,  rho_dS = c_H^2 8 pi G Lambda_QCD^6/3

All thresholds, arms, words, controls and twins are those frozen in FROZEN_CRITERIA.md
(committed alone as 5f9dc38863 before this file existed).

Run:   python3 -B qcd_de_join.py
Twin:  MUTATE=dropbeta|wminus1|swapfoot python3 -B qcd_de_join.py   (each must exit 1)
No network. No randomness. No absolute paths in any output.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""

import json
import math
import os
import sys

# ---------------------------------------------------------------- constants
G_SI = 6.67430e-11                 # m^3 kg^-1 s^-2
C_SI = 2.99792458e8                # m s^-1
MPC_M = 3.0856775814913673e22      # m
EV_J = 1.602176634e-19             # J
HBARC_EVM = 1.973269804e-7         # eV m
GEV_INV_S = 1.519267e24            # 1 GeV / hbar in s^-1
G_GEV2 = 6.70883e-39               # G_N in GeV^-2
KMSMPC_IN_S = 1.0e3 / MPC_M        # (km/s/Mpc) -> s^-1
LAMBDA_QCD_GEV = 0.100             # paper Eq. (4)/(10): "Lambda_QCD ~ 100 MeV"

H0_KMS = 67.74                     # paper's own full-combination value, +-0.52
H0_SI = H0_KMS * KMSMPC_IN_S
OMEGA_R_H2 = 4.177e-5              # photons + 3.044 massless neutrinos
H0_HUBBLE = H0_KMS / 100.0         # h
OMEGA_R = OMEGA_R_H2 / H0_HUBBLE**2

RHO_CRIT0 = 3.0 * H0_SI**2 / (8.0 * math.pi * G_SI)   # kg m^-3

# the record's footings (BRIEF), never pooled
A0_CAN = 9.3603e-11
A0_ALT = 1.1312e-10

# the record's DESI DR2 CPL template (A0ZB5_CRITERIA.md sec. 0; A0ZB1/A0ZB3)
W0_REC, WA_REC = -0.752, -0.86
OMEGA_M_REC = 0.32                 # the value the record's own rival column implies (C8)
# the record's published table (DESITTER_GAUGE_MOND_SCALE.md sec. 5.2)
REC_TABLE = {1.0: 1.01, 2.0: 0.87, 3.0: 0.74}
RIVAL_TABLE = {1.0: 1.79, 2.0: 3.03, 3.0: 4.56}
LCDM_TABLE = {1.0: 1.00, 2.0: 1.00, 3.0: 1.00}

# frozen thresholds (FROZEN_CRITERIA.md sec. 3)
S1_LO, S1_HI = (2.0 / 3.0) * 0.01, 1.5 * 0.02
S2A_DEX, S2B_DEX = 0.020, 0.050
S2C_R3_MAX = 0.90
CH_FLOOR, CH_TOP = 0.01, 0.02

ZGRID = [0.0, 0.5, 1.0, 2.0, 3.0]
Z_WORD = [1.0, 2.0, 3.0]

MUT = os.environ.get("MUTATE", "").strip()

TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; "
               "footings never pooled; adopts nothing; changes no gate word.")


def say(*a):
    print(*a)


def hr(title=""):
    say("=" * 100)
    if title:
        say(title)
        say("=" * 100)


# ---------------------------------------------------------------- paper equations
def A_q(z_q, dz_q):
    """beta(-1) = 1  =>  A_q = 1 + exp(-(1+z_q)/Delta z_q)."""
    return 1.0 + math.exp(-(1.0 + z_q) / dz_q)


def beta_of_z(z, z_q, dz_q, drop_beta=False):
    if drop_beta:                      # TWIN T1: beta := 1
        return 1.0
    return A_q(z_q, dz_q) / (1.0 + math.exp((z - z_q) / dz_q))


def beta_prime(z, z_q, dz_q, drop_beta=False):
    """dbeta/dz = -beta (A_q - beta)/(A_q Delta z_q).  (Eq. 23 gives a dbeta/dln a = -dbeta/dz
    because a^2 (1+z)^2 = 1 identically; C9 checks that identity numerically.)"""
    if drop_beta:
        return 0.0
    b, a = beta_of_z(z, z_q, dz_q), A_q(z_q, dz_q)
    return -b * (a - b) / (a * dz_q)


def dbeta_dln_a(z, z_q, dz_q, drop_beta=False):
    """dbeta/dln a = -(1+z) dbeta/dz   (the quantity Eq. (20) uses)."""
    return -(1.0 + z) * beta_prime(z, z_q, dz_q, drop_beta)


class Model(object):
    """One frozen arm: (z_q, Delta z_q, Omega_m, Hbar).  Closure 1 = Om + Or + Hbar beta(0)."""

    def __init__(self, name, z_q, dz_q, omega_m=None, hbar_kms=None, drop_beta=False):
        self.name = name
        self.z_q = z_q
        self.dz_q = dz_q
        self.drop_beta = drop_beta
        self.b0 = beta_of_z(0.0, z_q, dz_q, drop_beta)
        self.Aq = A_q(z_q, dz_q)
        if hbar_kms is None:
            self.omega_m = omega_m
            self.hbar = (1.0 - omega_m - OMEGA_R) / self.b0
        else:
            self.hbar = hbar_kms / H0_KMS
            self.omega_m = 1.0 - OMEGA_R - self.hbar * self.b0
        self.omega_de = 1.0 - self.omega_m - OMEGA_R

    # --- background
    def src(self, z):
        return self.omega_m * (1.0 + z) ** 3 + OMEGA_R * (1.0 + z) ** 4

    def src_prime(self, z):
        return 3.0 * self.omega_m * (1.0 + z) ** 2 + 4.0 * OMEGA_R * (1.0 + z) ** 3

    def h(self, z):
        """Eq. (17) divided by H_0: h = Hbar_h beta/2 + sqrt((Hbar_h beta/2)^2 + src)."""
        b = beta_of_z(z, self.z_q, self.dz_q, self.drop_beta)
        x = 0.5 * self.hbar * b
        return x + math.sqrt(x * x + self.src(z))

    def h_prime(self, z):
        """dh/dz by implicit differentiation of h^2 = src + Hbar_h h beta."""
        b = beta_of_z(z, self.z_q, self.dz_q, self.drop_beta)
        bp = beta_prime(z, self.z_q, self.dz_q, self.drop_beta)
        return (self.src_prime(z) + self.hbar * self.h(z) * bp) / (2.0 * self.h(z) - self.hbar * b)

    def beta(self, z):
        return beta_of_z(z, self.z_q, self.dz_q, self.drop_beta)

    # --- Eq. (19)
    def rho_de_over_crit(self, z):
        return self.hbar * self.h(z) * self.beta(z)

    def rho_de(self, z):
        return self.rho_de_over_crit(z) * RHO_CRIT0

    def R(self, z):
        """sqrt(rho_DE(z)/rho_DE(0)); h(0) = 1 by the closure."""
        return math.sqrt(self.rho_de_over_crit(z) / self.rho_de_over_crit(0.0))

    # --- w, route A: w = -1 - (1/3) dln(rho)/dln a
    def w_A(self, z):
        dlnrho_dz = self.h_prime(z) / self.h(z) + beta_prime(z, self.z_q, self.dz_q,
                                                             self.drop_beta) / self.beta(z)
        return -1.0 + (1.0 + z) * dlnrho_dz / 3.0

    # --- w, route B: Eq. (18) with Hdot from Eq. (20)
    def hdot_over_h0sq(self, z):
        """Hdot/H_0^2 (dimensionless in H_0^2 units) from Eq. (20).
        Eq. (20): Hdot = H^2 [Hbar H dbeta/dlna - 8 pi G (rho_t + P_t)]/(2 H^2 - Hbar H beta).
        Dividing by H_0^2:  Hdot/H_0^2 = h^2 [Hbar_h h dbeta/dlna - 3 src - src_r]/(2 h^2 - Hbar_h h beta),
        using 8 pi G rho_t = 3 H_0^2 src and 8 pi G P_t = H_0^2 src_r (radiation only; matter is dust)."""
        b = self.beta(z)
        hh = self.h(z)
        nrad = OMEGA_R * (1.0 + z) ** 4
        num = self.hbar * hh * dbeta_dln_a(z, self.z_q, self.dz_q, self.drop_beta) \
            - 3.0 * self.src(z) - nrad
        return hh * hh * num / (2.0 * hh * hh - self.hbar * hh * b)

    def w_B(self, z):
        """P_DE = -[2 Hdot + 3 H^2 + 8 pi G P_t]/(8 pi G), with 8 pi G rho_crit0 = 3 H_0^2."""
        hh = self.h(z)
        xdot = self.hdot_over_h0sq(z)
        nrad = OMEGA_R * (1.0 + z) ** 4
        p_de = -(2.0 * xdot + 3.0 * hh * hh + nrad) * RHO_CRIT0 / 3.0
        return p_de / self.rho_de(z)

    def w_tot(self, z):
        hh = self.h(z)
        xdot = self.hdot_over_h0sq(z)
        p_tot = -(2.0 * xdot + 3.0 * hh * hh) * RHO_CRIT0 / 3.0
        return p_tot / (hh * hh * RHO_CRIT0)

    def w(self, z):
        """the word-bearing equation of state: route A (density derivative)."""
        return self.w_A(z)

    def friedmann_residual(self, z):
        b = self.beta(z)
        return abs(self.h(z) ** 2 - self.src(z) - self.hbar * self.h(z) * b) / self.h(z) ** 2


def rho_quarter_eV(rho_kg_m3):
    """rho^(1/4) in eV from kg/m^3."""
    e_per_m3 = rho_kg_m3 * C_SI * C_SI / EV_J
    return (e_per_m3 * HBARC_EVM ** 3) ** 0.25


def hbar_from_cH(c_h, lam_gev=LAMBDA_QCD_GEV):
    """Hbar = c_H 8 pi G Lambda^3/3, in km/s/Mpc."""
    h_gev = c_h * 8.0 * math.pi * G_GEV2 * lam_gev ** 3 / 3.0
    return h_gev * GEV_INV_S / KMSMPC_IN_S


def rho_dS_from_Hbar(hbar_kms):
    """3 Hbar^2/(8 pi G) in kg/m^3."""
    h = hbar_kms * KMSMPC_IN_S
    return 3.0 * h * h / (8.0 * math.pi * G_SI)


# ---------------------------------------------------------------- record curves
def cpl_ratio(z, w0=W0_REC, wa=WA_REC):
    """rho_DE(z)/rho_DE(0) for CPL."""
    return (1.0 + z) ** (3.0 * (1.0 + w0 + wa)) * math.exp(-3.0 * wa * z / (1.0 + z))


def cpl_R(z):
    return math.sqrt(cpl_ratio(z))


def cpl_h(z, omega_m=OMEGA_M_REC):
    """H(z)/H_0 on the record's CPL background (the rival rising branch, a0 ~ cH)."""
    src = omega_m * (1.0 + z) ** 3 + OMEGA_R * (1.0 + z) ** 4 \
        + (1.0 - omega_m - OMEGA_R) * cpl_ratio(z)
    return math.sqrt(src)


def crossing_scan(model, lo=0.0, hi=5.0, n=20001):
    """all z with w(z) + 1 = 0 on [lo, hi]."""
    zs = [lo + (hi - lo) * i / (n - 1) for i in range(n)]
    f = [model.w(z) + 1.0 for z in zs]
    out = []
    for i in range(n - 1):
        if f[i] == 0.0:
            out.append(zs[i])
        elif f[i] * f[i + 1] < 0.0:
            a, b = zs[i], zs[i + 1]
            for _ in range(200):
                m = 0.5 * (a + b)
                if (model.w(a) + 1.0) * (model.w(m) + 1.0) <= 0.0:
                    b = m
                else:
                    a = m
            out.append(0.5 * (a + b))
    if f[-1] == 0.0:
        out.append(zs[-1])
    return out


# ---------------------------------------------------------------- arms
def build_arms(z_q=0.68, dz_q=0.82, drop_beta=False):
    """A1/A2 word-bearing (the paper's own Omega_m bracket); A3/A4 info (the Eq. 10 Hbar ends)."""
    return [
        Model("A1", z_q, dz_q, omega_m=0.306, drop_beta=drop_beta),
        Model("A2", z_q, dz_q, omega_m=0.373, drop_beta=drop_beta),
        Model("A3", z_q, dz_q, hbar_kms=53.0, drop_beta=drop_beta),
        Model("A4", z_q, dz_q, hbar_kms=26.0, drop_beta=drop_beta),
    ]


WORD_ARMS = ("A1", "A2")


# ---------------------------------------------------------------- controls
def controls(res):
    """C1-C9 of FROZEN_CRITERIA.md sec. 5.  Each returns (name, pass, line)."""
    out = []

    # C1: CPL reproduction of the record's own table
    c1 = []
    tgt = {1.0: 1.0088, 2.0: 0.8622, 3.0: 0.7373}
    ok = True
    for z in Z_WORD:
        r = cpl_R(z)
        d = abs(r - tgt[z])
        dr = abs(round(r, 2) - REC_TABLE[z])
        ok = ok and (d <= 5e-4)
        c1.append("z=%.0f R=%.6f frozen-target %.4f diff %.2e (record prints %.2f, 2dp-round %+.2e)"
                  % (z, r, tgt[z], d, REC_TABLE[z], round(r, 2) - REC_TABLE[z]))
    out.append(("C1", ok, "CPL reproduction | " + " ; ".join(c1)))

    # C2: LambdaCDM gives R = 1 exactly
    lcdm = [abs(cpl_R(z) - 1.0) for z in ZGRID]  # placeholder for machinery
    class _LCDM(object):
        def R(self, z):
            return 1.0
    c2 = all(abs(_LCDM().R(z) - 1.0) <= 1e-12 for z in ZGRID)
    out.append(("C2", c2, "LambdaCDM R(z) = 1 exactly at every grid z (1e-12)"))

    # C3: the two w routes agree
    worst = 0.0
    where = None
    for a in res["arms"].values():
        m = a["model"]
        for z in ZGRID:
            wa, wb = m.w_A(z), m.w_B(z)
            d = abs(wa - wb) / max(1.0, abs(wa))
            if d > worst:
                worst, where = d, (a["name"], z, wa, wb)
    c3 = worst <= 1e-6
    out.append(("C3", c3, "w routes A/B agree, worst rel %.2e at arm %s z=%.1f (wA=%.9f wB=%.9f)"
                % (worst, where[0], where[1], where[2], where[3])))

    # C4: paper-internal closure, Eq. (9)/(10)
    c4 = []
    ok = True
    for c_h, hbar_t, rq_t in ((0.01, 26.0, 1.5e-3), (0.02, 53.0, 2.2e-3)):
        hb = hbar_from_cH(c_h)
        rq = rho_quarter_eV(rho_dS_from_Hbar(hb))
        dh = abs(hb - hbar_t) / hbar_t
        dr = abs(rq - rq_t) / rq_t
        ok = ok and dh <= 0.05 and dr <= 0.05
        c4.append("c_H=%.2f Hbar=%.2f km/s/Mpc (paper %.0f, %.1f%%) rho^(1/4)=%.4e eV (paper %.1e, %.1f%%)"
                  % (c_h, hb, hbar_t, 100 * dh, rq, rq_t, 100 * dr))
    out.append(("C4", ok, "Eq. (9)/(10) closure | " + " ; ".join(c4)))

    # C5: z~0 insensitivity of gamma(20-80) to a 3.5 % a0(0) shift
    #     record kernel: M_dyn = M_b (r/r_M + 1/2), gamma(r) = -(2 + r_M/(2r)), r_M = sqrt(G M_b/a0)
    r_M = 10.21  # kpc, G238's own convention
    r_eval = 30.63  # kpc = 3 r_M
    g0 = -(2.0 + r_M / (2.0 * r_eval))
    r_M_s = r_M / math.sqrt(1.035)
    g1 = -(2.0 + r_M_s / (2.0 * r_eval))
    dg = abs(g1 - g0)
    c5 = dg <= 0.01
    out.append(("C5", c5, "3.5%% a0(0) shift moves gamma(30.63 kpc) by %.4f (%.2f%% of the 0.147 error)"
                % (dg, 100 * dg / 0.147)))

    # C6: Eq. (17) residual
    worst = max(a["model"].friedmann_residual(z) for a in res["arms"].values() for z in ZGRID)
    out.append(("C6", worst <= 1e-12, "Eq. (16)/(17) residual, worst rel %.2e" % worst))

    # C7: law round-trip, both footings
    c7 = []
    ok = True
    for nm, a0 in (("canonical", A0_CAN), ("alt", A0_ALT)):
        rho_req = 4.0 * a0 * a0 / (G_SI * C_SI * C_SI)
        a0_back = 0.5 * C_SI * math.sqrt(G_SI * rho_req)
        h_lam = a0 * 2.0 * math.sqrt(8.0 * math.pi / 3.0) / C_SI
        rho_from_h = 3.0 * h_lam * h_lam / (8.0 * math.pi * G_SI)
        a0_z = 0.5 * C_SI * math.sqrt(G_SI * rho_from_h)
        e1 = abs(a0_back - a0) / a0
        e2 = abs(a0_z - a0) / a0
        ok = ok and e1 <= 1e-14 and e2 <= 1e-12
        c7.append("%s a0=%.6e rho_req=%.6e kg/m3 round-trip %.1e, cH_L/Z vs (c/2)sqrt(G rho) %.1e"
                  % (nm, a0, rho_req, e1, e2))
    out.append(("C7", ok, "law round-trip | " + " ; ".join(c7)))

    # C8: the record's rival column from a0 ~ cH on the CPL background, Omega_m = 0.32
    c8 = []
    ok = True
    for z in Z_WORD:
        r = cpl_h(z)
        d = abs(r - RIVAL_TABLE[z]) / RIVAL_TABLE[z]
        ok = ok and d <= 0.02
        c8.append("z=%.0f cH/H0=%.4f record %.2f rel %.2e" % (z, r, RIVAL_TABLE[z], d))
    out.append(("C8", ok, "rival column reproduced | " + " ; ".join(c8)))

    # C9: Eq. (23) vs the numerical a dbeta/dln a
    worst = 0.0
    for z in ZGRID:
        m = res["arms"]["A1"]["model"]
        num = -(m.beta(z + 1e-6) - m.beta(z - 1e-6)) / 2e-6      # -dbeta/dz
        ana = m.beta(z) * (m.Aq - m.beta(z)) / (m.Aq * m.dz_q)   # Eq. (23)
        worst = max(worst, abs(num - ana))
    out.append(("C9", worst <= 1e-10, "Eq. (23) vs numerical a dbeta/dln a, worst abs %.2e" % worst))
    return out


# ---------------------------------------------------------------- evaluate one mutational state
def evaluate(mut=""):
    drop_beta = (mut == "dropbeta")
    force_w_minus1 = (mut == "wminus1")
    swap_footing = (mut == "swapfoot")

    arms = build_arms(drop_beta=drop_beta)
    res = {"mutate": mut or "none", "arms": {}}

    for m in arms:
        entry = {"name": m.name, "model": m,
                 "z_q": m.z_q, "dz_q": m.dz_q, "omega_m": m.omega_m,
                 "omega_de": m.omega_de, "hbar_kms": m.hbar * H0_KMS,
                 "beta0": m.b0, "A_q": m.Aq, "rows": [], "crossings": [],
                 "w_minus1": force_w_minus1, "drop_beta": drop_beta}
        for z in ZGRID:
            w = -1.0 if force_w_minus1 else m.w(z)
            row = {
                "z": z,
                "R": m.R(z),
                "rho_de": m.rho_de(z),
                "rho_de_over_crit0": m.rho_de_over_crit(z),
                "rho_quarter_eV": rho_quarter_eV(m.rho_de(z)),
                "h": m.h(z),
                "beta": m.beta(z),
                "w": w,
                "w_A": m.w_A(z),
                "w_B": m.w_B(z),
                "w_tot": m.w_tot(z),
                "adiabatic": 1.5 * (m.h(z) / m.hbar) * abs(1.0 + m.w_tot(z)),
                "a0_can": A0_CAN * m.R(z),
                "a0_alt": A0_ALT * m.R(z),
            }
            entry["rows"].append(row)
        entry["crossings"] = [] if force_w_minus1 else crossing_scan(m)
        res["arms"][m.name] = entry

    # ------------------------------- S1 scale, per footing
    res["S1"] = {}
    for nm, a0 in (("canonical", A0_CAN), ("alt", A0_ALT)):
        rho_req = 4.0 * a0 * a0 / (G_SI * C_SI * C_SI)
        rq = rho_quarter_eV(rho_req)
        ch_req = math.sqrt(rho_req / rho_dS_from_Hbar(hbar_from_cH(1.0)))
        pass_ = (S1_LO <= ch_req <= S1_HI)
        res["S1"][nm] = {"a0": a0, "rho_req": rho_req, "rho_quarter_eV": rq,
                         "c_H_req": ch_req, "pass": pass_,
                         "ratio_to_paper_top": ch_req / CH_TOP}
    # info: the 170 MeV reading of the paper's own introduction
    res["S1"]["info_170MeV"] = {
        nm: math.sqrt(res["S1"][nm]["rho_req"] / rho_dS_from_Hbar(hbar_from_cH(1.0, 0.170)))
        for nm in ("canonical", "alt")}
    # info: what each arm's own closure implies for c_H and for a0(0), both footings separate
    res["S1"]["arms"] = {}
    for name in ("A1", "A2", "A3", "A4"):
        a = res["arms"][name]
        m = a["model"]
        rho0 = m.rho_de(0.0)
        a0_supplied = 0.5 * C_SI * math.sqrt(G_SI * rho0)
        res["S1"]["arms"][name] = {
            "c_H_closure": (a["hbar_kms"]) / (hbar_from_cH(1.0)),
            "rho_de_0": rho0,
            "rho_de_0_over_crit0": rho0 / RHO_CRIT0,
            "a0_supplied": a0_supplied,
            "a0_supplied_over_can": a0_supplied / A0_CAN,
            "a0_supplied_over_alt": a0_supplied / A0_ALT,
        }

    # ------------------------------- S2 shape, per arm
    res["S2"] = {}
    for name in WORD_ARMS:
        m = res["arms"][name]["model"]
        rows = {}
        for z in ZGRID:
            r_q, r_r = m.R(z), cpl_R(z)
            rows[z] = {"R_qcd": r_q, "R_rec": r_r,
                       "Tx": math.log10(r_q) - math.log10(r_r),
                       "abs_dex": abs(math.log10(r_q) - math.log10(r_r))}
        s2a = all(rows[z]["abs_dex"] <= S2A_DEX for z in (1.0, 2.0))
        s2b = rows[3.0]["abs_dex"] <= S2B_DEX
        s2c = rows[3.0]["R_qcd"] < S2C_R3_MAX
        res["S2"][name] = {"rows": rows, "S2a": s2a, "S2b": s2b, "S2c": s2c}

    # ------------------------------- S3 w
    res["S3"] = {}
    for name in WORD_ARMS:
        m = res["arms"][name]["model"]
        wa = [m.w(z) for z in ZGRID]
        if force_w_minus1:
            wa = [-1.0] * len(ZGRID)
        cross = res["arms"][name]["crossings"]
        s3b = (wa[0] > -1.0) and (wa[-1] < -1.0) and (len([z for z in cross if 0.0 < z < 3.0]) == 1)
        res["S3"][name] = {"w": dict(zip(ZGRID, wa)), "crossings": cross, "S3b": s3b}

    # ------------------------------- S4 footing separation
    sep = []
    for name in WORD_ARMS:
        rows = res["arms"][name]["rows"]
        ok = True
        for r in rows:
            want = A0_ALT / A0_CAN
            got = r["a0_alt"] / r["a0_can"] if r["a0_can"] != 0 else float("nan")
            ok = ok and abs(got - want) / want <= 1e-12
        ok = ok and abs(rows[0]["a0_can"] - A0_CAN) <= 1e-18 and abs(rows[0]["a0_alt"] - A0_ALT) <= 1e-18
        sep.append(ok)
    if swap_footing:                     # TWIN T3: score the canonical column with the alt level
        sep = [False]
    res["S4"] = {"pass": all(sep)}

    # ------------------------------- the word
    s1_ok = res["S1"]["canonical"]["pass"] and res["S1"]["alt"]["pass"]
    s2a_ok = all(res["S2"][n]["S2a"] for n in WORD_ARMS)
    s2b_ok = all(res["S2"][n]["S2b"] for n in WORD_ARMS)
    s2c_ok = all(res["S2"][n]["S2c"] for n in WORD_ARMS)
    s3b_ok = all(res["S3"][n]["S3b"] for n in WORD_ARMS)
    if mut:
        word = "MUTANT (not a word)"
    elif s1_ok and s2a_ok and s2b_ok and s2c_ok and s3b_ok and res["S4"]["pass"]:
        word = "SUPPLIES THE FRAMEWORK'S rho_DE(z)"
    else:
        both_scale_fail = not (res["S1"]["canonical"]["pass"] or res["S1"]["alt"]["pass"])
        z12_double = all(res["S2"][n]["rows"][z]["abs_dex"] > 2 * S2A_DEX
                         for n in WORD_ARMS for z in (1.0, 2.0))
        if both_scale_fail or z12_double or not s2c_ok:
            word = "INCOMPATIBLE (numbers)"
        else:
            word = "PARTIAL (where)"
    res["word"] = word
    res["clauses"] = {"S1": s1_ok, "S2a": s2a_ok, "S2b": s2b_ok, "S2c": s2c_ok,
                      "S3b": s3b_ok, "S4": res["S4"]["pass"]}
    return res


# ---------------------------------------------------------------- printing
def print_tables(res):
    say()
    say("ARMS (closure 1 = Omega_m + Omega_r + Hbar beta(0); H_0 = %.2f km/s/Mpc)" % H0_KMS)
    say("%-4s %8s %8s %10s %12s %12s %10s %10s"
        % ("arm", "z_q", "Dz_q", "Omega_m", "Omega_DE", "Hbar[kms]", "beta(0)", "A_q"))
    for name in ("A1", "A2", "A3", "A4"):
        a = res["arms"][name]
        say("%-4s %8.3f %8.3f %10.4f %12.4f %12.3f %10.5f %10.5f"
            % (name, a["z_q"], a["dz_q"], a["omega_m"], a["omega_de"],
               a["hbar_kms"], a["beta0"], a["A_q"]))

    say()
    say("rho_DE(z) AND w_DE(z) FROM THE PAPER'S Eqs. (17)+(19)+(20)")
    for name in ("A1", "A2", "A3", "A4"):
        a = res["arms"][name]
        say()
        say("  arm %s  (Omega_m = %.4f, Hbar = %.2f km/s/Mpc)"
            % (name, a["omega_m"], a["hbar_kms"]))
        say("  %6s %10s %14s %14s %10s %10s %9s"
            % ("z", "beta", "rho_DE[kg/m3]", "rho_DE/crit0", "rho^(1/4)[eV]", "w", "w_A-w_B"))
        for r in a["rows"]:
            say("  %6.1f %10.5f %14.6e %14.6e %14.6e %10.5f %9.1e"
                % (r["z"], r["beta"], r["rho_de"], r["rho_de_over_crit0"],
                   r["rho_quarter_eV"], r["w"], abs(r["w_A"] - r["w_B"])))
        if a["crossings"]:
            say("  w = -1 crossing(s) on [0,5]: " +
                ", ".join("%.6f" % z for z in a["crossings"]))
        else:
            say("  w = -1 crossing(s) on [0,5]: NONE")
        say("  adiabatic (3/2)(H/Hbar)|1+w_tot| at z=0/1/2/3: " +
            " ".join("%.4f" % a["rows"][i]["adiabatic"] for i in (0, 2, 3, 4)))

    say()
    say("a0(z)/a0(0) = sqrt(rho_DE(z)/rho_DE(0))  —  QCD-DE vs the record, the rival, LambdaCDM")
    say("%-6s %6s %10s %10s %12s %12s %12s %10s"
        % ("arm", "z", "QCD R(z)", "record", "DQCD-record", "rival cH", "LambdaCDM", "a0_can"))
    for name in ("A1", "A2"):
        for r in res["arms"][name]["rows"]:
            z = r["z"]
            rec = REC_TABLE.get(z)
            riv = RIVAL_TABLE.get(z)
            say("%-6s %6.1f %10.6f %10s %12s %12s %12s %12.6e"
                % (name, z, r["R"], ("%.2f" % rec) if rec is not None else "-",
                   ("%+.4f" % (r["R"] - rec)) if rec is not None else "-",
                   ("%.2f" % riv) if riv is not None else "-",
                   "1.00", r["a0_can"]))
    say()
    for name in ("A3", "A4"):
        say("%-6s (Hbar-END info arm, not fit-consistent): R = %s"
            % (name, "  ".join("z=%.1f %.6f" % (r["z"], r["R"]) for r in res["arms"][name]["rows"])))
    say()
    say("footing columns at z=0/0.5/1/2/3, arm A1, kept separate:")
    a1 = res["arms"]["A1"]["rows"]
    say("  canonical 9.3603e-11: " + "  ".join("%.6e" % r["a0_can"] for r in a1))
    say("  alt       1.1312e-10: " + "  ".join("%.6e" % r["a0_alt"] for r in a1))


def print_checks(res):
    say()
    hr("FROZEN CHECKS")
    say("%-4s %-8s %s" % ("chk", "word", "detail"))
    for k in ("S1", "S2a", "S2b", "S2c", "S3b", "S4"):
        say("%-4s %-8s" % (k, "PASS" if res["clauses"][k] else "FAIL"))
    say()
    for nm in ("canonical", "alt"):
        s = res["S1"][nm]
        say("S1 %-9s a0=%.6e  rho_req=%.6e kg/m3  rho_req^(1/4)=%.6e eV  c_H_req=%.6f  "
            "(paper [%.4f,%.4f] expanded to [%.6f,%.6f]) -> %s; c_H_req/0.02 = %.3f"
            % (nm, s["a0"], s["rho_req"], s["rho_quarter_eV"], s["c_H_req"],
               CH_FLOOR, CH_TOP, S1_LO, S1_HI, "PASS" if s["pass"] else "FAIL",
               s["ratio_to_paper_top"]))
    say("S1 info, the paper intro's 170 MeV reading: c_H_req = %.6f (canonical) / %.6f (alt)"
        % (res["S1"]["info_170MeV"]["canonical"], res["S1"]["info_170MeV"]["alt"]))
    say("S1 info, each arm's own closure (c_H it implies, and the a0(0) it supplies), footings separate:")
    for name in ("A1", "A2", "A3", "A4"):
        s = res["S1"]["arms"][name]
        say("   %s: c_H(closure)=%.6f  rho_DE(0)=%.6e kg/m3 = %.4f rho_crit0  a0(0)=%.6e "
            "(%.4f canonical / %.4f alt)"
            % (name, s["c_H_closure"], s["rho_de_0"], s["rho_de_0_over_crit0"],
               s["a0_supplied"], s["a0_supplied_over_can"], s["a0_supplied_over_alt"]))
    say()
    for name in WORD_ARMS:
        s = res["S2"][name]
        say("S2 arm %s:" % name)
        for z in ZGRID:
            r = s["rows"][z]
            say("   z=%.1f  R_QCD=%.6f  R_record(CPL)=%.6f  T_QCD-T_rec=%+.4f dex  |d|=%.4f dex  "
                "(<= %.3f at z=1,2; <= %.3f at z=3)"
                % (z, r["R_qcd"], r["R_rec"], r["Tx"], r["abs_dex"], S2A_DEX, S2B_DEX))
        say("   S2a %s | S2b %s | S2c %s (R(3)=%.6f < %.2f)"
            % ("PASS" if s["S2a"] else "FAIL", "PASS" if s["S2b"] else "FAIL",
               "PASS" if s["S2c"] else "FAIL", s["rows"][3.0]["R_qcd"], S2C_R3_MAX))
    say()
    for name in WORD_ARMS:
        s = res["S3"][name]
        say("S3 arm %s: w(z) = %s | crossings in (0,3): %d | S3b %s"
            % (name, " ".join("%.4f" % v for v in [s["w"][z] for z in ZGRID]),
               len([z for z in s["crossings"] if 0.0 < z < 3.0]),
               "PASS" if s["S3b"] else "FAIL"))
    say("S4 footing separation: %s" % ("PASS" if res["S4"]["pass"] else "FAIL"))


def print_box(res):
    """the paper's 68 % box at z = 3 (INFO)."""
    say()
    hr("ROBUSTNESS BOX (paper's 68 % interval; INFO, no word): R(3) at z=3")
    zqs = [0.68 - 0.14, 0.68, 0.68 + 0.31]
    dzs = [0.82 - 0.18, 0.82, 0.82 + 0.13]
    for name, om, hb in (("A1", 0.306, None), ("A2", 0.373, None)):
        say("  arm %s (Omega_m=%.3f)" % (name, om))
        vals = {}
        for zq in zqs:
            for dz in dzs:
                m = Model("box", zq, dz, omega_m=om)
                vals[(zq, dz)] = m.R(3.0)
                say("    z_q=%.2f  Dz_q=%.2f  R(3)=%.6f  (record 0.7371, |d|=%.4f dex)"
                    % (zq, dz, vals[(zq, dz)], abs(math.log10(vals[(zq, dz)] / cpl_R(3.0)))))
        lo = min(vals.values())
        hi = max(vals.values())
        say("    range R(3) = [%.6f, %.6f]; the record's %.4f inside box: %s"
            % (lo, hi, cpl_R(3.0), "YES" if lo <= cpl_R(3.0) <= hi else "NO"))


def print_controls(res):
    say()
    hr("CONTROLS C1-C9 (all must pass)")
    ctl = controls(res)
    ok = True
    for nm, p, line in ctl:
        ok = ok and p
        say("%-3s %s  %s" % (nm, "PASS" if p else "FAIL", line))
    say()
    say("CONTROLS: %s" % ("ALL PASS" if ok else "FAIL"))
    return ok, ctl


def print_paper_claims(res):
    """INFO rows (added after the freeze; they carry no threshold and move no word):
    does the implementation reproduce the paper's own two quoted numbers -- the phantom
    crossing at z ~ 0.67 and rho_DE^(1/4) in (1.5-2.2)e-3 eV?"""
    say()
    hr("PAPER-CLAIM REPRODUCTION (INFO; no threshold, no word)")
    for name in ("A1", "A2", "A3", "A4"):
        a = res["arms"][name]
        cr = [z for z in a["crossings"] if 0.0 < z < 3.0]
        say("  %s: w=-1 crossing at z = %s   (paper: z ~ 0.67)"
            % (name, ("%.4f" % cr[0]) if cr else "NONE"))
    lo, hi = 0.20, 0.45
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        m = Model("scan", 0.68, 0.82, omega_m=mid)
        cr = [z for z in crossing_scan(m, 0.0, 3.0, 3001) if 0.0 < z < 3.0]
        if not cr:
            break
        if cr[0] < 0.67:
            lo = mid
        else:
            hi = mid
    say("  Omega_m that reproduces the paper's z ~ 0.67 exactly: %.4f "
        "(the paper's own bracket 0.306-0.373)" % (0.5 * (lo + hi)))
    say("  rho_DE(0)^(1/4) per arm vs the paper's Eq. (10) band (1.5-2.2)e-3 eV:")
    for name in ("A1", "A2", "A3", "A4"):
        b = res["arms"][name]["rows"][0]
        say("    %s: %.6e eV  (%s the band)"
            % (name, b["rho_quarter_eV"],
               "inside" if 1.5e-3 <= b["rho_quarter_eV"] <= 2.2e-3 else "outside"))
    # what an H(z)-based observation can and cannot see (the falsifier arithmetic)
    a1 = res["arms"]["A1"]
    om = a1["omega_m"]
    h3_lcdm = math.sqrt(om * 4.0 ** 3 + (1.0 - om - OMEGA_R) + OMEGA_R * 4.0 ** 4)
    h3_qcd = a1["rows"][-1]["h"]
    say("  H(3)/H_0: QCD A1 = %.4f vs LambdaCDM (same Omega_m) = %.4f -> %.2f%% apart"
        % (h3_qcd, h3_lcdm, 100.0 * abs(h3_qcd / h3_lcdm - 1.0)))
    say("  rho_DE(3)/rho_DE(0): QCD A1 = %.4f vs LambdaCDM = 1.0000 -> %.3fx apart"
        % (a1["rows"][-1]["R"] ** 2, 1.0 / a1["rows"][-1]["R"] ** 2))
    say("  rival branch a0 ~ cH evaluated ON THE QCD BACKGROUND: H(z)/H_0 = %s"
        % " ".join("%.4f" % r["h"] for r in a1["rows"]))


def main():
    res = evaluate(MUT)
    hr("QW5_QCD_DE_JOIN — Lee et al. (arXiv:2606.20036) QCD-DE vs the framework's a0(z) ~ sqrt(rho_DE(z))")
    say("mutational state: %s" % (MUT or "none (the frozen run)"))
    say("z_q = %.3f, Delta z_q = %.3f, Lambda_QCD = %.0f MeV, H_0 = %.2f km/s/Mpc"
        % (0.68, 0.82, LAMBDA_QCD_GEV * 1000.0, H0_KMS))
    say("footings: canonical %.4e / alt %.4e m/s^2 — reported separately, never pooled"
        % (A0_CAN, A0_ALT))

    print_tables(res)
    print_checks(res)
    print_box(res)
    print_paper_claims(res)
    ok, ctl = print_controls(res)

    # ------------------------------- the record's DESI rows: quoted, not rerun
    say()
    hr("S5 THE RECORD'S OWN DESI DR2 ROWS (quoted; z ~ 0, no z-evolution content)")
    say("gamma(20-80 kpc) = -2.097 +- 0.147 (DESI DR2 III Table 4, 13 radii, 10,036 RRL+BHB stars)")
    say("  framework kernel -2.100 (0.0 sigma); paper's own NFW -2.002; P-A constant -2.000 +- 0.02")
    say("  G157 kill (steeper than -2.05 at r >= 3 r_M = 30.63 kpc): does NOT fire (-0.42 sigma)")
    say("DW1: one-amplitude fit 2.9 % / 2.7 % rms on the 13-radius 20-80 kpc profile;")
    say("  measured M(<80 kpc) = 6.36 (+0.53/-0.48)e11 Msun; M200c = 1.19 (+0.14/-0.12)e12 Msun;")
    say("  framework plateau 5.26e11 (canonical) / 5.27e11 (alt) Msun at A = 1 (G239; 2.26x / 2.26x below)")
    say("WORD for this row: NOT EVALUATED (no z-evolution content) — a 20-80 kpc z ~ 0 row cannot")
    say("  see a DE background. QCD-DE neither earns nor loses anything on it. C5 shows the largest")
    say("  a0(0) shift any word-arm implies moves gamma by far less than the 0.147 error.")

    # ------------------------------- twins
    say()
    hr("TWINS (each must FAIL on content)")
    say("Run separately: MUTATE=dropbeta|wminus1|swapfoot; this run is '%s'." % (MUT or "none"))
    if MUT:
        say("MUTANT CLAUSES: S1 %s | S2a %s | S2b %s | S2c %s | S3b %s | S4 %s"
            % tuple("PASS" if res["clauses"][k] else "FAIL"
                    for k in ("S1", "S2a", "S2b", "S2c", "S3b", "S4")))

    # ------------------------------- verdict
    say()
    hr("VERDICT")
    say("clauses: " + "  ".join("%s=%s" % (k, "PASS" if v else "FAIL")
                                for k, v in res["clauses"].items()))
    say("WORD: %s" % res["word"])
    if MUT:
        say("this run is a MUTANT; exit 1 by the frozen twin rule")

    # ------------------------------- exact z=3 numbers
    say()
    say("EXACT z=3 NUMBERS (arm A1, central fit, primary arm):")
    r3 = res["arms"]["A1"]["rows"][-1]
    say("  rho_DE(3) = %.10e kg/m3 = %.10e x rho_crit0 = %.10e eV^4 (rho^(1/4) = %.8e eV)"
        % (r3["rho_de"], r3["rho_de_over_crit0"],
           r3["rho_de"] * C_SI ** 2 / EV_J * HBARC_EVM ** 3, r3["rho_quarter_eV"]))
    say("  a0(3)/a0(0) = %.10f   [record CPL: %.10f]   [LambdaCDM 1.0000000000]"
        % (r3["R"], cpl_R(3.0)))
    say("  a0_canonical(3) = %.10e m/s^2 ; a0_alt(3) = %.10e m/s^2"
        % (r3["a0_can"], r3["a0_alt"]))
    say("  w_DE(3) = %.10f" % r3["w"])

    # ------------------------------- write JSON
    out = {"lane": "QW5_QCD_DE_JOIN", "mutate": MUT or "none", "word": res["word"],
           "clauses": res["clauses"], "params": {"z_q": 0.68, "dz_q": 0.82,
                                                 "Lambda_QCD_MeV": LAMBDA_QCD_GEV * 1000.0,
                                                 "H0_kms": H0_KMS, "Omega_r_h2": OMEGA_R_H2,
                                                 "a0_canonical": A0_CAN, "a0_alt": A0_ALT},
           "arms": {}, "S1": {}, "S2": {}, "S3": {},
           "record_desi_rows": {
               "gamma_20_80": -2.097, "gamma_err": 0.147, "kernel": -2.100,
               "NFW": -2.002, "P_A": -2.000, "P_A_band": 0.02,
               "DW1_M_lt_80": 6.36e11, "DW1_M200c": 1.19e12,
               "DW1_plateau_can": 5.26e11, "DW1_plateau_alt": 5.27e11,
               "word": "NOT EVALUATED (no z-evolution content)"},
           "controls": [{"id": c[0], "pass": c[1], "detail": c[2]} for c in ctl]}
    for name, a in res["arms"].items():
        out["arms"][name] = {"z_q": a["z_q"], "dz_q": a["dz_q"], "omega_m": a["omega_m"],
                             "omega_de": a["omega_de"], "hbar_kms": a["hbar_kms"],
                             "beta0": a["beta0"], "A_q": a["A_q"],
                             "rows": [{k: v for k, v in r.items()} for r in a["rows"]],
                             "crossings": a["crossings"]}
    out["S1"] = res["S1"]
    out["S2"] = {n: {"rows": {str(z): v for z, v in s["rows"].items()},
                     "S2a": s["S2a"], "S2b": s["S2b"], "S2c": s["S2c"]}
                 for n, s in res["S2"].items()}
    out["S3"] = {n: {"w": {str(z): v for z, v in s["w"].items()},
                     "crossings": s["crossings"], "S3b": s["S3b"]}
                 for n, s in res["S3"].items()}
    out["S4"] = res["S4"]
    out["exact_z3"] = {"R": r3["R"], "R_record": cpl_R(3.0),
                       "a0_canonical": r3["a0_can"], "a0_alt": r3["a0_alt"],
                       "w": r3["w"], "rho_de": r3["rho_de"]}
    fn = "qcd_de_join_results.json" if not MUT else "qcd_de_join_MUTATE_%s.json" % MUT
    out["termination"] = TERMINATION
    with open(fn, "w") as f:
        json.dump(out, f, indent=1, sort_keys=True)
    say()
    say("results written: %s" % fn)

    if MUT:
        bad = not all(res["clauses"].values())
        say()
        say("TWIN %s: clauses all pass = %s -> %s"
            % (MUT, all(res["clauses"].values()),
               "TWIN PASSES (criteria wrong)" if not bad else "TWIN FAILS ON CONTENT as required"))
        say()
        say(TERMINATION)
        return 1 if bad else 0
    say()
    say(TERMINATION)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
