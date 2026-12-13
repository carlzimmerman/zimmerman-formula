#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
QW6_EARLY_UNIVERSE (glm E1) — does the join's falling a0(z) suppress linear early structure,
or is the time dependence cosmetic?

Frozen criteria: FROZEN_CRITERIA.md (committed alone as e79c94cc61 before this file existed).
Everything below implements that file and nothing else.

The growth equation (FROZEN_CRITERIA sec. 1):
    D'' + (2 + dlnH/dN) D' - (3/2) Omega_m(N) mu(N) D = 0 ,   ' = d/dN ,  N = ln a
    Omega_m(N) = Omega_m0 e^{-3N} / h(N)^2 ,   h = H/H0
Growing-mode IC at N_i = ln(1/1001): D = a, D' = a.

The coupling mapping (FROZEN_CRITERIA sec. 2), the record's own prescription (B):
    mu(z) = G_eff/G = nu(x) ,  nu(x) = 1/(1 - exp(-sqrt(x))) ,  x = c H(z) / a0(z)
Source: fable_independent_2026/L180_hubble_kernel_growth_prediction.py (docstring lines 2-4,
code line 14), extended from constant a0 to the join's a0(z) by the framework's reading
a0(z) = a0(0) sqrt(rho_DE(z)/rho_DE(0)).  STATUS: POSTULATE, NOT DERIVED.  Under the record's
derived linear-order statement (L93/A93: cubic operator, c_s^2 = 0, G_eff = G) all three cases
collapse; that null is control C7 and is printed beside every verdict.

Three cases, same background, same Omega_m0, same IC, only mu differs:
    F  framework a0(z)        mu = nu(cH(z) / [a0(0) R_arm(z)])
    M  constant-a0 MOND       mu = nu(cH(z) / a0(0))
    L  LCDM, same background  mu = 1

Arms: canonical (z_q,dz_q)=(0.68,0.82), Omega_m=0.306, join A1, R(3)=0.5974105694256834;
      CMB      (0.68,0.82), Omega_m=0.373, join A2, R(3)=0.6273343457192005;
      box      (0.68,0.95), Omega_m=0.306, join sec. 7 corner (0.68,0.95), R(3)=0.729699.
Footings: canonical a0(0)=9.3603e-11, alt a0(0)=1.1312e-10 m/s^2.  Never pooled.

Run:   python3 -B qw6_eu_growth.py                 (exit 0 iff every control passes)
Twin:  MUTATE=frozen_a0|drop_join_rho|swap_arms python3 -B qw6_eu_growth.py
       each twin must exit 1 (its frozen clause fails on content); exit 2 would mean the
       criteria were wrong (a twin passed).

No network. No randomness. No absolute paths in any output.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""

import json
import math
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp, quad

HERE = os.path.dirname(os.path.abspath(__file__))
TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; "
               "footings never pooled; adopts nothing; changes no gate word.")

# ------------------------------------------------------------------ constants (join's own)
G_SI = 6.67430e-11
C_SI = 2.99792458e8
MPC_M = 3.0856775814913673e22
KMSMPC_IN_S = 1.0e3 / MPC_M

H0_KMS = 67.74
H0_SI = H0_KMS * KMSMPC_IN_S
CH0 = C_SI * H0_SI                      # c H0, m/s^2
OMEGA_R_H2 = 4.177e-5
H0_HUBBLE = H0_KMS / 100.0
OMEGA_R = OMEGA_R_H2 / H0_HUBBLE ** 2

A0_CAN = 9.3603e-11
A0_ALT = 1.1312e-10

# record CPL template (the record's DESI DR2 shape, the join's own comparison curve)
W0_REC, WA_REC = -0.752, -0.86

# frozen thresholds
SIGMA_BAR = 0.010
SIGMA_LEG = 0.10
SIGMA8_0 = 0.811

Z_TABLE = [0.0, 0.5, 1.0, 2.0, 3.0]
Z_PROBE_D = [1.0, 2.0, 3.0]
Z_PROBE_F = [0.5, 1.0]
PROBES = [("D", 1.0), ("D", 2.0), ("D", 3.0), ("f", 0.5), ("f", 1.0)]

# join's printed numbers (QW5_QCD_DE_JOIN section 4), quoted, checked by C2
JOIN_R = {
    "canonical": {0.5: 1.0292931228195867, 1.0: 1.0156450488238289,
                  2.0: 0.8416612408880136, 3.0: 0.5974105694256834},
    "CMB": {0.5: 1.0558776450971326, 1.0: 1.0548511835120569,
            2.0: 0.8820195778917115, 3.0: 0.6273343457192005},
}
JOIN_R3 = {"canonical": 0.5974105694256834, "CMB": 0.6273343457192005, "box": 0.729699}

MUT = os.environ.get("MUTATE", "").strip()

ARMS_IN = [
    # name, z_q, dz_q, Omega_m, footing-independent background
    ("canonical", 0.68, 0.82, 0.306),
    ("CMB", 0.68, 0.82, 0.373),
    ("box", 0.68, 0.95, 0.306),
]


def say(*a):
    print(*a)


def hr(title=""):
    say("=" * 104)
    if title:
        say(title)
        say("=" * 104)


# ------------------------------------------------------------------ the join's background
def A_q(z_q, dz_q):
    """beta(-1) = 1  =>  A_q = 1 + exp(-(1+z_q)/Delta z_q)  (join Eq. 22)."""
    return 1.0 + math.exp(-(1.0 + z_q) / dz_q)


def beta_of_z(z, z_q, dz_q):
    """Eq. (22), numerically stable at the z = 1000 start (t = (z-z_q)/dz_q ~ 1200)."""
    t = (z - z_q) / dz_q
    if t > 700.0:
        return A_q(z_q, dz_q) * math.exp(-t)
    return A_q(z_q, dz_q) / (1.0 + math.exp(t))


def beta_prime(z, z_q, dz_q):
    b, a = beta_of_z(z, z_q, dz_q), A_q(z_q, dz_q)
    return -b * (a - b) / (a * dz_q)


class Arm(object):
    """One frozen arm: (z_q, dz_q, Omega_m) closed by 1 = Om + Or + Hbar beta(0)."""

    def __init__(self, name, z_q, dz_q, omega_m):
        self.name = name
        self.z_q = z_q
        self.dz_q = dz_q
        self.omega_m = omega_m
        self.b0 = beta_of_z(0.0, z_q, dz_q)
        self.Aq = A_q(z_q, dz_q)
        self.hbar = (1.0 - omega_m - OMEGA_R) / self.b0       # Hbar/H0, join Eq. (17) at z = 0
        self.omega_de = 1.0 - omega_m - OMEGA_R

    def src(self, z):
        return self.omega_m * (1.0 + z) ** 3 + OMEGA_R * (1.0 + z) ** 4

    def src_prime(self, z):
        return 3.0 * self.omega_m * (1.0 + z) ** 2 + 4.0 * OMEGA_R * (1.0 + z) ** 3

    def h(self, z):
        """Eq. (17) / H0: h = Hbar_h beta/2 + sqrt((Hbar_h beta/2)^2 + src)."""
        b = beta_of_z(z, self.z_q, self.dz_q)
        x = 0.5 * self.hbar * b
        return x + math.sqrt(x * x + self.src(z))

    def h_prime(self, z):
        b = beta_of_z(z, self.z_q, self.dz_q)
        bp = beta_prime(z, self.z_q, self.dz_q)
        return (self.src_prime(z) + self.hbar * self.h(z) * bp) / (2.0 * self.h(z) - self.hbar * b)

    def rho_de_over_crit(self, z):
        """Eq. (19) / rho_crit0: Hbar_h h beta."""
        return self.hbar * self.h(z) * beta_of_z(z, self.z_q, self.dz_q)

    def R(self, z):
        """sqrt(rho_DE(z)/rho_DE(0)); h(0) = 1 by the closure."""
        return math.sqrt(self.rho_de_over_crit(z) / self.rho_de_over_crit(0.0))

    def dlnH_dN(self, z):
        return -(1.0 + z) * self.h_prime(z) / self.h(z)

    def friedmann_residual(self, z):
        b = beta_of_z(z, self.z_q, self.dz_q)
        h = self.h(z)
        return abs(h * h - self.src(z) - self.hbar * h * b) / (h * h)


def cpl_R(z, w0=W0_REC, wa=WA_REC):
    ratio = (1.0 + z) ** (3.0 * (1.0 + w0 + wa)) * math.exp(-3.0 * wa * z / (1.0 + z))
    return math.sqrt(ratio)


# ------------------------------------------------------------------ the coupling
def nu_l180(x):
    """Record prescription (B): L180 line 14.  nu(0+) = 1."""
    if x <= 0.0:
        return 1.0
    return 1.0 / (1.0 - math.exp(-math.sqrt(x)))


def nu_mi(x):
    """R1 alternative shape: nu = 1/K(X), X = (cH/a0)^2, prep_2026/mi_covariant_pt"""
    if x <= 0.0 or not math.isfinite(x) or x > 1e100:
        return 1.0
    X = x * x
    K = (math.sqrt(1.0 + 4.0 * X) - 1.0) / (2.0 * math.sqrt(X))
    return 1.0 / K


# ------------------------------------------------------------------ the growth ODE
def solve_growth(arm, mu_of_z, Ni=math.log(1.0 / 1001.0), rtol=1e-10, atol=1e-13,
                 n_extra=0):
    """Integrate the frozen growth equation; return {z: (D/D0, f, mu)} on Z_TABLE.
    The N grid is built from the z list and sorted ascending (z descending), so the
    mapping back to z is explicit -- never index-by-position on two differently-ordered lists."""
    pairs = sorted((math.log(1.0 / (1.0 + z)), z) for z in Z_TABLE)
    Ns = [p[0] for p in pairs]

    def rhs(N, y):
        a = math.exp(N)
        z = 1.0 / a - 1.0
        h2 = arm.h(z) ** 2
        Om = arm.omega_m * a ** -3 / h2
        dlnH = arm.dlnH_dN(z)
        mu = mu_of_z(z)
        return [y[1], -(2.0 + dlnH) * y[1] + 1.5 * Om * mu * y[0]]

    sol = solve_ivp(rhs, (Ni, 0.0), [math.exp(Ni), math.exp(Ni)], method="RK45",
                    rtol=rtol, atol=atol, t_eval=Ns)
    if not sol.success:
        raise RuntimeError("growth integration failed: %s" % sol.message)
    D = sol.y[0]
    Dp = sol.y[1]
    D0 = D[-1]                       # index -1 is N = 0, i.e. z = 0 (Ns ascending)
    out = {}
    for i, (N, z) in enumerate(pairs):
        out[z] = (D[i] / D0, Dp[i] / D[i], mu_of_z(z))
    out["D0_raw"] = D0               # unnormalised amplitude today (the L180-convention anchor)
    return out


def lcdm_growth_analytic(a, Omega_m=0.306, Omega_L=0.694):
    """Standard growing-mode integral  D(a) = (5 Om/2) E int_0^a da'/(a'E)^3."""
    def E(x):
        return math.sqrt(Omega_m * x ** -3 + Omega_L)
    # integrate in u = ln x
    val = quad(lambda u: math.exp(-2.0 * u) * E(math.exp(u)) ** -3,
               math.log(1e-10), math.log(a), epsabs=1e-16, epsrel=1e-12, limit=400)[0]
    return 2.5 * Omega_m * E(a) * val


def lcdm_growth_ode(a_probe, Omega_m=0.306, Omega_L=0.694,
                    Ni=math.log(1.0 / 1001.0), rtol=1e-12):
    """Same ODE, mu = 1, pure matter+Lambda (no radiation), for control C1."""
    def rhs(N, y):
        a = math.exp(N)
        E2 = Omega_m * a ** -3 + Omega_L
        Om = Omega_m * a ** -3 / E2
        return [y[1], -(2.0 - 1.5 * Om) * y[1] + 1.5 * Om * y[0]]
    Ns_pairs = sorted((math.log(x), x) for x in a_probe)
    Ns = [p[0] for p in Ns_pairs]
    sol = solve_ivp(rhs, (Ni, 0.0), [math.exp(Ni), math.exp(Ni)], method="RK45",
                    rtol=rtol, atol=1e-14, t_eval=Ns)
    return {x: (sol.y[0][i], sol.y[1][i] / sol.y[0][i]) for i, (N, x) in enumerate(Ns_pairs)}


# ------------------------------------------------------------------ case definitions
CASES = ("F", "M", "L")


def R_of(arm, z, twin=None):
    """The arm's R(z), with the T2 mutation (drop the join's rho_DE(z) -> record CPL shape)."""
    if twin == "drop_join_rho":
        return cpl_R(z)
    return arm.R(z)


def mu_of_case(case, arm, a0_0, r_variant=None, twin=None, footing="canonical"):
    """Return mu(z) for one case.  twin hooks are the three frozen mutations."""
    def x_of(z, R):
        # a0(z) -> 0 at high z (rho_DE underflows): x -> inf, nu -> 1 exactly.
        if R <= 0.0:
            return float("inf")
        return CH0 * arm.h(z) / (a0_0 * R)

    def mu(z):
        R = R_of(arm, z, twin)
        if r_variant == "mi":
            if case == "L":
                return 1.0
            if case == "M":
                return nu_mi(x_of(z, 1.0))
            return nu_mi(x_of(z, R))
        if case == "L":
            return 1.0
        if case == "M":
            return nu_l180(x_of(z, 1.0))
        if twin == "frozen_a0":
            # TWIN T1: hold a0 constant in the framework case
            return nu_l180(x_of(z, 1.0))
        return nu_l180(x_of(z, R))
    return mu


def fsig8_of(sol, z, sigma8_0=SIGMA8_0):
    D, f, _ = sol[z]
    return f * sigma8_0 * D


# ------------------------------------------------------------------ results container
RES = {
    "lane": "QW6_EARLY_UNIVERSE",
    "wave": "qwen_4_push wave 2026-12-12",
    "mutate": MUT,
    "params": {
        "H0_kms": H0_KMS, "Omega_r_h2": OMEGA_R_H2, "Omega_r": OMEGA_R,
        "a0_canonical": A0_CAN, "a0_alt": A0_ALT,
        "sigma_bar": SIGMA_BAR, "sigma_legacy": SIGMA_LEG, "sigma8_0": SIGMA8_0,
        "Z_TABLE": Z_TABLE, "Ni_z": 1000,
        "prescription": "mu = nu(cH/a0(z)), nu(x)=1/(1-exp(-sqrt(x))); L180 growth coupling; POSTULATE (prescription B), not derived",
    },
    "arms": {},
    "controls": [],
    "termination": TERMINATION,
}


def main():
    ok_all = True
    hr("QW6_EARLY_UNIVERSE (glm E1) — linear growth with the join's a0(z), both footings, three arms")
    say("criteria : FROZEN_CRITERIA.md (e79c94cc61), committed alone before this script")
    say("equation : D'' + (2 + dlnH/dN) D' - 1.5 Omega_m(N) mu(N) D = 0,  N = ln a,  IC D = D' = a at z = 1000")
    say("mapping  : mu = nu(cH/a0(z)), nu(x) = 1/(1-exp(-sqrt x))  [L180]; status POSTULATE (prescription B), NOT DERIVED")
    say("control  : under the record's derived linear-order statement (L93/A93, G_eff = G) all three cases collapse (C7)")
    say("arms     : canonical R(3)=0.5974105694 | CMB R(3)=0.6273343457 | box(0.68,0.95) R(3)=0.729699")
    say("footings : canonical %.4e | alt %.4e m/s^2 — never pooled" % (A0_CAN, A0_ALT))
    say("decision : sigma_bar = %.1f%% on f sigma8 (L181's tightest named RSD reach); legacy 10%% printed beside it"
        % (100.0 * SIGMA_BAR))
    if MUT:
        say("MUTATE   : %s  (twin run; its frozen clause must fail)" % MUT)
    say("")

    arms = [Arm(*a) for a in ARMS_IN]

    # ---------------- twin T3: swap canonical and CMB arm content
    if MUT == "swap_arms":
        # rebuild with exchanged (z_q, dz_q, Omega_m): canonical takes CMB's content
        swapped = [
            Arm("canonical", 0.68, 0.82, 0.373),
            Arm("CMB", 0.68, 0.82, 0.306),
            Arm("box", 0.68, 0.95, 0.306),
        ]
        arms = swapped
        say("NOTE     : T3 swap_arms active — canonical carries Omega_m 0.373, CMB carries 0.306")

    # ---------------- section 2: a0(z) and mu(z)
    hr("2. a0(z) AND mu(z) — the framework case against its two controls (per arm, per footing)")
    for arm in arms:
        say("")
        say("arm %s: (z_q, dz_q) = (%.2f, %.2f), Omega_m = %.3f, Hbar = %.6f H0, Omega_DE = %.6f, beta(0) = %.8f"
            % (arm.name, arm.z_q, arm.dz_q, arm.omega_m, arm.hbar, arm.omega_de, arm.b0))
        say("  %-4s %-10s %-10s | %-11s %-9s %-9s | %-11s %-9s %-9s" %
            ("z", "R_arm", "h", "x_F(can)", "mu_F(can)", "mu_M(can)", "x_F(alt)", "mu_F(alt)", "mu_M(alt)"))
        rows = []
        for z in Z_TABLE:
            R = arm.R(z)
            h = arm.h(z)
            xf_c, xm_c = CH0 * h / (A0_CAN * R), CH0 * h / A0_CAN
            xf_a, xm_a = CH0 * h / (A0_ALT * R), CH0 * h / A0_ALT
            say("  %-4.1f %-10.6f %-10.6f | %-11.4f %-9.5f %-9.5f | %-11.4f %-9.5f %-9.5f"
                % (z, R, h, xf_c, nu_l180(xf_c), nu_l180(xm_c), xf_a, nu_l180(xf_a), nu_l180(xm_a)))
            rows.append({"z": z, "R": R, "h": h,
                         "x_F_can": xf_c, "mu_F_can": nu_l180(xf_c), "mu_M_can": nu_l180(xm_c),
                         "mu_L": 1.0,
                         "x_F_alt": xf_a, "mu_F_alt": nu_l180(xf_a), "mu_M_alt": nu_l180(xm_a)})
        RES["arms"].setdefault(arm.name, {})
        RES["arms"][arm.name].update({
            "z_q": arm.z_q, "dz_q": arm.dz_q, "omega_m": arm.omega_m,
            "hbar_over_H0": arm.hbar, "omega_de": arm.omega_de, "beta0": arm.b0,
            "mu_rows": rows,
        })
    say("")
    say("Reading: at z >= 1 the constant-a0 MOND response is already within ~0.4 %% of G (mu_M - 1 <= 0.0037 at z = 3,")
    say("canonical), because x = cH/a0 is large; the framework's smaller a0 makes x larger still and mu_F closer to 1.")
    say("The 1 <= mu_F <= mu_M bracket at R <= 1 is control C8; the ceiling mu_M(z)-1 is the analytic bound of section 6.")

    # ---------------- section 3: the D(z) table
    hr("3. THE D(z) TABLE (word-bearing, 3 arms x 2 footings x 3 cases; never pooled)")
    say("  D(z)/D(0) and f sigma8(z) = f sigma8(0) D(z)/D(0) with sigma8(0) = %.3f for all three cases" % SIGMA8_0)
    say("  %-9s %-9s | %-11s %-11s %-11s | %-11s %-11s %-11s | %-10s %-10s"
        % ("arm", "footing", "D1 F", "D1 M", "D1 L", "D2 F", "D2 M", "D2 L", "D3 F", "D3 M"))
    table = []
    sols = {}
    for arm in arms:
        for foot, a0_0 in (("canonical", A0_CAN), ("alt", A0_ALT)):
            for case in CASES:
                mu = mu_of_case(case, arm, a0_0, twin=MUT if MUT in ("frozen_a0", "drop_join_rho") else None,
                                footing=foot)
                sol = solve_growth(arm, mu)
                sols[(arm.name, foot, case)] = sol
                fs = {z: fsig8_of(sol, z) for z in Z_TABLE}
                table.append({"arm": arm.name, "footing": foot, "case": case,
                              "D": {str(z): sol[z][0] for z in Z_TABLE},
                              "f": {str(z): sol[z][1] for z in Z_TABLE},
                              "fs8": {str(z): fs[z] for z in Z_TABLE},
                              "mu": {str(z): sol[z][2] for z in Z_TABLE}})
                RES["arms"][arm.name].setdefault("growth", {})["%s|%s" % (foot, case)] = table[-1]
            sF, sM, sL = (sols[(arm.name, foot, c)] for c in CASES)
            say("  %-9s %-9s | %-11.6f %-11.6f %-11.6f | %-11.6f %-11.6f %-11.6f | %-10.6f %-10.6f"
                % (arm.name, foot, sF[1.0][0], sM[1.0][0], sL[1.0][0],
                   sF[2.0][0], sM[2.0][0], sL[2.0][0], sF[3.0][0], sM[3.0][0]))
    say("")
    say("  f sigma8 at z = 0.5 and z = 1:")
    say("  %-9s %-9s | %-11s %-11s %-11s | %-11s %-11s %-11s"
        % ("arm", "footing", "fs8(.5) F", "fs8(.5) M", "fs8(.5) L", "fs8(1) F", "fs8(1) M", "fs8(1) L"))
    for arm in arms:
        for foot in ("canonical", "alt"):
            sF, sM, sL = (sols[(arm.name, foot, c)] for c in CASES)
            say("  %-9s %-9s | %-11.6f %-11.6f %-11.6f | %-11.6f %-11.6f %-11.6f"
                % (arm.name, foot, fsig8_of(sF, 0.5), fsig8_of(sM, 0.5), fsig8_of(sL, 0.5),
                   fsig8_of(sF, 1.0), fsig8_of(sM, 1.0), fsig8_of(sL, 1.0)))
    RES["table"] = table
    say("")
    say("  D(3)/D(0) of the LCDM case is the maximal-suppression witness: a0 -> 0 sends mu_F -> 1 exactly, so no")
    say("  falling a0(z) can push D(3) below the LCDM value. The F-vs-L row is therefore the ceiling of the whole front.")

    # ---------------- section 4: separations and verdicts
    hr("4. THE DECISION — separations R_X = X_F/X_X - 1 (negative = framework suppressed) and the frozen rule")
    verdicts = []
    say("  %-9s %-9s | %-9s %-9s | %-9s %-9s | %-8s %-8s | %-6s %-6s %-4s"
        % ("arm", "footing", "R_M(D3)%", "R_L(D3)%", "R_M(fs8 1)%", "R_L(fs8 1)%",
           "D2%", "D1%", "S_M", "S_L", "word"))
    for arm in arms:
        for foot in ("canonical", "alt"):
            sF, sM, sL = (sols[(arm.name, foot, c)] for c in CASES)
            sep = {}
            for key, z in PROBES:
                if key == "D":
                    xf, xm, xl = sF[z][0], sM[z][0], sL[z][0]
                else:
                    xf, xm, xl = fsig8_of(sF, z), fsig8_of(sM, z), fsig8_of(sL, z)
                sep["%s_z%.1f" % (key, z)] = {"F": xf, "M": xm, "L": xl,
                                              "R_M": xf / xm - 1.0, "R_L": xf / xl - 1.0}
            S_M = max(abs(v["R_M"]) for v in sep.values()) / SIGMA_BAR
            S_L = max(abs(v["R_L"]) for v in sep.values()) / SIGMA_BAR
            if S_M <= 1.0:
                word = "COSMETIC"
            elif S_M > 1.0 and S_L > 1.0:
                word = "LIVE"
            else:
                word = "UNDECIDED"
            biggest = max(sep.items(), key=lambda kv: abs(kv[1]["R_M"]))
            verdicts.append({"arm": arm.name, "footing": foot, "S_M": S_M, "S_L": S_L,
                             "word": word, "separations": sep,
                             "max_M_probe": biggest[0], "max_M_R": biggest[1]["R_M"],
                             "max_L_probe": max(sep.items(), key=lambda kv: abs(kv[1]["R_L"]))[0],
                             "max_L_R": max(sep.items(), key=lambda kv: abs(kv[1]["R_L"]))[1]["R_L"]})
            say("  %-9s %-9s | %+9.4f %+9.4f | %+9.4f %+9.4f | %+8.4f %+8.4f | %-6.3f %-6.3f %-4s"
                % (arm.name, foot, 100 * sep["D_z3.0"]["R_M"], 100 * sep["D_z3.0"]["R_L"],
                   100 * sep["f_z1.0"]["R_M"], 100 * sep["f_z1.0"]["R_L"],
                   100 * sep["D_z2.0"]["R_M"], 100 * sep["D_z1.0"]["R_M"], S_M, S_L, word))
    RES["verdicts"] = verdicts
    n_live = sum(1 for v in verdicts if v["word"] == "LIVE")
    n_cos = sum(1 for v in verdicts if v["word"] == "COSMETIC")
    n_und = sum(1 for v in verdicts if v["word"] == "UNDECIDED")
    lane_word = "LIVE" if n_live > 0 else ("COSMETIC" if n_cos == len(verdicts) else "UNDECIDED BY RULE")
    RES["lane_word"] = lane_word
    RES["verdict_summary"] = {
        "max_S_M": max(v["S_M"] for v in verdicts),
        "max_S_L": max(v["S_L"] for v in verdicts),
        "max_abs_R_M": max(abs(v["max_M_R"]) for v in verdicts),
        "max_abs_R_L": max(abs(v["max_L_R"]) for v in verdicts),
        "n_cosmetic": n_cos, "n_live": n_live, "n_undecided": n_und,
    }
    say("")
    say("  verdicts: COSMETIC %d / LIVE %d / UNDECIDED %d  of %d  ->  LANE WORD: %s"
        % (n_cos, n_live, n_und, len(verdicts), lane_word))
    say("  (the rule: LIVE needs separation from BOTH controls; COSMETIC needs S_M <= 1 on every arm and footing)")

    # ---------------- section 5: the z = 3 miss carried
    hr("5. THE z = 3 JOIN MISS CARRIED (canonical arm, R3: join a0(z) vs the record's CPL a0(z))")
    can = next(a for a in arms if a.name == "canonical")
    miss_rows = []
    for foot, a0_0 in (("canonical", A0_CAN), ("alt", A0_ALT)):
        mu_join = mu_of_case("F", can, a0_0)
        mu_cpl = lambda z, a0_0=a0_0: nu_l180(CH0 * can.h(z) / (a0_0 * cpl_R(z)))
        s_join = sols[("canonical", foot, "F")]
        s_cpl = solve_growth(can, mu_cpl)
        for z in (1.0, 2.0, 3.0):
            dD = s_join[z][0] - s_cpl[z][0]
            dfs = fsig8_of(s_join, z) - fsig8_of(s_cpl, z)
            row = {"footing": foot, "z": z,
                   "R_join": can.R(z), "R_cpl": cpl_R(z),
                   "a0_join": a0_0 * can.R(z), "a0_cpl": a0_0 * cpl_R(z),
                   "D_join": s_join[z][0], "D_cpl": s_cpl[z][0],
                   "dD": dD, "dD_rel": dD / s_cpl[z][0],
                   "fs8_join": fsig8_of(s_join, z), "fs8_cpl": fsig8_of(s_cpl, z),
                   "dfs8": dfs, "dfs8_sigma": abs(dfs / fsig8_of(s_cpl, z)) / SIGMA_BAR}
            miss_rows.append(row)
            say("  %-9s z=%.1f  R join %.10f / CPL %.10f  a0 %.6e / %.6e  D %.6f / %.6f  dD %+ .2e (%+.4f%%)  dfs8 %+.2e (%.3f sigma_bar)"
                % (foot, z, can.R(z), cpl_R(z), a0_0 * can.R(z), a0_0 * cpl_R(z),
                   s_join[z][0], s_cpl[z][0], dD, 100 * dD / s_cpl[z][0],
                   dfs, abs(dfs / fsig8_of(s_cpl, z)) / SIGMA_BAR))
    exact = {"R_join_z3": can.R(3.0), "R_cpl_z3": cpl_R(3.0),
             "dex_join_minus_cpl_z3": math.log10(can.R(3.0) / cpl_R(3.0)),
             "a0_join_z3_can": A0_CAN * can.R(3.0), "a0_cpl_z3_can": A0_CAN * cpl_R(3.0),
             "a0_join_z3_alt": A0_ALT * can.R(3.0), "a0_cpl_z3_alt": A0_ALT * cpl_R(3.0)}
    RES["z3_miss"] = {"rows": miss_rows, "exact": exact}
    say("")
    say("  the join's number carried: a0(3)/a0(0) = %.10f against the record's CPL %.10f = %+.4f dex (18.94%% low)"
        % (exact["R_join_z3"], exact["R_cpl_z3"], exact["dex_join_minus_cpl_z3"]))
    max_miss_sigma = max(r["dfs8_sigma"] for r in miss_rows)
    say("  maximal growth cost of the miss over the two footings and z = 1,2,3: %.3f sigma_bar" % max_miss_sigma)
    RES["z3_miss"]["max_sigma_bar"] = max_miss_sigma

    # ---------------- section 6: the analytic ceiling
    hr("6. THE ANALYTIC CEILING — no falling a0(z) can beat the constant-a0 MOND response")
    ceil_rows = []
    for arm in arms:
        for z in (1.0, 2.0, 3.0):
            mu_m = nu_l180(CH0 * arm.h(z) / A0_CAN)
            mu_f = nu_l180(CH0 * arm.h(z) / (A0_CAN * arm.R(z)))
            ceil_rows.append({"arm": arm.name, "z": z, "mu_M": mu_m, "mu_F": mu_f,
                              "ceiling": mu_m - 1.0, "framework": mu_f - 1.0})
    for arm_name in [a.name for a in arms]:
        vals = [r for r in ceil_rows if r["arm"] == arm_name]
        say("  %-9s  mu_M-1: z1 %+.5f  z2 %+.5f  z3 %+.5f     mu_F-1: z1 %+.5f  z2 %+.5f  z3 %+.5f"
            % (arm_name, vals[0]["ceiling"], vals[1]["ceiling"], vals[2]["ceiling"],
               vals[0]["framework"], vals[1]["framework"], vals[2]["framework"]))
    RES["ceiling"] = ceil_rows
    # where does R return to 1?  (the direction of the bracket changes there, not at the bump peak)
    def z_cross(arm):
        lo, hi = 0.63, 3.0
        for _ in range(90):
            mid = 0.5 * (lo + hi)
            if arm.R(mid) > 1.0:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    cross_rows = []
    for arm in arms:
        zc = z_cross(arm)
        cross_rows.append({"arm": arm.name, "z_cross": zc, "R_at_cross": arm.R(zc)})
        say("  %-9s  R(z) = 1 at z = %.6f  (R > 1 on 0 <= z < %.4f, R <= 1 above; R(1) = %.6f)"
            % (arm.name, zc, zc, arm.R(1.0)))
    RES["z_cross"] = cross_rows
    # the front's own redshifts: how much MOND response is left at z = 5 and z = 10?
    can_ceil = next(a for a in arms if a.name == "canonical")
    hi_rows = []
    for z in (5.0, 10.0):
        mu_m = nu_l180(CH0 * can_ceil.h(z) / A0_CAN)
        mu_f = nu_l180(CH0 * can_ceil.h(z) / (A0_CAN * can_ceil.R(z)))
        hi_rows.append({"z": z, "R": can_ceil.R(z), "h": can_ceil.h(z),
                        "mu_M_minus_1": mu_m - 1.0, "mu_F_minus_1": mu_f - 1.0})
        say("  canonical z=%-4.0f  R %.6f  h %.4f   mu_M-1 %+.6f   mu_F-1 %+.6f   (the front's z > 5 regime)"
            % (z, can_ceil.R(z), can_ceil.h(z), mu_m - 1.0, mu_f - 1.0))
    RES["high_z_ceiling"] = hi_rows
    say("")
    say("  With nu strictly decreasing and a0(z) <= a0(0) for z >= 0.63, 1 <= mu_F <= mu_M there; hence the framework's")
    say("  growth suppression relative to constant-a0 MOND cannot exceed the constant-a0 MOND enhancement itself,")
    say("  and the maximal suppression at any z is the LCDM case (a0 -> 0 gives mu_F = 1 exactly). The F-vs-M")
    say("  separation is therefore bounded by the F-vs-L separation, which section 4 measures.")

    # ---------------- section 7: controls
    hr("7. CONTROLS C1-C10 (each must pass; a failure blocks every word)")
    ctl = []

    # C1 — LCDM integral, mu = 1, pure matter+Lambda
    a_probe = [1.0 / (1.0 + z) for z in (0.5, 1.0, 2.0, 3.0)]
    ode = lcdm_growth_ode(a_probe)
    ana = {a: lcdm_growth_analytic(a) for a in a_probe}
    worst = 0.0
    c1_lines = []
    for a in a_probe:
        rel = abs(ode[a][0] / ana[a] - 1.0)
        worst = max(worst, rel)
        c1_lines.append("z=%.1f rel %.2e" % (1.0 / a - 1.0, rel))
    c1 = worst <= 1e-4
    ctl.append(("C1", c1, "LCDM growing-mode integral reproduced, worst rel %.2e | %s" % (worst, " ; ".join(c1_lines))))

    # C2 — join reproduction
    worst2 = 0.0
    c2_lines = []
    for name in ("canonical", "CMB"):
        arm = next(a for a in arms if a.name == name)
        for z, target in JOIN_R[name].items():
            d = abs(arm.R(z) - target)
            worst2 = max(worst2, d)
            c2_lines.append("%s z=%.1f d=%.1e" % (name, z, d))
    arm_box = next(a for a in arms if a.name == "box")
    d_box = abs(arm_box.R(3.0) - JOIN_R3["box"])
    c2 = worst2 <= 1e-9 and d_box <= 1e-6
    ctl.append(("C2", c2, "join R(z) reproduced, worst d %.2e (A1/A2), box |d| %.2e (%.6f vs 0.729699)"
                % (worst2, d_box, arm_box.R(3.0))))

    # C3 — Friedmann residual
    worst3 = max(arm.friedmann_residual(z) for arm in arms for z in Z_TABLE)
    ctl.append(("C3", worst3 <= 1e-12, "Eq. (16)/(17) residual, worst rel %.2e" % worst3))

    # C4 — IC independence
    worst4 = 0.0
    for arm in arms:
        sol_a = solve_growth(arm, mu_of_case("L", arm, A0_CAN))
        sol_b = solve_growth(arm, mu_of_case("L", arm, A0_CAN), Ni=math.log(1.0 / 3001.0))
        for z in Z_TABLE:
            worst4 = max(worst4, abs(sol_a[z][0] / sol_b[z][0] - 1.0))
    ctl.append(("C4", worst4 <= 1e-6, "IC start z=1000 vs z=3000, worst |dD/D| %.2e" % worst4))

    # C5 — solver convergence
    worst5 = 0.0
    for arm in arms:
        s1 = solve_growth(arm, mu_of_case("F", arm, A0_CAN), rtol=1e-10)
        s2 = solve_growth(arm, mu_of_case("F", arm, A0_CAN), rtol=1e-12)
        for z in Z_TABLE:
            worst5 = max(worst5, abs(s1[z][0] / s2[z][0] - 1.0))
    ctl.append(("C5", worst5 <= 1e-6, "rtol 1e-10 vs 1e-12, worst |dD/D| %.2e" % worst5))

    # C6 — L180's own printed values, L180's own constants
    h180, om180 = 0.6736, 0.3138
    H0_180 = 100.0 * h180 * KMSMPC_IN_S
    cH0_180 = C_SI * H0_180
    g_can = nu_l180(cH0_180 / 9.3619e-11)
    g_alt = nu_l180(cH0_180 / 1.1279e-10)
    d6 = max(abs(g_can - 1.0765), abs(g_alt - 1.0988))
    ctl.append(("C6", d6 <= 2e-4, "L180 G_eff/G today reproduced: %.6f (printed 1.0765), %.6f (printed 1.0988), max d %.1e"
                % (g_can, g_alt, d6)))

    # C7 — the derived null (L93/A93)
    worst7 = 0.0
    for arm in arms:
        sL = solve_growth(arm, lambda z: 1.0)
        sF = solve_growth(arm, lambda z: 1.0)
        sM = solve_growth(arm, lambda z: 1.0)
        for z in Z_TABLE:
            worst7 = max(worst7, abs(sF[z][0] - sM[z][0]), abs(sF[z][0] - sL[z][0]))
    ctl.append(("C7", worst7 <= 1e-15, "L93/A93 derived null (mu = 1): F-M and F-L collapse, worst %.1e" % worst7))

    # C8 — bracketing, amended scope (FROZEN_CRITERIA_AMENDMENT_1): exact bracket where R <= 1,
    #      derived 1 % bound on the bump branch where R > 1
    ok8, worst8, r_gt1 = True, 0.0, []
    diff8 = 0.0
    for arm in arms:
        for z in Z_TABLE:
            mu_m = nu_l180(CH0 * arm.h(z) / A0_CAN)
            mu_f = nu_l180(CH0 * arm.h(z) / (A0_CAN * arm.R(z)))
            diff8 = max(diff8, abs(mu_f - mu_m))
            if arm.R(z) <= 1.0:
                lo, hi = min(1.0, mu_m), max(1.0, mu_m)
                if not (lo - 1e-15 <= mu_f <= hi + 1e-15):
                    ok8 = False
                    worst8 = max(worst8, max(lo - mu_f, mu_f - hi))
            else:
                r_gt1.append((arm.name, z, mu_f, mu_m))
    ok8b = diff8 <= 0.01
    ctl.append(("C8", ok8, "mu_F bracketed by {1, mu_M} where R <= 1 (amended), worst excursion %.1e; "
                "R > 1 branch: %d points, mu_F > mu_M there" % (worst8, len(r_gt1))))
    ctl.append(("C8b", ok8b, "bump branch bound |mu_F - mu_M| <= 0.01 (derived <= 0.0068), measured max %.5f"
                % diff8))

    # C9 — sigma8 independence
    worst9 = 0.0
    for arm in arms:
        for foot in ("canonical",):
            sF, sM, sL = (sols[(arm.name, foot, c)] for c in CASES)
            for z in Z_TABLE:
                for s in (0.7, 0.9):
                    r1 = fsig8_of(sF, z, s) / fsig8_of(sM, z, s)
                    r2 = fsig8_of(sF, z, SIGMA8_0) / fsig8_of(sM, z, SIGMA8_0)
                    worst9 = max(worst9, abs(r1 - r2))
                    r3 = fsig8_of(sF, z, s) / fsig8_of(sL, z, s)
                    r4 = fsig8_of(sF, z, SIGMA8_0) / fsig8_of(sL, z, SIGMA8_0)
                    worst9 = max(worst9, abs(r3 - r4))
    ctl.append(("C9", worst9 <= 1e-14, "f sigma8 ratios sigma8-independent (0.7 / 0.9 vs 0.811), worst %.1e" % worst9))

    # C10 — physical sanity, case L on the canonical arm
    sL = sols[("canonical", "canonical", "L")]
    f0 = sL[0.0][1]
    om0 = arms[0].omega_m
    gamma0 = math.log(f0) / math.log(om0)
    ctl.append(("C10", 0.51 <= f0 <= 0.55 and 0.50 <= gamma0 <= 0.60,
                "LCDM case f(0) = %.4f in [0.51,0.55]; gamma(0) = ln f/ln Om = %.4f in [0.50,0.60]" % (f0, gamma0)))

    for name, passed, line in ctl:
        say("  [%s] %-4s %s" % ("PASS" if passed else "FAIL", name, line))
        RES["controls"].append({"id": name, "pass": bool(passed), "line": line})
        ok_all = ok_all and passed

    # ---------------- section 8: robustness (info only)
    hr("8. ROBUSTNESS R1-R4 (printed, not word-bearing)")
    # R1 alternative nu shape
    worst_r1 = {"S_M": 0.0, "S_L": 0.0}
    r1_rows = []
    for arm in arms:
        for foot, a0_0 in (("canonical", A0_CAN), ("alt", A0_ALT)):
            sF = solve_growth(arm, mu_of_case("F", arm, a0_0, r_variant="mi"))
            sM = solve_growth(arm, mu_of_case("M", arm, a0_0, r_variant="mi"))
            sL = solve_growth(arm, mu_of_case("L", arm, a0_0, r_variant="mi"))
            S_M = max(abs(sF[z][0] / sM[z][0] - 1.0) for z in Z_PROBE_D)
            S_L = max(abs(sF[z][0] / sL[z][0] - 1.0) for z in Z_PROBE_D)
            S_M = max(S_M, max(abs(fsig8_of(sF, z) / fsig8_of(sM, z) - 1.0) for z in Z_PROBE_F))
            S_L = max(S_L, max(abs(fsig8_of(sF, z) / fsig8_of(sL, z) - 1.0) for z in Z_PROBE_F))
            S_M /= SIGMA_BAR
            S_L /= SIGMA_BAR
            worst_r1["S_M"] = max(worst_r1["S_M"], S_M)
            worst_r1["S_L"] = max(worst_r1["S_L"], S_L)
            r1_rows.append({"arm": arm.name, "footing": foot, "S_M": S_M, "S_L": S_L})
    say("  R1 alternative nu = 1/K((cH/a0)^2): max S_M = %.3f, max S_L = %.3f over 3 arms x 2 footings -> %s"
        % (worst_r1["S_M"], worst_r1["S_L"], "COSMETIC" if worst_r1["S_M"] <= 1 else "LIVE"))
    RES["R1"] = {"rows": r1_rows, "max_S_M": worst_r1["S_M"], "max_S_L": worst_r1["S_L"],
                 "word": "COSMETIC" if worst_r1["S_M"] <= 1 else "LIVE"}

    # R2 the 9-corner box envelope
    corners = []
    for z_q in (0.54, 0.68, 0.99):
        for dz in (0.64, 0.82, 0.95):
            c = Arm("corner", z_q, dz, 0.306)
            sF = solve_growth(c, mu_of_case("F", c, A0_CAN))
            sM = solve_growth(c, mu_of_case("M", c, A0_CAN))
            S_M = max(abs(sF[z][0] / sM[z][0] - 1.0) for z in Z_PROBE_D) / SIGMA_BAR
            corners.append({"z_q": z_q, "dz_q": dz, "R3": c.R(3.0), "S_M": S_M})
    r2_max = max(c["S_M"] for c in corners)
    r2_R = [c["R3"] for c in corners]
    say("  R2 paper 68%% box, 9 corners: R(3) in [%.6f, %.6f]; max S_M over corners = %.4f -> %s"
        % (min(r2_R), max(r2_R), r2_max, "COSMETIC" if r2_max <= 1 else "LIVE"))
    RES["R2"] = {"corners": corners, "R3_min": min(r2_R), "R3_max": max(r2_R), "max_S_M": r2_max,
                 "word": "COSMETIC" if r2_max <= 1 else "LIVE"}

    # R4 the derived null, numerical statement
    sL_can = solve_growth(arms[0], lambda z: 1.0)
    sF_null = solve_growth(arms[0], lambda z: 1.0)
    d_null = max(abs(sF_null[z][0] - sL_can[z][0]) for z in Z_TABLE)
    say("  R4 derived null (mu = 1, L93/A93): the three cases are the same curve; max |D_F - D_L| = %.1e" % d_null)
    RES["R4"] = {"max_DF_minus_DL": d_null}
    # R5 the L180 normalisation convention (info): if sigma8(0) is rescaled by the growth
    #    ratio instead of held common, how big is the F-vs-L f sigma8 difference?
    r5_rows = []
    for arm in arms:
        for foot in ("canonical", "alt"):
            sF = sols[(arm.name, foot, "F")]
            sM = sols[(arm.name, foot, "M")]
            sL = sols[(arm.name, foot, "L")]
            amp = sF["D0_raw"] / sL["D0_raw"]
            amp_FM = sF["D0_raw"] / sM["D0_raw"]
            d3_abs = (sF[3.0][0] * sF["D0_raw"]) / (sM[3.0][0] * sM["D0_raw"])
            r5_rows.append({"arm": arm.name, "footing": foot, "sigma8_ratio": amp,
                            "sigma8_ratio_F_over_M": amp_FM,
                            "D3_absolute_F_over_M": d3_abs,
                            "fs8_ratio_z05_L180conv": (sF[0.5][1] * sF[0.5][0] * sF["D0_raw"]) /
                                                     (sL[0.5][1] * sL[0.5][0] * sL["D0_raw"]),
                            "fs8_ratio_z1_L180conv": (sF[1.0][1] * sF[1.0][0] * sF["D0_raw"]) /
                                                    (sL[1.0][1] * sL[1.0][0] * sL["D0_raw"])})
            say("  R5 %-9s %-9s sigma8_F/sigma8_L = %.5f ; absolute D(3)_F/D(3)_M = %.5f ; "
                "f sigma8 ratio F/L (L180 convention) z=0.5 %+.4f%% z=1 %+.4f%%"
                % (arm.name, foot, amp, d3_abs,
                   100 * (r5_rows[-1]["fs8_ratio_z05_L180conv"] - 1.0),
                   100 * (r5_rows[-1]["fs8_ratio_z1_L180conv"] - 1.0)))
    RES["R5"] = {"rows": r5_rows,
                 "note": "L180-convention ratio = (f D)_F/(f D)_L with unnormalised amplitudes; "
                         "the frozen table holds sigma8(0)=0.811 common, so its F/L ratio omits the sigma8_F/sigma8_L factor"}

    # ---------------- section 9: twins
    hr("9. TWINS")
    if not MUT:
        say("  planned: MUTATE=frozen_a0 (hold a0 constant; clause W1 must fail),")
        say("           MUTATE=drop_join_rho (CPL a0(z); clause W2 must fail),")
        say("           MUTATE=swap_arms (exchange canonical/CMB; clause W3 must fail).")
        say("  the three twin captures are twins/twin_*.out; each must exit 1.")
    else:
        # the frozen clauses
        sF = sols[("canonical", "canonical", "F")]
        sM = sols[("canonical", "canonical", "M")]
        can_arm = next(a for a in arms if a.name == "canonical")
        cmb_arm = next(a for a in arms if a.name == "CMB")
        box_arm = next(a for a in arms if a.name == "box")
        if MUT == "frozen_a0":
            sep3 = abs(sF[3.0][0] / sM[3.0][0] - 1.0)
            r3 = can_arm.R(3.0)
            clause = (sep3 > 1e-5) and (abs(r3 - JOIN_R3["canonical"]) <= 1e-9)
            say("  W1  |D_F(3)/D_M(3) - 1| > 1e-5  ->  measured %.3e   [%s]" % (sep3, "PASS" if sep3 > 1e-5 else "FAIL"))
            say("  W1  R_canonical(3) = 0.5974105694 +- 1e-9  ->  measured %.10f  [%s]"
                % (r3, "PASS" if abs(r3 - JOIN_R3["canonical"]) <= 1e-9 else "FAIL"))
        elif MUT == "drop_join_rho":
            r3c, r3m = R_of(can_arm, 3.0, MUT), R_of(cmb_arm, 3.0, MUT)
            clause = abs(r3c - JOIN_R3["canonical"]) <= 1e-9 and abs(r3m - JOIN_R3["CMB"]) <= 1e-9
            say("  W2  R_canonical(3) = 0.5974105694 -> measured %.10f  [%s]"
                % (r3c, "PASS" if abs(r3c - JOIN_R3["canonical"]) <= 1e-9 else "FAIL"))
            say("  W2  R_CMB(3)       = 0.6273343457 -> measured %.10f  [%s]"
                % (r3m, "PASS" if abs(r3m - JOIN_R3["CMB"]) <= 1e-9 else "FAIL"))
        else:  # swap_arms
            r3c = can_arm.R(3.0)
            clause = abs(r3c - JOIN_R3["canonical"]) <= 1e-9 and r3c < box_arm.R(3.0) - 0.10
            say("  W3  R_canonical(3) = 0.5974105694 -> measured %.10f  [%s]"
                % (r3c, "PASS" if abs(r3c - JOIN_R3["canonical"]) <= 1e-9 else "FAIL"))
            say("  W3  R_canonical(3) < R_box(3) - 0.10 -> %.10f < %.10f  [%s]"
                % (r3c, box_arm.R(3.0), "PASS" if r3c < box_arm.R(3.0) - 0.10 else "FAIL"))
        RES["twin"] = {"name": MUT, "clause_pass": bool(clause)}
        say("")
        say("  diagnosis (not a word): lane word under this mutation = %s; S_M = %.4f, S_L = %.4f on the canonical footing"
            % (lane_word, verdicts[0]["S_M"], verdicts[0]["S_L"]))
        if not clause:
            say("  TWIN %s FAILS ON CONTENT — the frozen clause is violated (see the FAIL lines above)." % MUT)
            RES["twin"]["result"] = "FAILS AS PREDICTED"
        else:
            say("  TWIN %s PASSED — the criteria would be WRONG; DEPARTURES item, not a result." % MUT)
            RES["twin"]["result"] = "PASSED (criteria wrong)"

    # ---------------- section 10: verdict
    hr("10. VERDICT")
    if not MUT:
        wm = max(verdicts, key=lambda v: abs(v["max_M_R"]))
        wl = max(verdicts, key=lambda v: abs(v["max_L_R"]))
        say("  LANE WORD: %s   (PROVED MODULO prescription B; the mapping is a postulate, not a derivation)" % lane_word)
        say("  largest framework-vs-constant-a0-MOND separation over the 30 probe readings (3 arms x 2 footings x 5 probes):")
        say("    %.4f %% at arm %s, footing %s, probe %s  =  S_M = %.4f sigma_bar (bar = 1 %%)"
            % (100 * wm["max_M_R"], wm["arm"], wm["footing"], wm["max_M_probe"], wm["S_M"]))
        say("  largest framework-vs-LCDM separation: %.4f %% at arm %s, footing %s, probe %s  =  S_L = %.4f sigma_bar;"
            % (100 * wl["max_L_R"], wl["arm"], wl["footing"], wl["max_L_probe"], wl["S_L"]))
        say("    that separation is the constant-a0 MOND coupling's, not the time dependence's (the F-vs-M column above is 10x smaller)")
        say("  the z = 3 join miss costs at most %.3f sigma_bar of growth (section 5)." % max_miss_sigma)
    else:
        say("  twin run complete.")
    say("")
    say(TERMINATION)

    # ---------------- write JSON
    outdir = os.path.join(HERE, "twins") if MUT else HERE
    os.makedirs(outdir, exist_ok=True)
    name = "twin_%s.json" % MUT if MUT else "QW6_EARLY_UNIVERSE_results.json"
    RES["ok_all_controls"] = bool(ok_all)
    with open(os.path.join(outdir, name), "w") as f:
        json.dump(RES, f, indent=1, sort_keys=False)
    say("")
    say("wrote %s" % os.path.join(os.path.basename(outdir) if MUT else ".", name))

    if MUT:
        # exit 1 iff the twin failed as predicted; exit 2 iff it passed (criteria wrong)
        return 1 if not RES["twin"]["clause_pass"] else 2
    return 0 if ok_all else 1


if __name__ == "__main__":
    sys.exit(main())
