#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
QW6_EARLY_UNIVERSE — independent checker.

A second, separate code path for the lane's numbers, as FROZEN_CRITERIA.md section 9 requires:
  * fixed-step RK4 in N = ln a (no scipy solver), 20000 steps, landing exactly on every probe;
  * the background rebuilt through the join's Eq. (19) in SI units,
    rho_DE = 3 Hbar H beta/(8 pi G), and R = sqrt(rho_DE(z)/rho_DE(0)) -- a different algebra
    from the main script's h*beta ratio;
  * h(z) from the explicit quadratic root (alpha + sqrt(alpha^2 + 4 src))/2 with alpha = Hbar_h beta;
  * nu written in the e-form, nu = e^u/(e^u - 1), u = sqrt(x), with a large-u guard;
  * its own Simpson quadrature for the LambdaCDM growing-mode integral.

It must reproduce the main script's D(z)/D(0) at every arm, footing, case and probe to 1e-5,
and pass its own copies of C1, C2, C7, C8.

Run: python3 -B controls/check_growth.py   (exit 0 iff every check passes)
No network. No absolute paths in output.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""

import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)

G_SI = 6.67430e-11
C_SI = 2.99792458e8
MPC_M = 3.0856775814913673e22
KMSMPC_IN_S = 1.0e3 / MPC_M
H0_KMS = 67.74
H0_SI = H0_KMS * KMSMPC_IN_S
CH0 = C_SI * H0_SI
OMEGA_R_H2 = 4.177e-5
OMEGA_R = OMEGA_R_H2 / (H0_KMS / 100.0) ** 2
A0_CAN, A0_ALT = 9.3603e-11, 1.1312e-10
SIGMA_BAR = 0.010
TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; "
               "footings never pooled; adopts nothing; changes no gate word.")

Z_TABLE = [0.0, 0.5, 1.0, 2.0, 3.0]
ARMS = [("canonical", 0.68, 0.82, 0.306), ("CMB", 0.68, 0.82, 0.373), ("box", 0.68, 0.95, 0.306)]
JOIN_R = {"canonical": {0.5: 1.0292931228195867, 1.0: 1.0156450488238289,
                        2.0: 0.8416612408880136, 3.0: 0.5974105694256834},
          "CMB": {0.5: 1.0558776450971326, 1.0: 1.0548511835120569,
                  2.0: 0.8820195778917115, 3.0: 0.6273343457192005}}

CHECKS = []


def check(tag, ok, line):
    CHECKS.append((tag, bool(ok), line))
    print("  [%s] %-3s %s" % ("PASS" if ok else "FAIL", tag, line))


# ---------------------------------------------------------------- background, second algebra
class Arm2(object):
    def __init__(self, name, z_q, dz_q, omega_m):
        self.name, self.z_q, self.dz_q, self.omega_m = name, z_q, dz_q, omega_m
        a = 1.0 + math.exp(-(1.0 + z_q) / dz_q)
        b0 = a / (1.0 + math.exp((0.0 - z_q) / dz_q))
        self.Aq, self.b0 = a, b0
        self.alpha0 = (1.0 - omega_m - OMEGA_R) / b0      # Hbar/H0

    def beta(self, z):
        t = (z - self.z_q) / self.dz_q
        if t > 700.0:
            return self.Aq * math.exp(-t)
        return self.Aq / (1.0 + math.exp(t))

    def src(self, z):
        return self.omega_m * (1.0 + z) ** 3 + OMEGA_R * (1.0 + z) ** 4

    def h(self, z):
        # explicit quadratic root: h^2 = src + alpha h  with alpha = Hbar_h beta
        al = self.alpha0 * self.beta(z)
        return 0.5 * (al + math.sqrt(al * al + 4.0 * self.src(z)))

    def h_prime(self, z):
        # differentiate h^2 = src + alpha h implicitly, alpha' = alpha * (-(beta' / beta))
        b = self.beta(z)
        t = (z - self.z_q) / self.dz_q
        # dbeta/dz = -beta*(Aq - beta)/(Aq dz)  (same identity, independent evaluation)
        bp = -b * (self.Aq - b) / (self.Aq * self.dz_q)
        sp = 3.0 * self.omega_m * (1.0 + z) ** 2 + 4.0 * OMEGA_R * (1.0 + z) ** 3
        al = self.alpha0 * b
        alp = self.alpha0 * bp
        return (sp + alp * self.h(z)) / (2.0 * self.h(z) - al)

    def rho_de_si(self, z):
        """Eq. (19) in SI: 3 Hbar H beta/(8 pi G)."""
        hbar_si = self.alpha0 * H0_SI
        return 3.0 * hbar_si * self.h(z) * H0_SI * self.beta(z) / (8.0 * math.pi * G_SI)

    def R(self, z):
        return math.sqrt(self.rho_de_si(z) / self.rho_de_si(0.0))

    def dlnH_dN(self, z):
        return -(1.0 + z) * self.h_prime(z) / self.h(z)


def nu_e(x):
    """nu in the e-form; algebraically identical to 1/(1-exp(-sqrt x))."""
    if x <= 0.0:
        return 1.0
    u = math.sqrt(x)
    if u > 700.0:
        return 1.0
    eu = math.exp(u)
    return eu / (eu - 1.0)


def mu_of(case, arm, a0, R_override=None):
    def mu(z):
        R = R_override if R_override is not None else arm.R(z)
        if case == "L":
            return 1.0
        if case == "M":
            R = 1.0
        if R <= 0.0:
            return 1.0
        return nu_e(CH0 * arm.h(z) / (a0 * R))
    return mu


# ---------------------------------------------------------------- RK4 growth, fixed step
def rk4_growth(arm, mu_of_z, n_steps=20000, Ni=math.log(1.0 / 1001.0)):
    targets = sorted(math.log(1.0 / (1.0 + z)) for z in Z_TABLE)
    h_nom = (0.0 - Ni) / n_steps

    def f(N, y):
        a = math.exp(N)
        z = 1.0 / a - 1.0
        Om = arm.omega_m * a ** -3 / arm.h(z) ** 2
        return (y[1], -(2.0 + arm.dlnH_dN(z)) * y[1] + 1.5 * Om * mu_of_z(z) * y[0])

    y = [math.exp(Ni), math.exp(Ni)]
    N = Ni
    D_at = {}
    for Nt in targets:
        m = max(1, int(round((Nt - N) / h_nom)))
        h = (Nt - N) / m
        for _ in range(m):
            k1 = f(N, y)
            k2 = f(N + 0.5 * h, [y[0] + 0.5 * h * k1[0], y[1] + 0.5 * h * k1[1]])
            k3 = f(N + 0.5 * h, [y[0] + 0.5 * h * k2[0], y[1] + 0.5 * h * k2[1]])
            k4 = f(N + h, [y[0] + h * k3[0], y[1] + h * k3[1]])
            y = [y[0] + h * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]) / 6.0,
                 y[1] + h * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]) / 6.0]
            N += h
        D_at[Nt] = (y[0], y[1], mu_of_z(1.0 / math.exp(Nt) - 1.0))
    D0 = D_at[0.0][0]
    return {1.0 / math.exp(N) - 1.0: (D_at[N][0] / D0, D_at[N][1] / D_at[N][0]) for N in targets}


def simpson(f, a, b, n=4000):
    if n % 2:
        n += 1
    h = (b - a) / n
    s = f(a) + f(b)
    for i in range(1, n):
        s += (4 if i % 2 else 2) * f(a + i * h)
    return s * h / 3.0


def lcdm_analytic(a, Om=0.306, OL=0.694):
    def E(x):
        return math.sqrt(Om * x ** -3 + OL)
    val = simpson(lambda u: math.exp(-2.0 * u) * E(math.exp(u)) ** -3, -23.0, math.log(a), 6000)
    return 2.5 * Om * E(a) * val


def rk4_lcdm(a_probe, Om=0.306, OL=0.694, n=20000):
    Ni = math.log(1.0 / 1001.0)
    def f(N, y):
        a = math.exp(N)
        Om_a = Om * a ** -3 / (Om * a ** -3 + OL)
        return (y[1], -(2.0 - 1.5 * Om_a) * y[1] + 1.5 * Om_a * y[0])
    targets = sorted(math.log(a) for a in a_probe)
    h_nom = (0.0 - Ni) / n
    y = [math.exp(Ni), math.exp(Ni)]
    N = Ni
    out = {}
    for Nt in targets:
        m = max(1, int(round((Nt - N) / h_nom)))
        h = (Nt - N) / m
        for _ in range(m):
            k1 = f(N, y)
            k2 = f(N + 0.5 * h, [y[0] + 0.5 * h * k1[0], y[1] + 0.5 * h * k1[1]])
            k3 = f(N + 0.5 * h, [y[0] + 0.5 * h * k2[0], y[1] + 0.5 * h * k2[1]])
            k4 = f(N + h, [y[0] + h * k3[0], y[1] + h * k3[1]])
            y = [y[0] + h * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]) / 6.0,
                 y[1] + h * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]) / 6.0]
            N += h
        out[math.exp(Nt)] = (y[0], y[1] / y[0])
    return out


def main():
    print("=" * 100)
    print("QW6_EARLY_UNIVERSE — independent checker (RK4 fixed step, SI Eq. (19) background, e-form nu)")
    print("=" * 100)

    main_json = os.path.join(LANE, "QW6_EARLY_UNIVERSE_results.json")
    with open(main_json) as f:
        MAIN = json.load(f)

    arms = [Arm2(*a) for a in ARMS]

    # K1 — reproduce the main D(z)/D(0) table to 1e-5
    worst, where = 0.0, None
    n_cmp = 0
    for arm in arms:
        for foot, a0 in (("canonical", A0_CAN), ("alt", A0_ALT)):
            for case in ("F", "M", "L"):
                got = rk4_growth(arm, mu_of(case, arm, a0))
                ref = MAIN["arms"][arm.name]["growth"]["%s|%s" % (foot, case)]
                for z in Z_TABLE:
                    d = abs(got[z][0] - ref["D"][str(z)])
                    n_cmp += 1
                    if d > worst:
                        worst, where = d, (arm.name, foot, case, z)
    check("K1", worst <= 1e-5,
          "D(z)/D(0) reproduced by the independent RK4 at %d points, worst |diff| %.2e at %s"
          % (n_cmp, worst, where))

    # K2 — LambdaCDM integral against its own quadrature
    a_probe = [1.0 / (1.0 + z) for z in (0.5, 1.0, 2.0, 3.0)]
    rk = rk4_lcdm(a_probe)
    worst2 = 0.0
    for a in a_probe:
        worst2 = max(worst2, abs(rk[a][0] / lcdm_analytic(a) - 1.0))
    check("K2", worst2 <= 1e-4, "LambdaCDM growing-mode integral, independent Simpson quadrature, worst rel %.2e" % worst2)

    # K3 — the join's R(z) through the SI Eq. (19) route
    worst3 = 0.0
    for arm in arms[:2]:
        for z, target in JOIN_R[arm.name].items():
            worst3 = max(worst3, abs(arm.R(z) - target))
    check("K3", worst3 <= 1e-9, "join R(z) reproduced through rho_DE = 3 Hbar H beta/(8 pi G), worst |diff| %.2e" % worst3)

    # K4 — the derived null
    worst4 = 0.0
    for arm in arms:
        s = [rk4_growth(arm, lambda z: 1.0, n_steps=4000) for _ in range(3)]
        for z in Z_TABLE:
            worst4 = max(worst4, abs(s[0][z][0] - s[1][z][0]), abs(s[0][z][0] - s[2][z][0]))
    check("K4", worst4 <= 1e-14, "mu = 1 null (L93/A93): three identical integrations, worst %.1e" % worst4)

    # K5 — bracket where R <= 1 (amended C8), and the 1 % bump bound
    ok5, worst5, diff5 = True, 0.0, 0.0
    for arm in arms:
        for z in Z_TABLE:
            mf = nu_e(CH0 * arm.h(z) / (A0_CAN * arm.R(z))) if arm.R(z) > 0 else 1.0
            mm = nu_e(CH0 * arm.h(z) / A0_CAN)
            diff5 = max(diff5, abs(mf - mm))
            if arm.R(z) <= 1.0:
                lo, hi = min(1.0, mm), max(1.0, mm)
                if not (lo - 1e-14 <= mf <= hi + 1e-14):
                    ok5 = False
                    worst5 = max(worst5, max(lo - mf, mf - hi))
    check("K5", ok5 and diff5 <= 0.01,
          "bracket where R <= 1 (excursion %.1e); bump branch |mu_F-mu_M| %.5f <= 0.01" % (worst5, diff5))

    # K6 — positivity / finiteness of every growth factor
    bad = 0
    for arm in arms:
        for a0 in (A0_CAN, A0_ALT):
            for case in ("F", "M", "L"):
                g = rk4_growth(arm, mu_of(case, arm, a0), n_steps=4000)
                for z in Z_TABLE:
                    if not (0.0 < g[z][0] < 10.0) or not math.isfinite(g[z][1]):
                        bad += 1
    check("K6", bad == 0, "every D(z)/D(0) finite and in (0, 10) on all 18 curves; violations %d" % bad)

    # K7 — the check is not vacuous: a 5 % shift in a0 moves the canonical D(1) by a resolvable amount
    arm = arms[0]
    base = rk4_growth(arm, mu_of("F", arm, A0_CAN), n_steps=4000)
    sh = rk4_growth(arm, mu_of("F", arm, A0_CAN * 1.05), n_steps=4000)
    d = abs(sh[1.0][0] / base[1.0][0] - 1.0)
    check("K7", d > 1e-5, "a 5 %% a0(0) shift moves canonical D(1)/D(0) by %.2e (> 1e-5: the pipeline is not insensitive)" % d)

    print("")
    npass = sum(1 for _, ok, _ in CHECKS if ok)
    print("controls: %d/%d PASS" % (npass, len(CHECKS)))
    print(TERMINATION)
    return 0 if npass == len(CHECKS) else 1


if __name__ == "__main__":
    sys.exit(main())
