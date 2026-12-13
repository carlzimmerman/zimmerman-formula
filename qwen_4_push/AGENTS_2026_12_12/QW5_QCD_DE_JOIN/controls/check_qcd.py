#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
QW5_QCD_DE_JOIN — INDEPENDENT CONTROLS CHECKER.

This does not re-run qcd_de_join.py.  It re-derives the load-bearing numbers from
qcd_de_join_results.json through a SEPARATE code path with SEPARATE constants:

  * rho^(1/4) via the GeV^4 <-> kg/m^3 chain (GeV/fm^3 = 1.782661921e18 kg/m^3, hbar c =
    0.1973269804 GeV fm), not the eV/m^3 chain the engine uses;
  * c_H_req via G = 1/M_Pl^2 with M_Pl = 1.220890e19 GeV, not the engine's G_GeV2;
  * w(z) by central finite differences of the density, not by the analytic
    h'/h + beta'/beta route;
  * the CPL curve in the a-form a^{-3(1+w0+wa)} exp(-3 wa (1-a)), not the (1+z)-form;
  * every S1-S4 clause re-evaluated from the stored numbers.

Plus the STRICT scale reading that the frozen S1 deliberately does not use:
Omega_DE = rho_req/rho_crit0 must be <= 1 for a flat universe, so each footing's required
a0(0) fixes the Omega_m any model would need.

Exit 0 iff every check passes.  No network.  No absolute paths.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""

import json
import math
import os
import sys

J_PER_EV = 1.602176634e-19
HBAR_EV_S = 6.582119569e-16          # eV s
HBARC_GEV_FM = 0.1973269804          # GeV fm
GEV_PER_FM3_KGM3 = 1.782661921e18    # kg/m^3 per GeV/fm^3
C_SI = 2.99792458e8
M_PL_GEV = 1.220890e19
MPC_M = 3.0856775814913673e22
G_SI = 6.67430e-11
A0_CAN, A0_ALT = 9.3603e-11, 1.1312e-10

HERE = os.path.dirname(os.path.abspath(__file__))
JSON = os.path.join(HERE, "..", "qcd_de_join_results.json")


def rho_quarter_eV_indep(rho_kg_m3):
    """rho^(1/4) in eV through GeV^4: 1 GeV^4 = 1/(hbar c)^3 GeV/fm^3."""
    gev4_per_kgm3 = GEV_PER_FM3_KGM3 / HBARC_GEV_FM ** 3
    return (rho_kg_m3 / gev4_per_kgm3) ** 0.25 * 1.0e9


def hbar_from_cH_indep(c_h, lam_gev=0.100):
    """Hbar = c_H 8 pi G Lambda^3/3, with G = 1/M_Pl^2.  GeV -> s^-1 is (1e9 eV/GeV)/hbar[eV s]."""
    g_gev = 1.0 / M_PL_GEV ** 2
    h_gev = c_h * 8.0 * math.pi * g_gev * lam_gev ** 3 / 3.0
    return h_gev * 1.0e9 / HBAR_EV_S / (1.0e3 / MPC_M)


def rho_dS_indep(hbar_kms):
    h = hbar_kms * 1.0e3 / MPC_M
    return 3.0 * h * h / (8.0 * math.pi * G_SI)


def cpl_ratio_a(z, w0=-0.752, wa=-0.86):
    """the same CPL curve in the scale-factor form."""
    a = 1.0 / (1.0 + z)
    return a ** (-3.0 * (1.0 + w0 + wa)) * math.exp(-3.0 * wa * (1.0 - a))


def main():
    with open(JSON) as f:
        r = json.load(f)

    checks = []

    def chk(name, ok, line):
        checks.append((name, ok, line))

    # ---- 1. rho^(1/4) chain
    worst = 0.0
    for arm, a in r["arms"].items():
        for row in a["rows"]:
            d = abs(rho_quarter_eV_indep(row["rho_de"]) / row["rho_quarter_eV"] - 1.0)
            worst = max(worst, d)
    chk("rho^(1/4) chain", worst <= 1e-6, "worst rel %.2e over all arms/rows" % worst)

    # ---- 2. c_H_req chain
    worst = 0.0
    for nm, a0 in (("canonical", A0_CAN), ("alt", A0_ALT)):
        rho_req = 4.0 * a0 * a0 / (G_SI * C_SI * C_SI)
        c = math.sqrt(rho_req / rho_dS_indep(hbar_from_cH_indep(1.0)))
        worst = max(worst, abs(c / r["S1"][nm]["c_H_req"] - 1.0))
    chk("c_H_req chain", worst <= 1e-6, "worst rel %.2e (independent G, M_Pl, hbar)" % worst)

    # ---- 3. w(z) by finite differences of the density (separate implementation)
    worst = 0.0
    where = ""
    for arm in ("A1", "A2", "A3", "A4"):
        a = r["arms"][arm]
        om, hbar, zq, dz, b0 = a["omega_m"], a["hbar_kms"] / r["params"]["H0_kms"], \
            a["z_q"], a["dz_q"], a["beta0"]
        omr = r["params"]["Omega_r_h2"] / (r["params"]["H0_kms"] / 100.0) ** 2

        def beta(z):
            A = 1.0 + math.exp(-(1.0 + zq) / dz)
            return A / (1.0 + math.exp((z - zq) / dz))

        def rho(z):
            b = beta(z)
            x = 0.5 * hbar * b
            h = x + math.sqrt(x * x + om * (1 + z) ** 3 + omr * (1 + z) ** 4)
            return hbar * h * b

        for row in a["rows"]:
            z = row["z"]
            eps = 1.0e-5
            # d/dln a = -(1+z) d/dz ; 5-point central
            f = lambda y: math.log(rho(y))
            d1 = (f(z - 2 * eps) - 8 * f(z - eps) + 8 * f(z + eps) - f(z + 2 * eps)) / (12 * eps)
            w = -1.0 + (1.0 + z) * d1 / 3.0
            d = abs(w - row["w"])
            if d > worst:
                worst, where = d, "%s z=%.1f" % (arm, z)
    chk("w(z) finite-difference", worst <= 1e-6, "worst abs %.2e at %s (5-point stencil)" % (worst, where))

    # ---- 4. CPL curve in the a-form
    worst = 0.0
    for arm in ("A1", "A2"):
        for zk, row in r["S2"][arm]["rows"].items():
            want = math.sqrt(cpl_ratio_a(float(zk)))
            worst = max(worst, abs(want - row["R_rec"]))
    chk("CPL a-form", worst <= 1e-12, "worst abs %.2e vs the stored R_record" % worst)

    # ---- 5. R(z) from the stored density ratio
    worst = 0.0
    for arm, a in r["arms"].items():
        r0 = a["rows"][0]["rho_de"]
        for row in a["rows"]:
            d = abs(math.sqrt(row["rho_de"] / r0) - row["R"])
            worst = max(worst, d)
    chk("R from density ratio", worst <= 1e-12, "worst abs %.2e" % worst)

    # ---- 6. the S1-S4 clause arithmetic, re-evaluated from the stored numbers
    ok = True
    detail = []
    for nm in ("canonical", "alt"):
        s = r["S1"][nm]
        p = (0.006666666666666667 <= s["c_H_req"] <= 0.030)
        ok = ok and (p == s["pass"])
        detail.append("%s c_H=%.6f pass=%s" % (nm, s["c_H_req"], p))
    chk("S1 arithmetic", ok, "; ".join(detail))

    ok = True
    detail = []
    for arm in ("A1", "A2"):
        s2 = r["S2"][arm]
        rows = s2["rows"]
        s2a = (rows["1.0"]["abs_dex"] <= 0.020) and (rows["2.0"]["abs_dex"] <= 0.020)
        s2b = rows["3.0"]["abs_dex"] <= 0.050
        s2c = rows["3.0"]["R_qcd"] < 0.90
        ok = ok and (s2a == s2["S2a"]) and (s2b == s2["S2b"]) and (s2c == s2["S2c"])
        detail.append("%s: S2a %s (=%s) S2b %s (=%s) S2c %s (=%s)"
                      % (arm, s2a, s2["S2a"], s2b, s2["S2b"], s2c, s2["S2c"]))
    chk("S2 arithmetic", ok, " | ".join(detail))

    ok = True
    detail = []
    for arm in ("A1", "A2"):
        s3 = r["S3"][arm]
        cr = [z for z in s3["crossings"] if 0.0 < z < 3.0]
        s3b = (s3["w"]["0.0"] > -1.0) and (s3["w"]["3.0"] < -1.0) and len(cr) == 1
        ok = ok and (s3b == s3["S3b"])
        detail.append("%s w(0)=%.4f w(3)=%.4f crossings=%d S3b=%s(=stored %s)"
                      % (arm, s3["w"]["0.0"], s3["w"]["3.0"], len(cr), s3b, s3["S3b"]))
    chk("S3 arithmetic", ok, " | ".join(detail))

    # ---- 7. footing levels, never pooled
    ok = True
    detail = []
    for arm in ("A1", "A2"):
        rows = r["arms"][arm]["rows"]
        want = A0_ALT / A0_CAN
        ok = ok and abs(rows[0]["a0_can"] / A0_CAN - 1.0) <= 1e-14
        ok = ok and abs(rows[0]["a0_alt"] / A0_ALT - 1.0) <= 1e-14
        for row in rows:
            ok = ok and abs(row["a0_alt"] / row["a0_can"] / want - 1.0) <= 1e-12
        detail.append("%s ratio %.9f (want %.9f)" % (arm, rows[0]["a0_alt"] / rows[0]["a0_can"], want))
    chk("footing separation", ok, "; ".join(detail))

    # ---- 8. the STRICT scale reading the frozen S1 does not use (reported, not gated)
    strict = []
    for nm, a0 in (("canonical", A0_CAN), ("alt", A0_ALT)):
        rho_req = 4.0 * a0 * a0 / (G_SI * C_SI * C_SI)
        rho_crit0 = 3.0 * (r["params"]["H0_kms"] * 1.0e3 / MPC_M) ** 2 / (8.0 * math.pi * G_SI)
        om_de = rho_req / rho_crit0
        om_m = 1.0 - om_de - r["params"]["Omega_r_h2"] / (r["params"]["H0_kms"] / 100.0) ** 2
        strict.append("%s: Omega_DE needed = %.4f -> Omega_m = %.4f" % (nm, om_de, om_m))
        print("STRICT: %s" % strict[-1])

    # ---- 8b. INFO: the alt level against the cH_0/Z normalization (no gate)
    h0_si = 67.74 * 1.0e3 / MPC_M
    zfac = 2.0 * math.sqrt(8.0 * math.pi / 3.0)
    a0_ch = C_SI * h0_si / zfac
    h0_implied = A0_ALT * zfac / C_SI / (1.0e3 / MPC_M)
    print("INFO: alt level %.6e vs cH_0/Z at H_0 = 67.74: %.6e (rel %.2e); "
          "the alt level implies H_0 = %.2f km/s/Mpc if read as a0 = cH_0/Z"
          % (A0_ALT, a0_ch, a0_ch / A0_ALT - 1.0, h0_implied))

    # ---- report
    npass = 0
    for name, ok, line in checks:
        npass += 1 if ok else 0
        print("%-24s %s  %s" % (name, "PASS" if ok else "FAIL", line))
    print()
    print("INDEPENDENT CONTROLS: %d/%d PASS" % (npass, len(checks)))
    print("STRICT READING (informational, not a frozen clause): a flat universe needs Omega_DE <= 1;")
    print("  the alt footing's required rho_DE(0) forces Omega_DE = 0.9899, i.e. Omega_m = 0.010,")
    print("  which no BAO/CMB measurement in either paper permits. The frozen S1 does not test this")
    print("  (it tests c_H against the paper's own O(1) coefficient freedom).")
    print()
    print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; "
          "footings never pooled; adopts nothing; changes no gate word.")
    return 0 if npass == len(checks) else 1


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
