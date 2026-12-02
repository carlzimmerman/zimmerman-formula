#!/usr/bin/env python3
"""XR item 1 -- a0 = (1/2) c sqrt(G rho) from Planck 2018 inputs, in SI, from scratch.

Inputs (stated, not read from the lane):
  H0 = 67.4 km/s/Mpc, Omega_Lambda = 0.6847, G = 6.67430e-11 (CODATA 2018),
  c = 299792458 m/s, 1 pc = 3.0856775814913673e16 m (IAU 2015 B2).
Checks:
  canonical rho = rho_Lambda = Omega_Lambda * 3 H0^2/(8 pi G)   (claim 9.3603e-11 m/s^2)
  alt       rho = rho_crit   = 3 H0^2/(8 pi G)                  (claim 1.1312e-10 m/s^2)
  identity  (1/2) c sqrt(G rho_Lambda) == c^2 sqrt(Lambda/(32 pi)), Lambda = 8 pi G rho_Lambda / c^2
Done twice: in float64 and in 40-digit mpmath.
"""
import json
import math
import mpmath as mp

C = 299792458.0
G = 6.67430e-11
PC = 3.0856775814913673e16
MPC = 1e6 * PC
H0_KMS_MPC = 67.4
OM_L = 0.6847

CLAIM = {"a0_can": 9.3603e-11, "a0_alt": 1.1312e-10}
TOL_REL = 5e-5   # claims are quoted to 5 significant figures


def main():
    out = {}
    H0 = H0_KMS_MPC * 1e3 / MPC
    rho_c = 3 * H0**2 / (8 * math.pi * G)
    rho_L = OM_L * rho_c
    a0_can = 0.5 * C * math.sqrt(G * rho_L)
    a0_alt = 0.5 * C * math.sqrt(G * rho_c)
    Lam = 8 * math.pi * G * rho_L / C**2
    a0_lam = C**2 * math.sqrt(Lam / (32 * math.pi))
    print(f"H0          = {H0:.10e} s^-1")
    print(f"rho_crit    = {rho_c:.10e} kg/m^3")
    print(f"rho_Lambda  = {rho_L:.10e} kg/m^3")
    print(f"Lambda      = {Lam:.10e} m^-2")
    print(f"a0 canonical (rho_Lambda) = {a0_can:.8e} m/s^2   claim {CLAIM['a0_can']:.4e}")
    print(f"a0 alt       (rho_crit)   = {a0_alt:.8e} m/s^2   claim {CLAIM['a0_alt']:.4e}")
    print(f"c^2 sqrt(Lambda/(32 pi))  = {a0_lam:.8e} m/s^2   (must equal canonical)")

    # mpmath cross-check
    mp.mp.dps = 40
    H0m = mp.mpf("67.4") * 1000 / (mp.mpf("1e6") * mp.mpf("3.0856775814913673e16"))
    Gm, Cm = mp.mpf("6.67430e-11"), mp.mpf(299792458)
    rcm = 3 * H0m**2 / (8 * mp.pi * Gm)
    rLm = mp.mpf("0.6847") * rcm
    a_can_m = Cm * mp.sqrt(Gm * rLm) / 2
    a_alt_m = Cm * mp.sqrt(Gm * rcm) / 2
    Lm = 8 * mp.pi * Gm * rLm / Cm**2
    a_lam_m = Cm**2 * mp.sqrt(Lm / (32 * mp.pi))
    print(f"mpmath: canonical {mp.nstr(a_can_m, 12)}, alt {mp.nstr(a_alt_m, 12)}, "
          f"identity diff {mp.nstr(a_can_m - a_lam_m, 5)}")

    checks = {}
    checks["K1_can"] = abs(a0_can / CLAIM["a0_can"] - 1) < TOL_REL
    checks["K2_alt"] = abs(a0_alt / CLAIM["a0_alt"] - 1) < TOL_REL
    checks["K3_identity_float"] = abs(a0_lam / a0_can - 1) < 1e-14
    checks["K4_identity_mp"] = abs(a_can_m - a_lam_m) < mp.mpf("1e-45")
    checks["K5_float_vs_mp"] = abs(a0_can / float(a_can_m) - 1) < 1e-13 and abs(a0_alt / float(a_alt_m) - 1) < 1e-13
    for k, v in checks.items():
        print(f"{k}: {'PASS' if v else 'FAIL'}")
    out.update(dict(H0_si=H0, rho_crit=rho_c, rho_Lambda=rho_L, Lambda=Lam,
                    a0_can=a0_can, a0_alt=a0_alt, a0_from_Lambda=a0_lam,
                    rel_dev_can=a0_can / CLAIM["a0_can"] - 1,
                    rel_dev_alt=a0_alt / CLAIM["a0_alt"] - 1,
                    tol_rel=TOL_REL, checks={k: bool(v) for k, v in checks.items()}))
    with open(__file__.replace(".py", ".json"), "w") as f:
        json.dump(out, f, indent=1)
    print("ALL PASS" if all(checks.values()) else "SOME FAIL")


if __name__ == "__main__":
    main()
