#!/usr/bin/env python3
"""XR item 6 -- tensor-speed shift from a term algebraic in the metric.

A term with no derivatives of the TT wave adds a mass-like piece to the wave equation:
    (-(1/c^2) d_t^2 + nabla^2) h = m2 h,   m2 <= 2 (a/c^2)^2  [1/m^2],   a = 10 a0.
Dispersion: omega^2/c^2 = k^2 + m2  =>  v_phase/c = sqrt(1 + m2/k^2),
    v_phase/c - 1 = sqrt(1 + m2/k^2) - 1 ~ m2/(2 k^2) = (a/c^2)^2 / k^2   (group speed: 1 - same).
At f = 100 Hz, k = 2 pi f / c (to the order needed). Claim: shift 3.6e-41.
Computed for both footings; exact sqrt in mpmath (the shift is below double epsilon).
"""
import json
import mpmath as mp

mp.mp.dps = 60
C = mp.mpf(299792458)
G = mp.mpf("6.67430e-11")
PC = mp.mpf("3.0856775814913673e16")
H0 = mp.mpf("67.4") * 1000 / (mp.mpf("1e6") * PC)
RHO_C = 3 * H0**2 / (8 * mp.pi * G)
A0 = {"canonical": C * mp.sqrt(G * mp.mpf("0.6847") * RHO_C) / 2, "alt": C * mp.sqrt(G * RHO_C) / 2}
CLAIM = mp.mpf("3.6e-41")


def main():
    out, checks = {}, {}
    f = mp.mpf(100)
    for foot, a0 in A0.items():
        a = 10 * a0
        m2 = 2 * (a / C**2)**2
        k = 2 * mp.pi * f / C
        # exact: omega(k) = c sqrt(k^2 + m2); v_phase = omega/k
        vp = mp.sqrt(1 + m2 / k**2) - 1
        # group speed d omega/dk = c k / sqrt(k^2+m2)
        vg = 1 - 1 / mp.sqrt(1 + m2 / k**2)
        # alternative: hold omega fixed at 2 pi f, solve k: k^2 = omega^2/c^2 - m2
        om = 2 * mp.pi * f
        k2 = mp.sqrt((om / C)**2 - m2)
        vp2 = om / (C * k2) - 1
        out[foot] = {"a0": float(a0), "m2_per_m2": float(m2), "k": float(k),
                     "phase_shift": float(vp), "group_shift": float(vg), "phase_shift_fixed_omega": float(vp2)}
        print(f"{foot:9s} a = 10 a0 = {mp.nstr(a,6)}  m2 = 2(a/c^2)^2 = {mp.nstr(m2,6)} m^-2  k = {mp.nstr(k,6)} m^-1")
        print(f"          v_phase/c - 1 = {mp.nstr(vp,6)} (fixed k), {mp.nstr(vp2,6)} (fixed omega);"
              f"  1 - v_group/c = {mp.nstr(vg,6)}")
    checks["K1_alt_matches_claim"] = abs(out["alt"]["phase_shift"] / float(CLAIM) - 1) < 0.02
    checks["K2_canonical_below_claim"] = out["canonical"]["phase_shift"] <= float(CLAIM)
    checks["K3_below_GW170817_1e-15"] = max(o["phase_shift"] for o in out.values()) < 1e-15
    for k_, v in checks.items():
        print(f"{k_}: {'PASS' if v else 'FAIL'}")
    out["checks"] = {k_: bool(v) for k_, v in checks.items()}
    with open(__file__.replace(".py", ".json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print("ALL PASS" if all(checks.values()) else "SOME FAIL")


if __name__ == "__main__":
    main()
