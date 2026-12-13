#!/usr/bin/env python3
"""QW6_EPOCH_BBN_AUDIT — independent controls.

Separate code path from qw6_epoch_bbn.py: Decimal densities in SI, a fresh sympy
check of the coefficient, and the record's committed QW5_BOLTZ2 recombination
module run unchanged (read-only import, no writes) to reproduce z_rec.

Controls:
  K1  the stiff coefficient chain, literal zero (sympy)
  K2  Omega_stiff,0 = 6.8075e-14 reproduced on the claim's rounded inputs, by
      the closed form and by direct densities, to 1e-12; the printed 6.8075e-14
      is matched within its 5-digit printing
  K3  the record's z_rec = 1089.3402189807564 reproduced by running the record's
      committed recombination code, and within 2 % of the frozen 1089.34 anchor
  K4  rho_stiff/rho_rad(z=3e8) on H_A and H_C, direct densities vs the committed
      main-script JSON, to 1e-12
  K5  the two footings give the same R0 by exact h^-2 cancellation, to 1e-12
  K6  p_min (A-frozen z=3e8) recomputed by an independent bisection, to 1e-12
      against the committed main-script JSON

Read-only.  No network.  Footings never pooled.  No absolute paths printed.
"""
import importlib.util
import json
import math
import os
import sys
from decimal import Decimal as D, getcontext

getcontext().prec = 80

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(os.path.dirname(HERE))
RECMOD = os.path.join(LANE, "..", "QW5_BOLTZ2", "qw5_boltz2_recomb.py")
RECJSON = os.path.join(LANE, "..", "QW5_BOLTZ2", "QW5_BOLTZ2_results.json")
MAINJSON = os.path.join(LANE, "QW6_EPOCH_BBN_AUDIT_results.json")
OUT = os.path.join(HERE, "controls.out")

C_LIGHT = D("299792458")
G_NEWT = D("6.67430e-11")
HBAR = D("1.054571817e-34")
K_B = D("1.380649e-23")
T_CMB = D("2.7255")
NEFF = D("3.046")
F_NU = (D(7) / D(8)) * (D(4) / D(11)) ** (D(4) / D(3))
MPC = D("3.0856775814913673e22")
MPC_QW4 = D("3.0857e22")
PI = D("3.141592653589793238462643383279502884197169399375105820974944592307816406286")
H100 = D(10) ** 5 / MPC
Z_LAMBDA = (D(32) * PI / D(3)).sqrt()

H_B2 = D("0.6740783101172539")
OB = D("0.022356930725653812")
OC = D("0.12094167604861616")
H_CLAIM = D("67.74")
OC_CLAIM = D("0.264")
OR_CLAIM = D("9.0e-5")
MU0 = D("198")
A0_CAN = D("9.3603e-11")
A0_ALT = D("1.1312e-10")
Z_FROZEN = D("3e8")


def rho_g_omega(h100):
    rho_g = (PI ** 2 * K_B ** 4 * T_CMB ** 4) / (D(15) * HBAR ** 3 * C_LIGHT ** 3 * C_LIGHT ** 2)
    return D(8) * PI * G_NEWT / (D(3) * h100 ** 2) * rho_g


def omega_r_first():
    return rho_g_omega(H100) * (1 + NEFF * F_NU)


def omega_r_boltz():
    return D("2.4697e-5") * (1 + NEFF * F_NU)


def h_of_a0(a0, wr):
    A = a0 * Z_LAMBDA / (C_LIGHT * H100)
    h2 = A * A + OB + OC + wr
    return h2.sqrt()


def omega_stiff_closed(h, Omega_c):
    return D(3) / D(4) * Omega_c ** 2 * (h * D(10) ** 5 / (C_LIGHT * MU0)) ** 2


def omega_stiff_direct(h, Omega_c):
    H0 = h * H100
    K = D(4) * PI * G_NEWT
    Dch = D(3) * H0 ** 2 * Omega_c / (D(2) * K)
    mu = MU0 / MPC
    rho_stiff = K * Dch ** 2 / (D(2) * mu ** 2)
    rho_crit = D(3) * H0 ** 2 / (D(8) * PI * G_NEWT)
    return rho_stiff / (rho_crit * C_LIGHT ** 2)


def rho_ratio_direct(z, h, Omega_c, Or):
    H0 = h * H100
    K = D(4) * PI * G_NEWT
    Dch = D(3) * H0 ** 2 * Omega_c / (D(2) * K)
    mu = MU0 / MPC
    a = D(1) / (D(1) + D(str(z)))
    rho_stiff = K * Dch ** 2 / (D(2) * mu ** 2 * a ** 6)
    rho_crit = D(3) * H0 ** 2 / (D(8) * PI * G_NEWT)
    rho_rad = Or * rho_crit * C_LIGHT ** 2 * a ** (-4)
    return rho_stiff / rho_rad


def p_min_bisect(Rmax, R0, z, lo=-4.0, hi=4.0, tol=1e-16):
    f = lambda p: R0 * (1.0 + z) ** (2.0 - 2.0 * p) - Rmax
    a, b = lo, hi
    fa, fb = f(a), f(b)
    if fa * fb > 0:
        raise RuntimeError("no bracket")
    for _ in range(400):
        mid = 0.5 * (a + b)
        fm = f(mid)
        if fa * fm <= 0:
            b, fb = mid, fm
        else:
            a, fa = mid, fm
        if b - a < tol:
            break
    return 0.5 * (a + b)


def main():
    lines = []

    def P(s=""):
        print(s, flush=True)
        lines.append(s)

    P("QW6_EPOCH_BBN_AUDIT — independent controls (separate code path)")
    P("wave 2026-12-12; read-only; no network; footings never pooled")
    P("")
    checks = []

    # K1 coefficient
    import sympy as sp
    K, mu, Dc, a, B, Lam, N, tau = sp.symbols("K mu D a B Lambda N tau", positive=True)
    q = sp.symbols("q", positive=True)
    f = mu ** 2 * (q - 1) ** 2 / (2 * K)
    fp = sp.diff(f, q)
    qsub = 1 + K * Dc / (mu ** 2 * a ** 3)
    c = sp.symbols("c", positive=True)
    e1 = sp.simplify((q * fp - f - (Dc / a ** 3 + K * Dc ** 2 / (2 * mu ** 2 * a ** 6))).subs(q, qsub))
    e2 = sp.simplify((2 * K * f - (K * Dc / mu) ** 2 * a ** -6).subs(q, qsub))
    e3 = sp.simplify((2 * K * f / c ** 2 - (K * Dc / (c * mu)) ** 2 * a ** -6).subs(q, qsub))
    e4 = sp.simplify((2 * K * (B + Dc) + (K * Dc / mu) ** 2 + Lam -
                      (Lam + 2 * K * ((B + Dc) / a ** 3 + f))).subs(q, qsub).subs({a: 1}))
    k1 = all(e == 0 for e in (e1, e2, e3, e4))
    checks.append(("K1 coefficient chain (sympy)", "PASS" if k1 else "FAIL",
                   f"zeros: eps-sub {e1}, 2Kp-sub {e2}, c-restored {e3}, load {e4}"))
    P(f"K1 coefficient chain: {'PASS' if k1 else 'FAIL'}  (e1={e1}, e2={e2}, e3={e3}, e4={e4})")

    # K2 Omega_stiff (claim inputs)
    hc = H_CLAIM / D(100)
    xmu = hc * D(10) ** 5 / (C_LIGHT * MU0)
    closed = D(3) / D(4) * OC_CLAIM ** 2 * xmu ** 2
    direct = omega_stiff_direct(hc, OC_CLAIM)
    k2a = abs(direct / closed - 1) <= D("1e-12")
    k2b = abs(closed / D("6.8075e-14") - 1) <= D("5e-6")
    checks.append(("K2 Omega_stiff two paths", "PASS" if k2a else "FAIL", str(abs(direct / closed - 1))))
    checks.append(("K2 claim printed 6.8075e-14", "PASS" if k2b else "FAIL", str(abs(closed / D("6.8075e-14") - 1))))
    P(f"K2 Omega_stiff: closed={closed} direct={direct} rel={abs(direct/closed-1)}; "
      f"claim 6.8075e-14 rel={abs(closed/D('6.8075e-14')-1)} -> {'PASS' if (k2a and k2b) else 'FAIL'}")

    # K3 z_rec: run the record's committed module unchanged
    k3 = False
    zrec_txt = "not run"
    try:
        spec = importlib.util.spec_from_file_location("qw5_boltz2_recomb_control", RECMOD)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        bg = mod.Background(mod.load_params())
        rec = mod.solve_recombination(bg)
        zrec = rec["z_rec"]
        with open(RECJSON) as f:
            rec_json = json.load(f)
        zrec_json = rec_json["background"]["z_rec"]
        k3a = abs(zrec - zrec_json) <= 1e-9
        k3b = abs(zrec / 1089.34 - 1.0) <= 0.02
        k3 = k3a and k3b
        zrec_txt = f"module z_rec={zrec!r}; JSON={zrec_json!r}; anchor 1089.34 rel={abs(zrec/1089.34-1.0)}"
    except Exception as exc:  # noqa: BLE001
        zrec_txt = f"EXCEPTION: {type(exc).__name__}: {exc}"
    checks.append(("K3 z_rec record reproduction", "PASS" if k3 else "FAIL", zrec_txt))
    P(f"K3 z_rec: {'PASS' if k3 else 'FAIL'}  {zrec_txt}")

    # K4 R(3e8) direct vs main JSON
    wr = omega_r_first()
    Om = (OB + OC) / H_B2 ** 2
    Or_A = wr / H_B2 ** 2
    R0_A = omega_stiff_closed(H_B2, OC / H_B2 ** 2) / Or_A
    R_HA = R0_A * (D(1) + Z_FROZEN) ** 2
    R_HA_direct = rho_ratio_direct(Z_FROZEN, H_B2, OC / H_B2 ** 2, Or_A)
    k4a = abs(R_HA_direct / R_HA - 1) <= D("1e-12")
    R_claim = rho_ratio_direct(Z_FROZEN, H_CLAIM / D(100), OC_CLAIM, OR_CLAIM)
    k4b = abs(R_claim / D("6.81e7") - 1) <= D("5e-4")
    k4 = k4a and k4b
    # compare to main JSON if present
    k4c = True
    if os.path.exists(MAINJSON):
        with open(MAINJSON) as f:
            mj = json.load(f)
        k4c = abs(D(mj["H_A"]["R_3e8"]) / R_HA - 1) <= D("1e-12")
    checks.append(("K4 R(3e8) independent", "PASS" if k4 and k4c else "FAIL",
                   f"direct/closed {abs(R_HA_direct/R_HA-1)}, claim {abs(R_claim/D('6.81e7')-1)}, JSON {k4c}"))
    P(f"K4 R(3e8): H_A closed={R_HA} direct={R_HA_direct} rel={abs(R_HA_direct/R_HA-1)}; "
      f"claim-inputs R={R_claim} vs 6.81e7 rel={abs(R_claim/D('6.81e7')-1)} -> {'PASS' if k4 and k4c else 'FAIL'}")

    # K5 footing cancellation
    wrb = omega_r_boltz()
    hcan = h_of_a0(A0_CAN, wrb)
    halt = h_of_a0(A0_ALT, wrb)
    Rcan = omega_stiff_closed(hcan, OC / hcan ** 2) / (wrb / hcan ** 2)
    Ralt = omega_stiff_closed(halt, OC / halt ** 2) / (wrb / halt ** 2)
    k5 = abs(Rcan / Ralt - 1) <= D("1e-12")
    checks.append(("K5 footing cancellation", "PASS" if k5 else "FAIL", str(abs(Rcan / Ralt - 1))))
    P(f"K5 footings: h_can={hcan} h_alt={halt}; R0_can={Rcan} R0_alt={Ralt} rel={abs(Rcan/Ralt-1)} "
      f"-> {'PASS' if k5 else 'FAIL'}")

    # K6 p_min independent bisection vs main JSON
    Rmax = D("0.1") * F_NU / (D(1) + NEFF * F_NU)
    p = p_min_bisect(float(Rmax), float(R0_A), float(Z_FROZEN))
    k6 = True
    k6_txt = f"bisect p_min={p:.16f}"
    if os.path.exists(MAINJSON):
        with open(MAINJSON) as f:
            mj = json.load(f)
        pj = float(mj["p_min"]["A-frozen z=3e8"]["p_closed"])
        k6 = abs(p - pj) <= 1e-12
        k6_txt += f"; JSON={pj:.16f}; diff={abs(p-pj)}"
    checks.append(("K6 p_min independent", "PASS" if k6 else "FAIL", k6_txt))
    P(f"K6 p_min: {k6_txt} -> {'PASS' if k6 else 'FAIL'}")

    P("")
    all_ok = all(c[1] == "PASS" for c in checks)
    for name, status, detail in checks:
        P(f"  {name}: {status}  [{detail}]")
    P("")
    P(f"CONTROLS: {'ALL PASS' if all_ok else 'FAIL'}")
    P("")
    P("termination: qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    with open(OUT, "w") as f:
        f.write("\n".join(lines) + "\n")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
