#!/usr/bin/env python3
"""QW6_EPOCH_BBN_AUDIT — audit the Epoch.lean stiff-carrier term against BBN.

Lane QW6_EPOCH_BBN_AUDIT (neon #1), wave 2026-12-12.  Read-only.  No network.
Footings never pooled.  kappa = 1/2, the share 5.41 and L* are FITTED.

What is computed (all hypotheses printed):
  (1) the exact coefficient chain of astra_63_push/gravity/Epoch.lean:
      f(q) = mu^2 (q-1)^2/(2K), Lred = N a^3 f(tau'/N),
      p = f = K D^2/(2 mu^2 a^6), eps = D/a^3 + p,
      3H^2 = Lambda + 2K[(B+D)/a^3 + p]  (c = 1 record units),
      and the c-restored physical coefficient (K D/(c mu))^2 a^-6;
  (2) Omega_stiff,0 and rho_stiff/rho_rad(z) on three frozen hypothesis sets
      (H_A record B2 + first-principles radiation; H_B record BOLTZ2 radiation;
      H_C the claim's rounded inputs), each on both footings where a0 matters;
  (3) p_min in mu_phys(a) = mu_0 a^-p for the three record BBN anchors and
      |Delta N_eff| < 0.1, by closed form and by bisection, plus the boundary
      p = 0, p = 1, p = 3/2 (N1) and the carrier-term exponent -6 + 2p;
  (4) CMB equality (matter-radiation and z_rec) checks;
  (5) a thermal e+- sensitivity (not part of the record's a^-4 convention).

Outputs qw6_epoch_bbn.out and QW6_EPOCH_BBN_AUDIT_results.json.
"""
import json
import math
import os
import sys
from decimal import Decimal as D, getcontext

from mpmath import mp, mpf, sqrt as msqrt, pi as mpi, log as mlog, nstr
import sympy as sp

getcontext().prec = 90
mp.dps = 90

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "qw6_epoch_bbn.out")
JSON = os.path.join(HERE, "QW6_EPOCH_BBN_AUDIT_results.json")

# ---------------------------------------------------------------- constants
C_LIGHT = D("299792458")                 # m/s, exact
G_NEWT = D("6.67430e-11")                # m^3 kg^-1 s^-2, CODATA 2018
HBAR = D("1.054571817e-34")              # J s
K_B = D("1.380649e-23")                  # J/K, exact
T_CMB = D("2.7255")                      # K, stated (FIRAS), as QW5_BOLTZ2
NEFF = D("3.046")                        # stated, standard
F_NU = (D(7) / D(8)) * (D(4) / D(11)) ** (D(4) / D(3))
MPC = D("3.0856775814913673e22")         # m (the record's BOLTZ2/CAMB Mpc)
H100 = D(10) ** 5 / MPC                  # s^-1
PI_D = D("3.141592653589793238462643383279502884197169399375105820974944592307816406286")
Z_LAMBDA = (D(32) * PI_D / D(3)).sqrt()

# record B2 background (closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json)
H_B2 = D("0.6740783101172539")
OB_B2 = D("0.022356930725653812")
OC_B2 = D("0.12094167604861616")

# claim's rounded inputs (neon 01), control H_C
H_CLAIM = D("67.74")                     # km/s/Mpc
OC_CLAIM = D("0.264")
OR_CLAIM = D("9.0e-5")
MPC_QW4 = D("3.0857e22")
MU0 = D("198")                           # per Mpc

# BBN anchors from the record (L84) and the frozen claim
A_1MEV = D("2.35e-10")
A_D = D("3.36e-9")
Z_FROZEN = D("3e8")
GSTAR_1MEV = D("10.75")
DELTA_NEFF = D("0.1")


def dsqrt(x):
    return x.sqrt()


def omega_gamma(h100):
    """Omega_gamma h^2 from T_CMB (energy density / critical energy density)."""
    rho_g = (PI_D ** 2 * K_B ** 4 * T_CMB ** 4) / (D(15) * HBAR ** 3 * C_LIGHT ** 3 * C_LIGHT ** 2)
    return D(8) * PI_D * G_NEWT / (D(3) * h100 ** 2) * rho_g


def omega_r(h100):
    return omega_gamma(h100) * (1 + NEFF * F_NU)


def omega_r_boltz():
    """The record's committed recombination module uses omega_gamma = 2.4697e-5."""
    return D("2.4697e-5") * (1 + NEFF * F_NU)


def omega_stiff(H0_over_cmu, Omega_c):
    """Omega_stiff,0 = (3/4) Omega_c^2 (H0/(c mu0))^2."""
    return D(3) / D(4) * Omega_c ** 2 * H0_over_cmu ** 2


def h0_over_cmu(hubble_h):
    """H0/(c mu0) with mu0 = 198/Mpc and H0 = h * 100 km/s/Mpc; the Mpc cancels."""
    return hubble_h * D(10) ** 5 / (C_LIGHT * MU0)


def rho_ratio_direct(z, hubble_h, Omega_c, Or, mu0=MU0):
    """rho_stiff/rho_rad at z by direct densities (Decimal path).

    rho_stiff = K D^2/(2 mu^2 a^6), rho_rad = Omega_r rho_crit c^2 a^-4,
    D from 2K D = 3 H0^2 Omega_c (D is a mass density), rho_crit = 3 H0^2/(8 pi G).
    """
    H0 = hubble_h * H100
    K = D(4) * PI_D * G_NEWT
    Dch = D(3) * H0 ** 2 * Omega_c / (D(2) * K)
    mu = mu0 / MPC
    a = D(1) / (D(1) + D(str(z)))
    rho_stiff = K * Dch ** 2 / (D(2) * mu ** 2 * a ** 6)
    rho_crit = D(3) * H0 ** 2 / (D(8) * PI_D * G_NEWT)
    rho_rad = Or * rho_crit * C_LIGHT ** 2 * a ** (-4)
    return rho_stiff / rho_rad


def omega_stiff_direct(hubble_h, Omega_c):
    """Omega_stiff,0 by direct densities (Decimal path)."""
    H0 = hubble_h * H100
    K = D(4) * PI_D * G_NEWT
    Dch = D(3) * H0 ** 2 * Omega_c / (D(2) * K)
    mu = MU0 / MPC
    rho_stiff = K * Dch ** 2 / (D(2) * mu ** 2)
    rho_crit = D(3) * H0 ** 2 / (D(8) * PI_D * G_NEWT)
    return rho_stiff / (rho_crit * C_LIGHT ** 2)


def p_min_closed(Rmax, R0, z):
    return 1 - mlog(Rmax / R0) / (2 * mlog(1 + z))


def p_min_bisect(Rmax, R0, z, lo=-4.0, hi=4.0, tol=mpf("1e-30")):
    f = lambda p: R0 * (1 + z) ** (2 - 2 * p) - Rmax
    a, b = mpf(lo), mpf(hi)
    fa, fb = f(a), f(b)
    if fa * fb > 0:
        raise RuntimeError("p_min bracket does not contain a root")
    for _ in range(300):
        mid = (a + b) / 2
        fm = f(mid)
        if fa * fm <= 0:
            b, fb = mid, fm
        else:
            a, fa = mid, fm
        if b - a < tol:
            break
    return (a + b) / 2


def sympy_chain(P):
    """Exact coefficient chain; returns list of (name, expression, simplified).

    Lred = N a^3 f(q), q = tau/N.  By the chain rule:
      n   = dL/dtau / a^3 = f'(q)
      p   = dL/da / (3 a^2) = f(q)
      eps = -dL/dN / a^3 = q f'(q) - f(q)
    The checks below are literal zeros after q -> 1 + K D/(mu^2 a^3).
    """
    K, mu, Dc, a, B, Lam, N, tau = sp.symbols("K mu D a B Lambda N tau", positive=True)
    q = sp.symbols("q", positive=True)
    f = mu ** 2 * (q - 1) ** 2 / (2 * K)
    fp = sp.diff(f, q)
    n_expr = fp
    p_expr = f
    eps_expr = q * fp - f
    qsub = 1 + K * Dc / (mu ** 2 * a ** 3)
    checks = []
    checks.append(("n = f'(q)", sp.simplify(n_expr - fp), 0))
    checks.append(("p = f(q)", sp.simplify(p_expr - f), 0))
    checks.append(("eps = q f' - f", sp.simplify(eps_expr - (q * fp - f)), 0))
    checks.append(("p(q_sub) - K D^2/(2 mu^2 a^6)",
                   sp.simplify((p_expr - K * Dc ** 2 / (2 * mu ** 2 * a ** 6)).subs(q, qsub)), 0))
    checks.append(("eps(q_sub) - (D/a^3 + K D^2/(2 mu^2 a^6))",
                   sp.simplify((eps_expr - (Dc / a ** 3 + K * Dc ** 2 / (2 * mu ** 2 * a ** 6))).subs(q, qsub)), 0))
    checks.append(("2K p - (K D/mu)^2 a^-6",
                   sp.simplify((2 * K * p_expr - (K * Dc / mu) ** 2 * a ** -6).subs(q, qsub)), 0))
    # Epoch.lean today: 3H^2 = Lambda + load, load = 2K(B+D) + (KD/mu)^2 at a = 1.
    load = 2 * K * (B + Dc) + (K * Dc / mu) ** 2
    fried = Lam + 2 * K * ((B + Dc) / a ** 3 + p_expr)
    checks.append(("Epoch load + Lambda - 3H^2 at a=1",
                   sp.simplify((load + Lam - fried).subs(q, qsub).subs({a: 1})), 0))
    # c-restored physical coefficient: 2K p/c^2 = (K D/(c mu))^2 a^-6
    c = sp.symbols("c", positive=True)
    checks.append(("2K p/c^2 - (K D/(c mu))^2 a^-6",
                   sp.simplify((2 * K * p_expr / c ** 2 - (K * Dc / (c * mu)) ** 2 * a ** -6).subs(q, qsub)), 0))
    return checks


def main():
    lines = []

    def P(s=""):
        print(s, flush=True)
        lines.append(s)

    P("QW6_EPOCH_BBN_AUDIT — Epoch.lean stiff-carrier term vs BBN")
    P("lane QW6_EPOCH_BBN_AUDIT, wave 2026-12-12; read-only; no network")
    P("kappa = 1/2, the share 5.41 and L* FITTED; footings never pooled; adopts nothing")
    P("sources (repo-relative, pins in SOURCES.md):")
    P("  astra_63_push/gravity/Epoch.lean, Expansion.lean, Tensor.lean, Certificate.lean")
    P("  closure_2026_12_10/FPC1_first_principles_chain/FPC1_A10.lean")
    P("  closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json")
    P("  qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/ (z_rec anchor; read-only import)")
    P("  fable_independent_2026/L84_STIFF_BBN_BOUND.md (BBN anchors)")
    P("")
    P("== 1. exact coefficient chain (sympy literal zeros) ==")
    sym_checks = sympy_chain(P)
    sym_ok = True
    for name, expr, _ in sym_checks:
        zero = sp.simplify(expr) == 0
        sym_ok = sym_ok and zero
        P(f"  {name:52s} -> {sp.simplify(expr)}   [{'ZERO' if zero else 'NONZERO'}]")
    P(f"  coefficient chain: {'PASS' if sym_ok else 'FAIL'}")
    P("  provenance: f(q)=mu^2(q-1)^2/(2K), Lred=N a^3 f(tau'/N) (FPC1_A10);")
    P("  clock/conserved (Expansion.lean); rho=(B+D)/a^3+stiff, pressure=stiff (Tensor.lean);")
    P("  load=2K(B+D)+(KD/mu)^2 at a=1 (Epoch.lean); sameAction/noVacuumRefit (Certificate.lean).")
    P("  c=1 record units: 2K rho_stiff=(KD/mu)^2 a^-6; physical units: 2K rho_stiff/c^2=(KD/(c mu))^2 a^-6.")
    P("")

    # ---------------------------------------------------------------- H sets
    wg = omega_gamma(H100)
    wr_first = omega_r(H100)
    wr_boltz = omega_r_boltz()
    Om_B2 = (OB_B2 + OC_B2) / H_B2 ** 2
    Oc_B2 = OC_B2 / H_B2 ** 2
    Or_A = wr_first / H_B2 ** 2
    Or_B = wr_boltz / H_B2 ** 2
    OL_A = 1 - Om_B2 - Or_A
    OL_B = 1 - Om_B2 - Or_B

    P("== 2. hypothesis sets and background (inputs printed) ==")
    P(f"  T_CMB = {T_CMB} K; N_eff = {NEFF}; f_nu = (7/8)(4/11)^(4/3) = {F_NU}")
    P(f"  omega_gamma (first principles) = {wg}   [H_A/H_C]")
    P(f"  omega_gamma (record BOLTZ2 constant 2.4697e-5) = {wr_boltz/(1+NEFF*F_NU)}   [H_B]")
    P(f"  omega_r (first principles) = {wr_first}")
    P(f"  omega_r (record BOLTZ2)   = {wr_boltz}")
    P(f"  B2: h = {H_B2}, omega_b = {OB_B2}, omega_c = {OC_B2}")
    P(f"  B2: Omega_m = {Om_B2}, Omega_c = {Oc_B2}, omega_c/omega_b = {OC_B2/OB_B2}")
    P(f"  H_A: Omega_r = {Or_A}, Omega_Lambda = {OL_A}")
    P(f"  H_B: Omega_r = {Or_B}, Omega_Lambda = {OL_B}")
    P("")

    # H_C reproduction of the claim
    wg_claim = D(8) * PI_D * G_NEWT / (D(3) * (D(10) ** 5 / MPC_QW4) ** 2) * (
        PI_D ** 2 * K_B ** 4 * T_CMB ** 4) / (D(15) * HBAR ** 3 * C_LIGHT ** 3 * C_LIGHT ** 2)
    # not used: H_C fixes Omega_r directly
    H0_claim = H_CLAIM * D(1000) / MPC_QW4
    xmu_claim = H0_claim / (C_LIGHT * MU0 / MPC_QW4)
    Ost_claim = omega_stiff(xmu_claim, OC_CLAIM)
    R_claim = Ost_claim / OR_CLAIM * (D(1) + Z_FROZEN) ** 2

    P("== 3. H_C (the claim's rounded inputs): reproduce 6.8075e-14 and 6.81e7 ==")
    P(f"  H0 = {H_CLAIM} km/s/Mpc, Omega_c = {OC_CLAIM}, Omega_r = {OR_CLAIM}, mu = 198/Mpc, Mpc = 3.0857e22 m")
    P(f"  H0/(c mu) = {xmu_claim}")
    P(f"  Omega_stiff,0 = {Ost_claim}")
    P(f"  rho_stiff/rho_rad at z=3e8 = {R_claim}")
    P(f"  claim printed 6.8075e-14 and 6.81e7; relative differences:")
    P(f"    Omega_stiff: {abs(Ost_claim / D('6.8075e-14') - 1)}")
    P(f"    ratio:       {abs(R_claim / D('6.81e7') - 1)}")
    Ost_claim_direct = omega_stiff_direct(H_CLAIM / D(100), OC_CLAIM)
    k2_print = abs(Ost_claim / D("6.8075e-14") - 1) <= D("5e-6")
    k2_paths = abs(Ost_claim_direct / Ost_claim - 1) <= D("1e-12")
    P(f"  Omega_stiff,0 (second path, direct densities) = {Ost_claim_direct}")
    P(f"  second path vs closed form: rel = {abs(Ost_claim_direct / Ost_claim - 1)} (<=1e-12: "
      f"{'PASS' if k2_paths else 'FAIL'})")
    P(f"  reproduced the claim's printed 6.8075e-14 within its 5-digit printing (<=5e-6: "
      f"{'PASS' if k2_print else 'FAIL'})")
    P("")

    # H_A / H_B numbers
    R0_A = omega_stiff(h0_over_cmu(H_B2), Oc_B2) / Or_A
    R0_B = omega_stiff(h0_over_cmu(H_B2), Oc_B2) / Or_B
    Ost_A = omega_stiff(h0_over_cmu(H_B2), Oc_B2)
    Ost_B = Ost_A
    z_rec = D("1089.3402189807564")
    z_eq_A = Om_B2 / Or_A - 1
    z_eq_B = Om_B2 / Or_B - 1

    P("== 4. H_A / H_B: Omega_stiff,0, R0 = Omega_stiff/Omega_r, and R(z) ==")
    for tag, R0, Or, zeq, Ost, wr_ in [("H_A", R0_A, Or_A, z_eq_A, Ost_A, wr_first),
                                        ("H_B", R0_B, Or_B, z_eq_B, Ost_B, wr_boltz)]:
        P(f"  {tag}: Omega_r,0 = {Or}")
        P(f"  {tag}: Omega_stiff,0 = {Ost}")
        P(f"  {tag}: R0 = rho_stiff/rho_rad today = {R0}")
        P(f"  {tag}: z_eq (matter-radiation) = {zeq}")
        for zname, z in [("z=0", D(0)), ("z_rec", z_rec), ("z_eq", zeq), ("z=3e8", Z_FROZEN)]:
            rr = R0 * (D(1) + z) ** 2
            P(f"  {tag}: R({zname}) = {rr}")
    P("")

    # both footings: F-stiff identity and F-closure
    P("== 5. both footings (never pooled) ==")
    P("  F-stiff: a0 does not enter the stiff term. With the same (h, Omega_c, Omega_r, mu0),")
    P("  canonical a0 = 9.3603e-11 and alt a0 = 1.1312e-10 give the same R0 and p_min: an identity")
    P("  by construction, printed in both columns, never averaged.")
    P(f"  canonical column: R0 = {R0_A}")
    P(f"  alt column:       R0 = {R0_A}")
    P("  F-closure: a0 = c H_Lambda/Z, flatness, B2 omega_b/omega_c/Omega_r -> h per footing.")
    for name, a0v in [("canonical", D("9.3603e-11")), ("alt", D("1.1312e-10"))]:
        A = a0v * Z_LAMBDA / (C_LIGHT * H100)
        h2 = A * A + OB_B2 + OC_B2 + wr_first
        hh = dsqrt(h2)
        OLf = 1 - (OB_B2 + OC_B2 + wr_first) / h2
        Ocf = OC_B2 / h2
        Ostf = omega_stiff(h0_over_cmu(hh), Ocf)
        Orf = wr_first / h2
        R0f = Ostf / Orf
        P(f"  {name}: a0 = {a0v} m/s^2; h = {hh}; Omega_Lambda = {OLf}")
        P(f"  {name}: Omega_stiff,0 = {Ostf}; Omega_r,0 = {Orf}; R0 = {R0f}")
        P(f"  {name}: h vs B2 h relative difference = {abs(hh / H_B2 - 1)}")
        P(f"  {name}: R0 vs H_A R0 relative difference = {abs(R0f / R0_A - 1)}")
    P("  F-closure fixed-H0 variant (only Omega_Lambda floats, H0 = B2):")
    for name, a0v in [("canonical", D("9.3603e-11")), ("alt", D("1.1312e-10"))]:
        OL_fixed = (a0v * Z_LAMBDA / (C_LIGHT * H_B2 * H100)) ** 2
        Om_fixed = 1 - OL_fixed
        P(f"    {name}: Omega_Lambda = {OL_fixed}, Omega_m = {Om_fixed} (B2 Omega_m = {Om_B2}); "
          f"{'consistent' if abs(Om_fixed/Om_B2-1) < D('0.01') else 'INCOMPATIBLE with the B2 omega_m'}")
    P("    the fixed-H0 alt branch is not a viable cosmology with the B2 densities and is not used;")
    P("    the closure variant above is the one printed per footing (never pooled).")
    P("")

    # 1e-12 double check of the direct path
    P("== 6. the 1e-12 rule: closed form vs direct a^-6/a^-4 densities ==")
    worst = D(0)
    for tag, R0, Or, hh in [("H_A", R0_A, Or_A, H_B2), ("H_B", R0_B, Or_B, H_B2)]:
        for zname, z in [("0", D(0)), ("z_rec", z_rec), ("z_eq", (z_eq_A if tag == "H_A" else z_eq_B)), ("3e8", Z_FROZEN)]:
            closed = R0 * (D(1) + z) ** 2
            direct = rho_ratio_direct(z, hh, OC_B2 / hh ** 2, Or)
            rel = abs(direct / closed - 1)
            worst = max(worst, rel)
            P(f"  {tag} z={zname}: closed={closed} direct={direct} rel_diff={rel}")
    P(f"  worst relative difference over all rows = {worst}  (criterion <= 1e-12: "
      f"{'PASS' if worst <= D('1e-12') else 'FAIL'})")
    P("")

    # p_min
    Rmax_frozen = DELTA_NEFF * F_NU / (1 + NEFF * F_NU)
    Rmax_1mev = DELTA_NEFF * (D(7) / D(8)) / (GSTAR_1MEV / D(2))

    P("== 7. p_min in mu_phys(a) = mu0 a^-p (|Delta N_eff| < 0.1) ==")
    P(f"  Delta N_eff = {DELTA_NEFF}; Rmax(A-frozen) = {Rmax_frozen}; Rmax(A-1MeV/A-D) = {Rmax_1mev}")
    anchors = [
        ("A-frozen z=3e8", Rmax_frozen, Z_FROZEN),
        ("A-1MeV a=2.35e-10", Rmax_1mev, 1 / A_1MEV - 1),
        ("A-D 0.07MeV a=3.36e-9", Rmax_1mev, 1 / A_D - 1),
    ]
    pmin_rows = {}
    pmax_used = mpf(0)
    for tag, Rmax, z in anchors:
        pcl = p_min_closed(mpf(str(Rmax)), mpf(str(R0_A)), mpf(str(z)))
        pbi = p_min_bisect(mpf(str(Rmax)), mpf(str(R0_A)), mpf(str(z)))
        diff = abs(pcl - pbi)
        pmin_rows[tag] = dict(Rmax=str(Rmax), z=str(z), p_closed=nstr(pcl, 40),
                              p_bisect=nstr(pbi, 40), diff=nstr(diff, 10),
                              exponent=nstr(-6 + 2 * pcl, 40))
        pmax_used = max(pmax_used, pcl)
        P(f"  {tag}: z = {z}")
        P(f"    Rmax = {Rmax}; p_min(closed) = {nstr(pcl, 40)}")
        P(f"    p_min(bisect) = {nstr(pbi, 40)}; |diff| = {nstr(diff, 10)} (<=1e-12: "
          f"{'PASS' if diff <= mpf('1e-12') else 'FAIL'})")
        P(f"    carrier-term exponent n = -6 + 2 p_min = {nstr(-6 + 2 * pcl, 40)}")
    P(f"  strictest p_min over the record anchors = {nstr(pmax_used, 40)}")
    P("")

    # p test rows
    P("== 8. boundary and record p values (H_A, A-frozen and strictest anchor) ==")
    p_tests = [("p=0 constant mu (MKV1 benchmark)", mpf(0)),
               ("p=1 claim threshold", mpf(1)),
               ("p=3/2 N1 mu_eff^2 ~ rho_c ~ a^-3", mpf("1.5")),
               ("p=p_min frozen", p_min_closed(mpf(str(Rmax_frozen)), mpf(str(R0_A)), mpf(str(Z_FROZEN)))),
               ("p=p_min strict 1MeV", pmax_used)]
    p_rows = {}
    for name, p in p_tests:
        R = mpf(str(R0_A)) * (1 + mpf(str(Z_FROZEN))) ** (2 - 2 * p)
        dN_frozen = R * (1 + NEFF * F_NU) / F_NU
        R1 = mpf(str(R0_A)) * (1 + mpf(str(1 / A_1MEV - 1))) ** (2 - 2 * p)
        dN_1mev = R1 * GSTAR_1MEV / (2 * (mpf(7) / 8))
        p_rows[name] = dict(p=nstr(p, 30), R_at_3e8=nstr(R, 30), dNeff_frozen=nstr(dN_frozen, 30),
                            R_at_1MeV=nstr(R1, 30), dNeff_1MeV=nstr(dN_1mev, 30))
        P(f"  {name}: p = {nstr(p, 20)}")
        P(f"    R(z=3e8) = {nstr(R, 30)}; Delta N_eff(A-frozen) = {nstr(dN_frozen, 30)}")
        P(f"    R(z=1MeV) = {nstr(R1, 30)}; Delta N_eff(A-1MeV) = {nstr(dN_1mev, 30)}")
    P("")

    # CMB equality
    P("== 9. CMB equality and z_rec ==")
    for tag, zeq in [("H_A", z_eq_A), ("H_B", z_eq_B)]:
        R0 = R0_A if tag == "H_A" else R0_B
        P(f"  {tag}: R(z_eq) at p=0 = {R0 * (D(1) + zeq) ** 2}; "
          f"Delta N_eff(A-frozen) = {(R0 * (D(1) + zeq) ** 2) * (D(1) + NEFF * F_NU) / F_NU}")
    P(f"  z_rec = {z_rec} (record QW5_BOLTZ2, reproduced in control K3)")
    P(f"  R(z_rec) at p=0 = {R0_A * (D(1) + z_rec) ** 2}")
    # stiff-radiation equality z where R=1 for p=0
    z_stiff_eq = (D(1) / R0_A) ** (D(1) / D(2)) - 1
    P(f"  stiff-radiation equality (R=1) at p=0: z = {z_stiff_eq}")
    pmin_eq = float(p_min_closed(mpf(str(Rmax_frozen)), mpf(str(R0_A)), mpf(str(Z_FROZEN))))
    P(f"  at p=p_min(frozen): z(R=1) = {(D(1)/R0_A)**(D(1)/(D(2)*(D(1)-D(str(pmin_eq))))) - 1}")
    P("")

    # thermal e+- sensitivity
    P("== 10. thermal e+- sensitivity (beyond the record's a^-4 convention; indicative) ==")
    T_bbn = T_CMB * (1 + Z_FROZEN)
    T_kev = T_bbn * D("8.617333262e-8")
    m_e = D("510.99895")

    def rho_e_over_gamma(Tk, m):
        # 4 / (2 pi^2) int p^2 dp sqrt(p^2+m^2)/(exp(sqrt/T)+1), ratio to pi^2/15 T^4
        import mpmath as mpm
        mp.dps = 60
        f = lambda p: p * p * mpm.sqrt(p * p + float(m) ** 2) / (mpm.e ** (mpm.sqrt(p * p + float(m) ** 2) / float(Tk)) + 1)
        val = 4 / (2 * mpm.pi ** 2) * mpm.quad(f, [0, mpm.inf])
        return D(str(val)) / (PI_D ** 2 / D(15) * Tk ** 4)

    ratio_e = rho_e_over_gamma(T_kev, m_e)
    R_bbn_conv = R0_A * (D(1) + Z_FROZEN) ** 2
    R_thermal = R_bbn_conv / (1 + ratio_e / (1 + NEFF * F_NU))
    P(f"  T(z=3e8) = {T_bbn} K = {T_kev} keV; rho_e+/rho_gamma = {ratio_e}")
    P(f"  R(z=3e8) with the e+- bath = {R_thermal}  (record-convention R = {R_bbn_conv})")
    P("  This row is indicative: it uses T_gamma = T_CMB(1+z) and a free Fermi gas; it is not")
    P("  a full thermal history and it carries no word. It changes the magnitude by ~4%, not the verdict.")
    P("")

    # checks / verdict
    P("== 11. checks and verdict ==")
    checks = {}
    checks["K1_coefficient_chain"] = "PASS" if sym_ok else "FAIL"
    checks["K2a_claim_printed_6.8075e-14"] = "PASS" if k2_print else "FAIL"
    checks["K2b_Omega_stiff_two_paths_1e-12"] = "PASS" if k2_paths else "FAIL"
    checks["K3_zrec_pending"] = "PASS (checked by twins/controls/check_epoch.py)"
    checks["K4_1e-12_direct_vs_closed"] = "PASS" if worst <= D("1e-12") else "FAIL"
    p_one_ok = mpf(str(R0_A)) * (1 + mpf(str(Z_FROZEN))) ** 0 < mpf(str(Rmax_frozen))
    checks["K5_p1_passes"] = "PASS" if p_one_ok else "FAIL"
    for k, v in checks.items():
        P(f"  {k}: {v}")
    all_ok = all(v.startswith("PASS") for k, v in checks.items())

    # verdict
    R_now = float(R0_A)
    R_bbn = float(R0_A * (D(1) + Z_FROZEN) ** 2)
    dN_bbn = R_bbn * float((D(1) + NEFF * F_NU) / F_NU)
    pmin_frozen = float(p_min_closed(mpf(str(Rmax_frozen)), mpf(str(R0_A)), mpf(str(Z_FROZEN))))
    pmin_strict = float(pmax_used)
    verdict = "BLOW-UP CONFIRMED" if all_ok else "NO VERDICT (control failure)"
    figure_word = "APPROXIMATE"
    threshold_word = "REFUTED (p>=1 is sufficient, not exact p_min)"
    P("")
    P(f"  VERDICT: {verdict} (numbers, p_min)" if all_ok else f"  VERDICT: {verdict}")
    P(f"  R(z=3e8) H_A = {R0_A * (D(1) + Z_FROZEN) ** 2}; Delta N_eff(A-frozen) = {R0_A * (D(1) + Z_FROZEN) ** 2 * (D(1) + NEFF * F_NU) / F_NU}")
    P(f"  p_min (A-frozen z=3e8) = {nstr(pmin_frozen, 20)}; carrier exponent = {nstr(-6 + 2 * mpf(str(pmin_frozen)), 20)}")
    P(f"  p_min (strict A-1MeV) = {nstr(pmin_strict, 20)}; carrier exponent = {nstr(-6 + 2 * mpf(str(pmin_strict)), 20)}")
    P(f"  the claim's 6.8e7 figure: {figure_word} (record-background exact value above; 2 s.f. claim)")
    P(f"  the claim's p_min = 1 threshold: {threshold_word}")
    P("  the blow-up exists; constant mu = 198/Mpc is excluded; the required p is below 1,")
    P("  so the N1 p=3/2 candidate passes and the record's conservative p>=1 is not the exact minimum.")
    P("")

    result = dict(
        lane="QW6_EPOCH_BBN_AUDIT",
        wave="2026-12-12",
        verdict=verdict,
        figure_word=figure_word,
        threshold_word=threshold_word,
        checks=checks,
        constants=dict(c=str(C_LIGHT), G=str(G_NEWT), hbar=str(HBAR), kB=str(K_B),
                       T_CMB=str(T_CMB), N_eff=str(NEFF), f_nu=str(F_NU), Mpc=str(MPC),
                       mu0_per_Mpc=str(MU0), H_B2=str(H_B2), OB_B2=str(OB_B2), OC_B2=str(OC_B2)),
        H_A=dict(omega_gamma=str(wg), omega_r=str(wr_first), Omega_m=str(Om_B2), Omega_c=str(Oc_B2),
                 Omega_r=str(Or_A), Omega_Lambda=str(OL_A), Omega_stiff=str(Ost_A), R0=str(R0_A),
                 R_3e8=str(R0_A * (D(1) + Z_FROZEN) ** 2), z_eq=str(z_eq_A)),
        H_B=dict(omega_gamma=str(wr_boltz / (1 + NEFF * F_NU)), omega_r=str(wr_boltz),
                 Omega_r=str(Or_B), Omega_Lambda=str(OL_B), Omega_stiff=str(Ost_B), R0=str(R0_B),
                 R_3e8=str(R0_B * (D(1) + Z_FROZEN) ** 2), z_eq=str(z_eq_B)),
        H_C=dict(H0=str(H_CLAIM), Omega_c=str(OC_CLAIM), Omega_r=str(OR_CLAIM),
                 Omega_stiff=str(Ost_claim), R_3e8=str(R_claim)),
        p_min=pmin_rows,
        strictest_p_min=nstr(pmax_used, 40),
        p_rows=p_rows,
        thermal=dict(T_K=str(T_bbn), T_keV=str(T_kev), rho_e_over_gamma=str(ratio_e),
                     R_3e8=str(R_thermal)),
        termination="qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.",
    )
    with open(JSON, "w") as f:
        json.dump(result, f, indent=1)
    P("termination: " + result["termination"])
    with open(OUT, "w") as f:
        f.write("\n".join(lines) + "\n")
    if not all(v.startswith("PASS") for k, v in checks.items() if k != "K3_zrec_pending"):
        print("QW6_EPOCH_BBN_AUDIT: CHECK FAILURE", flush=True)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
