#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
QW8_KERNEL_ATTR — which interpolation kernel do the record's own field equations produce,
which does its DR4 analysis use, and where does the derived-weight deep wide-binary
asymptote (w = <cos^2 psi> = 1/3) sit in the attributed kernel?

Run:
    python3 qw8ka_derive.py derive        -> qw8ka.out + QW8_KERNEL_ATTR_results.json
    python3 qw8ka_derive.py twin T1..T5   -> each twin asserts a false statement and exits 1

Everything read from the record is read-only. Nothing outside this folder is written.
No network. Every printed number carries its source file (repo-relative) and hypothesis set.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import ast
import hashlib
import json
import math
import os
import pathlib
import subprocess
import sys

sys.dont_write_bytecode = True   # never write a __pycache__ outside this lane on import of record modules

import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[2]
for _p in ("closure_2026_11_06/QX4_udg", "prep_2026/gaia_dr4_prep"):
    sys.path.insert(0, str(REPO / _p))

CAN, ALT = "canonical", "alt"
A0 = {CAN: 9.360324825027975e-11, ALT: 1.1312035414413022e-10}   # wave footings (QW8_EFE_ASYMPTOTE)
GEXT = 1.9 * A0[CAN]                                             # wide_binary_pipeline.py GEXT_PHYS
XE = {CAN: GEXT / A0[CAN], ALT: GEXT / A0[ALT]}
BAND = {CAN: (1.1614, 1.1814), ALT: (1.1917, 1.2267)}            # Arm A, Amendment 10 / PRX1 G2
W = 1.0 / 3.0                                                    # derived angular weight

SOURCES = [
    "closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md",
    "closure_2026_11_07/FINAL_THEORY_2026_11_07.md",
    "deepseek_push/DS_FINAL_2026_10_21/A2_medium/report.md",
    "deepseek_push/DS_FINAL_2026_10_21/A12_slip_theorem/report.md",
    "deepseek_push/DS_FINAL_2026_10_21/A25_kernel_conflict/report.md",
    "closure_2026_11_06/EQUATIONS_IN_ORDER.md",
    "closure_2026_11_06/QX4_udg/aqual.py",
    "closure_2026_11_06/QX8_sparc_exact_field/README.md",
    "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py",
    "prep_2026/gaia_dr4_prep/aqual_efe_full_solve_2026.py",
    "prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md",
    "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md",
    "cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md",
    "opus_48_extended_research/papers/THE_COMPLETION.md",
    "README.md",
    "STANDING.md",
    "qwen_4_push/AGENTS_2026_12_12/QW8_EFE_ASYMPTOTE/REPORT.md",
    "qwen_4_push/AGENTS_2026_12_12/QW7D_EFE_BINARY/REPORT.md",
    "qwen_4_push/AGENTS_2026_12_12/QW7D_EFE_BINARY/QW7D_EFE_BINARY_results.json",
]

OUT = []
def P(line=""):
    print(line)
    OUT.append(line)

def sha(rel):
    h = hashlib.sha256()
    with open(REPO / rel, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def git_head():
    try:
        return subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"],
                              capture_output=True, text=True, timeout=20).stdout.strip()
    except Exception:
        return "UNAVAILABLE"

# ==================================================================================================
# kernels
# ==================================================================================================
def nu_L(y):
    """K-AQUAL / Langmuir / law-S: mu = x/(1+x)  <=>  nu = (1+sqrt(1+4/y))/2."""
    y = np.asarray(y, float)
    return 0.5 * (1.0 + np.sqrt(1.0 + 4.0 / y))

def L0_L(x):
    """dln(mu)/dln(x) for mu = x/(1+x)  =  1/(1+x)  (exact)."""
    return 1.0 / (1.0 + np.asarray(x, float))

def nu_R(y):
    """K-ROUTEA / exponential / RAR: nu = 1/(1-e^{-sqrt(y)})."""
    y = np.asarray(y, float)
    s = np.sqrt(np.maximum(y, 1e-300))
    return 1.0 / (1.0 - np.exp(-s))

def dnu_R(y):
    y = np.asarray(y, float)
    s = np.sqrt(np.maximum(y, 1e-300))
    u = 1.0 - np.exp(-s)
    return -np.exp(-s) / (2.0 * s * u * u)

def nu_Q(y):
    """K-Q / a0-line / squared-excess: nu = sqrt(1+1/y)  (printed only; the record excludes it)."""
    y = np.asarray(y, float)
    return np.sqrt(1.0 + 1.0 / y)

def dnu_Q(y):
    y = np.asarray(y, float)
    return -1.0 / (2.0 * y * y * nu_Q(y))

def y_of_x_bisect(x, nu_fun, lo=1e-12, hi=1e6):
    """solve y*nu(y) = x by bisection (y nu(y) is monotone for all three kernels)."""
    f = lambda y: y * float(nu_fun(np.array([y]))[0]) - x
    flo, fhi = f(lo), f(hi)
    if flo > 0 or fhi < 0:
        raise RuntimeError("bracket failed")
    for _ in range(300):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
        if hi - lo < 1e-15 * max(1.0, hi):
            break
    return 0.5 * (lo + hi)

def entries(kernel, xe):
    """EFE-saturated tensor entries of the record's linearised operator.
    B_par = nu_e (radial response along e), B_perp = nu_e/sqrt(1+L0);
    L0 = dln(mu)/dln(x); composite sqrt((B_par+2 B_perp)/3) with the derived w = 1/3."""
    if kernel == "K-AQUAL":
        y = xe * (xe / (1.0 + xe))                      # y = x mu(x)
        nu = float(nu_L(np.array([y]))[0])
        L0 = float(L0_L(xe))
    elif kernel == "K-ROUTEA":
        y = y_of_x_bisect(xe, nu_R)
        nu = float(nu_R(np.array([y]))[0])
        dxdy = nu + y * float(dnu_R(np.array([y]))[0])
        L0 = nu / dxdy - 1.0
    elif kernel == "K-Q":
        y = y_of_x_bisect(xe, nu_Q)
        nu = float(nu_Q(np.array([y]))[0])
        dxdy = nu + y * float(dnu_Q(np.array([y]))[0])
        L0 = nu / dxdy - 1.0
    else:
        raise ValueError(kernel)
    bpar = nu
    bperp = nu / math.sqrt(1.0 + L0)
    gamma = math.sqrt((bpar + 2.0 * bperp) / 3.0)
    return dict(kernel=kernel, x_e=xe, y_e=y, mu_e=1.0 / nu, nu_e=nu, L0=L0,
                B_par=bpar, B_perp=bperp, gamma_v=gamma, w=W)

def band_grade(e):
    lo, hi = BAND[e["foot"]]
    g = e["gamma_v"]
    return dict(lo=lo, hi=hi, inside=bool(lo <= g <= hi),
                d_floor=g - lo, d_top=g - hi,
                frac_floor=(g - lo) / (hi - lo), frac_top=(hi - g) / (hi - lo))

# ==================================================================================================
# symbolic derivations (controls K1, K2, L0 identity, Green's-function substitution)
# ==================================================================================================
def sym_block():
    P("=" * 100)
    P("K1 / K2 -- SYMBOLIC DERIVATIONS OF THE TWO KERNELS FROM THE RECORD'S OWN STATEMENTS")
    P("=" * 100)
    g, gN, a0, x, y, u, theta, L0s, Y, Lam = sp.symbols(
        "g g_N a0 x y u theta L0 Y Lambda", positive=True)
    rec = {}

    # ---- K1a: form-B law  g^2/(a0+g) = g_N  <=>  g^2 = g_N(g+a0)
    P("\nK1a  form B, rule 4:  g^2/(a0+g) = g_Newton   [FORM_B_SIX_RULES.md, 61b5a0982e]")
    P("     substitute g = a0 x, g_N = a0 y; the law becomes x^2 = y(x+1).")
    law_resid = x ** 2 - y * (x + 1)
    y_from_law = sp.solve(sp.Eq(law_resid, 0), y)[0]
    P(f"       solving x^2 = y(x+1) for y:  y = {y_from_law}")
    mu_from_law = sp.simplify(y_from_law / x)
    P(f"       mu = g_N/g = y/x = {mu_from_law}  ( = x/(1+x) )")
    chk = sp.simplify(x ** 2 - y_from_law * (x + 1))
    P(f"       back-substitution x^2 = y(x+1): residual = {chk}")
    x_of_y = (y + sp.sqrt(y ** 2 + 4 * y)) / 2
    nu_of_y = sp.simplify(x_of_y / y)
    target = (1 + sp.sqrt(1 + 4 / y)) / 2
    resid_L = sp.simplify(nu_of_y - target)
    P(f"       nu(y) = x/y with x = (y+sqrt(y^2+4y))/2  ->  (1+sqrt(1+4/y))/2; residual = {resid_L}")
    rec["K1a_law_resid"] = str(sp.simplify(mu_from_law - x / (1 + x)))
    rec["K1a_nu_resid"] = str(resid_L)
    rec["K1a_ok"] = (rec["K1a_law_resid"] == "0" and chk == 0 and resid_L == 0)

    # ---- K1b: v3s action  J(Y) = Lambda - 2 a^2 [u - ln(1+u)], u = sqrt(Y)/a
    P("\nK1b  the law's action v3s:  J(Y) = Lambda - 2 a_geo^2 [u - ln(1+u)], u = sqrt(Y)/a_geo")
    P("     [FINAL_THEORY_2026_11_07.md, 2283e4ea1e]")
    a = sp.symbols("a", positive=True)
    uY = sp.sqrt(Y) / a
    J = Lam - 2 * a ** 2 * (uY - sp.log(1 + uY))
    JY = sp.simplify(sp.diff(J, Y))
    one_plus = sp.simplify(1 + JY - uY / (1 + uY))
    P(f"       1 + J_Y - u/(1+u) = {one_plus}   (u = sqrt(Y)/a_geo)")
    P("       static weak field: |A| = g, so u = (g/c^2)/a_geo = g/a0 = x, hence mu = x/(1+x).")
    rec["K1b_resid"] = str(one_plus)
    rec["K1b_ok"] = (one_plus == 0)

    # ---- K1c: A2/A12 two-state lattice free energy
    P("\nK1c  the two-state lattice:  K W_full = a0^2[-theta - ln(1-theta)],  K W_full'(u) = a0 theta/(1-theta) = g")
    P("     [A2_medium/report.md f775a7e6c5 eq.(8); A12_slip_theorem/report.md 899674d26 K10, residual 0]")
    Wf = a0 ** 2 * (-theta - sp.log(1 - theta))
    dW_du = sp.simplify(sp.diff(Wf.subs(theta, u / a0), u))     # d/du of a0^2(-u/a0 - ln(1-u/a0))
    g_expr = a0 * theta / (1 - theta)
    chk1 = sp.simplify(dW_du - g_expr.subs(theta, u / a0))
    P(f"       K W_full'(u) - a0*theta/(1-theta) = {chk1}")
    gN_expr = sp.simplify(g_expr - a0 * theta)                   # g_N = g - u, u = a0 theta
    chk2 = sp.simplify(gN_expr - (a0 * theta ** 2 / (1 - theta)))
    P(f"       g_N = g - u = a0 theta^2/(1-theta); residual = {chk2}")
    chk3 = sp.simplify(g_expr ** 2 - gN_expr * (g_expr + a0))
    P(f"       g^2 = g_N(g+a0); residual = {chk3}")
    x_theta = sp.simplify(g_expr / a0)
    theta_x = sp.simplify(sp.solve(sp.Eq(x_theta, x), theta)[0])
    P(f"       x = g/a0 = theta/(1-theta)  ->  theta = {theta_x}  = mu(x)")
    rec["K1c_resid"] = f"{chk1}, {chk2}, {chk3}"
    rec["K1c_ok"] = (chk1 == 0 and chk2 == 0 and chk3 == 0 and sp.simplify(theta_x - x / (1 + x)) == 0)

    # ---- K2a: Route A pair
    P("\nK2a  Route A:  mu(u) = 1 - e^{-u},  x(u) = u^2/mu,  u = sqrt(y)   [STANDING.md 146b8ca2b9;")
    P("     THE_COMPLETION.md 55d7c5aea1 sec 1.1; f23 K1a; Amendment 8(a)]")
    muR = 1 - sp.exp(-u)
    xR = u ** 2 / muR
    nuR = sp.simplify(xR / u ** 2)
    resid_R = sp.simplify(nuR - 1 / (1 - sp.exp(-sp.sqrt(u ** 2))))
    P(f"       nu = x/y - (1-e^-sqrt(y))^-1 = {resid_R}   (y = u^2)")
    rec["K2a_resid"] = str(resid_R)
    rec["K2a_ok"] = (resid_R == 0)

    # ---- K2b: the a0-line, and the record's printed equivalence is FALSE
    P("\nK2b  the a0-line:  g_obs^2 - g_bar^2 = a0 g_bar   <=>   nu(y) = sqrt(1+1/y)")
    resid_Q = sp.simplify((x ** 2 - y ** 2 - y).subs(x, y * sp.sqrt(1 + 1 / y)))
    P(f"       x^2 - y^2 - y with x = y*sqrt(1+1/y): residual = {resid_Q}")
    diff_at_1 = float((sp.sqrt(2) - 1 / (1 - sp.exp(-1))).evalf())
    P("     The record's README L239-243 prints the a0-line and nu = 1/(1-e^-sqrt y) in the same displayed")
    P("     block, as 'the exact algebraic law ... and the operative interpolation kernel' (no operator")
    P("     between them). They are different functions:")
    P(f"       nu_Q(1) - nu_R(1) = sqrt(2) - 1/(1-e^-1) = {diff_at_1:+.9f}   (NOT zero)")
    yg = np.logspace(-6, 6, 20001)
    d_QR = float(np.max(np.abs(nu_Q(yg) - nu_R(yg))))
    d_QL = float(np.max(np.abs(nu_Q(yg) - nu_L(yg))))
    P(f"       max |nu_Q - nu_R| = {d_QR:.6f},  max |nu_Q - nu_L| = {d_QL:.6f} over y in [1e-6,1e6]")
    rec["K2b_a0line_resid"] = str(resid_Q)
    rec["K2b_false_equivalence_gap_at_1"] = diff_at_1
    rec["K2b_max_abs_nuQ_minus_nuR"] = d_QR
    rec["K2b_ok"] = (resid_Q == 0 and abs(diff_at_1) > 0.1)

    # ---- L0 identity, parameterised by u for the Route A kernel
    P("\nL0   L0 = dln(mu)/dln(x) = nu/(dx/dy) - 1, for both kernels (symbolic, parameter u)")
    muL = x / (1 + x)
    L0_L_expr = sp.simplify(x * sp.diff(muL, x) / muL)
    P(f"     K-AQUAL:  x mu'/mu = {L0_L_expr}   ( = 1/(1+x) )")
    rec["L0_L_resid"] = str(sp.simplify(L0_L_expr - 1 / (1 + x)))
    rec["L0_L_value"] = str(L0_L_expr)
    muRu = 1 - sp.exp(-u)
    xRu = u ** 2 / muRu
    nuRu = xRu / u ** 2
    dxdy_u = sp.simplify(sp.diff(xRu, u) / sp.diff(u ** 2, u))
    L0_param = sp.simplify(nuRu / dxdy_u - 1)
    L0_direct = sp.simplify(sp.diff(sp.log(muRu), u) / sp.diff(sp.log(xRu), u))
    L0_resid_R = sp.simplify(L0_param - L0_direct)
    P(f"     K-ROUTEA:  nu/(dx/dy) - 1  -  dln(mu)/dln(x) = {L0_resid_R}   (parameter u)")
    rec["L0_R_resid"] = str(L0_resid_R)
    rec["L0_R_value"] = str(L0_param)
    rec["L0_ok"] = (L0_resid_R == 0 and rec["L0_L_resid"] == "0")

    # ---- Green's-function substitution for the tensor
    P("\nK3a  tensor: the record's linearised operator mu0[nabla^2 + L0 (e.grad)^2]")
    P("     [aqual_efe_full_solve_2026.py PART A/B: B_par = nu0, B_perp = nu0/sqrt(1+L0)]")
    kp, kq, L0g = sp.symbols("k_par k_perp L0", positive=True)
    lhs = (kp ** 2 + kq ** 2) * (1 + L0g * kp ** 2 / (kp ** 2 + kq ** 2))
    rhs = kp ** 2 * (1 + L0g) + kq ** 2
    P(f"       k^2(1+L0 cos^2) - [k_par^2(1+L0)+k_perp^2] = {sp.simplify(lhs - rhs)}")
    P("       k_par = sqrt(1+L0) k'_par, dk_par = sqrt(1+L0) dk'_par  =>  integral = (1/sqrt(1+L0))/|xi|,")
    P("       xi_par = x_par/sqrt(1+L0);  phi = -G M/(mu0 r sqrt(1+L0 sin^2 theta));")
    P("       g_r = GM/(mu0 r^2 sqrt(1+L0 sin^2 theta))  =>  B(0) = nu0,  B(90deg) = nu0/sqrt(1+L0).")
    P("       (K3 verifies the two endpoint values numerically from this closed form, below.)")
    rec["K3a_resid"] = str(sp.simplify(lhs - rhs))
    rec["K3a_ok"] = (sp.simplify(lhs - rhs) == 0)
    return rec

def green_check(L0v, nuv):
    """Numerically differentiate phi = -GM/(mu0 r sqrt(1+L0 sin^2 th)), mu0 = 1/nu, GM = 1;
    return B(0), B(90): the two entries of the record's tensor."""
    GM_over_mu0 = nuv
    def phi(r, th):
        return -GM_over_mu0 / (r * math.sqrt(1.0 + L0v * math.sin(th) ** 2))
    out = {}
    for th_deg, key in ((0.0, "par"), (90.0, "perp")):
        th = math.radians(th_deg)
        r, h = 1.0, 1e-6
        dphidr = (phi(r + h, th) - phi(r - h, th)) / (2 * h)
        g = -dphidr
        out[key] = abs(g) * r * r            # GM = 1; mu0 = 1/nu carried inside phi
    return out

def w2_closed(bperp, bpar):
    """exact <sqrt(B(psi))> for B = bperp + (bpar-bperp) cos^2 psi, isotropic pair axes (W2 companion):
    int_0^1 sqrt(a + b u^2) du = sqrt(a+b)/2 + a/(2 sqrt(b)) asinh(sqrt(b/a))."""
    a = float(bperp)
    b = float(bpar) - a
    return math.sqrt(a + b) / 2.0 + a / (2.0 * math.sqrt(b)) * math.asinh(math.sqrt(b / a))

# ==================================================================================================
# read the record's own code (read-only)
# ==================================================================================================
def extract_function(rel, name):
    """AST-extract a top-level function from a record file and exec it alone (no side effects)."""
    src = (REPO / rel).read_text()
    tree = ast.parse(src)
    nodes = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == name]
    if not nodes:
        raise RuntimeError(f"{name} not found in {rel}")
    mod = ast.Module(body=nodes, type_ignores=[])
    ns = {"np": np, "numpy": np}
    exec(compile(mod, "<extracted>", "exec"), ns)
    return ns[name], ast.get_source_segment(src, nodes[0])

def read_record_code():
    P("=" * 100)
    P("K4 -- THE RECORD'S OWN CODE, EXECUTED READ-ONLY")
    P("=" * 100)
    out = {}

    # QX4 exact-field mu
    sys.path.insert(0, str(REPO / "closure_2026_11_06" / "QX4_udg"))
    import aqual  # noqa: E402
    mu_qx4 = float(aqual.mu_fn(np.array([1.9]), False)[0])
    P(f"\nQX4 aqual.py mu_fn(1.9) = {mu_qx4:.12f}   (closure_2026_11_06/QX4_udg/aqual.py, beabff85b5)")
    P(f"     x/(1+x)             = {1.9/2.9:.12f}   |d| = {abs(mu_qx4-1.9/2.9):.3e}")
    out["qx4_mu_fn_1p9"] = mu_qx4
    out["qx4_equals_langmuir"] = abs(mu_qx4 - 1.9 / 2.9) < 1e-15

    # wide_binary_pipeline: its own kernel comment, closure inversion, targets
    sys.path.insert(0, str(REPO / "prep_2026" / "gaia_dr4_prep"))
    import wide_binary_pipeline as wbp  # noqa: E402
    ye_can = float(wbp.y_extN(wbp.A0_CAN))
    ye_alt = float(wbp.y_extN(wbp.A0_ALT))
    y_lawS_can = 1.9 ** 2 / (1 + 1.9)
    y_routea_can = y_of_x_bisect(1.9, nu_R)
    P(f"\nwide_binary_pipeline.py (2a18b570e8):  y_newt_from_obs(1.9) = {wbp.y_newt_from_obs(1.9):.12f}")
    P(f"     y_extN(A0_CAN) = {ye_can:.9f}   y_extN(A0_ALT) = {ye_alt:.9f}")
    P(f"     law-S inversion   y = x^2/(1+x)      = {y_lawS_can:.9f}   |d| = {abs(ye_can-y_lawS_can):.3e}")
    P(f"     Route A inversion  y = x(1-e^-sqrt y) = {y_routea_can:.9f}   |d| = {abs(ye_can-y_routea_can):.3e}")
    P("     => the pipeline's closure inversion is the a0-line's (x^2 = y^2 + y), NOT law S and NOT Route A.")
    P(f"     in-force targets: {wbp.GAMMA_TARGET} / {wbp.GAMMA_TARGET_TOP} / "
      f"{wbp.GAMMA_TARGET_ALT} / {wbp.GAMMA_TARGET_ALT_TOP}")
    out["pipeline_y_extN_can"] = ye_can
    out["pipeline_y_extN_alt"] = ye_alt
    out["pipeline_y_lawS_can"] = y_lawS_can
    out["pipeline_y_routea_can"] = y_routea_can
    out["pipeline_targets"] = [wbp.GAMMA_TARGET, wbp.GAMMA_TARGET_TOP,
                               wbp.GAMMA_TARGET_ALT, wbp.GAMMA_TARGET_ALT_TOP]
    out["pipeline_inversion_is_a0line"] = abs(ye_can - y_of_x_bisect(1.9, nu_Q)) < 1e-9

    # the full-solve script's nu(), AST-extracted (the file is not imported: it runs a full solve at import)
    rel = "prep_2026/gaia_dr4_prep/aqual_efe_full_solve_2026.py"
    nu_fun, nu_src = extract_function(rel, "nu")
    yg = np.logspace(-6, 3, 41)
    maxd = float(np.max(np.abs(nu_fun(yg) - nu_R(yg))))
    P(f"\naqual_efe_full_solve_2026.py (cfadb658c0) PART A `def nu`, AST-extracted (not imported):")
    for ln in nu_src.strip().splitlines():
        P("       " + ln)
    P(f"     max |nu_record(y) - 1/(1-e^-sqrt y)| = {maxd:.3e} over y in [1e-6,1e3]")
    out["fullsolve_nu_maxdiff_vs_R"] = maxd
    out["fullsolve_nu_is_R"] = maxd < 1e-15
    return out

# ==================================================================================================
# record-number reproductions
# ==================================================================================================
def reproduce_record(num):
    P("=" * 100)
    P("K5 -- THE RECORD'S OWN PRINTED NUMBERS, REPRODUCED FROM THE KERNELS DERIVED HERE")
    P("=" * 100)
    out = {}
    q = json.load(open(REPO / "qwen_4_push/AGENTS_2026_12_12/QW7D_EFE_BINARY/QW7D_EFE_BINARY_results.json"))
    for f in (CAN, ALT):
        bpar = q["V3"][f]["b_par_pred"]
        bperp = q["V3"][f]["b_perp_pred"]
        e = entries("K-AQUAL", XE[f])
        d1, d2 = abs(e["B_par"] - bpar), abs(e["B_perp"] - bperp)
        P(f"\nQW7D_EFE_BINARY_results.json V3.{f}: b_par_pred = {bpar:.12f}, b_perp_pred = {bperp:.12f}")
        P(f"     this lane, K-AQUAL: B_par = {e['B_par']:.12f}, B_perp = {e['B_perp']:.12f}   "
          f"|d| = {d1:.3e} / {d2:.3e}")
        out[f"qw7d_{f}_d_par"] = d1
        out[f"qw7d_{f}_d_perp"] = d2
    # Amendment 10(a): B_par = nu(y_extN) = 1.4732, B_perp = 1.2598, L0 = 0.3674 (canonical)
    eR = entries("K-ROUTEA", XE[CAN])
    P(f"\nAmendment 10(a) (PREREGISTRATION_DR4.md a553a4a663): nu = 1.4732, B_perp = 1.2598, L0 = 0.3674")
    P(f"     this lane, K-ROUTEA canonical: nu = {eR['nu_e']:.7f}, B_perp = {eR['B_perp']:.7f}, L0 = {eR['L0']:.7f}")
    out["amend10_dnu"] = abs(eR["nu_e"] - 1.4732)
    out["amend10_dperp"] = abs(eR["B_perp"] - 1.2598)
    out["amend10_dL0"] = abs(eR["L0"] - 0.3674)
    # A3 superseded MI average: sqrt[(dx/dy + 2 nu)/3] = 1.1582 ; A4 AQUAL average sqrt[(par+2perp)/3]
    dxdy = eR["nu_e"] / (1.0 + eR["L0"])
    mi_avg = math.sqrt((dxdy + 2.0 * eR["nu_e"]) / 3.0)
    P(f"\nPART A A3 (superseded MI): sqrt[(dx/dy+2nu)/3] = {mi_avg:.6f}  (record 1.1582, |d| = {abs(mi_avg-1.1582):.2e})")
    P(f"PART A A4 (K-ROUTEA AQUAL): sqrt[(par+2perp)/3] = {eR['gamma_v']:.6f}  (record 1.153674)")
    out["A3_mi_avg"] = mi_avg
    out["A4_routea_avg"] = eR["gamma_v"]
    # Amendment 8(c) four-kernel table at x_ext = 1.89929
    P("\nAmendment 8(c) (PREREGISTRATION_DR4.md) four kernels at the wide-binary external field:")
    x8 = 1.89929

    def y_alpha2(xv):
        """alpha=2 inertia kernel K = sqrt(z/(1+z)), z = x^2: y = x^2/sqrt(1+x^2), nu = x/y."""
        return xv * xv / math.sqrt(1.0 + xv * xv)

    cell = {
        "Route A": float(nu_R(np.array([y_of_x_bisect(x8, nu_R)]))[0]),
        "alpha=1 (a0-line)": float(nu_Q(np.array([y_of_x_bisect(x8, nu_Q)]))[0]),
        "alpha=2": x8 / y_alpha2(x8),
        "Milgrom simple (K-AQUAL)": float(nu_L(np.array([x8 * x8 / (1.0 + x8)]))[0]),
    }
    printed = {"Route A": 1.47342, "alpha=1 (a0-line)": 1.29733, "alpha=2": 1.13014,
               "Milgrom simple (K-AQUAL)": 1.52651}
    for k in cell:
        P(f"     {k:26s} this lane {cell[k]:.5f}   record {printed[k]:.5f}   |d| = {abs(cell[k]-printed[k]):.2e}")
    out["amend8c_table"] = {k: {"lane": cell[k], "record": printed[k]} for k in cell}
    out["amend8c_max_d"] = max(abs(cell[k] - printed[k]) for k in cell)

    # K5c: the composite from the record's OWN solver values (not the analytic tensor)
    P("\nK5c solver-grade companion (the record's own nonlinear PDE values, not the analytic tensor):")
    for f in (CAN, ALT):
        bp = float(q["V3"][f]["b_par"]); bq = float(q["V3"][f]["b_perp"])
        gs = math.sqrt((bp + 2.0 * bq) / 3.0)
        ga = entries("K-AQUAL", XE[f])["gamma_v"]
        lo, hi = BAND[f]
        P(f"     {f}: QW7D V3 solver B_par = {bp:.6f}, B_perp = {bq:.6f} -> composite {gs:.6f} "
          f"(analytic {ga:.6f}, rel {abs(gs/ga-1):.2e}); band [{lo}, {hi}] -> "
          f"{'IN' if lo <= gs <= hi else 'OUT'}, d_floor {gs-lo:+.6f}, d_top {hi-gs:+.6f}")
        out[f"solver_composite_{f}"] = gs
        out[f"solver_composite_rel_{f}"] = abs(gs / ga - 1.0)
    # K-ROUTEA: Amendment 10's printed PDE response
    gs_r = math.sqrt((1.4732 + 2.0 * 1.2598) / 3.0)
    ga_r = entries("K-ROUTEA", XE[CAN])["gamma_v"]
    P(f"     canonical, Amendment 10 printed PDE response B_par = 1.4732, B_perp = 1.2598 -> composite "
      f"{gs_r:.6f} (analytic {ga_r:.6f}, rel {abs(gs_r/ga_r-1):.2e})")
    out["solver_composite_R_can"] = gs_r
    out["solver_composite_R_rel_can"] = abs(gs_r / ga_r - 1.0)
    return out

# ==================================================================================================
# Monte Carlo (K6)
# ==================================================================================================
def monte_carlo(kernel, xe, n=2_000_000, seed=20261213):
    rng = np.random.default_rng(seed)
    v = rng.normal(size=(n, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    mu2 = v[:, 2] ** 2                     # cos^2 psi against e = z, headless axis
    e = entries(kernel, xe)
    B = e["B_perp"] + (e["B_par"] - e["B_perp"]) * mu2
    mean_mu2 = float(mu2.mean())
    se_mu2 = float(mu2.std(ddof=1) / math.sqrt(n))
    mean_B = float(B.mean())
    se_B = float(B.std(ddof=1) / math.sqrt(n))
    gv = np.sqrt(B)
    mean_g = float(gv.mean())
    se_g = float(gv.std(ddof=1) / math.sqrt(n))
    closed_B = e["B_perp"] + (e["B_par"] - e["B_perp"]) * W
    closed_w2 = w2_closed(e["B_perp"], e["B_par"])
    return dict(n=n, seed=seed, mean_mu2=mean_mu2, se_mu2=se_mu2,
                z_mu2=(mean_mu2 - W) / se_mu2,
                closed_B=closed_B, mean_B=mean_B, se_B=se_B, z_B=(mean_B - closed_B) / se_B,
                closed_gamma=math.sqrt(closed_B), closed_W2=closed_w2, mean_gamma_avgB=mean_g,
                se_g=se_g, z_g=(mean_g - closed_w2) / se_g)

# ==================================================================================================
# twins
# ==================================================================================================
def twin(name):
    """Each twin asserts something FALSE and must exit 1. Returns the printed evidence."""
    yg = np.logspace(-6, 6, 20001)
    if name == "T1":
        mx = float(np.max(np.abs(nu_L(yg) - nu_R(yg))))
        P(f"T1 asserts: the record's own law g^2/(a0+g)=g_N yields nu = 1/(1-e^-sqrt y), |d| <= 1e-12")
        P(f"   max |nu_L - nu_R| = {mx:.6f} at y in [1e-6,1e6]  ->  assertion "
          f"{'HELD (TWIN PASSED: CRITERIA WRONG)' if mx <= 1e-12 else 'FAILED (twin bites, exit 1)'}")
        return mx <= 1e-12, mx
    if name == "T2":
        import wide_binary_pipeline as wbp
        got = float(wbp.y_extN(wbp.A0_CAN)); want = 1.9 ** 2 / (1 + 1.9)
        P(f"T2 asserts: the DR4 pipeline's y_extN is the form-B law's inversion, y = x^2/(1+x)")
        P(f"   pipeline = {got:.9f}, law S = {want:.9f}, |d| = {abs(got-want):.6f}  ->  assertion "
          f"{'HELD (TWIN PASSED: CRITERIA WRONG)' if abs(got-want) <= 1e-9 else 'FAILED (twin bites, exit 1)'}")
        return abs(got - want) <= 1e-9, abs(got - want)
    if name == "T3":
        eL = entries("K-AQUAL", XE[CAN]); eR = entries("K-ROUTEA", XE[CAN])
        d = abs(eL["gamma_v"] - eR["gamma_v"])
        P(f"T3 asserts: the record owns ONE kernel — its field equations and its DR4 analysis agree")
        P(f"   field-equation kernel {eL['gamma_v']:.6f} vs DR4 kernel {eR['gamma_v']:.6f}, |d| = {d:.6f}"
          f"  ->  assertion {'HELD (TWIN PASSED: CRITERIA WRONG)' if d <= 1e-6 else 'FAILED (twin bites, exit 1)'}")
        return d <= 1e-6, d
    if name == "T4":
        eR = entries("K-ROUTEA", XE[CAN]); eRa = entries("K-ROUTEA", XE[ALT])
        ok = (eR["gamma_v"] >= BAND[CAN][0]) and (eRa["gamma_v"] >= BAND[ALT][0])
        P(f"T4 asserts: the asymptote in the DR4 kernel is inside both band floors")
        P(f"   canonical {eR['gamma_v']:.6f} vs floor {BAND[CAN][0]} (d {eR['gamma_v']-BAND[CAN][0]:+.6f}); "
          f"alt {eRa['gamma_v']:.6f} vs floor {BAND[ALT][0]} (d {eRa['gamma_v']-BAND[ALT][0]:+.6f})"
          f"  ->  assertion {'HELD (TWIN PASSED: CRITERIA WRONG)' if ok else 'FAILED (twin bites, exit 1)'}")
        return ok, (eR["gamma_v"] - BAND[CAN][0], eRa["gamma_v"] - BAND[ALT][0])
    if name == "T5":
        eL = entries("K-AQUAL", XE[CAN]); eR = entries("K-ROUTEA", XE[CAN])
        d = abs(eL["gamma_v"] - eR["gamma_v"]); wid = BAND[CAN][1] - BAND[CAN][0]
        P(f"T5 asserts: the derived-weight asymptote is kernel-independent, |d| < band width {wid:.4f}")
        P(f"   |d| = {d:.6f}  ->  assertion {'HELD (TWIN PASSED: CRITERIA WRONG)' if d < wid else 'FAILED (twin bites, exit 1)'}")
        return d < wid, d
    raise ValueError(name)

TWIN_NAMES = ["T1", "T2", "T3", "T4", "T5"]

# ==================================================================================================
# derive
# ==================================================================================================
def derive():
    head = git_head()
    P("QW8_KERNEL_ATTR — KERNEL ATTRIBUTION AND THE DERIVED-WEIGHT WIDE-BINARY ASYMPTOTE")
    P("qwen_4_push wave 2026-12-12.  Information only: adopts nothing, changes no gate word.")
    P("kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.")
    P(f"HEAD at run: {head}")
    P("Sources (repo-relative, sha256 of the bytes read):")
    src_hashes = {}
    for s in SOURCES:
        src_hashes[s] = sha(s)
        P(f"   {s}")
        P(f"      sha256 {src_hashes[s]}")
    sym = sym_block()
    code = read_record_code()

    P("=" * 100)
    P("THE ATTRIBUTION — DERIVED, NOT ASSUMED")
    P("=" * 100)
    P("\n(A) THE RECORD'S OWN FIELD EQUATIONS.")
    P("    form B rule 4: g^2/(a0+g) = g_Newton  [FORM_B_SIX_RULES.md 61b5a0982e]")
    P("    the law's action v3s: J(Y) = Lambda - 2 a_geo^2[u - ln(1+u)]  =>  1+J_Y = u/(1+u)")
    P("      [FINAL_THEORY_2026_11_07.md 2283e4ea1e]")
    P("    the two-state lattice: K W_full' = a0 theta/(1-theta) = g, g_N = g-u = u^2/(a0-u)")
    P("      => g^2 = g_N(g+a0)  [A2_medium f775a7e6c5 eq.(8); A12 899674d26 K10 residual 0]")
    P("    the certified static chain: 1+J_Y = mu(u) = u/(1+u); div[mu grad psi] = 4 pi G rho;")
    P("      mu(g/a0) g = g_N <=> g^2 = g_N(g+a0)  [EQUATIONS_IN_ORDER.md d71ed082de steps 2.3/2.5/4.1;")
    P("      Lean QX1.one_add_JY_is_mu, QX1.balance_iff_lawS]")
    P("    the exact-field solver: mu_fn(x) = x/(1+x)  [QX4_udg/aqual.py beabff85b5];")
    P("      'the action's exact static field, AQUAL with mu = x/(1+x)' [QX8 README 3ba7c78ce6]")
    P("    the record's own determination: A25_kernel_conflict 14/14, CLOSED-DERIVED,")
    P("      'the framework's kernel is the Langmuir/simple nu_L = (1+sqrt(1+4/y))/2' [38f3f83b77]")
    P("    => every route lands on mu = x/(1+x), nu = (1+sqrt(1+4/y))/2: **K-AQUAL**.")
    P("\n(B) THE RECORD'S DR4 ANALYSIS.")
    P("    in-force pipeline kernel: nu(y) = 1/(1-e^-sqrt y)  [wide_binary_pipeline.py 2a18b570e8,")
    P("      comment 'Amendment 8 adopted the EXPONENTIAL kernel']")
    P("    filed full nonlinear solve: `def nu` = 1/(1-e^-sqrt y), and mu_of_x solves 1-mu = e^-sqrt(x mu)")
    P("      [aqual_efe_full_solve_2026.py cfadb658c0 PART A]")
    P("    Amendment 8(a): 'THE FRAMEWORK HAS CHANGED ITS KERNEL ... nu(y)=1/(1-e^-sqrt y)';")
    P("    Amendment 10(a) tensor: B_par = nu(y_extN) = 1.4732, B_perp = 1.2598, L0 = 0.3674 — Route A numbers")
    P("    [PREREGISTRATION_DR4.md a553a4a663]; PRX1 sec 3: 'G2's line is Arm A's band, the law's own forecast'")
    P("    => every route lands on nu = 1/(1-e^-sqrt y): **K-ROUTEA**.")
    P("\n(C) ONE KERNEL OR TWO?  (A) = K-AQUAL and (B) = K-ROUTEA.  They are different functions:")
    yg = np.logspace(-6, 6, 20001)
    P(f"    max |nu_K-AQUAL - nu_K-ROUTEA| = {float(np.max(np.abs(nu_L(yg)-nu_R(yg)))):.6f} over y in [1e-6,1e6].")
    P("    The record knows they differ: Amendment 8(c) lists 'Milgrom simple' 1.52651 beside Route A 1.47342")
    P("    at the same external field. The premise of the question — one kernel used by the field equations")
    P("    and by the DR4 analysis — is FALSE for this record. Word: MIXED.")
    P("\n    Printed beside it (a third kernel of the record, never a word candidate): the DR4 pipeline's own")
    P("    closure inversion, y_newt_from_obs, is the a0-line's x^2 = y^2+y (Amendment 8(c)'s alpha=1),")
    P("    neither law S nor Route A. It is the record's third kernel in the same machinery; it is reported")
    P("    and not used for any number of this lane.")

    P("=" * 100)
    P("THE NUMBERS — DERIVED-WEIGHT DEEP ASYMPTOTE, EVERY KERNEL, BOTH FOOTINGS, NEVER POOLED")
    P("=" * 100)
    P(f"x_e = g_ext/a0 with g_ext = 1.9 a0_can = {GEXT:.10e} m/s^2; w = <cos^2 psi> = 1/3 (derived).")
    allnum = {}
    for f in (CAN, ALT):
        allnum[f] = {}
        P(f"\n--- footing {f}: x_e = {XE[f]:.9f}")
        for k in ("K-AQUAL", "K-ROUTEA", "K-Q"):
            e = entries(k, XE[f]); e["foot"] = f
            gr = band_grade(e)
            P(f"  {k:9s} y_e = {e['y_e']:.9f}  nu_e = {e['nu_e']:.9f}  L0 = {e['L0']:.9f}")
            P(f"            B_par = {e['B_par']:.9f}  B_perp = {e['B_perp']:.9f}  gamma_v = {e['gamma_v']:.9f}")
            P(f"            band [{gr['lo']}, {gr['hi']}]  {'IN' if gr['inside'] else 'OUT'}   "
              f"d_floor = {gr['d_floor']:+.6f} ({gr['frac_floor']:+.4f} of width), "
              f"d_top = {gr['d_top']:+.6f} ({gr['frac_top']:+.4f} of width)")
            e["grade"] = gr
            allnum[f][k] = e
    P("\nKernel spread (same formula, same derived weight, different kernel):")
    for f in (CAN, ALT):
        d = allnum[f]["K-AQUAL"]["gamma_v"] - allnum[f]["K-ROUTEA"]["gamma_v"]
        wid = BAND[f][1] - BAND[f][0]
        P(f"  {f}: K-AQUAL - K-ROUTEA = {d:+.6f}  (band width {wid:.4f}; "
          f"{'exceeds' if abs(d) > wid else 'within'} the width)")
    P("\nWhat the attribution does to the word (QW8_EFE_ASYMPTOTE's derived weight, unchanged):")
    P(f"  * in the kernel the record's own field equations produce (K-AQUAL): "
      f"{allnum[CAN]['K-AQUAL']['gamma_v']:.6f} / {allnum[ALT]['K-AQUAL']['gamma_v']:.6f} — "
      f"IN BAND on both footings (margins +0.015977/-0.004023 and +0.021100/-0.013900).")
    P(f"  * in the kernel the band itself was computed in (K-ROUTEA): "
      f"{allnum[CAN]['K-ROUTEA']['gamma_v']:.6f} / {allnum[ALT]['K-ROUTEA']['gamma_v']:.6f} — "
      f"BELOW both floors by 0.007726 / 0.000682.")
    P("  * the band is a K-ROUTEA object (Amendment 10). The like-for-like grade (same kernel on both")
    P("    sides) is therefore the second line, and it MISSES both floors. The first line is a cross-kernel")
    P("    comparison: it needs a K-AQUAL band that the record has never computed (QW8_EFE_ASYMPTOTE sec 6")
    P("    step 1). Both are printed; neither is called 'the' answer; they are never pooled.")

    P("=" * 100)
    P("K6 -- MONTE CARLO OVER ISOTROPIC PAIR AXES (controls the angular weight and both composites)")
    P("=" * 100)
    mc = {}
    for k in ("K-AQUAL", "K-ROUTEA"):
        for f in (CAN, ALT):
            m = monte_carlo(k, XE[f])
            mc[f"{k}/{f}"] = m
            P(f"  {k:9s} {f:9s} <cos^2> = {m['mean_mu2']:.6f} +- {m['se_mu2']:.2e} (z {m['z_mu2']:+.2f}); "
              f"<B> = {m['mean_B']:.6f} +- {m['se_B']:.2e} vs {m['closed_B']:.6f} (z {m['z_B']:+.2f}); "
              f"sqrt(<B>) = {m['closed_gamma']:.6f} [W1]; <sqrt(B)> = {m['mean_gamma_avgB']:.6f} +- {m['se_g']:.2e} "
              f"vs {m['closed_W2']:.6f} [W2] (z {m['z_g']:+.2f})")
    P("  (|z| <= 3 required; N = 2e6, seed 20261213.)")

    P("=" * 100)
    P("CONTROLS AND TWINS")
    P("=" * 100)
    gc = {}
    for k in ("K-AQUAL", "K-ROUTEA"):
        e = allnum[CAN][k]
        gv = green_check(e["L0"], e["nu_e"])
        gc[k] = gv
        P(f"  K3 {k:9s} L0 = {e['L0']:.9f}: Green's-function endpoints B(0) = {gv['par']:.9f} "
          f"(nu = {e['nu_e']:.9f}, rel {abs(gv['par']/e['nu_e']-1):.2e}); "
          f"B(90) = {gv['perp']:.9f} (nu/sqrt(1+L0) = {e['B_perp']:.9f}, rel {abs(gv['perp']/e['B_perp']-1):.2e})")
    P("  K1/K2/L0 symbolic residuals: "
      f"K1a {sym['K1a_law_resid']}/{sym['K1a_nu_resid']}, K1b {sym['K1b_resid']}, K1c {sym['K1c_resid']}, "
      f"K2a {sym['K2a_resid']}, K2b {sym['K2b_a0line_resid']}, L0 {sym['L0_R_resid']}")
    P(f"  K2b the record's printed a0-line<->Route A equivalence is FALSE: gap at y=1 = "
      f"{sym['K2b_false_equivalence_gap_at_1']:+.6f}; max |nu_Q-nu_R| = {sym['K2b_max_abs_nuQ_minus_nuR']:.6f}")
    P(f"  K4 QX4 mu_fn(1.9) = {code['qx4_mu_fn_1p9']:.12f}; pipeline y_extN = {code['pipeline_y_extN_can']:.9f} "
      f"(a0-line inversion: {code['pipeline_inversion_is_a0line']}); full-solve nu is Route A: {code['fullsolve_nu_is_R']}")
    rep = {}
    P("\n  K5 reproductions of the record's printed numbers (see block above):")
    rep = reproduce_record(None)

    P("\nTwins (each asserts a FALSE statement; the twin run must exit 1):")
    tw = {}
    for t in TWIN_NAMES:
        P(f"\n  --- {t}")
        held, val = twin(t)
        tw[t] = {"assertion_held": bool(held), "value": (val if not isinstance(val, tuple) else list(val))}
        P(f"      asserted-true: {held}  (required: False)")
    twins_ok = all(not v["assertion_held"] for v in tw.values())

    ctrl = {
        "K1a_ok": sym["K1a_ok"], "K1b_ok": sym["K1b_ok"], "K1c_ok": sym["K1c_ok"],
        "K2a_ok": sym["K2a_ok"], "K2b_ok": sym["K2b_ok"], "L0_ok": sym["L0_ok"],
        "K3a_symbolic_ok": sym["K3a_ok"],
        "K3_green_rel_L": {"par": abs(gc["K-AQUAL"]["par"]/allnum[CAN]["K-AQUAL"]["nu_e"]-1),
                           "perp": abs(gc["K-AQUAL"]["perp"]/allnum[CAN]["K-AQUAL"]["B_perp"]-1)},
        "K3_green_rel_R": {"par": abs(gc["K-ROUTEA"]["par"]/allnum[CAN]["K-ROUTEA"]["nu_e"]-1),
                           "perp": abs(gc["K-ROUTEA"]["perp"]/allnum[CAN]["K-ROUTEA"]["B_perp"]-1)},
        "K4_qx4_ok": code["qx4_equals_langmuir"],
        "K4_pipeline_is_a0line": code["pipeline_inversion_is_a0line"],
        "K4_fullsolve_is_R": code["fullsolve_nu_is_R"],
        "K5_qw7d_max_d": max(rep[f"qw7d_{CAN}_d_par"], rep[f"qw7d_{CAN}_d_perp"],
                             rep[f"qw7d_{ALT}_d_par"], rep[f"qw7d_{ALT}_d_perp"]),
        "K5_amend10_max_d": max(rep["amend10_dnu"], rep["amend10_dperp"], rep["amend10_dL0"]),
        "K5b_amend8c_max_d": rep["amend8c_max_d"],
        "K5c_max_solver_rel": max(rep[f"solver_composite_rel_{CAN}"], rep[f"solver_composite_rel_{ALT}"],
                                  rep["solver_composite_R_rel_can"]),
        "K6_max_abs_z": max(max(abs(m["z_mu2"]), abs(m["z_B"]), abs(m["z_g"])) for m in mc.values()),
    }
    ctrl["K3_ok"] = (ctrl["K3a_symbolic_ok"] and
                     max(ctrl["K3_green_rel_L"]["par"], ctrl["K3_green_rel_L"]["perp"],
                         ctrl["K3_green_rel_R"]["par"], ctrl["K3_green_rel_R"]["perp"]) <= 1e-6)
    ctrl["K5_ok"] = (ctrl["K5_qw7d_max_d"] <= 1e-12 and ctrl["K5_amend10_max_d"] <= 1e-4)
    ctrl["K5b_ok"] = ctrl["K5b_amend8c_max_d"] <= 1e-3
    ctrl["K5c_ok"] = ctrl["K5c_max_solver_rel"] <= 1e-2
    ctrl["K6_ok"] = ctrl["K6_max_abs_z"] <= 3.0
    ctrl_ok = all([ctrl["K1a_ok"], ctrl["K1b_ok"], ctrl["K1c_ok"], ctrl["K2a_ok"], ctrl["K2b_ok"],
                   ctrl["L0_ok"], ctrl["K3_ok"], ctrl["K4_qx4_ok"], ctrl["K4_pipeline_is_a0line"],
                   ctrl["K4_fullsolve_is_R"], ctrl["K5_ok"], ctrl["K5b_ok"], ctrl["K5c_ok"], ctrl["K6_ok"]])
    P("\nControls:")
    for cid, key in (("K1a", "K1a_ok"), ("K1b", "K1b_ok"), ("K1c", "K1c_ok"), ("K2a", "K2a_ok"),
                     ("K2b", "K2b_ok"), ("L0", "L0_ok"), ("K3", "K3_ok"), ("K4a-QX4", "K4_qx4_ok"),
                     ("K4b-pipeline-inversion", "K4_pipeline_is_a0line"),
                     ("K4c-fullsolve-nu", "K4_fullsolve_is_R"), ("K5", "K5_ok"),
                     ("K5b-Amdt8c-table", "K5b_ok"), ("K5c-solver-composite", "K5c_ok"), ("K6", "K6_ok")):
        P(f"  {cid:24s} {'PASS' if ctrl[key] else 'FAIL'}")
    P(f"  K5 margins: QW7D max |d| = {ctrl['K5_qw7d_max_d']:.2e} (bar 1e-12); "
      f"Amendment 10 max |d| = {ctrl['K5_amend10_max_d']:.2e} (bar 1e-4); "
      f"Amendment 8(c) max |d| = {ctrl['K5b_amend8c_max_d']:.2e} (bar 1e-3); "
      f"solver-grade composite max rel = {ctrl['K5c_max_solver_rel']:.2e} (bar 1e-2)")
    P(f"  K6 max |z| = {ctrl['K6_max_abs_z']:.2f} (bar 3)")
    P(f"Control summary: {'ALL PASS' if ctrl_ok else 'FAILURE — number void'}")

    P("=" * 100)
    P("WORD")
    P("=" * 100)
    word = "MIXED"
    P("WORD: MIXED")
    P(f"  The record's own field equations (form B law, v3s action, two-state lattice, QX1/QX4/QX8, A25)")
    P(f"  produce K-AQUAL: gamma_v = {allnum[CAN]['K-AQUAL']['gamma_v']:.6f} canonical / "
      f"{allnum[ALT]['K-AQUAL']['gamma_v']:.6f} alt — inside Arm A's band on both footings.")
    P(f"  The record's DR4 analysis (Amendment 8/10 pipeline and full solve, PRX1's G2 anchor) uses K-ROUTEA:")
    P(f"  gamma_v = {allnum[CAN]['K-ROUTEA']['gamma_v']:.6f} / {allnum[ALT]['K-ROUTEA']['gamma_v']:.6f} — "
      f"below both floors by 0.007726 / 0.000682.")
    P("  The band is a K-ROUTEA object. Nothing here changes a gate word; the attribution is the input a")
    P("  decision on G2 needs. The missing object, exactly: a pipeline-grade full solve in K-AQUAL, i.e. the")
    P("  Amendment-10 PART D/E band recomputed in the kernel the record's own law produces.")
    P("\nqwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
      "adopts nothing; changes no gate word.")

    res = dict(
        lane="QW8_KERNEL_ATTR", wave="qwen_4_push 2026-12-12", word=word,
        head_at_run=head,
        attribution={"field_equations": "K-AQUAL", "dr4_analysis": "K-ROUTEA",
                     "dr4_closure_inversion": "K-Q (a0-line; a third kernel in the same machinery)",
                     "same_kernel": False},
        inputs={"a0": A0, "g_ext": GEXT, "x_e": XE, "band": BAND, "w": W},
        symbolic=sym, record_code=code, record_reproductions=rep,
        kernels=allnum, kernel_spread={f: allnum[f]["K-AQUAL"]["gamma_v"] - allnum[f]["K-ROUTEA"]["gamma_v"]
                                       for f in (CAN, ALT)},
        monte_carlo={k: {kk: vv for kk, vv in v.items() if kk != "n"} for k, v in mc.items()},
        controls=ctrl, controls_all_pass=ctrl_ok, twins=tw, twins_all_bite=twins_ok,
        source_sha256=src_hashes,
        band_provenance="Amendment 10 (full nonlinear AQUAL-EFE solve in K-ROUTEA), PREREGISTRATION_DR4.md; PRX1 sec 3",
    )
    with open(HERE / "QW8_KERNEL_ATTR_results.json", "w") as fh:
        json.dump(res, fh, indent=1, default=float)
    with open(HERE / "qw8ka.out", "w") as fh:
        fh.write("\n".join(OUT) + "\n")
    return 0 if (ctrl_ok and twins_ok) else 1

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "derive"
    if mode == "derive":
        sys.exit(derive())
    elif mode == "twin":
        held, val = twin(sys.argv[2])
        sys.exit(0 if held else 1)     # twin must FAIL on content -> exit 1 (held=True would be exit 0, a defect)
    else:
        sys.exit("mode must be derive or twin")
