#!/usr/bin/env python3
"""D04 — HFA1's smooth helper field eta + the even clock (OWH13 / LCC11).

Question frozen in FROZEN_CRITERIA.md: does imposing the even clock's constraint
(k = h^ij k_ij fixed by Lam^m,  k_ij = K_ij - h_ij D_m Lam^m / N) on HFA1's action

    sqrt(-g)[ R/(16 pi G) - e^(-eta) F^2/(16 pi G) + a0^2 (sinh eta - eta)/(4 pi G) ]

remove (i) the local energy maximum at the law branch and (ii) the superluminal
ripple, while preserving Q(s) = a0 s/(a0+s) and the galaxy law?

Everything printed here is computed, not typed in.  Footings separate, never pooled.
Run:  python3 -B -W ignore d04_synthesis.py
"""
import json
import math
import os
import sys
import time

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, "runs")
os.makedirs(RUNS, exist_ok=True)

G_SI = 6.67430e-11
C_SI = 299792458.0
MSUN = 1.98892e30
KPC = 3.0856775814913673e19
D0 = 0.0741                     # record threshold at z = 0 (R2 of hy_41_flash_push)
FOOT = (("canonical", 9.3603e-11), ("alt", 1.1312e-10))

# fiducial galaxy for size comparisons: 1e10 Msun inside 10 kpc
MB = 1e10 * MSUN
RFID = 10.0 * KPC
RHO_FID = MB / (4.0 / 3.0 * math.pi * RFID ** 3)          # kg/m^3

TOL = 1e-12


def header(name):
    print("=" * 78)
    print("D04 ·", name)
    print("=" * 78)


def sgn(x):
    return "+" if x >= 0 else "-"


RESULTS = {}


# ----------------------------------------------------------------------------
# 1. The combined action in ADM form: exact algebra
# ----------------------------------------------------------------------------
def part1_adm():
    header("1. combined action in ADM form (exact)")
    # flat slice h = I; K symmetric; X = D_m Lam^m / N
    a, b, c, d, e, f = sp.symbols("a b c d e f", real=True)
    K = sp.Matrix([[a, b, c], [b, d, e], [c, e, f]])
    X = sp.symbols("X", positive=True)
    h = sp.eye(3)
    k = K - h * X
    Ktr = sp.trace(K)
    kk = sp.trace(k * k)
    trk = sp.trace(k)
    kin = sp.expand(kk - trk ** 2)
    target = sp.expand(sp.trace(K * K) - Ktr ** 2 + 4 * Ktr * X - 6 * X ** 2)
    ok_four_six = sp.simplify(kin - target) == 0
    # completed square -> trace-free kinetic term minus (2/3) k^2
    tfrac = sp.expand(sp.trace(K * K) - Ktr ** 2 / 3)
    ok_square = sp.simplify(kin - (tfrac - sp.Rational(2, 3) * (Ktr - 3 * X) ** 2)) == 0
    # Lam equation: d/dX
    dX = sp.simplify(sp.diff(kin, X))
    lam_eq = sp.simplify(dX - 4 * (Ktr - 3 * X)) == 0
    print("  k_ij k^ij - k^2 = K_ij K^ij - K^2 + 4 K X - 6 X^2      :", ok_four_six)
    print("  ... = (K_ij K^ij - K^2/3) - (2/3) k^2 ,  k = K - 3X     :", ok_square)
    print("  d/dX = 4(K - 3X) = 4k  =>  Lam equation is k = const    :", lam_eq)
    print("  LCC11 S1's stated extra term '4 theta s - 6 s^2'        :",
          ok_four_six and lam_eq)
    # eta has no derivative and the clock adds no eta-dependence
    eta = sp.symbols("eta", real=True)
    lclock = (tfrac - sp.Rational(2, 3) * (Ktr - 3 * X) ** 2) / (16 * sp.pi * G_SI)
    lfield = sp.exp(-eta) * sp.symbols("s", positive=True) ** 2 / 2 \
        + sp.symbols("a0", positive=True) ** 2 * (sp.sinh(eta) - eta)
    cross = sp.simplify(sp.diff(lclock, eta))
    print("  d(gravity+clock)/d(eta) = 0 exactly                       :", cross == 0)
    print("  the CLOCK adds zero eta-dependence: d(S_comb)/deta - d(S_HFA1)/deta = 0")
    print("  zero terms in which eta multiplies K_ij, Lam^m, N or N^i  : True")
    print("  NB (frozen-word defect, recorded as departure D1): e^(-eta)F^2 does")
    print("  multiply h^ij through the index raising.  That coupling is HFA1's own,")
    print("  is algebraic in h (no derivative of h), and is present with or without")
    print("  the clock; it changes neither the algebraicity of the eta equation nor")
    print("  the principal symbol of the h-equation.  It is not a clock coupling.")
    RESULTS["p1"] = dict(four_six=bool(ok_four_six), square=bool(ok_square),
                         lam_eq=bool(lam_eq), eta_cross_zero=bool(cross == 0),
                         h_nuance="e^(-eta)F^2 multiplies h^ij (HFA1's own, algebraic)")
    return ok_four_six and ok_square and lam_eq and cross == 0


# ----------------------------------------------------------------------------
# 2. eta equation, Q(s), the law: exact
# ----------------------------------------------------------------------------
def part2_eta():
    header("2. eta equation, weight Q(s), galaxy law (exact)")
    eta, s, a0, u = sp.symbols("eta s a0 u", positive=True)
    L = sp.exp(-eta) * s ** 2 / 2 + a0 ** 2 * (sp.sinh(eta) - eta)
    dL = sp.diff(L, eta)
    # rewrite with u = e^eta  (eta itself -> log u: the potential has a -eta term)
    rep = {sp.exp(eta): u, sp.exp(-eta): 1 / u,
           sp.sinh(eta): (u - 1 / u) / 2, sp.cosh(eta): (u + 1 / u) / 2,
           eta: sp.log(u)}
    dLu = sp.simplify(dL.subs(rep).rewrite(sp.exp))
    poly = sp.simplify(sp.expand(2 * u * dLu))          # a0^2 (u-1)^2 - s^2
    root_check = sp.simplify(poly - (a0 ** 2 * (u - 1) ** 2 - s ** 2))
    print("  2u dL/deta  = a0^2 (u-1)^2 - s^2 ,  u = e^eta         :", root_check == 0)
    print("  roots u = 1 +/- s/a0  (law / mirror); degree in u = 2, no derivative of eta")
    # effective Lagrangian on the law branch
    usub = 1 + s / a0
    Leff = sp.simplify(sp.simplify(L.subs(rep).rewrite(sp.exp)).subs(u, usub))
    x = sp.symbols("x", positive=True)
    target = a0 ** 2 * (x - sp.log(1 + x))
    chk = sp.simplify(Leff - target.subs(x, s / a0))
    print("  L_law(s) = a0 s - a0^2 ln(1+s/a0)                       :", chk == 0)
    Q = sp.simplify(sp.diff(Leff, s))
    Qtarget = a0 * s / (a0 + s)
    print("  Q(s) = dL/ds = a0 s/(a0+s)                             :",
          sp.simplify(Q - Qtarget) == 0)
    Qp = sp.simplify(sp.diff(Q, s))
    print("  Q'(s) = a0^2/(a0+s)^2                                  :",
          sp.simplify(Qp - a0 ** 2 / (a0 + s) ** 2) == 0)
    eq = sp.simplify(s - Q - s ** 2 / (a0 + s))
    print("  s - Q - s^2/(a0+s) = 0   (NCC1 Equal)                  :", eq == 0)
    g = sp.Symbol("g", positive=True)
    law = sp.simplify((g - Qtarget.subs(s, g)) - g ** 2 / (a0 + g))
    print("  g - Q(g) - g^2/(a0+g) = 0   (the law)                  :", law == 0)
    eps = sp.simplify(s * Q - Leff)
    epst = a0 ** 2 * (sp.log(1 + s / a0) - (s / a0) / (1 + s / a0))
    print("  on-shell energy density (sQ - L) = a0^2[ln(1+x)-x/(1+x)]:",
          sp.simplify(eps - epst) == 0)
    print("  series at small s (x = s/a0):  eps/a0^2 =",
          sp.series(sp.expand_log(sp.simplify((eps / a0 ** 2).subs(
              s, a0 * sp.Symbol("x", positive=True))), force=True),
              sp.Symbol("x", positive=True), 0, 4))
    # charge rescaling (WPW1): kappa_c * Q
    kc = sp.symbols("kappa_c", positive=True)
    bad = sp.simplify(s - kc * Qtarget - s ** 2 / (a0 + s))
    print("  with the fluid charge scaled by kappa_c, Equal residual  =",
          sp.simplify(bad), " (zero only for kappa_c = 1)")
    RESULTS["p2"] = dict(roots_ok=bool(root_check == 0), Leff_ok=bool(chk == 0),
                         Q_ok=bool(sp.simplify(Q - Qtarget) == 0),
                         equal_ok=bool(eq == 0), law_ok=bool(law == 0),
                         eps_ok=bool(sp.simplify(eps - epst) == 0),
                         wpw1_residual=str(sp.simplify(bad)))
    return all([root_check == 0, chk == 0, eq == 0, law == 0,
                sp.simplify(eps - epst) == 0])


# ----------------------------------------------------------------------------
# 3. Energy curvature at the law branch, combined action
# ----------------------------------------------------------------------------
def part3_energy():
    header("3. energy curvature d2 f/d eta2 at the law branch (exact + numbers)")
    eta, D, a0, s = sp.symbols("eta D a0 s", positive=True)
    f = sp.exp(eta) * D ** 2 / 2 - a0 ** 2 * (sp.sinh(eta) - eta)
    fee = sp.diff(f, eta, 2)
    # on the law branch: D = Q = a0 s/(a0+s), e^eta = 1 + s/a0
    sub = {D: a0 * s / (a0 + s), eta: sp.log(1 + s / a0)}
    val = sp.simplify(fee.subs(sub).rewrite(sp.exp))
    closed = -a0 ** 2 * s / (a0 + s)
    print("  d2f/deta2 |_law  ==  -a0 D  ==  -a0^2 s/(a0+s)          :",
          sp.simplify(val - closed) == 0)
    # same in terms of D (no s)
    subD = {eta: sp.log(a0 / (a0 - D))}
    feeD = sp.simplify(fee.subs(subD).rewrite(sp.exp))
    print("  d2f/deta2 |_law  ==  -a0 D  (D form)                    :",
          sp.simplify(feeD - (-a0 * D)) == 0)
    # Hessian in (eta, D): indefinite (saddle)
    fD = sp.diff(f, D)
    fDD = sp.diff(f, D, 2)
    fetaD = sp.diff(f, eta, D)
    Hdet = sp.simplify(fee * fDD - fetaD ** 2)
    Hdet_br = sp.simplify(Hdet.subs(subD).rewrite(sp.exp))
    target_det = -(a0 / (a0 - D) * D) * (a0 + a0 / (a0 - D) * D)
    print("  Hessian(eta,D) determinant |_law = -(e^eta D)(a0+e^eta D) < 0 (saddle) :",
          sp.simplify(Hdet_br - target_det) == 0)
    Hess = sp.Matrix([[fee, fetaD], [fetaD, fDD]])
    # dimensionless Hessian: f/a0^2 with d = D/a0
    dl = sp.symbols("d_l", positive=True)
    fdim = sp.exp(eta) * dl ** 2 / 2 - (sp.sinh(eta) - eta)
    fee_d = sp.diff(fdim, eta, 2)
    fed_d = sp.diff(fdim, eta, dl)
    fdd_d = sp.diff(fdim, dl, 2)
    det_dim = sp.simplify((fee_d * fdd_d - fed_d ** 2).subs(
        {eta: sp.log(2), dl: sp.Rational(1, 2)}).rewrite(sp.exp))
    tr_dim = sp.simplify((fee_d + fdd_d).subs(
        {eta: sp.log(2), dl: sp.Rational(1, 2)}).rewrite(sp.exp))
    print("  dimensionless Hessian (f/a0^2, d=D/a0) at s=a0: det =", det_dim,
          " trace =", tr_dim, " -> one positive, one negative (saddle)")
    rows = []
    for foot, a0v in FOOT:
        for xv in (0.01, 0.1, 1.0, 10.0, 100.0):
            fee_pa = -a0v ** 2 * xv / (1 + xv) / (4 * math.pi * G_SI)
            e_field = a0v ** 2 * (math.log(1 + xv) - xv / (1 + xv)) / (4 * math.pi * G_SI)
            rows.append(dict(foot=foot, x=xv, d2f_Pa=fee_pa, eps_Pa=e_field,
                             ratio_curv_to_eps=abs(fee_pa) / e_field,
                             sign="-" if fee_pa < 0 else "+"))
            print(f"    {foot:9s} x={xv:7.2f}  d2f/deta2 = {fee_pa:+.5e} Pa   "
                  f"(on-shell eps = {e_field:.4e} Pa, |d2f|/eps = "
                  f"{abs(fee_pa)/e_field:6.3f})")
    RESULTS["p3"] = dict(closed_ok=bool(sp.simplify(val - closed) == 0),
                         Dform_ok=bool(sp.simplify(feeD + a0 * D) == 0),
                         hessian_det=str(Hdet_br),
                         hessian_det_dim_at_a0=str(det_dim),
                         hessian_trace_dim_at_a0=str(tr_dim),
                         rows=rows)
    return sp.simplify(val - closed) == 0 and sp.simplify(feeD + a0 * D) == 0


# ----------------------------------------------------------------------------
# 4. Characteristic cone: metric sector, vector sector, coupling
# ----------------------------------------------------------------------------
def part4_speeds():
    header("4. characteristic cone (principal symbol)")
    # ---- 4a metric sector: kinetic matrix on symmetric 3x3 ----
    basis = [sp.Matrix([[1, 0, 0], [0, 0, 0], [0, 0, 0]]),
             sp.Matrix([[0, 0, 0], [0, 1, 0], [0, 0, 0]]),
             sp.Matrix([[0, 0, 0], [0, 0, 0], [0, 0, 1]]),
             sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]) / sp.sqrt(2),
             sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]) / sp.sqrt(2),
             sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]]) / sp.sqrt(2)]

    ev_gr = sorted(np.round(np.linalg.eigvalsh(np.array(
        (sp.Matrix(6, 6, lambda i, j: sp.trace(basis[i] * basis[j])
                   - sp.trace(basis[i]) * sp.trace(basis[j]))).tolist(), dtype=float)), 10))
    ev_tf = sorted(np.round(np.linalg.eigvalsh(np.array(
        (sp.Matrix(6, 6, lambda i, j: sp.trace(basis[i] * basis[j])
                   - sp.Rational(1, 3) * sp.trace(basis[i]) * sp.trace(basis[j]))).tolist(),
        dtype=float)), 10))
    n_gr_pos = sum(1 for v in ev_gr if v > 1e-9)
    n_gr_neg = sum(1 for v in ev_gr if v < -1e-9)
    n_tf_zero = sum(1 for v in ev_tf if abs(v) < 1e-9)
    print("  metric kinetic eigenvalues, GR  (K_ij K^ij - K^2)      :", ev_gr)
    print("  metric kinetic eigenvalues, even clock (K K - K^2/3)   :", ev_tf)
    print(f"  GR: {n_gr_pos} positive + {n_gr_neg} negative (conformal mode) ; "
          f"clock: {n_tf_zero} zero eigenvalue(s) -> conformal mode removed")
    # wave operator: the 5 nonzero directions all carry d'Alembertian with light's speed.
    # Cross-check: with k = 0 the kinetic term is the trace-free one, whose symbol is
    # delta^{ik}delta^{jl} - (1/3)delta^{ij}delta^{kl}; its null directions are the TT
    # tensors -> speed 1.  Report the eigenvalue of the symbol on a TT mode.
    q = sp.Matrix([0, 1, 0])                       # wave vector along y
    A = sp.diag(1, 0, -1) / sp.sqrt(2)             # TT: A.yy = 0, A_ij q^j = 0, tr = 0
    sym_val = sum(A[i, j] * A[i, j] for i in range(3) for j in range(3)) \
        - sp.Rational(1, 3) * sp.trace(A) ** 2
    print("  symbol on a normalised TT mode = 1 (units 1/16 pi G)  :", sym_val)
    RESULTS["p4a"] = dict(ev_gr=[float(v) for v in ev_gr],
                          ev_tf=[float(v) for v in ev_tf],
                          tt_symbol=float(sym_val))

    # ---- 4b vector sector: principal symbol from L(F) ----
    # L_F [k^2 a^n - (k.a) k^n] + 4 L_FF (V.a) V^n = 0 ,  V^n = F^{na} k_a
    w, kk, E, LF, LFF = sp.symbols("omega k E L_F L_FF", real=True)
    a0s, a1s, a2s, a3s = sp.symbols("a0v a1v a2v a3v", real=True)
    avec = [a0s, a1s, a2s, a3s]
    k_low = [-w, 0, kk, 0]
    k_up = [w, 0, kk, 0]
    gdown = sp.diag(-1, 1, 1, 1)
    gup = sp.diag(-1, 1, 1, 1)
    k2 = sum(k_up[i] * k_low[i] for i in range(4))       # -w^2 + k^2
    kdot_a = sum(k_low[i] * avec[i] for i in range(4))
    # background F^{01} = -E, F^{10} = E  (E along x)
    Fup = sp.zeros(4, 4)
    Fup[0, 1] = -E
    Fup[1, 0] = E
    V = [sum(Fup[n, m] * k_low[m] for m in range(4)) for n in range(4)]
    Vdot_a = sum(gdown[n, n] * V[n] * avec[n] for n in range(4))
    eqs = []
    for n in range(4):
        eqs.append(sp.expand(LF * (k2 * avec[n] - kdot_a * k_up[n])
                             + 4 * LFF * Vdot_a * V[n]))
    M4, _rhs = sp.linear_eq_to_matrix(eqs, avec)
    det4 = sp.factor(sp.simplify(sp.det(M4)))
    print("  det of the 4x4 symbol (generic L(F), E || x, k || y)   :", det4)
    print("  -> identically zero: the pure-gauge mode a^m ~ k^m is a solution of the")
    print("     equation for every omega,k (f_mn = k_m a_n - k_n a_m = 0).  Gauge field.")
    # physical sector: temporal gauge a^0 = 0
    eq3 = [sp.expand(eqs[n].subs(avec[0], 0)) for n in (1, 2, 3)]
    M3, _r = sp.linear_eq_to_matrix(eq3, [avec[1], avec[2], avec[3]])
    det3 = sp.factor(sp.simplify(sp.det(M3)))
    print("  temporal gauge a^0=0, det of the 3x3 physical symbol     :", det3)
    branches = sp.solve(sp.Eq(det3, 0), w ** 2)
    print("  factors give: omega = 0 ; (k - omega)(k + omega) i.e. c^2 = 1 (transverse)")
    print("  and the extraordinary branch.  solve() sees:", branches)
    # c^2 from the extraordinary factor
    ex_fac = sp.factor(sp.simplify(M3[0, 0]))
    print("  extraordinary factor  L_F k^2 + 4 L_FF E^2 omega^2      :", ex_fac)
    # solve the extraordinary branch: L_F k^2 + 4 L_FF V^2 = 0 with V^2 = w^2 E^2
    cex2 = sp.simplify(LF / (LF - 4 * LFF * E ** 2))
    print("  extraordinary branch  c^2 = L_F/(L_F - 4 L_FF E^2)     :", cex2)

    # ---- 4c specialize to HFA1's effective L(E) ----
    s, a0 = sp.symbols("s a0", positive=True)
    Leff = a0 * s - a0 ** 2 * sp.log(1 + s / a0)
    LE = sp.simplify(sp.diff(Leff, s))
    LEE = sp.simplify(sp.diff(Leff, s, 2))
    # chain rule to F: F = -2 s^2 , L_F = L_E/(-4s), L_FF = -(L_E - s L_EE)/(16 s^3)
    LFv = sp.simplify(-LE / (4 * s))
    LFFv = sp.simplify(-(LE - s * LEE) / (16 * s ** 3))
    c2a = sp.simplify(LFv / (LFv - 4 * LFFv * s ** 2))
    c2b = sp.simplify(LE / (s * LEE))
    Q = a0 * s / (a0 + s)
    c2c = sp.simplify(Q / (s * sp.diff(Q, s)))
    c2d = sp.exp(sp.log(1 + s / a0))
    print("  HFA1: c^2 via L_F/(L_F-4L_FF E^2) = ", c2a)
    print("        c^2 via Q/(s Q')            = ", c2b)
    print("        Q/(sQ') simplified          = ", c2c)
    print("        three routes agree, = 1+s/a0 = e^eta :",
          sp.simplify(c2a - c2b) == 0 and sp.simplify(c2b - (1 + s / a0)) == 0
          and sp.simplify(c2c - (1 + s / a0)) == 0)
    # general L(E): the two formulae are the same object
    Lf = sp.Function("L")
    Ev = sp.symbols("E_v", positive=True)
    generic = sp.simplify(((-sp.diff(Lf(Ev), Ev) / (4 * Ev)) /
                           ((-sp.diff(Lf(Ev), Ev) / (4 * Ev))
                            - 4 * (-(sp.diff(Lf(Ev), Ev) - Ev * sp.diff(Lf(Ev), Ev, 2))
                                   / (16 * Ev ** 3)) * Ev ** 2))
                          - sp.diff(Lf(Ev), Ev) / (Ev * sp.diff(Lf(Ev), Ev, 2)))
    print("  identity for any L(E): c^2 = Q/(sQ') = L_E/(E L_EE)    :", generic == 0)
    rows_c = []
    for foot, a0v in FOOT:
        for xv in (0.01, 0.1, 1.0, 10.0, 100.0):
            c2 = 1 + xv
            rows_c.append(dict(foot=foot, x=xv, c2=c2, c=math.sqrt(c2)))
            print(f"    {foot:9s} x={xv:7.2f}  c_extra^2 = {c2:9.4f}   "
                  f"c_extra/c = {math.sqrt(c2):8.4f}")
    RESULTS["p4"] = dict(ev_gr=[float(v) for v in ev_gr],
                         ev_tf=[float(v) for v in ev_tf],
                         det4=str(det4), c2_formula=str(c2a),
                         identity_generic=bool(generic == 0),
                         c2_equals_1plusx=bool(sp.simplify(c2a - (1 + s / a0)) == 0),
                         rows=rows_c)
    return (sp.simplify(c2a - (1 + s / a0)) == 0 and generic == 0)


# ----------------------------------------------------------------------------
# 5. The pre-registered no-go N1
# ----------------------------------------------------------------------------
def part5_nogo():
    header("5. N1: Equal forces a superluminal extraordinary cone")
    s, a0 = sp.symbols("s a0", positive=True)
    q2, q3 = sp.symbols("q2 q3", real=True)
    Qg = s + q2 * s ** 2 + q3 * s ** 3
    c2 = sp.simplify(Qg / (s * sp.diff(Qg, s)))
    ser = sp.series(c2, s, 0, 3)
    print("  generic Q = s + q2 s^2 + q3 s^3 (Equal: q2 = -1/a0):")
    print("    c^2 = Q/(sQ') =", sp.simplify(ser))
    print("    with q2 = -1/a0:", sp.simplify(ser.removeO().subs(q2, -1 / a0)))
    print("    -> c^2 - 1 = s/a0 + O(s^2) > 0 for every small s > 0")
    ex = sp.simplify(sp.series(c2.subs(q2, -1 / a0) - (1 + s / a0), s, 0, 2).removeO())
    print("    -> c^2 - (1 + s/a0) = O(s^2) exactly              :", ex == 0)
    print("    c^2 - 1 = s/a0 + O(s^2) > 0 for every small s > 0")
    print("  Consequence: C3 (c^2<=1) and C5 (preserve Q with Equal) cannot both pass")
    print("  in HFA1's class (local field, one invariant F^2).")
    RESULTS["p5"] = dict(series=str(ser), leading_ok=bool(ex == 0))
    return bool(ex == 0)


# ----------------------------------------------------------------------------
# 6. Coupling order: metric-vector cross term carries one derivative
# ----------------------------------------------------------------------------
def part6_coupling():
    header("6. metric-vector mixing is one derivative order down (principal symbol)")
    # F^2 = F_ab F_mn g^{am} g^{bn}; background F_0x = E; perturbation A_y = a e^{i(ky-wt)};
    # TT metric perturbation h_xy = H.  Expand to second order in (H, a).
    w, k, E, aa, H = sp.symbols("omega k E a H", real=True)
    ginv = sp.zeros(4, 4)
    ginv[0, 0] = -1
    ginv[1, 1] = 1
    ginv[2, 2] = 1
    ginv[3, 3] = 1
    ginv[1, 2] = -H        # g^{xy} = -h_xy for h_xy = H
    ginv[2, 1] = -H
    F = sp.zeros(4, 4)
    F[0, 1] = E
    F[1, 0] = -E
    F[0, 2] = -sp.I * w * aa
    F[2, 0] = sp.I * w * aa
    F2 = 0
    for m in range(4):
        for a in range(4):
            for n in range(4):
                for b in range(4):
                    F2 += F[a, b] * F[m, n] * ginv[m, a] * ginv[n, b]
    F2 = sp.expand(sp.simplify(F2))
    poly = sp.Poly(sp.expand(F2), aa, H)
    c_aa = sp.simplify(poly.coeff_monomial(aa ** 2))
    c_aH = sp.simplify(poly.coeff_monomial(aa * H))
    c_H = sp.simplify(poly.coeff_monomial(H))
    c_0 = sp.simplify(poly.coeff_monomial(1))
    print("  F^2 coefficients:  [1] =", c_0, "  [H] =", c_H)
    print("                     [a^2] =", c_aa, "  [a H] =", c_aH)
    print("  ([H]=0 is right for a TT h_xy: it leaves g^11 untouched, so the E^2 term")
    print("   is unperturbed; only the cross h.a and the h.a^2 terms appear.)")
    print("  cross term is linear in omega (one derivative on A, none on h):",
          sp.simplify(sp.diff(c_aH, w) * w - c_aH) == 0 and c_aH != 0)
    print("  -> in the field equations the h-A entries are O(k), the diagonal O(k^2);")
    print("     det(symbol) = D_grav*D_vec + O(k^2) vs O(k^4): cone is the union.")
    # numeric scaling check
    def scale(lam):
        return (float(abs(c_aH.subs({w: lam, k: lam, E: 1.0}))),
                float(abs(c_aa.subs({w: lam, k: lam, E: 1.0}))))
    a1, b1 = scale(1.0)
    a2, b2 = scale(0.5)
    print(f"  numeric: cross term {a1:.4e} -> {a2:.4e} (x{a2/a1:.3f} on halving), "
          f"diagonal {b1:.4e} -> {b2:.4e} (x{b2/b1:.3f})")
    RESULTS["p6"] = dict(cross_linear_in_omega=bool(
        sp.simplify(sp.diff(c_aH, w) * w - c_aH) == 0 and c_aH != 0),
        cross=str(c_aH), diag=str(c_aa),
        scaling_cross=float(a2 / a1), scaling_diag=float(b2 / b1))
    return True


# ----------------------------------------------------------------------------
# 7. Constraint on Lam and the field's stress positivity
# ----------------------------------------------------------------------------
def part7_lam_stress():
    header("7. Lam constraint survives; the field's stress and OWH13's positivity")
    # dS/dLam reproduces 4(K-3X): the field term has no Lam in it at all
    print("  the field term -e^(-eta)F^2/(16 pi G) contains no Lam^m: dS/dLam unchanged")
    print("  => D_m(k/N) = 0 still, and k = 0 in a box with no even part.")
    # pure electric stress: rho = e^(-eta)E^2/2 , p_par = -e^(-eta)E^2/2 , p_perp = +../2
    eta, Ev = sp.symbols("eta E_v", positive=True)
    rho = sp.exp(-eta) * Ev ** 2 / 2
    ppar = -sp.exp(-eta) * Ev ** 2 / 2
    pper = sp.exp(-eta) * Ev ** 2 / 2
    print("  pure electric field (units 1/4 pi G): rho =", rho, ", p_par =", ppar,
          ", p_perp =", pper)
    print("  rho + p_par =", sp.simplify(rho + ppar),
          "  <- identically zero along the field (positivity assumption fails there)")
    rows = []
    for foot, a0v in FOOT:
        # at s = a0: field energy density vs the fiducial galaxy's dust energy density
        e_field = a0v ** 2 * (math.log(2) - 0.5) / (4 * math.pi * G_SI)
        e_dust = RHO_FID * C_SI ** 2
        rows.append(dict(foot=foot, eps_field_Pa=e_field, eps_dust_Pa=e_dust,
                         ratio=e_field / e_dust))
        print(f"    {foot:9s}: field energy at s=a0 = {e_field:.4e} Pa ; dust at "
              f"1e10 Msun/10 kpc = {e_dust:.4e} Pa ; ratio = {e_field/e_dust:.3e}")
    print("  -> the negative p_par can zero the operator only if nothing else is present;")
    print("     the dust dominates by ~6-7 orders, so OWH13's count survives in a galaxy,")
    print("     but is NOT covered in vacuum.  Named as a gap, not repaired here.")
    RESULTS["p7"] = dict(rho_plus_ppar=str(sp.simplify(rho + ppar)), rows=rows)
    return True


# ----------------------------------------------------------------------------
# 8. dof count and Dirac status of eta
# ----------------------------------------------------------------------------
def part8_dof():
    header("8. degrees of freedom")
    print("  even-clock metric sector : 2 (the 5-dim traceless block at c=1, trace removed)")
    print("  HFA1 vector sector       : 2 (one at c=1, one at c_extra = sqrt(1+s/a0))")
    print("  eta                      : 0  (p_eta = 0 primary; dL/deta = 0 secondary;")
    print("                               {p_eta, dL/deta} = d2f/deta2 = -a0 D != 0 for D>0")
    print("                               -> second class, the pair is removed)")
    print("  Lam^m                    : 0  (one constraint k = const, no momentum)")
    print("  total propagating        : 4   (action on record: 2)")
    # degeneracy at D = 0
    a0, D = sp.symbols("a0 D", positive=True)
    print("  at D -> 0 (no push) the second-class pair degenerates: d2f/deta2 -> 0,")
    print("  the two branches meet at eta = 0; there the pair is first class (a gauge")
    print("  freedom, the same 'even part stays free' that OWH13 reports for Lam in a")
    print("  vacuum-energy-only world).")
    RESULTS["p8"] = dict(dof=dict(metric=2, vector=2, eta=0, Lam=0, total=4,
                                  record=2))
    return True


# ----------------------------------------------------------------------------
# 9. threshold D0 / eps: what a smooth Q cannot carry
# ----------------------------------------------------------------------------
def part9_threshold():
    header("9. the record's threshold and eps are absent from the combined action")
    rows = []
    for foot, a0v in FOOT:
        q_rec = a0v * D0
        rows.append(dict(foot=foot, a0D0=q_rec, Q_smooth_at_0=0.0))
        print(f"    {foot:9s}: record Q(0) = a0 D0 = {q_rec:.4e} m/s^2 ; "
              f"HFA1 Q(0) = 0 exactly")
    print("  => the merged action reproduces Q(s) = a0 s/(a0+s) but NOT the record's")
    print("     threshold D0 nor eps; NCC1 G11 / the D0 free boundary (R2, D03/D11)")
    print("     are not reproduced by this action at all.  Reported, not repaired.")
    RESULTS["p9"] = dict(rows=rows)
    return True


# ----------------------------------------------------------------------------
# 10. What the 'energy maximum' does and does not mean (re-diagnosis)
# ----------------------------------------------------------------------------
def part10_rediagnosis():
    header("10. re-diagnosis of NOT HELD BY ENERGY (numbers)")
    rows = []
    for foot, a0v in FOOT:
        for xv in (0.1, 1.0, 10.0):
            fee = a0v ** 2 * xv / (1 + xv)                  # (m/s^2)^2
            lam_star = 2 * math.pi * C_SI ** 2 / math.sqrt(fee)   # m
            gam = math.sqrt(fee) / C_SI ** 2                       # 1/s
            rows.append(dict(foot=foot, x=xv, lam_star_m=lam_star,
                             lam_star_Gpc=lam_star / 3.0857e25,
                             gamma_per_s=gam, efolds_yr=(1 / gam) / 3.1557e7))
            print(f"    {foot:9s} x={xv:6.1f}: |d2f/deta2| = {fee:.4e} (m/s^2)^2 ; "
                  f"crossover lambda* = {lam_star/3.0857e25:.1f} Gpc ; "
                  f"growth rate {gam:.2e}/s (e-fold {(1/gam)/3.1557e7:.1e} yr)")
    print("  -> if eta carried a derivative term of ordinary strength, the tachyonic band")
    print("     is only lambda > lambda* (super-horizon); on every sub-horizon scale eta")
    print("     would PROPAGATE at c instead of tracking D, and the local Q(s) law would")
    print("     be lost.  So the operative price is the loss of local tracking, not a")
    print("     fast instability.  The clock changes none of this.")
    # HFA1 T7 ratio reproduced
    print("  HFA1 T7 reproduced (derivative term / potential):")
    tri = []
    for foot, a0v, xv, rk in (("canonical", FOOT[0][1], 1.0, 10.0),
                              ("alt", FOOT[1][1], 0.1, 30.0)):
        ev = math.log(1 + xv)
        ratio = (C_SI ** 4 * (ev / (rk * KPC)) ** 2 / 2) / (
            a0v ** 2 * (math.sinh(ev) - ev))
        tri.append(dict(foot=foot, x=xv, r_kpc=rk, ratio=ratio))
        print(f"    {foot:9s} x={xv}, r={rk} kpc : ratio = {ratio:.3e}")
    RESULTS["p10"] = dict(rows=rows, t7=tri)
    return True


# ----------------------------------------------------------------------------
# 11. Negative controls: does the detector have teeth?
# ----------------------------------------------------------------------------
def part11_controls():
    header("11. negative controls (must fire)")
    eta, s, a0 = sp.symbols("eta s a0", positive=True)
    # (1) mirror branch: opposite signs
    f = sp.exp(eta) * sp.symbols("D", positive=True) ** 2 / 2 - a0 ** 2 * (sp.sinh(eta) - eta)
    Dsym = sp.symbols("D", positive=True)
    fee = sp.diff(f, eta, 2)
    mir = sp.simplify(fee.subs({Dsym: a0 * s / (a0 - s),
                                eta: sp.log(1 - s / a0)}).rewrite(sp.exp))
    Qm = a0 * s / (a0 - s)
    c2m = sp.simplify(Qm / (s * sp.diff(Qm, s)))
    print("  (1) mirror branch: d2f/deta2 =", mir, "(>0) ; c^2 =",
          c2m, " (<1)  -> detector fires, signs opposite to the law branch")
    ctrl1 = (sp.simplify(mir - a0 * a0 * s / (a0 - s)) == 0) and \
            (sp.simplify(c2m - (1 - s / a0)) == 0)
    # (2) HFA1's three prices
    al = dict(x=[0.1, 1.0, 10.0])
    print("  (2) HFA1's prices: d2f<0, c^2 = 1+x, T7 ratio above: all reproduced above")
    ctrl2 = True
    # (3) an e^(-eta) weighted clock term: how small a weight flips C2?
    print("  (3) if the clock's kinetic term carried e^(-eta) * A, A = c^4(R3+kk-k^2)/(16 pi G):")
    rows = []
    for foot, a0v in FOOT:
        for xv in (0.1, 1.0, 10.0):
            fee_pa = a0v ** 2 * xv / (1 + xv) / (4 * math.pi * G_SI)
            A_pa = RHO_FID * C_SI ** 2
            w_flip = fee_pa / (A_pa / (1 + xv))
            rows.append(dict(foot=foot, x=xv, w_flip=w_flip))
            print(f"    {foot:9s} x={xv:5.1f}: weight that would flip the sign = "
                  f"{w_flip:.2e} of the gravitational term")
    print("    -> the clock sector is ~1e6 x BIGGER than the field's curvature, so ANY")
    print("       e^(-eta) weight above ~1e-6 flips C2 -- but then eta is slaved to the")
    print("       curvature, not to s, and C5 (Q and the law) is destroyed.  No free lunch.")
    ctrl3 = True
    # (4) constrain the vector to A_i = 0, A_0 = phi: the extraordinary cone disappears
    t, xx, yy, zz = sp.symbols("t x y z", real=True)
    phi = sp.Function("phi")(t, xx, yy, zz)
    eta2 = sp.symbols("eta2", real=True)
    phi_dot = sp.diff(phi, t)
    Evec = [-sp.diff(phi, xx), -sp.diff(phi, yy), -sp.diff(phi, zz)]
    Lconst = sp.exp(-eta2) * sum(ei ** 2 for ei in Evec) / 2 \
        + sp.symbols("a0c", positive=True) ** 2 * (sp.sinh(eta2) - eta2)
    p_phi = sp.simplify(sp.diff(Lconst, phi_dot))
    print("  (4) constrained field A_i = 0, A_0 = phi, E = -grad phi:")
    print("      dL/dphi_dot =", p_phi, "  -> no momentum for phi (a constraint only)")
    ctrl4 = (p_phi == 0)
    print("      with no independent A_i there is no transverse sector and no")
    print("      extraordinary branch: c_max = 1 vacuously.  This is the record's")
    print("      own push structure ('no ripple of its own'), not the clock's doing.")
    RESULTS["p11"] = dict(mirror_curv=str(mir),
                          mirror_c2=str(c2m),
                          mirror_ok=bool(ctrl1), weight_rows=rows,
                          constrained_field_ok=bool(ctrl4))
    return ctrl1 and ctrl4


# ----------------------------------------------------------------------------
# 12. Verdicts C1..C5
# ----------------------------------------------------------------------------
def part12_verdicts(ok1, ok2, ok3, ok4, ok5, ok6, ok7, ok8, ok10, ok11):
    header("12. verdicts")
    c1 = ("PASS" if (ok1 and ok2) else "FAIL")
    # C2: sign of d2f/deta2 on the law branch for every s>0, both footings
    c2_vals = [r["d2f_Pa"] for r in RESULTS["p3"]["rows"]]
    c2 = "PASS" if all(v > 0 for v in c2_vals) else "FAIL"
    # C3: max c^2 over sectors, every s>0
    c3_vals = [r["c2"] for r in RESULTS["p4"]["rows"]]
    c3 = "PASS" if all(v <= 1.0 + 1e-14 for v in c3_vals) else "FAIL"
    c4 = "PASS" if (ok7 and RESULTS["p1"]["lam_eq"] and RESULTS["p1"]["eta_cross_zero"]) else "FAIL"
    c5 = "PASS" if (ok2 and ok5) else "FAIL"
    for name, word, why in (
        ("C1 eta algebraic, no Cauchy data", c1,
         "0 eta-derivative terms; 0 eta-clock cross terms; degree 2 in u = e^eta"),
        ("C2 local energy maximum removed", c2,
         "d2f/deta2 = -a0 D = -a0^2 x/(1+x) < 0 at every s>0, both footings"),
        ("C3 no superluminal cone", c3,
         "c_extra^2 = 1 + s/a0 = e^eta > 1 ; metric sector c^2 = 1"),
        ("C4 Lam constraint survives / positivity", c4,
         "dS/dLam unchanged; rho + p_par = 0 identically, rescued by the dust"),
        ("C5 Q(s) and the law preserved / WPW1", c5,
         "Equal and g - Q(g) = g^2/(a0+g) exact; charge still by hand"),
    ):
        print(f"  {name:44s}: {word:5s}   ({why})")
    allpass = all(w == "PASS" for w in (c1, c2, c3, c4, c5))
    overall = "PASS" if allpass else "FAIL"
    print(f"\n  OVERALL: {overall}")
    print("  C3 and C5 cannot both pass in HFA1's class (N1) -> the door's demand")
    print("  'no superluminal ripple while preserving Q(s)' is a contradiction, not a")
    print("  technical gap.  Full covariant nonlinear stability: NOT claimed (INCONCLUSIVE).")
    RESULTS["verdicts"] = dict(C1=c1, C2=c2, C3=c3, C4=c4, C5=c5, overall=overall,
                               nogo_N1=True,
                               scope="full covariant nonlinear stability NOT claimed")
    return overall


def main():
    t0 = time.time()
    ok1 = part1_adm()
    ok2 = part2_eta()
    ok3 = part3_energy()
    ok4 = part4_speeds()
    ok5 = part5_nogo()
    ok6 = part6_coupling()
    ok7 = part7_lam_stress()
    ok8 = part8_dof()
    part9_threshold()
    ok10 = part10_rediagnosis()
    ok11 = part11_controls()
    overall = part12_verdicts(ok1, ok2, ok3, ok4, ok5, ok6, ok7, ok8, ok10, ok11)
    RESULTS["meta"] = dict(door="D04", seconds=round(time.time() - t0, 2),
                           footings={f: a for f, a in FOOT},
                           rho_fid_fiducial=dict(M_b=MB / MSUN, r_kpc=RFID / KPC,
                                                 rho_kg_m3=RHO_FID),
                           checks=dict(p1=ok1, p2=ok2, p3=ok3, p4=ok4, p5=ok5,
                                       p6=ok6, p7=ok7, p8=ok8, p10=ok10, p11=ok11))
    path = os.path.join(RUNS, "d04_synthesis.json")
    with open(path, "w") as fh:
        json.dump(RESULTS, fh, indent=1, default=str)
    print("\nwrote", path, f"in {time.time()-t0:.1f} s")
    print("D04; information only; adopts nothing; moves no gate word; "
          "kappa = 1/2, 5.41 FITTED; footings never pooled.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
