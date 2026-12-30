#!/usr/bin/env python3
"""D09: is there a scale-free kinetic relation for K, q, w_b?

Reads the action's constants (D0, eps, a0 both footings) and the FTC2 section 5-6
meeting law (K = 500 cm^2/g at 200 km/s, q = 0.15, w_b = 900 km/s), plus the
collision invariants of FTC2 section 6 (charge, momentum pi_m, the scalar's
energy y) and the break calibration of section 7 (about 225 km/s in one
direction, one meeting in twenty, near 7e11-8e11 Msun).

It does three things and claims nothing beyond them:

  (1) certifies the DIMENSIONAL NO-GO for K by the exact nullspace of the
      dimension matrix of {K, G, c, a0}: the only dimensionless number the
      action's constants can form with K is X = K a0 / G.  Because a0 differs
      between footings, X differs, so no footing-blind function of
      (D0, eps, q) can return K = 500 on both footings.
  (2) does the same for w_b: the only invariant is Y = w_b / c, and Y is
      compared with the action's own pure numbers (eps, D0, ...).
  (3) derives F = w_b^2 / v_law^2(M_break) as a PURE NUMBER from the
      isothermal identity sigma_1 = v_law/sqrt(2) and the record's own break
      dispersion: F = 2 (w_b/225 km/s)^2 = 8 exactly.  It then proves that
      "the SAME F on both footings at fixed M_break" is algebraically
      impossible for any footing-blind w_b, with ratio exactly
      sqrt(a0_alt/a0_canon), and reports the M_break each footing predicts.

All gate thresholds and kill conditions were frozen in FROZEN_CRITERIA.md
before this file existed.  Information only; adopts nothing; moves no gate
word; kappa = 1/2, 5.41 FITTED; footings never pooled.

Usage: python3 -B -W ignore d09_kinetic.py
"""
import json
import math
import os
import sys
import time

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "runs")
os.makedirs(OUT, exist_ok=True)

# ---------------------------------------------------------------- record constants
# Re-typed from hy_41_flash_push/scripts/common.py; asserted equal at run time.
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
COMMON = os.path.join(REPO, "hy_41_flash_push", "scripts", "common.py")

D0 = 0.0741                     # threshold, FTC2 section 10
EPS = 0.003                     # push-equation regulator, FTC2 section 10
K_MEET = 500.0                  # cm^2/g at 200 km/s, FTC2 section 5
Q_TOUCH = 0.15                  # share of relative motion lost in a touch
W_BREAK = 900.0                 # km/s, FTC2 section 5
SIGMA1_BREAK = 225.0            # km/s in one direction, FTC2 section 7
M_BREAK_RECORD = 7.5e11         # Msun, centre of the 7e11-8e11 bracket, section 7
M_BRACKET_LO, M_BRACKET_HI = 7.0e11, 8.0e11
A0 = {"canonical": 9.360324825e-11, "alt": 1.131203541e-10}   # m/s^2
KPC = 3.0856775814913673e19     # m
GM_SUN = 4.30091e-6             # kpc (km/s)^2 / Msun  (= 4 pi G in those units)
C_KMS = 299792.458              # km/s

# cm^2/g -> m^2/kg : 1 cm^2/g = 1e-4 m^2 / 1e-3 kg = 0.1 m^2/kg
K_SI = K_MEET * 0.1             # m^2/kg


def a0_kpc(foot):
    """a0 in (km/s)^2 / kpc."""
    return A0[foot] * KPC / 1e6


def v_law2(M, foot):
    """v_law^2 = sqrt(G M a0), in (km/s)^2 (R5's definition)."""
    return math.sqrt(GM_SUN * M * a0_kpc(foot))


def r_edge(M, foot):
    """Outer edge of the coincidence set (R2): g_N(r_edge) = a0 D0^2/(1-D0)."""
    gN_edge = a0_kpc(foot) * D0 ** 2 / (1.0 - D0)
    return math.sqrt(GM_SUN * M / gN_edge)


def cross_check_common():
    """The constants above must equal the record's own common.py, or stop."""
    if not os.path.exists(COMMON):
        return "common.py not found (constants stand on FROZEN_CRITERIA.md)"
    ns = {}
    src = open(COMMON).read()
    # execute only the constant assignments, never the writers
    for line in src.splitlines():
        if line.startswith(("D0_H_OVER_H0", "EPS", "K_MEET", "Q_TOUCH", "W_BREAK",
                            "KAPPA", "COLD_SHARE")):
            exec(line, ns)
    pairs = [("D0_H_OVER_H0", D0), ("EPS", EPS), ("K_MEET", K_MEET),
             ("Q_TOUCH", Q_TOUCH), ("W_BREAK", W_BREAK)]
    for k, mine in pairs:
        assert abs(ns[k] - mine) < 1e-12, (k, ns[k], mine)
    return "matched common.py on %d constants" % len(pairs)


# ---------------------------------------------------------------- gates
def gate(name, ok, detail):
    print("  %-12s %s   %s" % (name, "PASS" if ok else "FAIL", detail))
    return dict(gate=name, pass_=bool(ok), detail=detail)


def g1_exact_identity():
    """a0*r_edge(M)/v_law^2(M) = sqrt(1-D0)/D0, exact and footing-blind."""
    print("\n[G1] exact identity a0 r_edge / v_law^2 = sqrt(1-D0)/D0")
    # exact, symbolic: r_edge = sqrt(G M (1-D0)/(a0 D0^2)); v_law^2 = sqrt(G M a0)
    GM, a0s, D0s = sp.symbols("GM a0sym D0sym", positive=True)
    gN_edge = a0s * D0s ** 2 / (1 - D0s)
    r_e = sp.sqrt(GM / gN_edge)
    v2 = sp.sqrt(GM * a0s)
    expr = a0s * r_e / v2
    target = sp.sqrt(1 - D0s) / D0s
    exact = sp.simplify(expr ** 2 - target ** 2) == 0 and sp.simplify(
        expr.subs({GM: sp.Rational(3, 2), a0s: sp.Rational(7, 5),
                   D0s: sp.Rational(741, 10000)}) - target.subs(D0s, sp.Rational(741, 10000))) == 0
    worst = 0.0
    rows = []
    for foot in ("canonical", "alt"):
        for M in (1e9, 1e10, 1e11, 7.5e11, 1e12, 1e13):
            got = a0_kpc(foot) * r_edge(M, foot) / v_law2(M, foot)
            want = math.sqrt(1.0 - D0) / D0
            worst = max(worst, abs(got / want - 1.0))
        rows.append(dict(foot=foot, value=a0_kpc(foot) * r_edge(1e10, foot) / v_law2(1e10, foot)))
    print("    exact (sympy, rational point D0=0.0741): %s" % exact)
    print("    numeric value on both footings, M in 1e9..1e13: %.10f  (worst rel dev %.2e)"
          % (math.sqrt(1.0 - D0) / D0, worst))
    print("    recorded in R5: 12.9857")
    # companion identity for R5's other quoted number: w_b^2/(a0 r_edge) = F D0/sqrt(1-D0)
    print("    companion identity (ties R5's 0.646 / 0.588 at M_break = 7.5e11):")
    print("      w_b^2/(a0 r_edge) = F * D0/sqrt(1-D0)")
    for foot in ("canonical", "alt"):
        F = W_BREAK ** 2 / v_law2(M_BREAK_RECORD, foot)
        lhs = W_BREAK ** 2 / (a0_kpc(foot) * r_edge(M_BREAK_RECORD, foot))
        rhs = F * D0 / math.sqrt(1.0 - D0)
        print("      %-10s lhs %.6f = rhs %.6f   (rel dev %.1e; R5 %.3f)"
              % (foot, lhs, rhs, abs(lhs / rhs - 1.0),
                 0.646 if foot == "canonical" else 0.588))
    return gate("D09-G1", exact and worst < 1e-12,
                "sqrt(1-D0)/D0 = %.7f; exact=%s; worst rel dev %.1e"
                % (math.sqrt(1.0 - D0) / D0, exact, worst)), rows


def nullspace_of(names, dims):
    """Rank and nullspace of the dimension matrix whose columns are `names`."""
    A = sp.Matrix(dims).T          # rows = L,M,T ; columns = generators
    ns = A.nullspace()
    basis = []
    for v in ns:
        # normalise to the first nonzero entry = 1 when it is rational
        vals = [sp.nsimplify(x) for x in v]
        first = next(x for x in vals if x != 0)
        basis.append(tuple(sp.simplify(x / first) for x in vals))
    return A.rank(), len(ns), basis


def g2_g3_g4_K():
    """The dimensionless content of {K,G,c,a0} is exactly X = K a0/G."""
    print("\n[G2] dimension matrix of {K, G, c, a0}")
    names = ["K", "G", "c", "a0"]
    # (L, M, T) exponents
    dims = [(-0 + 2, -1, 0),        # K  : L^2 M^-1
            (3, -1, -2),            # G
            (1, 0, -1),             # c
            (1, 0, -2)]             # a0
    rank, dim, basis = nullspace_of(names, dims)
    print("    rank = %d, dim(nullspace) = %d" % (rank, dim))
    for b in basis:
        print("    basis vector (K,G,c,a0) = %s" % (b,))
    ok2 = (rank == 3 and dim == 1 and basis == [(sp.Integer(1), sp.Integer(-1),
                                                 sp.Integer(0), sp.Integer(1))])
    print("    unique invariant: X = K a0 / G   (the only dimensionless number available)")
    # what K must be if the action's constants only give X:
    print("\n[G2b] the meeting sector's dimensionless content: a COUNTED flat direction")
    names2 = ["K", "w_b", "G", "c", "a0"]
    dims2 = [(2, -1, 0), (1, 0, -1), (3, -1, -2), (1, 0, -1), (1, 0, -2)]
    rank2, dim2, basis2 = nullspace_of(names2, dims2)
    print("    dimension matrix of {K, w_b, G, c, a0}: rank %d, nullspace dim %d"
          % (rank2, dim2))
    for b in basis2:
        print("    invariant (K,w_b,G,c,a0) = %s" % (b,))
    print("    The FTC2 section 6 invariants (charge, momentum pi_m, the scalar's energy y)")
    print("    are all HOMOGENEOUS constraints on the operator: they fix its shape, not any")
    print("    value.  Counting: 3 invariants, 0 relations that mix weights -> the action's")
    print("    constants leave %d dimensionless directions free in (K, w_b) and q free in" % dim2)
    print("    (0,2).  A relation can pin one only by mixing weights, i.e. by carrying a")
    print("    dimensionful constant the action does not have.  That is the no-go in its")
    print("    positive form: flat directions = 3 (X, Y, q), relations = 0.")
    ok2b = (rank2 == 3 and dim2 == 2)
    g2b = gate("D09-G2b", ok2b, "rank %d, %d flat directions in (K,w_b) + 1 in q; "
                "0 weight-mixing relations" % (rank2, dim2))
    print("\n[G3] footing split of X = K a0 / G at the hand-set K = 500 cm^2/g")
    X = {f: K_SI * A0[f] / 6.67430e-11 for f in A0}
    for f in A0:
        print("    %-10s X = %.6f" % (f, X[f]))
    ratio = X["canonical"] / X["alt"]
    print("    X_can/X_alt = %.6f   (a0_can/a0_alt = %.6f)"
          % (ratio, A0["canonical"] / A0["alt"]))
    print("    K reconstructed from X (roundtrip / unit check, cm^2/g): %.3f / %.3f"
          % (X["canonical"] * (6.67430e-11 / A0["canonical"]) / 0.1,
             X["alt"] * (6.67430e-11 / A0["alt"]) / 0.1))
    ok3 = abs(ratio - 1.0) > 0.10
    g3 = gate("D09-G3", ok3, "X_can/X_alt = %.6f, so no footing-blind C exists" % ratio)

    print("\n[G4] the action's own pure numbers as C in K = C G/a0  (G/a0 in cm^2/g)")
    cands = {"D0": D0, "2*D0": 2 * D0, "D0/(1-D0)": D0 / (1 - D0), "eps": EPS,
             "q": Q_TOUCH, "sqrt(1-D0)/D0": math.sqrt(1 - D0) / D0,
             "1/D0": 1.0 / D0, "D0^2": D0 ** 2, "eps/D0": EPS / D0,
             "5.41*sqrt(1-D0)/D0 (uses the FITTED share, not of the stock)":
                 5.41 * math.sqrt(1 - D0) / D0,
             "1/(q*D0)": 1.0 / (Q_TOUCH * D0)}
    table = []
    for nm, Cv in cands.items():
        pred = {}
        for f in A0:
            Ga0 = 6.67430e-11 / A0[f]              # m^2/kg
            pred[f] = Cv * Ga0 / 0.1              # cm^2/g
        hit = all(abs(pred[f] / K_MEET - 1.0) < 0.05 for f in A0)
        table.append(dict(C=nm, value=Cv, K_canonical=pred["canonical"],
                          K_alt=pred["alt"],
                          dev_can=pred["canonical"] / K_MEET - 1.0,
                          dev_alt=pred["alt"] / K_MEET - 1.0, both_5pct=bool(hit)))
        print("    C = %-16s %8.5f -> K = %8.1f / %8.1f cm^2/g  (dev %+7.1f%% / %+7.1f%%)%s"
              % (nm, Cv, pred["canonical"], pred["alt"],
                 100 * (pred["canonical"] / K_MEET - 1), 100 * (pred["alt"] / K_MEET - 1),
                 "   <== BOTH 5%" if hit else ""))
    # the carrier itself, for reference
    for f in A0:
        print("    G/a0 on %-10s = %.4f cm^2/g" % (f, 6.67430e-11 / A0[f] / 0.1))
    ok4 = not any(t["both_5pct"] for t in table)
    near = [t for t in table if min(abs(t["dev_can"]), abs(t["dev_alt"])) < 0.02]
    print("    nearest single-footing candidate(s) within 2%%: %s"
          % (", ".join("%s (%+.1f%% / %+.1f%%)" % (t["C"], 100 * t["dev_can"],
                                                   100 * t["dev_alt"]) for t in near)
             if near else "none"))
    g4 = gate("D09-G4", ok4,
              "no pure number of the action's stock returns 500 cm^2/g on both footings")
    return [gate("D09-G2", ok2, "rank %d, nullspace dim %d, unique vector (1,-1,0,1)"
                 % (rank, dim)), g2b, g3, g4], dict(rank=rank, nullspace_dim=dim,
                                                    basis=[str(b) for b in basis],
                                                    sector_rank=rank2,
                                                    sector_flat_dirs=dim2,
                                                    sector_basis=[str(b) for b in basis2]), X, table


def g5_wb():
    """The only invariant of {w_b,G,c,a0} is Y = w_b/c; compare with pure numbers."""
    print("\n[G5] dimension matrix of {w_b, G, c, a0}")
    names = ["w_b", "G", "c", "a0"]
    dims = [(1, 0, -1), (3, -1, -2), (1, 0, -1), (1, 0, -2)]
    rank, dim, basis = nullspace_of(names, dims)
    print("    rank = %d, dim(nullspace) = %d" % (rank, dim))
    for b in basis:
        print("    basis vector (w_b,G,c,a0) = %s" % (b,))
    ok = (rank == 3 and dim == 1 and basis == [(sp.Integer(1), sp.Integer(0),
                                                sp.Integer(-1), sp.Integer(0))])
    Y = W_BREAK / C_KMS
    print("    unique invariant: Y = w_b/c = %.9f" % Y)
    print("    the action's pure numbers: eps = %.9f  (Y/eps - 1 = %+.4f%%)"
          % (EPS, 100 * (Y / EPS - 1)))
    print("                               D0 = %.9f  (Y/D0 - 1 = %+.2f%%)"
          % (D0, 100 * (Y / D0 - 1)))
    print("                               2D0 = %.9f (Y/2D0 - 1 = %+.2f%%)"
          % (2 * D0, 100 * (Y / (2 * D0) - 1)))
    print("                               q = %.9f  (Y/q - 1 = %+.2f%%)"
          % (Q_TOUCH, 100 * (Y / Q_TOUCH - 1)))
    print("    candidate relation w_b = eps*c -> %.3f km/s (hand-set 900)"
          % (EPS * C_KMS))
    hit = abs(Y / EPS - 1.0) < 0.01
    print("    HIT CONDITION (|Y/eps-1| < 1%%): %s" % ("HIT" if hit else "MISS"))
    return gate("D09-G5", ok, "unique invariant Y = w_b/c = %.9f; %s"
                % (Y, "HIT vs eps (%.3f km/s)" % (EPS * C_KMS) if hit else "no hit")), \
        dict(Y=Y, wb_from_eps_kms=EPS * C_KMS, hit=bool(hit))


def g6_F():
    """F = 2 (w_b/sigma_1)^2, exact 8 at the record's own break dispersion."""
    print("\n[G6] F = w_b^2/v_law^2 from the isothermal identity sigma_1 = v_law/sqrt(2)")
    print("    proof: settled halo has a flat curve -> rho ~ r^-2 -> Jeans gives")
    print("           sigma_r^2 = v_law^2/2 exactly (singular isothermal sphere).")
    print("           Hence F = w_b^2/v_law^2 = (w_b/sigma_1)^2 / 2.")
    F_derived = (W_BREAK / SIGMA1_BREAK) ** 2 / 2.0
    print("    w_b/sigma_1,break = %.6f -> F = %.6f (exact rational %.0f)"
          % (W_BREAK / SIGMA1_BREAK, F_derived, sp.Rational(int(W_BREAK),
                                                            int(SIGMA1_BREAK)) ** 2 / 2))
    obs = {}
    for f in A0:
        obs[f] = W_BREAK ** 2 / v_law2(M_BREAK_RECORD, f)
        print("    observed F at M = %.2e Msun, %-10s = %.6f  (R5: %.3f)"
              % (M_BREAK_RECORD, f, obs[f], 8.392 if f == "canonical" else 7.634))
    gm = math.sqrt(obs["canonical"] * obs["alt"])
    print("    geometric mean of the two observed F = %.6f" % gm)
    print("    |geometric mean / 8 - 1| = %.2e" % abs(gm / F_derived - 1.0))
    # footing-blindness of the isothermal constant
    print("    sigma_1/v_law = 1/sqrt(2) contains no a0 -> footing-blind by construction")
    ok = abs(gm / F_derived - 1.0) < 0.01
    return gate("D09-G6", ok, "F_derived = %.4f; observed geometric mean %.5f (%.3f%% off)"
                % (F_derived, gm, 100 * (gm / F_derived - 1))), obs, F_derived


def g7_no_go(obs):
    """At fixed M and footing-blind w_b, F must scale as a0^-1/2: ratio exact."""
    print("\n[G7] the 'same F on both footings' target: exact obstruction")
    # dimensionless content of {w_b, G, M, a0, c}
    names = ["w_b", "G", "M", "a0", "c"]
    dims = [(1, 0, -1), (3, -1, -2), (0, 1, 0), (1, 0, -2), (1, 0, -1)]
    rank, dim, basis = nullspace_of(names, dims)
    print("    dimension matrix of {w_b,G,M,a0,c}: rank %d, nullspace dim %d" % (rank, dim))
    for b in basis:
        print("    invariant (w_b,G,M,a0,c) = %s" % (b,))
    print("    i.e. the only dimensionless numbers are Y = w_b/c and Z = w_b^4/(G M a0).")
    print("    F^2 = Z.  At fixed M and footing-blind w_b, Z = w_b^4/(G M a0) ~ 1/a0:")
    print("    F_can/F_alt = sqrt(a0_alt/a0_can) EXACTLY, whatever F is.")
    want = math.sqrt(A0["alt"] / A0["canonical"])
    got = obs["canonical"] / obs["alt"]
    print("    sqrt(a0_alt/a0_can) = %.8f ; F_obs_can/F_obs_alt = %.8f ; rel dev %.2e"
          % (want, got, abs(got / want - 1.0)))
    print("    -> a footing-blind w_b at fixed M_break CANNOT give the same F, and the")
    print("       only footing-blind dimensionful speed is c (G7 basis): so a footing-blind")
    print("       F at fixed M needs an acceleration scale other than a0, i.e. a NEW")
    print("       fitted dimensionful constant.  (K-D09-d is therefore vacuous for any")
    print("       footing-blind w_b: every such candidate splits F by the same factor.)")
    ok = abs(got / want - 1.0) < 5e-3
    return gate("D09-G7", ok, "observed footing ratio %.6f vs sqrt(a0 ratio) %.6f"
                % (got, want)), dict(rank=rank, nullspace_dim=dim,
                                     basis=[str(b) for b in basis],
                                     ratio_obs=got, ratio_algebraic=want)


def g8_mbreak(obs, F_derived):
    """The mass each footing predicts once F is a pure number."""
    print("\n[G8] M_break that F = 8 predicts: M = w_b^4 / (G a0 F^2)")
    Mpred = {}
    for f in A0:
        Mp = W_BREAK ** 4 / (GM_SUN * a0_kpc(f) * F_derived ** 2)
        Mpred[f] = Mp
        print("    %-10s M_break = %.5e Msun  (record bracket %.1e - %.1e; %+.1f%% / %+.1f%%)"
              % (f, Mp, M_BRACKET_LO, M_BRACKET_HI,
                 100 * (Mp / M_BRACKET_LO - 1), 100 * (Mp / M_BRACKET_HI - 1)))
        # by construction F=8 <=> sigma_1 = 225 at this footing's own M_break
        print("               check: v_law/sqrt(2) = %.2f km/s (F = 8 <=> 225 by construction)"
              % (math.sqrt(v_law2(Mp, f)) / math.sqrt(2)))
    ratio = A0["alt"] / A0["canonical"]
    bracket = M_BRACKET_HI / M_BRACKET_LO
    print("    required footing split of M_break = a0_alt/a0_can = %.6f" % ratio)
    print("    width of the record's bracket   = %.1e/%.1e = %.6f" % (M_BRACKET_HI, M_BRACKET_LO, bracket))
    print("    bracket can hold both footings: %s (need split <= width)" % (ratio <= bracket))
    ok = bracket < ratio
    return gate("D09-G8", ok, "required split %.4f > bracket width %.4f: one bracket "
                "cannot contain both footings" % (ratio, bracket)), Mpred


def g9_record_numbers():
    """The record's three break numbers are not mutually consistent under a Maxwellian."""
    print("\n[G9] internal consistency of the record's break numbers (FTC2 section 7)")
    # w = v1 - v2, v_i ~ N(0, sigma_1^2) -> sigma_w = sqrt(2) sigma_1
    def P(wb, s1):
        return math.erfc(wb / (2.0 * s1))
    p225 = P(W_BREAK, SIGMA1_BREAK)
    print("    P(|w| >= 900 km/s) with sigma_1 = 225 km/s  = %.5f  = 1 in %.1f"
          % (p225, 1 / p225))
    # sigma_1 that makes it one in twenty (P increases with sigma_1)
    lo, hi = 50.0, 900.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if P(W_BREAK, mid) < 0.05:
            lo = mid
        else:
            hi = mid
    s1_20 = 0.5 * (lo + hi)
    print("    sigma_1 that makes it one in twenty          = %.2f km/s" % s1_20)
    F_20 = (W_BREAK / s1_20) ** 2 / 2.0
    obs_can = W_BREAK ** 2 / v_law2(M_BREAK_RECORD, "canonical")
    print("    F implied by the 1-in-20 reading = %.4f  (observed %.3f) -> %+.1f%%"
          % (F_20, obs_can, 100 * (F_20 / obs_can - 1)))
    ok = (p225 < 0.02) and abs(F_20 / obs_can - 1.0) > 0.5
    return gate("D09-G9", ok, "225 km/s gives 1 in %.0f, not 1 in 20; the 1-in-20 reading "
                "needs sigma_1 = %.1f km/s and gives F = %.2f" % (1 / p225, s1_20, F_20)), \
        dict(p_at_225=p225, one_in=1 / p225, sigma1_for_1_in_20=s1_20, F_at_1_in_20=F_20)


def g10_q():
    """q is a flat direction: dimensionless, so no dimensionful constant carries it."""
    print("\n[G10] q = 0.15")
    print("    q is dimensionless; adding it to the generator list adds a column of zeros")
    print("    to the dimension matrix, so the nullspace grows by one and no relation")
    print("    among dimensionless constants can fix it (a relation would be an equality")
    print("    of pure numbers, i.e. a coincidence, not a derivation).")
    print("    operator range from the H-theorem: 0 < q < 2 (q(2-q) > 0).  q = 0.15 lies")
    print("    inside, and nothing in the action selects 0.15 inside (0,2).")
    cands = {"2*D0": 2 * D0, "D0/(1-D0)": D0 / (1 - D0), "1/D0*eps": EPS / D0,
             "eps": EPS, "sqrt(D0)": math.sqrt(D0), "1-2*D0": 1 - 2 * D0}
    near = []
    for nm, v in cands.items():
        dev = Q_TOUCH / v - 1.0
        near.append(dict(candidate=nm, value=v, rel_dev=dev))
        print("    q/%-10s = %.5f (rel dev %+.1f%%)%s"
              % (nm, Q_TOUCH / v, 100 * dev, "   <== within 2%" if abs(dev) < 0.02 else ""))
    within1 = [n for n in near if abs(n["rel_dev"]) < 0.01]
    ok = len(within1) == 0
    return gate("D09-G10", ok, "no pure number of the action's stock is within 1%% of q; "
                "nearest is 2D0 = %.4f (%.1f%%)" % (2 * D0, 100 * abs(Q_TOUCH / (2 * D0) - 1))), near


def main():
    t0 = time.time()
    print("=" * 78)
    print("D09 | scale-free kinetic relation for K, q, w_b | information only")
    print("kappa=1/2, 5.41 FITTED; footings never pooled; no door adopted")
    print("=" * 78)
    print("constants: %s" % cross_check_common())

    g1, idrows = g1_exact_identity()
    (g2, g2b, g3, g4), dimblk, X, Ktable = g2_g3_g4_K()
    g5, wbblk = g5_wb()
    g6, obs, Fd = g6_F()
    g7, nogoblk = g7_no_go(obs)
    g8, Mpred = g8_mbreak(obs, Fd)
    g9, recblk = g9_record_numbers()
    g10, qnear = g10_q()

    gates = [g1, g2, g2b, g3, g4, g5, g6, g7, g8, g9, g10]

    # ---- kill conditions, evaluated from the computed numbers only
    print("\n" + "-" * 78)
    print("KILL CONDITIONS (registered in FROZEN_CRITERIA.md before the run)")
    kills = {}

    # K-D09-a: any expression from {a0,G,c,D0,eps,q} reproducing K=500 on BOTH footings
    kills["K-D09-a"] = dict(
        killed=bool(any(t["both_5pct"] for t in Ktable)),
        statement="any expression from (a0,G,c,D0,eps,q) within 1% of K=500 on BOTH footings")
    print("  K-D09-a  dimensional no-go for K  : %s"
          % ("DEAD (a candidate exists)" if kills["K-D09-a"]["killed"] else "STANDS"))

    # K-D09-b: F=8 must hit the observed geometric mean within 2%
    gm = math.sqrt(obs["canonical"] * obs["alt"])
    kills["K-D09-b"] = dict(killed=bool(abs(gm / Fd - 1.0) >= 0.02),
                            dev=abs(gm / Fd - 1.0))
    print("  K-D09-b  F = 2(w_b/225)^2 = %.4f vs observed geometric mean %.5f : %s"
          % (Fd, gm, "DEAD" if kills["K-D09-b"]["killed"] else "STANDS"))

    # K-D09-c: the footing ratio must be the algebraic one
    kills["K-D09-c"] = dict(killed=bool(abs(nogoblk["ratio_obs"] / nogoblk["ratio_algebraic"] - 1)
                                        >= 5e-3),
                            dev=abs(nogoblk["ratio_obs"] / nogoblk["ratio_algebraic"] - 1))
    print("  K-D09-c  footing ratio is a0-driven (%+.3f%% from exact) : %s"
          % (100 * (nogoblk["ratio_obs"] / nogoblk["ratio_algebraic"] - 1),
             "DEAD" if kills["K-D09-c"]["killed"] else "STANDS"))

    # K-D09-d: every footing-blind w_b gives the same split -> the line is vacuous.
    # Derived, not asserted: it holds iff the observed ratio IS the algebraic one.
    vac = bool(abs(nogoblk["ratio_obs"] / nogoblk["ratio_algebraic"] - 1.0) < 5e-3)
    kills["K-D09-d"] = dict(vacuous=vac,
                            statement="no footing-blind w_b gives the same F on both "
                                      "footings at fixed M_break (G7 is an identity)")
    print("  K-D09-d  vacuous=%s: every footing-blind w_b gives F_can/F_alt = %.6f "
          "regardless of its value -> CLOSED" % (vac, nogoblk["ratio_algebraic"]))

    payload = dict(door="D09", seconds=round(time.time() - t0, 3),
                   constants=dict(D0=D0, eps=EPS, K_cm2_per_g=K_MEET, q=Q_TOUCH,
                                  w_b_kms=W_BREAK, sigma1_break_kms=SIGMA1_BREAK,
                                  M_break_record=M_BREAK_RECORD, a0=A0),
                   gates=[dict(gate=g["gate"], pass_=g["pass_"], detail=g["detail"])
                          for g in gates],
                   identity=dict(sqrt1mD0_over_D0=math.sqrt(1 - D0) / D0,
                                 worst_rel_dev=[r for r in idrows]),
                   dimension_K=dimblk, X=X, K_candidates=Ktable,
                   w_b=wbblk, F=dict(observed=obs, derived=Fd,
                                     geometric_mean=gm),
                   no_go_F=nogoblk, M_break_predicted=Mpred,
                   record_break_numbers=recblk, q_candidates=qnear,
                   kills=kills,
                   note="Derivation/refutation only; no gate word moves.")
    path = os.path.join(OUT, "d09_kinetic.json")
    json.dump(payload, open(path, "w"), indent=2, sort_keys=True)
    npass = sum(1 for g in gates if g["pass_"])
    print("\n  %d/%d gates PASS; wrote %s" % (npass, len(gates), path))
    print("  elapsed %.2f s" % (time.time() - t0))
    return 0


if __name__ == "__main__":
    sys.exit(main())
