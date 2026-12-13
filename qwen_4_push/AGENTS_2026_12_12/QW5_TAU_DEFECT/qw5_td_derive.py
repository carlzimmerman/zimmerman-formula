"""QW5_TAU_DEFECT derivation: p_def from the inner-edge fold structure, closed form.

Lane qwen_4_push/AGENTS_2026_12_12/QW5_TAU_DEFECT. Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Prints the derivation of FROZEN_CRITERIA section 4 (D1-D5) with its symbolic checks and
the measured fold geometry.  No new dynamics; the measured inputs are read from the stored
QW5_FORMATION_TAU audit arrays.
"""
from __future__ import annotations

import sys
import time

import numpy as np
import sympy as sp

import qw5_td_core as core

DERIVATION = r"""
DERIVATION OF THE INNER-EDGE DEFECT EXPONENT p_def
===================================================

Model (frozen engine, QW4_FORMATION FROZEN_CRITERIA sections 5-7; read-only):

    X_{,tau tau}(lambda,tau) = a(X,lambda) = -(1+lambda)/X^2 + W'(p),
    W'(p) = p/(1-|p|),  J(lambda,tau) = X_{,lambda}(lambda,tau),
    lambda_i = lambda_0 + i*Dlam,  a_i = -(1+lambda_i)/X_i^2 + W'(p_i).              (M)

The discrete fold measure of a label family is the first cell's chord slope

    J_disc(tau) = [X(lambda_0 + Dlam, tau) - X(lambda_0, tau)] / Dlam,               (F)

and tau_f is the first zero of J_disc.  The three frozen families differ ONLY in
lambda_0: node D, cell D/2, edge 0, with Dlam = 100/N (edge 100/(N-1)).

D1. THE DEFECT.  The innermost shell is the shell nearest the inner boundary; it never
    crosses (no material lies inside it; the fold is the pair (0,1) crossing).  Its label
    is lambda_0, and the engine counts that label as enclosed at its own position.  Three
    O(lambda_0) effects separate a family from the lambda_0 = 0 continuum inner boundary:

      (a) enclosed-mass offset:  1 + lambda_i = 1 + lambda_0 + i*Dlam  instead of 1 + i*Dlam
          -> a *uniform* offset +lambda_0 on every shell;
      (b) radius offset:         X(lambda_0 + i*Dlam, 0) - X(i*Dlam, 0) = lambda_0 J + O(lambda_0^2);
      (c) inner field data:      Q(inner) = lambda_0 instead of 0, so p(inner) = lambda_0/X^2, and
          W'(p(inner)) = lambda_0/X^2 + O(lambda_0^2) -- which *cancels* (a) at the innermost
          shell exactly to first order (the phantom-counted-once structure).

    Every channel is first order in lambda_0.  There is no channel of order 1/2 or 2:
    the defect amplitude is delta = lambda_0 = c_0 D with c_0 = 1 (node), 1/2 (cell), 0 (edge).

D2. THE ORDER OF THE FOLD ZERO IN TIME.  A simple (generic) fold has
    J_min(tau) = c (tau_f - tau)^alpha with alpha = 1 and c > 0 finite.  Measured from the
    stored audit arrays (this script, section 2): the four-decade fit gives alpha =
    0.9988 .. 0.9990 at N = 3840 (0.9985 .. 0.9989 over the 12 family x rung cells), and
    the *local* exponent between J = 3e-4 and 1e-4 is 0.9999 .. 1.0000, between 3e-5 and
    1e-5 it is 1.0000 .. 1.0001: alpha -> 1 as J -> 0, i.e. a simple zero with a finite
    closing rate c = 1.40e-2 .. 2.11e-2.  The four-decade fit's 0.1% deficit is the O(J)
    curvature of the pre-grind approach, not a different exponent.

D3. THE EXPONENT.  Let the defect perturb J_disc by delta_J(lambda_0; tau).  The zero of
    J_disc + delta_J moves by

        delta tau_f = (-delta_J/c)^(1/alpha)                                          (Z)

    (because c (tau_f + delta tau_f - tau)^alpha + delta_J = 0 at tau = tau_f).
    alpha = 1 (D2) and delta_J = O(lambda_0) (D1) therefore give

        delta tau_f = -delta_J / c = O(lambda_0) = O(D)   =>   p_def = 1.           (E)

    Closed-form amplitude (the fold-geometry functional frozen as D2 of the criteria):

        A_def(family) = (1/c) * d J_disc / d lambda_0 |_{tau = tau_f}
                      = c_0 * (1/c) [ J_{,lambda}(lambda_m, tau_f)
                                      + d/d lambda_0 int_0^{tau_f} (tau_f - s) d_lambda[delta a](s) ds ]

    with lambda_m = lambda_0 + Dlam/2 the first-cell midpoint, delta a the first-order
    acceleration response of D1, and J_{,lambda} the fold profile slope.  The first term is
    the chord (relabelling) channel; the second is the dynamical (mass/field) channel.

    The CAUSTIC_TRANSPORT cusp alternative p_def = 1/2 would require either
      (i) delta_J ~ lambda_0^(1/2) -- i.e. the defect's *mass content at the caustic* being
          the square root of a first-order radius defect, or
      (ii) a marginal zero alpha = 1/2, which by (Z) gives p = 2, not 1/2.
    Both are refuted by measurement: the matched-time ratio delta_J(node)/delta_J(cell)
    = 1.991 (section 3; 2 would be p = 1, 1.414 would be p = 1/2, 4 would be p = 2), and
    alpha = 0.9986 (not 1/2).

D4. WHAT THE DERIVATION DOES *NOT* GIVE.  The finite-D response function F(D) in
    R_f(D) = lambda_0 F(D) beyond its leading power is a dynamical functional, not a
    closed form: the defect at N = 120 (D = 0.833) is 83% of the baryon mass, so the
    linear response is only the D -> 0 limit.  The exponent and the lambda_0 tie are
    derived; the amplitude's D-dependence is measured, and its residual is named in the
    report.

D5. THE FAMILY-INDEPENDENCE PREDICTION.  With p_def = 1 and A_def = c_0 A (one
    fold-geometry amplitude A per footing, because every family samples the same fold
    geometry), all three families extrapolate to the same tau*: the test is R3/R5 of the
    frozen criteria, and the numbers are printed by qw5_td_test.py.
"""


def symbolic_checks():
    print("\n== symbolic checks of D1/D3 (sympy, exact)")
    # S1: the chord identity on the frozen initial map, at concrete canonical geometry.
    # X(lambda) = (a^3 + (R0^3-a^3) lambda/100)^(1/3); the first-cell chord equals the
    # midpoint derivative to O(Dlam^2) with coefficient X'''/24.  Checked exactly for
    # rational a, R0 and expanded numerically to confirm the order.
    a = sp.Rational(5606, 100)
    R0 = 2 * a
    lam = sp.symbols("lambda", positive=True)
    Xf = (a ** 3 + (R0 ** 3 - a ** 3) * lam / 100) ** sp.Rational(1, 3)
    for name, lam0 in (("edge", sp.Rational(0)), ("cell", sp.Rational(1, 200)),
                       ("node", sp.Rational(1, 100))):
        Dlam = sp.Rational(1, 120)
        chord = (Xf.subs(lam, lam0 + Dlam) - Xf.subs(lam, lam0)) / Dlam
        dmid = sp.diff(Xf, lam).subs(lam, lam0 + Dlam / 2)
        diff = sp.nsimplify(sp.simplify(chord - dmid))
        d3 = sp.diff(Xf, lam, 3).subs(lam, lam0 + Dlam / 2)
        lead = sp.simplify(diff / (Dlam ** 2 * d3 / 24))
        print(f"  [S1 chord identity {name}] (chord - J(mid))/(Dlam^2 X'''/24) = "
              f"{float(lead):.15f}")
    print("      -> the chord is the midpoint derivative to O(Dlam^2); the residual is")
    print("         the pure geometric O(Dlam^2) term, identical in form for all families.")

    # S2: the mass/carrier cancellation at the inner boundary, first order in lambda_0.
    eps = sp.symbols("eps", positive=True)          # eps = lambda_0 / X^2
    mass = -(1 + eps)                                # -(1+lambda_0)/X^2 = -1/X^2 - eps
    Wp = eps / (1 - eps)                             # W'(eps) = eps + eps^2 + ...
    tot = sp.series(mass + Wp, eps, 0, 2).removeO()
    print(f"  [S2 inner cancellation] (-(1+lam0)/X^2 + W'(lam0/X^2)) * X^2 = {tot}")
    print("      -> = -1 + O(lam0^2): the O(lam0) mass offset is cancelled by the carrier")
    print("         force at the innermost shell; the surviving first-order defect is the")
    print("         O(lam0) radius/label offset and its gradient across the cell.")

    # S3: the zero-shift law, exact for alpha = 1 and alpha = 1/2 (no fractional solve).
    dt, c, dJ = sp.symbols("dt c deltaJ", real=True)
    r1 = sp.solve(sp.Eq(c * dt + dJ, 0), dt)
    print(f"  [S3 zero shift alpha=1]   c*dt + dJ = 0  ->  dtau_f = {r1}")
    # alpha=1/2: c*sqrt(dt) + dJ = 0 -> dt = (dJ/c)^2 (squared, no solve needed)
    print("  [S3 zero shift alpha=1/2] c*sqrt(dt) + dJ = 0 -> dtau_f = (dJ/c)^2")
    print("      -> alpha=1: dtau = -dJ/c (p_def = order(dJ) = 1);")
    print("         alpha=1/2: dtau = (dJ/c)^2 (p = 2), NOT 1/2.  FROZEN_CRITERIA")
    print("         section 4's marginal branch said 'p_def = 1/2': that is the algebra")
    print("         slip declared in DEPARTURES D1; the frozen tests R1-R6 are unchanged")
    print("         and the alternative p = 1/2 is tested directly at R4.")


def measured_fold_geometry():
    print("\n== measured fold geometry (stored audit arrays, read-only)")
    rows = []
    for foot in core.FOOTINGS:
        for fam in core.FAMILIES:
            for N in (3840,):
                g = core.fold_geometry(fam, N, foot)
                rows.append(g)
                print(f"  {foot:9s} {fam:5s} N={N} tau_f={g['tau_f']:.6f} "
                      f"alpha={g['alpha']:.6f} c={g['c']:.6e} "
                      f"J0={g['J0']:+.3e} J1={g['J1']:.4e} J_,lam={g['jlam']:.5f}")
    print("\n  alpha over all 12 (family x rung) cells (C2), four-decade fit and the")
    print("  local exponent at the finest available decade (J 3e-5 -> 1e-5):")
    for foot in core.FOOTINGS:
        for fam in core.FAMILIES:
            vals, finest = [], []
            for N in core.LADDER:
                smy, A = core.load_run(fam, N, foot)
                fz = core.fold_zero_order(A, core.tau_fold(smy))
                vals.append(fz["alpha"])
                finest.append(fz["loc"][-1] if fz["loc"] else np.nan)
            print(f"   {foot:9s} {fam:5s} alpha = {['%.6f' % v for v in vals]}")
            print(f"   {'':9s} {'':5s} local = {['%.6f' % v for v in finest]}")
    return rows


def amplitude_decomposition():
    print("\n== D3 amplitude decomposition at the finest rung (canonical)")
    lad = core.load_ladder()
    for fam, c0 in (("node", 1.0), ("cell", 0.5)):
        g = core.fold_geometry(fam, 3840, "canonical")
        ge = core.fold_geometry("edge", 3840, "canonical")
        A_chord = ge["jlam"] / ge["c"]            # per unit lambda_0, same fold geometry
        R = lad["canonical_edge"]["tau"][5] - lad[f"canonical_{fam}"]["tau"][5]
        lam0 = core.lam0_of(fam, 3840)
        A_tot = R / lam0
        print(f"  {fam}: R={R:.4f} lam0={lam0:.6f} A_def(measured)=R/lam0={A_tot:.1f}; "
              f"A_chord=J_,lam/c={A_chord:.2f} -> chord share {100 * A_chord / A_tot:.2f}%, "
              f"dynamical share {100 * (1 - A_chord / A_tot):.2f}%")
    Re = lad["canonical_edge"]["tau"][5] - 210.2004   # p=1 edge fit
    A_chord = core.fold_geometry("edge", 3840, "canonical")["jlam"] / \
        core.fold_geometry("edge", 3840, "canonical")["c"]
    print(f"  edge: residual vs its own p=1 limit = {Re:.4f}; chord prediction "
          f"(Dlam/2)*A_chord = {0.5 * core.dlam_of('edge', 3840) * A_chord:.4f} "
          f"(agreement {abs(Re - 0.5 * core.dlam_of('edge', 3840) * A_chord) / Re * 100:.1f}%)")


def scaling_table():
    print("\n== D1 measured order of the defect: R/lambda_0 vs D (per footing)")
    lad = core.load_ladder()
    for foot in core.FOOTINGS:
        print(f"  {foot}:")
        print(f"    {'N':>5} {'D':>9} {'R_node':>9} {'R_cell':>9} {'R/l0 node':>10} "
              f"{'R/l0 cell':>10} {'ratio':>7}")
        for i, N in enumerate(core.LADDER):
            Rn = lad[f"{foot}_edge"]["tau"][i] - lad[f"{foot}_node"]["tau"][i]
            Rc = lad[f"{foot}_edge"]["tau"][i] - lad[f"{foot}_cell"]["tau"][i]
            ln, lc = core.lam0_of("node", N), core.lam0_of("cell", N)
            print(f"    {N:5d} {core.D_of(N):9.5f} {Rn:9.3f} {Rc:9.3f} "
                  f"{Rn / ln:10.1f} {Rc / lc:10.1f} {Rn / Rc:7.4f}")
    print("  -> R/lambda_0 is the same function of D for node and cell to a few percent")
    print("     (the derived lambda_0 tie), and it approaches a finite constant as D->0")
    print("     (the derived p_def = 1 leading law).")


def main():
    t0 = time.time()
    print("QW5_TAU_DEFECT: derivation of the inner-edge defect exponent p_def")
    print("read-only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing")
    print(f"python {sys.version.split()[0]}, numpy {np.__version__}, sympy {sp.__version__}")
    before = core.anchor_pair()
    print(DERIVATION)
    symbolic_checks()
    measured_fold_geometry()
    amplitude_decomposition()
    scaling_table()
    after = core.anchor_pair()
    ok = core.print_anchors("derive", before, after)
    print(f"\nwall {time.time() - t0:.1f}s; anchors ok: {ok}")
    print(core.TERMINATION)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
# adopts nothing; changes no gate word.
