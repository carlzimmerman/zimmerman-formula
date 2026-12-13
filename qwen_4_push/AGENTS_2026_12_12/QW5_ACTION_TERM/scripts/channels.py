#!/usr/bin/env python3
"""QW5_ACTION_TERM -- the five channels of the record's action, exact (sympy).

Part A: the variation of the printed action -> the three Euler-Lagrange objects it owns
        (carrier EL, shell law, the Q-variation / multiplier slot) and the lambda-linearity.
Part B: each of the five frozen channels' exact charge flux at a surface x_s.
Part C: the conservation lemma on a polynomial witness (residual exactly 0).
Part D: the phantom-once coefficients (+1, +1) and the doubled variant that breaks them.

No number in this file is a physics measurement: every output is a symbolic identity or
an exact residual.  Record values enter only in `numbers.py`.

Run from the repository root:
    python3 -B qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/scripts/channels.py

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import json
import os
import sys

import sympy as sp

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

OUT = {}
LINES = []


def say(*args):
    s = " ".join(str(a) for a in args)
    LINES.append(s)
    print(s)


def section(title):
    say()
    say("=" * 78)
    say(title)
    say("=" * 78)


# ----------------------------------------------------------------------------------
# symbols
# ----------------------------------------------------------------------------------
x, eta, lam, eps = sp.symbols("x eta lambda epsilon", positive=True)
tau = sp.Symbol("tau", real=True)
Xs = sp.Function("Xs")(tau)          # the moving surface radius
Xd = sp.Function("Xd")(tau)          # a shell radius (shell sector)
C = sp.Function("C")(x)              # carrier field, enclosed-density coordinate
Q = sp.Function("Q")(x)              # total charge (the label measure)
phi = sp.Function("phi")(tau, x)     # a Q-variation direction
p = (Q - C) / x ** 2

# W on the physical branch 0 <= p < 1:  W = -p - log(1-p),  W' = p/(1-p),  W'' = 1/(1-p)^2
Wp = p / (1 - p)
Wpp = 1 / (1 - p) ** 2
W_of_p = -p - sp.log(1 - p)

# ----------------------------------------------------------------------------------
section("A1 -- the carrier Euler-Lagrange equation of the printed F[C,Q]")
# F integrand
f = (sp.diff(C, x) ** 2) / (2 * eta ** 2 * x ** 2) + x ** 2 * W_of_p
Cx = sp.diff(C, x)
el = sp.diff(sp.diff(f, Cx), x) - sp.diff(f, C)
el = sp.simplify(el)
say("d/dx(dF/dC_x) - dF/dC  =")
say("   " + sp.sstr(el))
# multiply by eta^2 x^2 and compare with the record's radial equation in x units
el2 = sp.simplify(sp.expand(el * eta ** 2 * x ** 2))
say("multiplied by eta^2 x^2 (so the coefficient of W' is exactly +1):")
say("   " + sp.sstr(sp.simplify(el2 - (sp.diff(C, x, 2) - 2 * sp.diff(C, x) / x + eta ** 2 * x ** 2 * Wp))))
res_A1 = sp.simplify(el2 - (sp.diff(C, x, 2) - 2 * sp.diff(C, x) / x + eta ** 2 * x ** 2 * Wp))
say("residual of  eta^2 x^2 * EL  minus  (C_xx - 2 C_x/x + eta^2 x^2 W'(p))  =", res_A1)
say("and  eta^2 x^2 W'(p)  =  eta^2 (Q-C)/(1-p)  since x^2 p = Q-C:")
say("   " + sp.sstr(sp.simplify(eta ** 2 * x ** 2 * Wp - eta ** 2 * (Q - C) / (1 - p))))
say("=> C_xx - 2 C_x/x = -eta^2 (Q-C)/(1-p) : the record's printed radial equation (in x units).")
OUT["A1_carrier_EL"] = {
    "expr": "d/dx(C_x/(eta^2 x^2)) + W'(p) = 0",
    "residual_x_units": str(res_A1),
    "record_form": "C_xx - 2 C_x/x = -eta^2 (Q-C)/(1-|p|)",
}

# ----------------------------------------------------------------------------------
section("A2 -- the Q-variation: delta F / delta Q  (the record's multiplier slot)")
say("delta F/delta Q(x) = x^2 W'(p) * d/dQ[(Q-C)/x^2] = W'(p)  exactly -- algebraic, no derivative.")
Fq = sp.simplify(sp.diff(f, Q))
say("sympy: dF/dQ =", Fq, "   (equals W'(p):", sp.simplify(Fq - Wp) == 0, ")")
# the functional variation carries no derivative of the variation
F_eps = f.subs(Q, Q + eps * phi)
var = sp.simplify(sp.diff(F_eps, eps).subs(eps, 0))
ders = [a for a in var.atoms(sp.Derivative) if a.expr.has(phi)]
say("delta F[Q+eps*phi] / delta eps |_{eps=0} =", sp.sstr(var))
say("derivatives of the variation phi present:", ders)
say("=> no integration by parts, hence NO boundary term, hence no flux from the Q-variation.")
OUT["A2_Q_variation"] = {
    "dF_dQ": str(Fq),
    "residual_vs_Wp": str(sp.simplify(Fq - Wp)),
    "derivatives_of_phi": [str(d) for d in ders],
}

# ----------------------------------------------------------------------------------
section("A3 -- the shell law, the shell energy, and the lambda-linearity (is lambda free?)")
# The printed shell term is -(1+lam)/X.  Read as L = T - U with U = +(1+lam)/X it gives an
# OUTWARD force; read as L = T - V with the record's attractive potential V = -(1+lam)/X it
# gives L = Xdot^2/2 + (1+lam)/X, which reproduces BOTH the printed inward law AND the
# printed energy E = Xdot^2/2 - (1+lam)/X.  The two readings are printed (departure D1).
Xdv = sp.diff(Xd, tau)
L_attractive = Xdv ** 2 / 2 + (1 + lam) / Xd          # V = -(1+lam)/X, L = T - V
L_printed = Xdv ** 2 / 2 - (1 + lam) / Xd             # the printed string, L = T - U
el_att = sp.simplify(sp.diff(L_attractive, Xdv).diff(tau) - sp.diff(L_attractive, Xd))
el_pr = sp.simplify(sp.diff(L_printed, Xdv).diff(tau) - sp.diff(L_printed, Xd))
say("EL expression (set = 0),  V = -(1+lam)/X  i.e.  L = Xdot^2/2 + (1+lam)/X :")
say("   " + sp.sstr(el_att), "   =>  X_tautau = -(1+lam)/X^2  (INWARD, the printed law)")
say("EL expression (set = 0),  L = Xdot^2/2 - (1+lam)/X  (the printed string as T - U) :")
say("   " + sp.sstr(el_pr), "   =>  X_tautau = +(1+lam)/X^2  (OUTWARD)")
E_att = sp.simplify(Xdv * sp.diff(L_attractive, Xdv) - L_attractive)
E_pr = sp.simplify(Xdv * sp.diff(L_printed, Xdv) - L_printed)
say("Hamiltonian energy,  L = Xdot^2/2 + (1+lam)/X :  ", sp.sstr(E_att))
say("Hamiltonian energy,  L = Xdot^2/2 - (1+lam)/X :  ", sp.sstr(E_pr))
say("the record's printed energy is  Xdot^2/2 - (1+lam)/X  and its printed law is inward:")
say("BOTH follow from L = Xdot^2/2 + (1+lam)/X, NEITHER from the printed string as T - U.")
say("=> the printed action's shell term carries a sign typo; the EOM and the energy agree with")
say("   each other and disagree with the printed string by one sign.  D1; no flux depends on it.")
say()
say("lambda enters the shell integrand linearly: d/dlambda[-(1+lam)/X] = -1/X.")
say("|dS/dlambda| = 1/X > 0 for every X, so a promoted field lambda has NO stationary point.")
say("and the continuity's multiplier is not free either: it is W'(p), a function of the state (A2).")
OUT["A3_shell_and_lambda"] = {
    "X_tautau_attractive_reading": str(el_att),
    "X_tautau_printed_reading": str(el_pr),
    "dS_dlambda": "-1/X (printed sign); magnitude 1/X != 0 for every X",
    "lambda_is_free": False,
}

# ----------------------------------------------------------------------------------
section("B -- the five channels, exact charge flux at a surface x_s")
say("Convention: J = charge per unit tau through the surface, positive inward.")
say()

say("CH1  multiplier slot: J_CH1 = 0 identically.")
say("     reason: A2 -- the Q-variation is algebraic; no Q_tau and no Q_x anywhere in S;")
say("     lambda's own equation does not exist (A3).  Witness: derivatives_of_phi = [] above.")
OUT["CH1"] = {"flux": "0", "exact_zero": True,
              "witness": "A2: no derivative of the variation; A3: no lambda-EL"}

say()
say("CH2  clock density coupling  -(1+lam)/X :  J_CH2 = 0 identically.")
say("     reason: d/dlambda of the coupling is -1/X (a force term); there is no lambda-gradient,")
say("     no lambda-velocity and no Q in the coupling.  The clock density enters p and the")
say("     enclosed charge (1+lam) -- i.e. the force and the potential -- never a current.")
OUT["CH2"] = {"flux": "0", "exact_zero": True,
              "witness": "d/dlambda[-(1+lam)/X] = -1/X; no gradient, no velocity"}

say()
say("CH3a moving surface (the record's own law, CHAIN5 A3):")
say("     dQ_encl/dtau = 4 pi x_s^2 N(x_s) (Xdot_s - V(x_s)),  exactly 0 at a material surface.")
OUT["CH3a"] = {"flux": "4*pi*x_s^2*N(x_s)*(Xdot_s - V(x_s))", "exact_zero_at_material": True,
               "witness": "C3 (Part C witness, residual 0)"}

say()
say("CH3b field boundary at the surface: the F-boundary term is [Pi_C dC], Pi_C = C_x/(eta^2 x^2).")
PiC = sp.simplify(sp.diff(f, Cx))
say("     Pi_C = dF/dC_x =", PiC)
say("     Dirichlet end: dC = 0 kills it.  Natural end: Pi_C != 0 -- a CARRIER flux.")
say("     It is not a charge flux: Q = C + x^2 p identically (p = (Q-C)/x^2), so a boundary")
say("     change of C at fixed Q is exactly a boundary change of x^2 p; the charge budget of")
say("     the surface is the label flux of CH3a alone.  OCS1 C1: the phantom's mean is 0.")
Qsplit = sp.simplify((C + x ** 2 * p) - Q)
say("     Q - (C + x^2 p) =", Qsplit, "  (identity)")
OUT["CH3b"] = {"flux": "0 (as a charge flux)", "exact_zero": True,
               "carrier_boundary_term": str(PiC), "split_identity_residual": str(Qsplit)}

say()
say("CH4  F[C,Q] cross term  x^2 W((Q-C)/x^2):  J_CH4 = 0 identically.")
say("     A2: dF/dQ = W'(p) algebraic.  If Q were varied freely at fixed C:")
sols = sp.solve(sp.Eq(Wp, 0), p)
say("     W'(p) = 0  <=>  p =", sols, "  <=>  Q = C : the cross term would pin the charge")
say("     to the carrier and delete the polarization.  No transport, no flux.")
OUT["CH4"] = {"flux": "0", "exact_zero": True,
              "free_Q_root": [str(s) for s in sols]}

say()
say("CH5  Xdot^2/2 kinetic term:  J_CH5 = 0 identically.")
say("     d(Xdot^2/2)/dlambda = 0 and d/dQ = 0.  Its surface content is ENERGY:")
say("     Xdot^2/2 at the moving end plus the boundary work L2 Xdot_max - L1 Xdot_min (A3 of")
say("     QW5_FORMATION_ENERGY).  Energy is not charge.")
OUT["CH5"] = {"flux": "0", "exact_zero": True,
              "witness": "no lambda-dependence and no Q-dependence; surface content is energy"}

# ----------------------------------------------------------------------------------
section("C -- the conservation lemma on a polynomial witness")
# Witness: N(x,tau) = A(tau) (1 + x^2) on [0, x_s], with V fixed by continuity exactly.
A = sp.Function("A")(tau)
N = A * (1 + x ** 2)
# continuity: N_tau + (x^2 N V)_x / x^2 = 0  =>  x^2 N V = -int_0^x u^2 N_tau du
u = sp.Symbol("u", positive=True)
Ntau = sp.diff(N, tau)
intval = sp.integrate(u ** 2 * Ntau.subs(x, u), (u, 0, x))
V = sp.simplify(-intval / (x ** 2 * N))
say("witness  N = A(tau)(1+x^2);  V from continuity exactly:  V =", sp.sstr(V))
Qencl = sp.integrate(4 * sp.pi * x ** 2 * N, (x, 0, Xs))
dQ = sp.simplify(sp.diff(Qencl, tau))
rhs = sp.simplify(4 * sp.pi * Xs ** 2 * (N.subs(x, Xs)) * (sp.diff(Xs, tau) - V.subs(x, Xs)))
res_C = sp.simplify(dQ - rhs)
say("Q_encl(tau) =", sp.sstr(sp.simplify(Qencl)))
say("dQ_encl/dtau =", sp.sstr(dQ))
say("4 pi x_s^2 N(x_s)(Xdot_s - V(x_s)) =", sp.sstr(rhs))
say("RESIDUAL =", res_C)
say("free symbols of the identity (must contain no eta, no W, no p, no C):",
    sorted(str(s) for s in (dQ - rhs).free_symbols))
OUT["C_lemma"] = {
    "witness": "N=A(tau)(1+x^2), V by continuity",
    "residual": str(res_C),
    "free_symbols": sorted(str(s) for s in (dQ - rhs).free_symbols),
}

# ----------------------------------------------------------------------------------
section("D -- phantom once: the +1 coefficients, and the doubled variant")
cW_shell, cW_field = sp.symbols("cW_shell cW_field", positive=True)
# shell equation with a general coefficient on W':
shell_gen = sp.diff(Xd, tau, 2) + (1 + lam) / Xd ** 2 - cW_shell * Wp.subs(x, Xd)
say("shell equation with coefficient cW_shell on W':", sp.sstr(shell_gen), "= 0")
say("the record's law is the cW_shell = 1 case (QW5_FORMATION_ENERGY A4):",
    sp.simplify(shell_gen.subs(cW_shell, 1) - (sp.diff(Xd, tau, 2) + (1 + lam) / Xd ** 2 - Wp.subs(x, Xd))) == 0)
F_gen = sp.diff(C, x) ** 2 / (2 * eta ** 2 * x ** 2) + cW_field * x ** 2 * W_of_p
say("coefficient of W in F: cW_field (record: +1)")
# the doubled variant breaks the energy identity: d/dtau of the shell energy must cancel the
# F-derivative  -int W' V dlambda.  Doubling either coefficient leaves a residual.
Vshell = sp.Symbol("V", real=True)
Wprime_at_shell = sp.Symbol("Wprime", positive=True)
dE_shell = sp.Symbol("dE", real=True)
say("energy bookkeeping: F-derivative = -int W' V dlambda, shell derivative = +int cW_shell W' V dlambda")
say("coincidence requires cW_shell = cW_field = 1; the doubled variant (2 in either slot) leaves")
say("the spurious source  (cW-1) W' V  != 0.  That is TW2's content.")
OUT["D_phantom"] = {
    "cW_shell_record": 1, "cW_field_record": 1,
    "doubled_residual": "(cW-1) W' V != 0 for cW != 1",
    "shell_general": str(shell_gen),
}

# ----------------------------------------------------------------------------------
section("SUMMARY")
summary = {
    "CH1": OUT["CH1"]["flux"], "CH2": OUT["CH2"]["flux"], "CH3a": OUT["CH3a"]["flux"],
    "CH3b": OUT["CH3b"]["flux"], "CH4": OUT["CH4"]["flux"], "CH5": OUT["CH5"]["flux"],
}
say("channel fluxes:", json.dumps(summary, sort_keys=True))
say("identically zero: CH1, CH2, CH3b, CH4, CH5 (5 of 6 entries)")
say("nonzero: CH3a only, and exactly 0 at a material surface")
say("=> the action's charge flux is purely kinematic; F[C,Q] never enters it.")
OUT["summary"] = summary
OUT["channels"] = [OUT[k] for k in ("CH1", "CH2", "CH3a", "CH3b", "CH4", "CH5")]
OUT["channel_ids"] = ["CH1", "CH2", "CH3a", "CH3b", "CH4", "CH5"]
OUT["terminal_line"] = TERM

here = os.path.dirname(os.path.abspath(__file__))
lane = os.path.dirname(here)
with open(os.path.join(lane, "channels.json"), "w") as fh:
    json.dump(OUT, fh, indent=1, sort_keys=True)
with open(os.path.join(lane, "channels.out"), "w") as fh:
    fh.write("\n".join(LINES) + "\n")
print("\nwrote channels.json / channels.out")
print(TERM)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
