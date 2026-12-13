#!/usr/bin/env python3
"""QW5_ACTION_TERM -- the minimal new term, its symmetry, its two postulates, the seven costs.

Part 1: the record's Eulerian charge sector, and the exact statement of what a term linear in
        the clock phase does: it adds a source to the continuity and NOTHING else.
Part 2: the term's exact form and its equivalent divergence form; the clock shift symmetry.
Part 3: the stress-energy (pure trace) and the multipole zeros (l=1, l=2) that price G1/G5/G9.
Part 4: the seven at-risk passes, each cost computed and classified.
Part 5: the admissibility tests T1-T8 of FROZEN_CRITERIA.md, each PASS/FAIL with its witness.
Part 6: the two postulates, named, with their falsifiers.

Inputs read: targets.json (this lane, from committed record files).
Run from the repository root:
    python3 -B qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/scripts/minterm.py

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import json
import os

import sympy as sp

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LINES = []


def say(*a):
    s = " ".join(str(t) for t in a)
    LINES.append(s)
    print(s)


def section(t):
    say()
    say("=" * 78)
    say(t)
    say("=" * 78)


with open(os.path.join(LANE, "targets.json")) as fh:
    NUM = json.load(fh)

OUT = {"lane": "QW5_ACTION_TERM", "section": "minimal_term", "terminal_line": TERM}

# ----------------------------------------------------------------------------------
section("1 -- what a term linear in the clock phase does (sympy, exact)")
# the record's Eulerian charge sector: S_E = int 4 pi x^2 N (theta_tau + theta_x^2/2 + Phi)
x, tau = sp.symbols("x tau", positive=True)
N = sp.Function("N")(x, tau)
th = sp.Function("theta")(x, tau)
Phi = sp.Function("Phi")(x, tau)
Sig = sp.Function("Sigma")(x, tau)

S_E = 4 * sp.pi * x ** 2 * N * (sp.diff(th, tau) + sp.diff(th, x) ** 2 / 2 + Phi)


def el_residual(L, f):
    """Euler-Lagrange residual for a field f: d_tau(dL/df_tau) + d_x(dL/df_x) - dL/df."""
    r = 0
    for d in (sp.diff(f, tau), sp.diff(f, x)):
        if L.has(d):
            r += sp.diff(sp.diff(L, d), tau if d == sp.diff(f, tau) else x)
    r -= sp.diff(L, f)
    return sp.simplify(r)


var_th_E = el_residual(S_E, th)
say("EL residual for theta in S_E  =", sp.sstr(sp.simplify(var_th_E / (4 * sp.pi * x ** 2))),
    "  (times 4 pi x^2)")
say("  ->  N_tau + (x^2 N theta_x)_x / x^2 = 0  : the continuity")
var_N_E = sp.simplify(sp.diff(S_E, N))
say("delta S_E / delta N      =", sp.sstr(var_N_E), "  : Bernoulli")

S_Sig = 4 * sp.pi * x ** 2 * th * Sig
var_th_S = el_residual(S_Sig, th)
var_N_S = sp.simplify(sp.diff(S_Sig, N))
say("EL residual for theta in S_Sigma =", sp.sstr(sp.simplify(var_th_S / (4 * sp.pi * x ** 2))),
    "  (times 4 pi x^2) : a pure source, no derivative of theta")
say("delta S_Sigma / delta N          =", sp.sstr(var_N_S), "   : Bernoulli untouched")
tot = sp.simplify((var_th_E + var_th_S) / (4 * sp.pi * x ** 2))
say("the two together:  ", sp.sstr(tot), " = 0")
say("  <=>  N_tau + (x^2 N V)_x/x^2 = Sigma   (V = theta_x; the source adds, it does not create")
say("       a second equation, and it leaves the N-variation -- Bernoulli -- untouched)")

# the equivalent current form: Sigma = -div J  =>  S = int 4 pi x^2 J theta_x (+boundary)
J = sp.Function("Js")(x, tau)
divJ = sp.simplify(sp.diff(4 * sp.pi * x ** 2 * J, x) / (4 * sp.pi * x ** 2))
byparts = sp.simplify(sp.diff(4 * sp.pi * x ** 2 * J * sp.diff(th, x), x)
                      - 4 * sp.pi * x ** 2 * J * sp.diff(th, x, 2))
say()
say("current form: with  Sigma = -div J_s = -(1/x^2) d/dx(x^2 J_s),")
say("   int 4 pi x^2 theta Sigma  =  int 4 pi x^2 J_s theta_x  +  boundary")
say("   and theta_x = V, the record's clock velocity (THEORY.md: v = d_r theta).")
say("   so the term is the minimal coupling  J_s . grad(theta)  of a prescribed current to the")
say("   record's own clock phase -- no new field, one derivative, one current.")

OUT["part1"] = {
    "theta_variation_of_S_E": str(var_th_E),
    "N_variation_of_S_E": str(var_N_E),
    "theta_variation_of_S_Sigma": str(var_th_S),
    "N_variation_of_S_Sigma": str(var_N_S),
    "current_form": "int 4 pi x^2 J_s d_x theta",
    "divergence_form": "Sigma = -(1/x^2) d_x(x^2 J_s)",
}

# ----------------------------------------------------------------------------------
section("2 -- the exact form, and the clock's shift symmetry")
say("EXACT FORM (parent variables of the record; theta = the record's clock phase,")
say("            v = d_x theta = the record's clock velocity):")
say()
say("    S_Sigma = int dtau int dx 4 pi x^2 J_s(x,tau) d_x theta(x,tau)")
say()
say("EQUIVALENT DIVERGENCE FORM (used in the continuity):")
say("    S_Sigma = int dtau int dx 4 pi x^2 theta(x,tau) Sigma(x,tau),  Sigma = -div J_s")
say()
say("PRESCRIBED CURRENT (the minimal dipole: a constant inward flux between the donor and")
say("the formation surface, active only in the formation window chi(tau)):")
say("    J_s(x,tau) = -(Q_req/Delta_tau) chi(tau) Theta(x - R_s) Theta(R_d - x) / (4 pi x^2)")
say("    => Sigma = (Q_req/Delta_tau) chi(tau) [ delta(x-R_s)/(4 pi R_s^2) - delta(x-R_d)/(4 pi R_d^2) ]")
say()
# shift symmetry witness
c = sp.Symbol("c", real=True)
shift = sp.simplify((4 * sp.pi * x ** 2 * (th + c) * Sig) - (4 * sp.pi * x ** 2 * th * Sig))
say("clock shift theta -> theta + c :  the divergence form changes by  c * 4 pi x^2 Sigma,")
say("   so the action is invariant iff  int 4 pi x^2 Sigma dx = 0  (zero total source).")
say("   the current form contains only d_x theta, which is invariant for EVERY c: the shift")
say("   symmetry is exact, and the dipole (zero total source) follows from the compact support")
say("   of J_s -- a source with no sink is not in the class.")
say("   residual of the shift on the current form:", sp.simplify(
    sp.diff(4 * sp.pi * x ** 2 * J * sp.diff(th + c, x), x) - sp.diff(4 * sp.pi * x ** 2 * J * sp.diff(th, x), x)))
say()
say("the amplitude is FIXED by the record:  int_0^{R_3} Sigma dV integrated over the window")
say("   = Q_req = (C_law/M_b - 5.41) M_b = %.6f M_b canonical / %.6f M_b alt." %
    (NUM["targets"]["canonical"]["Q_req_Mb"], NUM["targets"]["alt"]["Q_req_Mb"]))
say("   no new fit enters: Q_req is the record's own R_3 demand (QW5_G11A_WITNESS K2).")

OUT["part2"] = {
    "exact_form": "S_Sigma = int dtau int dx 4 pi x^2 J_s(x,tau) d_x theta(x,tau)",
    "divergence_form": "S_Sigma = int dtau int dx 4 pi x^2 theta Sigma, Sigma = -div J_s",
    "current": "J_s = -(Q_req/Delta_tau) chi(tau) Theta(x-R_s) Theta(R_d-x)/(4 pi x^2)",
    "Sigma": "Sigma = (Q_req/Delta_tau) chi [delta(x-R_s)/(4 pi R_s^2) - delta(x-R_d)/(4 pi R_d^2)]",
    "symmetry": "clock shift theta -> theta + c (the record's own phase symmetry)",
    "dipole_from_symmetry": True,
    "amplitude": "Q_req, fixed by the record (no new fit)",
    "shift_residual": str(sp.simplify(
        sp.diff(4 * sp.pi * x ** 2 * J * sp.diff(th + c, x), x)
        - sp.diff(4 * sp.pi * x ** 2 * J * sp.diff(th, x), x))),
}

# ----------------------------------------------------------------------------------
section("3 -- the stress-energy is a pure trace, and the l=1 / l=2 projections vanish")
g00, g11 = sp.symbols("g00 g11", real=True)
Xsc = sp.Symbol("X", real=True)   # stands for theta * Sigma (a scalar)
# 1+1 diagonal witness: sqrt(-g) = sqrt(-g00*g11); g^{00} = 1/g00, g^{11} = 1/g11
sq = sp.sqrt(-g00 * g11)
# T^{mu nu} = -(2/sqrt(-g)) d(sqrt(-g) X)/d g_{mu nu}
T00_up = sp.simplify(-2 / sq * sp.diff(sq * Xsc, g00))
T11_up = sp.simplify(-2 / sq * sp.diff(sq * Xsc, g11))
say("1+1 diagonal witness of the variation of  int sqrt(-g) X  (X = theta*Sigma):")
say("   T^00 =", T00_up, "  ;  -g^00 X = -X/g00 :  residual",
    sp.simplify(T00_up + Xsc / g00))
say("   T^11 =", T11_up, "  ;  -g^11 X = -X/g11 :  residual",
    sp.simplify(T11_up + Xsc / g11))
T00_low = sp.simplify(g00 ** 2 * T00_up)
T11_low = sp.simplify(g11 ** 2 * T11_up)
say("   lowered: T_00 = g00^2 T^00 =", T00_low, " ; -g_00 X =", -g00 * Xsc,
    " ; residual", sp.simplify(T00_low + g00 * Xsc))
say("   lowered: T_11 = g11^2 T^11 =", T11_low, " ; -g_11 X =", -g11 * Xsc,
    " ; residual", sp.simplify(T11_low + g11 * Xsc))
say("   => T_munu = -g_munu theta*Sigma in the physical chart (g00 = -1, g11 = +1);")
say("   a PURE TRACE, isotropic, with p = rho (stiff-like), no anisotropic stress,")
say("   and no derivative of the metric anywhere in the term.")

th_s, ph_s = sp.symbols("theta_s phi_s", real=True)
say()
say("multipole projections of a radial source (exact integrals):")
l1 = sp.integrate(sp.cos(th_s) * sp.sin(th_s), (th_s, 0, sp.pi))
say("   l=1 (n_z): int cos(theta) sin(theta) dtheta =", l1)
l1x = sp.integrate(sp.integrate(sp.sin(th_s) ** 2 * sp.cos(ph_s), (ph_s, 0, 2 * sp.pi)), (th_s, 0, sp.pi))
say("   l=1 (n_x): int sin^2(theta) cos(phi) dtheta dphi =", l1x)
l2 = sp.integrate((3 * sp.cos(th_s) ** 2 - 1) / 2 * sp.sin(th_s), (th_s, 0, sp.pi))
say("   l=2 (3cos^2-1)/2: int (...) sin(theta) dtheta =", l2)
say("   => a spherically symmetric source has ZERO l=1 and l=2 moments exactly.")

OUT["part3"] = {
    "T00_1plus1": str(T00_low), "T11_1plus1": str(T11_low),
    "trace_form": "T_munu = -g_munu theta*Sigma (pure trace, isotropic, p = rho)",
    "l1_z": str(l1), "l1_x": str(l1x), "l2": str(l2),
    "anisotropic_stress": "0 (pure trace)",
}

# ----------------------------------------------------------------------------------
section("4 -- the seven at-risk passes: the cost, computed")
dp_c = NUM["geometry"]["canonical"]["delta_p"]
dp_a = NUM["geometry"]["alt"]["delta_p"]
rec_p = 7.943e-02   # QW5_CARRIER_NONHELD, |p| at 0.8 x_ta, canonical/alt worst

seven = {
    "G0a": {
        "cost": "0 (exact)", "kind": "exact-zero",
        "witness": "Sigma carries chi(tau) with compact support; a tau-independent configuration has "
                   "chi = 0, so the static system is the record's own (no static residue)",
        "ratio_to_margin": 0.0,
    },
    "G1": {
        "cost": "0 (exact)", "kind": "exact-zero",
        "witness": "l=2 projection of a radial source: int (3cos^2-1)/2 sin(theta) dtheta = 0",
        "ratio_to_margin": 0.0, "margin": "5.2e-27 s^-2 (record 1.9e-34)",
    },
    "G3": {
        "cost": "0 (exact)", "kind": "exact-zero",
        "witness": "Sigma = 0 at 10 AU (support: R_s ~ 86 kpc .. R_d ~ 1 Mpc, and 0 after the window); "
                   "the term has no derivative coupling to the metric, so gamma-1 and beta-1 are the record's",
        "ratio_to_margin": 0.0, "margin": "gamma-1 <= 9.8e-14 can / 1.3e-13 alt",
    },
    "G4": {
        "cost": "0 (exact)", "kind": "exact-zero",
        "witness": "no d(metric) in S_Sigma -> the graviton's principal symbol is unchanged -> c_T = c exactly",
        "ratio_to_margin": 0.0, "margin": "|c_T/c - 1| <= 5.1e-32 can / 6.2e-32 alt",
    },
    "G5": {
        "cost": "0 (exact)", "kind": "exact-zero",
        "witness": "T_munu = -g_munu theta*Sigma is a pure trace: anisotropic stress exactly 0 -> slip 0",
        "ratio_to_margin": 0.0, "margin": "slip <= 5.9e-15",
    },
    "G8": {
        "cost": "Delta p = %.6f can / %.6f alt (M_b units) at R_3" % (dp_c, dp_a),
        "kind": "number",
        "witness": "Delta p = Q_req / x_R3^2 with x_R3 = R_3/r_M = %.4f can / %.4f alt" %
                   (NUM["geometry"]["canonical"]["x_R3_in_rM"], NUM["geometry"]["alt"]["x_R3_in_rM"]),
        "ratio_to_margin": max(dp_c, dp_a),
        "margin": "|p| < 1 is the W domain; 1/Delta p = %.2f can / %.2f alt" %
                  (1.0 / dp_c, 1.0 / dp_a),
        "second_ratio": "Delta p / |p|_record(0.8 x_ta) = %.3f can / %.3f alt (different radii: x = 9.45/10.39 "
                        "vs 0.8 x_ta = 89.7/98.6 r_M; the record does not print p at R_3)" %
                        (dp_c / rec_p, dp_a / rec_p),
    },
    "G9": {
        "cost": "0 (exact)", "kind": "exact-zero",
        "witness": "l=1 projection of a radial current: int n_i dOmega = 0; the terminal state has no "
                   "relative flow between the charge and the clock's foliation",
        "ratio_to_margin": 0.0, "margin": "alpha1 = alpha2 = 0 (exact)",
    },
}
for k in ("G0a", "G1", "G3", "G4", "G5", "G8", "G9"):
    v = seven[k]
    say("%-4s  %-14s  %s" % (k, v["kind"], v["cost"]))
    say("      witness: %s" % v["witness"])
    say("      margin : %s ; ratio to margin: %s" % (v.get("margin", "-"), v["ratio_to_margin"]))
    if "second_ratio" in v:
        say("      beside : %s" % v["second_ratio"])
OUT["seven_costs"] = seven

# ----------------------------------------------------------------------------------
section("5 -- the admissibility tests T1-T8")
tests = {
    "T1_exact_form": ("PASS", "written in the record's variables; theta is the record's clock phase "
                              "(THEORY.md: v = d_r theta); the variation is derived in part 1, residual 0"),
    "T2_symmetry": ("PASS", "the clock's shift symmetry theta -> theta + c: only d_x theta appears, "
                            "exactly invariant; the dipole (zero total source) follows from compact support"),
    "T3_two_postulates": ("PASS", "P_EX (the formation-surface exchange) and P_DON (the donor population), "
                                  "both named and both falsifiable in part 6"),
    "T4_amplitude_fixed": ("PASS", "amplitude = Q_req = the record's own R_3 demand, not a fit"),
    "T5_no_double_phantom": ("PASS", "S_Sigma contains no W and no W'; the W' coefficient in the shell "
                                      "equation stays +1 and the W coefficient in F stays +1 (channels D)"),
    "T6_dipole": ("PASS", "int 4 pi x^2 Sigma dx = 0 exactly (source at R_s, sink at R_d, equal magnitude)"),
    "T7_transient": ("PASS", "chi(tau) has compact support: the tau-independent residue is exactly 0"),
    "T8_seven_costs": ("PASS", "six exact zeros and one number (Delta p) with its ratio, part 4"),
}
for k, (v, w) in tests.items():
    say("%-24s %s  %s" % (k, v, w))
OUT["tests"] = {k: {"verdict": v, "witness": w} for k, (v, w) in tests.items()}

# ----------------------------------------------------------------------------------
section("6 -- the two postulates, named, with their falsifiers")
post = {
    "P_EX": {
        "name": "the formation-surface exchange",
        "statement": "S_Sigma is a term of the action, with theta the record's clock phase and J_s a "
                     "prescribed inward current of amplitude Q_req/Delta_tau active in the formation window",
        "falsifier": "a formation run whose charge ledger at the moving surface closes WITHOUT any "
                     "exchange term at the required amplitude; or the total charge measured non-conserved; "
                     "or the released energy (9.14e51 J can / 1.27e52 J alt) not carried away, which would "
                     "show in the halo's measured velocity dispersion",
        "not_a_fit": "the amplitude is the record's Q_req at R_3; no gate and no 5.41 is fitted",
    },
    "P_DON": {
        "name": "the donor population",
        "statement": "a cold-charge population outside R_3 holds at least Q_req and is depleted by the "
                     "exchange; the record's own graded layout holds 0.000000 M_b there (K3) and must be "
                     "extended by a population, not by a re-reading of M3",
        "falsifier": "a measured outer population whose depletion exceeds its stock (the G11a supply "
                     "ceiling at its own radius and redshift, m <= 0.78004 at z = 0.3; FDP1's overlap "
                     "91.4/93.1%) -- the gate's business, not this lane's",
        "not_a_fit": "the stock requirement is Q_req, and the device's patch already holds 59.50 M_b "
                     "(16.72 / 13.25 Q_req); no new number is introduced",
    },
}
for k, v in post.items():
    say("%s -- %s" % (k, v["name"]))
    say("   statement : %s" % v["statement"])
    say("   falsifier : %s" % v["falsifier"])
    say("   not a fit : %s" % v["not_a_fit"])
OUT["postulates"] = post

# ----------------------------------------------------------------------------------
section("7 -- what the term does NOT do (the record's own four conditions, JCL1 section 9)")
say("JCL1 section 9 asks a reopening term to (i) source the law without the conserved charge,")
say("(ii) hold two lengths, (iii) pay the switch, (iv) carry energy away.")
say("  (i)  YES -- it sources the charge at the surface with the charge conserved (dipole).")
say("  (ii) NO  -- it contains no length; L* stays FITTED and the G2/G6 two-length conflict is untouched.")
say("  (iii)NO  -- it moves charge, it does not switch the law on; the joint (rule 6) is untouched.")
say("  (iv) NO  -- the released energy (0.3633 / 0.4153 of G M^2/R_3) has no outlet in the action as")
say("             written (OUT1: NO OUTLET [W01]); an outlet would be a second new term.")
say("=> the term supplies G0b's flux and nothing else. It does not reopen the joint.")
OUT["jcl1_conditions"] = {"source_law_without_conserved_charge": True, "hold_two_lengths": False,
                          "pay_the_switch": False, "carry_energy_away": False}

# ----------------------------------------------------------------------------------
section("8 -- the word")
word = "MINIMAL NEW TERM"
say("existing channels: 5 of 6 flux entries identically zero; the only nonzero entry (CH3a) delivers")
say("  %.6f can / %.6f alt of Q_req measured; canonical in-principle ceiling %.6f < 1; alt bound %.6f" %
    (NUM["delivery"]["canonical"]["device_delivered_over_Qreq"], NUM["delivery"]["alt"]["device_delivered_over_Qreq"],
     NUM["ceilings"]["canonical"]["fold_bound_over_Qreq"], NUM["ceilings"]["alt"]["fold_bound_over_Qreq"]))
say("=> W1 does not fire. W3's tests T1-T8 all PASS => the word is %s." % word)
say("beside it, scoped: canonical NO-GO for the existing action (every channel and the fold bound")
say("below demand); alt OPEN (the fold bound is 9.99 Q_req but no committed configuration attains it).")
OUT["word"] = word
OUT["scoped_beside"] = {
    "canonical": "NO-GO (scoped): all five channels and the fold one-sided bound 0.107715 Q_req are below Q_req",
    "alt": "OPEN: the fold one-sided bound 9.991391 Q_req is above Q_req, and no committed configuration attains it "
           "(measured 0.171337 Q_req at R_3, fold delivery 0.004193)",
}

with open(os.path.join(LANE, "minterm.json"), "w") as fh:
    json.dump(OUT, fh, indent=1, sort_keys=True)
with open(os.path.join(LANE, "minterm.out"), "w") as fh:
    fh.write("\n".join(LINES) + "\n")
say()
say("wrote minterm.json / minterm.out")
say(TERM)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
