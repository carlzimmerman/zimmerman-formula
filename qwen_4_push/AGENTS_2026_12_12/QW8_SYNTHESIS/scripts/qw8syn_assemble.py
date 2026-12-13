#!/usr/bin/env python3
"""QW8_SYNTHESIS — assemble the eight links and the break register; compute the word.

Reads this lane's two check captures (qw8syn_chain_results.json, qw8syn_empirical_results.json),
attaches each link's statement / symbolic derivation / provenance (file + commit pin) / check
numbers / status, evaluates the ten frozen break candidates against the checks, and computes

    SYNTHESIZED (N breaks)   or   INCOMPLETE (missing link: Lk)

Run:  python3 -B scripts/qw8syn_assemble.py
 ->   qw8syn_assemble.out + QW8_SYNTHESIS_results.json
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))

CH = json.load(open(os.path.join(LANE, "qw8syn_chain_results.json")))
EM = json.load(open(os.path.join(LANE, "qw8syn_empirical_results.json")))
C = CH["checks"]
E = EM["checks"]

OUT = []


def say(s=""):
    OUT.append(s)
    print(s, flush=True)


def ok(cid):
    if cid in C:
        return bool(C[cid]["ok"])
    if cid in E:
        return bool(E[cid]["ok"])
    return False


LINKS = [
    dict(
        id="L1", name="the action and its Euler-Lagrange equation", status="DERIVED",
        statement=("The record's action S = int dtau { F[C,Q] + int_0^Lam dlam [Xdot^2/2 + (1+lam)/X] } with "
                   "F[C,Q] = int dx [C_x^2/(2 eta^2 x^2) + x^2 W(p)], W(p) = -|p| - log(1-|p|), p = (Q-C)/x^2, "
                   "has C-slot EL (C_x/(eta^2 x^2))_x = -W'(p), i.e. C_xx - 2C_x/x = -eta^2 (Q-C)/(1-|p|); "
                   "the Q-slot force is dL/dQ = +W'(p)."),
        derivation=("S1: W' and W'' exact on both |p| branches. S2: the EL of F[C,Q] at fixed Q equals the stated "
                    "form exactly, both branches. S3: dL/dQ = +W'(p) and a_c/a0 := W'(p) - (1+Q)/u^2 reproduces the "
                    "record's six-cell table."),
        checks=["S1", "S2", "S3"],
        provenance=[("astra_63_push/THEORY.md", "fbb4b0d5be"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/REPORT.md", "a889e7715b"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/REPORT.md", "84104fe09a"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/REPORT.md", "a9445dce7a")],
        breaks=["K1"]),
    dict(
        id="L2", name="the carrier field equation", status="DERIVED",
        statement=("At fixed Q the carrier solves (N5): C_ss/(eta^2 s^2) - 2C_s/(eta^2 s^3) = -W'(p); the exact "
                   "flux is F_s = -(1/s^2) int_0^s s'^2 W'(p) ds'; the carrier-first inverse u^2 p/(1-|p|) = B gives "
                   "p = B/(u^2+|B|) and makes the residual an identity; F[C,Q] is strictly convex in C (at most one "
                   "carrier). No local 3D divergence reduces to (N5)."),
        derivation=("S4: the inverse identity on both branches and the residual-zero theorem for arbitrary C. "
                    "S5: the second variation is int[k_u^2/(eta^2 u^2) + W'' k^2/u^2] with W'' >= 1. "
                    "S6: the volumetric lift is C_ss/(eta^2 s^2), the deficit to (N5) is -2C_s/(eta^2 s^3), and the "
                    "non-local flux satisfies (N5) identically."),
        checks=["S4", "S5", "S6"],
        provenance=[("qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY/REPORT.md", "29de2a82b8"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/REPORT.md", "07271facb6"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW7D_G16_SHAPE/REPORT.md", "d53cca508a")],
        breaks=["K2"]),
    dict(
        id="L3", name="the law (the rest state of the frozen S2 action)", status="DERIVED",
        statement=("The rest state K W_rem'(u) = u^2/(a0 - n u) gives u^2 + n gbar u = a0 gbar, i.e. "
                   "g^2 = gbar^2 + a0 gbar + (2-n) gbar u with g = gbar + u. At n = 1 this is the canonical Form B "
                   "law gbar = g^2/(g+a0); at n = 2 it is the quadratic a0-line g^2 - gbar^2 = a0 gbar, a distinct "
                   "theory (half tether capacity)."),
        derivation=("S7: the chain and both n-values exact, and the n=2 root does not satisfy the n=1 law. "
                    "S8: PAPER49's nu = 100.50125 and Sigma_max = 213.8/106.9 Msun/pc^2. "
                    "S9: three distinct laws at y=1 (1.618034 / 1.414214 / 0.618034) and the SPARC fit formula is "
                    "Form B. S9b: a2_IL(n) = (n^2-5n+5)/4, +1/4 at n=1, -1/4 at n=2."),
        checks=["S7", "S8", "S9", "S9b"],
        provenance=[("argon_push/AG4_law_from_action/README.md", "f111b2d8d6"),
                    ("argon_push/AG4_law_from_action/ag4_derive.out", "f111b2d8d6"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW8_LAMBDA_A0/REPORT.md", "233d8e5932"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW7_RAR_EVIDENCE/REPORT.md", "2824c23764")],
        breaks=["K4"]),
    dict(
        id="L4", name="a0: the scaling and the coefficient", status="POSTULATE",
        statement=("a0 = kappa c sqrt(G rho_Lambda). The SCALING is a dimensional theorem: the exponent nullspace of "
                   "{G, rho_Lambda, c, a0} is one-dimensional with generator (1/2, 1/2, 1, -1). The COEFFICIENT is "
                   "an inserted number: the record's own dS-Unruh balance g_eff = sqrt(a^2 + c^2H^2) - cH fixes "
                   "q = a0/(cH) = 2 exactly, hence kappa = q Z/2 = Z = 5.788810036, not 1/2."),
        derivation=("S10: the nullspace has dimension 1 and generator proportional to (1/2,1/2,1,-1). "
                    "S11: kappa = q Z/2 exact; the five-construction census has zero entries equal to 1/2 (closest "
                    "7.868%); q required by 1/2 is 1/Z = 0.172747074736. S12: the deep limit g^2/(2cH), q = 2, the "
                    "law identity g_obs^2 - g_bar^2 = a0 g_bar, and mu_du = nu_2, all exact."),
        checks=["S10", "S11", "S12"],
        provenance=[("qwen_4_push/AGENTS_2026_12_12/QW8_LAMBDA_A0/REPORT.md", "233d8e5932"),
                    ("deepseek_push/GF1_germ_flip/README.md", "f99dadac6a"),
                    ("deepseek_push/GF2_closure_half/README.md", "5b173a046b"),
                    ("qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md", "92388c6995")],
        breaks=["K3"]),
    dict(
        id="L5", name="the lensing / EFE saturated tensor", status="DERIVED",
        statement=("The saturated linear-response tensor of the record's kernel mu = x/(1+x): the linearized "
                   "operator is A_ij = mu_e (delta_ij + L0 ghat_i ghat_j) with L0 = dln(mu)/dln(x) = 1/(1+x_e); the "
                   "record's eigenvalues are B_par = nu_e and B_perp = nu_e/sqrt(1+L0); the composition is "
                   "R_avg = (5/9)R(39.23 deg) + (4/9)R(90 deg) and gamma_v = sqrt(1+R_avg)."),
        derivation=("S13a: L0 = 1/(1+x) and the operator identity, exact. S13b: the four tensor entries reproduce "
                    "(1.526316 / 1.316167 ; 1.636057 / 1.388298 vs 1.388296, printed precision), V3-validated from "
                    "the full nonlinear PDE at 0.46-0.80% (QW7D_EFE_BINARY V3). S13c FAILS: the report's composite "
                    "gamma_v 1.174696/1.209105 is not produced by the committed script and not reproduced by any "
                    "composition tried; see DEPARTURES D2."),
        checks=["S13a", "S13b", "S13c"],
        provenance=[("qwen_4_push/AGENTS_2026_12_12/QW7D_EFE_BINARY/REPORT.md", "1c6365a08e"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW7D_EFE_BINARY/qw7d_efe_binary.out", "1c6365a08e")],
        breaks=["K5"]),
    dict(
        id="L6", name="the empirical map", status="BROKEN",
        statement=("The five empirical arms: RAR/SPARC (law arm 0.05408747413646312 canonical / "
                   "0.05371797229149055 alt), SLACS (f_DM(<R_E) and the G10c Salpeter ceiling), clusters (G13a Z), "
                   "the MW (K_z(R0, 1.1 kpc)), and the footing bookkeeping (canonical 9.3603e-11 / alt 1.1312e-10, "
                   "never pooled)."),
        derivation=("S14a: the SPARC law arm reruns to 0.0540875198 / 0.0537179494 (diff +4.6e-8 / -2.3e-8) with "
                    "a0* = 1.0475e-10 and Smin = 0.053464 -- the record's own numbers. S14b: the SLACS identity "
                    "60.5% = 1-(1-0.310)/1.75 holds to 7.1e-4; the direct map 1.096%/1.142% is 55.2x/27.1x below the "
                    "datum; the Salpeter ceiling 30.214/30.559% is 0.79/0.44 points below 31.0%. S14c: G13a Z "
                    "2.204x the line; MW K_z 9.25/10.81 errors (fluid), 1.04/1.47 (carrier)."),
        checks=["S14a", "S14b", "S14c"],
        provenance=[("qwen_4_push/AGENTS_2026_12_12/QW7_RAR_EVIDENCE/REPORT.md", "2824c23764"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW7_RAR_EVIDENCE/ADDENDUM_ARM_B.md", "2824c23764"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW6_SLACS_SERSIC_IMF/REPORT.md", "d58edb4018"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW7_G10C_IMF_CEILING/REPORT.md", "f67404c5e3"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW5_LENS_Q2/REPORT.md", "254b868860"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW5_CLUSTER_U_DYN/REPORT.md", "2589cd6c97"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW6_CLUSTER_FILAMENT_WHIM/REPORT.md", "df7c2ea01c"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW7_TWOFLUID_BOGOLIUBOV/REPORT.md", "329390364f"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW7_HYDROSTATIC_FLUID/REPORT.md", "1f658eaef7"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW6_G16_AXI2D/REPORT.md", "49108971f7")],
        breaks=["K6", "K7", "K8"]),
    dict(
        id="L7", name="the certificate", status="DERIVED",
        statement=("TheoryOfGravity.certified: 25 conjuncts, 9 printed premises, 0 sorry, axioms exactly "
                   "[propext, Classical.choice, Quot.sound]. K12 discharges SymmetriserExists at the record's own "
                   "magnitudes: k1Rec = 1, k2Rec = 1/8, Hrec = diag(1,8) != 1, Hrec * Grec = -1."),
        derivation=("S15: 25/25 conjuncts and 9/9 premises parsed from the committed Lean text; the K12 values "
                    "(k1Rec = 1, k2Rec = 1/8, Hrec = diag(1,8) != 1) present as theorems. S15b: the certificate's "
                    "hStationary premise has no witness in the record's class -- V3 = 0 (p = 0) plus MemberBalance "
                    "forces C = -1, T = 0 (the void)."),
        checks=["S15", "S15b"],
        provenance=[("qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/MasterGravityCert.lean", "86b1dc83d7"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/REPORT.md", "599dac6cf8"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/QW7D_K12.lean", "859575a2db"),
                    ("qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/REPORT.md", "a9445dce7a")],
        breaks=["K9"]),
]

# ---------------- the frozen break register: ten candidates, evaluated ----------------
# A candidate is CONFIRMED from the checks and the cited record numbers below; NOT-A-BREAK otherwise.
BREAKS = [
    dict(id="K1", link="L1/L2", cand="the Q-slot is one-sided and the balance is unsatisfiable on the record's class",
         type="BROKEN", confirmed=(ok("S3") and C["S3"]["numbers"]["worst"] is not None and ok("S15b")),
         evidence=("max|W'(p)| = 1.27e-3..1.54e-3 on the member (six orders above the record's 1e-9 gate); the "
                   "balance-enforced member has residual exactly -1.000000 and the only exact solution is the void "
                   "C = Q = -1, T = 0 (S15b; QW7D_K12_QSLOT 2.3-2.4)")),
    dict(id="K2", link="L2", cand="no local 3D carrier equation exists (G16 OPEN)",
         type="BROKEN", confirmed=ok("S6"),
         evidence="(N5) - lift = -2C_s/(eta^2 s^3) != 0 for every non-constant carrier (S6); the exact flux is non-local"),
    dict(id="K3", link="L4", cand="kappa = 1/2 is not derivable: the balance gives q = 2 and kappa = Z; the census has no 1/2",
         type="POSTULATE", confirmed=(ok("S11") and ok("S12")),
         evidence=("q = 2 exact (S12); census 1/2.894/5.7888/0.460659 with 0 entries equal to 1/2, closest 7.868% "
                   "(S11); kappa = 1/n needs n = 2 from GF1's one-integer bridge (V4 OPEN)")),
    dict(id="K4", link="L3/L4", cand="the law-form fork: the certified rest state is n=1, the balance and the standing law are n=2, and a2 excludes n=2",
         type="BROKEN", confirmed=(ok("S7") and ok("S9") and ok("S9b") and ok("S12")),
         evidence=("Form B (n=1) and the n=2 line are distinct laws (S9: 1.618034 vs 1.414214 at y=1); the "
                   "balance gives the n=2 line exactly (S12); a2_IL(2) = -1/4 < 0 while a2_IL(1) = +1/4 (S9b); "
                   "the SPARC fit uses n=1 (S9, S14a)")),
    dict(id="K5", link="L5", cand="the wide-binary window is not converged and the composite gamma_v is report-only",
         type="BROKEN", confirmed=(not ok("S13c")),
         evidence=("V4 grid doubling fails at 17.2%/16.9% vs a 1% line (QW7D_EFE_BINARY); the committed script "
                   "prints gamma_v_inf = 0.00000 and word MIXED (qw7d_efe_binary.out L122/L132); the report's "
                   "1.174696/1.209105 is not reproduced from its own tensor (S13c, closest 2.7e-3/3.7e-3)")),
    dict(id="K6", link="L6", cand="clusters: no in-model cure",
         type="BROKEN", confirmed=(ok("S14c") and (4.408 / 2.0 - 1) > 0.1),
         evidence=("G13a Z = 4.408/4.407 vs 2.0 = 2.204x (S14c); Action B, STV1, RCM1 and the isothermal minority "
                   "fluid all fail (QW7_TWOFLUID_BOGOLIUBOV R1; QW7_HYDROSTATIC_FLUID H2); the U-shape needs "
                   "alpha 0.75/0.60 > alpha_hold 0.15/0.30 (QW5_CLUSTER_U_DYN)")),
    dict(id="K7", link="L6", cand="the MW: K_z fails on every fluid, the carrier that fixes it breaks G12, and F[C,Q] is inadmissible",
         type="BROKEN", confirmed=(ok("S14c") and (86.75 - 66.4) / 2.2 > 2.0),
         evidence=("K_z = 86.75/90.18 vs 66.4 +- 2.2 = 9.25/10.81 errors (S14c); the carrier 68.68/69.63 "
                   "(1.04/1.47 errors) drags V_c(R0) to 196.5/199.1 vs 217.6-234.7 (QW6_G16_AXI2D); the 1D EL needs "
                   "|p| >= 1 inside 2.267 kpc (max 12.7)")),
    dict(id="K8", link="L6", cand="SLACS: the direct map fails by 55x; the G10c ceiling is a knife-edge",
         type="BROKEN", confirmed=(ok("S14b") and (60.5 / 1.096 - 1) > 10),
         evidence=("f_DM(<R_E) = 1.096%/1.142% vs 60.5%/31.0% = 55.2x/27.1x (S14b); the Salpeter ceiling "
                   "30.214/30.559% sits 0.79/0.44 points below 31.0% (S14b; QW7_G10C_IMF_CEILING)")),
    dict(id="K9", link="L7", cand="the certificate is conditional with a dead premise and no conjunct for the law or a0",
         type="BROKEN", confirmed=(ok("S15") and ok("S15b")),
         evidence=("hStationary has no witness in the record's class (S15b); hC1Slice is OPEN; hSymmetriser is "
                   "discharged at the record's numbers only (S15); the 25 conjuncts are S2b/B7/short-time/moving/"
                   "bridge/health/R5/S14b/ELV1/P_ELIM -- none is L3's law, L4's coefficient or L5's tensor")),
    dict(id="K10", link="L1", cand="the printed action's shell bracket is the energy integrand, not the Lagrangian",
         type="NOT-A-BREAK", confirmed=False,
         evidence=("the C-slot EL (S2) does not involve the shell term at all; the disclosed attractive-potential "
                   "reading reproduces both printed objects (inward law and energy) -- QW5_ACTION_TERM D1. "
                   "Recorded as a text defect, repaired by a disclosed reading, no number changed")),
]

n_conf = sum(1 for b in BREAKS if b["confirmed"])
n_broken = sum(1 for b in BREAKS if b["confirmed"] and b["type"] == "BROKEN")
n_post = sum(1 for b in BREAKS if b["confirmed"] and b["type"] == "POSTULATE")

# ---------------- the word ----------------
missing = []
for L in LINKS:
    if not L["statement"] or not L["derivation"] or not L["provenance"]:
        missing.append(L["id"])
    for cid in L["checks"]:
        if cid not in C and cid not in E:
            missing.append(L["id"])
if missing:
    word = "INCOMPLETE (missing link: %s)" % missing[0]
else:
    word = "SYNTHESIZED (%d breaks)" % n_conf

say("=" * 108)
say("QW8_SYNTHESIS — the assembled chain (qwen_4_push wave 2026-12-12)")
say("=" * 108)
for L in LINKS:
    say("\n%s  %s" % (L["id"], L["name"]))
    say("  status: %s    checks: %s    breaks: %s" % (L["status"], ", ".join(L["checks"]),
                                                       ", ".join(L["breaks"]) if L["breaks"] else "-"))
    say("  statement: %s" % L["statement"])
    say("  derivation: %s" % L["derivation"])
    say("  provenance: %s" % "; ".join("%s @ %s" % (p, h) for (p, h) in L["provenance"]))
say("\nL8  the open breaks (the register)")
for b in BREAKS:
    say("  %-3s %-6s %-8s %s" % (b["id"], b["link"], b["type"] if b["confirmed"] else "NOT-A-BREAK",
                                  b["cand"]))
    say("        evidence: %s" % b["evidence"])
say("\nchecks: chain %d/%d PASS, empirical %d/%d PASS"
    % (CH["summary"]["pass_"], CH["summary"]["total"], EM["summary"]["pass_"], EM["summary"]["total"]))
say("break register: %d candidates, %d CONFIRMED (%d BROKEN, %d POSTULATE), %d not a break"
    % (len(BREAKS), n_conf, n_broken, n_post, len(BREAKS) - n_conf))
say("\nWORD: %s" % word)

RES = dict(lane="QW8_SYNTHESIS", word=word, links=LINKS, breaks=BREAKS,
           counts=dict(candidates=len(BREAKS), confirmed=n_conf, broken=n_broken, postulate=n_post),
           chain_summary=CH["summary"], empirical_summary=EM["summary"],
           checks_chain={k: dict(ok=v["ok"], detail=v["detail"]) for k, v in C.items()},
           checks_empirical={k: dict(ok=v["ok"], detail=v["detail"]) for k, v in E.items()},
           termination=CH["termination"])
with open(os.path.join(LANE, "qw8syn_assemble.out"), "w") as fh:
    fh.write("\n".join(OUT) + "\n\n" + RES["termination"] + "\n")
with open(os.path.join(LANE, "QW8_SYNTHESIS_results.json"), "w") as fh:
    json.dump(RES, fh, indent=1, default=str)
    fh.write("\n")
say("wrote qw8syn_assemble.out and QW8_SYNTHESIS_results.json")
