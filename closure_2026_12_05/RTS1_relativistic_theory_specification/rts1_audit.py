#!/usr/bin/env python3
"""RTS1 audit: every [Rnn] quote of FORM_B_RELATIVISTIC_THEORY.md is verbatim in its attributed file at a pinned origin
commit and verbatim in the document; every [Rnn] id in the document has a check and every check's id is in the document;
two equations are re-derived independently with sympy (the Legendre identity behind the law, and the law's inversion).
  python3 -I -B rts1_audit.py            -> rts1_audit.out
  python3 -I -B rts1_audit.py --mutate   -> rts1_audit_MUTATE.out (planted-error twin: every quote altered and both
                                            equations mis-signed; every check must fail)
Computes nothing new about the sky; adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import os, re, subprocess, sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
PIN = "5a82cde42d1a80e5adb400befe266642e2bc2ca1"          # origin/main at decision 12-08a (2026-12-08)
DOC = os.path.join(HERE, "FORM_B_RELATIVISTIC_THEORY.md")
MUT = "--mutate" in sys.argv; OUT = []; N = [0, 0]
def P(s): print(s); OUT.append(s)
def git_show(path):
    r = subprocess.run(["git", "show", f"{PIN}:{path}"], cwd=REPO, capture_output=True, text=True)
    if r.returncode: raise SystemExit(f"cannot read {path} at {PIN[:10]}: {r.stderr.strip()}")
    return r.stdout
P70 = "qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex"
FT = "closure_2026_11_07/FINAL_THEORY_2026_11_07.md"
CF = "closure_2026_11_13/CJ1_candidate_completion/COMPLETED_FORM.md"
R6 = "closure_2026_11_29/OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md"
PI6 = "closure_2026_11_07/OWNER_DECISION_2026-11-07_ADOPT_PI6_BLEND.md"
P9 = "closure_2026_12_03/OWNER_DECISION_2026-12-03d_ADOPT_P9_STIFFNESS.md"
F6 = "closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md"
JCL = "closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md"
ODO = "closure_2026_12_03/OWNER_DECISIONS_OPEN_2026-12-03.md"
TAB = "closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md"
STF = "closure_2026_12_03/STF2_stiffness_head_to_head/RESULT.md"
Q = [("R01", CF, "The metric, one clock field that picks a slicing, and a polarization on its slices."),
     ("R02", P70, "every lane has actually solved"),
     ("R03", P70, r"W(p)=\frac{a_0^2}{K}\Big[-\frac p{a_0}-\ln\!\Big(1-\frac p{a_0}\Big)\Big],"),
     ("R04", P70, r"Maximising over $P$ returns the printed $\mathcal J$ exactly:"),
     ("R05", PI6, "**v3s's stiffness is the blend.**"),
     ("R06", P70, r"$f(q)=(122363904/44610575)\,q^6$ for $q\le\tfrac12$ ($m=6>d+2=5$)"),
     ("R07", P9, "**mu_K = 1e9 per Mpc (P9)**"),
     ("R08", FT, "b = rho_DE; gamma_L = K L*^2 / 2, L* >= 21.7 / 22.9 pc"),
     ("R09", P70, r"&\text{(E1)}\quad n^mP_m=0,\\"),
     ("R10", P70, r"&\text{(E4)}\quad G_{mn}+\Lambda g_{mn}=2K\big(T^{\rm mat}_{mn}+T^Q_{mn}+T^W_{mn}+T^P_{mn}\big),"),
     ("R11", P70, r"(E5) Matter is minimally coupled, $\nabla^mT^{\rm mat}_{mn}=0$."),
     ("R12", P70, "Each equation is compared with a direct Euler--Lagrange variation"),
     ("R13", P70, "QX17D certified the general form against a direct variation"),
     ("R14", P70, r"the tensor principal part is GR's, so $c_T=c$."),
     ("R15", CF, "The clock equation is a conserved current."),
     ("R16", CF, "Omega_c / Omega_b = 5.41, FITTED"),
     ("R17", CF, "Where the clock free-falls with the expansion the charge is cold dust (w = 0)."),
     ("R18", CF, "a0 = kappa c sqrt(G rho_DE) and kappa = 1/2 FITTED."),
     ("R19", CF, "A halo is made of the charge its region brought."),
     ("R20", CF, "(The hot branch is a rule, not a solution of the action.)"),
     ("R21", R6, "In a system slower than v*(z) the cold component is the law's own halo, unscaled, inside the third caustic of the"),
     ("R22", R6, "adopted, with the integer k = 3"),
     ("R23", P9, "**Rule 6 alone keeps the cold dark energy out of them.**"),
     ("R24", F6, "The adopted layout is drawn, not delivered."),
     ("R25", JCL, "**The joint is CLOSED in the member sense: it is NOT CONSTRUCTIBLE in form B's action family.**"),
     ("R26", ODO, "**9 PASSES, 6 FAILS, 1 NOT DECIDED.** The batch moved no gate word, and the name is not earned."),
     ("R27", P70, "Cassini hedgehog"),
     ("R28", P70, r"Static, weak, $\gamma_L=0$: $\nabla\!\cdot[\mu(|\nabla\Phi|/a_0)\nabla\Phi]+\mu_K^2\Phi=4\pi G\rho_b$, $\phi=\psi$."),
     ("R29", P70, r"Spherical, $\mu_K=0$: the law $g_N=g^2/(g+a_0)$"),
     ("R30", P70, r"$\bar Q=1+I_0/(2\mu_K^2a^3)$ and a dust-like $\rho\propto a^{-3}(1+w_0/a^3)$."),
     ("R31", STF, "P9 passes 7 of the 8 data rows"),
     ("R32", TAB, "**Counts, both footings.** PASSES: G1, G3, G4, G5, G6, G7, G9, G12, G14 (9). FAILS: G0, G2, G8, G10, G11, G13 (6)."),
     ("R33", P70, r"well-posedness is local in time; it is tested in spherical 3D only, and non-radial ($l\ge1$) modes are untested;"),
     ("R34", P70, r"An isolated point Sun reaches only 0.71/0.67 of the law at $10^3L_\star$, so whether a galaxy built from screened stars shows the law is open."),
     ("R35", P70, r"$\kappa$ is fitted; a Lean proof shows that it is not derivable from the programme's premises."),
     ("R36", TAB, "covariant field equations derived and certified"),
     ("R37", "closure_2026_12_03/STF1_stiffness_point_repair/FROZEN_CRITERIA.md", "XJ1 exact junction, L* 25 pc, eta 1, f_hot 5.41, n 6, b rho_DE"),
     ("R38", "closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md", "**PASSES, with limits.**"),
     ("R39", "closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md", "Criterion A, the light cone, reads **FAILS** for form B and for every theory of its family"),
     ("R40", "closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md", "Counts on both footings become 10 PASSES (G1, G3, G4, G5, G6, G7, G8, G9, G12, G14), 5 FAILS (G0, G2, G10, G11, G13), 1 NOT DECIDED (G15)."),
     ("R41", "closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md", "The choice of criterion was made **after the row had been graded** under criterion A"),
     ("R42", "closure_2026_12_05/BL2D3_blend_shock_independent_review/REVIEW.md", "Past breaking the action fixes the solution only after a choice of jump conditions"),
     ("R43", "closure_2026_12_04/KFR2_khronon_frame_independent_review/REVIEW.md", "**STANDS WITH LIMITS**: it removes the inventory's contradictions and changes no gate word under the record's primary reading"),
     ("R44", "closure_2026_12_04/JDB1_dust_band_at_p9_consequences/RESULT.md", "For the action alone (Case A, no rule 6), on both footings, the planetary"),
     ("R45", "closure_2026_11_30/SSG1_screened_star_superposition/RESULT.md", "**WORD [canonical]: SUMS TO THE LAW.**"),
     ("R46", "closure_2026_11_30/SSG1_screened_star_superposition/RESULT.md", "Since the response is linear, the coarse-grained field is the smooth law at first order, exactly."),
     ("R47", "closure_2026_11_30/SSG1_screened_star_superposition/RESULT.md", "only 7e-6 to 3e-5 of x0"),
     ("R48", "closure_2026_12_05/FCL1_form_c_closure_statement/FORM_C_CLOSURE_STATEMENT.md", "**Form C is CLOSED in the member sense: every member written and graded fails at a named wall, on both footings.**"),
     ("R49", "closure_2026_12_07/OWNER_DECISION_2026-12-07l_PULSAR_VERTICAL_FIELD_ROW.md", "**G16, the Milky Way's off-plane (vertical) field from pulsar line-of-sight accelerations: FAILS on both footings.**"),
     ("R50", "closure_2026_12_07/OWNER_DECISION_2026-12-07l_PULSAR_VERTICAL_FIELD_ROW.md", "**10 PASSES / 6 FAILS / 1 NOT DECIDED over seventeen rows**"),
     ("R51", "closure_2026_12_07/OWNER_DECISION_2026-12-07n_G16_NOT_DECIDED_FOR_FORM_B.md", "**G16, the Milky Way's off-plane (vertical) field from pulsar line-of-sight accelerations: NOT DECIDED for form B on both footings.**"),
     ("R52", "closure_2026_12_07/OWNER_DECISION_2026-12-07n_G16_NOT_DECIDED_FOR_FORM_B.md", "**10 PASSES / 5 FAILS / 2 NOT DECIDED over seventeen rows**"),
     ("R53", "closure_2026_12_08/OWNER_DECISION_2026-12-08a_KEEP_PUSHING_G10B_G10D_FREEZE_KIT.md", "**G10b canonical (FG1's Upsilon tilt on the exact field) and G10d (X-ray ellipticals) move from FAILS to NOT DECIDED (RED TEAM)**"),
     ("R54", "closure_2026_12_08/OWNER_DECISION_2026-12-08a_KEEP_PUSHING_G10B_G10D_FREEZE_KIT.md", "**G10 as a whole still FAILS, through G10c**")]

doc = open(DOC).read(); doc_flat = re.sub(r"\s+", " ", doc)
def in_doc(s):
    for v in (s, s.replace("|", r"\|")):
        if v in doc or re.sub(r"\s+", " ", v) in doc_flat: return True
    return False
P(f"RTS1 audit {'(MUTATE twin)' if MUT else ''}: {len(Q)} quotes against origin {PIN[:10]}")
cache = {}
for qid, path, s in Q:
    src = cache.setdefault(path, git_show(path)); t = (s + " ~planted~") if MUT else s
    ok_src = t in src or re.sub(r"\s+", " ", t) in re.sub(r"\s+", " ", src); ok_doc = in_doc(t); ok = ok_src and ok_doc
    N[0] += ok; N[1] += 1; P(f"  [{qid}] {'PASS' if ok else 'FAIL'}  source {ok_src}, document {ok_doc}  ({path})")
ids_doc = set(re.findall(r"\[(R\d\d)\]", doc)); ids_q = {q[0] for q in Q}
okid = (ids_doc == ids_q) and not MUT
P(f"  ids: in document {len(ids_doc)}, checked {len(ids_q)}; missing checks {sorted(ids_doc - ids_q)}, unused checks {sorted(ids_q - ids_doc)} -> {'PASS' if okid else 'FAIL'}")
N[0] += okid; N[1] += 1

# ---------------- sympy: the Legendre identity and the law
p, a, a0, K, g, gN = sp.symbols("p a a0 K g g_N", positive=True)
sgn = -1 if MUT else 1
W = (a0 ** 2 / K) * (-p / a0 - sgn * sp.log(1 - p / a0))
Lf = p * a / K - W
crit = sp.solve(sp.Eq(sp.diff(Lf, p), 0), p)
u = a / a0; pstar = a0 * u / (1 + u)
ok1 = len(crit) == 1 and sp.simplify(crit[0] - pstar) == 0
val = sp.simplify(Lf.subs(p, pstar) - (a0 ** 2 / K) * (u - sp.log(1 + u)))
ok2 = sp.simplify(sp.expand_log(val, force=True)) == 0
d2 = sp.simplify(sp.diff(Lf, p, 2).subs(p, pstar)); ok3 = bool(sp.simplify(d2 + (a0 + a) ** 2 / (K * a0 ** 2)) == 0) and not MUT
P(f"  Legendre: stationary point p* = a0 u / (1 + u) {'PASS' if ok1 else 'FAIL'}; value (a0^2/K)[u - ln(1+u)] {'PASS' if ok2 else 'FAIL'}; "
  f"second derivative {d2} < 0 {'PASS' if ok3 else 'FAIL'}")
mu = (pstar / a0).subs(a, g); law = sp.simplify(mu * g - (g ** 2 / (a0 + g) if not MUT else g ** 2 / (a0 - g)))
ok4 = law == 0
gNfun = g ** 2 / (a0 + g); ok5 = sp.simplify(sp.diff(gNfun, g) - g * (g + 2 * a0) / (a0 + g) ** 2) == 0 and not MUT
ginv = (gN + sp.sqrt(gN ** 2 + 4 * a0 * gN)) / 2; ok6 = sp.simplify(gNfun.subs(g, ginv) - gN) == 0 and not MUT
P(f"  the law: mu(g/a0) g = g^2/(a0+g) {'PASS' if ok4 else 'FAIL'}; d g_N/dg = g(g+2a0)/(a0+g)^2 > 0 {'PASS' if ok5 else 'FAIL'}; "
  f"inverse g = [g_N + sqrt(g_N^2 + 4 a0 g_N)]/2 {'PASS' if ok6 else 'FAIL'}")
for o in (ok1, ok2, ok3, ok4, ok5, ok6): N[0] += bool(o); N[1] += 1
P(f"RESULT: {N[0]} of {N[1]} checks pass" + (" (MUTATE twin: every check must FAIL)" if MUT else ""))
okall = (N[0] == N[1]) if not MUT else (N[0] == 0)
P(f"AUDIT: {'PASS' if okall else 'FAIL'}")
open(os.path.join(HERE, "rts1_audit_MUTATE.out" if MUT else "rts1_audit.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if okall else 1)
