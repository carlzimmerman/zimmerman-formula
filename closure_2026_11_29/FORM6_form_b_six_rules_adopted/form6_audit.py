#!/usr/bin/env python3
"""FORM6 audit: every quoted phrase of FORM_B_SIX_RULES.md is in the committed file it is attributed to, every [Qnn] id
in the statement has a check, and the counts the statement states follow from RSC1's json.
  python3 -I -B form6_audit.py            -> form6_audit.out
  python3 -I -B form6_audit.py --mutate   -> form6_audit_MUTATE.out (wrong twin: every phrase altered; all must fail)
Adopts nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED."""
import os, sys, json, re
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv; OUT = []; N = [0, 0]
def P(s): print(s); OUT.append(s)
CF = "closure_2026_11_13/CJ1_candidate_completion/COMPLETED_FORM.md"
DEC = "closure_2026_11_29/OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md"
XJ = "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/"
WR = "closure_2026_11_14/WLJ2_power_and_lensing_amplitude_exact_junction/RESULT.md"
BCS = "closure_2026_11_15/BCS1_bounded_closure_statement/BOUNDED_CLOSURE_STATEMENT.md"
RSC = "closure_2026_11_29/RSC1_rule_six_row_census/"
RGD = "closure_2026_11_29/RGD1_dwarf_rows_adopted_rule/RESULT.md"
RGE = "closure_2026_11_29/RGE1_euclid_lens_rows_adopted_rule/"
RGK = "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/RESULT.md"
Q = [("Q01", CF, "The metric, one clock field that picks a slicing, and a polarization on its slices."),
     ("Q02", CF, "The clock equation is a conserved current."),
     ("Q03", CF, "Where the clock free-falls with the expansion the charge is cold dust (w = 0)."),
     ("Q04", CF, "a0 = kappa c sqrt(G rho_DE) and kappa = 1/2 FITTED."),
     ("Q05", CF, "A halo is made of the charge its region brought."),
     ("Q06", CF, "(The hot branch is a rule, not a solution of the action.)"),
     ("Q07", CF, "speed intersection, not a derivation of a transition"),
     ("Q08", DEC, "**Rule 6 of form B is adopted, with the integer k = 3.**"),
     ("Q09", DEC, "In a system slower than v*(z) the cold component is the law's own halo, unscaled, inside the third caustic of the"),
     ("Q10", DEC, "It is not adopted as a solution of the action, and not as a"),
     ("Q11", XJ + "RESULT.md", "| Ec3 (A5) | third caustic, 0.47 to 0.51 R_fold at z 2.2 to 4.4 | 0.512 (0.049) | FOREST ROW HOLDS AT FLUX LEVEL | 0.691 (0.052) | FOREST ROW HOLDS AT FLUX LEVEL |"),
     ("Q12", XJ + "RESULT.md", "| Ec3 | 2.87 PASS | 6.37 FAIL |"),
     ("Q13", "closure_2026_11_14/XJ1R_blind_caustic_junction/RESULT_BLIND.md", "| third caustic | CAUSTIC 3 HOLDS, BLIND, FRAGILE (lam_x0.5) | CAUSTIC 3 HOLDS, BLIND, FRAGILE (lam_x0.5) |"),
     ("Q14", "closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/RESULT.md", "delivers 1 to 7 % of it (S-seed), and 2 to 12 % even when the patch is seeded with the cosmological share"),
     ("Q15", "closure_2026_11_14/BJ1_charge_budget_junction/RESULT.md", "FAILS THE FOREST (caustic 3)"),
     ("Q16", WR, "| Row 25 summary (WLJ1's gate rule) | ROW FAILS WITH THE EXACT JUNCTION | ROW FAILS WITH THE EXACT JUNCTION |"),
     ("Q17", WR, "| Row 24 summary | ROW HOLDS WITH THE EXACT JUNCTION |"),
     ("Q18", WR, "| REF (value) | 5.409 | 1.481 | 2.159 | 5.408 | 1.499 | 2.105 | - |"),
     ("Q19", "closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md", "**The joint is CLOSED in the member sense: it is NOT CONSTRUCTIBLE in form B's action family.**"),
     ("Q20", BCS, "- **Outer cluster shear (row 20).**"),
     ("Q21", BCS, "- **DF2, DF4, NGC 147 and IC 1613 (row 36).**"),
     ("Q22", BCS, "| 1 | Wide binaries, Gaia DR4, 2026-12-02 |"),
     ("Q23", "predictions_2026/PREDICTIONS_SCORECARD_2026-11-12.md", "**No registered prediction has come true.**"),
     ("Q24", RSC + "rsc1_census.out", "[canonical] counts by class: U 12; G 7; L 12; L* 1; N 8; NP 5; FRAGILE flags on rows [39, 40, 41]"),
     ("Q25", RSC + "rsc1_census.out", "[alt] counts by class: U 12; G 7; L 12; L* 5; N 4; NP 5; FRAGILE flags on rows [39, 40, 41]"),
     ("Q26", RSC + "rsc1_census.out", "[canonical] rows classed N: [12, 13, 35, 36, 37, 39, 40, 41]"),
     ("Q27", RSC + "rsc1_census.out", "[alt] rows classed N: [12, 13, 35, 36]"),
     ("Q28", "campaign_fresh_gravity/CFG806_u4_27928_scoring/cfg806_u4.out", "sd 0.03082 -> S/N 1.6;"),
     ("Q29", "qwen_claude_field_theory/papers_2026/PAPER66_alma_release_predictions_2026.tex", "an extended disc reads S/N 0.16 at"),
     ("Q30", "hunt_2026/h34_h35_h38_milky_way.out", "[PASS] 38a A REAL PASS, with nothing fitted anywhere"),
     ("Q31", XJ + "COMPLETED_FORM_V2_CANDIDATE.md", "R_3 = 0.535 today and 0.47 to 0.51"),
     ("Q32", "closure_2026_11_28/deposit_nogo1_v1_2/DEPOSIT_RECORD.md", "24651726"),
     ("Q33", "qwen_claude_field_theory/papers_2026/PAPER72_law_with_cold_dark_energy_counted_once_2026.zenodo.json", "24249046"),
     # Section 9 (note of 2026-11-29, evening): the three re-grade lanes
     ("Q34", RGD, "| 35, MW ultra-faints and bright M31 dwarfs | LABELS UNCHANGED | LABELS UNCHANGED |"),
     ("Q35", RGD, "| 36, DF2, DF4, NGC 147, IC 1613 | LABELS UNCHANGED | LABELS UNCHANGED |"),
     ("Q36", RGD, "| 37, Coma UDGs and MW classical dwarfs | LABELS UNCHANGED | LABELS UNCHANGED |"),
     ("Q37", RGE + "RESULT.md", "| **39** Euclid lenses at the law's ceiling | **ROW READING UNCHANGED UNDER THE ADOPTED RULE, FRAGILE** (G3 Q2 on both footings) | same |"),
     ("Q38", RGE + "RESULT.md", "| **40** Wide lenses break the ceiling | **ROW READING OPEN** (G7's frozen bound reads COULD CHANGE, because the bound read the wrong column; every graded gate is UNCHANGED) | unchanged: the rebuilt G7 moves by 0.002 |"),
     ("Q39", RGE + "RESULT.md", "| **41** Wide-lens extra mass as hot gas | **ROW READING UNCHANGED UNDER THE ADOPTED RULE** (a bound, not a re-run) | same |"),
     ("Q40", RGE + "rge1_euc13.out", "alt f25 lo min 0.2500, b_med hi max +0.2418"),
     ("Q41", RGE + "rge1_euc13.out", "canonical f25 lo min 0.2419, b_med hi max +0.2372 | alt f25 lo min 0.2226, b_med hi max +0.2225"),
     ("Q42", RGK, "| 12 late types (KO2, A3's comparison) | canonical | LAYOUT CONSISTENT, FRAGILE (untied design) | - | READING UNCHANGED |"),
     ("Q43", RGK, "| 12 early types | canonical | LAYOUT MISSES (data above) | - | READING UNCHANGED |"),
     ("Q44", RGK, "| 13 host-free (ONE1) | canonical | **NO VERDICT** (KA-N failed) | KiDS host-free: PASSES | READING UNCHANGED (post hoc) |"),
     ("Q45", RGK, "| 13 host-free | alt | NOT COMPLETED (frozen run stopped, A1) | KiDS host-free: PASSES | READING UNCHANGED, FRAGILE (k = 1) (post hoc) |")]
def check(ident, ok, what):
    N[0] += 1; N[1] += bool(ok); P(f"{'PASS' if ok else 'FAIL'} {ident}: {what}")
ST = open(os.path.join(HERE, "FORM_B_SIX_RULES.md")).read(); flat = " ".join(ST.split())
for ident, path, text in Q:
    src = open(os.path.join(REPO, path)).read(); needle = text + ("~" if MUT else "")
    check(ident, needle in src, f"phrase in {path}")
    if not MUT: check(ident + "s", " ".join(text.split()) in flat and f"[{ident}]" in ST, "the same phrase, and its id, are in the statement")
ids = set(re.findall(r"\[(Q\d\d)\]", ST)); known = {q[0] for q in Q}
if not MUT:
    check("IDS", ids == known, f"ids in the statement {len(ids)} equal the ids checked {len(known)}; unmatched {sorted(ids ^ known)}")
    R = json.load(open(os.path.join(REPO, RSC, "rsc1_census.json")))["rows"]
    for ft, carried in (("canonical", 32), ("alt", 36)):
        c = sum(1 for r in R.values() if r["cls"][ft] in ("U", "G", "L", "L*")); check(f"C-{ft}", c == carried and len(R) == 45, f"rows classed U, G, L or L* on {ft}: {c} of {len(R)} (the statement says {carried} of 45)")
    check("N-count", sum(1 for r in R.values() if r["cls"]["canonical"] == "N") == 8 and sum(1 for r in R.values() if r["cls"]["alt"] == "N") == 4, "eight rows classed N on canonical and four on alt")
P(f"{N[1]} of {N[0]} checks pass" + (" (wrong twin: every phrase altered; 0 must pass)" if MUT else ""))
P("Adopts nothing, relabels nothing. kappa = 1/2 and 5.41 FITTED.")
open(os.path.join(HERE, f"form6_audit{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if (N[1] == N[0]) != MUT or (MUT and N[1] == 0) else 1)
