# PNF1 part BHN1, second reader: the FAITHFUL set re-read against the Lean source

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Criteria: `closure_2026_12_11/PNF1_published_note_fidelity/FROZEN_CRITERIA.md`. First pass:
`closure_2026_12_11/PNF1_published_note_fidelity/PNF1_BHN1.md` (its entry numbers and line numbers are used here).
One reader, working alone; the first pass's "Lean statement in brief" column was not used: every declaration below was
opened in source.

## What was read

- Note: `closure_2026_12_10/BHN1_black_hole_note_DRAFT/BHN1_black_hole_note_2026.tex` (293 lines) and
  `BHN1_facts_macros.tex` beside it (record words `w_a5` ... `w_a8`, `a8_*`, `drv_*` expanded).
- Lean, working tree: `fable_independent_2026/lean_2026/BHS1/Covariant.lean` (A5, "Cov" below),
  `BHS1/Variations.lean` (A6, "Var"), `BHS1/Stationary.lean` (A7 and A8's premise, "Sta"),
  `BHS1_A7_MUTATE.lean` ("Mut") and its output `closure_2026_12_10/BHS1_black_hole_solution/bhs1_a8_mutate_lean.out`.
  `git diff ea13aed406 -- BHS1/Covariant.lean BHS1/Variations.lean BHS1/Stationary.lean` is empty (0 lines), so the
  working tree is the pin for these files.
- Scope rule used for "stated": a hypothesis counts as (a) if it is in the sentence, its paragraph or its section;
  (b) if the note declares it elsewhere as a standing scope. The standing scopes found: line 98-99 (W, F continuous,
  differentiable at 0, W(0) = W'(0) = F(0) = 0 "in every theorem below"); line 115-117 (s^2 = 1; chart domain r > 0,
  0 < f < 1, sin theta != 0, matter lemmas sin theta > 0; between the horizons for Lambda > 0); line 130 (P = 0,
  lambda = 0); line 32-34 and 245-246 (limits); line 104-105 and 188-189 (no Lean gravity action).

## Table

"Hyps" lists every propositional hypothesis of the Lean declarations and how it is covered: (a) in place, (b) standing
scope (line), (c) not stated and material, (d) not stated, immaterial.

| # | line | Lean declarations opened (file:line) | Hyps and conclusion; coverage | verdict | gap / remark |
|---|---|---|---|---|---|
| 1 | 11, 16 | `BHS1.A6.stealth_solves_A_hilbert` Var:644; `HilbertVariation` Var:632; `SolvesA` Var:636; `ELg/ELT/ELP/ELlam` Var:553-565 | s^2 = 1 (b 115); HasDerivAt W 0 0, W 0 = 0, HasDerivAt F dF0 0, F 0 = 0 (b 98); pointwise premise on D6(US) (title "Modulo the Hilbert Variation"). Conclusion: on D6(US) (r > 0, 0 < f < 1, sin theta > 0) ELgrav + ELg = 0, ELT = 0, ELP = 0, ELlam = 0, with ELgrav a free argument fixed by the premise and the matter EL operators built in Lean from `deriv` of `Ldens` | KEEP FAITHFUL | Title carries no domain; the domain is in the abstract (32-34), so (b). The configuration includes lambda = 0 (j0 Var:412), stated at 130. Matches on the pointwise reading; the stationary-point reading is entry 2's gap. |
| 3 | 28 | `inverse` Cov:110, `Gam_cf` Cov:134, `Ric_cf` Cov:183, `Rs_cf` Cov:198, `Ein_cf` Cov:207, `sds_einstein` Cov:374 | r != 0, sin theta != 0 (b 115); v differentiable twice on an open U of non-zero radii (b: chart; the note says C^2, stronger); s^2 = 1 (b 115) | KEEP FAITHFUL | none |
| 4 | 28 | Var:59-370 (`det_line`, `Sg_line`, `mu_metric_var`, `mu_clock_var`, `var_*`, `W_abs`, `W_sqrt`); Sta:211 | det g < 0 and Q^2 > 0 at the base jet (d here: both hold on the background, `det_neg` Var:575, `q_j0` Var:426; the at-any-jet sentences 31-32 are already STRONGER); P = dP = 0 for the slot lemmas (b 130, abstract "P = 0") | KEEP FAITHFUL | Abstract summary of the background's variations; the hypotheses hold on the hole. |
| 5 | 28 | `chart_identity` Sta:345 | s^2 = 1 (b 115); HasDerivAt W 0 0, HasDerivAt F dF0 0 (b 98); every δ.P c Differentiable (weaker than the note's smooth class); x in D6(US) (b 115) | KEEP FAITHFUL | none; holds outside the degenerate class |
| 8 | 29-31 | `HilbertIntegrated` Sta:572 (hypothesis of Sta:1088) | a Prop taken as hypothesis | KEEP FAITHFUL | The premise is implied by Carroll (4.66) (it is that equation restricted to the class `VarOK`, which is {0}), so "one statement is cited" is true; what the premise then constrains is entry 14/47's gap. |
| 9 | 32-34 | `D` Cov:104, `US` Cov:296, `D6` Var:381 | US: r > 0, 0 < fS, fS < 1; D: sin != 0; D6: sin > 0 (a; matter lemmas' sin > 0 at b 115) | KEEP FAITHFUL | For M <= 0, Lambda <= 0 (Minkowski included) US is empty and every statement is vacuous there; for Lambda < 0 the far region f > 1 is cut. Both follow from "0 < f < 1" as printed (d). |
| 10 | 35-36 | all A5-A7 statements; `j0` Var:412 (P := 0, lam := 0) | P = 0, lambda = 0 fixed in the background | KEEP FAITHFUL | lambda = 0 is not in the abstract (stated at 130); immaterial to this sentence. |
| 13 | 52 | `Sg_line` Var:67 | det4 G < 0 (d in the box; a at 142) | KEEP FAITHFUL | none |
| 16 | 56-57 | D, D6, P = 0 throughout | as 9, 10 | KEEP FAITHFUL | none |
| 20 | 89-97 | `Ldens` Var:227; `Jet.Q/nl/nu/dQ/dnl/A/Pi/Pn` Var:201-216; `Sg` Var:46, `gl` Var:48 | definitions; checked term by term: mu^2(Q-1)^2/(2K), G^ab P_a A_b, W(K sqrt(G^ab P_a P_b)), gam F(Pi) with Pi = G^bc(d_bP_c - Gam^d_bc P_d) - G^bc P_b A_c, lam n^a P_a; sqrt(-g) = 1/sqrt(-det G) | KEEP FAITHFUL | (d) Mathlib's sqrt of a negative number is 0, so for timelike P Lean's |P| is 0 where (2) is undefined; no stated result depends on it (W'(0) = 0 kills the term's first variation either way, Sta:153). |
| 21 | 98-100 | `Ldens_P0` Var:231; `Phi_zero` Sta:974 | W 0 = 0, F 0 = 0, Q = 1 on j0 | KEEP FAITHFUL | The note's W, F hypotheses are at least those of every theorem; A5's `stealth_covariant` takes a separate free function dW with dW 0 = 0 in place of W'(0) = 0 (Cov:407), which is weaker; immaterial. |
| 22 | 101-105 | `det4` Var:37, `Sg` Var:46, `gl` Var:48, `laplace` Var:42, `gl_inverse` Var:50 | gl_inverse: det4 G != 0 (d: construction sentence; det < 0 on the chart) | KEEP FAITHFUL | none |
| 23 | 115-121 | `D` Cov:104, `US` Cov:296, `inverse` Cov:110, `pd` Cov:30 | inverse: r != 0, sin != 0 (a) | KEEP FAITHFUL | none |
| 25 | 128 | `sds_einstein` Cov:374 | s^2 = 1 (a 115); x in D(US) (a) | KEEP FAITHFUL | Lean proves metric (3) satisfies G + Lam g = 0 on the chart; that (3) is SdS in PG coordinates is the classical identification (Kottler, Painleve, Gullstrand), not a Lean claim, and the note does not say it is. |
| 26 | 129 | `Q_one` Cov:233, `Acc_zero` Cov:246, `sds_free_fall` Cov:401 | Q_one: none; Acc_zero: r != 0 and v differentiable on U, x in D U; sds_free_fall: x in D(US) (a) | KEEP FAITHFUL | none |
| 27 | 130-134 | `stealth_covariant` Cov:407; `Eg` Cov:269, `ET` Cov:273, `EP` Cov:275, `Elam` Cov:279; `CovariantELForm` Cov:428 | s^2 = 1 (b 115); K != 0 (a); W 0 = 0, F 0 = 0 (b 98); dW 0 = 0 with dW, dF, e free functions (d); x in D(US) (b) | KEEP FAITHFUL | Objects: Eg, ET, EP, Elam are written by hand in the file (header: sympy-derived) on the configuration P = 0, lambda = 0 (P, lambda hard-coded to 0, so Pi = 0 identically; ET vanishes because Q = 1 makes the current 0; EP because A = 0 and dW 0 = 0). The next sentence (133-134) says their identification with (A)'s EL equations was a named premise; that is accurate. Medium confidence: "the covariant field equations of (A)" is the hand-written set, said one sentence later. |
| 28 | 133-134 | `stealth_solves_A_covariant` Cov:433, `CovariantELForm` Cov:428 | premise (equations on D(US)) -> SolvesA, SolvesA any Prop | KEEP FAITHFUL | Quoted record word; the note names the premise. |
| 29 | 137-138 | Var:244-370 slot theorems; Sta:211 | HasDerivAt along one-slot lines; hypotheses as 31, 32 | KEEP FAITHFUL | none beyond entries 31-32 |
| 30 | 141-142 | `det_line` Var:59, `Sg_line` Var:67 | det_line: none; Sg_line: det4 G < 0 (a) | KEEP FAITHFUL | none |
| 33 | 146-147 | `W_abs` Var:288, `W_sqrt` Var:299 | HasDerivAt W 0 0 (a: "when W'(0) = 0", with differentiability at 0 at b 98) | KEEP FAITHFUL | none |
| 34 | 148-151 | `ELg` Var:553, `ELT` Var:557, `ELP` Var:561, `ELlam` Var:565, `ELg_value` Var:581, `ELT_zero` Var:594, `ELP_zero` Var:610, `div_identity` Var:494, `ELlam_zero` Var:624 | ELg_value: x in D6(US) (b); ELT_zero, ELlam_zero: none; ELP_zero: HasDerivAt W 0 0, HasDerivAt F dF0 0 (b 98), s^2 = 1 (b 115), x in D6(US) (b); div_identity: U open, r != 0 and v differentiable on U, x in D6 U (b) | KEEP FAITHFUL | none |
| 35 | 152-153 | `stealth_solves_A_hilbert` Var:644 | as entry 1 | KEEP FAITHFUL | "all equations of (A)": the four EL operators of the matter density plus the free ELgrav, on D6(US); accurate |
| 36 | 155-156 | header of Var (D41 outside) | — | KEEP FAITHFUL | history sentence |
| 38 | 161-162 | `Dfv` Sta:326, `jline` Sta:128, `kj` Sta:316, `j0` Var:412 | definition | KEEP FAITHFUL | j0 (P = 0, lambda = 0, T = x^0) is not written out in §5; covered by §3 (130) |
| 39 | 164-165 | `first_var_line` Sta:211, `Dline` Sta:197 | HasDerivAt W 0 0, HasDerivAt F dF0 0 (b 98); j.P = 0, j.dP = 0, det4 j.G < 0, 0 < -G^ab T_a T_b (a) | KEEP FAITHFUL | none |
| 40 | 166-170 | `chart_identity` Sta:345, `Jfl` Sta:331, `sg_cong` Sta:334 | as entry 5 | KEEP FAITHFUL | J^b written with the table `sgcf`, equal to sqrt(-g) g^bc on D6 (sg_cong); the note's "on the chart domain" covers it |
| 41 | 171-172 | inside `chart_identity` (Dline's mu term carries (Q - 1); `var_dG` Var:254, `var_T2` Var:271 are 0) | as entry 5 | KEEP FAITHFUL | none |
| 50 | 211-212 | `Sg_j0` Var:438; `HilbertIntegrated` Sta:572 | Sg_j0: r != 0, sin theta > 0 (b 115) | KEEP FAITHFUL | (d) the integral is Lebesgue measure on R^4 with theta and phi not identified (D6 is a union of strips; phi unbounded); immaterial for compactly supported variations |
| 51 | 213 | `HilbertIntegrated` Sta:572-574 (hsym) | as printed | KEEP FAITHFUL | none |
| 52 | 214-216 | `Ric` Cov:94, `Ein` Cov:100, `sds_einstein` Cov:374 | as entry 25 | KEEP FAITHFUL | The sign check is valid: sds_einstein fixes the relative sign of Ric's convention and +Lam g for f = 1 - 2M/r - Lam r^2/3. "Lean's R_bc is the contraction whose variation is (4.60)" is a reading of the literature, not a Lean claim. |
| 53 | 217-218 | `Sg_line` Var:67 | det4 G < 0 (b 142) | KEEP FAITHFUL | none |
| 54 | 219 | `HilbertIntegrated` Sta:574 (`/ (4 * K)`) | — | KEEP FAITHFUL | none |
| 56 | 222 | `HilbertIntegrated` Sta:572-574, `VarOK` Sta:384, `stealth_action_stationary` Sta:1088 (dSgrav argument) | premise quantifies only over `VarOK` (ContDiff R top = analytic, compact support in D6: only the zero variation; record answer `HIL1.varOK_trivial`) | RE-GRADE STRONGER IN PROSE | Same content as entry 47 (graded STRONGER in the first pass): "this identification is the cited content" says the premise identifies dSgrav; the Lean premise fixes it only at the zero variation (dSgrav = 0 satisfies it). Known class defect; re-graded for consistency, not a new hypothesis. |
| 64 | 245-246 | D(US), D6(US) | as 9 | KEEP FAITHFUL | true at the pin |
| 66 | 250-251 | all statements, j0 | P = 0 | KEEP FAITHFUL | none |
| 68 | 259-261 | no gravity action in BHS1 (Var:631, Sta:571) | — | KEEP FAITHFUL | true at the pin |
| 70 | 271-273 | Mut:23 `mutB` (Dline without the piK term), Mut:92 `mutA` (flux sign flipped); output errors at Mut:25 and Mut:125 | proofs compared line by line with Sta:211-275 and Sta:345-379: copied verbatim, only the mutated definition substituted | KEEP FAITHFUL | The twin bites on (a) and (b) only; the note does not claim more. |
| 24 (WEAKER) | 121-126 | `Gam_cf` Cov:134, `Ric_cf` Cov:183, `Rs_cf` Cov:198, `Ein_cf` Cov:207 | Lean: U open, r != 0 on U, v has derivative v1 and v1 has derivative v2 at every r in U (no continuity of v''), x in D U; Gam_cf: one point, v differentiable there | KEEP WEAKER IN PROSE | The note's "general C^2 v" asks more than Lean; harmless. |

## Counts

| | n |
|---|---|
| FAITHFUL entries re-read | 37 |
| kept FAITHFUL | 36 |
| re-graded STRONGER IN PROSE | 1 (entry 56) |
| UNSURE | 0 (judgement call: entry 27, kept at medium confidence) |
| WEAKER IN PROSE re-read | 1 (entry 24), kept WEAKER IN PROSE |

No FAITHFUL entry rests on a Lean theorem with a material hypothesis the note leaves unstated. Every hypothesis found
is stated in place or in one of the note's standing scopes (98-99, 115-117, 130), or is immaterial. The one
re-grade comes from the known `VarOK` class defect, not from a new hypothesis: entry 56 says the same as entry 47.

Effect on the first pass's count: STRONGER IN PROSE 21 -> 22, FAITHFUL 37 -> 36; mismatches beyond the controls
19 -> 20 (18 from the degenerate class, 2 minor from omitted regularity hypotheses).

## Re-graded entries, with a corrected sentence

| # | line | note's words | gap (Lean file:line) | corrected sentence (one line) |
|---|---|---|---|---|
| 56 | 222 | table row "meaning of delta S: dSgrav, abstract — this identification is the cited content" | `HilbertIntegrated` (Sta:572-574) quantifies over `VarOK` (Sta:384), which holds only the zero variation; it fixes dSgrav only there | meaning of delta S: `dSgrav`, abstract; the premise is meant to identify it, but over the record's `VarOK` it fixes dSgrav only at the zero variation (HIL1 later defines the gravity action difference and proves its derivative). |

## Observations that change no verdict (immaterial, for the lead)

1. Empty domains: for M <= 0 and Lambda <= 0 (Minkowski included) `US M Lam` is empty, so "for every M, Lambda" is
   vacuous there; for Lambda < 0 the region f > 1 far from the hole is excluded. Both are read off "0 < f < 1".
2. The abstract and box describe the configuration as "the clock on free-fall time and P = 0"; the multiplier
   lambda = 0 is part of it (Var:419) and is stated only at line 130. With lambda != 0 the P equation picks up
   sqrt(-g) lambda n^c and fails. A corrected abstract could add "lambda = 0".
3. Coordinates: the Lean integrates over R^4 with theta, phi not identified; D6 is a union of strips sin theta > 0.
4. A5's `EP` uses free functions dF, dW and a free direction field e in place of F', W' and the kink direction;
   `stealth_covariant` holds for every choice.
5. Lean's `Real.sqrt` of a negative number is 0, so `Pn` is 0 for timelike P; no stated result depends on it.
