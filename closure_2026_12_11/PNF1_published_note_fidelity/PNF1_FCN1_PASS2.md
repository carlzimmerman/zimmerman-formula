# PNF1 part FCN1, second reader — the 76 first-pass FAITHFUL entries re-read against the Lean source

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Criteria: `closure_2026_12_11/PNF1_published_note_fidelity/FROZEN_CRITERIA.md`. First pass:
`closure_2026_12_11/PNF1_published_note_fidelity/PNF1_FCN1.md` (entry numbers and line numbers are the first pass's).
Note: `closure_2026_12_10/FCN1_full_chain_note_DRAFT/FCN1_full_chain_note_2026.tex` with `FCN1_facts_macros.tex`.

Method. For every entry graded FAITHFUL the Lean declarations were opened in the working tree (unchanged since the
note's pin for these files, per the first pass); each propositional hypothesis was listed and, for the `...Holds`
blocks of `full_chain`, each conjunct's inner hypotheses were read. Each hypothesis was classed (a) stated in the
sentence or its paragraph / Section 2, (b) stated elsewhere as standing scope, (c) not stated and material,
(d) not stated and immaterial. The first reader's "Lean statement in brief" column was not used.

File abbreviations (all in `closure_2026_12_10/FPC1_first_principles_chain/`): FULL = `FPC1_FULL.lean`, FS =
`FPC1_FS.lean`, CLOSED = `FPC1_CLOSED.lean`, FPC1 = `FPC1.lean`, A*n* = `FPC1_A`*n*`.lean`, BH = `FPC1_BH.lean`.
BHS1 files: `fable_independent_2026/lean_2026/BHS1/`. DJN1: `closure_2026_12_10/DJN1_dynamic_join/DJN1.lean`.

## Two findings behind the re-grades

**G-J (the Jeans system is not the displayed 1+1 Lagrangian).** The note displays the 1+1 Lagrangian of action (A),
L = -rho S - K rho^2/(2 mu^2) + P d_x S - W(P) - Phi_x^2/(2K) - rho_b Phi (line 179), calls it one of the "three
reductions" and grades the Jeans step "conditional on that regime and on the cited 1+1 reduction" (line 301). The
Lean behind `JeansHolds` (FULL:225-254) is A12's `jeans_derived` (A12:648) on **A6's system**: the residuals
`resC`, `resP` are built from A6's charge `Nch` (A6:341) of A4/A6's carrier Lagrangian `LagG` (A6:226),
(1/(2K))(-Phi_x^2 + (psi_x - chi_x)^2 + S W_Q + mu^2 psi^2) - rho_b Phi + chameleon, with an auxiliary field chi and
a quadratic law part. CLOSED:25-27 states it: "the clock Lagrangian is A4 / A6's C5-type weak-field carrier ...
Form B's adopted action is (A) / v3s, whose record reduction (FLH1, JSS1 ...) has the same s_q = +1; that reduction
is CITED, not formalised here." The note's "auxiliary field" (line 295) is this chi, which does not occur in the
Lagrangian the note displays. The identification of the displayed L with A6's carrier is a cited step the note never
names; the note's lists of what is cited (abstract, box, Sections 3.1, 6, Limits) name only the three reductions and
the hole's equations. (The A12 word printed in the note says "in A6's regime", which reads as a regime, not as a
different Lagrangian.) This adds to the first pass's #14/#64 gap (uniform-source subtraction, A12:643, FULL:228).

**G-PG (the covariant check of the hole holds only between the horizons).** BHS1 A5's `stealth_covariant`
(BHS1/Covariant.lean:407) holds for x in `D (US M Lam)`, with `US M Lam = {r | 0 < r, 0 < f, f < 1}`
(Covariant.lean:296): the static exterior inside the cosmological horizon, off the axis. The note (lines 322-323)
says the equations are "evaluated in Lean on the explicit Painleve-Gullstrand Schwarzschild-de Sitter chart"; the
Painleve-Gullstrand chart is the chart regular through the horizon, and nothing in the note says the Lean domain
stops at f > 0. (A4's `stealth_reduced_EL`, Reduced.lean:412, has the same domain `Dom`, Reduced.lean:122, but a
static reduced ansatz is naturally an exterior statement, so #70 is kept.)

## Table

Verdict words: KEEP FAITHFUL / RE-GRADE STRONGER IN PROSE / UNSURE. Hypothesis classes (a)-(d) as above.

| # | line | Lean declarations opened (file:line) | hypotheses (material ones and whether stated) | verdict | gap |
|---|---|---|---|---|---|
| 1 | 12, 25 | FULL:273 `full_chain`, FULL:429 `full_chain_nonvacuous`, FULL:212 `seam_holds` | single binder F : FullPremises; "conditional" in title (a) | KEEP | |
| 2 | 33-35 | FULL:45 `FullPremises`, FULL:273; FULL:225 `JeansHolds` | JeansHolds' first conjunct carries `rhob = -N0bg` (FULL:228) and A6's carrier (G-J); abstract only names "the Jeans relation" | UNSURE | abstract-level naming of a conjunct whose inner hypotheses the first pass found unstated in #14; same reading as #14 would make it STRONGER (low) |
| 3 | 35-37 | A9:525 `Aof`; FS:123 (P15CountedOnce as hypothesis); A5:248 `L3_law` | inventory "beyond these fields": rule 6, rule 5, three cited reductions; omits A6's carrier identification (G-J) and SKY1's kernel (first pass #60) (c) | RE-GRADE (low) | G-J: the list of non-field inputs is incomplete |
| 4 | 38-40 | FULL:212 → FS:305 `one_stiffness_seam`; FULL:78 `μc_pos` | mu_c > 0 premise (a, line 135); C > 0, shells r1 > 0 (a, line 338) | KEEP | |
| 5 | 47-49 | `fpc1_full_axioms.out`; FULL:440-474 | counts only | KEEP | |
| 7 | 62-63 | FULL:161 `charge_eq`, FULL:139-142 conjuncts 2-3 | clock_eq, share0, baryons, I preconnected (a) | KEEP | |
| 8 | 63 | FULL:149-152 conjunct 6; A14:238, :246 | mu > 0, K > 0 (d) | KEEP | |
| 9 | 63-64 | A5:138 `ELplanar_iff`, A5:190 `ELsph_iff`, A5:417 `L5_link`, A5:248 | a0 > 0, K > 0 (d); SphData: g > 0, regularity at centre, Newton, mass (within the chain built from rho, FS:215) (a, lines 141-147) | KEEP | |
| 10 | 65 | FPC1:35, :83, :126 | g > 0, a0 > 0 (d); AQUAL class: F_q continuous on [0, inf), F_q(0) = 0 (a, "cap principle in the AQUAL class", line 68, 136) | KEEP | |
| 11 | 65-66 | FPC1:190 `T4_iff` | c, G, rho > 0 (d) | KEEP | |
| 12 | 66 | A9:407 `sph_exists`, FS:215 `sphere_holds` | rho continuous, >= 0, SuppAtZero (a, lines 142-143) | KEEP | |
| 15 | 67 | BH:294 `sds_of_fe`; BH:225 `StealthEqs`, BH:232 `BHPremises` | cited `fe`, `j1_law`; measured `mass_at`; r > 0 (a, "cited reduced equations") | KEEP | |
| 16 | 67 | FS:288 `SeamHolds`, FS:305 | as #4 | KEEP | |
| 17 | 68-70 | FULL:45-86; FS:41-65; FPC1:215-253; A9:525 | "assumed" row lists the three cited reductions; omits A6's carrier identification (G-J) and SKY1's kernel (c) | RE-GRADE (low) | G-J: assumed/cited inventory incomplete |
| 18 | 84-87 | FULL:273 | one binder; no `axiom` in source (a) | KEEP | |
| 19 | 91-95 | FULL:273-275 | typesetting | KEEP | |
| 20 | 96-99 | FULL:274-275; CLOSED:500 `ScopeHolds` | ScopeHolds also holds derived items (M5 theta EL, null slowness, L4 sizes, A7 consistency); "records what is not derived" undersells, does not overclaim | KEEP | |
| 21 | 99-100 | FULL:200 `full_chain_bh` | B : BHPremises over the carrier (a) | KEEP | |
| 22 | 100-102 | FULL:354 `fullWitness`, FULL:419, :429; FS:344 | witness with rho = 1, B0 = m = 1, I = (tb, inf) (a, "joint satisfiability") | KEEP | |
| 23 | 107-109 | A13:810 `no_global_matter` | conclusion n(0) not positive; with A13 dust law n <= 0 at all t (a) | KEEP | |
| 24 | 109-111 | FULL:45-86, FULL:429 | control; FAITHFUL as required | KEEP | |
| 25 | 114-116 | FULL:45-86 (28 own), FS:41-65 (13), FPC1:215-253 (21 + 2), A6 `Fld` 6, `SmF` 3 | recounted: 28 + 36 = 64, + 9 = 73 | KEEP | |
| 27 | 132-135 | FULL:85 `efe` | slab y 0 ∈ I, all mu nu; content and pressure exact (a) | KEEP | |
| 28 | 135 | FULL:69 `baryons` | (a) | KEEP | |
| 29 | 135-137 | FULL:77-80; FPC1:246, :253; FS:51-53 | (a) | KEEP | |
| 30 | 138 | FS:59-61 | (a) | KEEP | |
| 31 | 139-141 | FULL:64, :82; FPC1:217-235, :251; FS:57; A1:235 `P12NoSlip` | no slip is stated for the constructed potential, dPhi = g (a) | KEEP | |
| 32 | 141-143 | FULL:47-62; FS:45-48; A9:244 `SuppAtZero` | (a) | KEEP | |
| 33 | 144-145 | A14:158 `charge_not_const_disconnected` | counterexample uses f = q^2/2, a = 1 (d: a necessity example) | KEEP | |
| 34 | 145-147 | A9:306 `gpos_iff_supp` | rho continuous, >= 0, K > 0, M0 = 0 (a) | KEEP | |
| 35 | 149-152 | A9:525 `Aof`; FS:82 `carrier_μK`; FS:123 | (a) | KEEP | |
| 36 | 170-171 | A5 header, A10 header, A12:642-648, A6:226, CLOSED:25-27, FULL:85 | "It starts from three reductions": the Jeans block starts from A6's carrier Lagrangian, not the displayed 1+1 L (c); background from `efe` (stated separately, a); screen from SKY1's kernel (first pass #60) | RE-GRADE (medium) | G-J |
| 38 | 185-190, 195-197 | A10:137, :145, :150, :187, :195, :202; A14:147, :114 | f twice differentiable (d); N = 1 (a); I open, preconnected (a) | KEEP | |
| 39 | 191-194 | A14:238, :246 | mu > 0, K > 0 (d) | KEEP | |
| 40 | 197-201 | FULL:80 `clock_eq` | (a) | KEEP | |
| 41 | 204-209 | A13:361-371 `T8BackgroundOn`, A13:336 `expansion`, A13:373 | expansion holds with rho_L(0)/rho_crit(H0) in the Omega_Lambda slot; no premise ties the background's rho_L(0) to the measured Omega_Lambda, nor H(0) to H0; a0 = (1/2) c sqrt(G rho_L(t)) on I only under the hypotheses "canonical footing" and "rho_L(0) = Omega_Lambda rho_crit" (A13:368-369) (c) | RE-GRADE (low) | the Omega_Lambda and a0 of the display are the measured / law's constants only under an identification Lean takes as a hypothesis |
| 42 | 210-212 | A13:302 `friedmann`, :280 `rhoL_deriv_zero`; FULL:100-120 (`dust_conserved_I`) | (a) | KEEP | |
| 43 | 212-214 | A13:418-426, :479; FULL:396 | (a) | KEEP | |
| 45 | 220-224 | FULL:161; FULL:146-148 conjunct 5; A14:462 | (a) | KEEP | |
| 46 | 225-226 | A14:308; FULL:153-158 | mu > 0, K > 0 (d) | KEEP | |
| 47 | 227-228 | FULL:167-186 | also uses mu_c > 0, B0 > 0 (d) | KEEP | |
| 48 | 235-238 | A5:138, :190 | displayed 3-D divergence; Lean planar and radial only; 3-D stated PARTIAL in the same paragraph (a, line 245) | KEEP | |
| 49 | 240-242 | A9:407, A9:68 `E1_inversion`, FS:215 | gN >= 0 (d); rho class (a) | KEEP | |
| 50 | 242-243 | A9:420 `E4_unique`, A9:469 | both SphData with cold term absent, same rho (a) | KEEP | |
| 51 | 243-246 | spine row S2b (record word) | (a) | KEEP | |
| 52 | 251-254 | A5:248 `L3_law`, A5:417 `L5_link` | g > 0 and differentiable, centre regularity (in the chain built, FS:215, A9:331) (a, line 146) | KEEP | |
| 53 | 257-262 | FPC1:35, :83, :126; A5:557 `L5_converse` | AQUAL class fields (a) | KEEP | |
| 54 | 262 | FS:98 (conjunct 3), FS:101-102 (conjunct 5) | the far limit is proved for the point-mass expression (GM/r) nu(GM/(r^2 a0)) for every M > 0 (d) | KEEP | |
| 55 | 262-264 | A5:401 `L5_aqual_iff_cold`, A5:437 `L5_cold_iff_muK_zero` | (a) | KEEP | |
| 56 | 269-271 | FPC1:154, :158, :190 | (d) | KEEP | |
| 59 | 274-276 | DRV1/Spine.lean:66, :70 | kappa = 1/2 in FormB (a) | KEEP | |
| 61 | 281-285 | A2:60 `kernel_lorentzian`, A2:307 `gx` | 0 < m < 1 (a); one fixed m, linear regime (a, line 287) | KEEP | |
| 62 | 286-287 | A2:107, :430, :460, :510 `vs_step`, :614 | M > 0, N >= 0 (d) | KEEP | |
| 63 | 289-291 | A2:550 `Lstar_free` | (a) | KEEP | |
| 65 | 299-301 | A12:292 `L1C_is_deriv`, A12:621 `first_order_growth`, A12:648 | residuals are A6's carrier residuals (G-J) (c); modes solved under `rhob = -N0bg` (FULL:228) (c); chi frozen (a) | RE-GRADE (medium) | G-J and the uniform-source subtraction (first pass #64) |
| 66 | 305-310 | BH:294, BH:335 `Qc_one`, BH:344-370 | Q = 1 is the RULE `falling` on the exterior (a: "two rule fields", line 314) | KEEP | |
| 67 | 311-313 | BH:294, BH:438, BH:459 | mass_at (measured, d); Lambda = 0 for optics (a) | KEEP | |
| 68 | 313-316 | BH:232 `BHPremises` | fe, j1_law cited; mass_at measured (a / d) | KEEP | |
| 70 | 320-321 | BHS1/Reduced.lean:412 `stealth_reduced_EL`, :427 `PalaisStaticSpherical`, :122 `Dom` | 0 < f < 1 (static ansatz; d); W(0) = W'(0) = F(0) = F'(0) = 0 (d: F is the Pi-term function) | KEEP | |
| 71 | 321-324 | BHS1/Covariant.lean:407 `stealth_covariant`, :428 `CovariantELForm`, :296 `US` | x ∈ D(US): 0 < r, 0 < f < 1, sin theta ≠ 0 (c: not stated; "PG chart" suggests through the horizon) | RE-GRADE (medium) | G-PG |
| 72 | 324-326 | DRV1 RESULT.md (quoted) | quoted words | KEEP | |
| 73 | 329-336 | A11:157 `Qh`, A11:336 `L5_absent_iff_mu_zero`, FS:252-261 | K ≠ 0, C > 0, r1 > 0 (a); "hence mu_c ≠ 0" rests on premise `μc_pos` (a, line 135) | KEEP | |
| 74 | 336-337 | A11:234 `L3_absent_iff_flat_mono`, FULL:93 `fq_same` | (a) | KEEP | |
| 75 | 337-341 | FS:305, FULL:212, FS:270 | scope quoted (a) | KEEP | |
| 76 | 349 | FULL:273 | true | KEEP | |
| 77 | 349-352 | DJN1.lean:473 `lock`, :569 `law_on_forces_gradient`, :578 `no_third_option_any_motion` | Lagrangian is the displayed one (`Lrec`, DJN1.lean:51); on shell of EL_rho, EL_P (d: "of the action"); mu, K ≠ 0 (d); smooth = ContDiff infinity (a) | KEEP | |
| 88 | 419-421 | FPC1:190, A2:550 | (a) | KEEP | |
| 89 | 423-425 | FULL:45-86; A9:525; A12:642; A6:226; A2:17 | "Cited." list: three reductions and the hole's equations; omits A6's carrier identification (G-J) and SKY1's kernel (c) | RE-GRADE (medium) | G-J: cited inventory incomplete |
| 90 | 425-427 | FS:185 `static_indep`; FS:41-65 vs FULL:45-86 | the two sectors share all of `FirstPrinciples`; "only G, H0, X, a0" understates, does not overclaim | KEEP | |
| 91 | 429-437 | DRV1 RESULT.md; SOB1 (quoted) | quoted words with limits | KEEP | |
| 92 | 441-443 | quoted words | | KEEP | |
| 93 | 446-450 | `fpc1_full_axioms.out` | | KEEP | |
| 94 | 452-454 | `fpc1_full_axioms.out` | | KEEP | |
| 95 | 456-458 | `fpc1_full_mutate.out` | | KEEP | |
| 97 | 478-479 | — | | KEEP | |
| 98 | 480-482 | — | "the three reductions are cited, not proved in Lean" is true as written (no completeness claim) | KEEP | |

## Counts

76 entries re-read (the first pass's FAITHFUL set).

| verdict | n |
|---|---|
| KEEP FAITHFUL | 68 |
| RE-GRADE STRONGER IN PROSE | 7 (#3, #17, #36, #41, #65, #71, #89) |
| UNSURE | 1 (#2) |

Distinct gaps behind the 7: G-J (6 entries: #3, #17, #36, #65, #89 directly; #65 also carries the first pass's
subtraction gap), the background's Omega_Lambda / a0 identification (#41), G-PG (#71).

G-J also widens two entries the first pass already graded STRONGER: #14 and #64 (Jeans) rest on A6's carrier system,
not only on an unstated uniform-source subtraction.

## Re-graded entries, with corrected sentences

- **#3 (lines 35-37)** "the three reductions of the covariant action are cited, not proved". Gap: the Jeans conjunct
  rests on A6's carrier Lagrangian (A6:226; CLOSED:25-27), whose identification with (A)'s 1+1 reduction is a further
  cited step; the screen kernel is SKY1 computer algebra. Corrected: "the three reductions of the covariant action,
  the identification of the Jeans system's carrier Lagrangian with the 1+1 reduction and the screen's kernel are
  cited, not proved".
- **#17 (lines 68-70)** box, assumed: "the three cited reductions of the covariant action". Gap: as #3.
  Corrected: "the three cited reductions of the covariant action, the cited identification of the Jeans carrier
  with the 1+1 reduction, and the screen kernel".
- **#36 (lines 170-171)** "The chain does not start from the covariant form. It starts from three reductions of it."
  Gap: the Jeans block starts from A4/A6's carrier Lagrangian (auxiliary chi, quadratic law part), not from the
  displayed 1+1 Lagrangian (A12:642-648, A6:226). Corrected: "It starts from three reductions of it, from an assumed
  Einstein equation for the background, and, for the Jeans step, from a weak-field carrier Lagrangian (with an
  auxiliary field chi) whose identification with the 1+1 reduction is cited."
- **#41 (lines 204-209)** "... a constant a0 on I: ... H^2/H0^2 = (1+X) Omega_b a^-3 + Omega_Lambda". Gap: Lean has
  rho_L(0)/rho_crit(H0) in place of Omega_Lambda; nothing ties the background's rho_L(0) to the measured
  Omega_Lambda or H(0) to H0; a0 equals (1/2) c sqrt(G rho_L(t)) on I only on the canonical footing and under the
  hypothesis rho_L(0) = Omega_Lambda rho_crit (A13:361-371). Corrected: "... H^2/H0^2 = (1+X) Omega_b a^-3 +
  rho_Lambda(0)/rho_crit, with Omega_b = n_b(0)/rho_crit; if rho_Lambda(0) = Omega_Lambda rho_crit (an
  identification, not a premise) the last term is Omega_Lambda and, on the canonical footing, a0 is constant on I."
- **#65 (lines 299-301)** "The first-order residuals of the 1+1 equations are derived as derivatives at zero
  amplitude and solved for plane waves and growing modes." Gap: the residuals are those of A6's carrier system, not
  of the displayed 1+1 Lagrangian, and the modes are solved about a background that solves Poisson's equation only
  with rho_b = -N0 (A12:277, :643; FULL:228). Corrected: "The first-order residuals of A6's weak-field carrier system
  (cited as equivalent to the 1+1 reduction), about a uniform background made a solution by subtracting the uniform
  source (rho_b = -N0, an assumption), are derived as derivatives at zero amplitude and solved for plane waves and
  growing modes."
- **#71 (lines 321-324)** "the four-dimensional covariant equations of the action evaluated in Lean on the explicit
  Painleve-Gullstrand Schwarzschild-de Sitter chart". Gap: the domain is 0 < r, 0 < f < 1, off the axis
  (BHS1/Covariant.lean:296, :407): the static exterior only, not the horizon or interior that the PG chart covers.
  Corrected: "... evaluated in Lean on the explicit Painleve-Gullstrand Schwarzschild-de Sitter chart between the
  horizons (0 < f < 1, off the axis), ...".
- **#89 (lines 423-425)** "Cited. The three reductions of the covariant action (static, minisuperspace, 1+1) and the
  black hole's reduced equations in FPC1's block." Gap: as #3. Corrected: "Cited. The three reductions of the
  covariant action (static, minisuperspace, 1+1), the identification of the Jeans step's carrier Lagrangian with the
  1+1 reduction, the screen's linear kernel (computer algebra), and the black hole's reduced equations in FPC1's
  block."

## Unsure

- **#2 (abstract, lines 33-35)**: names "the Jeans relation" among the conclusions of `full_chain`. True of the
  conjunct as a Lean proposition, but its inner hypotheses (uniform-source subtraction, A6's carrier) are unstated;
  the first pass graded the box's equally short "the Jeans relation" (#14) STRONGER. The lead should grade #2 and
  #14 alike.

## Limits

- Compares sentences with Lean statements; proves nothing; numbers, data and gate words are outside.
- Lean read in the working tree; the first pass checked that these files did not change between the note's pin and
  today. BHS1 `Covariant.lean` and `Reduced.lean` were read in the working tree only.
- Quoted lane words (#51, #72, #91, #92) were checked as quotations, not against their lanes' Lean.
- No note, kit or Lean file was edited.
