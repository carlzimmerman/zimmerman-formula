# DRV1 addendum A11: frozen criteria (lane patches, consequence rows, one closure theorem)

Carl's decision (2026-12-10). Written and committed alone before any patch is applied, any row is regraded or any
Lean module is written. Information only: adopts nothing, changes no gate word. kappa = 1/2, X = 5.41 and L* stay
FITTED. Footings never pooled. The status words are A9's (`FROZEN_CRITERIA_A9.md` section 1), unchanged: PROVED,
PROVED-DISCRETE, COMPLETE-WITH-NUMERICS, POSTULATE, FITTED, OPEN. No new word is introduced.

## 1. Patches applied (texts as written by each lane; DRV1 applies them)

- SKY1 (`SKY1_screen_from_the_action/SKY1_SPINE_PATCH.md`, origin 3fa3c90a7c) under
  `CARLS_DECISION_2026-12-10_SKY1_PATCH_APPLY.md` (origin c8d50d668a): S12b's text, MUT2 erratum E2 dropped from
  S12b, S17 unchanged.
- HLT1 (`HLT1_galaxy_background_health/HLT1_SPINE_PATCH.md`, origin 2e5433ad2e) under
  `CARLS_DECISION_2026-12-10_HLT1_PATCH_APPLY.md` (origin a5f477bb53): S14b's non-FRW residual text; SKY1's flagged
  conjugate pair marked closed as ARTEFACT (HLT1 B0).
- SOB1 (`SOB1_sobolev_box/SOB1_SPINE_PATCH.md`, all sections through A2 R2-R4; origins 938ad8e415, d56ba8120e,
  5b3691c459): S2b, S10c-disc, S14b module lists and residual texts.
- BHS1 base, A1 and A2 (`BHS1_black_hole_solution/`, origins d6ea60508f, 33ffaf0771, 1d6de2539c;
  `BHS1_A1_SPINE_PATCH.md`, `BHS1_A2_SPINE_PATCH.md`): new row S18 (static spherical vacuum hole), notes on P14,
  S12d and P16, the open items.
- BHR1 (`BHR1_black_hole_relations/`, origin 27492a4a70 and earlier): consequence rows (section 3).

## 2. Grading (A9 rules, read literally; the reading stated before grading)

- **S12b (P14).** Carl's decision applies SKY1's patch and labels the row PROVED (PARTIAL), a label outside A9's word
  set. A11 records that label in the row and grades the row by A9's rules separately; both counts are reported, and
  the difference is flagged for Carl's decision, not resolved here. A9 rule applied: PROVED needs a Lean continuum
  theorem deriving the step as the scorecard uses it (`DRV1.P14Screen`: g = g_N for r < L*, the law for r >= L*) from
  action (A) with only named postulates and FITTED inputs as hypotheses. COMPLETE-WITH-NUMERICS needs the
  scorecard's code to integrate exactly Lean-stated equations. POSTULATE applies if a physical input that (A) does not
  derive remains. The BHS1 A2 weak family (L* = R a free constant, datum E0 = Phi(R)) is graded under the same rule:
  it qualifies P14 as "derived with FITTED L*" only if (A) forces the screened branch, the weak class and R = L* in
  every system, using no input beyond the FITTED number L*. If any selection (branch, class, where the clock stops)
  is an input, P14 stays POSTULATE and is restated as exactly that input, and the reason is recorded.
- **S2b.** PROVED only if every hypothesis of the cited SOB1 / ELV1 theorems is a named postulate or the whole scope
  of the step's use (3-D field equation on the regions the scorecard uses). R3-H (a lower bound on |grad u|), R4-H
  (C^{1,alpha} / C^2) and non-box domains (R^3 included) are mathematical residuals, not postulates: if any remains,
  S2b stays OPEN with the narrowed residual.
- **S10c-disc.** Continuum PROVED needs Gamma-convergence of the lattice energy to SOB1's continuum functional in
  Lean; otherwise it stays PROVED-DISCRETE (A10).
- **S14b.** Stays OPEN unless H-W, H-R and H-T are discharged for G8b's statements (graded spherical shell, Neumann
  inner face, complex scalars); SOB1's box analogues do not discharge them.
- **S12d.** Graded by A9's rule with the BHS1 notes; P18 is not adopted.
- **P16 (S16).** BHS1 A2's item is information only; S16 stays POSTULATE unless the same test as S12b's passes.
- **New row S18 (BHS1, static spherical vacuum hole: Schwarzschild-de Sitter on a Painleve clock).** Graded by A9's
  rules: the row's content is the reduced EL of (A) in A, B and the tilted clock (sympy) plus Lean algebra
  (`BHS1.Stealth`, `BHS1.Horizons`). A CAS step with no named postulate behind it makes the row OPEN (A9 section 1).
- Counts are reported over the 34 A9 rows and, separately, with S18 (35 rows).

## 3. Consequence rows (not spine rows; not in the counts)

From BHR1, each with the spine postulates it uses cited: C1 r_M = sqrt(GM/a0) (`BHS1.rM_sq`, `BHS1.rM_unit`);
C2 the King-type M-sigma in form B (`BHR1.weight_formB`, `weight_formB_R`, `M_sigma_of_balance`, `rinfl_over_rM_sq`);
C3 T_H(a0) (`BHR1.TH_at_a0`); C4 the 7a Newtonian-limit shift bound for Gaia's dormant black holes. A consequence
row with a Lean certificate is graded PROVED (relative to the postulates it cites); one without is OPEN with that named.
If C4 has no Lean certificate in BHR1, A11 may state it from `DRV1.StaticSphere.newton_limit` (0 <= g - g_N <= a0)
and say so. BHR1.lean is copied byte for byte into the DRV1 library path (`DRV1/BHR1.lean`) so it can be imported;
the copy is disclosed.

## 4. One closure theorem (`DRV1/ChainClosure.lean`)

- One theorem `DRV1.CC.chain_closure`. Hypotheses: exactly the named postulates as the record's Lean structures
  (`DRV1.FormB` with its FITTED fields kappa, X, L*; `DRV1.StaticSphere`; `DRV1.Background`; `DRV1.P14Screen`;
  `DRV1.P16Joint`; any other postulate the conclusions need, named) and every named residual as an explicit hypothesis
  or as an explicit antecedent inside the conjunct it limits (SOB1's R3-H, R4-H; any other found). No hypothesis is
  hidden in a definition.
- Conclusion: the conjunction of the Lean statements of the PROVED rows and of the consequence rows: the spherical law
  nu, a0's value on each footing and its constancy on FRW, the 3-D EL on bounded regions, continuum AQUAL on boxes,
  the Newton / QUMOND solves, the PPN gamma = beta = 1 content, the khronon health pieces, the black-hole row's Lean
  content and C1-C4. Only statements already proved in the imported lane modules, or one-line instances of them.
- Imports: DRV1 modules, ELV1, SOB1, BHS1, and the BHR1 copy. Never ChainCert, never `import Mathlib`.
- `#print axioms DRV1.CC.chain_closure` must be exactly [propext, Classical.choice, Quot.sound]. No sorry.
- MUTATE twin (predicted now): drop the `StaticSphere` hypothesis (P-EL, P-matter, P-regularity) and keep the
  conclusion: the twin must FAIL to elaborate (unknown identifier). A second twin drops `P14Screen`: must FAIL.
- Build: `lake build DRV1.ChainClosure` (lake 5 has no -j option; LEAN_NUM_THREADS=2), peak RSS under 6 GB.
- The hypothesis list is reported in SPINE.md as the boundary of the theory.

## 5. Hygiene

Explicit-path commits; no lakefile commit; ELV1, HLZ1, SOB1, BHS1, BHR1 files read-only; no Carl quotes; MUTATE
predictions written before runs; post-hoc changes in DEPARTURES ## A11; verdict first.
