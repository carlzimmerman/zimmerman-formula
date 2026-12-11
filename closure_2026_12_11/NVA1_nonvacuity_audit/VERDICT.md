# NVA1 — VERDICT: non-vacuity audit of the Lean record behind the derivation spine

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Criteria: `FROZEN_CRITERIA.md` with `NVA1_INPUT_LIST.txt`, committed alone first (0c75584bd9).

## Word

**FURTHER DEFECTS FOUND: 25** (2 on the spine's list, 23 found by the whole-record scan). The theorems outside
`BHS1/Stationary.lean` that are DEGENERATE sit in three places:

1. `ELV1.D3.MorawetzIntegration` (on the spine's list; row S14b). The class it quantifies over holds only the zero
   wave.
2. `DRV1.coeff2_zero` (on the list; row S12d). Its hypothesis forces all three coefficients to zero, and the
   post-Newtonian ansatz it was written for never meets it.
3. `BHS1H.A7.VarOK` (found by the whole-record scan; not cited by name in the spine): the copy of BHS1 A7's class in
   `BHS1/H/Stationary.lean`. Its 22 theorems and `BHS1H.A9.stationary_on_wide_domain` hold only for the zero variation.

No theorem is EMPTY. NOT DECIDED: 2 of 298 listed names (both are naming patterns of the spine, not declarations);
3 scan candidates outside the list. CONDITIONAL ON AN OPEN ITEM: 1 (`SOB1.Box.LiebermanC1`; row S2b states it).

Beside the word:

- **Controls came out as known.** The 22 theorems of `BHS1/Stationary.lean` that take `VarOK` are DEGENERATE by a
  Lean proof; `HIL1.hilbert_variation`, `HIL1.total_action_stationary` and `HIL1.gravity_certified_from_action` are
  WITNESSED with an explicit non-zero variation on a non-empty chart; the GRAVCERT and FPC1 master theorems are
  WITNESSED on models built in Lean.
- **One restricted class** (not DEGENERATE by the frozen definition, reported because it bears on three rows):
  `DRV1.Background` asks a(t) > 0 at every real time. Two parts proved independently that it has no member with
  baryons and rho_L >= 0 (`NVA1.A2.empty_bg_matter_lambda`, `NVA1.B.empty_background_with_matter_and_nonneg_lambda`).
  The record already knows the fact: DRV1 DEPARTURES D7 says it in prose, and FPC1 A13 proved it for its own
  structure (`FPC1A13.no_global_matter_nonnegLambda`) and moved the background to an interval, which is what the
  full chain and the gravity certificate use. Rows S1, S13a and S13c still cite the all-time structure.
- **ROW TEXT TO CHECK** (the frozen flag): 0. Flags for DRV1 that the frozen flag does not cover are in
  `NVA1_SPINE_PATCH.md`.

## The three defects

### 1. `ELV1.D3.MorawetzIntegration` (ELV1/Morawetz4.lean)

The Prop bounds the spacetime integral of the Morawetz bulk by C times the initial energy, for every C^2 solution of
A psi_tt = B Laplacian psi such that **one** compact set contains the spatial support **at every time t**. A wave
that does not vanish cannot stay inside a fixed compact set for all time. Lean: `NVA1.C.degenerate_MorawetzIntegration_class`
(for A, B > 0 every such psi is 0), from the record's own lemmas: on a set of fixed size the smoothed bulk is at least
c0 times the energy density, so 2 c0 E T <= 2 max(2, 5A/B) E for every T, hence E = 0. Consequences proved: the
bound holds with every constant, including C = -1 and C = 0 (`…_any_C`, `…_negC`, `…_trivial`); the class does hold
psi = 0 (`MorawetzIntegration_class_has_zero`).

What this touches: ELV1 A4 (on origin at 4a672b6a9d, after this lane's list was frozen) proves this Prop
(`ELV1.D3.morawetzIntegration_proved`) and carries the word MORAWETZ PROVED (Minkowski). The proof is valid; the
statement it proves says nothing about any wave but zero. `ELV1_SPINE_PATCH_5.md` (not applied) would mark the
integrated decay as proved in row S14b. The comment above the definition says "compact spatial support on [0, T]";
the formal text says every t. A statement with content lets the compact set depend on T (support for t in [0, T]),
or assumes finite energy; the record's energy identity and conservation lemmas need the support only near each time
and are not affected.

### 2. `DRV1.coeff2_zero` (DRV1/PNDerive.lean)

Hypothesis: exp(u(e)) (e^2 C2 + e^3 C3 + e^4 C4) = 0 for every small e != 0. Conclusion: C2 = 0. Lean:
`NVA1.B.degenerate_coeff2_zero` (the hypothesis gives C2 = C3 = C4 = 0) and
`NVA1.B.degenerate_coeff2_zero_on_ansatz` (on the post-Newtonian ansatz at the row's solution the e^3 coefficient is
m^3 (alpha - 2)^2/(2 r^3), not zero, so the hypothesis is never met there). The lemma is true and unused:
`beta_from_action` and `beta_one` take the order-e^2 equations directly. Row S12d cites it; nothing else in the row
depends on it.

### 3. `BHS1H.A7.VarOK` (BHS1/H/Stationary.lean, BHS1/H/Interior.lean)

Same text as BHS1 A7's class: `ContDiff ℝ ⊤` (the analytic level) with compact support in the chart. Lean:
`NVA1.D.varOKH_trivial`. HIL1 repaired the integrated statements on the chart between the horizons; the wide-domain
statement `BHS1H.A9.stationary_on_wide_domain` (through the horizon and the interior) has no repaired counterpart
yet. Pointwise results on the wide domain do not use the class.

## Tallies

| part | names | NO HYPOTHESES | PARAMETERS ONLY | WITNESSED | DEGENERATE | CONDITIONAL | NOT DECIDED | not a theorem |
|---|---|---|---|---|---|---|---|---|
| A1 (law, Newton, scale, form B, static sphere, field) | 72 | 8 | 32 | 28 | 0 | 0 | 0 | 4 |
| A2 (phantom, lensing, solar, split, background, discs, screens) | 55 | 7 | 17 | 31 | 0 | 0 | 0 | 0 |
| B (post-Newtonian, cosmology, perturbations, health, chain) | 109 | 37 | 40 | 31 | 1 | 0 | 0 | 0 |
| C (calculus of variations and PDE: ELV1, ELV2, SOB1) | 51 | 1 | 6 | 40 | 1 | 1 | 2 | 0 |
| D list (black hole, held clock; one module expanded to its 8 theorems) | 11 | 4 | 12 | 2 | 0 | 0 | 0 | 0 |
| D controls (BHS1/Stationary.lean, HIL1, masters) | 70 rows | 7 | 3 | 38 | 22 | 0 | 0 | 0 |

In B, 14 of the NO HYPOTHESES rows are namespaces or naming patterns of the spine, not statements. Scans: SC1 over
856 Lean files found the rigid analytic-level class only in the two `VarOK` copies and the one theorem that uses the
second; every other use of the top of the scale is a conclusion, a Mathlib bump-function index (the smooth level) or
a twin built to fail. SC4: 30 candidates satisfiable in Lean; 26 theorems whose conclusion is `False` by design
(no-gos and twins); no new contradiction.

Other things the parts noted, none a verdict: `P16Joint.lensing_inside` is algebra under `if True`;
`Hierarchy.cold_moments_frozen` holds because its clock velocity is defined as 0; `Disc.phantom_negative_iff`
hard-codes the vacuum terms; `StaticSphere.pointMass` has zero density (the lane built spheres with matter);
`SOB1.Box.CutFam` had no model in the record (one is built here).

## Build (run of record)

`build_nva1.py`, run by the lead into an empty folder outside the repository, with the record's own build folder
taken off the search path (only Mathlib and its dependencies are pre-compiled). Lean 4.34.0-rc2, Mathlib
85e3a25e006c.

- 133 record modules of the import closure and the lane's 14 modules, each compiled from source, one Lean process
  at a time: every one exit 0 (`nva1_build.out`). Lane Lean: 3,488 lines.
- Axioms (`nva1_axioms.out`): all 570 theorems under the namespace `NVA1`, listed by a Lean command that walks the
  environment: `[propext, Classical.choice, Quot.sound]` or fewer; none non-standard; no `sorryAx`. The report runs
  once per lane module and is merged by name, because two record modules (`BHR1` and `DRV1.BHR1`) declare the same
  name and cannot be imported into one file.
- Source scan: 0 code lines with `sorry`, `admit`, `axiom`, `native_decide`, `unsafe`, `implemented_by`.
- Twins: 5 of 5 fail to compile, each with an error inside the twin file (`nva1_twins.out`).
- Anchors: the 133 record sources have the same SHA-256 before and after (`nva1_anchors.out`).
- Wall time 473 s; peak resident memory 6.54 GB.
- Two earlier runs stopped on the build script, not on a proof: the lane's modules were compiled in alphabetical
  instead of import order (run 1), and the axiom report imported all lane modules into one file (run 2, after all
  147 modules had compiled with exit 0). This is the third run, from an empty folder.

## Checks by the lead

- Each defect read against the class definition in the record's source and against the lane's Lean statement
  (sections above), and compiled in the run of record.
- Seeded sample (seed 20261211) of 30 table rows read; ten of their witnesses read in Lean: each applies the theorem
  it is filed under to explicit arguments, with non-constant functions where a class is quantified.
- Mechanical cross-check over all 280 PARAMETERS ONLY and WITNESSED rows: the witness's Lean text names the
  theorem it is filed under in 274; the other six are three structure rows (witnessed by a model) and three names
  ending in a prime that the pattern does not match.
- Sources: the 133 record sources in the import closure are byte-identical to origin/main at f265cfd88a
  (`git show` against the working file, one by one).
- Twins: one per part, each a non-triviality statement with the witness replaced by zero; all fail to compile.

## Departures

- D1. The frozen flag ROW TEXT TO CHECK was tied to CONDITIONAL entries and so catches none of the findings. The
  findings are reported under the frozen words where they fit (DEGENERATE) and beside the word where they do not
  (the restricted background class). The patch file lists the rows concerned.
- D2. The input list holds some names that are not declarations (naming patterns such as `FormB.x`, namespaces);
  they are recorded as such. Part D graded the eight theorems of the module `BHS1.Stiff` separately.
- D3. Parts could not compare sources with origin (no git in their brief); the lead did (above).
- D4. `ELV1.D3.morawetzIntegration_proved` and the ELV1 A4 files entered the record after the list was frozen; they
  are covered because the Prop they prove is on the list.
- D5. Record modules without a compiled file, or with one older than its source, were compiled from source by the
  parts into scratch; the run of record compiles everything from source.

## Limits

- A witness shows a theorem is not empty. It does not show the hypotheses describe nature, nor that the theorem is
  what the spine's prose claims.
- The list is what the spine cites by name; lemmas used internally are covered through the theorems that use them.
  The whole-record scans were for the analytic-level trap and contradictory pairs only.
- No spine word, gate word or count is changed here. The gate card (10 PASS, 4 FAIL, 2 NOT DECIDED, 1 NO-GO) is
  untouched.
