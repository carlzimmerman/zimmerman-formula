# HIL1 — VERDICT: Hilbert's variation proved in Lean on a chart

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Criteria: `FROZEN_CRITERIA.md`, committed alone first (5f1ef9af0c).

## Word

**HILBERT'S VARIATION PROVED ON THE CHART; STATIONARITY WITHOUT A CITED PREMISE; CERTIFICATE PREMISE DERIVED.**

Fact line of block V: **BHS1 A7's variation class is the zero variation.**

## What Lean proves

Definitions are in `HIL1_Defs.lean` (79 lines, byte-identical to the text type-checked before the freeze). The
Einstein-Hilbert density `LEH = sqrt(-g) (R - 2 Lam)/(4K)` is built from a general inverse-metric field on R^4 with
the record's own expressions for the Christoffel symbols, Ricci tensor and scalar. `dS` is the action difference
S[G + eps dG] - S[G].

| block | theorem | statement |
|---|---|---|
| H1 | `HIL1.first_variation_density` | At every point of the chart: d/d eps of the density at 0 = sqrt(-g) (R_mn - R g_mn/2 + Lam g_mn) dG^mn/(4K) + the divergence of the flux sqrt(-g) (G^bc dGam^a_bc - G^ab dGam^c_cb)/(4K). |
| H2 | `HIL1.hilbert_variation` | For every smooth background with det < 0 on an open set U of R^4 and every smooth symmetric variation with compact support in U: `dS` has derivative `∫ sqrt(-g) (G_mn + Lam g_mn) dG^mn/(4K)` at 0. This is Carroll (4.66) with the Lambda term of (4.65) and the factor 1/(4K), in dimension 4, on a chart. |
| H3 | `HIL1.variation_nontrivial` | On every open U and at every point of it there is an admissible variation that is not zero there. |
| H4 | `HIL1.etaF_background`, `etaF_low`, `etaF_einstein` | Flat known answer: diag(-1, 1, 1, 1) is a background on R^4, and G_mn + Lam g_mn = Lam g_mn. |
| beside | `HIL1.flat_first_variation_ne_zero` | On the flat field with Lam ≠ 0 and K ≠ 0 (not a solution) the first variation is not zero for some admissible variation: the theorem's value is -(Lam/(4K)) ∫ f for a bump f. Not a frozen target; it shows H2 is not an empty statement. |
| V | `HIL1.varOK_trivial`, `HIL1.hilbertIntegrated_zero` | Every field of a `BHS1.A7.VarOK` variation is identically zero, and A7's `HilbertIntegrated` holds for the zero functional. |
| S1 | `HIL1.sds_background` | The hole's inverse metric is an admissible background on `D6 (US M Lam)`. |
| S2 | `HIL1.EinG_sds` | On that domain the lane's `EinG` equals the record's `BHS1.A5.Ein`. |
| S3 | `HIL1.hilbert_sds` | A7's `HilbertIntegrated` equation for the Lean-defined `dS`, for every smooth compactly supported symmetric variation (`VarOKs`). |
| S4 | `HIL1.gravity_first_variation_zero` | With s^2 = 1 that derivative is 0. |
| S5 | `HIL1.total_action_stationary` | With s^2 = 1 and A7's hypotheses on W and F: gravity's `dS` plus the matter action of (A) has derivative 0 at 0 for every `VarOKs` variation of all fields. No cited premise. |
| S | `HIL1.varOKs_nontrivial` | If the chart domain is not empty, `VarOKs` contains a variation with a non-zero metric entry. |
| C1 | `HIL1.RicG_symm` | The Ricci tensor is symmetric on every background. |
| C2 | `HIL1.isELDensity_einstein` | sqrt(-g) (G_mn + Lam g_mn)/(4K) is an Euler-Lagrange density of `dS`: continuous, symmetric, and it gives the derivative for every admissible variation. |
| C3 | `HIL1.elDensity_unique` | Two Euler-Lagrange densities of the same `dS` agree at every point of the chart. |
| C4 | `HIL1.hilbertVariationAll_of_isELDensity` | On GRAVCERT's chart `D6 Uall` (0 < M, 0 ≤ Lam): being an Euler-Lagrange density of `dS` implies GRAVCERT's `HilbertVariationAll`. |
| C5 | `HIL1.GravPremisesA`, `gravity_certified_from_action`, `gravPremisesA_nonempty`, `gravity_certified_from_action_nonvacuous` | A premise structure equal to `GravPremises` with the cited field `hilbert` replaced by "ELgrav is an Euler-Lagrange density of `dS`"; the master theorem's seven blocks hold for it; a model exists on each footing (X = 541/100) and the seven blocks hold for that model. |

The route of H1 and H2 is the textbook one: Jacobi's formula for the determinant, the product rule, the exchange of
the eps-derivative with a coordinate derivative (symmetry of second derivatives), the Palatini identity as a
finite-sum identity (`HIL1.palatini_alg`), metric compatibility in the inverse-metric form (`HIL1.compat`),
integration of a divergence of compact support, and differentiation under the integral with a bound on a compact
window.

## What this changes in the record

- **The certificate.** GRAVCERT's master theorem had one premise taken from the literature (GCW1 showed it only
  named a free field as the Einstein expression). In `GravPremisesA` that field is replaced by a statement about an
  object defined in Lean (the action difference), and C2 and C3 show the statement has exactly one solution on the
  chart. No field of the premise list is a literature citation of Hilbert's variation any more.
- **The black-hole lane.** A7's `VarOK` asks the analytic level (`ContDiff ℝ ⊤`) together with compact support
  inside the chart, so its class holds only the zero variation (block V). A7's integrated theorems are true and say
  nothing beyond that variation. `HIL1_Matter.lean` re-runs A7's matter proofs on the smooth class (proof text
  unchanged apart from the class name and the smoothness level; differences listed in the file) and S3-S5 give the
  integrated statements on that class. A6's pointwise Euler-Lagrange identities and the GRAVCERT master theorem never
  used `VarOK`.
- **The published black-hole note** (DOI 10.5281/zenodo.25096659) describes its admissible variations as smooth
  with compact support and cites the A7 theorems. The Lean file it pins proves those theorems for the zero variation
  only. The note is not edited here. The corrected Lean statements now exist in this lane; whether to issue a new
  version of the note is for Carl to decide.

Proposed text for DRV1's row S18 (not applied; DRV1 owns its spine): *the stealth hole makes the total action of (A)
stationary under every smooth compactly supported variation of all fields on the chart (`HIL1.total_action_stationary`);
Hilbert's variation is proved on the chart (`HIL1.hilbert_variation`), no longer cited; A7's `VarOK` class was the zero
variation (`HIL1.varOK_trivial`).* Whether that changes S18's word is DRV1's call; S18's other residuals (domains,
the horizon chart for the integrated statement) are untouched by this lane.

## Build (run of record)

`bash closure_2026_12_11/HIL1_hilbert_variation/build_hil1.sh <empty folder outside the repository>` builds from
zero compiled files: the record chain (26 modules), then the lane, the axiom report, the twins, the anchors.

- Lean 4.34.0-rc2 (commit 6a10ac8c22be), Mathlib 85e3a25e006c35636f0e53b0e9296caca2685bc0, two threads.
- Record chain: 26 modules, all exit 0. Lane: 13 modules, all exit 0, 0 errors, no `declaration uses sorry` line
  (`HIL1_Alg`, `Defs`, `Calc`, `Joint`, `Pointwise`, `Main`, `Matter`, `SdS`, `RicSym`, `Cert`, `Witness`, `Flat`,
  `Vacuity`). 2,498 lines of Lean in the lane, the axiom report included.
- `HIL1_Axioms.lean`: 43 declarations, 43 on `[propext, Classical.choice, Quot.sound]`, no `sorryAx`
  (`hil1_axioms.out`).
- Source scan: no `sorry`, `axiom`, `native_decide`, `unsafe` or `implemented_by` in code lines.
- Twins: 4 of 4 fail to compile as required (`hil1_twins.out`).
- Anchors: 46 imported record sources, SHA-256 unchanged before and after (`hil1_anchors.out`).
- Peak memory of one module: 6.50 GB. Wall time about ten minutes on a busy machine.
- `hil1_build.out` is the full log.

## Checks by the lead

- **Statements.** Every target read in source against the frozen criteria. H1 and H2 are the frozen statements
  word for word. The eight algebra statements are byte-identical to the interface type-checked before the freeze.
- **Algebra, independently.** `chr_trace`, `compat`, `jacobi_trace`, `palatini_alg`, `ricci_symm_alg` and
  `density_alg` checked numerically on 200 sets of random arrays satisfying the hypotheses: largest residual
  9.1e-13. Dropping the gamma term from the Palatini identity leaves a residual of 10.
- **From zero, twice.** First run without `HIL1_Flat`: 12 lane modules, 41 axiom lines, all standard, twins 4/4,
  anchors unchanged, exit 0. Second run (of record) with it: numbers above.
- **Twins.** T1 (no trace term), T2 (Lambda with the opposite sign), T3 (1/(2K)), T4 (the non-zero variation claimed
  at the analytic level) each fail with a type mismatch in the twin file.
- **The matter copy.** Against A7's file with the class renamed and the level changed, the lines that differ are the
  header, the namespace and `open` lines, the structure line, the statement lines that carry the class name, and one
  proof line (`.of_le (by simp)` for `.of_le le_top`).
- **Hygiene.** No home path, e-mail address, repository address or personal name in the lane (literature citations
  aside).

## Trusted base

Lean 4.34.0-rc2 (kernel), Mathlib 85e3a25e006c, the three standard axioms `propext`, `Classical.choice`,
`Quot.sound`. What a reader must read to trust the statement: `HIL1_Defs.lean` (the density, the action difference,
the two classes), the statements of H1 and H2, and from the record `BHS1.A5.pd` (coordinate partial derivative) and
`BHS1.A6.det4`, `gl`, `Sg` (determinant, cofactor inverse, sqrt(-g)). Two theorems tie the definitions to things
already checked: S2 (on the hole's chart the lane's Einstein expression is the record's, which A5 computes in closed
form) and H4 (flat known answer).

## Departures

- D1. The algebra interface gained two statements after the freeze and before any proof was attempted:
  `ricci_symm_alg` and `density_alg`. The six frozen statements are unchanged.
- D2. `HIL1_Flat.lean` (`flat_first_variation_ne_zero`) was added after H2 compiled, as a content check. No word
  depends on it.
- D3. S5 carries `Continuous W` and `Continuous F`; these are A7's own hypotheses in the theorem it replaces.
- D4. C5's model theorem is stated as an existence with the footing and X = 541/100, stronger than the `Nonempty`
  of the criteria.
- D5. The build script, the axiom-report file and the twins were written by the lead; the proofs by three agents
  (algebra and witnesses; analysis and the main theorem; the black-hole chart and the certificate). The lead removed
  two `#print axioms` lines from `HIL1_Vacuity.lean` and corrected two comment lines in `HIL1_Matter.lean`.
- D6. During development the agents compiled against interface files whose proofs were left out (scratch only). None
  is in the lane; the from-zero build uses the real files only, and the axiom report shows no `sorryAx`.
- D7. The certificate sources are read from GCW1's copy `gravcert_src/` (byte-identical Lean files), because lane
  GRAVCERT's own commits are not on origin.

## Limits

- A chart statement: fixed coordinates on an open set of R^4, dimension 4, the inverse metric as the varied field,
  symmetric variations, smooth with compact support inside the chart. No atlas, no boundary term, no statement about
  the value of the action; `dS` is a difference.
- "Certificate premise derived" concerns the Hilbert field only. The certificate stays conditional on the rest of
  its premise list (the FPC1 premises and the action's reductions), and its model uses placeholder numbers.
- A proof in Lean is not evidence about nature. The gate card (10 PASS, 4 FAIL, 2 NOT DECIDED, 1 NO-GO) and the
  DRV1 counts are untouched.
- Nobody outside this project has rebuilt it yet.
