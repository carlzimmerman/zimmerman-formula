# BHS1 A11 — RESULT: A7's variation class

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled. Criteria: `FROZEN_CRITERIA_A11.md` (local e6a546d7b5, origin 16190f88f1), committed alone first.

## Word

**VACUOUS, REPAIRED — S18 results HOLD.** The record's class `BHS1.A7.VarOK` (and its A9 copy `BHS1H.A7.VarOK`)
contains only the zero variation. The repair is the smoothness level of four fields. With it, every A7 and A9
statement compiles unchanged, and the class, the premise and the main theorems have explicit non-zero members.

The flag was not new: HIL1 (`HIL1.varOK_trivial`, origin aaad9fd41d) and NVA1 (`NVA1.D.varOKH_trivial`, origin
ec31830188) had already proved it. A11 re-proves it on the lane's own files. It also repairs the classes in copies that
keep what HIL1 dropped: A7's cited premise `HilbertIntegrated`, `stealth_stationary` and `stealth_action_stationary`,
and A9's `stationary_on_wide_domain`.

## Which field forces zero

`cG`, `cT`, `cP` and `cl` ask `ContDiff ℝ ⊤`. In the pinned Mathlib `⊤` is the analytic level (`ω`); smooth is `∞`.
`hKD` (support inside `D6 (US ..)`) keeps every support away from the origin, where sin(theta) = 0. An analytic
function on R^4 that vanishes near one point is zero everywhere (identity theorem, `analytic_field_zero`). Compactness
(`hK`) is not needed for this.

## What Lean proves (`BHS1/R/Witness.lean`, namespace `BHS1.A11`)

| item | theorem | statement |
|---|---|---|
| V1 | `old_varOK_zero` | every field of a `BHS1.A7.VarOK` variation is identically zero |
| V2 | `oldH_varOK_zero` | the same for the A9 copy `BHS1H.A7.VarOK` |
| V3 | `old_premise_zero`, `oldH_premise_zero` | the record's `HilbertIntegrated` holds for the zero functional AND for the point evaluation δ ↦ δG^00(x0): the premise constrains nothing |
| R | `BHS1/R/Stationary.lean` (`BHS1R.A7`), `BHS1/RH/Stationary.lean` (`BHS1RH.A7`), `BHS1/RH/Interior.lean` (`BHS1RH.A9`) | copies with the four fields and three helper lemmas at `∞`; all theorems of the source files compile with statements unchanged |
| W1 | `varOK_nonvacuous` | at every point x0 of `D6 (US M Lam)` there is a repaired-admissible variation with δG^00(x0) = 1 and δT(x0) = 1, δG symmetric |
| W2 | `varOK_nonvacuous_wide` | the same on the wide domain r > 0, f < 1 |
| W3 | `chart_point`, `horizon_point`, `interior_point` | (0, 4, pi/2, 0) between the horizons; (0, 2, pi/2, 0) on the horizon (f = 0); (0, 1, pi/2, 0) inside (f < 0); M = 1, Lam = 0 |
| W4 | `new_premise_rejects_eval` | the repaired premise does NOT hold for the evaluation functional that V3 shows the old premise accepts |
| W5 | `a7r_hypotheses_inhabited`, `a9r_hypotheses_inhabited` | one explicit tuple (s = 1, M = 1, Lam = 0, W = F = 0, the zero functional, which satisfies the repaired premise because Ein = 0 on the hole, the W1/W2 variation) meets every hypothesis of `BHS1R.A7.stealth_action_stationary` and of `BHS1RH.A9.stationary_on_wide_domain`; their conclusions are produced for a variation non-zero at r = 4, and at the horizon point r = 2 |
| S1, S1H | `hilbertVariation_inhabited`, `hilbertVariationH_inhabited` | A6's `HilbertVariation` has a member |
| S2, S2H, S2' | `covariantELForm_inhabited`, `covariantELFormH_inhabited`, `covariantELForm_false_fails` | A5's `CovariantELForm` holds with SolvesA := True and fails with SolvesA := False on the hole |
| S3 | `palais_inhabited` | A4's `PalaisStaticSpherical` has a member |
| S4 | `dom_inhabited` | A4's `Dom 1 0 4` |
| S5 | `a10_instance` | A10's hypotheses (0 < M, 2M < r) are met at M = 1, r = 4, and `kruskal_UV` applies |

The scan (`bhs1_a11_scan.out`) found the analytic level only in the two `VarOK` copies (and their three helper lemmas).
It found no other hypothesis-shaped definition in `BHS1/` beyond those listed; `SolvesA` is a conclusion, and `Jet` and
`Var` are data. This agrees with NVA1's SC1 scan.

S2 and S3 are named premises about an abstract `SolvesA`. Being inhabited means they are not empty. It does not mean
they say anything about curvature. That was already stated in A5 and A4, and A11 does not change it.

## Checks

- Diff audit (`bhs1_a11_diff.py` -> `.out`, `.json`): 56 changed lines across the three copies, all of them the
  allowed kinds (namespace, import, open, the level `⊤` -> `∞`, `le_top` -> `(by simp)` for `1 ≤ ∞`, the header
  comment). 0 unexpected, exit 0.
- Build from scratch (oleans of `BHS1/R`, `BHS1/RH` removed): `lake build BHS1.R.Witness` exits 0 and builds 4 modules
  (R.Stationary 13 s, RH.Stationary 13 s, RH.Interior 3.2 s, R.Witness 3.2 s); 22.1 s wall (`bhs1_a11_build.out`).
- Memory: lake's peak memory footprint is 0.36 GB, but the maximum resident set size is 6.33 GB. That is above the
  6 GB line. Almost all of it is the memory-mapped Mathlib `.olean` files that every `import Mathlib` module maps: A10's
  `Bifurcation.lean`, which imports only Mathlib, shows 5.82 GB on the same measure, and NVA1 and FEQ1 recorded 6.54 GB
  and 6.53 GB. A9 and A10 recorded only the footprint line. **Departure D1:** the literal RSS line is exceeded by
  0.33 GB on this measure. No swap was used.
- Axioms (`BHS1_A11_Axioms.lean` -> `bhs1_a11_axioms.out`): 35 of 35 on `[propext, Classical.choice, Quot.sound]`.
  That covers every A11 theorem plus the repaired `div_integral_zero`, `matter_first_variation_zero`,
  `stealth_stationary`, `action_hasDeriv`, `stealth_action_stationary` (both copies), `stationary_on_wide_domain`,
  `stealth_at_horizon` and `stealth_inside`. No `sorry` in any A11 file.
- MUTATE (`BHS1_A11_MUTATE.lean` -> `bhs1_a11_mutate_lean.out`), exit 1:
  - M1 (W1 with the record's class) fails with `hfd : ContDiff ℝ ∞ f` where `ContDiff ℝ ω` is expected, which is
    exactly the defect;
  - M2 (W4 for the record's premise) fails because no variation of the record's class can be fed to it.
- lakefile.toml re-read. No edit was needed, because `BHS1.R.*` and `BHS1.RH.*` sit under the `BHS1` root. It was not
  committed.

## What this changes for S18 and A6–A10

- A6 (pointwise Euler-Lagrange identities, `HilbertVariation`) and A5 never used `VarOK`, so they are unchanged.
- A7: the matter integration by parts (D41), the interchange and the main theorem now hold for every smooth compactly
  supported variation (`BHS1R.A7.*`). Before A11 they held only for the zero variation.
- A8: the (4.66) locator text is unchanged. As a Lean premise the record's `HilbertIntegrated` was empty (V3). The
  repaired one is not (W4). HIL1 separately proves the repaired form for a Lean-defined gravity action (`HIL1.hilbert_sds`,
  on HIL1's own class `VarOKs`, which is the same as `BHS1R.A7.VarOK` field for field).
- A9: `BHS1RH.A9.stationary_on_wide_domain` holds on the repaired class through the horizon. BHW1
  (`BHW1.wide_total_stationary`) proves the same through FEQ1 without the cited premise.
- A10 has no class-type hypotheses (S5).
- So S18-chart's "PROVED modulo Carroll (4.66)" was, in the pinned Lean, a statement about the zero variation. With the
  repair it means what its text says. The results hold; none weakens.

## BHN1 overstates (erratum draft, not published)

BHN1 (DOI 10.5281/zenodo.25096659) says in its abstract that the stealth hole makes (A) stationary "under every
smooth variation of all fields with compact support in the chart domain". Its section "D41 proved" defines an
admissible variation (`Var`, `VarOK`) as a family of smooth (C^∞) fields. The Lean file it pins (`BHS1/Stationary.lean`, blob
431771179b) asks the analytic level, under which the class holds only the zero variation. So the pinned theorems prove
the stated result only for the zero variation, and the cited premise `HilbertIntegrated` constrains nothing.

Draft paragraph:

> *Erratum.* In the Lean file pinned by this note (`BHS1/Stationary.lean`), the class of admissible variations
> `VarOK` requires `ContDiff ℝ ⊤` of each field. In the pinned Mathlib this is real-analyticity, not C^∞. An analytic
> field with compact support inside the chart vanishes identically, so the pinned theorems `stealth_action_stationary`
> and `HilbertIntegrated` hold only for the zero variation, and the note's description of `VarOK` as "smooth (C^∞)"
> does not match the file. The class has since been restated at C^∞ (`ContDiff ℝ ∞`) with no other change. Every
> statement of the note then compiles unchanged, and a non-zero admissible variation is exhibited
> (`BHS1.A11.varOK_nonvacuous`, `a7r_hypotheses_inhabited`; repository record BHS1 A11). Hilbert's variation is now
> also proved in Lean on the chart (lane HIL1), so the cited premise can be replaced by a theorem. The result stated
> in the note holds as written. Only the Lean evidence pinned with it was weaker than described.

Whether to issue a new version of BHN1 is Carl's decision in the lead chat. Nothing was published, and the BHN1 kit was
not touched.

## Limits

- One chart each (between the horizons; the wide chart r > 0, f < 1), off the axis.
- r = 0, the axis and the bifurcation sphere are excluded.
- The P = 0 stealth configuration only. No stability claim.
- "Weakest repair" is read as the smallest change to the structure. That A7's proofs need at least C^2 is read from the
  proofs (`pd_smooth` is applied to first derivatives). No class below `∞` was tried.
- Files: no file in `BHS1/*.lean`, `BHS1/H/*.lean`, BHN1, HIL1, NVA1, BHW1 or DRV1 was edited. The patch for DRV1 is
  `BHS1_A11_S18_PATCH.md`, not applied.
