# K14 — derivation-logic closure: integrated TVP theorem, full integer-`c` Lean closure, acyclic audit

Lane `deepseek_push/another_kappa_attempt`. Charter `FROZEN_CRITERIA_K14.md` committed alone
(`0c4d3e56fa`). Script `kappa14_logic_audit.py` **6/6 PASS** (exit 0); MUTATE
(`KAPPA14_MUTATE=1`, TVP-1 relabelled `derived` with no evidence) **3/6**, L2/L4/L5 fail as
declared (exit 1). No new physics parameter; no frozen v3s gate word moves.

**Verdict: `LOGIC-CLOSED`.** The conditional derivation chain is now one explicit, acyclic
structure with all algebraic steps Lean-certified: **59 theorems in 10 libraries**, all axiom
captures clean (`[propext, Classical.choice, Quot.sound]`), `sorryAx` 0.

## 1 · New integrated Lean theorem `TVPCompletion` (10th library, 4 theorems)

`TVPCompletion.lean` packages the full chain with explicit hypotheses:

- `hFriedmann : H_Lambda = sqrt(8 π G ρ_Λ / 3)` — standard GR Friedmann/de Sitter relation
  (an explicit hypothesis, not hidden inside algebra);
- `hTVPT : a_T = c H_Lambda / (2 π)` — the TVP-T normalisation postulate;
- `hTVP3 : a0 = a_T * (sqrt 3 / sqrt(8 / π))` — the TVP-3 dictionary reading, written with the
  Gaussian rms and mean certified from the radial integrals in `AnotherKappa`; the proof joins
  them with `gauss_rms_over_mean` (= sqrt(3 π / 8));
- `hG : 0 < G`, `hrho : 0 < rho`.

Theorems:

| theorem | statement |
|---|---|
| `tvp_completion_landing` | `a0 = (1/2) c sqrt(G ρ_Λ)` |
| `tvp_completion_kappa_half` | `a0 / (c sqrt(G ρ_Λ)) = 1/2` (with `0 < c`) |
| `tvp_completion_alpha` | general `a_T = α c H/(2π)` gives `a0 = (α/2) c sqrt(G ρ_Λ)` |
| `tvp_completion_alpha_half_iff` | `α/2 = 1/2 ↔ α = 1` |

`lake build TVPCompletion` exit 0; `lake env lean` axioms capture clean; `sorryAx` 0.

## 2 · Full integer-`c` Lean closure (`TemperatureKappa` now 18 theorems)

Added c=4,5,6 to the exact K12 sequence:

- `temp_c4_sq`: `κ4² = (1377424/1665075)/π`;
- `temp_c5_sq`: `κ5² = (318588352/386869561)/π`;
- `temp_c6_sq`: `κ6² = (106750976/130086675)/π`;
- each with `temp_c4/c5/c6_gt_half` and `temp_c4/c5/c6_ne_half`: `4r_c > 16/5`, so
  `κ_c > 1/2` and equality to `1/2` would force `π = 4r_c > 16/5`, contradicting
  `π < 16/5` (proved in Lean from the Mathlib `π < 3.15` bound).

Together with `FullJxKappa` (c=3), all exact integer values c=1..6 in K12 are now Lean-certified
for squares, `>1/2`, and non-hit of `1/2`.

## 3 · Acyclic derivation DAG (L2) and capture audit (L3)

The manifest in `kappa14_logic_audit.py` has seven nodes:

| node | status | dependencies | evidence |
|---|---|---|---|
| TVP-1 | **postulate** | — | none (structural input) |
| TVP-2_maxent | derived | TVP-1 | `kappa5_thermal_derivation.py`, Lean `maxent_finset`, `maxent_finset_eq` |
| Gaussian_moments | derived | TVP-2_maxent | Lean `gauss_radial_moment_one`, `gauss_radial_moment_two`, `gauss_mean_abs`, `gauss_mean_sq`, `gauss_rms_over_mean` |
| TVP-T | **postulate** | TVP-1 | none (normalisation input) |
| Friedmann | **standard-GR** | — | none (explicit hypothesis) |
| TVP-3_reading | **reading** | Gaussian_moments | `kappa7_dictionary.py`, Lean `degree_selection_only_one_two` |
| Landing | derived | TVP-T, Friedmann, TVP-3_reading, Gaussian_moments | `tvp_completion_landing`, `tvp_completion_kappa_half`, `tvp_completion_alpha`, `tvp_completion_alpha_half_iff`, `thermal_kappa` |

Topological order: `Friedmann, TVP-1, TVP-2_maxent, Gaussian_moments, TVP-3_reading, TVP-T,
Landing` — acyclic; exactly two postulates, one reading, one standard-GR hypothesis; every
derived node has resolvable Lean/script evidence; no node claims TVP-1 is derived.

Capture audit: AnotherKappa 12, AnotherKappaFollowup 2, ThermalKappa 8, ClosureKappa 3,
DictionaryKappa 3, RobustKappa 3, TVPTKappa 3, FullJxKappa 3, TemperatureKappa 18,
TVPCompletion 4 = **59 theorems / 10 libraries**; every capture built successfully, allowed
axioms only, `sorryAx` 0; every DAG evidence theorem exists in its capture.

## 4 · Wording audit (L4)

`kappa14_logic_audit.py` confirms the canonical conditional status remains in the owner decision,
flagship and README: “TVP COMPLETION: κ = 1/2 DERIVED given TVP-1, TVP-T and TVP-3”,
“frozen v3s: κ = 1/2 FITTED (unchanged)”, “no v3s gate word moves; footings are never pooled”.
The manifest has exactly the two postulates TVP-1, TVP-T and one physical reading TVP-3; no node
claims TVP-1 derived.

## 5 · What is and is not certified

**Certified in Lean:** the algebraic chain from the stated hypotheses to `a0 = ½ c√(Gρ_Λ)`;
the 3D Gaussian radial moments and ratio; the finite Gibbs/max-entropy core; all exact
integer-c temperature-family values c=1..6 and their non-hits; the full-Jx non-hit; the
leading asymptotic coefficient sign; all candidate-dictionary non-hits. **Named non-Lean
inputs:** the physical measure selecting TVP-1, the physical reading TVP-3, the normalisation
postulate TVP-T, the standard-GR Friedmann relation, and the continuum variational step of
the maximum-entropy argument. No continuum variational theorem is newly formalised; this
boundary is stated in the charter and note.

## 6 · Files and reproducibility

- `FROZEN_CRITERIA_K14.md` (`0c4d3e56fa`).
- `kappa14_logic_audit.py`, `.out`, `_MUTATE.out`, `kappa14_results.json`,
  `kappa14_results_MUTATE.json`.
- `TVPCompletion.lean`, `TVPCompletion_build.out`, `TVPCompletion_axioms.out`; installed copy and
  10th `[[lean_lib]]` entry in `fable_independent_2026/lean_2026/lakefile.toml`.
- `TemperatureKappa.lean` extended to 18 theorems; build/axioms captures refreshed.
- `build.sh` updated to run K14 normal/MUTATE and the TVPCompletion build/axioms.

## Addendum 2026-12-17 (Claude review F2/F4, post-K15/K16)

- **F2 (description).** This K14 file records the *declared* DAG table inside
  `kappa14_logic_audit.py`. The audit proves that the declared table is acyclic and that every
  evidence item it names exists; it is not an independent check against Lean's dependency
  graph. The `TVPCompletion` hypotheses have since been strengthened: `hTVP3` is stated as
  `a0 = aT * (sqrt 3 / sqrt (8 / pi))` and the landing rewrites with
  `gauss_rms_over_mean`, so the Gaussian-moments dependency is now real in Lean.
- **F4 (count).** The Lean count is a count of `#print axioms` lines. The current full
  inventory (after K15/K16 and the K16 scaled chi-3 closure) is **77 captured theorems in 12
  libraries**; one additional public theorem (`pi_lt_16_5`) is not printed, and four private
  helper lemmas exist.
