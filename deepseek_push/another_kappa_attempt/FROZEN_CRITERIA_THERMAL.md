# FROZEN CRITERIA — K5: the thermal-vector derivation of κ = 1/2

Lane `deepseek_push/another_kappa_attempt`, follow-up to `FROZEN_CRITERIA.md` (4f0d5f963a) and
`FROZEN_CRITERIA_FOLLOWUP.md` (432edda782). Written and committed **alone, before any script,
run or number of this sub-lane**. Information only; adopts nothing; changes no gate word;
**κ = 1/2, 5.41 and L\* remain FITTED in the frozen v3s theory**; footings are never pooled.

## Question

The user has asked for κ = 1/2 to be **derived**, not left as a named statistical premise (P-G).
The record's own audit says the frozen v3s action cannot do it: k01 K2 (the FLRW background sees
only Λ_eff; with Λ explicit no equation relates a₀ to Λ) and CFG891 (N_half = N_live = 0 in the
67-row census; a derivation needs a new structure). This sub-lane therefore asks a different
question, frozen here:

> Can the Gaussian, which P-G *posited*, be **derived** from the canonical ensemble at the
> Gibbons–Hawking temperature, and the number ½ then obtained with **no chosen constant**?

## Frozen premises — the Thermal-Vector Principle (TVP)

A **new structure** (not in the v3s action) is stated in full; it contains no number to adjust.

- **TVP-1 (state and shape).** The vacuum acceleration field **A** at a point is a three-component
  canonical degree of freedom whose energy is quadratic in the field (the quadratic part of the
  action is the free-field Hamiltonian; the v3s quadratic term is `−Y = −A²/c⁴`, a mass-type term
  with no other scale). In the de Sitter Gibbs state at the Gibbons–Hawking temperature
  `T_dS = ħ H_Λ / (2π k_B)`, the one-point density of **A** is the maximum-entropy distribution at
  fixed mean energy. (Equivalently: a free field in the de Sitter thermal (Gaussian) state has a
  Gaussian one-point distribution.) *The shape is a theorem given the state; it is no longer an
  extra premise as it was in P-G.*
- **TVP-2 (moment dictionary).** The two scales are the two moments of the same field:
  the thermal acceleration scale `a_T := c k_B T_dS / ħ` is the **mean magnitude**
  `⟨|A|⟩ = a_T`; the MOND scale `a₀` is the **root mean square**
  `√⟨|A|²⟩ = a₀` (the variance scale: `a₀²` is what enters the convention-free vacuum relation
  `ρ_Λ c² = 4 a₀²/G`, k05 S1).
- **TVP-3 (standard GR, no new number).** `T_dS = ħ H_Λ/(2π k_B)`, `H_Λ² = 8π G ρ_Λ/3`,
  `Λ = 8π G ρ_Λ/c²`, three spatial dimensions (`d = 3`).

Nothing else. In particular no κ, no a₀ value, no fitted constant enters TVP-1..3.

## Claimed derivation (to be checked, not assumed)

For an isotropic 3D Gaussian with per-component variance σ²:
`⟨|A|⟩ = √(8/π) σ`, `⟨|A|²⟩ = 3 σ²`, so `√⟨|A|²⟩ / ⟨|A|⟩ = √(3π/8)`.
With TVP-2 and `a_T = c H_Λ/(2π)`:
`a₀ = a_T √(3π/8) = c H_Λ/(2π) √(3π/8) = c H_Λ √(3/(32π))`.
Using `H_Λ² = 8πGρ_Λ/3`: `a₀² = c² (3/(32π)) (8πGρ_Λ/3) = Gρ_Λ c²/4`, so
**a₀ = ½ c √(G ρ_Λ), κ = 1/2 exactly**, with every factor (2π, √π, 3, 8π) supplied by
TVP-1..3; no factor is chosen.

## Checks pre-registered (script `kappa5_thermal_derivation.py`)

Normal run: all V-checks PASS, exit 0. `KAPPA5_MUTATE=1` flips the declared checks, exit 1.

| check | what must be shown |
|---|---|
| V1 | derivation-tree audit: every symbol in the chain is either TVP-1..3 or algebra; **κ and a₀ do not appear on the RHS**; count of free numerical constants = 0 (d = 3 is geometry; 2π GH; 8π Einstein; 3 Friedmann). |
| V2 | max-entropy solution: sympy verifies the Euler–Lagrange equation for `f ∝ exp(−λ |A|²)` (log f linear in the quadratic energy), normalisation, second moment = 3σ², entropy; and the Gibbs/KL inequality `∑ p ln(p/q) ≥ 0` sign? (sympy/exact finite test) showing the Gaussian maximizes S at fixed mean energy while the fixed-mean-magnitude exponential does not satisfy the same variational equation. |
| V3 | Gaussian moments exact: E[R] = √(8/π)σ, E[R²] = 3σ², ratio² = 3π/8; ratio independent of σ (scale invariance), hence of any quantum coth(βħω/2) factor in the variance. |
| V4 | exact landing: sympy `simplify(a_T² R₃² − Gρc²/4) = 0` and `a₀/(c√(Gρ)) − 1/2 = 0`; numeric on canonical (9.360324825e-11) and alt (1.131203541e-10) footings. |
| V5 | independence: κ does not appear in TVP-1..3; the derivation rescales linearly with the thermal scale (a_T → α a_T gives κ → ακ), so the value is fixed by the physical α = 1 and not by a convention. |
| V6 | d-dimensional census d = 1..6 and exponential; only d = 3 hits ½. |
| V7 | rival ensembles/extensions and what they would give: fixed-mean P-ME κ = 2√2/(3√π) = 0.531923; Unruh reading (2π) κ = π = 3.141593; 2D 0.519798; 4D 0.490070. Each is ≠ ½ and would be falsified at ~3 % on a₀. |
| V8 | record guard: k01 K2 statement present (action alone gives outcome 3); CFG891 N_half = 0; so TVP is new structure, honestly labelled CONDITIONAL for the frozen v3s action. |
| V9 | limitation (honesty, no word change): the cubic part of J_x is O(1) at the rms (2/3 · σ/a₀ = 0.385 for σ = a₀/√3); TVP treats the vacuum sector as Gaussian to leading order; a full nonlinear one-point distribution is **not computed** and is logged as the open technical step. |

## Verdict words

- TVP is granted: **`DERIVED-IN-TV COMPLETION`** — κ = 1/2 exact, parameter-free (all V PASS).
- Frozen v3s action: **`CONDITIONAL`**; **κ = 1/2 stays FITTED**; CG891's N_half = 0 and k01 K2 untouched.
- Empirical signature: TVP-PG predicts 0.5000; the fixed-mean rival predicts 0.531923 (z = +0.047 vs
  −0.805 at the record's combined κ = 0.530146 ± 0.037425); |Δz| = 0.853 — **not decidable today**.
- No gate word changes; no footing is pooled; information only.

## MUTATE (declared)

`KAPPA5_MUTATE=1`: (M1) d = 3 → 2 in the moment ratio (V6 fails, 0.519798); (M2) replace the
fixed-energy ensemble by fixed-mean magnitude (V2 variational check fails, κ = 0.531923 ≠ ½);
(M3) replace the GH thermal scale by the Unruh scale 2π a_T (V7/V4 fail, κ = π). Any one of these
must flip its check and make the script exit 1.

## Files (to follow, append-only)

`kappa5_thermal_derivation.py` (+ `.out`, `_MUTATE.out`, `kappa5_results.json`),
`ThermalKappa.lean` (finite Gibbs inequality + max-entropy theorem + landing),
`K5_DERIVATION.md`, README update, `build.sh` update.

## Amendment 2026-12-17 (audit correction; original criteria kept)

The V5 wording "physical α=1" is corrected: Gibbons–Hawking fixes T_dS, not the acceleration
normalisation; α=1 is the separate postulate TVP-T, while Unruh matching gives α=2π -> κ=π.
The final numbering is TVP-1 field (postulate), TVP-T normalisation (postulate), TVP-2 Gaussian
(derived), TVP-3 response-degree reading. Check counts stand; frozen v3s unchanged.
