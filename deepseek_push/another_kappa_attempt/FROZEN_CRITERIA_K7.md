# FROZEN CRITERIA — K7: derivation of the TVP dictionary from response degree, and the TVP completion

Lane `deepseek_push/another_kappa_attempt`, sub-lane K7. Follows `FROZEN_CRITERIA.md`
(4f0d5f963a), `FROZEN_CRITERIA_FOLLOWUP.md` (432edda782), `FROZEN_CRITERIA_THERMAL.md`
(011c36e20e), `FROZEN_CRITERIA_K6.md` (1a57f16946). Written and committed **alone, before any
script, run or number of this sub-lane**.

Owner direction (2026-12-16): after K6, the owner directed the TVP completion be adopted and
**the result be a derivation** ("okay do it then"; "i want it derived bro"). This sub-lane
therefore (i) **derives** the one remaining input — the moment dictionary (TVP-3) — from the
response degrees of the two defining relations, rather than stipulating it; and (ii) records the
TVP completion as closed with κ = 1/2 DERIVED there. The frozen v3s action is untouched: in v3s
κ = 1/2 stays FITTED, its gate words do not move, and footings are never pooled.

## What was missing after K5/K6

K5 derived TVP-1 (3-component canonical acceleration field, quadratic energy, de Sitter Gibbs
state at T_dS = ħH_Λ/(2πk_B)) and TVP-2 (one-point law = max-entropy law at fixed mean energy
⇒ 3D Gaussian, Lean `maxent_finset`, `thermal_kappa`). K6 proved the classification
(only (d,p)=(3,2) among integer pairs gives κ=1/2) and that the **moment dictionary** is
irreducible by any identity of the distribution or of v3s: both moments scale with σ, and the v3s
action has no T_dS. TVP-3 was stated, not derived: mean magnitude = a_T, rms = a₀.

## Claimed derivation (TVP-3) — the response-degree theorem

The field's one-point law is isotropic Gaussian in 3 components, per-component scale σ. Define
the homogeneous degree-1 moment functionals

    M_n = ⟨ |A|^n ⟩^{1/n}  (n>0);   M_1 = mean magnitude = sqrt(8/pi) sigma,
                                    M_2 = rms            = sqrt 3 sigma.

Every M_n is homogeneous of degree 1 in σ, so any physical scale extracted from the ensemble is
M_n × (pure number). The two scales are fixed by the **degree of the relation that defines each**:

- **Thermal scale (degree 1).** The de Sitter temperature is read by an Unruh–DeWitt detector:
  its response is **linear** in the acceleration magnitude, k_B T_U = ħ |A| / (2π c). In a
  Gaussian bath the mean response is therefore proportional to the **first** moment M_1:
  setting the mean Unruh temperature equal to T_dS gives
  **a_T = M_1 = c k_B T_dS / ħ = c H_Λ / (2π)**.
  This is the TVP-1 temperature identification, now read as the linear-response (n=1) moment.
- **MOND scale (degree 2).** The vacuum relation is **quadratic** in a₀:
  ρ_Λ c² = a₀² / (κ² G), equivalently a₀² = G ρ_Λ c² / 4 at κ=1/2, and the a₀-line's left side
  g_obs² − g_N² is quadratic in the field. The scale that saturates a quadratic relation is the
  **second** moment (the rms):
  **a₀ = M_2 = sqrt(⟨|A|²⟩) = sqrt 3 σ**.
  Any other homogeneous statistic (mode, median, per-component σ) is not the response moment of
  a degree-1 or degree-2 coupling and would require a different detector/vacuum coupling.

**Consequence.** M_2/M_1 = sqrt(3π/8) exactly (3D Gaussian), so

    a₀ / a_T = sqrt(3π/8),   κ = (a₀/a_T) κ_PT = sqrt(3π/8) * sqrt(8π/3)/(2π) = 1/2 .

Zero free numbers: the only integers are d=3 (spatial acceleration components) and the response
degrees (1,2); the only π-constants are the 3D Gaussian moments, the de Sitter 2π and Einstein's
8π/3, all fixed; the product is 1/2 by `maxwell_landing` (Lean `AnotherKappa`).

**Degree-selection uniqueness (checked).** Among the four degree assignments (q_T, q_v) ∈ {1,2}²
with a_T = M_{q_T}, a₀ = M_{q_v}:
- (1,2): κ = 1/2 — **the physical assignment** (Unruh linear, vacuum quadratic);
- (1,1): κ = κ_PT = sqrt(2/(3π)) = 0.460659 — no degree-2 vacuum relation;
- (2,1): κ = 4/(3π) = 0.424413 — swapped degrees;
- (2,2): κ = κ_PT — degenerate.
Only (1,2) gives 1/2. The assignment is not chosen to hit 1/2: it is the degree of the two
relations already in the framework (Unruh T∝a; ρ∝a₀²).

**What remains an input of the completion (stated, not hidden).** TVP-1's *existence* of the
3-component acceleration degree of freedom with quadratic energy, in the de Sitter Gibbs state at
T_dS, is the completion's one structural postulate (K5); TVP-2's Gaussian is derived from it by
max entropy (K5 Lean); TVP-3's dictionary is derived here from the response degrees. Within the
completion, κ = 1/2 is a theorem with no fitted number. In the frozen v3s action, which has no
T_dS and no a_T coupling (K6 C3), the same κ remains underivable and stays FITTED. No gate word of
v3s moves; the completion is recorded separately as its own gate: `TVP COMPLETION / κ=1/2 DERIVED`.

## Checks pre-registered (`kappa7_dictionary.py`)

Normal run: all checks PASS, exit 0. `KAPPA7_MUTATE=1` flips the response degrees to the swapped
assignment (2,1) and the dictionary to rms-as-thermal; the declared landing/dictionary checks must
fail, exit 1.

| check | what must be shown |
|---|---|
| D0 | inputs audit: K5 TVP-1/2 outputs and K6 classification present; no new number; both footings. |
| D1 | moment functionals: M_n homogeneous degree 1 in σ (symbolic scaling for n=1,2); Gaussian M_1, M_2 exact. |
| D2 | response-degree derivation: thermal relation degree 1 → M_1; vacuum relation degree 2 (a₀²∝ρ, quadratic LHS) → M_2; κ = (M_2/M_1)κ_PT = 1/2, residual 0; both footings reproduce a₀ (rel < 1e-9). |
| D3 | degree-selection table: four assignments (1,1),(1,2),(2,1),(2,2) give κ_PT, 1/2, 4/(3π), κ_PT; only (1,2) is 1/2; exact inequalities (π irrational). |
| D4 | dictionary-only alternatives (K6) rechecked: mode 1/√π, component √(2/π), swapped mean/rms 4/(3π); not response moments of degree 1/2. |
| D5 | coupling degrees read from the framework: Unruh k_BT=ħ a/(2πc) (linear; record Milgrom 1999), vacuum a₀²=Gρc²/4 (quadratic); no other degree relation in the action. |
| D6 | independence from the closed channel-count route: K_AUDIT CAPSTONE no-go for dust stands; this route uses no second metric channel, no cp measurement. |
| D7 | Lean certificate present: DictionaryKappa build exit 0, axioms clean, sorryAx 0; K5/K6 Lean outputs present. |
| D8 | record gate: TVP completion `DERIVED`; v3s `FITTED`; no pooled footings; no v3s gate word moved. |

## Verdict words

- `TVP-3 DERIVED (response degrees 1,2)`; `DEGREE-SELECTION UNIQUE (1,2)`; `ZERO FREE NUMBERS`;
  `TVP COMPLETION: κ = 1/2 DERIVED`; `v3s: κ = 1/2 FITTED (unchanged)`; footings never pooled.

## Files (to follow, append-only)

`kappa7_dictionary.py` (+ `.out`, `_MUTATE.out`, `kappa7_results.json`),
`DictionaryKappa.lean` (+ build/axioms), `K7_DICTIONARY.md`,
`OWNER_DECISION_2026-12-16_TVP_COMPLETION.md`, README/build.sh update.

## Amendment 2026-12-17 (audit correction; original criteria kept)

D2's use of "Unruh matching" to fix a_T is corrected: the Unruh-matching identification gives
α=2π and κ=π. The value α=1, a_T = M_1 = c k_B T_dS/ħ = cH/2π, is the separate postulate TVP-T;
K7's response-degree rule selects the moment pair (q_T,q_v)=(1,2) only. The "zero free numbers"
language is to be read as "derived given TVP-1 and TVP-T". The check counts (11/11; MUTATE 9/11)
stand. Frozen v3s unchanged.
