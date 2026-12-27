# ANOTHER_KAPPA — a statistical-moment route to κ = 1/2, and the 1/√π obstruction

> **Corrected 26 December 2026.** The measured kappa used here, 0.530146 +- 0.037425, is superseded, and every pull and ranking against it with it. In force is 0.417 +- 0.095 canonical / 0.345 +- 0.078 alt
> (CFG493): 1/2 lies 0.80 / 1.63 errors **above** it. [K19](K19_DATA_SIDE.md) governs; the text below is left as written.

Lane `deepseek_push/another_kappa_attempt`. Charter `FROZEN_CRITERIA.md` committed alone
(`4f0d5f963a`) before any script or number; script `kappa3_checks.py` and its outputs committed next
(`74407a8634`); Lean certificate in `AnotherKappa.lean` (installed in the lake project as the
`AnotherKappa` library; see §5). Information only; adopts nothing; changes no gate word;
**κ = 1/2, 5.41, L\* FITTED**; footings never pooled.

## 0 · Answer first

- **New class attempted (not on the closed list).** Every κ route on the record is closed: horizon
  geometry/first law (rational multiples of Z = √(8π/3): 2.8944, 1.4472, 0.460659, …), the action
  zero-mode (`kappa_closure` k01–k04; `KAPPA_ACTION`), channel count/slip (`KAPPA_SLIP`,
  `KAPPA_DHOST`, `KAPPA_TWOFLUID`, `KAPPA_CLOSURE`), formation/fold/capacity (FINAL-6/16/17/18/19),
  and the GF one-integer reduction (n = 2 open). This lane pre-registers and tests a different
  class: the **statistical-moment (fluctuation) class**.
- **New principle P-G (frozen before any number).** *The vacuum acceleration field is an isotropic
  three-dimensional Gaussian field (the maximum-entropy distribution of three independent Cartesian
  components at fixed dispersion); its mean magnitude is the de Sitter thermal acceleration
  a_T = k_B T_dS c/ħ; the MOND scale a₀ is its root-mean-square magnitude.*
- **Exact landing.** For X ~ N(0, σ²I₃): E|X| = √(8/π)σ, √E|X|² = √3σ, so the rms-to-mean ratio is
  **R₃ = √(3π/8) = 1.085401881837**. With a_T = cH_Λ/(2π) = √(8π/3)/(2π)·c√(Gρ) = 0.460659·c√(Gρ):
  **a₀ = a_T R₃ = ½ c√(Gρ_Λ) exactly, i.e. κ = 1/2 with no chosen constant.** Equivalently
  a_T = a₀√(8/(3π)) = 0.921317732 a₀. The *entire* gap between the record's top-ranked thermal
  coefficient 0.460659 (P-T: a₀ = a_T) and 1/2 is the universal 3D Maxwell–Boltzmann rms/mean ratio
  (0.460659 × 1.085402 = 0.5 exactly).
- **Sharpness (the number picks out 3 spatial dimensions).** For d-dimensional Gaussian moments
  R_d = √(d/2)Γ(d/2)/Γ((d+1)/2) and κ_d = R_d Z/(2π):

  | d | 1 | 2 | 3 | 4 | 5 | 6 |
  |---|---|---|---|---|---|---|
  | κ_d | 1/√3 = 0.577350 | 0.519798 | **0.500000** | 0.490070 | 0.484123 | 0.480169 |

  κ_d crosses 1/2 at d = 3 and equals it **only** there. Standard alternatives with the same
  thermal scale give: 1D half-normal 1/√3 = 0.577350; 2D Rayleigh 0.519798; exponential magnitude
  0.651470; none equals 1/2. (The variance-mean reading g_obs² − g_N² = a₀g_N as a distributional
  Var = a₀·Mean is a different object and gives the factor 3π/8 = 1.17810, not 1/2.)
- **New obstruction G4 (independent of P-G).** Write Z = √(8π/3). If a derivation produces
  κ = N·Z with **N rational** (any "count"), then κ ≠ 1/2 — equality would force
  π = 3q²/(32p²) rational. More generally, among N = α π^m with α algebraic and m ∈ ℚ (half-integer
  grid in the script), N·Z = 1/2 has the **unique** solution m = −1/2, α² = 3/32, i.e.
  **N = √(3/(32π)) = √6/(8√π) = 0.172747075** (minimal relation 32πN² = 3). Every successful
  algebraic-factor derivation must carry a **1/√π**; no rational count and no rational power of π
  works. P-G supplies exactly that factor via the 3D Maxwellian: √(3π/8)/(2π) = √6/(8√π).
- **Honest status: CONDITIONAL, not DERIVED.** P-G is a named statistical principle; the record's
  v3s action has no khronon fluctuation spectrum at T_dS and does not force it. The lane claims no
  derivation of the law's κ: what it certifies is the exact landing, the d = 3 sharpness, the
  obstruction, and the target relation a_T = a₀√(8/(3π)). **κ = 1/2 stays FITTED.**
- **Empirical window.** The record's two measurements combine to κ = 0.530146 ± 0.037425 (k05's
  0.5301 ± 0.0374; recomputed). 1/2 sits at **−0.805σ**; P-T's 0.460659 at −1.857σ; Verlinde's
  1/6 value 0.482401 at −1.276σ. No discrimination is claimed: P-G predicts the canonical 1/2.

## 1 · Why this is not a re-run of a closed route

C11 greps the eight named committed reports (`KAPPA_HORIZON`, `KAPPA_ACTION`, `KAPPA_SLIP`,
`KAPPA_DHOST`, `KAPPA_CLOSURE`, `KAPPA_TWOFLUID`, `A0_PREFACTOR_NOTE`, `kappa_closure/README`):
the number √(3π/8) occurs 5 times, **only** as the ratio κ_½/κ_PT =
√(3π/8) (`KAPPA_HORIZON` lines 66, 163, 209; `A0_PREFACTOR` lines 20, 132); no line pairs it
with an rms/Maxwell/mean-speed moment. The k02 "Maxwellian" is the cosmic
peculiar-acceleration field inside a sequestering constraint, not a κ source. The
statistical-moment reading is new to the record.

Structurally, all horizon/thermodynamic principles with rational coefficients output
κ = (rational)·Z: 0.460659 (P-T), 0.482401 (Verlinde 1/6), 1.4472 (Z/2), 2.8944 (Z), 4.1888
(Newtonian ball), 8.3776 (active ball). None can ever equal 1/2 because Z = √(8π/3) is irrational
and 1/2 is rational. The obstruction G4 makes this quantitative: the **only** algebraic-factor
escape is a π^{−1/2}; a 3D Gaussian moment is the minimal statistical object that supplies one,
and it lands on 1/2 exactly in d = 3.

## 2 · The checks (script `kappa3_checks.py`; normal 15/15 PASS, exit 0)

| check | what is certified | value |
|---|---|---|
| C1 | Z = cH/(c√(Gρ)) = √(8π/3); a_T = cH/(2π) = c²/(2πL); both footings reproduce the record's a₀ | Z = 2.894405018233; a_T = 8.623833238e-11 can / 1.042197881e-10 alt; a₀/a_T = 1.085401882 both; rel err 0 |
| C2 | N\* = 1/(2Z) = √(3/(32π)) = √6/(8√π); 32πN\*² = 3 | 0.172747074736 |
| C3 | rational-count obstruction: (p/q)Z = 1/2 ⇒ π = 3q²/(32p²) rational; grid p/q ≤ 60 | implication residual 0; closest 9/52 → κ = 0.500955, gap 9.55e-4 |
| C4 | N = α π^m, α algebraic, m ∈ ½ℤ ∩ [−3,3]: only m = −1/2 makes α² rational | α² = 3/32 at m = −1/2; every other m α² = rational/π^nonzero |
| C5 | 3D Gaussian moments by quadrature (epsabs=0) | E[R] = 1.595769121606 vs √(8/π); E[R²] = 3.000000000000; R₃ vs √(3π/8) rel 0 |
| C6 | landing a_T·R₃ = ½c√(Gρ) (sympy + both footings) | residual 0; rel 1.38e-16 can / 0 alt |
| C7 | d-dimensional Gaussian census d = 1..6 | only d = 3 equals 1/2 (table §0) |
| C8 | standard alternatives 1D/2D/exponential + variance-mean | 0.577350 / 0.519798 / 0.651470; variance-mean factor 3π/8 |
| C9 | independence: prediction has no κ_law symbol; at κ_law = 0.4 it misses by 25% | pred = 1/2; MUTATE d = 2 → pred 0.519798, 29.95% miss |
| C10 | empirical window | 0.530146 ± 0.037425; z(1/2) = −0.805 |
| C11 | record census | 5 ratio-line hits, 0 moment-pairing hits, 0 missing files |

MUTATE (`KAPPA3_MUTATE=1`): flips the landing dimension d = 3 → 2; **C6b fails as declared**
(landing residual nonzero, κ_pred = 0.519798), 14/15 checks pass, **exit 1**. Files:
`kappa3_checks.py`, `kappa3_checks.out`, `kappa3_checks_MUTATE.out`, `kappa3_results.json`,
`kappa3_results_MUTATE.json`.

## 3 · What P-G is, and what it is missing

P-G has two ingredients. (i) **Gaussianity**: the maximum-entropy distribution of a
three-component vector with independent Cartesian components at fixed dispersion is a 3D Gaussian
(rotational invariance then fixes the chi_3 radial law with three degrees of freedom — the 3 is the
spatial dimension). (ii) **The thermal scale**: the mean magnitude of the field is the Gibbons–
Hawking thermal acceleration a_T = k_BT_dS c/ħ = cH_Λ/(2π), the same premise as the record's
P-T route (`KAPPA_HORIZON` §4). The new ingredient is the second-moment step: the MOND scale is the
*rms*, not the mean, and the universal rms/mean ratio of a 3D Maxwellian is √(3π/8). The a₀-line is
itself a second-moment (quadratic) relation, so identifying a₀ with the rms of the thermal
acceleration field is at least natural; it is still an identification, not a derivation.

What is missing for DERIVED: (a) a microphysical model in which the dark sector's acceleration field
at the de Sitter horizon is a 3D Gaussian (e.g. independent Cartesian components of a khronon or
scalar gradient fluctuation with the Bunch–Davies/de Sitter spectrum); (b) a derivation of the
mean-magnitude = a_T premise from the same Lagrangian; (c) a demonstration that the framework's
J(Y) sector realizes that field. The v3s action has a₀ and Λ as independent constants (k01 K2);
nothing in it gives a fluctuation spectrum at T_dS. The lane therefore stops at CONDITIONAL.

**Falsifiers.** (1) Any measured κ ≠ 1/2 at precision — kills P-G (currently −0.805σ, undecided).
(2) The internal relation a_T = a₀√(8/(3π)) = 0.921318 a₀. (3) A fluctuation field that is 1D, 2D
or exponential would shift the coefficient to 0.577, 0.520, 0.651 — so a κ measurement resolves the
*effective dimension* of the fluctuation field, not just a₀. (The present 20%-class determinations
cannot; even a future 3σ κ separation needs ~2.8% on a₀, k03 P1.)

## 4 · Lean certificate (`AnotherKappa.lean`)

Machine-checked over ℝ with Mathlib (v4.34.0-rc2, cached oleans), zero `sorry`, axioms ⊆
{propext, Classical.choice, Quot.sound}:

- `thermal_form_not_half`: √(8π/3)/(2π) ≠ 1/2 (else π = 8/3, rational; uses `irrational_pi`).
- `maxwell_landing`: √(8π/3)/(2π) · √(3π/8) = 1/2 — the exact landing.
- `no_rational_count` (p q : ℕ, p ≠ 0, q ≠ 0): (p/q)·√(8π/3) ≠ 1/2 — the rational-count obstruction.
- `target_N_sq`, `target_N_alt`, `target_N_relation`: √(3/(32π))² = 3/(32π);
  √(3/(32π)) = √6/(8√π); 32π·(√(3/(32π)))² = 3.
- `gauss_radial_moment_one`, `gauss_radial_moment_two`:
  ∫₀^∞ x³e^{−x²/2}dx = 2; ∫₀^∞ x⁴e^{−x²/2}dx = 3√(2π)/2 (rpow substitution + Gamma integral).
- `gauss_mean_abs`, `gauss_mean_sq`, `gauss_rms_over_mean`: E[R] = √(8/π), E[R²] = 3,
  √3/√(8/π) = √(3π/8) for the standard 3D Gaussian.
- `maxwell_landing_from_moments`: √(8π/3)/(2π)·(√3/√(8/π)) = 1/2 — the landing with the moment ratio.

Scope: this certifies the mathematics of the exact identities and the obstruction, not that P-G is a
law of nature; P-G is a premise. The Ω(π^m) classification (C4) and the d-dimensional table remain
script-level (C7/C8), not Lean.

## 5 · Files and reproduction

- `FROZEN_CRITERIA.md` — pre-registered charter (commit `4f0d5f963a`).
- `kappa3_checks.py` — 15 checks (sympy exact + scipy quadrature), `KAPPA3_MUTATE=1` flips d = 3→2.
- `kappa3_checks.out`, `kappa3_checks_MUTATE.out`, `kappa3_results.json`, `kappa3_results_MUTATE.json`.
- `AnotherKappa.lean` — canonical Lean source; installed byte-identically at
  `fable_independent_2026/lean_2026/AnotherKappa.lean` with `[[lean_lib]] name = "AnotherKappa"`
  added to that project's lakefile (defaultTargets unchanged).
- `build.sh` — runs `python3 kappa3_checks.py`, the mutate run, `lake build AnotherKappa`,
  `lake env lean AnotherKappa.lean`, writes `AnotherKappa_axioms.out`, and prints the axiom lines.
