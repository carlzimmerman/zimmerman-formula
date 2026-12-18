# K15 — Lean closure of the K11 falsifier ladder

Lane `deepseek_push/another_kappa_attempt`. Charter `FROZEN_CRITERIA_K15.md` committed alone
(`a1463df954`). Script `kappa15_ladder_lean.py` normal **6/6 PASS** (exit 0); MUTATE
(`KAPPA15_MUTATE=1`, d=4 mapping points at unregistered `d4_phantom_not_half`) **4/6**, V2/V5
fail as declared (exit 1). No new physics; the K11 numbers are unchanged.

**Verdict: `LADDER-LEAN-CLOSED`.** Every one of the ten K11 rivals now has an explicit Lean
non-hit theorem; the three missing rows (d=4, p=4, d=2) are certified in the new 11th library
`LadderKappa` (9 theorems). Totals: **68 theorems / 11 libraries**, all captures clean, allowed
axioms only, `sorryAx` 0.

## 1 · New library `LadderKappa` (9 theorems)

Installed in `fable_independent_2026/lean_2026/LadderKappa.lean`; `lake build LadderKappa`
exit 0; axioms capture `[propext, Classical.choice, Quot.sound]`; `sorryAx` 0.

| theorem | statement |
|---|---|
| `d4_sq` | `kD4² = 64/(27 π²)` |
| `p4_sq` | `kP4² = √2/6` |
| `d2_sq` | `kD2² = 8/(3 π²)` |
| `d4_lt_half`, `d4_ne_half` | `kD4 = 8/(3√3π) < 1/2`, `≠ 1/2` (uses `3.14 < π`) |
| `p4_lt_half`, `p4_ne_half` | `kP4 = √(√2/6) < 1/2`, `≠ 1/2` (uses `√2 < 3/2`) |
| `d2_gt_half`, `d2_ne_half` | `kD2 = 2√6/(3π) > 1/2`, `≠ 1/2` (uses `π < 16/5`) |

Values match the K11 sympy record to $10^{-12}$: `kD4 = 0.4900701…`, `kP4 = 0.4854918…`,
`kD2 = 0.5197979…`.

## 2 · Full 11-row mapping

The audit maps every K11 row to either the Gaussian reference or an existing Lean theorem:

| row | Lean certificate |
|---|---|
| Gaussian TVP | reference `1/2` |
| full Jx (K9) | `full_jx_kappa_ne_half` (`FullJxKappa`) |
| P-ME / p=1 | `laplace_rival_not_half` (`AnotherKappaFollowup`) |
| d=4 Gaussian | `d4_ne_half` (`LadderKappa`, new) |
| p=4 Gaussian | `p4_ne_half` (`LadderKappa`, new) |
| d=2 Gaussian | `d2_ne_half` (`LadderKappa`, new) |
| rms-time dictionary | `kappa_PT_ne_half` (`DictionaryKappa`) |
| swapped dictionary | `kappa_swapped_ne_half` (`ClosureKappa`) |
| mode-time dictionary | `kappa_mode_ne_half` (`ClosureKappa`) |
| component-time dictionary | `kappa_component_ne_half` (`ClosureKappa`) |
| d=1 Gaussian | `kappa_d1_ne_half` (`RobustKappa`) |

All 11 rows resolve; no rival is left with only a sympy/numeric non-hit.

## 3 · Capture totals

| library | theorems | library | theorems |
|---|---:|---|---:|
| AnotherKappa | 12 | ClosureKappa | 3 |
| AnotherKappaFollowup | 2 | DictionaryKappa | 3 |
| ThermalKappa | 8 | RobustKappa | 3 |
| TVPTKappa | 3 | FullJxKappa | 3 |
| TemperatureKappa | 18 | TVPCompletion | 4 |
| **LadderKappa** | **9** | **total** | **68 / 11 libraries** |

All eleven build captures contain “Build completed successfully”; all axiom captures contain
only `[propext, Classical.choice, Quot.sound]`; no `sorryAx`.

## 4 · Scope and files

No gate word moves; frozen v3s unchanged; K11 values unchanged; no derivation of any candidate
value is claimed. Files: `FROZEN_CRITERIA_K15.md`, `LadderKappa.lean`,
`LadderKappa_build.out`, `LadderKappa_axioms.out`, `kappa15_ladder_lean.py`, `.out`,
`_MUTATE.out`, `kappa15_results.json`, `kappa15_results_MUTATE.json`; installed copy and 11th
`[[lean_lib]]` in `fable_independent_2026/lean_2026/lakefile.toml`; `build.sh` updated.
