# FINAL_LEAN — one certificate for the verified state (wave 8, lane 5)

**Result: `FINAL_CLOSURE.lean` compiles exit 0 in `fable_independent_2026/lean_2026`
(Lean 4.34.0-rc2 / Mathlib), 79 theorems, zero proof-term `sorry`, every axiom line a
subset of `{propext, Classical.choice, Quot.sound}`.  `FINAL_CLOSURE_MUTATE.lean` (the
flipped twin) exits 1.**  No gate word changes; kappa = 1/2 and 5.41 remain FITTED;
footings are never pooled.  The file certifies the arithmetic and the conditional words,
not the physical screens.

## Files

| file | what it is |
|---|---|
| `FINAL_CLOSURE.lean` | the certificate: words/tally, the G2-via-template conditional, the 105 anomaly, the G0b free charge, the G11a/G13a shortfalls, one `final_state` |
| `FINAL_CLOSURE_lean.out` | the compile log of the certificate (exit 0; 79 `#print axioms` lines, all clean) |
| `FINAL_CLOSURE_MUTATE.lean` | the false twin: every headline expectation flipped |
| `FINAL_CLOSURE_MUTATE_lean.out` | the mutant's compile log (exit 1, 21 errors) |
| `run_lean.sh` | recompiles both, audits the axioms, and asserts main 0 / mutant 1 |

## Recompile (from the Lean project root)

```
cd fable_independent_2026/lean_2026
lake env lean ../../deepseek_push/AGENTS_2026_12_09_WAVE8/FINAL_LEAN/FINAL_CLOSURE.lean
lake env lean ../../deepseek_push/AGENTS_2026_12_09_WAVE8/FINAL_LEAN/FINAL_CLOSURE_MUTATE.lean
# expect exit 0 and exit 1 respectively
```

Warm compile ~15-50 s (Mathlib import dominates).

## What each part certifies

### (1) The record: 10 / 5 / 2

`formB_tally : tally rowsFormB = (10, 5, 2, 0, 0)`, `formB_total` (10 + 5 + 2 = 17),
`formB_fails_are = [0, 2, 10, 11, 13]`, `formB_passes_are`, `formB_undecided_are`.
The row words are the FRZ1 record as `CLOSURE_W2` certified them; the tally is `decide`.

### (2) The one reachable improvement: G2 via the TSS1/TWR1 tidal template → 11 / 4 / 2,
conditionally

The template's numbers enter as literals: the wide binary's `Delta = 2 log10[(1+gamma_obs)/
(1+gamma_law)] = -0.013` inside the measured 8-16 % band `[-0.068, -0.005]`, `S_need =
0.89` in its bracket `[0.46, 0.95]`, and Pal 4 at `S = 1` (on the law).  The word rules
`g2Word` (Delta inside the band) and `g6Word` (S at or above the 0.98 on-the-law floor)
are computed, not assumed:

- `g2_template_word : g2Word deltaWB = .passes`
- `g6_template_word : g6Word pal4Law = .passes`
- `tally_of_two_passes : w2 = .passes → w6 = .passes → tally (...) = (11, 4, 2, 0, 0)`
- `tally_G2_via_template_words : tally (setWord (setWord rowsFormB 2 (g2Word deltaWB)) 6
  (g6Word pal4Law)) = (11, 4, 2, 0, 0)`
- `ceiling_wave8 : fixed ⊆ {2} → paid = ∅ → 10 + fixed.card - paid.card ≤ 11`

The wave-8 correction is recorded and certified: G6 passes because Pal 4 stays on the law
(S ~ 1), not because it is Newtonian.  Under the corrected target the RGT2 squeeze's
premise `sNewton < sBoost` is not met - `law_consistent_reading_witness` exhibits a
monotone screen holding both 0.89 and 1 simultaneously - so no payment is forced.  The
hard reading still cannot pass both (`no_single_length_passes_both`).  The form-B screen's
S = 0.14 gives 0.14 x 0.1673 = 0.0234 (2.3 %), below the smallest DR4 bin 0.0291, which is
why G2 needs the template (`formB_screen_boost`, `formB_screen_below_smallest_bin`).

### (3) The 105 anomaly

- **-0.63 dex at the same environment**: `d105 = -0.634`, CI `[-0.735, -0.552]`
  (`d105_interval`), the quoted 0.63 the 2-dp rounding (`d105_rounds_to_063`), the CI
  excluding zero (`d105_excludes_zero`), and 0.534 dex below the G10c line
  (`d105_below_the_line`); alt `-0.627 [-0.72, -0.54]` (`d105_alt_interval`).  The row's
  own medians -0.647 / -0.686 are below the line (`median_105_below_line`).
- **AUC 0.714 < 0.95**: `auc_below_bar`, with the row-error value 0.652 below the 0.83
  binormal bound (`auc_folded_below_binormal`), the margin 0.236 (`auc_margin`).
- **q error 0.52 vs the 0.168 separation**: `q_error_is_quadrature` proves
  `0.51 < 0.3 sqrt 3 < 0.52` (the stored quadrature 0.5196); `q_error_gt_separation`,
  `q_error_ratio` proves `3.09 < 0.52/0.168 < 3.1`, `separation_is_32_percent` proves the
  separation is 32 % of the error, `blocking_separation` proves the blocking 1.141-dex
  ordering is 2.2x the error, `notch_below_error` records 0.45 < 0.52, and
  `same_q_factor` records the factor 10-16 at the same q.

`anomaly_105` bundles the arithmetic.

### (4) G0b: the free charge (scale-symmetry no-go)

- `eom_homogeneous` / `eom_scale`: `sigma -> lambda sigma` solves the same modulus
  equation.
- `charge_scales`: the charge density scales by `lambda^2`.
- `charge_is_free`: the scaled pair solves the system and carries `lambda^2` times the
  charge.
- `any_charge_reachable`: for any two positive charge densities there is a `lambda`
  connecting them - any positive share is a solution, so 5.41 is a fit.
- `ratio_common_scale`: the share is blind to a common rescaling.
- `quartic_stationary`, `quartic_mr2`, `quartic_cs2`: an amplitude-fixing quartic gives
  `m_r^2 = -3 mu^2` and `c_s^2 = -3`; `quartic_breaks_scaling`: preserving the scaling
  forces `beta = 0`.
- `cj1_bound` / `cj1_numeric`: `c_s^2 <= 1e-6` forces `b/mu^2 <= 4/2999997 < 1.334e-6`.

`g0b_free_charge` and `g0b_quartic_dichotomy` bundle it.  G0b stays FAILS.

### (5) G11a / G13a

G11a: `g11a_past_the_line` (+0.052 > 0.046 by 0.006), `g11a_two_and_a_half` (2.49 in
(2, 3); alt 1.48 inside 2), `g11a_significance` (0.1268/0.05089 = 2.4917),
`g11a_closes_63_percent` (0.090/0.142 = 0.634), `g11a_bin1_gap` (3.72 in (3.4, 3.8)),
`g11a_bin1_units` (5.41 x 3.72 in (20, 21)), `g11a_chi2` (214.6/73.68 > 2.9).

G13a: `g13a_need_klc` (+18.3 %), `g13a_need_kids` (+27.3 %), `g13a_best_below_klc`
(+11.3 %/+12.1 % below both), `g13a_gap_points` (7.0 and 16.0 pp),
`g13a_bracket_top_below` (1.211 < 1.2279), `g13a_debt_is_17_percent` (0.174 in (0.17,
0.18)), `g13a_debt_would_cross` (1.155/0.826 = 1.398 > 1.2279 - the debt would cross but
is not adopted), `g13a_mid_band_fails` (Z 3.78/4.03 > 2).

`g11a_bundle` and `g13a_bundle` bundle them; `final_state` states the whole certificate.

## What is NOT certified

- The data, the codes, the screens, the template, the charge sector, or any gate word.
  Every row word, amplitude, sigma, AUC and percentage is a copied input; the results are
  the tallies, the word-to-table step, the inequalities, the quadrature identity, the
  scale-symmetry algebra and the ratios.
- The conditional is a conditional: 11 / 4 / 2 holds *given* the TSS1/TWR1 template's
  readings (Delta = -0.013, S_need = 0.89, Pal 4 at S = 1).  It certifies the words, not
  the template.
- The 17 % ZN1 debt is proved to be the only arithmetic that would cross G13a's line; it
  is not adopted and G13a stays FAILS.

## Standing rules observed

Own folder only (`deepseek_push/AGENTS_2026_12_09_WAVE8/FINAL_LEAN/`); nothing adopted;
no gate word changed; zero proof-term `sorry`; no fabricated proofs; no network;
kappa = 1/2 and 5.41 FITTED; footings never pooled.  The parent recompiles and reads the
axioms.
