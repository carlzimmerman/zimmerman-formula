# PFT2 — RESULT: NOT EVALUABLE (3/4); two of the three η pass cleanly

**Word (as frozen): NOT EVALUABLE.** C1, O3 and O4 pass; C2 fails at one of the three graded η, η/γ_L = 1 − 1e-12,
because the modes there are not cleanly separated by the frozen 1e-6 rule. That turns out to be real tensor–vector
mixing, not a solver failure.

Information only. Adopts nothing and moves no gate word. PFT1's word, SPC1's word and recorded S6 window, and Carl's
decision on SPC1's S2 stay as recorded. Frozen v3s κ = 1/2 stays FITTED. The law, a0 and κ are untouched. Footings
computed separately, never pooled. Nothing here bears on string theory, Cherenkov or the z = 3 completion.

## What was asked

SPC1 lost η/γ_L ∈ {1 − 1e-12, 1 − 1e-6, 1 − 1e-3} from its S6 window on PFT1's O3 alone, because PFT1 picks tensors by
speed (|ω/k − 1| < 1e-3) and the superluminal branch's vector, at v² = γ_F/η, falls inside that window. PFT1's O4 bins
radiated power with the same window, so at those η it counted the vector's power as tensor power. PFT2 re-grades O3
and O4 with a polarisation selector: a mode is a tensor iff its null vector's weight in h₊, h× is f_T > 1/2.

## Numbers (graded run, `pft2_selector.out`, `pft2_results.json`, 330 s, five η in parallel)

| η/γ_L | C2 (clean, 2 tensors within 1e-15 of c) | O3 worst c_T − 1 (bound −3e-15 … 7e-16) | O4 max fraction (bound 1.3e-4) |
|---|---|---|---|
| 1.25 (C1 control, PFT1's candidate) | clean | 2.582e-35 (PFT1: 2.582e-35) | 7.547e-14 (PFT1: 7.547e-14) |
| 1 − 1e-12 | **not clean** at 6 O4 points | −2.582e-35 | 6.223e-5 |
| 1 − 1e-6 | clean | 2.582e-35 | 2.721e-14 |
| 1 − 1e-3 | clean | 2.582e-35 | 5.392e-14 |
| 0.99 (information) | clean | 2.582e-35 | 5.319e-14 |

- **C1 PASS**: PFT1's O3 and O4 reproduced exactly (relative 0 at four printed digits); every point clean; the
  per-mode powers sum to PFT1's `radiation()` per-cluster powers to 1.9e-301.
- **O3 PASS** at all three η. The tensors are ~20 orders inside the GW170817 band.
- **O4 PASS** at all three η.
- **C2 FAIL** at 1 − 1e-12 only.

### Why 1 − 1e-12 is not clean

At the double pulsar's ω on background (a) (θ = π/4, π/2, 3π/4, both footings), the vector modes travel within ~1e-12
of c (k/ω − 1 = −0.8e-12 to −1.6e-12), right next to the tensors (k/ω − 1 ≈ 2e-17 to 7e-17). There the field mixes
them slightly: the two vector modes carry tensor weight f_T = 3.9e-5 to 1.9e-4. That is far from 1/2, so S_pol's
classification is not in doubt in practice, but it is above the frozen 1e-6 cleanness line, so the point is NOT
EVALUABLE as registered. The tensor modes themselves read f_T = 1.0, and all O3 points at this η are clean.

This is the point where the speed selector hid the most: PFT1's O4 run at η = 0.999 (SPC1) reported fractions ≤ 6.1e-35
with the vector in the tensor bin; read by polarisation, the non-tensor fraction at 1 − 1e-12 is 6.2e-5, inside the
1.3e-4 bound by a factor of 2.1. If the vectors' small tensor content were credited as tensor power instead, the
fraction would only fall. Reported, not graded.

At 1 − 1e-6 and 1 − 1e-3 the largest tensor weight of any non-tensor mode is 4.3e-16 and 4.3e-22.

### Reading (reported, not adopted)

- η/γ_L = 1 − 1e-6 and 1 − 1e-3 pass O3 and O4 with a selector that does not use speed, on clean separation. With O1/O2
  as SPC1 graded them (they use no selector), those two η pass every PFT1 check.
- η/γ_L = 1 − 1e-12 is not decided by this lane: O3 and O4 pass, but the separation test as frozen does not. Deciding
  it would need a new registration (for example a cleanness line scaled to the mixing expected from the field), not a
  re-reading here.
- SPC1's recorded S6 window is unchanged. Under Carl's reading of S2 (confirmed by SPC2) it would gain 1 − 1e-6 and
  1 − 1e-3 if PFT2's selector were adopted; that is not done here.

## Mutations (each bit as registered; exit 1)

| Mutation | Registered bite | Result |
|---|---|---|
| M1 old speed selector (1e-3) | O3 fails | O3 reads 5.0e-13, 5.0e-7, 5.004e-4 at the three η (the vector's speed; SPC1's 5.004e-4 reproduced) |
| M2 ξ_T = 1 − 1e-12 | O3 fails | c_T − 1 = −5.0e-13 at every η |
| M3 α = 1e-2 | O4 fails | fractions 0.27, 0.27, 0.54 |

M2 and M3 also act on the control, so C1 fails in those runs, as expected.

## Lean (`TensorSelector.lean`)

Three theorems, `lake env lean -DwarningAsError=true` exit 0, standard axioms only (`propext`, `Classical.choice`,
`Quot.sound`): (a) for 999/1000 ≤ r ≤ 1, 1/r < (1 + 1/1000)², so the old window must capture the vector at
η/γ_L ≥ 0.999; (b) at r = 99/100 it excludes it; (c) with every weight ≥ 1 − δ or ≤ δ, δ < 1/2, the rule f > 1/2 picks
exactly the weights ≥ 1 − δ. The false twin `TensorSelector_MUTATE.lean` fails with exactly 3 errors, exit 1.

## Deviations and disclosures

- **Addendum A1**, committed alone before the graded run after a C1-only smoke test: PFT1's 1e-30 root clustering
  merges the two tensor polarisations where they split by ~1e-43 and yields one null vector, so C2's count read 1.
  Multiplicity is now the cluster's root count; O3 grades every root of a tensor cluster; clusters without a null vector
  fail. O4 keeps PFT1's per-cluster power (can overstate the fraction up to 2×; at 1 − 1e-12 the tensor clusters had
  multiplicity 1 each, so no overstatement there).
- The C1 smoke test (run twice, the second to locate the count failure) computed nothing at the graded η.
- The word fails on a criterion whose line (1e-6) was set before the mixing at 1 − 1e-12 was known. It is not moved.
- `run_*.log` files are not committed (the repository ignores `*.log`); their content is in the `.out` files.

## Files

Criteria `FROZEN_CRITERIA.md`, `CHARTER_ADDENDUM_A1.md`; script `pft2_selector.py`; graded `pft2_selector.out`,
`pft2_results.json`; mutations `pft2_selector_MUTATE_M{1,2,3}.out`, `pft2_results_MUTATE_M{1,2,3}.json`; Lean
`TensorSelector.lean`, `TensorSelector_MUTATE.lean` and their `*_build.out` / `*_axioms.out`.
