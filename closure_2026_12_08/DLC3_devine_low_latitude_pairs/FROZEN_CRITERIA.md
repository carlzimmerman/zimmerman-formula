# DLC3 frozen criteria: Devine's DR4 pairs at low Galactic latitude through our estimator

**Status.** Committed alone, before any DLC3 script or number, and while DLC2 was still running (its numbers had not been seen).

- **Opened on** Carl's words "test his low latitude pairs too".
- **Post hoc:** DLC1's result is known. **Not blind:** the by-hand reading is in section 6.
- **Information only.** Adopts nothing and changes no gate word. G2 stays FAILS and G15 stays CANNOT BE DECIDED WITH DATA IN HAND.
- **Not a registered result.**
- kappa = 1/2 and 5.41 FITTED. Footings never pooled.

## 1. Question

DLC1 applied our frozen cut |b| > 15 deg. Inside 2-30 kAU that cut removed 1,795 of his 6,600 pairs before the G cut. **Do his low-latitude pairs, put through our estimator, move gamma-hat towards Newton?**

## 2. Model

No model change is needed. The frozen Monte Carlo population (`make_population`) has no latitude dependence, and the external field (GEXT_PHYS) is a single number. The |b| cut is a data-quality cut (crowding, extinction, chance alignments; Banik et al. 2024).

The fit uses the frozen pipeline's own functions, imported unchanged after a sha256 check (`7c884e0e…`):
- `make_population` (smin 2, 3e6)
- `model_medians`, `bin_medians` (boot 200), `fit_gamma`

Seed 20261216. This is the same standalone fit path as DLC2.

**Not modelled, stated as a limit:** the higher chance-alignment and crowding contamination at low latitude. His catalogue carries no chance-alignment probability column, so this cannot be checked here.

## 3. Rows (his catalogue, as built in DLC1; Tier 1; G < 17 both, parallax S/N >= 40 both, 0.464 < M_tot < 4.31, d < 250; 2-30 kAU)

| row | latitude | role |
|---|---|---|
| **L1** | all \|b\| | **primary** |
| L0 | \|b\| > 15 (= DLC1's D1) | reference and control K1 |
| L2 | \|b\| <= 15 only | information. Fitted if N >= 1,000; otherwise NOT EVALUABLE, with its anchor-bin data/model ratios printed. |
| L3 | all \|b\|, 0.2-30 kAU, DLC2's extended model (smin 0.2, 4 x 3.2e6) | information. Quoted only if DLC2's controls C1-C3 passed. |

**Controls.**

- **K1.** L0 through this standalone path lies within 1 sigma_fit of DLC1's D1 (1.1700 / 1.1625), which came through the pipeline's child path with its own RNG sequence.
- **K2.** The kappa of L1 lies inside the frozen window (0.95, 1.05). If it does not, the row prints SYSTEMATIC-LIMITED beside its word.

## 4. Words (L1, per footing)

Definitions: g, s = L1's gamma-hat and sigma_fit; g0 = L0's gamma-hat from this same path.

| word | condition |
|---|---|
| **LOW-LATITUDE PAIRS CARRY HIS READING** | \|g - 1\| <= 2s and g0 - g >= 2s |
| **LOW-LATITUDE PAIRS DO NOT MOVE IT** | \|g - g0\| < 2s and g - 1 >= 2s |
| **CANNOT TELL** | anything else |
| **NOT EVALUABLE** | K1 fails, or L1 has fewer than 1,000 pairs |

## 5. Mutant and Lean

- **MUTATE** (`DLC3_MUTATE=1`): L1 is replaced by L1 with every low-latitude pair's v-tilde multiplied by 0.90. This plants a Newton-ward pull in the new pairs only, to show the row can move. Printed whatever it gives.
- **Lean.** `DLC3.lean` re-derives each footing's word with decide from integer (x 1e-4) copies of g, s and g0; it must exit 0. `DLC3_MUTATE.lean` claims the next word code and must exit 1.

## 6. By hand, before any number

L1 adds roughly 1,500 pairs to D1's 4,132. Unless the low-latitude pairs differ strongly, gamma-hat should stay near 1.16-1.17, giving DO NOT MOVE IT. Contamination at low latitude, if anything, tends to raise v-tilde. This is a guess, not a prediction.
