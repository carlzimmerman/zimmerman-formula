# DLC2 frozen criteria: Devine's DR4 pairs below 2 kAU through our estimator, with the model extended to match

**Status.** Committed alone, before any DLC2 script or number.

- **Opened on** Carl's words "test his pairs below 2 kAU too", after DLC1 (origin 13f824920d) and the DLN1 note (DOI 10.5281/zenodo.24982789).
- **Post hoc:** DLC1's result is known. **Not blind:** the by-hand reading is in section 7.
- **Information only.** Adopts nothing and changes no gate word. G2 stays FAILS and G15 stays CANNOT BE DECIDED WITH DATA IN HAND.
- **Not a registered result.** The registered DR4 fit is unchanged.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled.

## 1. Question

DLC1 found that inside our frozen domain (2-30 kAU) his Tier 1 pairs give our excess. 10,641 of his 17,241 pairs lie below 2 kAU. **Do those pairs, put through our estimator, move gamma-hat towards Newton?**

## 2. Why the model must change, and how far

The frozen estimator's Monte Carlo population (`make_population`) only simulates projected separations 2-30 kAU. The binning (`EDGES`, log10 y_proj from -1.5 to 2.2) is unchanged.

Pairs at 0.2-2 kAU land in the two high-acceleration bins (log y >= 0.5), which anchor the velocity scale kappa, or above the top edge, where they are dropped as in the frozen code.

DLC2 changes exactly one thing: the model population's lower separation limit goes to **smin = 0.2 kAU** (his minimum). It is built from the frozen pipeline's own functions, imported unchanged after a sha256 check (`7c884e0e…`):
- `make_population(..., smin_kAU=0.2)`
- `model_medians`, `bin_medians` (boot 200), `fit_gamma` and `GRID`

Everything else is unchanged: the mass and eccentricity priors, the separation law a^-1.6, the Gaia noise model, VTCAP 6 and MINBIN 80.

To keep the deep-bin Monte Carlo density near the frozen one, the master population is drawn in 4 chunks of 3.2 million (12.8 million in all), seed 20261216.

**Not modelled, stated as a limit:** close-pair astrometric degradation below about 4 arcsec (the DR4 proximity bias), and any change of the companion fraction with separation.

## 3. Rows (his catalogue, as built in DLC1)

His Tier 1 with DLC1's non-separation domain cuts (|b| > 15, G < 17 both, parallax S/N >= 40 both, 0.464 < M_tot < 4.31, d < 250). Each row is fitted on both footings.

| row | separations | model | role |
|---|---|---|---|
| **E1** | 0.2-30 kAU | extended | **primary** |
| E0 | 2-30 kAU (= DLC1's D1) | extended | consistency control C1 |
| E2 | 0.2-2 kAU only | extended | information: kappa and the anchor-bin ratio only. No gamma is quoted, because no deep bin is filled. |
| E1f | 0.2-30 kAU | frozen (smin 2) | information: the mis-modelled reading |

**Controls.** They must pass for any word other than NOT EVALUABLE.

- **C1.** E0 under the extended model lies within 1 sigma_fit of DLC1's D1 (1.1700 / 1.1625).
- **C2.** Our registered 7,416 pairs under the extended model lie within 1 sigma_fit of 1.1375 / 1.1575.
- **C3 (injection gate).** Synthetic catalogues from an independent extended population with E1's pair count, injected at gamma 1.00 and 1.1375 (canonical a0), are recovered within max(2 sigma, 0.02). This is the pipeline's own gate rule.
- **C4.** The kappa of E1 under the extended model lies inside the frozen window (0.95, 1.05). If it does not, the row prints SYSTEMATIC-LIMITED beside its word, as the frozen code does.

## 4. Words (E1, per footing)

Definitions: g, s = E1's gamma-hat and sigma_fit; g0 = E0's gamma-hat.

| word | condition |
|---|---|
| **SHORT PAIRS CARRY HIS READING** | \|g - 1\| <= 2s and g0 - g >= 2s |
| **SHORT PAIRS DO NOT MOVE IT** | \|g - g0\| < 2s and g - 1 >= 2s |
| **CANNOT TELL** | anything else |
| **NOT EVALUABLE** | C1, C2 or C3 fails, or E1 has fewer than 1,000 pairs |

E1 and E0 share pairs, so the difference g0 - g is correlated. Using E1's own s is the stated, conservative choice.

## 5. Mutant and Lean

- **MUTATE** (`DLC2_MUTATE=1`): the fit of E1 uses the frozen smin 2 model. This is the E1f reading, run as the twin, and it is printed whatever it gives.
- **Lean.** `DLC2.lean` re-derives each footing's word with decide from integer (x 1e-4) copies of g, s and g0; it must exit 0. `DLC2_MUTATE.lean` claims the next word code and must exit 1.

## 6. What DLC2 does not do

- It does not model the close-pair astrometry or separation-dependent companion fractions.
- It does not touch |b| < 15 pairs.
- It does not judge his estimator.
- It does not refit our registered sample for any purpose other than C2.
- No fetch: his catalogue is already on disk (DLC1, zip sha256 03d751b5…).

## 7. By hand, before any number

Most of his short pairs have y_proj above about 3. They sit in the anchor bins or above the top edge, so they should mainly re-weight kappa.

If our Newtonian model matches his short pairs, kappa barely moves and gamma-hat stays near 1.17, giving SHORT PAIRS DO NOT MOVE IT. If his short pairs run fast relative to the model (some hidden-companion excess at high acceleration), kappa rises and gamma-hat falls.

I expect DO NOT MOVE IT or CANNOT TELL. This is a guess, not a prediction.
