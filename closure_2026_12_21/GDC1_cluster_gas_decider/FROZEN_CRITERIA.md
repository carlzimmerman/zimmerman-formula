# GDC1 FROZEN CRITERIA: which cluster gas is right? Raw eRASS1 photons against Chandra / XMM gas on the same clusters

Written 2026-12-21, committed before any script of this lane exists and before any raw-against-pointed number is
computed. X-ray data only: no lensing number enters this lane, and its output sets the gas used in lane MIC1.

## The conflict

- Addendum A4 (2026-12-16) replaced the catalogue gas of G13a's clusters by RAW13b's raw-photon gas: lg F = +0.148,
  +0.112, +0.094 for the light, middle and heavy gas terciles.
- GS4 finds pointed Chandra / XMM gas equal to the catalogue, +0.005 +- 0.017 (45 clusters). GPC1 finds deeper eFEDS gas
  0.047 +- 0.031 BELOW the catalogue on faint clusters.
- G13a's present PASS needs the raw value. Nobody has run the raw route on clusters that have pointed gas, except X-COP's
  five, and those with X-COP's own density profile instead of the gas shape used for the lensing clusters.

## Disclosure (not blind)

Known before writing: A4, GS4, GPC1, RAW13 / RAW13b (including d_X = +0.016 for X-COP with its own profile), and the
number of pointed clusters inside the on-disk tiles, counted by sky position only.
Hand estimate before any run: D = +0.03 +- 0.03.

## Data (all on disk, nothing downloaded)

- Raw eRASS1 DR1 events and exposure maps, 110 tiles (RAW13), read only. RAW13b's extraction and fit code, read only.
- Pointed gas: `gs4_inputs.csv` (published M_gas500 at published R500, h 0.7, Om 0.3).
- Deep same-instrument gas: eFEDS (Bahar+22 table 2), upper limits excluded.
- HSC lensing clusters: ESH1's 63.

## Sample P (primary)

Every cluster in `gs4_inputs.csv` with z >= 0.04, inside an on-disk tile with an edge margin of at least 1.2 of its
published R500, exposure in the background annulus, and not one of X-COP's five. X-COP's five form sample X.

## Estimator (RAW13b's, unchanged, one cluster at a time)

- Fine radial counts and exposure per cluster (own point-source masks 1 arcmin, neighbours masked to 3 R500).
- Model: the grader's gas shape (core 0.15 R500, slope 2.777 beyond R500) normalised to the PUBLISHED M_gas inside the
  PUBLISHED R500, APEC emissivity at 4 keV and 0.3 solar, N_H 3e20, King PSF, the same annuli and background.
- One free factor per cluster and table: delta = lg(raw gas / published gas), Poisson likelihood, background profiled;
  error from Delta lnL = 0.5. A cluster in several tables takes the mean of its deltas.

## Statistics and words

**D** = inverse-variance mean of delta over sample P with an intrinsic-scatter term (DerSimonian-Laird); sigma_D from a
bootstrap over clusters (2000 draws, seed 17). The median is printed beside it.

| word | condition |
|---|---|
| RAW ROUTE CONFIRMED | |D| <= 2 sigma_D and D + 2 sigma_D < 0.094 |
| RAW ROUTE READS HIGH | D - 2 sigma_D > 0 and D + 2 sigma_D >= 0.094 |
| PARTLY HIGH | D - 2 sigma_D > 0 and D + 2 sigma_D < 0.094 |
| RAW ROUTE READS LOW | D + 2 sigma_D < 0 |
| NOT DECIDED | anything else |

[FRAGILE] if any of these changes the word: kT 2 / 8 keV; abundance 0.5; N_H 1e20 / 8e20; ARF x0.9 / x1.1; mask 0 / 1.5;
inner radius 0.10 / 0.40 Mpc; X-COP's five added; the median in place of the mean; dropping any one cluster.

**What it hands to MIC1, whatever the word:** lg F_cal(t) = lg F_A4(t) - D for each tercile, bracket D +- sigma_D.

## Reported, no word

1. C = lg(catalogue gas / published gas) at the same radius on the same clusters (delta minus the same fit against the
   catalogue's M_gas500 and R500).
2. Sample X with the grader's shape and X-COP's M_gas(<R500), against RAW13b's +0.016 with X-COP's own profile: the
   shape's own bias.
3. E = lg(raw / eFEDS deep gas) on the clusters with both, all and below 100 counts.
4. The raw factor of the HSC lensing clusters that lie in the tiles, per tercile.
5. M3 split at its median counts: does the bright half set the stacked factor?

## Checks

- KA: summing the per-cluster likelihoods over RAW13b's own terciles must return its stored `d_s2777` to 0.003.
- KP (plant): 20 random positions with a planted sample-P-like cluster at +0.10 must return +0.10 within 0.03.
- MUTATE: published masses permuted among clusters (seed 7): the rms of delta must at least double.
- If KA or KP fails the word is NOT EVALUABLE.

## Limits stated in advance

- About a dozen clusters: the test separates 0 from +0.094, not 0.00 from 0.02.
- Sample P is brighter than the lensing clusters. Faint-end contamination by unresolved active galaxies is read only
  through E, which shares the instrument.
- Adopts nothing. Changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footing-independent (pure X-ray).
