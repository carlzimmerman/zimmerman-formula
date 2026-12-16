# LIP1 frozen criteria: form B against Li et al.'s published spectroscopically isolated lensing profile

Committed alone, before any model number and before any profile value is graded. Changes after this commit go in
DEPARTURES.md, committed alone before the number they touch.

## 1. Question and data

Li, Dawson, Kilbinger, Lin, Luo and Zheng (arXiv:2612.18036) publish, on Zenodo record 25262072 (CC BY 4.0;
`_external_data/li2026_wlrotation_zenodo_25262072/`, zip md5 d75b4faa10beac4da422cdf7464e38f8, every file in its
SHA256SUMS verified), stacked excess-surface-density profiles with jackknife covariances (64 realisations) around DESI DR1
BGS centrals isolated with spectroscopic redshifts, measured on DECADE and DES Y3 shear (an independent shear from KiDS).

**Question:** does form B's predicted Delta Sigma(R) match the 1-Mpc-veto profile, in particular at 0.5-1.1 Mpc?

**What was seen before this file.** The README, the file list, the radial grid (20 bins, 0.056-4.46 Mpc), the first data
row of `lensing/combined/clean1_delta_sigma.csv` (the innermost point, 40.8 Msun/pc^2 at 0.056 Mpc), the sample-count
table, the effective redshifts (clean1 0.194, clean2 0.214), and the opening of `fits/halo_models.json` (their NFW fit to
LOW). No other profile value has been read. LSI1 (this record, same day) found the outer signal around a KiDS-matched
subset at the KiDS-Legacy systematics floor; that is why this lane uses their measurement.

**PRIMARY data:** `lensing/combined/clean1_delta_sigma.csv` and `_covariance.npy` (1-Mpc veto, 66,218 lenses).
**Secondary (information):** `clean2` (2-Mpc veto). **Control data:** `clean1_cross_sigma` (K2), and
`redshift_injection/delta_sigma_spec`, `delta_sigma_noisy`, `delta_sigma_noisy_minus_spec` (K3).

## 2. Model (form B, the record's CENTRAL lens term)

Per lens: M_b = mgal_of(log M*) (the record's gas formula), with the record's CENTRAL stellar-mass corrections (KRR1
`components` cmode "central": +0.095 dex for all lenses, +0.15 dex more for early types; early = DESI QUIESCENT true).
Profile: the rule-6 enclosed mass M3(r) = M_b (1 + M3_R6(x)), x = r / r_M, node variant c (fragility: m, p), from the
ISO1 / KRR1 harness, projected with KRR1's `cyl_from_M3` and `esd_from_M2`, plus the host-contamination term at
c_F = 0.013 as in CENTRAL. **No neighbour term** (the veto removes neighbours above half the lens mass; lighter neighbours
are not counted, which makes the model low at large R, the side that favours a data-above-model reading) and no two-halo
term (as in CENTRAL). Both footings (a0 = 9.3603e-11 and 1.1312e-10 m/s^2), never pooled.

**Lens population (Li's masses are not published).** Rebuilt from the DESI DR1 BGS group catalogue with LSI1's frozen
1-Mpc veto and completeness guard (FROZEN_CRITERIA of LSI1, section 2) over the whole catalogue (no footprint cut), with
APP_MAG_R <= 18.75 standing in for Li's z-band 17.75 limit, 0.05 <= z <= 0.50, 8.5 <= LOGMSTAR < 12.0. The stack is the
equal-weight mean of per-lens model profiles. Information variant: weights proportional to D_l(z)^2 (low-z lensing weight).
The reconstructed count is printed beside Li's 66,218.

## 3. Grade and words (per footing)

Radius groups (Li's bins assigned by centre): G100 0.08-0.13, G200 0.15-0.25, G300 0.28-0.45, G1M 0.5-1.1,
G3M 1.3-2.7 Mpc. A per group = GLS amplitude of model against data on the group's sub-covariance; passes if
|A - 1| <= 2 sigma. chi^2 over all bins in 0.08-2.7 Mpc with the Hartlap factor (64 - p - 2) / 63, passes at p >= 0.01.

- **D-ABS:** Li's Delta Sigma as published.
- **D-SHAPE:** data divided by the GLS amplitude of the model over G100 + G200; G300, G1M, G3M graded, chi^2 over their bins.

Words: **PASSES ON LI'S ISOLATED PROFILE** if both forms pass; **FAILS ON LI'S ISOLATED PROFILE** if a group fails on both
forms or chi^2 fails on both; **SPLIT** otherwise. Failing groups and the sign of A - 1 are named. **NOT EVALUABLE** if a
control fails (would-be words printed). **Headline**, printed whatever the word: A at G1M, next to KLG1's 1.217 / 1.209.

## 4. Controls

| control | line |
|---|---|
| K1 data integrity | every file in Li's SHA256SUMS verifies; covariances symmetric positive definite |
| K2 cross shear | clean1 cross component, chi^2 against zero over 0.08-2.7 Mpc with its covariance (Hartlap): p >= 0.01 |
| K3 Li's effect visible | redshift_injection noisy-minus-spec Delta Sigma, inverse-variance mean over 0.5-1.1 Mpc, >= +2 sigma |
| K4 model reproduction | the lens-term code, given KLG1's HF230 mass-bin histograms, reproduces the harness's CENTRAL "base" stack for HF230 to 1e-8 (canonical, bin 3) |
| MUTATE | model multiplied by 10^-0.185 at G1M must fail that group on both footings (separate outputs) |
| Lean | LIP1.lean encodes each group's A and sigma, chi^2 and p, and the word rule; exit 0; the negated mutant fails |

## 5. Scope

Information for Carl's decision on G11a; does not change G11a's frozen word (FAILS). kappa = 1/2, 5.41 and L* FITTED.
Footings never pooled. Cold dark energy is a gravitating field component, never a particle. Adopts nothing.
