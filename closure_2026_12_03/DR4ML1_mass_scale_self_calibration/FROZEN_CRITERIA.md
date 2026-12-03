# DR4ML1 frozen criteria: a mass scale by mass class, self-calibrated on close pairs, then applied to the wide pairs

Frozen 2026-12-03, before any script of this lane computed a velocity ratio, a mass factor f, a gamma-hat or a binned
excess. Only the mass columns of the two samples were read (class counts, section 2). Lane id checked free: no folder
`closure_2026_12_03/DR4ML1*` existed and the only commit subject naming DR4ML1 is DR4LED2's ledger pass 2 (88f01dc931),
which records "DR4ML1 not found".

**POST HOC, information only.** No registered word changes: the 250 pc labels and DR4CS1 stay UNDECIDED on both
footings; the frozen pipeline's mass relation stays the registered one. Nothing is adopted. kappa = 1/2 and 5.41 FITTED;
"the fit's normalisation" k is the frozen fit's free nuisance, a different quantity. Footings never pooled (canonical
a0 9.36e-11, alt 1.13e-10 m/s^2). Rule 6 stays ADOPTED. No line of this lane says data confirm, support, rule out or close
anything. Statistical errors only, plus the calibration's own error where stated.

## 0. The question

Each pair's scaled velocity vtilde = v_perp / sqrt(G (M1 + M2) / s) uses the two stars' photometric masses from the
pipeline's M_G -> mass relation. If that relation is off by a factor that depends on stellar mass, the pairs that hold
such stars read too fast (or slow) at every separation. At fixed separation the lower-mass pairs sit at lower internal
acceleration, so a mass-dependent error moves the low-acceleration bins against the anchor bins, and the frozen fit can
report a boost that is a mass error. Close pairs (0.3-2 kAU, internal accelerations about 20-1,000 a0) are Newtonian for
every theory in play and measure the mass scale directly. PROVISIONAL, from memory, not checked here: photometric mass
relations are least certain for the lowest-mass (M-dwarf) stars, where the M_G -> mass mapping depends on metallicity and
on the models' treatment of convection and molecular opacity.

## 1. Samples (read-only; copies verified by sha256 before use, asserted in code)

- **U**: DR4SX1's sample within 250 pc, `real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv`, 23,524
  pairs, sha256 d33195d271bf28f6f961354b84cd1ad9417072f034d06aba1b6818313d07a199 (recorded in DR4SX1's sx1_build.json).
- **V**: DR4UX1's 250-500 pc sample, a session-scratch copy of `ux1_sample_V.csv` (DR4UX1 kept it in scratch, not in git),
  27,418 pairs, sha256 f1e214a6aaa8221a1621f4629e2184fb207a02c422473bdb0d4349fa330060a3 (recorded in DR4UX1's ux1_build.json).
  Not rebuilt: the copy's hash equals the committed record. The path is given to the scripts as an argument and never
  written into a committed file.
- Only pairs at 0.3-30 kAU are used (30-100 kAU pairs dropped). **CAL** = 0.3-2 kAU (calibration). **TEST** = 2-30 kAU.
- **The two registered catalogues** enter as the `in_registered` subsets of U (7,416 pairs) and V (13,111 pairs). Their
  velocities are the registered ones (DR4SX1 K6, DR4UX1 build), but their references here are U's and V's mock skies, which
  are conditioned on U's / V's cuts, i.e. without cut 12 and without the vtilde-error cut. Rows on these subsets are
  information and are compared with DR4BF1 / DR4EST1's registered-catalogue Deltas as a machinery check.
- Stars' error columns, systemic motions and radial velocities from the extracts exactly as DR4SX1 (U) and DR4UX1 (V) load
  them.

## 2. Mass classes (fixed here, from the mass columns alone)

m_hi = max(M1, M2), m_lo = min(M1, M2), catalogue masses in solar masses:

| class | rule | U close / test pairs | V close / test pairs |
|---|---|---|---|
| C1 | m_lo >= 0.8 | 1422 / 771 | 2191 / 3530 |
| C2 | m_hi >= 0.8, 0.5 <= m_lo < 0.8 | 1601 / 1294 | 2734 / 5734 |
| C3 | m_hi >= 0.8, m_lo < 0.5 | 2584 / 2166 | 855 / 1423 |
| C4 | 0.5 <= m_lo, m_hi < 0.8 | 1348 / 675 | 2806 / 2918 |
| C5 | 0.5 <= m_hi < 0.8, m_lo < 0.5 | 3507 / 1879 | 1637 / 1361 |
| C6 | m_hi < 0.5 | 4437 / 1624 | 721 / 394 |

Six classes, every pair in exactly one. Rule kept from the brief: at least 300 CAL pairs per class per sample; a class
below that would be merged into the next lower-mass class (none is below; no merge).

## 3. Mock skies (Newton + Gaia noise + perspective, conditioned on the sample's cuts)

DR4SX1's machinery imported unchanged (`sx1_run`: orbit pool, extended sampler 0.15-200 x s, `mock_x`, `cut_ok`,
`conditioned_sky`, `boost_add`); for V, DR4UX1's `cut_ok_shell` (250 <= d < 500 pc) replaces `cut_ok` in memory exactly as
DR4UX1 does. Two in-memory wrappers only: (i) `mock_x` is wrapped to keep its last output so the mock gN (needed by the
gamma fit) is read; (ii) `boost_add` is wrapped to add this lane's twin hypotheses (section 7). No other lane's file is
edited. R = 64 H0 skies per sample, seeds 20261261000 + k (U) and 20261261500 + k (V); twin skies 20 per hypothesis per
sample, seeds 20261262000 + k (U) and 20261262500 + k (V); bootstrap seed 20261263. Every sky's per-pair (s, vtilde, gN)
is kept on disk in scratch (float32), not in git.

## 4. The measurement

**Velocity ratio.** For a set of pairs P (class x range, vtilde < 6 as DP8 caps): q(P) = median(vtilde_data[P]) / mean over
the 64 H0 skies of median(vtilde_sky[P]). Error: 300 bootstrap resamples of the data pairs (q recomputed, seed 20261263)
in quadrature with the skies' SD / sqrt(64).

**Mass factor (path 1).** f_c = q(class c, CAL)^2, sigma_f = 2 q sigma_q. f is the factor by which the class's pair masses
must be multiplied for the close pairs' scaled velocities to match the Newton mocks (vtilde scales as M^-1/2).

**Second path for f (independent code).** Per class, the ratio of medians in each of the five CAL separation bins (0.3-0.5,
0.5-0.75, 0.75-1, 1-1.5, 1.5-2 kAU) against the skies' per-bin mean medians, bootstrap errors per bin, inverse-variance
pooled to q2, f2 = q2^2. PASS if |f - f2| <= sigma_f for every class in both samples.

**Clean third.** The same f on the cleanest RUWE third (ruwe_max <= 1.0127, DR4SX1's edge, used for both samples as
DR4UX1 did), reported per class; it is information and a variant calibration (section 5), not the primary.

**Mass dependence (word 1, footing-free).** Per sample, chi2 of the six f_c about their inverse-variance mean (5 dof).
**MASS SCALE DEPENDS ON MASS** if p < 0.0027 (3 sigma) in either sample; otherwise **NO MASS DEPENDENCE**. The largest
pairwise z between classes is printed beside it (information).

## 5. Applying the calibration, and how circularity is avoided

Every pair's total mass is multiplied by its class's f (from that sample's CAL pairs): data vtilde' = vtilde / sqrt(f_c),
gN' = gN f_c. The tested pairs are the TEST pairs (2-30 kAU). **The calibration pairs (0.3-2 kAU) and the tested pairs are
disjoint sets of pairs**: no pair that sets f enters the frozen fit (its anchor bins log10 y >= 0.5 are built from TEST
pairs only) or the TEST pool. So the calibration is not fitted to the statistic it then corrects. Cross-check
(information): f fitted on 0.3-1 kAU only, and the residual ratio of the 1-2 kAU pairs per class after that calibration.

The references: the mock skies are Newton with the catalogue masses as the truth; under the calibration, Newton with the
corrected masses has the same vtilde distribution (vtilde is mass-free in Newton) and accelerations gN f_c. So each
reference sky's gN is multiplied by the same per-pair f_c and its vtilde is left unchanged. (Approximation, disclosed: the
noise part of vtilde scales as M^-1/2 and the mass-range cut moves slightly with f; both are neglected.)

Calibration error: 20 draws of the six f_c from independent normals N(f_c, sigma_f) (seed 20261264); the SD of each
calibrated Delta over the draws is added in quadrature to that Delta's sigma.

Variant (information): the same with the clean-third f.

## 6. Statistics after the calibration (each also printed before it)

- **Binned excess**: per separation bin (0.3-0.5, 0.5-0.75, 0.75-1, 1-1.5, 1.5-2, 2-3, 3-5, 5-7, 7-10, 10-15, 15-20,
  20-30 kAU), E = q(bin) - 1 against the H0 skies; close pool (first five), mid pool (last seven), inverse-variance; the
  **rise** = mid - close. (This is the ratio-to-mock form of DR4SX1 / DR4UX1's r_b Delta; before calibration it is
  checked against their pools, information.)
- **gamma-hat**: the frozen fit's maths (bin_medians boot 200, fit_gamma on GRID, via DR4EST1's est1_common.fit_all) on the
  TEST pairs, k free (the frozen fit) and k = 1 fixed. Delta = gamma-hat - mean over the 64 H0 skies of the same fit on the
  same pairs (with the same f applied to the skies' gN after calibration). sigma = max(fit sigma, skies' SD), plus the
  calibration error after calibration. Data fit rng seed 20261203 (as DR4BF1); sky k's fit rng seed 20261265 + k.
- **Brightness thirds** of DR4BF1 (fainter star's G; edges 14.828 / 16.165 within 250 pc and 14.541 / 15.916 in the
  shell, applied to the TEST pairs): Delta per third, k free.
- **250 pc against shell**: Delta_V - Delta_U (k free and k = 1) with its sigma.
- **Registered subsets** (in_registered): Delta, information.

## 7. The decisive comparison: the rise inside each mass class

rho_c = q(class c, TEST) / q(class c, CAL) - 1, error from the same 300 joint bootstrap resamples (both q in each resample)
with the skies' scatter. **rho_c is unchanged by the calibration by construction** (a class-uniform mass factor scales
both q alike), so it is the calibration-free part of the question. Averaged rise rho-bar: inverse-variance mean over the
six classes, per sample and for U and V combined (rho carries no a0; combining the samples is not pooling footings).
Homogeneity chi2 of rho_c across classes printed (information). Expectations: a class-uniform mass-relation error predicts
rho_c = 0 in every class; a gravity law predicts a rise in every class (the TP6-shaped rise per class from the TP6 twin
skies is printed as the size reference); hidden companions predict a rise that scales with the class's contamination
(information: rho_c against each class's top-RUWE-third fraction).

## 8. Words (after the calibration, per footing)

- **BOOST REMOVED BY THE MASS CALIBRATION**: |Delta| < 2 sigma (k free) in U AND in V, AND |rho-bar (U+V)| < 2 sigma.
- **BOOST SURVIVES THE MASS CALIBRATION**: Delta >= 3 sigma (k free) in U OR in V, OR rho-bar (U+V) >= 3 sigma.
- Otherwise **UNDECIDED**.

Distances reported per footing for the calibrated Delta (k free and k = 1), per sample: from Newton (0), from the
slight-boost values (0.0725 canonical / 0.0900 alt) and from the registered 250 pc values (0.1375 / 0.1575), in sigma.

## 9. Twins (mock skies treated exactly as data, each with its own f; 20 skies per hypothesis per sample)

- **TW-M (planted mass-dependent mass error, Newton gravity)**: each star's true mass is phi(m) m with
  phi(m) = 1 + 0.30 max(0, 0.9 - m) (m = 0.3 -> 1.18, 0.5 -> 1.12, 0.8 -> 1.03, >= 0.9 -> 1); the pair's true mass
  factor F = (phi1 m1 + phi2 m2) / (m1 + m2); orbital velocities x sqrt(F); the pipeline mass is unchanged. Continuous
  within a class, so it also tests whether the within-class spread of a smooth error fakes a rise. PASS if (i) word 1 reads
  DEPENDS in >= 80 % of skies (either-sample rule, U-sky k with V-sky k); (ii) for every class and sample, the mean
  recovered f is within 0.02 of the class's mean planted F (over its CAL pairs); (iii) after calibration the canonical
  word reads BOOST REMOVED in >= 75 % of sky pairs, and the mean calibrated Delta (k free) is within 0.02 of 0 in each
  sample on both footings.
- **TW-B (slight boost TP6, correct masses)**: DR4SR1's TP6_canonical (gamma 1.0725 shape). PASS if word 1 reads NO MASS
  DEPENDENCE in >= 80 %; the mean calibrated canonical Delta (k free) differs from the mean uncalibrated one by <= 0.025 in
  each sample and is >= +0.04 in each sample (not calibrated away).
- **TW-B2 (a strong boost, gamma 1.25 shape, canonical, correct masses)**: PASS if the canonical word reads BOOST SURVIVES
  in >= 80 % of sky pairs.
- **TW-C (companions)**: DR4SX1's COMP (0.10 km/s per axis added on a random half). Reported for what it reads (f per class,
  rho-bar, words); no pass or fail.
- **TW-D (a mutated class)**: f = 1.15 planted on C3 only (uniform, orbital velocities x sqrt(1.15)), every other class 1.
  PASS if C3's recovered f sits >= 3 sigma above the inverse-variance mean of the other five in >= 80 % of skies in each
  sample.
- **NULL (H0 twin skies)**: word 1 reads NO MASS DEPENDENCE in >= 90 % of sky pairs; the words' rates are printed.

A failed twin is reported; the affected word then reads "NO WORD (twin failed)" with the frozen rule's reading printed
beside it.

## 10. Disclosure: results already seen before this freeze

DR4EST1 (gamma-hat blind to a uniform scale; k-free Deltas +0.136 / +0.154 at 250 pc and +0.085 / +0.075 in the shell; the
shell about 6 % high everywhere; r_b carried by low-mass and faint thirds; gamma-hat by the middle brightness third);
DR4BF1 (brightest third near Newton, middle third +0.27 / +0.28 within 250 pc and +0.16 / +0.19 in the shell);
DR4CT1 (fainter star's magnitude describes the excess best); DR4TR1 (no companion model reproduces the thirds);
BMS1 (SB2 dynamical masses 4 % below the chain's relation, r = 0.958 +- 0.010, from bins M_G 0.6-9, i.e. stars above about
0.47 solar masses; M_G 9-11 not evaluable, so the lowest-mass stars, where most wide-binary stars sit, are not covered;
per-bin r 0.87-0.93 at M_G 3-7, 1.00 at 7-8, 1.09 at 8-9); DR4SX1 (close-pair excess +0.038 +- 0.006 at 0.3-2 kAU in U,
at the 2-30 kAU level); DR4UX1 (close +0.061, mid +0.107 in V; combined rise +0.032 +- 0.008; companions also make a rise);
DR4SC1 / DR4CP1 (the machinery). No per-mass-class velocity ratio of these samples has been seen.

## 11. Compute and records

`caffeinate -i nice -n 17 python3 -I -B`, at most 4 worker processes, checkpoints in scratch, no network, no new data.
Commits: this file alone; then code and compact outputs; then RESULT.md. Changes after this commit go in an append-only
DEPARTURES.md.
