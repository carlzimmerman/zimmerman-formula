# DR4KN1 frozen criteria: does the excess scale with acceleration (G M / s^2) or with orbital speed squared (G M / s)?

Frozen 2026-12-03, before any script of this lane computed a velocity ratio, a cell excess or a fit. Only the separation,
mass and distance columns of the two samples were read (`kn1_precount.py`, output `kn1_precount.out`: mass edges and
pairs per cell). Lane id checked free: no folder `closure_2026_12_03/DR4KN1*` existed and
`git log --all --format=%s | grep -c DR4KN1` returned 0.

**POST HOC, information only.** No registered word changes: the 250 pc labels and DR4CS1 stay UNDECIDED on both footings.
Nothing is adopted. kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 9.36e-11, alt 1.13e-10 m/s^2): no a0
enters the data statistic; a0 enters only the planted law templates, per footing, and so the words are given per footing.
Rule 6 stays ADOPTED. No line of this lane says data confirm, support, rule out or close anything. Statistical errors only.

## 0. The question

A law of gravity makes the excess a function of the internal Newtonian acceleration G M / s^2 = G (M^(1/2) / s)^2. A fixed
added velocity dv (hidden inner companion) makes the excess a function of dv^2 / (G M / s), i.e. of M / s. Write the
scaling variable as

    z_p = p log10(M / Msun) - log10(s / kAU),

so that a function of z_p is a function of M^p / s. **p = 1/2: acceleration (law); p = 1: orbital speed squared (added
velocity); p = 0: separation only.** Pairs of different mass M at the same separation s separate the three. The textbook
values are not assumed for the estimator: section 5 measures in mocks which p each planted input gives.

## 1. Samples (read-only; sha256 verified in code before use)

- **U**: DR4SX1's sample within 250 pc, `real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv`, 23,524 pairs,
  sha256 d33195d271bf28f6f961354b84cd1ad9417072f034d06aba1b6818313d07a199.
- **V**: DR4UX1's 250-500 pc sample, a session-scratch copy of `ux1_sample_V.csv` (DR4UX1 kept it out of git), 27,418 pairs,
  sha256 f1e214a6aaa8221a1621f4629e2184fb207a02c422473bdb0d4349fa330060a3 (= DR4UX1's ux1_build.json record). **Not
  rebuilt: the copy's hash equals the committed record.** Its path is passed as an argument, never written into a committed
  file.
- Pairs at 0.3-30 kAU only (U 23,308, V 26,304). vtilde < 6 (DP8's cap) inside every median.
- Loading, star columns and mock machinery exactly as DR4ML1 (`ml1_common.load`, `setup_mocks`; DR4SX1's `sx1_run` with
  DR4SR1's and DR4ML1's in-memory wrappers; for V, DR4UX1's `cut_ok_shell`), imported read-only. Companion skies through
  DR4TR1's `tr1_rb.cond_sky` (imported read-only; its `mock_c` wrapped in memory only to keep the mock's pipeline mass).

## 2. The grid (fixed here from non-velocity columns)

- **Total-mass classes** (M = M1 + M2, the set's own pipeline masses; for the data the catalogue masses): edges at the
  pooled U+V quintiles of M over 0.3-30 kAU, rounded: **K1 M < 0.98, K2 0.98-1.24, K3 1.24-1.51, K4 1.51-1.86, K5 >= 1.86**.
  Class median log10 M: U -0.098 / 0.044 / 0.136 / 0.220 / 0.334; V -0.037 / 0.050 / 0.138 / 0.223 / 0.334.
- **Separation bins** (the set's own observed s, kAU): 0.3-0.5, 0.5-0.75, 0.75-1, 1-1.5, 1.5-2, 2-3, 3-5, 5-7, 7-10, 10-15,
  15-20, 20-30 (DR4ML1's twelve).
- **Cells used**: those with >= 30 data pairs (from `kn1_precount.out`): all 60 in U; 58 in V (V K1 x 20-30 kAU, 25 pairs, and
  V K5 x 0.3-0.5 kAU, 16 pairs, dropped). The same cell list is used for every mock set of that sample.

## 3. Cell excess and its error

For a set X (the data, or a mock sky treated as data) and the 64 reference Newton skies k of the same sample (each binned by
its own s and its own pipeline M):

    E_X(cell) = median(vtilde_X in cell) / R(cell) - 1,   R(cell) = mean_k median(vtilde_k in cell).

**sigma(cell)** = SD over the 64 reference skies of median_k / R, times sqrt(1 + 1/64). The same sigma is used for the data
and for every mock set (one rule). Information: a 300-resample bootstrap of the data pairs per cell (seed 20261273) is
printed beside it. Cells are disjoint sets of pairs; chi-squared is diagonal.

Reference skies: **H0 (Newton, conditioned on the sample's cuts), R = 64**, seeds 20261270000 + k (U) and 20261280000 + k (V).

## 4. The three descriptions and the free exponent

For each p, the model is

    E(cell) = o_c + A * L((z_p(cell) - z0) / w),   L(u) = 1 / (1 + exp(-u)),   w = 0.25 dex fixed,

with z_p(cell) = p <log10 M> - <log10 s> (means over the set's own members of the cell), o_c a free flat offset per mass
class (5), A a free amplitude (either sign) and z0 a free onset: **7 free parameters at every fixed p.** For fixed (p, z0) the
model is linear in (o_c, A) and is solved by weighted least squares; z0 is scanned on a 0.01 dex grid from min(z_p) - 0.5 to
max(z_p) + 0.5 over the used cells; chi2(p) = minimum over z0.

- **Descriptions**: ACCELERATION = chi2(p = 1/2); ORBITAL SPEED = chi2(p = 1); SEPARATION ONLY = chi2(p = 0). Same number of
  free parameters. Reported per sample and summed over U + V (independent samples; separate o_c, A, z0 per sample), with
  the differences chi2(1) - chi2(1/2) and chi2(0) - chi2(1/2).
- **Exponent (path 1)**: p scanned from -1.0 to 2.5 in steps of 0.02; p-hat = argmin chi2(p); its error sigma_p = half the
  width of the chi2 <= min + 1 interval (if an end of that interval is not reached inside the scan, the error is taken as
  the distance from p-hat to the scan edge on that side and the row is flagged "open"). **Combined** p = inverse-variance
  mean of p-hat(U) and p-hat(V) (two independent measurements), with its error. Information: the joint profile
  chi2_U(p) + chi2_V(p).
- **Second path (independent code, `kn1_second_path.py`)**: per sample, E(cell) = o_c + A L((-<log10 s> - t_c) / w) with a free
  onset t_c per mass class (shared A, w = 0.25), fitted by scipy least_squares; then the weighted straight line
  t_c = z0 - p2 <log10 M>_c (class means over used cells) gives p2 and its error; combined as in path 1. **PASS** if
  |p-hat - p2| <= max(sigma_p, sigma_p2) for the data in each sample and for the combined value.

## 5. Templates through the same mocks (what p each planted input really gives in this estimator)

Mock skies treated exactly as data (own s, own pipeline M, same cells, same sigma, same fit), 40 per template per sample:
skies 0-19 are **calibration** skies, skies 20-39 are **power** skies. Seeds 20261270000 + 1000 v + k (U) and
20261280000 + 1000 v + k (V), template index v below; tag 91.

| v | template | what is planted |
|---|---|---|
| 1 | H0tw | Newton (twin and null) |
| 2 | TP6_canonical | the pipeline's declared shape gamma_of_y with gamma 1.0725, canonical a0, external field (DR4SR1) |
| 3 | TP6_alt | the declared shape with gamma 1.0900, alt a0, external field (DR4SR1) |
| 4 | H2_canonical | the bare unscreened law (Arm A, B_M1), canonical (DR4SX1 / DR4CS1) |
| 5 | H2_alt | the bare unscreened law, alt |
| 6 | COMP | DR4SX1's fixed added velocity (0.10 km/s per axis on a random half) |
| 7 | CC | DR4TR1's central companion population (Gaia response, star-level cuts 7, 8, 13) |
| 8 | CHI | DR4TR1's HI corner (fraction x 1.5, mu_P 4.6, q^-0.5, e < 0.5) |

The external field enters every law template through `gamma_of_y(y, gamma, y_extN(a0))` or B_M1 as those lanes coded it.
**Template exponents**: p_h = median over the 20 calibration sky pairs of the combined p (section 4), with SEM = 1.2533 SD /
sqrt(20); also per sample and the mean chi2(1) - chi2(1/2). Reported for every template.

The **law reference** for footing f is p_L,f = p_(TP6_f) (the project's slight-boost shape). The **companion reference**
is p_C = p_(CC) (the central population). Both from calibration skies only.

## 6. Assignment rule and words (per footing)

For a set with combined p-hat and error sigma: d_L = |p-hat - p_L,f| / sqrt(sigma^2 + SEM_L^2), d_C likewise with p_C.

- assigned **ACCELERATION** if d_L < 2 and d_C >= 3;
- assigned **ORBITAL SPEED** if d_C < 2 and d_L >= 3;
- otherwise not assigned. (The "2 sigma" variant replaces 3 by 2; reported for power only.)

**Power** (power skies 20-39, sky pair k = U sky k with V sky k): rec_L,f = fraction of TP6_f sky pairs assigned
ACCELERATION; rec_C = fraction of CC sky pairs assigned ORBITAL SPEED. Also printed for H2_f, COMP and CHI (each against its
own description: H2 and TP6 -> ACCELERATION, COMP / CC / CHI -> ORBITAL SPEED), at 3 and at 2 sigma.

Words, per footing, in this order:
1. **NO POWER** if rec_L,f < 0.5 AND rec_C < 0.5.
2. **EXCESS SCALES WITH ACCELERATION** if the data are assigned ACCELERATION.
3. **EXCESS SCALES WITH ORBITAL SPEED** if the data are assigned ORBITAL SPEED.
4. Otherwise **UNDECIDED**.

If p_L,f and p_C lie within 2 SEM-combined of each other, the estimator cannot tell the inputs apart; NO POWER will then
follow from rule 1, and that is printed.

## 7. Twins (must bite; power skies)

- **TW-L**: planted unscreened law H2_f is assigned ACCELERATION in >= 50 % of sky pairs (per footing).
- **TW-C**: planted HI-corner companions CHI are assigned ORBITAL SPEED in >= 50 % of sky pairs.
- **TW-N**: Newton (H0tw) is assigned neither in >= 90 % of sky pairs (per footing).
- **TW-X (mutated cell)**: on each H0tw power sky, the vtilde of the pairs in cell K3 x 3-5 kAU is multiplied by 1.15; caught
  if that cell's standardised residual from the set's best free-p fit is >= 3 in >= 80 % of skies in each sample.

A failed twin is reported, and the word then reads **NO WORD (twin failed)** with the frozen rule's reading printed beside
it; except that when the word is NO POWER, a failure of TW-L or TW-C is the same lack of power and is printed, not used to
replace NO POWER.

## 8. Information rows (no word)

Data cell table (E, sigma, bootstrap sigma, count); best-fit parameters of each description; the joint profile; the rows on
the cleanest RUWE third (ruwe_max <= 1.0127, the same cells, references from the same skies restricted to the same pair
indices; cells with < 15 pairs dropped).

## 9. Disclosure: results already seen before this freeze

DR4ML1 (f per six mass classes m_hi / m_lo from close pairs, -5 % to +22 %, flat in the cleanest RUWE third; within-class rise
+0.040 +- 0.007, U +0.021 +- 0.011, V +0.055 +- 0.010; rise about equal across its classes; TP6 twin +0.011 to +0.036 per
class, COMP twin +0.016 to +0.056); DR4UX1 (V close +0.061, mid +0.107; combined rise +0.032 +- 0.008); DR4SX1 (U close
+0.038, mid +0.054); DR4TR1 (central companions: level about right, close excess too high, rise too small; HI corner far too
high); DR4CT1 (from the brief only: distance separated angle from separation). No velocity statistic binned by total mass
and separation together has been computed or seen by this lane. Pair counts per cell (`kn1_precount.out`) were seen.

## 10. Compute and records

`caffeinate -i nice -n 17 python3 -I -B`, at most 5 worker processes, skies (float32 s, vtilde, M) in session scratch, not in
git. No network, no new data. Commits: this file alone; then `kn1_precount.py` with its output, the code and compact
outputs; then RESULT.md. Changes after this commit go in an append-only DEPARTURES.md.
