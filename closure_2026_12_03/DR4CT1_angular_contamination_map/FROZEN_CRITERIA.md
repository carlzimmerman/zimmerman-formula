# DR4CT1 frozen criteria: does the DR4 wide-binary excess follow angular separation (a neighbour's light) or physical separation?

**POST HOC, information only.** No registered word changes in either direction: the registered 250 pc labels and DR4CS1's
registered word stay UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED (the gamma fit's normalisation in section 7 is
the pipeline's nuisance factor, a different quantity). Footings never pooled. Rule 6 stays ADOPTED. Nothing is adopted.
Nothing written by this lane will say that data confirm, support, rule out or close anything.

Written 2026-12-03 and committed alone, before any cell of this lane's maps or fits has been computed. Later changes go in an
append-only `DEPARTURES.md`.

## 0. Disclosure: what was already seen before these criteria were written

- **ASX1 (closure_2026_12_03/ASX1_angle_vs_au_excess, same day) asked a closely related question** on the same two samples
  with the same estimator: angle at fixed AU alpha = -0.084 +- 0.033 per decade (z -2.5), AU at fixed angle beta = +0.147 +-
  0.039 (z +3.8); its word was NO WORD because its angle-only and AU-only twins failed (caught in under 8 of 10 skies). Its
  (s x theta) cell tables for U and V (theta edges 0, 2, 3, 5, 8, 13, 20, 40, 80 arcsec) were read before this file. Its
  test 2 found the excess rising at fixed s with the fainter star's G (+0.072, z 7.4), the redder star's bp_rp, RUWE_max
  (+0.093, z 10.0) and relative parallax error, flat in |b|, ecliptic latitude and ipd_frac_multi_peak; distance +0.028
  (z 3.0). Its post hoc note: an artefact in mas/yr also rises with AU at fixed angle; the sign of alpha leans to the angle
  artefact's side. **This lane differs from ASX1** in: magnitude-difference and fainter-star maps; a common-cell likelihood
  comparison of one- and two-variable descriptions including distance, magnitude, magnitude difference and RUWE; a
  across-distance-slice decoupling test with equal parameter counts; a collapse test between samples; twins planted as
  pure functions of one variable (theta, s or d) in the scaled velocity; the close bright-plus-faint excess against theta
  and magnitude difference; a sky-isolated cut with gamma-hat.
- DR4UX1: at the same s, V reads about twice U (+0.107 vs +0.055 at 2-30 kAU, 4.6 sigma; +0.061 vs +0.038 at 0.3-2 kAU).
- DR4FR1: no frame term of the needed size; STRADDLE minus SAME close (0.3-2 kAU) excess +0.039 +- 0.010, wide none; its
  gamma-hat per class on the registered catalogues (250 pc canonical full F 1.1375, alt 1.1500; shell 1.0500 / 1.0450).
- DR4OF1, DR4BF1, DR4RV1, DR4SC1: excess larger in fainter, high-RUWE pairs and in the farther sample; brightest near Newton.
  DR4TR1: a hidden-companion model reproduces the level, not the between-sample pattern.
- Counts only (no velocity read), taken to set the edges below: in 0.3-30 kAU, U has 23,308 pairs, V 26,304; theta counts
  per bin [0,1,2,4,8,16,32,64,inf] U 0/528/4,299/6,201/5,068/3,420/2,186/1,606, V 17/1,466/5,848/7,354/5,639/3,535/1,958/487;
  G of the fainter star runs to 17.0 (sample cut), terciles near 14.8 and 16.2; |Delta G| counts per [0,1,2,4,inf]
  U 7,776/4,431/5,929/5,172, V 9,751/5,974/7,459/3,120; pairs with theta >= 8 arcsec: U 12,280, V 11,619 (V has none at
  0.3-2 kAU); theta >= 16 arcsec: U 7,212, V 5,980.

## 1. Samples (read-only)

- **U**: DR4SX1's sample within 250 pc (`real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv`, extract
  `real_research/data/widebinaries/dr4_extract`).
- **V**: DR4UX1's 250-500 pc shell sample `ux1_sample_V.csv`, used as a session-scratch copy whose sha256 must equal the
  committed record (`DR4UX1_union_rise_with_separation/ux1_build.json`: f1e214a6aaa8221a1621f4629e2184fb207a02c422473bdb0d4349fa330060a3);
  the code refuses to run on a mismatch. Extract: the shell side extract.
- Range 0.3-30 kAU for every map and fit (sections 2-5). Section 7's gamma-hat uses the registered catalogues (250 pc 7,416
  pairs; shell 13,111 pairs) as DR4FR1 did.
- Machinery: ASX1's `asx1_run.py` (which imports DR4SX1's `sx1_run.py` and DR4CS1's mocks) is imported read-only for the
  loaders, the conditioned Newton skies and the planted-hypothesis hook. For gamma-hat, DR4FR1/DR4SC1/DR4UG1's loaders and
  fit (`sc1_common.fit_set`) are imported read-only.

## 2. Estimator

Per pair, the scaled velocity x = vtilde / m_j, where m_j is the thermal-eccentricity model's median vtilde in the pair's
s-bin j (s-bin edges 0.3, 0.5, 1, 2, 5, 10, 30 kAU, ASX1's), pairs with vtilde >= VTCAP left out (the pipeline's cap).
For any set of pairs (a cell), r = median(x) - 1, and **Delta = r(data) - mean over 64 conditioned Newton skies of r(mock)**
for the same pairs (mock s-bin and normalisation from the mock's own s; every other label from the data). Error sigma =
sqrt(bootstrap SD of the data median (100 resamples)^2 + SD over skies^2 / 64). Cells with fewer than 100 data pairs are
not used (maps print them as '.'). Known-answer check KA: on the single cell U, 0.3-0.5 kAU, r equals DR4SX1's
`sepbins_data` ratio exactly; the run stops if not. Skies: 64 per sample, H0 (Newton, thermal e), this lane's seeds
(U 20261251000 + k, V 20261252000 + k).

## 3. Maps (step 1; printed, no word)

Per sample, Delta (sigma) [n] in cells of:
- (a) theta [0, 2, 4, 8, 16, 32, 64, inf] arcsec x |Delta G| [0, 1, 2, 4, inf] mag;
- (b) theta x fainter-star G [<13, 13-15, 15-16, 16-17.01];
- (c) s-bins (section 2) x |Delta G| (the physical-separation comparison);
- (d) the same three maps restricted to the close pool 0.3-2 kAU (for section 6).

## 4. Descriptions and the decoupling test (step 2)

Common base partitions (cells with >= 100 pairs; each cell carries the data medians of its pairs' log10 s, log10 theta,
log10 d, G_faint, |Delta G|, log10 RUWE_max):
- **P0** = sample x distance slice x s-bin; slices (0, 125, 190, 250, 310, 375, 440, 500] pc (DR4UG1's DSL).
- **P_G** = P0 x fainter-star G class [<15.0, 15.0-16.2, >= 16.2].
- **P_dm** = P0 x |Delta G| class [0-1, 1-2, 2-4, >4].
- **P_R** = P0 x RUWE_max tercile (tercile edges computed within each sample from RUWE alone, before any velocity).

Descriptions, each a weighted least-squares fit to the cells (chi2 with the section-2 sigmas, no inflation):
- constant (1 parameter);
- one-variable: a + b x + c x^2 (3 parameters) with x = log s, log theta, log d, G_faint, |Delta G|, log RUWE_max;
- pairs: a + b1 x + c1 x^2 + b2 y + c2 y^2 (5 parameters) for (theta, s), (theta, d), (s, d), (theta, G_faint),
  (s, G_faint), (theta, |Delta G|), (s, |Delta G|), (theta, RUWE), (s, RUWE), (d, G_faint).
Reported: chi2, dof, and Delta chi2 = chi2(constant) - chi2(description), for every description on every partition
(s, theta, d on all four; the magnitude / RUWE variable on its own partition).

**Decoupling test (primary, on P0):** D_ts = chi2(s description) - chi2(theta description), equal parameter counts.
Within one distance slice theta and s are nearly proportional; across slices they are not, and the slice structure of P0
is what separates them. Information (no word): within-slice version, chi2 of [slice intercepts + b x + c x^2] for x = log s
vs x = log theta.

**Collapse test:** per sample, Delta in theta bins (section 3 edges) pooled over everything else; over the bins where both
samples have >= 150 pairs (at least 2 such bins), chi2_diff = sum (Delta_U - Delta_V)^2 / (sigma_U^2 + sigma_V^2), p from
chi2 with that many dof. **The samples collapse onto one curve in theta if p >= 0.0455** (2 sigma). The same in s-bins
(section 2 edges) for the collapse in s.

## 5. Words (thresholds frozen here)

Margin M = 9 (chi2 units, equal parameters).
- **EXCESS FOLLOWS ANGULAR SEPARATION**: D_ts >= M, and chi2(constant) - chi2(theta) >= M on P0, and the samples collapse
  in theta (p >= 0.0455).
- **EXCESS FOLLOWS PHYSICAL SEPARATION**: D_ts <= -M, and chi2(constant) - chi2(s) >= M on P0, and the samples collapse in s.
- **EXCESS FOLLOWS NEITHER (say which)**: neither of the two above, and at least one of: chi2(d) <= min(chi2(theta),
  chi2(s)) - M on P0; chi2(G_faint) <= min(chi2(theta), chi2(s)) - M on P_G; the same for |Delta G| on P_dm, RUWE on P_R.
  The carrier named is the one with the largest margin; every qualifying carrier is listed.
- **UNDECIDED** otherwise.

The word is given only if every twin in section 8 passes and the second path agrees; otherwise the word is
"NO WORD (which twin or check failed); the rule alone gives <word>", as ASX1 did.

## 6. The close bright-plus-faint excess (step 3; information, no word)

On the close pool (0.3-2 kAU), per sample and combined (inverse-variance): Delta in theta x |Delta G| cells (map 3d);
the fit Delta = a + b log10 theta + c |Delta G| on those cells (cells >= 100 pairs), with b, c and their z; DR4FR1's
STRADDLE minus SAME close excess recomputed with this estimator (classes from `fr1_common.classes` on bright / faint G).
Neighbour signature = c > 0 and b < 0 (rising toward small theta and large difference), each read at |z| >= 2.
Quality columns available in the extract: per-star `ruwe` and `ipd_frac_multi_peak` (astrometric_excess_noise and the
image-parameter harmonic amplitude are not in the extract; nothing is fetched). Reported: the fainter star's median RUWE
and the fraction with ipd_frac_multi_peak > 0 in the same theta x |Delta G| close cells (data only), against the brighter
star's; and the STRADDLE - SAME close excess repeated on pairs whose fainter star has RUWE < 1.2 and
ipd_frac_multi_peak = 0.

## 7. The sky-isolated subset (step 4; reported whatever the word)

**Sky-isolated = theta >= 8 arcsec** (fixed here; theta >= 16 arcsec printed as information). On it, per sample:
- flat offset: pooled Delta over 0.3-30 kAU (inverse-variance over the s-bins with >= 100 pairs);
- rise: Delta(2-30 kAU) - Delta(0.3-2 kAU), defined only where both pools have >= 150 pairs (V has no close isolated pairs:
  printed as "not defined");
- gamma-hat on the registered catalogues restricted to theta = 1000 s / d >= 8 arcsec, per footing (canonical a0 9.36e-11,
  alt 1.13e-10; never pooled), normalisation free (F) and fixed at the full catalogue's own fitted value (K), with
  `sc1_common.fit_set`; against 64 conditioned Newton mocks per sample (H0, this lane's seeds 20261253000 + k (250),
  20261253500 + k (shell), fit seed 20261253900 + k) giving the Newton reference and its SD; and against the declared
  slight-boost shape value (1.0725 canonical / 1.0900 alt) and the registered 250 pc value (1.1375 canonical / 1.1575 alt).
  Distances reported in units of the larger of the fit sigma and the mock SD.

## 8. Twins and checks (all must pass for a word)

Mock skies built on the real positions, distances, magnitudes and errors (the H0 conditioned sky with a planted factor on
the velocity), 10 skies per twin, U and V together, read with the full section 4-5 rule on P0 (and the partition named):
- **TT (theta only)**: velocity x (1 + 0.08 (4 arcsec / theta)^0.5). Pass if read EXCESS FOLLOWS ANGULAR SEPARATION in
  >= 8 of 10.
- **TS (s only, analytic)**: velocity x (1 + 0.06 (s / 2 kAU)^0.3). Pass if read PHYSICAL in >= 8 of 10.
- **TC (the companion recipe)**: the pipeline's COMP hypothesis (fixed added velocity). Pass if read PHYSICAL in >= 8 of 10.
- **TG (a gravity shape)**: H2_canonical (the bare law). Pass if read PHYSICAL in >= 8 of 10.
- **TD (distance only)**: velocity x (1 + 0.12 d / 500 pc). Pass if neither ANGULAR nor PHYSICAL in >= 8 of 10 and
  chi2(d) <= min(chi2(theta), chi2(s)) - M on P0 in >= 8 of 10.
- **TN (Newton)**: pass if neither ANGULAR nor PHYSICAL in >= 8 of 10.
- **TM (mutated cell)**: one P0 cell of the stored data table is shifted by +5 of its sigmas in a copy; the second path's
  cell-by-cell comparison must flag exactly that cell.
- **Second path** (`ct1_check.py`, own code): recomputes the P0 cells from the stored per-pair data and sky arrays with
  its own median and its own bootstrap stream, refits constant / theta / s / d with numpy lstsq. Pass if every P0 cell
  Delta agrees within 0.25 sigma of the main path and D_ts agrees within 3 chi2 units and has the same sign.

## 9. Not claimed

Angle and distance are one axis at fixed AU (s = theta d); this lane separates them only through the distance slices and
the two samples. A theta-following excess would point to an instrumental neighbour effect or anything else that scales with
angle; it would not identify the cause. The model is thermal-eccentricity Newton; no systematic beyond the bootstrap and
the mock-mean error is added. Compute: `caffeinate -i nice -n 17 python3 -I -B`, at most 5 processes. No network, no new
data.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
