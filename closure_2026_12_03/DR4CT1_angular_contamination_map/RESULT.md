# DR4CT1 result: does the DR4 wide-binary excess follow angular separation or physical separation?

**POST HOC, information only. No registered word changes in either direction.** The registered 250 pc labels and DR4CS1's
registered word stay UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED (the gamma fit's normalisation is the
pipeline's nuisance factor, a different quantity). Footings never pooled. Rule 6 stays ADOPTED. Nothing is adopted. Nothing
here says data confirm, support, rule out or close anything.

Criteria `FROZEN_CRITERIA.md`, committed alone first (5ea9ad0b41), before any cell was computed; it discloses that ASX1 had
already asked a related question on the same samples. Code and outputs 0ada929975. Departures D-CT1-01 and D-CT1-02.
Samples: U = DR4SX1's 23,524 pairs within 250 pc; V = DR4UX1's 27,418 pairs at 250-500 pc, from a session-scratch copy whose
sha256 matches the committed record (f1e214a6...). Every map and fit uses 0.3-30 kAU. No network was used.

## The word

**NO WORD: twins TS (read PHYSICAL in 6 of 10 skies) and TC (5 of 10) failed. The frozen rule alone gives EXCESS FOLLOWS
NEITHER: the fainter star's magnitude carries it (margin 31 chi2), and RUWE also qualifies (margin 9.4).**

**In plain words.** The excess does not follow the angle on the sky. At the same angular separation, the farther sample
still has about twice the excess of the nearer one in every angle bin (chi2 45.9 for 7 bins, p < 1e-4). Across the distance
slices, physical separation describes the excess better than angle by 32 chi2 units, with equal numbers of parameters. But
physical separation does not bring the two samples onto one curve either (p 1e-4), and distance alone does about as well as
separation. The fainter star's magnitude does clearly better than angle or separation. Separation and magnitude together do
best. A planted angle-only effect was correctly read as angular in 9 of 10 mock skies, so this test can see an angle effect.
But two of the physical-separation checks (a pure s-shape and the companion recipe) were read as physical in only 6 and 5
of 10 skies, so the frozen rule's word is not given. In the close pairs, the fainter star's quality columns do show a
neighbour's influence (more multi-peak images and higher RUWE at small angles and large magnitude differences). The velocity
excess does not follow that pattern. The extra excess in close bright-plus-faint pairs stays the same when the fainter star
is restricted to clean astrometry. Cutting to sky-isolated pairs (angle >= 8 arcsec) does not remove the excess. In the far
sample it is larger in that subset, because those pairs are the widest ones.

## Step 2: descriptions (chi2 / dof; Delta chi2 against a constant; one-variable quadratic, 3 parameters; pairs 5)

| partition (cells) | constant | s | theta | d | own variable | best pair |
|---|---|---|---|---|---|---|
| P0 = sample x distance slice x s-bin (40) | 101.7 / 39 | 58.7 (+43.0) | 90.7 (+11.0) | 61.1 (+40.6) | | theta+s = s+d 32.5 (+69.2); theta+d 37.9 |
| P_G (x G_faint class) (112) | 244.4 / 111 | 203.8 (+40.5) | 235.3 (+9.0) | 202.5 (+41.9) | **G_faint 172.6 (+71.7)** | s+G_faint 123.0 (+121.4); d+G 135.4; theta+G 157.8 |
| P_dm (x abs(Delta G) class) (136) | 258.8 / 135 | 199.0 (+59.8) | 240.0 (+18.7) | 213.2 (+45.5) | abs(dG) 215.5 (+43.3) | s+dG 158.5 (+100.3); theta+dG 189.0 |
| P_R (x RUWE_max tercile) (107) | 369.8 / 106 | 319.6 (+50.2) | 354.0 (+15.7) | 328.4 (+41.3) | **RUWE 310.1 (+59.6)** | s+RUWE 199.6 (+170.2); theta+RUWE 270.5 |

- **Decoupling test (P0): D_ts = chi2(s) - chi2(theta) = -32.0** (negative favours s; margin 9). Second path (own code,
  own bootstrap): -31.3, all 40 cells within 0.25 sigma: PASS. Within-slice information: slice intercepts 58.9 / 33, + s 29.5,
  + theta 34.5.
- **Collapse in theta: NO** (chi2 45.9 / 7 bins, p < 1e-4). U / V per theta bin [0-2, 2-4, 4-8, 8-16, 16-32, 32-64, 64+]
  arcsec: +0.060 / +0.105, +0.041 / +0.046, +0.046 / +0.080, +0.042 / +0.098, +0.035 / +0.108, +0.068 / +0.175, +0.041 /
  +0.092 (sigma 0.009-0.048). V is above U in every bin.
- **Collapse in s: NO** (chi2 28.8 / 6, p 1e-4). U / V per s bin [0.3, 0.5, 1, 2, 5, 10, 30] kAU: +0.027 / +0.109, +0.040 /
  +0.068, +0.040 / +0.052, +0.035 / +0.090, +0.076 / +0.124, +0.082 / +0.139.
- Carriers that beat both theta and s by >= 9: G_faint (31.2), RUWE (9.4). Distance: margin -2.4 (about level with s).
  |Delta G|: does not beat s.

## Step 1: maps (full tables in `ct1_results.out`)

theta x |Delta G| (all separations): no cell pattern rising toward small theta and large |Delta G|. In U the 1-2 mag column
is high at most angles (+0.07 to +0.14), and the > 4 mag column sits near zero beyond 4 arcsec. In V the excess grows with
angle in every |Delta G| column (it reaches +0.24 at 32-64 arcsec, > 4 mag). theta x G_faint: the 16-17 mag column carries
the excess at every angle in both samples (U +0.06 to +0.09, V +0.09 to +0.20). Stars brighter than 13 sit near zero.

## Step 3: the close bright-plus-faint excess (0.3-2 kAU)

- STRADDLE - SAME (DR4FR1's classes, this estimator): U +0.048 +- 0.014, V +0.034 +- 0.016, **combined +0.042 +- 0.010
  (z 4.1)**. Wide pairs: -0.002 +- 0.012. **With the fainter star restricted to RUWE < 1.2 and ipd_frac_multi_peak = 0:
  +0.047 +- 0.011 (z 4.1)**, about the same.
- Fit on the 29 close theta x |Delta G| cells: b (per decade of theta) -0.041 +- 0.035 (z -1.2), c (per mag of |Delta G|)
  +0.003 +- 0.005 (z +0.6). The neighbour signature (c > 0 and b < 0, each at |z| >= 2) is NOT SEEN.
- Quality columns (data only, close pairs): the fainter star's fraction with ipd_frac_multi_peak > 0 rises toward small
  angle and large |Delta G|. It is 0.34 at 2-4 arcsec and 2-4 mag, against 0.03-0.06 at 8-16 arcsec, and the brighter
  star's stays at 0.01. The fainter star's median RUWE behaves the same way: 1.12 at 2-4 arcsec and > 4 mag, against 1.03
  at 8-16 arcsec. So the extract does show a neighbour disturbing the fainter star's image. The velocity excess does not
  follow that pattern.

## Step 4: the sky-isolated subset (theta >= 8 arcsec, fixed in the criteria; 16 arcsec as information)

| sample | subset | flat offset (pooled 0.3-30 kAU) | close 0.3-2 | wide 2-30 | rise |
|---|---|---|---|---|---|
| U | all | +0.042 +- 0.005 | +0.037 +- 0.007 | +0.052 +- 0.009 | +0.016 +- 0.011 |
| U | theta >= 8 | **+0.044 +- 0.007** (12,280) | +0.021 +- 0.012 | +0.055 +- 0.008 | **+0.034 +- 0.015** |
| U | theta >= 16 | +0.044 +- 0.009 | +0.012 +- 0.038 | +0.046 +- 0.010 | +0.034 +- 0.039 |
| V | all | +0.084 +- 0.005 | +0.059 +- 0.007 | +0.106 +- 0.007 | +0.047 +- 0.010 |
| V | theta >= 8 | **+0.111 +- 0.009** (11,619, wide only) | none | +0.111 +- 0.009 | not defined |
| V | theta >= 16 | +0.125 +- 0.013 | none | +0.125 +- 0.013 | not defined |
| V | theta < 8 | +0.066 +- 0.006 | +0.058 +- 0.007 | +0.091 +- 0.013 | +0.033 +- 0.015 |

gamma-hat on the registered catalogues, theta >= 8 arcsec (64 conditioned Newton mocks; z in units of max(fit sigma, mock SD)):

| catalogue | footing | F (normalisation free) | K (fixed) | Newton ref | z vs Newton (F) | vs slight-boost (1.0725 / 1.0900) | vs registered 250 pc (1.1375 / 1.1575) |
|---|---|---|---|---|---|---|---|
| 250 pc (all 7,416 pairs have theta >= 8) | canonical | 1.1375 +- 0.046 | 1.1400 | 1.002 | +2.9 | +1.4 | 0.0 |
| 250 pc | alt | 1.1500 +- 0.048 | 1.1550 | 1.002 | +3.1 | +1.3 | -0.2 |
| shell (9,564 of 13,111) | canonical | 1.0675 +- 0.033 | 1.0475 | 0.976 | +2.6 | -0.1 | -2.0 |
| shell | alt | 1.0525 +- 0.033 | 1.0450 | 0.975 | +2.2 | -1.1 | -3.0 |

At 250 pc the cut removes no registered pair, so the values equal the registered catalogue's. theta >= 16 arcsec
(information): 250 pc F 1.1925 / 1.2075, shell F 1.1975 / 1.1650, with larger errors. At 250 pc the K values for 16 and
8 arcsec are identical (1.1400 / 1.1550): the fixed-normalisation fit's bins are unchanged by the cut.

## Twins and checks

| twin | planted | read as | pass |
|---|---|---|---|
| TT | velocity x (1 + 0.08 (4"/theta)^0.5) | ANGULAR 9 / 10 (D_ts +7 to +33) | PASS |
| TS | velocity x (1 + 0.06 (s / 2 kAU)^0.3) | PHYSICAL 6 / 10 (D_ts -2 to -16) | **FAIL** |
| TC | COMP (companion recipe) | PHYSICAL 5 / 10 (D_ts 0 to -32) | **FAIL** |
| TG | H2_canonical (bare law) | PHYSICAL 10 / 10 | PASS |
| TD | velocity x (1 + 0.12 d / 500 pc) | NEITHER (d) 10 / 10, d margin +62 | PASS |
| TN | Newton | UNDECIDED 10 / 10 | PASS |
| TM | one P0 cell shifted by 5 sigma | the second path flagged exactly that cell | PASS |

Second path (`ct1_check.py`): PASS.

## Caveats

- **No word.** TS and TC failed because their D_ts often fell short of the 9-unit margin. A smooth s-shape at the
  planted size, or COMP's partial added velocity, is not always separated from theta across these distance slices. The
  data's D_ts (-32) is twice the most negative TS reading (-16) and matches the most negative TC reading (-32), so the
  s-over-theta preference is not marginal. It is still
  only the rule's word, not a word.
- The G_faint carrier is not blind: ASX1 had already shown the excess rising with the fainter star's G at fixed s
  (disclosed in the criteria). At fixed distance, faint means low mass, so G_faint stands in for mass, colour and
  proper-motion error as well. This lane does not tell apart a mass-luminosity error for M dwarfs, unresolved companions, and
  proper-motion errors that are too small for faint stars. All three are non-gravitational.
- Distance is about as good as s (margin -2.4). The between-sample gap at fixed s is the reason, and G_faint (farther means
  fainter) can account for part of it.
- Angles below 2 arcsec are barely sampled (U 528, V 1,483 pairs in 0-2 arcsec). An effect confined there would be weak in
  these fits.
- astrometric_excess_noise and the image-parameter harmonic amplitude are not in the extract, and nothing was fetched.
  Only RUWE and ipd_frac_multi_peak were used.
- Sample V: DR4UX1's D-UX1-01 applies (no chance-alignment cut outside 2-30 kAU). Errors are bootstrap plus the mock-mean
  error only, against thermal-eccentricity Newton skies. The descriptions' chi2/dof is above 1 (1.2-1.9 for the best
  pairs), so Delta chi2 values overstate the significance somewhat. The comparisons between descriptions use common cells
  and equal parameter counts.
- The sky-isolated subset of V contains only wide pairs, so its larger offset reflects the rise with s in V, not isolation
  as such.

## Files

`FROZEN_CRITERIA.md` (5ea9ad0b41); `DEPARTURES.md`; `ct1_run.py`, `ct1_results.out/.json` (maps, descriptions, word,
close excess, isolated subset, twins); `ct1_check.py/.out/.json` (second path, TM); `ct1_gamma.py/.out/.json` (gamma-hat).
Not committed (session scratch): the sample V copy, the 64-sky arrays and the gamma mock parts. Wall time: main run 57 s,
gamma 27 s (4 processes), check about 1 minute.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing. No registered word changes.
