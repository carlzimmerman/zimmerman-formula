# DATAAUDIT (2026-12-09): independent evidence re-audit of G10c, G11a, G13a, G15, G16

**Checked again on 2026-12-23 ([WBM1](../../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md)):** section 4 on companions of wide pairs does not stand.

**Word: NO GATE WORD MOVES.** This lane adopts nothing and changes no gate word. It audits the data side of five
rows: whether the graded word rests on a measurement choice that a justified correction could move. kappa = 1/2
and 5.41 are FITTED; the footings are never pooled. No network. Every number below comes from a script in this
folder run on committed inputs, or from a committed file cited by path.

The record rule applied throughout: writing cannot turn a failing measurement into a pass, and an evidence audit
must justify any move independently of the theory. So each row is asked two questions, in this order: (1) what is
the deciding datum? (2) what is the largest shift a *justified* data correction can produce, and does that cross
the row's line? A shift that needs an unjustified choice (a selection cut that fails its own stability test, a
correction larger than the measured slope, an inversion the data exclude) is reported at full size but not
counted as a move.

## 1. G10c: the HUD low, distances and inclinations

**Graded word:** FAILS / FAILS. Deciding numbers: AGC 114905 -0.727 / -0.765 dex; the 105-HUD median -0.647 /
-0.686 dex; the line is -0.10 dex (`CLOSURE_SHEET.md:47`).

### 1.1 What the data choices can do

| carrier | max justified shift | where it lands | word? |
|---|---|---|---|
| distances (TRG1: independent 200-300 km/s, coherent 300 km/s, common 5 % scale) | +0.074 dex | -0.647 -> -0.573 (all three combined; best band) | no |
| inclinations (INC2 T35, beta 1.1165, population) | +0.144 dex alone; +0.225 in HCR1's joint J corner | -0.647 -> -0.422 [-0.502, -0.285] can / -0.459 [-0.540, -0.323] alt | no |
| AGC 114905 excluded or down-weighted | 0.000 dex on the 105 median | AGC 114905 is not one of the 105 (0 matches in `hiw1_table.csv`) | no |

The distances need every HUD 3.5 times closer (D/D_cat 0.284) to reach -0.10; no primary distance exists for any
row (`TRG1_hud_archival_distances/RESULT.md`). The inclination corner is HCR1's: `-0.4221 [-0.5017, -0.2848]`
canonical and `-0.4590 [-0.5400, -0.3229]` alt (`hcr1.json`, corner_J). The upper end misses the line by 0.185 dex
canonical and 0.223 alt. Even the J+ corner, which adds every red-team bracket end (thin O20 shape, R_t 1.0,
HI x0.9), reads -0.2637 [-0.3730, -0.1530] / -0.3016: 0.053 dex short canonical.

**So G10c's word does not rest on distances or on the population inclination model. Both are maxed in the record
and the median stays 0.19 dex or more below the line.**

### 1.2 The one-sided face-on misreading (new in this audit)

The physical idea: a true inclination of 15 deg is read as 31 deg because the galaxy is not a thin circular disc.
The conversion `V = W50 / (2 sin i)` then suppresses the speed by

    sin 15 / sin 31 = 0.5025,   i.e. V low by 1.99x,   g_obs low by 2 log10(0.5025) = -0.598 dex.

That arithmetic is correct (`g10c_audit.out`, section A). The surface-brightness term is
`2.5 log10(cos i)`: a 15-deg disc is 0.130 mag brighter than the same disc at 31 deg.

The geometry of the misreading is the part that needs care. Using the exact projection of an ellipsoid with axes
(1, B, C), a true i = 15 deg, and the thin-disc inversion `i_meas = arccos(b/a)`:

| shape | b/a at i=15 | i_meas |
|---|---|---|
| pure thickness C = 0.30, B = 1.00 | 0.969 | **14.3 deg** |
| pure thickness C = 0.20, B = 1.00 | 0.967 | 14.7 deg |
| in-plane ellipticity 0.10 (B = 0.90), C = 0.30 | 0.873-0.929 | 21.8-29.2 deg |
| **in-plane ellipticity 0.15 (B = 0.85), C = 0.30** | **0.825-0.877** | **28.7-34.4 deg** |
| in-plane ellipticity 0.20 (B = 0.80), C = 0.30 | 0.777-0.826 | 34.4-39.0 deg |

So the **intrinsic in-plane ellipticity** route works: an in-plane axis ratio of 0.85 (ellipticity 0.15) at true
i=15 produces b/a 0.83-0.88, read as 29-34 deg — the claimed 31 deg is inside that range. The **thickness** route
does not: the exact projection of a thick disc with q0 = 0.3 at i=15 gives b/a 0.969 and reads 14.3 deg, because
thickness only flattens the *edge-on* projection. The claim that "thickness q0~0.3 makes a 15-deg disc read
b/a~0.85" does not hold in the exact ellipsoid projection; the effect needs the in-plane ellipticity (or a
non-axisymmetric disc). This is a correction to the premise, not to the conclusion.

The selection term is also sign-sensitive. At fixed intrinsic surface brightness, inclination *faints* a disc
(2.5 log10 cos i), so a cut on **observed** central surface brightness admits more inclined discs, not more
face-on ones. A face-on bias enters through the projected area / size term (a face-on disc has the largest
projected area), which is exactly INC2's `S^beta` term. Measured on the same 105 HUDs and independently in
FRIDA's forward model, beta = 1.11-1.12, giving a selected median inclination of 43 deg (not 60) and a correction
of +0.07 dex (central). The required beta to zero the median is 6.5 — 5.9x the measured slope, median i = 24 deg
— and it would predict 78 % of b/a > 0.7 against Durbala's 36/105 (`INC2_udg_inclination_selection/RESULT.md`).

### 1.3 Does the 105-system median move?

The per-galaxy table (`hcr1_table.csv` merged with `inc2_table.csv` by name) gives:

- 36 of 105 galaxies have b/a > 0.7 (0.343). The median-Delta galaxy has b/a = 0.57; the 52nd-lowest has 0.58.
- Median Delta by bin: b/a < 0.5: -0.536; 0.5-0.7: -0.709; b/a > 0.7: -0.680. On the fixed-i=60 column the
  medians are -0.575 / -0.799 / -0.740, reproducing INC2's printed -0.58 / -0.80 / -0.74.
- Injecting the full -0.598-dex correction (i.e. removing the suppression) into **every** b/a > 0.7 galaxy moves
  the median from -0.6466 to **-0.4220** — exactly HCR1's J corner, and still 0.32 dex short.
- Extending the injection to b/a > 0.6 (54 galaxies) gives -0.3052; to b/a > 0.5 (79 galaxies) gives -0.2044;
  to all 105 gives -0.0489.

So the median reaches the line only if the full suppression is removed from more than about three-quarters of the
sample: 79 of 105 (b/a > 0.5) still leaves -0.204, and only the all-105 case reaches -0.049, which requires every
galaxy to be a true i~15 system, excluded by the b/a distribution and the forward model. The roundest bin is not
even the worst: on the central chain it reads -0.680, better than the 0.5-0.7 bin's -0.709. The one-sided bias has
the wrong sign in the data at the bin level.

**AGC 114905.** The ultra-deep optical inclination is 31 +- 2 deg (MP2024) and the HI inclination 32 +- 3 deg
(MP2022), weighted 31.31 +- 1.66. The 15-deg rescue is 8.0 sigma (MP2024), 5.7 sigma (MP2022) or 9.8 sigma
(combined) away; the record's own requirement is 7.5 sigma canonical / 7.85 alt to reach p >= 0.01 and 9.1 / 9.35
to reach Delta = 0 (`RTG10_red_team_g10_rows/RESULT.md`). MP2024 alone clears the p-line but not Delta = 0; the
combined measurement clears both. Its justified corner (i = 29, D = 77.2, M/L x0.5) reads -0.658 / -0.697, still
0.56-0.60 dex below the line (`hcr1.json`, agc114905). AGC is not in the 105, so excluding it leaves the HUD
median untouched.

### 1.4 The edge-on, high-j_b, gas-rich grade

The repo's committed rotation-curve sample is SPARC: 175 galaxies (`real_research/data/SPARC_Lelli2016c.mrt` plus
175 `*_rotmod.dat` curves). The grade uses `g_bar = (Vgas^2 + 0.5 Vdisk^2 + 0.7 Vbul^2)/R`, the law
`nu(y) = 1/2 + sqrt(1/4 + 1/y)` at each footing, and the mean `log10(g_obs/g_law)` over the last three valid
outer points; `M_star = 0.5 L36`, `M_gas = 1.33 MHI`, `j_b = 2 Vflat Rdisk`.

| sample (Q <= 2) | n | canonical median [95 %] | alt median [95 %] |
|---|---|---|---|
| all | 163 | -0.002 [-0.017, +0.017] | -0.038 [-0.050, -0.015] |
| edge-on i >= 60 | 87 | +0.017 [-0.010, +0.035] | -0.018 [-0.045, +0.004] |
| edge-on, gas-rich (f_gas >= 0.5) | 31 | +0.017 [-0.014, +0.057] | -0.019 [-0.051, +0.023] |
| **edge-on, gas-rich, high-j_b** | **16** | **+0.025 [-0.026, +0.112]** | **-0.012 [-0.062, +0.075]** |
| edge-on, gas-rich, high-j_b, Q = 1 | 10 | +0.042 [-0.023, +0.125] | +0.006 [-0.060, +0.088] |
| edge-on, gas-rich, high-j_b, g_bar < 1e-11 | 16 | +0.068 [-0.039, +0.129] | +0.031 [-0.076, +0.092] |
| face-on i < 40, gas-rich, high-j_b | 13 | -0.019 [-0.084, +0.097] | -0.056 [-0.119, +0.059] |
| LSB quartile, gas-rich, edge-on | 19 | -0.014 [-0.156, +0.027] | -0.051 [-0.194, -0.010] |

The inclination slope on the gas-rich sample is +0.0039 dex per 10 deg (canonical; +0.0038 alt), consistent with
zero. **No 0.6-dex offset appears in any edge-on, high-j_b sample; the median sits within 0.03-0.07 dex of zero.**
The sample is genuinely gas-rich and high-j_b (f_gas 0.58-0.87, j_b 173-872 kpc km/s, i 60-90 deg, 10 of 16 at
Q = 1). A robustness sweep (`sparc_robust.py`) varies the statistic (last 3 / last 1 / all points / R > 2 kpc) and
Upsilon_disk (0.5 / 1.0): the statistic moves the median by at most 0.03 dex; Upsilon_disk = 1.0 moves it to
-0.095 to -0.039 canonical and -0.130 to -0.077 alt, still an order of magnitude from the HUD -0.647. The
reading: at secure inclinations the law is not falsified at low acceleration. This removes the "the law fails
everywhere below a0" reading and leaves the HUD low attributable to the HUD data side (assumed population
inclinations, W50 conversion, distance scale) or to a population-specific failure, not to a generic inclination
artefact. On the stated decision rule the edge-on grade reads "offset gone", i.e. against a generic law failure;
it does not by itself establish the HUD inclination bias — the HUD's own b/a data bound that at +0.07 to +0.19
dex, not 0.55. It does **not** prove the HUD inclinations are biased; it says an edge-on sample with the same law
and the same low accelerations shows no offset.

### 1.5 G10c verdict

**Maximum justified shift: +0.225 dex (HCR1 J corner; +0.383 with every bracket end).** The word stays FAILS on
both footings. A data correction alone cannot move G10c. The one-sided bias, taken at its full per-object size,
moves the median by at most +0.225 dex because it touches at most the b/a > 0.7 third; moving the median to the
line requires the full suppression on more than three-quarters of the sample, which the measured b/a distribution
excludes.

## 2. G11a: the KiDS outer lensing, the two-halo term and photo-z isolation

**Graded word:** FAILS / FAILS. Deciding number: 0.5-1.1 Mpc short by +0.142 dex (+6.16 sigma) canonical /
+0.139 (+6.04) alt, after FBR1 A2's neighbour double-count fix; the line is |A-1| <= 2 sigma per group and
chi2 p >= 0.01 (`fbr1_g11a_audit.json`).

| lever | 0.5-1.1 Mpc after | shift | word? |
|---|---|---|---|
| baseline (FBR1 A2 CENTRAL) | +0.142 (6.16 sigma) / +0.139 (6.04) | - | - |
| two-halo term added (CRL1 U, full form-B linear spectrum) | pre-fix baseline +0.185 -> +0.194 (wrong way) | +0.009 dex | no; worse |
| FBR1 FAVOURABLE (two-halo, no a1) | +0.139 (5.70) / +0.135 (5.56) | ~0 | no |
| stricter photo-z isolation HF345 | +0.073 (1.74) / +0.070 (1.67) | -0.069 dex | no; inner group fails can, alt passes |
| stricter photo-z isolation HF460 | +0.076 (1.57) / +0.072 (1.50) | -0.066 dex | no; chi2 94.7 / 89.8 fails |
| KiDS-Legacy shear, same estimator | +0.085 (2.41) / +0.082 (2.32) | -0.057 dex | no; still outside 2 sigma, FRAGILE |
| F1 additive form, own covariance | inside 1.82 sigma / 1.74 sigma; chi2 49.87 p 0.40 / 47.18 p 0.51 | ~4.3 sigma | **yes, to PASSES** |

**The two-halo term is powerless and points the wrong way.** CRL1 added form B's own two-halo term (KRR1's a2,
Tinker bias proxy, exclusion at turnaround) and the 0.5-1.1 group moved from +0.185 to +0.194; the 1.3-2.7 group
moved from +0.273 to +0.254. The term is a nearly flat sheet at these radii and adds almost nothing to
DeltaSigma. Its bias proxy is PROVISIONAL, but even at bias x1.2 the 1.3-2.7 group remains +0.216 (5.1 sigma) and
no fraction of the term passes. The maximum shift from the two-halo term is 0.009 dex, wrong direction.

**Photo-z isolation lowers the group but does not produce a passing row.** HF345/HF460 are the stricter host-free
subsets. The 0.5-1.1 shortfall falls to +0.070 to +0.076 dex (1.5-1.7 sigma), but the 0.08-0.13 group then fails
on canonical (+2.23 HF345, +2.53 HF460) and HF460 fails chi2 (94.7/89.8). Only HF345 alt reads PASSES. The gate
sample is B21's; these are post-hoc subsets.

**The shear replacement is the largest *same-estimator* shift.** On KiDS-Legacy the group reads +0.085 (2.41
sigma) / +0.082 (2.32), chi2 63.3 p 0.068. That is 0.057 dex and 3.8 sigma of movement, from inside 6 sigma to
just outside 2. It still reads FAILS on both footings.

**The estimator form is the only lever that reaches PASSES.** F1 additive reads 0.5-1.1 at +1.82 sigma canonical
(+1.74 alt), chi2 49.87 p 0.40 (47.18 p 0.51); with the randoms subtracted, +1.96/+1.88 (p 0.044/0.061). KLG1
records a known additive systematic in this estimator at exactly 0.5-1.1 Mpc. The primary (multiplicative) form
therefore is not the only defensible reading of the same data.

**G11a verdict: maximum justified shift 0.072 dex from isolation, 0.057 from the shear release; neither changes
the word. The word does rest on a measurement choice — the multiplicative vs additive estimator at the failing
group — that a justified correction could move to PASSES. G11a is the most data-fragile of the three failing
rows.**

## 3. G13a: cluster miscentering and hydrostatic bias

**Graded word:** FAILS / FAILS. Deciding number: ZN4 G-OUT-M3 +4.408 / +4.074 (headline cells), +4.130 / +3.809
(easiest f* cells); line Z <= 2 in both h cells (`rtg13_carry.json`).

| named systematic | size | max shift in Z | word? |
|---|---|---|---|
| miscentering (offsets x0 / x2 bracket) | 0.0032 in A | 0.032 (RTG13 bracket); -0.0115 one-at-a-time (CSC1) | no |
| hydrostatic bias (1-b) 0.85-0.95 | form B uses WL-calibrated gas, no hydrostatic mass | **0.000** | no |

**Miscentering is the smallest carrier.** RTG13 row 8: offsets x0 and x2 give +4.40 and +4.44 (0.03 in Z); one
at a time it is -0.01. It cannot move the row.

**Hydrostatic bias moves only LCDM's side.** Form B's gas is eRASS1's Mgas500 at eRASS1's weak-lensing-calibrated
R500; f* is a stars-to-gas ratio. G-OUT-M3 reads +4.408/+4.074 canonical and +4.407/+4.070 alt at every b. LCDM's
Z runs -1.09 (b=0) to -2.88 (1-b=0.85) and crosses its line at (1-b)=0.934. So the bias decides whether G13a is
SHARED FAIL or FORM B ONLY — HSB1 grades the like-for-like row CANNOT BE DECIDED, leaning SHARED FAIL — not
whether form B fails.

**The actual levers are elsewhere.** CSC1's one-at-a-time moves: two-halo -0.97, per-tile PSF leakage -0.67,
mirrored boost -0.47, extended randoms -0.45, gas -0.42; the measured raisers Eddington bias +0.23 and SOM n(z)
+0.79. The joint generous corner reaches the line only at f* 0.0615: +1.751/+1.673 canonical, +1.739/+1.660 alt,
with Z = 2.064/1.968 at f* 0.034. That corner sits 3.162 sigma from the central values (one-sided p 7.8e-4), and
CSC1's own frozen word is NOT EVALUABLE (K0c missed 1e-6 by 1.3e-4). It also needs the PSF leakage and the
extended randoms applied jointly: with either alone the row STANDS (+2.72/+2.34 or +2.53/+1.96).

**G13a verdict: the two named systematics cannot move the word (0.032 Z at most, exactly 0 for hydrostatic
bias). The row is fragile on other carriers, but only a 3.16-sigma joint upper-end corner, at one f*, reaches the
line.**

## 4. G15: the wide-binary label, estimator and companion population

**Graded word:** CANNOT BE DECIDED WITH DATA IN HAND. Deciding numbers: gamma-hat 1.1375 +- 0.0629 (+2.19 sigma)
canonical, 1.1575 +- 0.0572 (+2.75) alt; the 3-sigma edges are 1.1886 and 1.1716 (`RESULT_WIDE_BINARIES_2026-12-02.md`).

| quantity | canonical | alt |
|---|---|---|
| gap to the SCREENED_EXCLUDED edge | 0.0511 (0.81 sigma) | **0.0141 (0.25 sigma)** |
| single-seed sigma_sys -> sigma_total, significance | 0.0746, 1.84 sigma | 0.0663, 2.38 sigma |
| R_chance rung (gamma +0.07 to +0.11) | 1.208-1.248, above edge | 1.228-1.268, above edge |
| companions (EBM1 I5, v~<3 cut) | -0.05 to -0.10 gamma | the same |

**Companion population: moves the reading down, not up.** EBM1's planted mocks at f_h 0.10-0.40 with the v~<3
pre-cut read 1.0375 -> 0.9875 / 0.9550 / 0.9400 / 0.9425; without the cut, kappa absorbs companions and the
reading stays 1.015-1.038 up to f_h 0.30. Unresolved companions therefore cannot produce the high-gamma
exclusion; they move G15 toward the Newton side. EBM1 also finds they do not explain the 0.15 gap between the two
estimators.

**Estimator: the largest unresolved term.** DLC1 ran Devine's Tier 1 pairs inside our domain through our frozen
estimator: 1.1700 +- 0.0500 / 1.1625 +- 0.0525, 0.7/0.1 sigma from the registered value; his own binned statistic
on the same pairs reads 1.0188 +- 0.0334. The 0.1512 gap is 2.4 sigma_total (canonical) and 2.6 (alt), far larger
than the 0.25-sigma alt edge. DLC2 (short pairs), DLC3 (low-latitude pairs) and DLC4 (inside 14 kAU) show the pair
selection does not carry the difference; DLC1's word is that his estimator carries it. The record does not say
which estimator is right. A like-for-like error-model check makes the same point: on DLC1's 4,132 pairs, 1.1700 is
2.70 sigma above Newton with the registered sigma_total but 3.40 with sigma_fit alone — the 3-sigma line sits
inside the error-model spread.

**Selection: the only lever that crosses the edge.** The R_chance < 0.001 rung moves gamma-hat up by +0.07 to
+0.11 in every build, above the edge on both footings. But the record's own stability requirement fails on that
rung: 0/51 builds pass. The post-hoc note says the upward shift may come from refitting the asymptote with fewer
deep pairs, not from a cleaner sample. It is not a justified correction; it is a selection choice that would
change the label.

**G15 verdict: the companion population cannot move the word; the estimator and the R_chance selection can.
UNDECIDED is one-quarter sigma from the alt exclusion, so the label is fragile even though the named companion
systematic does not move it.**

## 5. G16: pulsar accelerations and the braking calibration

**Graded word:** NOT DECIDED (Carl's decision 12-07n), with the exact-field reading's FAILS printed beside it.
Deciding numbers: D = chi2_halo - chi2_law from -100.28 to -64.97 canonical and -95.98 to -57.35 alt (line -4);
the local K_z row gives 2.02 / 3.91 sigma (RKZ2) and 2.19 / 4.14 (RKZ3).

**The braking calibration is the intrinsic orbital-period derivative removed from Pbdot.** B1913+16's measured
a_los rests on the GR-predicted gravitational-wave decay from the measured masses; the two compilations differ by
a factor 2.1 on it. B1913+16's term in D is -53.5 at the middle upper row (Moran canonical), the largest single
term. The committed robust treatments bound what that term can do:

- dropping the two pulsars no model comes within 5 sigma of (B1913+16 and J2129-5721): D -37.2 to -16.5
  canonical / -45.4 to -20.4 alt; Donlon -39.6 to -13.9 / -50.1 to -19.0;
- capping every pull at 3 sigma: D -15.6 to -5.3 / -19.0 to -7.7; Donlon -20.5 to -13.8 / -23.0 to -18.2.

Even the most conservative committed treatment leaves D <= -5.3 on canonical and -7.7 on alt, below the -4 line.
The word direction holds, but the margin on canonical is 1.3 in D, not the 96 of the raw range — this is the
same "honest size 2-4 sigma" caveat PSR1 prints. Dropping the six discrepant distances (r3) also leaves HALO
PREFERRED: Moran -91.59 to -57.81 / -85.93 to -49.15, Donlon -75.18 to -44.46 / -74.90 to -39.72.

**The alt 3.9-4.14 sigma exclusion is not the pulsars.** It is the local K_z row (RKZ3 at P = 66.4 +- 2.2 and at
Pa = 67.55 +- 2.04); the braking calibration does not touch it.

**G16 verdict: the braking calibration is the dominant single-pulsar systematic: B1913+16's term is -53.5 of the
raw D, and the conservative outlier treatments reduce the preference to D -5.3 to -15.6 canonical (alt -7.7 to
-19.0). The word (NOT DECIDED by Carl; exact-field reading FAILS) does not change. The honest size of the pulsar
preference is 2-4 sigma, not D.**

## 6. Proven vs assumed

**Proven by this audit (script + committed input).** The sin-i and b/a geometry; the 0.343 b/a>0.7 fraction and
the median injections; AGC's 5.7-9.8 sigma exclusion of 15 deg and its absence from the 105; the HCR1/INC2/TRG1
corner arithmetic; the SPARC edge-on medians; the G11a group arithmetic and the 0.009-dex two-halo shift; the
G13a carrier sizes and corner; the G15 sigma arithmetic and edges; the G16 D ranges and braking bound.

**Assumed or limited.** The SPARC grade uses fixed Upsilon_disk = 0.5, Upsilon_bul = 0.7 and the last three valid
points, not G10a's exact grader; SPARC Vobs is already inclination-corrected with per-galaxy measured
inclinations, so it tests the law at secure inclinations, not the HUD population estimator. The HUD b/a are noisy
SDSS/Durbala values (Hu+2023: 58 % change by >0.1 on re-measurement). The one-sided injection is a maximum, not
a measurement: it assumes the full 0.598 dex applies to every round-bin galaxy. KLG1 is post hoc and partly
independent (KiDS-Legacy re-measures the same area). CSC1's generous corner is 3.16 sigma from the central values
and its own word is NOT EVALUABLE. The G15 estimator gap is unresolved, and DLC1's sample is not the registered
7,416. The G16 braking alternatives are PSR1's own post-result outlier treatments, not a re-grade.

## 7. Files

- `g10c_inclination.py` -> `g10c_audit.json`, `g10c_audit.out` (geometry, AGC, HUD injection, SPARC edge-on).
- `sparc_robust.py` -> `sparc_robust.json`, `sparc_robust.out` (statistic and Upsilon variants).
- `rows_audit.py` -> `rows_audit.json`, `rows_audit.out` (G11a, G13a, G15, G16 arithmetic).
- `make_numbers.py` -> `numbers.json` (assembled, with sources).
- `REPORT.md` (this file).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle. **Adopts nothing; changes no gate word.**
