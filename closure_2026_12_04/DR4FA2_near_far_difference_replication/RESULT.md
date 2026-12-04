# DR4FA2 result: DR4FA1's near-far difference D_UV, replicated and stress-tested

**POST HOC, not blind. Information only. No registered label changes** (the registered DR4 wide-binary labels and DR4CS1's
word stay UNDECIDED on both footings). kappa = 1/2 and 5.41 FITTED. Footings never pooled. D_UV is a ratio of velocities
against Newton skies, carries no a0, and so reads the same on both footings; a0 enters only the TP6 twin, run per footing.
Rule 6 and P9 stay ADOPTED. Nothing is adopted. Nothing here says data confirm, support, rule out or close anything.
Criteria `FROZEN_CRITERIA.md` committed alone first (d9e9e793fa); code before any run (3ef6458354); twins run and committed
before any data Delta, with departure D-FA2-01 (ee6f6b8b84); one data run (this commit). No network.

## The words

| question | word |
|---|---|
| **Q1** reproduced by an independent code path? | **REPRODUCED**: D1 = **+0.0741 +- 0.0131 (z 5.68)** against DR4FA1's +0.0734 +- 0.0130 |
| **Overall** | **THE DIFFERENCE SURVIVES EVERY CHECK** (every gating twin passed; no check carries it or a third of it) |
| **Q5** where in distance? | **SMOOTH TREND** (not a step at 250 pc); it still holds with D-FA2-01's widened sigma (d03 z 2.14) |

The same words hold on both footings.

## In plain words

The number is real in the sense that it is not a coding accident: a separate code path, with its own cells, its own
reference and its own errors, gives +0.074 +- 0.013 where DR4FA1 gave +0.073.

It does not go away under any of the checks this lane could run with the files on disk.
- **Parallax zero point.** Correcting the DR4 parallaxes by the measured +0.035 mas lowers D_UV by 10 %. Using the shift
  per star by magnitude or colour lowers it by 10-14 %. The top of the allowed range (+0.076 mas) lowers it by 25 %, still
  4.5 sigma. D_UV reaches zero only at +0.33 +- 0.06 mas, about nine times the measured offset. At the stress value
  +0.205 mas it is +0.024 +- 0.012.
- **Apparent faintness.** Matching the fainter star's apparent magnitude in place of its absolute magnitude keeps 95 % of U
  and 98 % of V. D_UV falls from +0.075 to **+0.058 +- 0.011 (5.2 sigma)**, a 23 % fall. On mock skies, a planted
  apparent-magnitude inflation big enough to make the whole difference fell to about zero under the same matching in 10
  of 10 skies. The data do not behave like that plant.
- **Pipeline differences.** Equalising what could be equalised moved D_UV by at most 12 %. That covers stricter common
  chance-alignment cuts, the same radial-velocity treatment in both mocks, the same error inflation, a common
  parallax-consistency cut, and de-reddening both samples.
- **Where it lives.** At matched acceleration and absolute magnitude, the excess rises with distance inside each sample as
  well as across the 250 pc boundary. The jump at 250 pc (+0.054 +- 0.016) is about what a straight line through the
  other slices predicts. The step contrast is +0.029 +- 0.023 (1.3 sigma). The nine finer slices rise from +0.015 (0-100
  pc) to about +0.12 (300-500 pc), with no break at 250 pc.

A real change in gravity cannot depend on how far a pair is from us. So the difference, and the trend with distance behind
it, belongs to something about measuring or selecting pairs at larger distance that none of these checks removes.

## Q1 (tolerance fixed before computing: |D1 - 0.0734| <= 0.0130 and z >= 2)

| statistic | D_UV |
|---|---|
| **primary: 6 g_N x 5 M_abs cells, mock pairs in their data pair's cell** | **+0.0741 +- 0.0131 (z 5.68, 30 cells)** |
| DR4FA1's convention (mock pairs in cells by their own sky s) | +0.0731 +- 0.0131 (z 5.59) |
| finer 10 x 8 grid | +0.0736 +- 0.0130 (z 5.68, 70 cells) |
| matched g_N only / M_abs only / unmatched | +0.0601 +- 0.0107 / +0.0754 +- 0.0139 / +0.0538 +- 0.0111 |

V is above U in 24 of 30 cells (`fa2_results.out` lists every cell). Precision on Newton skies: mean sigma 0.0112, SD of
D_UV over 10 skies 0.0084.

## Q2: how U and V were built, and what equalising did

Differences found (criteria section 1): P1 base extract (parallax > 3.5 vs > 1.75; superseded by later cuts); P2 the
distance window (the question itself); P3 the parallax-consistency cut (same formula, binds far more in V); P4 R_chance
field densities from each extract (not recomputable here); P5 cut 13's neighbour window (not rebuilt here); P6
correlations (no difference in the wide pools: every star has them); P7 measured-RV share (95.9 % / 98.5 %); P8 errors
(same stated model; acts more in V); P9 extinction (corrected in neither); P10 every other cut the same; P11 seeds.

| check | D_UV | change | reading |
|---|---|---|---|
| E1a R_chance < 1e-3 in both (kept 87 % / 93 %) | +0.0653 +- 0.0138 | -0.0088 | does not carry it (12 %) |
| E1b R_chance < 1e-4 in both (kept 53 % / 60 %) | +0.0756 +- 0.0182 | +0.0015 | does not carry it |
| E2a perspective off in both mocks (information) | +0.0704 +- 0.0131 | -0.0037 | information |
| E2b model v_r for every pair in both mocks | +0.0752 +- 0.0131 | +0.0011 | does not carry it |
| E3 correlations zero in both mocks (information) | +0.0721 +- 0.0130 | -0.0020 | information |
| E4 all errors x 1.20 in both mocks | +0.0709 +- 0.0130 | -0.0032 | does not carry it (4 %) |
| E5 common \|dplx\| / sigma < 1.5, data and conditioning (kept 84 % / 89 %) | +0.0729 +- 0.0145 | -0.0012 | does not carry it |
| E6 both de-reddened (median A_G of star 2: U 0.059, V 0.098) | +0.0720 +- 0.0130 | -0.0021 | does not carry it |
| E7 ruwe_max <= 1.0127 in both (information; kept 32 % / 42 %) | +0.0636 +- 0.0208 | -0.0105 | information |

Subset spread SD_rand: E1a 0.0041, E1b 0.0144, E5 0.0061, E7 0.0154. The random subsets were scored without
bootstrap weights, so their mean (+0.076 to +0.082) is not D1. Only their spread was used, as the guard.

## Q3: parallax zero point through both samples and their mocks (membership fixed)

| shift | D_UV | change |
|---|---|---|
| none | +0.0741 +- 0.0131 | |
| Z1 DR4PZ1 S1 (a = 1/s1, b = -c1/s1, about +0.035) | +0.0667 +- 0.0127 | -0.0074 (10 %) |
| Z2 uniform +0.0286 / Z3 uniform +0.0415 | +0.0673 +- 0.0128 / +0.0619 +- 0.0125 | -9 % / -16 % |
| Z4 per star by G bin / Z5 per star by bp_rp bin | +0.0635 +- 0.0128 / +0.0664 +- 0.0129 | -14 % / -10 % |
| Z6 -0.0045 / Z7 +0.0764 (allowed-range ends) | +0.0748 +- 0.0130 / +0.0556 +- 0.0124 | +1 % / -25 % |
| ZS +0.205 (stress, information) | +0.0243 +- 0.0120 (z 2.03) | -67 % |

Grid (mas: D_UV): 0.00 +0.073; 0.05 +0.059; 0.10 +0.048; 0.15 +0.037; 0.20 +0.026; 0.25 +0.016; 0.30 +0.003; 0.35
-0.002; 0.40 -0.016. Zero at **+0.331 +- 0.056 mas**. DR4PZ1's level gap, on its own statistic, closed at +0.205.

## Q4: matched apparent magnitude

The overlap range is m 11.17-16.98. It keeps U 7,978 of 8,409 (94.9 %) and V 15,052 of 15,360 (98.0 %).

| on the kept pairs | D_UV |
|---|---|
| matched g_N and absolute M_abs | +0.0753 +- 0.0136 (z 5.52) |
| **matched g_N and apparent m** | **+0.0579 +- 0.0111 (z 5.24)**; fall +0.0174 (23 %) |

Both magnitudes cannot be matched at once: U's distance moduli are all below 6.99 and V's all above. Q5's slices next to
250 pc are the nearest stand-in.

## Q5: distance slices (matched g_N and M_abs; each slice against its own sample's skies)

| | value | z | z with D-FA2-01's Newton-sky widening |
|---|---|---|---|
| d01 (0-150 to 150-250, inside U) | +0.0336 +- 0.0184 | 1.82 | 1.48 |
| d12 (150-250 to 250-350, across 250 pc) | +0.0540 +- 0.0163 | 3.32 | 3.32 |
| d23 (250-350 to 350-500, inside V) | +0.0296 +- 0.0151 | 1.95 | 1.56 |
| d03 (0-150 to 350-500) | +0.1000 +- 0.0259 | 3.86 | 2.14 |
| step contrast C = d12 - 0.4 (d01 + d23) | +0.0288 +- 0.0226 | 1.27 | 1.18 |

Slice levels (each with its own cell mix, information): 0-150 pc +0.031 +- 0.014; 150-250 +0.063 +- 0.011; 250-350 +0.111
+- 0.010; 350-500 +0.108 +- 0.009. Nine slices: 0-100 +0.015 +- 0.024; 100-150 +0.047; 150-200 +0.052; 200-250 +0.072;
250-300 +0.092; 300-350 +0.121; 350-400 +0.087; 400-450 +0.116; 450-500 +0.123 (errors 0.013-0.018). The adjacent matched
differences are all between -0.013 and +0.062, and none reaches 2 sigma. The 200-250 to 250-300 step is +0.031 +- 0.022,
the same size as its neighbours.

## Twins and power (mock skies only, before any data number; `fa2_twins.out`)

| twin (pass line) | outcome |
|---|---|
| K1 sky copy = ASX1's stored skies (64/64 each) / K2 per-star sky = pz1_scan.sky_pz (4/4 each) | PASS / PASS |
| T-N Newton: \|z\| < 2 in >= 9/10 and a word in <= 1/10 | 10/10, 0/10: PASS |
| T-TP6 canonical / alt: \|D - e\| / sigma < 2 in >= 9/10 | e +0.0003 / +0.0005; 10/10 / 10/10: PASS |
| T-APP (beta 0.0666, sized to make the data's D_UV): reads apparent faintness >= 8/10 | 10/10 (power 10/10 on calibration skies): PASS |
| T-PZ (planted +0.205 mas): crossing within 2 sigma and \|D(delta)\| / sigma < 2 in >= 8/10 | 8/10 (power 10/10): PASS |
| T-Q5: Newton NOT SEPARATED >= 9; V x 1.073 STEP >= 8; linear trend not STEP >= 8 | 10 / 10 / 9 (SMOOTH TREND 9/10): PASS |

Power, stated before the data: Q1 sigma about 0.011-0.013, so the 1-sigma band is a tight test. A one-third fall (about
0.025) is about 2 sigma of one check, so PARTLY CARRIED has modest resolution. Q3 and Q4 have power 10/10 against plants
that would make the whole difference. Q5 separates a step from a trend of this size in 10/10 and 9/10.

## Two readings, at equal strength

- **A measurement or contamination effect that grows with distance.** The excess at matched acceleration and absolute
  magnitude rises smoothly from the nearest pairs to the farthest, inside each sample as well as across them. It does not
  follow the fainter star's apparent magnitude as strongly as DR4FA1 suggested: 77 % stays at matched apparent magnitude.
  The checks here leave several distance-growing effects open, not modelled in the mocks:
  - Companions hidden inside a component. A given companion wobbles the photocentre by an angle that shrinks with
    distance, so RUWE vetoes fewer of them farther out. The cleanest-RUWE subset keeps +0.064 +- 0.021, but a common RUWE
    cut is not an equal veto at different distances.
  - Chance pairs. Their number at fixed physical separation grows with distance. R_chance is a model whose field
    densities come from each extract.
  - The mass scale. Pairs farther from the plane belong to an older, more metal-poor population, and the single
    mass-luminosity relation would then misjudge their masses by an amount that grows with distance.
  None of these was measured here.
- **An effect of how the two samples were built.** U and V come from different extracts, R_chance field densities and
  cut-13 neighbour windows, and two of these could not be equalised with the files on disk. A pipeline difference acts as
  a step at 250 pc. The slices show a rise inside U (+0.034 +- 0.018) and inside V (+0.030 +- 0.015), each below 2 sigma
  alone, and a step contrast of only 1.3 sigma. So the slices do not single out the boundary. They also cannot exclude a
  step of a few hundredths beside a trend. The inside-sample rises are each under 2 sigma, and the twins show that slice
  differences on Newton skies scatter up to 1.8 times their stated sigma (D-FA2-01).

**What a distance-independent boost would and would not explain.** A boost that depends only on acceleration (TP6, either
footing) makes D_UV of +0.0003 / +0.0005 on mock skies. It cannot make this difference or the rise with distance. It could
sit under a common level in both samples. The nearest slices carry the smallest excess (0-100 pc +0.015 +- 0.024; 0-150 pc
+0.031 +- 0.014), so any such common part is at most about the size of those numbers. This lane does not fit or
extrapolate a boost.

## Departures, caveats

- D-FA2-01 (before the data): on Newton skies the Q5 differences scatter 0.84-1.80 times their stated sigmas. The frozen
  word stands, and the widened z values are printed above.
- E6 is a fixed extinction model, not a measurement. After de-reddening, 320 U and 195 V pairs could not be conditioned
  within 25 rounds (the cause was not traced; for a pair whose de-reddened mass leaves the 0.464-4.31 bound no mock can pass). Membership stays fixed (variant A).
- Q3 keeps membership fixed. Pairs entering or leaving at the edges under a shift are not modelled (DR4PZ1 variant B
  covered that on its own statistic).
- POST HOC on samples examined many times. Statistical errors only. The mocks hold no hidden companions or chance pairs.
- DR4FA1's per-sample words are not revisited here.

## Files

`FROZEN_CRITERIA.md` (d9e9e793fa); `fa2_lib.py`, `fa2_twins.py`, `fa2_run.py` (3ef6458354); `fa2_twins.json/.out`,
`DEPARTURES.md` (ee6f6b8b84); `fa2_results.json/.out` and this file (result commit). Logs are in `_external_data/dr4fa2_work/`
(not in git). Compute: twins 163 s, data run 178 s, one process at nice 17. No network.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. No registered label changes.
