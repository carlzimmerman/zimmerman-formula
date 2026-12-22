# WGH1 FROZEN CRITERIA: how heavy are MGP1's pairs, by lensing, and what does that do to the slow fall?

2026-12-22. Committed alone, before any program of this lane read a tangential shear. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings canonical and alt graded separately, never pooled. "Cold" always means cold dark energy, never a particle.

## 1. Question
MGP1 (`../MGP1_many_galaxy_pairs/RESULT.md`, a47a1012ec): lone pairs of equal-size galaxies move as fast as light's halos say. A soft clock survives only if all halos are nearly twice as heavy as in the simulated universe. MGP1 did not measure the weight; it allowed ln A = 0 +- 0.12 in speed (25 per cent in mass) by assumption, and its scores then lie on the line. **Here the weight is measured:** alpha = lensing of such pairs / lensing of the simulated pairs, and ln A = (1/2) ln alpha takes the place of the assumption.

Light's halo is what the slow fall is written in (M in MGP1, section 5), so the weighing is fair to both pictures.

## 2. Not blind to
- MGP1's numbers, all of them. SUP1's table of the lensing round the midpoints of 2,399 pairs at 20 to 300 kpc, z 0.08 to 0.45, on the same sky; it was not compared with this lane's model. LVM1: light sees 0.77 +- 0.07 of the halo that the speeds round red lone galaxies ask for.
- Seen before freezing, no tangential shear: counts, cross shear, source weights, the model, and the table "weight needed". From the noise: alpha to 8 per cent with all pairs, 10 with z below 0.2, 16 with z below 0.13.
- Needed to settle: alpha to 15 per cent or better AND below about 1.25. At 1.5 or more even a perfect weighing leaves a soft clock below the line.

## 3. Data
KiDS-Legacy north shapes with FSK1's shear loop, sky mask and random points (623 square degrees); DESI DR1 BGS group catalogue with MSS1's corrected star masses. Flat 0.3 / 0.7, H0 70.
**Pairs:** MGP1's rules unchanged (log star mass 10.6 to 11.4, 0.5 dex, 50 to 500 kpc, |dv| below 1000 km/s, lone), on the lensing sky, in three groups: near z 0.02 to 0.13 (255, MGP1's own pairs), mid to 0.20 (513), far to 0.30 (1,205). Few of MGP1's pairs lie on this sky, so mostly pairs of the same kind farther away are weighed; in the far group the third-galaxy rule is incomplete at the faint end. Both are tested by rows.

## 4. Model
MGP1's simulated pairs (area 2,680 square degrees, masses mended): NFW halos of both hosts (once if shared), concentration 9 (M / 10^12)^-0.1, a satellite's own bound halo taken out of its host and put round it, all other central halos within 2 Mpc on the sky and 15 Mpc in depth, stars. Weighted to each group in pair distance and total star mass (MGP1's weights). Alternatives: concentration 9 for all; hosts only; each galaxy its own mass (the replay's recipe).

## 5. Measurement
- Shear round both members of each pair, added; 11 rings from 60 to 630 kpc (FSK1's edges); sources behind z + 0.2. 20 random points per member (near), 10 (mid, far), same patch; boost corrected, random signal subtracted. LVM1's factor for calibrated source redshifts and shear bias at each group's median z.
- alpha = sum over groups and rings of w y / sum of w T, w = T / (variance from the cross shear). Fixed before y is read.
- Error: the larger of a jackknife over 20 patches in right ascension and a bootstrap over pairs; plus 3 per cent for shear calibration; plus half the range of alpha over the main model, "concentration 9" and "hosts only". All in quadrature.

## 6. Grade
MGP1's score with ln A = (1/2) ln alpha +- (1/2) error / alpha in place of 0 +- 0.12: S = root of the least chi-square over A; 3.8 Gyr; MGP1's voting rows, plus one: the replay with all halo masses multiplied by alpha. Weakest row counts.
Three readings of MGP1's side: (i) its published draw; (ii) the mean over the twelve draws of `mgp1_a2.py`; (iii) its blind program. **The mildest of the three gives the word.** The lensing is measured a second time by a blind program; if its alpha gives another word, the milder is kept.
RULED OUT: 5 or more. STRAINED: 3 or more. ALLOWED: below. If no slow fall reaches 3 on the main row: NOT EVALUABLE.
**Lane words per footing,** as in MGP1: NO ROOM (ruled out at every mu_K up to 3.5), FLOOR x (ruled out from 0 up to x), CANNOT TELL. Grid mu_K 0, 0.5, 0.76, 0.95, 2, 3.5.
FRAGILE: the word at mu_K 0 changes in more than half of the rows below.

**Rows for alpha** (each with its own model weights): near; mid; far; near and mid; rings within 250 kpc; rings beyond 160 kpc; sources behind z + 0.3; pair distance below and above 200 kpc; light and heavy half in star mass; both red; not both red; old sky; fresh sky; the replay's recipe as model.

## 7. Checks before the tangential shear is read
(a) The model planted source by source comes back as alpha = 1 within 0.02. (b) Cross shear: alpha_x = 0 within 3 errors, chi-square p above 0.01. (c) Boost between 0.9 and 1.2 in every ring. (d) MUTATE, random points in place of the pairs, separate output: alpha 0 within 3 errors. If (a), (b) or (c) fails: NOT EVALUABLE until understood.

## 8. What may be said
- FLOOR on both footings: these pairs close CLF4's way out for clocks that soft, with light's halos weighed and not assumed. Not form B as adopted, whose rules carry no slow fall.
- alpha near 1 is what standard cosmology forecasts. It is no evidence for form B.
- alpha well above 1: halos heavier than the simulation's; then no slow fall fits worse, and a soft clock better. That would be said as plainly.

**Expected, written now:** alpha between 0.75 and 1.25: 0.75. mu_K 0 ruled out on alt 0.7, on canonical 0.6. No slow fall stays ALLOWED 0.9.

Termination line: WGH1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
