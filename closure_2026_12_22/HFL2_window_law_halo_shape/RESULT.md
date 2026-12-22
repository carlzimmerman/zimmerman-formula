# HFL2 RESULT: are the window law's halos as flat as the ones Euclid measured?

> **Correction, 22 December 2026 (found while freezing [`HFL5`](../HFL5_cold_halo_shape/FROZEN_CRITERIA.md)).** This page lets the law's halo run on to all radii. Form B as adopted does not: by its rule 6 the law's halo ends at the third caustic, 30 to 72 kpc/h
> for these galaxies, and nearly all of Euclid's points lie outside it, where the rule puts ordinary cold dark energy. So what this page says about "the present field", "the round reading" or "form B" holds for **the law without its edge, not for form B as adopted**. Its numbers and words stand for that. HFL5 computes form B with its edge.

**Too flat at the middle of the inputs: the sharp-ball version gives 0.236 on canonical and 0.259 on alt against 0.146 +- 0.015, 6.2 and 7.8 errors too much. The inputs are so loose (a factor of about 1.8 either way) that the frozen word is WITHIN THE BRACKETS, which decides nothing.**
On alt the whole range (0.147 to 0.458) lies above the measured number. Still, it is the first law tried here that can stretch the halo of a red galaxy this much from its visible matter alone.
It is no rescue of the law: the same law fails on how strongly galaxies bend light (`../BLW_window_law/BLW4_lensing/`).
**Since done:** `../HFL3_outer_light_shape/` replaces the guessed shape of the faint outer light by a measured one, and `../HFL4_peaked_window_halo_shape/` tests the peaked form of the window law. An independent repeat of this page agrees (below).

2026-12-22. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are fitted. Footings canonical and alt, never pooled. The measured numbers were known before the rules were frozen (b9eb91f686); one check was reworded and two softer
versions were added before any prediction (957b0200fe).

## In plain words

Euclid finds that the mass around red galaxies is stretched the same way as their stars, by 0.146 of the starlight's stretch ([arXiv:2612.06413](https://arxiv.org/abs/2612.06413)). The window law lets the galaxy law act on the matter inside balls of every size.
A ball whose edge cuts through a galaxy holds only part of it, and the square root in the law does not average that out. Far out such a halo therefore keeps a trace of the galaxy's shape that fades as size over distance, while the present field's fades nearly as the square of that.
At the distances measured neither limit is reached: there the local stretch falls as distance^-0.6 for sharp balls and as distance^-1.1 for the present field, and soft windows, which leave no such trace, give most of the same gain.
All red galaxies at the middle inputs, times the present field: sharp balls 3.4 (4.9, 3.8 and 3.0 in the three mass columns), S-gauss 2.7, S-poisson 1.7.

## Result

Law [input range], measured minus law in errors, word. ON = on the number; by the frozen rule it counts only after the blind repeat, which agrees (below). "within" = within the brackets, decides nothing.

| canonical | measured | **P, sharp balls (the lane's word)** | S-gauss | S-poisson |
|---|---|---|---|---|
| red, log M* 10 to 10.5 | 0.202 +- 0.039 | 0.178 [0.082, 0.335], +0.6, ON | 0.123 [0.046, 0.250], +2.0, within | 0.059 [0.020, 0.140], +3.6, within |
| red, 10.5 to 11 | 0.110 +- 0.022 | 0.238 [0.129, 0.426], -5.7, within | 0.183 [0.089, 0.339], -3.2, within | 0.107 [0.047, 0.215], +0.1, ON |
| red, 11 to 11.5 | 0.163 +- 0.022 | 0.254 [0.156, 0.437], -4.1, within | 0.211 [0.124, 0.368], -2.2, within | 0.143 [0.079, 0.257], +0.9, ON |
| **all red** | 0.146 +- 0.015 | **0.236 [0.134, 0.418], -6.2, within** | 0.187 [0.098, 0.339], -2.8, within | 0.116 [0.057, 0.223], +2.0, within |
| blue, all | 0.101 +- 0.051 | 0.229 [0.070, 0.454], -2.5, within | 0.135 [0.034, 0.325], -0.7, ON | 0.083 [0.022, 0.207], +0.4, ON |
| blue, z >= 0.4 | 0.020 +- 0.069 | 0.204 [0.063, 0.403], -2.7, within | 0.119 [0.030, 0.287], -1.4, ON | 0.073 [0.020, 0.182], -0.8, ON |

| alt | measured | **P, sharp balls (the lane's word)** | S-gauss | S-poisson |
|---|---|---|---|---|
| red, log M* 10 to 10.5 | 0.202 +- 0.039 | 0.195 [0.090, 0.368], +0.2, ON | 0.135 [0.050, 0.274], +1.7, ON | 0.065 [0.021, 0.153], +3.5, within |
| red, 10.5 to 11 | 0.110 +- 0.022 | 0.261 [0.141, 0.467], -6.7, within | 0.200 [0.098, 0.372], -4.0, within | 0.117 [0.051, 0.235], -0.3, ON |
| red, 11 to 11.5 | 0.163 +- 0.022 | 0.278 [0.171, 0.479], -5.2, within | 0.231 [0.136, 0.403], -3.1, within | 0.157 [0.087, 0.281], +0.3, ON |
| **all red** | 0.146 +- 0.015 | **0.259 [0.147, 0.458], -7.8, within** | 0.205 [0.108, 0.372], -4.0, within | 0.127 [0.063, 0.244], +1.3, ON |
| blue, all | 0.101 +- 0.051 | 0.252 [0.077, 0.498], -3.0, within | 0.148 [0.037, 0.356], -0.9, ON | 0.091 [0.024, 0.227], +0.2, ON |
| blue, z >= 0.4 | 0.020 +- 0.069 | 0.224 [0.069, 0.443], -3.0, within | 0.131 [0.033, 0.314], -1.6, ON | 0.080 [0.022, 0.199], -0.9, ON |

For comparison, all red, from HFL1: the action's own field 0.069 [0.038, 0.128] / 0.076 [0.042, 0.139]; the round reading 0.012.

- **Versions that switch off outside dense balls.** T(5.55): 0.224 / 0.240 for all red, like P but close to nothing beyond 150 kpc/h for the lightest galaxies. T(178): 0.113 / 0.110; ON the number in the two heavier columns, SHORT for the lightest red galaxies, and with nearly all of its stretch inside 100 kpc/h.
- **S-gauss has the window that `../BLW_window_law/BLW5_relativity/` calls HEALTHY AT A PRICE** (its "heat window"; the two strength functions, worked out separately, agree within 3 parts in 10,000, `hfl2_compare.out`). That word is unreviewed and holds only with a cut at 24 parsecs, which makes no
  difference here. P without the cut, this lane's headline member, fails there.
- **Shape with distance** (frozen rule, both footings): P and S-gauss FALLS LIKE THE LAW; S-poisson and T(5.55) NOT SETTLED; T(178) FLATTER IN RADIUS THAN THE LAW. The first word only compares with a halo of one constant shape (P is better by 7.9 in chi^2, the present field by 3.9), so it does not single out
  windows. The heights P's profile asks for are 1.03, 0.46 and 0.61 of the prediction.

## What it means

- If the law acts on windows, visible matter alone can stretch the halo by at least as much as is measured. That is not a full account of these lenses: the law makes only 0.56 to 0.71 (alt 0.62 to 0.78) of the round signal, so more mass is needed, and under P at the middle inputs that mass would have
  to lie across the galaxy (below).
- It says little for or against the window law. Nearly all of the signal comes from the faint outer light, whose flattening is a guess here: 1.5 times flatter gives 1.5 times the signal. `../HFL3_outer_light_shape/` puts measured outer shapes in place of the guess.
- **It pulls against the Milky Way.** In unfinished numbers of `../BLW_window_law/BLW1_discs/` the sharp balls pull toward the disc at the Sun, 1.1 kpc up, with 85 to 115 / 91 to 122 Msun/pc^2, more than the present field (71 to 92 / 75 to 97) for every mass model; 66.4 +- 2.2 is measured. That is 1 kpc
  from a disc, not 100 kpc from a red galaxy, so the data do not conflict; but one law has to serve both.

## After the fact, deciding nothing

- **Where the stretch sits** (`hfl2_radius.out`). Cut at 95 kpc/h (141 kpc), Euclid's red galaxies have 0.158 +- 0.018 inside and 0.108 +- 0.023 outside, a ratio of 0.68 +- 0.17. The middle inputs give 0.69 (P), 0.61 (S-gauss), 0.49 (S-poisson and the action's field),
  0.26 (round reading), 0.11 / 0.09 (T(178)); a halo with one shape everywhere gives 1. The inputs move P from 0.53 to 0.89 and the action's field from 0.38 to 0.68, so the fading alone cannot pick a law either.
- **The run with mass** (`hfl2_compare.out`). With one free factor for each law chi^2 (two degrees of freedom) is P 8.1, S-gauss 9.2, the action's field 11.4, S-poisson 11.8, T(5.55) 12.1 / 12.9, the round reading 19.3, T(178) 25.9 / 27.9. One and the same number for all three columns gives 5.3:
  the dip in the middle column, which no law makes, is weak, and the paper reports no trend with mass. On alt the factor P asks for (0.55) is just outside what the brackets allow (0.57 to 1.77).
- **What else sits there** (`hfl2_rest.out`). The law's halo makes 0.6 to 0.7 of the round signal. At the middle inputs whatever makes the rest would have to be round under S-poisson (0.07 +- 0.04 of the starlight's stretch; alt 0.05 +- 0.05), as hot gas roughly is, and lie across
  the galaxy under S-gauss (-0.13 +- 0.05; alt -0.20) and P (-0.30 +- 0.05; alt -0.43).

## Certified (HFL2.lean, exit 0, standard axioms only; the false twin fails 5 of 5)

Certified are one inequality and the algebra behind three coefficients. Which balls count and with what weight is put in by hand; the solver confirms the coefficients.

- sqrt(F) + sqrt(1 - F) >= 1 for a ball edge that cuts off a share F of the galaxy, with equality only at 0 and 1; for Newton the same sum is zero. So the round extra mass always grows at first order, by (3/2) J0.
- The extra density's l = 2 part is (9/4) J2 / r of the round part: a stretch of first order wherever J2 is not zero.
- A sum with no first moment has no first-order term, which is the case of a soft window about the centre of mass. For the Gaussian window in the weak limit the l = 2 part is (16/3) q/r^2, q = <r^2 P2> of the galaxy; the action's field has between 3 and 4.5.

The numbers themselves are computed, not certified.

## Checks

One check, K2, failed as first frozen (8.0, 5.6 and 2.8 per cent high) because a galaxy of finite size does not give the point-mass signal in this law; it was reworded before any prediction (`AMENDMENT_1.md`). As amended the known-answer checks pass for the three windows of the table:
Newton gives back the galaxy's own signal (within 0.9 per cent), a compact round galaxy gives the galaxy law (0.4 per cent) and no stretch, and halving every grid step moves the shape by at most 0.2 per cent. The hand formula was tested for P (0.7 per cent far out) and S-gauss, not for S-poisson.
The two T versions have no known-answer test of their own. The weak-constant mutation and the turned sign fail in all three windows. How the solver got there is in `DEPARTURES.md`. Another agent checked this page against the outputs (`REVIEW.md`); its points are worked in.

## Independent repeat: AGREES

Another agent wrote its own program from the law, the galaxy lists and the estimator, without seeing a number of this page (`blind/RESULT_BLIND.md`; its outputs, there called `out/`, are in `blind/outputs/`).

| | P, canonical / alt | S-gauss | S-poisson |
|---|---|---|---|
| all red, here | 0.236 / 0.259 | 0.187 / 0.205 | 0.116 / 0.127 |
| all red, repeat | 0.240 / 0.263 | 0.184 / 0.202 | 0.108 / 0.118 |
| test galaxy (half-light radius 0.4 r_M, axis ratio 0.6), shape over round signal at 3, 6, 12, 25 r_M, here | 0.180, 0.143, 0.100, 0.057 | 0.176, 0.131, 0.081, 0.036 | 0.154, 0.098, 0.045, 0.013 |
| the same, repeat | 0.180, 0.143, 0.100, 0.057 | 0.175, 0.131, 0.080, 0.036 | 0.149, 0.094, 0.043, 0.012 |

- Red rows agree within 2 per cent for P and S-gauss; S-poisson is 7 per cent lower in the repeat, which puts its own grid error there at 2 to 3 per cent. Blue rows are 5 to 14 per cent lower in the repeat; it treats thin discs more roughly and says so.
- With the repeat's middle values and this page's ranges, scaled along, all 36 rows (three windows, six samples, two footings) keep their word. The repeat gives no word of its own: it was asked for only four of the seven ranges. Those four agree with the ones here (P: outer light x 1.5 gives 1.49, x 0.7 gives 0.70), although it let the outer light change in a step at 2 half-light radii and not in a ramp.
- Three of its checks were not finished (a finer run of P's full test galaxy, a finer Newton check and a tilted disc for S-poisson).
- Its criticisms: a verdict from P alone is a verdict on sharp ball edges, since the window moves the answer by a factor of 2.2; the answer is nearly all about faint outer starlight; the galaxy is alone and the lenses are not. All three are in this page.

## Limits

- **The galaxy is alone.** In this law neighbours and the thin sea of gas share the big balls and soften the pull (BLW4: about 30 per cent less at 200 kpc). What that does to the shape is not computed. HFL1's estimate of the visible neighbours (about +0.02, no word there) would probably push P further over.
- The faint outer light rules the ranges. Published stacks disagree about it: [arXiv:1404.2123](https://arxiv.org/abs/1404.2123) has the outer part rounder than the inner at every mass and flatter with mass, [arXiv:1102.4330](https://arxiv.org/abs/1102.4330) has it flatter than the inner for heavy
  red galaxies (0.25 at 10 kpc, 0.30 at 100 kpc). A rounder outside brings P down towards the data.
- One measurement with uncalibrated shapes, read off figures; the words use the printed numbers. Twist between inner and outer light is not covered.
- Lensing is taken equal to dynamics. The reach of the T versions is fixed at 50 and 15 r_M for all masses.
- My expectations written before the prediction (P 0.12 to 0.2, soft windows 0.06 to 0.10 for all red) were too low.

## Where things are

`hfl2_window.py` (balls), `hfl2_soft.py` (soft windows), `hfl2_tables.py`, `hfl2_predict.py/.out/.json` (words), `hfl2_rest`, `hfl2_radius`, `hfl2_compare` (after the fact), `HFL2.lean`, `blind/`, `DEPARTURES.md`. `cache/` is not committed; `hfl2_tables.py` rebuilds it.
