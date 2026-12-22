# RIP1 FROZEN CRITERIA: do the ripples of the visible matter show up in the extra pull?

Written 2026-12-22, committed alone, before any measured speed is compared with any of these curves. TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
The footings (canonical a0 = 9.36e-11, alt 1.13e-10 m/s^2) are never pooled.

## 1. Question

Form B's rules use a local law: the extra pull at a place is fixed by the ordinary matter's pull at that place. Then every ring, gap and lump of the matter shows twice in a rotation curve, once through its own pull and once through the extra pull.
An ordinary halo is smooth: the lumps show once, through the matter's own pull. Both give the same smooth curve, so only the ripples can tell them apart.

[OST1](../OST1_ordinary_step/RESULT.md) and [OMW1](../OMW1_one_field_for_the_milky_way/RESULT.md) could not separate form B from an ordinary halo: both fits are level. This is a place where they differ.

## 2. Measure

ln V of each galaxy = q (ripples of the smooth-cloud curve) + q t (what the local law adds to them) + a parabola in ln r + noise. **t = 1: the local law. t = 0: a smooth cloud.** q is the damping both share (beam, streaming, light that is not mass).
The parabola is free for every galaxy, so nothing smooth counts: not the level, not the slope, not the halo's shape, not distance or tilt.
Smooth cloud: the law's extra pull with its logarithm replaced by its own parabola in ln r.

- Galaxies: SPARC, quality 1 or 2, tilt 30 deg or more, six or more points beyond 0.5 disc lengths: 144 galaxies, 2766 points. Stars 0.5 / 0.7 (bulge).
- Per galaxy, integrated out: star mass (0.11 dex), gas mass (0.10 dex), the parabola. Noise: the listed errors, a white part and a part shared between neighbours (sizes and length fitted for the sample), and an own unknown scale for each galaxy (Student's t, 7).
- Error of t: from the scatter of the galaxies' own slopes, plus in squares the models' error, 0.15 at t = 0 and 0.35 at t = 1.
- z0 = t over its error; z1 = (t - 1) over its error.

## 3. Words, per footing

| word | when |
|---|---|
| **FOLLOWS THE MATTER** | z0 >= 3 and -2 <= z1 <= 2 |
| **LEANS TO FOLLOWING** | z0 from 2 to 3, z1 >= -2 |
| **SMOOTH** | z0 < 2 and z1 <= -2 |
| **IN BETWEEN** | z0 >= 2 and z1 < -2 |
| **BEYOND THE LAW** | z1 > 2 |
| **NOT DECIDED** | else |

**FRAGILE** if a variant contradicts the word (the rule is `moved` in `rip1.py`; a variant whose error is 1.5 times the main one or more counts only if it says the opposite):
v1 from 1.0 and v2 from 1.5 disc lengths; v4 a cubic in place of the parabola; v5, v6 all stars x0.7, x1.4; v7 quality 1; v8 tilt 40 to 80; v9 nearer than 20 Mpc; v10 no bulges; v11 plain normal noise; v12 without the galaxy that says most for t > 0.
Printed, no word: slower and faster half, gas-rich and star-rich, only beyond 2.5 disc lengths, how far the local law is ahead of the smooth cloud in -2 ln L (one free number each), the galaxies that say most.

Second reader: an independent agent repeats the main number and the words with its own program, blind. If its word lies on the other side, the lane carries NOT REPEATED.

## 4. Known before freezing

- Not blind in one respect: earlier lanes fitted ONE damping for all ripples of the local law and found about 0.8 (SPARC) and 0.64 (PROBES). A damping below 1 is what blur gives, and also what a smooth cloud gives. They did not ask which.
- Ko et al. 2025 (arXiv:2508.03569) looked for single clear features in SPARC: they correlate about 3 errors less with the matter's than expected under either idea, and no clear evidence for the rule of thumb behind this ("Renzo's rule") was found, mostly because few galaxies have clear features.
- No value of t has been fitted to a real speed by me or, as far as I found, in the repository.
- **Expectation:** q about 0.7; t between 0.5 and 1; FOLLOWS or LEANS, not solid.

## 5. Power, from made-up speeds ([rip1_power.out](rip1_power.out), committed before this file)

- With the local law true the word is FOLLOWS in about 17 of 20 samples at damping 0.8; with a smooth cloud true it is SMOOTH or NOT DECIDED in all 20.
- Faults the fit does not know move t from 0 by -0.12 to +0.08, and from 1 to between 0.62 and 1.33.
- **How other pictures would read, without noise:** NFW halo -0.05; soft-cored halo -0.03; NFW halo squeezed by the matter in full +0.42 (an upper figure: the matter inside each radius was taken from its own rippled pull). A round cloud held by the matter inside each radius, form B's own picture of the cloud: about 0.4 to 1.
- So FOLLOWS or LEANS speaks against a halo that does not react to the matter. It would not by itself exclude a squeezed halo, and it cannot choose between form B's local rule and its round held cloud. SMOOTH would speak against both of form B's readings.
- PROBES (496 usable galaxies) cannot answer: the claimed error of t is about 0.6, because its curves end where the extra pull begins. It is not used, so there is no second sample.

## 6. Checks

- K1: with another galaxy's extra ripples in place of its own (40 shuffles), f averages to zero and its scatter is 0.6 to 1.5 times the claimed error. If K1 fails, no word is given.
- K2: rehearsals on made-up speeds give the right side for both truths (done: LEANS TO FOLLOWING +0.96 +- 0.30 for the law, SMOOTH -0.03 +- 0.24 for the cloud).

## 7. Limits known now

Arms push gas in and out where the matter is lumpy. Such streaming is a ripple tied to the matter that is no pull, and could raise or lower t. SPARC's curves come from beams of very different width. Light at 3.6 micron is not all mass. A result on SPARC alone has no fresh sample behind it.
