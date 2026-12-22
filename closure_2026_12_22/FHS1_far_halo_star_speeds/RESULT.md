# FHS1 RESULT: do the halo stars beyond 80 kpc move as fast as form B says?

2026-12-22. TEST lane, information only: adopts nothing, moves no gate word. Rules frozen first (`5c50f47aac`); program, known answers and mocks
committed before any star was opened (`3ddbbfbd6a`); a blind repeat with its own code (`BLIND/`). kappa = 1/2, 5.41 and L* are FITTED. The two
footings are never pooled.

**Superseded on 22 December 2026 by [FHS2](../FHS2_desi_rr_lyrae/RESULT.md)** (DESI's speeds added, list cleaned by rule). The Keck speeds used below are 44 km/s too low; corrected, no word here moves (item 11 of [DEPARTURES.md](DEPARTURES.md)).

## Answer

f = speed of the stars / speed form B needs, 80 to 120 kpc. Quote both lines or neither.

| | canonical | alt | DESI's halo (not graded) |
|---|---|---|---|
| **by the frozen rules** | 0.882 +- 0.101, z -1.2: **PASSES, CONTESTED** | 0.852 +- 0.098, z -1.5: **PASSES, FRAGILE, CONTESTED** | 0.901 +- 0.098, z -1.0 |
| blind repeat, same rules | 0.876 +- 0.099: same words | 0.846 +- 0.096: same words | 0.895 +- 0.097 |
| **without the five Keck stars that no RR Lyrae catalogue has** (after the result) | 0.783 +- 0.093, z -2.3: would read **LEANS COLD** (blind 0.779) | 0.756 +- 0.091, z -2.7: would read **LEANS COLD** (blind 0.752) | 0.796 +- 0.090, z -2.3 |

**It passes by the rules, and the pass should not be trusted.** It rests on five objects that no RR Lyrae catalogue confirms; one of them is certainly a nearby star. Without them the stars are 22 to 24
per cent slower than form B needs, a lean of 2.3 (canonical) and 2.7 (alt) times the error, not a failure. An ordinary heavy halo leans about as much, so this counts
against a heavy outer Milky Way in general, not against form B in particular. Ordinary matter alone with Newton is far off (f 3.15 +- 0.32).

Circular speed at 90 kpc: 154 +- 18 km/s by the frozen rules, 137 +- 16 without the five; form B needs 174.4 / 182.3.

## The five stars (found by the blind repeat)

The frozen text asks two classifiers to agree on every proper-motion star. It did not ask that of the Keck stars, whose list dates from 2017. Of the 38 used, 33 are in PS1's
full table (239,044 candidates with every score down to zero) or in Gaia DR4's RRab list. Five are in neither; the nearest entry is 9 to 23 arcminutes away. They include the three
fastest of the 38.

| RA, Dec | listed distance | radial speed | light-curve grade in the paper | sideways speed at that distance, Gaia DR4 |
|---|---|---|---|---|
| 120.408, +11.033 | 79.7 kpc | +224 km/s | probable | **2,031 +- 41 km/s: a nearby star** |
| 3.776, +28.376 | 109.1 | +213 | probable | 833 +- 359 |
| 242.538, +21.511 | 87.4 | -190 | uncertain | 621 +- 132 |
| 355.486, +18.875 | 101.4 | +101 | probable | 104 +- 143 |
| 226.804, +25.506 | 106.9 | +90 | uncertain | 473 +- 219 |

One is certainly misplaced. The other four are unconfirmed, not disproved. In the whole list 8 of 112 are in neither catalogue (1.2 expected by chance), and their speeds scatter by
149 +- 38 km/s against 89 +- 6 for the rest. Dropping five Keck stars at random gives f 0.870 +- 0.022. **Gaia's quasar label is no help:** DR4 gives it to 161 of the 174
confirmed RR Lyrae.

The same motion check on all 73 radial-speed stars finds one more: a K giant at RA 47.51 with 640 +- 33 km/s sideways at its listed 78 kpc, above every model's escape speed (533 at most).
Other cuts, canonical / alt / DESI's halo:

- only the two too-fast stars out: 0.839 / 0.810 / 0.857 (z -1.7 / -2.0 / -1.5);
- those two and the unconfirmed ones out: 0.772 / 0.745 / 0.785 (z -2.5 / -2.8 / -2.4);
- the same, with DR4 motions for the K giants too (59 km/s per direction): 0.812 / 0.783 / 0.821 (z -2.1 / -2.5 / -2.0);
- the same, with star counts falling as r^-7.5 beyond 103 kpc: 0.972 / 0.934 / 0.968. **A steep drop in the star counts would remove the lean.** One DESI giant study finds it in one
  northern region; two RR Lyrae studies find none out to 145 and 300 kpc.

## North and south disagree

| after the result | canonical | alt |
|---|---|---|
| north alone (135 stars) | 0.765 +- 0.108 | 0.739 +- 0.103 |
| south alone (112 stars) | 1.087 +- 0.157 | 1.050 +- 0.151 |
| north, five stars out | 0.638 +- 0.092 (z -3.9) | 0.617 +- 0.089 (z -4.3) |
| south, five stars out | 1.002 +- 0.148 | 0.966 +- 0.142 |

In the blind repeat fitting the halves apart improves ln L by 13.0; the most in 200 mocks of a single settled halo is 9.1, and a gap in f this wide comes up in 2.5 per cent of them. The split is also there at
40 to 80 kpc (south minus north +0.18 +- 0.05). The error scale is the same in both halves (from parallaxes). The method assumes one settled halo; the outer halo is not one. That is why this is a lean and not more. The cause is not established.

**The fitted drift is not a measurement.** It came out at 0 +- 10 km/s along RFX1's direction, where published work has 32 to 47. In the north DR4's RR Lyrae show the drift growing as published
from 20 to 50 kpc (8 +- 3, 14 +- 5, 23 +- 5 km/s) and then nothing (3 +- 6, -8 +- 7, -6 +- 14); the south moves differently at every distance. RFX1 is not touched.

## Numbers

73 stars with radial velocities (25 BHB, 24 of them with DR4 motions; 10 K giants; 38 Keck RR Lyrae), median 87.6 kpc. 174 confirmed RR Lyrae with DR4 proper motions (148 PS1, 26 DES), median
88.1 kpc, median error 102 km/s per component. About 1,000 rows of DR4's RR Lyrae table look like stars beyond 80 kpc; a second survey's confirmation and the cuts for satellites and Sagittarius
leave these 174.

- At 90 kpc: sigma_r 88 km/s, sigma_t 44 km/s per direction, beta 0.75 (76 and 44 without the five).
- Error budget, canonical: stars 0.069, star-count slope 4.4 +- 0.5 0.074. f at slopes 3.9 / 4.9: 0.80 / 0.95.
- Power: a halo 25 per cent too slow leaves PASSES in 78 to 79 per cent of mocks, one 15 per cent too slow in 24 to 27 per cent.
- Bridge, 60 to 80 kpc, 489 stars: 1.06 +- 0.08 / 1.02 +- 0.08 (no bias factor). Taken at face value no smooth mass falls that fast: even a point mass
  would leave 164 km/s at 90 kpc, against 137 +- 16. Another sign that the outer sample is not simple.

**Variants, canonical / alt:** error scale 1: 0.917 / 0.885; no contamination parts, and a 3 sigma clip: unchanged; Sagittarius band 20 deg 0.857 / 0.828; no Rule 6 0.885 / 0.846; steep counts 1.103 / 1.061;
without BHB 0.901 / 0.870; without K giants 0.896 / 0.866; **without the Keck stars 0.813 / 0.785 (alt LEANS COLD: the FRAGILE mark)**; 80 to 100 kpc 0.845 / 0.815; PS1 only 0.871 / 0.841; distances x 1.05
0.880 / 0.850, x 0.95 0.854 / 0.826; Keck frame +20 km/s 0.878 / 0.848, -20 km/s 0.889 / 0.859.

**Published radial speeds in place of this lane's own (CONTESTED):** DESI K giants 101 km/s (arXiv:2604.01628) 0.995 / 0.961 PASSES; H3+SEGUE+MagE giants 77 (arXiv:2406.01676) 0.791 / 0.766 LEANS COLD; Keck
RR Lyrae 70 (arXiv:2512.09795) 0.735 / 0.710 LEANS COLD (the blind repeat has alt at -3.06: FAILS COLD, on the line); all four with their own scatter 0.848 / 0.820 PASSES. They contradict one another (chi^2 14.7 for 3).
With the five stars out this lane's own value, 76 km/s, sides with the two slower samples.

## Checks

K1 integral 4e-6; K2 field 3e-4, mass at 80 kpc 5.69 / 6.22e11; K3 RAW1's stars at 55 to 80 kpc: 125 stars, 95.30 km/s (RAW1: 95.3); error scale 1.045 +- 0.028 from 376 RR Lyrae in five satellites
(blind: 1.053); K4 200 mocks: mean f 0.976 (corrected for), scatter 0.068, coverage 65 per cent. Mutations: the Sun's motion flipped f 1.98, components swapped f 1.56: both bite; no sideways motion f 0.80, moves by
0.8 of an error. Conversion of proper motions against astropy: 1e-4 km/s.

## Never say

That form B is confirmed, or ruled out, beyond 80 kpc; that it passes, without the second line of the table; that an ordinary halo does better; that the five are quasars; that the Clouds' tug is absent;
that 1,000 DR4 stars were used.

## What would settle it

More confirmed stars with radial speeds. DESI's own RR Lyrae catalogue (arXiv:2504.02924, 6,240 stars, some beyond 80 kpc) is public on Zenodo and not on disk. After that, the star counts between 100 and 150 kpc.

## Files

`FROZEN_CRITERIA.md`, `DEPARTURES.md`, `fhs1_field.py`, `fhs1.py` (known, mocks, grade, stars, mutate), `fhs1_posthoc.py`, `fhs1_gaia_query.sh`, their outputs, `runs/`, `run1/` (first run, before the match was repaired), `data/README.md`, `BLIND/`.
