# FCP1B: blind second program for FCP1 (a push that costs a fixed energy per volume)

2026-12-22. Written from FCP1's frozen page alone. No program, output or number file of FCP1 was opened. Shared with it: the measured data, CLF5's fit for light, MGP1's and WGH1's pairs, projection, widths and score. The two-body push, the halos, their projection and the fall of the pairs are this folder's own. Cold dark energy, never a particle.

## Main row, light and pairs together

T = sqrt(light^2 + pairs^2). The starred y0 were asked for; the others are extra.

| footing | y0 | light S | pairs excess | T |
|---|---|---|---|---|
| canonical | 0.03 * | 1.26 | 6.22 | 6.35 |
| canonical | 0.05 * | 2.01 | 5.49 | 5.85 |
| canonical | 0.065 | 2.44 | 4.88 | 5.46 |
| canonical | 0.08 * | 3.02 | 4.49 | **5.42** |
| canonical | 0.10 | 3.80 | 4.08 | 5.57 |
| canonical | 0.13 | 4.77 | 3.26 | 5.78 |
| canonical | 0.185 | 6.16 | 2.36 | 6.60 |
| alt | 0.03 * | 1.55 | 6.13 | 6.32 |
| alt | 0.05 * | 2.29 | 5.21 | 5.69 |
| alt | 0.065 | 2.92 | 4.61 | **5.46** |
| alt | 0.08 * | 3.61 | 4.16 | 5.51 |
| alt | 0.10 | 4.42 | 3.47 | 5.62 |
| alt | 0.13 | 5.42 | 2.73 | 6.07 |
| alt | 0.185 | 6.82 | 2.14 | 7.15 |

On the main row alone, no y0 brings T below 5: SHUT on both footings, by 0.4 to 0.5. **This is not the page's word.** The page grades the weakest of all rows, which this program did not run. For a push that never ends, CLF5's weakest row lies 0.8 (canonical) and 0.6 (alt) below its main row. A drop of that size would turn the word into ONLY STRAINED.

## 1. Two bodies

Push over the point rate Q1 Q2/d^2, s = d/(R1 + R2). Neither method is a Legendre series.
- **Layer:** the zone's edge acts like a skin of even charge, and its shape is solved for.
- **Grid:** cylinder coordinates, a moving edge, self-energies taken out. Shown at 48 steps per unit length; 24 steps agree to 0.002.

| s | layer, share 0.5 | grid, share 0.5 | layer, share 0.8 | grid, share 0.8 | page |
|---|---|---|---|---|---|
| 0.25 | 0.9993 | 0.9993 | 0.9996 | 0.9996 | 1.00 |
| 0.5 | 0.9811 | 0.9811 | 0.9869 | 0.9869 | 0.98 |
| 0.75 | 0.8728 | 0.8728 | 0.8909 | 0.8909 | 0.88 |
| 0.95 | 0.6121 | 0.6118 | 0.6244 | 0.6240 | 0.62 |

- **The push agrees with the page** to about 0.01.
- **The distance up to which the joined zone has the lower J does not agree:** 1.081 at share 0.5 and 1.074 at share 0.8, where the page says 1.02 to 1.05. The push there is still 0.21. The layer gives the same with 49 and 73 nodes. For the pairs it hardly matters: ending the zone at 1.03 changes the excess from 5.49 to 5.45 (y0 0.05) and from 4.49 to 4.51 (y0 0.08), canonical.
- Pushes on the two bodies are equal and opposite to 0.0002. The push from the change of J agrees to 0.0001 in size.

## 2 and 3. Light, main row (44 rings)

Ordinary halos: chi-square 48.73. N is the mass factor, X the share, for the four bins in rising star mass; A = 1.00 everywhere.

| footing | y0 | largest share | chi-square | S | N | X |
|---|---|---|---|---|---|---|
| canonical | no cap | 150 | 44.10 | | 1.05, 1.9, 2.62, 2.62 | 70.9, 6.6, 8.0, 16.9 |
| canonical | 0.03 | 33.3 | 45.67 | 1.26 | 1.21, 1.9, 2.62, 2.62 | 33.3, 6.6, 8.0, 16.9 |
| canonical | 0.05 | 20 | 48.14 | 2.01 | 1.38, 1.9, 2.62, 2.62 | 20, 6.6, 8.0, 16.9 |
| canonical | 0.08 | 12.5 | 53.24 | 3.02 | 1.52, 1.9, 2.62, 2.74 | 12.5, 6.6, 8.0, 12.5 |
| alt | no cap | 150 | 42.76 | | 0.88, 1.66, 2.28, 2.18 | 86.2, 7.7, 9.4, 20.5 |
| alt | 0.03 | 33.3 | 45.16 | 1.55 | 1.05, 1.66, 2.28, 2.18 | 33.3, 7.7, 9.4, 20.5 |
| alt | 0.05 | 20 | 47.99 | 2.29 | 1.26, 1.66, 2.28, 2.28 | 20, 7.7, 9.4, 20 |
| alt | 0.08 | 12.5 | 55.81 | 3.61 | 1.32, 1.66, 2.28, 2.5 | 12.5, 7.7, 9.4, 12.5 |

S compares with the best of the ten y0, which is y0 = 0.01 on both footings (44.10 and 42.76). All ten are in `fcp1b_light.out`. The lightest bin asks for the heavy halos, and the cap hurts there first.

## 4. Pairs, main row

R1 + R2, median: 777, 545, 388 kpc (canonical) and 680, 472, 331 kpc (alt) at y0 0.03, 0.05, 0.08.

Changes at y0 0.08, canonical (4.49): R 15 per cent smaller 4.03, 15 per cent larger 4.83; joined zone kept to 1.2 with half the point rate 4.70. Half the step length at y0 0.05: 5.48 against 5.49.

## Known answers

| what | expected | found |
|---|---|---|
| ordinary halos, chi-square | 48.7 | 48.73 |
| halos on the law, no cap | 44.1 / 42.7 | 44.10 / 42.76 |
| pairs without slow fall, score | 1.63 | 1.630 |
| push that never ends, score of the main row (WGH1) | 7.00 / 7.18 | 7.03 / 7.15 |
| the same as excess | 6.81 / 6.99 from WGH1's scores | 6.84 / 6.96 |
| y0 = 1e-5, canonical, excess | as never ending | 6.84 |
| y0 = 50, excess | 0 | 0.00 / 0.00 |

The task named 6.0 to 6.7 for a push that never ends (canonical). Those are CLF5's weakest row and other draws; the main row is 6.8.

## What I chose myself

- Shares: 121 steps from 3 to 150, plus every 1/y0 exactly. Ring means over the ring's area.
- R is the outermost radius where the charge's own pull is D0 a0. A body whose charge never pulls that hard has no zone (3 to 7 per cent of bodies at the three y0).
- The two-body table runs over shares 0.5 to 0.99, with the share taken as R1^2/(R1^2 + R2^2); above 0.99 it goes over to a small body inside one ball.
- The fall: a fourth order splitting with a step length of its own for each pair. The 5 kpc smoothing is MGP1's.

## Where the page is unclear, or may be wrong

1. **Which charge is pushed (this can turn the word).** Section 2 says a galaxy can hold at most 1/y0 times its ordinary mass, and light is cut there. Section 4 pushes all charge inside the pair's distance. At y0 0.08, 63 per cent (canonical) and 57 per cent (alt) of the simulated bodies have more than 1/y0 inside R, so light and pairs do not use the same halo. I followed section 4. Two other readings, run after the main numbers were seen:
   - Charge beyond a body's own R not pushed: 4.19 instead of 4.49 (y0 0.08, canonical).
   - No more than 1/y0 times the ordinary mass pushed, R unchanged: 2.35 (canonical) and 2.19 (alt) at y0 0.08, and 3.48 at 0.05 (canonical). T would be 3.8, 4.2 and 4.0: STRAINED, not SHUT.

   Loose charge inside R still feels and makes the push, so I do not say the last reading is right. The page should say which it means.
2. **The sign of J.** The push equals plus the change of J with distance, not minus. So J is minus the energy of the pair, and "the lower solution" is the one with the higher energy. The page already says the action does not give this rule. It acts only between s = 1 and 1.08, so it does not move these numbers.
3. The joined zone reaches 1.07 to 1.08, not 1.02 to 1.05 (part 1).

Checked by hand and right: the cap 1/y0, D0 = y0/(1 + y0), and beta.

## Not done

Other rows, draws and weights, clusters, rotation curves, groups. `fcp1b_pairs.py` got the two readings of point 1 after the main runs; the new version gives 4.49 again at y0 0.08, canonical.

Files: `fcp1b_two.py`, `fcp1b_light.py`, `fcp1b_pairs.py`, `fcp1b_joint.py`, with their `.out`, `.json`, `.npz`.

FCP1B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
