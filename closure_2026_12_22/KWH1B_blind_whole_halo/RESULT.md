# KWH1B result: the blind second program for halos with a core, a gap and a shell

2026-12-22. **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt apart, never pooled. Cold dark energy, never a particle.

**At the page's own settings (theta 0.8) the whole halo is still too light for the lone galaxies: 4.2 to 5.0 errors in the weakest row, on both footings.** The clusters stand 3.8 to 5.0 errors off. At theta 0.5, which the lead added, light objects much less and at 3.5 per Mpc not at all, but there the clusters object most (5.9). No setting tried is good for both. The words, the pairs and the joint count are the lead's; none is given here.

## Light and clusters

S_light in errors. It compares with the better of ordinary halos and the best of the family. The weakest of seven rows counts.

| theta, mu per Mpc | footing | light, main row | light, weakest row | clusters C (common error 0.3) |
|---|---|---|---|---|
| **The page's settings; family = these two** | | | | |
| 0.8, 6.3 | canonical | 5.53 | **4.77** (sources behind z + 0.3) | 3.83 (2.57) |
| 0.8, 10 | canonical | 5.81 | **4.37** (no rings beyond 400 kpc) | 4.96 (3.32) |
| 0.8, 6.3 | alt | 5.99 | **4.97** (no rings beyond 400 kpc) | 3.79 (2.54) |
| 0.8, 10 | alt | 5.72 | **4.21** (no rings beyond 400 kpc) | 4.57 (3.06) |
| **The addition; family = all five** | | | | |
| 0.8, 6.3 | canonical / alt | 5.53 / 5.99 | 4.77 / 5.24 | as above |
| 0.8, 10 | canonical / alt | 5.81 / 5.72 | 4.92 / 4.58 | as above |
| 0.5, 3.5 | canonical / alt | 1.70 / 3.08 | **0.00 / 0.00** | 5.95 / 5.87 |
| 0.5, 5 | canonical / alt | 3.18 / 3.77 | **0.72 / 2.36** | 4.18 / 4.08 |
| 0.5, 6.3 | canonical / alt | 3.69 / 4.25 | **2.74 / 3.28** | 3.65 / 3.49 |

Best fit of the main row, by mass bin (A = 1.00 everywhere; ordinary halos have chi-square 48.7):

| setting | chi-square | N | X |
|---|---|---|---|
| canonical 0.8, 6.3 | 79.3 | 1.82, 2.18, 3.0, 2.09 | 18, 5.5, 4.1, 16 |
| canonical 0.8, 10 | 82.4 | 2.28, 2.62, 3.0, 2.28 | 4.5, 4.1, 3.7, 8.6 |
| alt 0.8, 6.3 | 84.7 | 1.59, 1.90, 3.0, 1.74 | 20, 6.4, 4.5, 19 |
| alt 0.8, 10 | 81.4 | 2.74, 2.39, 3.0, 2.50 | 3.4, 4.5, 4.1, 6.1 |

The heaviest bin carries most of the misfit (46 to 55 of about 80). In the third bin N stands at its upper limit of 3. All seven rows: `kwh1b_light.out`, `kwh1b_light_add.out`.

## How depth, X, core and shell hang together

- Up to the share of the largest core alone (X about 9 for 3e10, 6 for 1e11, 4 for 3e11 Msun at 6.3 per Mpc) there is a core and nothing else.
- Above it there is one curve of halos. **More depth means a smaller core, a wider shell and more charge.** At 1e11 Msun, 6.3 per Mpc, canonical: X 10 has a core to 56 kpc and a shell from 106 to 122; X 150 a core to 18 and a shell from 50 to 237 kpc.
- **No two halos have the same X** when the core runs to the edge of the soft part. A core that ends earlier is always the smaller one at the same X, so the page's rule (larger core) picks this curve.
- Theta 0.8: every X from 0 to 150 has a halo. None was missing.
- **Theta 0.5: X jumps** where the shell lets go of the core, by 5 to 14 per cent (1e11 at 3.5 per Mpc: 18.6 to 20.9). A share inside the jump is replaced, for that mass alone, by the largest share below it that has a halo. That was needed for 243 to 322 of 21,888 halos per table.
- At theta 0.5 charge can rest at once beyond the soft part, with no empty gap; 14 to 15 per cent of the halos are of this kind (0.7 per cent at theta 0.8). If a true gap is demanded, theta 0.8 moves by 0.02 at most; at theta 0.5 the weakest rows become 0.00, 0.00, 2.91 (canonical) and 0.00, 2.15, 3.57 (alt), against ordinary halos alone (`kwh1b_after.out`, no vote).
- Price, for the lead: in the best fits at theta 0.8 the law's core ends at 35 to 83 kpc, and the pull at the end of the gap is 0.4 to 1.0 of the law's.

## Known answers

- (a) Plain clock, ten per cent extra pull: 3.518, 1.979 (canonical), 3.354, 1.888 (alt); CLF2 3.52, 1.98, 3.35, 1.89. The first version of this check read its table coarsely and passed only just (DEPARTURES D9).
- (b) Core alone: 53.1, 80.5, 60.0, 62.3 kpc and 77.8, 85.8 on alt; CLF3 53.1, 80.5, 60.0, 62.4, 77.8, 85.9.
- (c) CLF5's main row through this path: ONE 6.3 5.944 / 6.271 (CLF5 5.946 / 6.271), TERM 6.3 8.022 / 8.209 (8.018 / 8.206).
- (d) The static equation holds in core, gap and shell to about 1e-5, away from the corners of the term. No negative charge.
- Clusters: theta 0 gives OFC2's A for four clusters within 0.0024. Planted halos of the term without errors give A of 0.001 or less. All 12 planted halos were usable in every setting.

## Against what I expected

- Light at 6.3 was expected near 3 and came out near 5: the shell helps less than I thought. At 10 I expected 4.5 and got 4.4 and 4.2.
- Clusters were expected at 5 or more at both stiffnesses. They came out lower, 3.8 at 6.3 per Mpc.

## Limits

- Three stiffnesses at theta 0.5 and two at theta 0.8 are a coarse sample; the best setting may lie between them.
- S_light depends on its family. With five settings the reference is lower in some rows, so two of the four theta 0.8 scores rise.
- Ordinary halos fit the same light. Nothing here is evidence for form B, and nothing here says how a core, a gap and a shell would form.
- The lead's words and joint counts came into my view during the evening. The programs were fixed before and did not change (DEPARTURES D10).

KWH1B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
