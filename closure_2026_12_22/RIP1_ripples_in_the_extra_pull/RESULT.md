# RIP1: NOT DECIDED on both footings, repeated. The ripples lean away from the place-by-place law

**Question.** Rings, gaps and lumps of the visible matter leave small bumps in a galaxy's speeds. If the extra pull at each place is fixed by the ordinary pull at that place (the local law), they show twice: through the matter's own pull and through the extra pull. A smooth halo shows them once. Which do 144 galaxies show?

**Answer.** By the frozen rules, not decided; an independent program gives the same word. The value lies nearer a smooth cloud than the local law. It says nothing for or against form B's own round cloud, which this test cannot tell from a smooth one. No gate word moves; nothing is adopted; kappa = 1/2, 5.41 and L* stay FITTED.

## The numbers (t = 1 is the local law, t = 0 a smooth cloud)

| | canonical | alt |
|---|---|---|
| t, first program | **+0.18 +- 0.28** | **+0.21 +- 0.26** |
| t, independent repeat | +0.34 +- 0.27 | +0.35 +- 0.26 |
| from a smooth cloud, model errors included (first, repeat) | 0.6, 1.1 errors | 0.7, 1.2 errors |
| from the local law, model errors included (first, repeat) | 1.8, 1.5 errors | 1.8, 1.5 errors |
| smooth cloud ahead of the local law in -2 ln L (first, repeat) | 7.6, 2.9 | 8.0, 2.2 |
| damping of the matter's ripples (first, repeat) | 0.57, 0.57 | 0.60, 0.59 |
| word, both programs | NOT DECIDED | NOT DECIDED |

First program: FRAGILE. Three variants read SMOOTH (all stars x0.7, quality 1 only, plain normal noise); none reads FOLLOWS or LEANS. Repeat: no variant changes the word (t from 0.17 to 0.63).

Shuffle check K1 passes in both, with blemishes: scatter 1.42 times the claimed error in the first program on canonical (limit 1.5), and a mean of -0.14 +- 0.04 in the repeat.

## After the fact (no word; `rip1_after.py`, `BLIND/`)

- **Stars and gas damped separately: t is about zero.** The second reader raised it, the first program confirms it: +0.03 +- 0.19 canonical, +0.05 +- 0.17 alt (repeat -0.01 +- 0.19). The stars' ripples come through at 0.53, the rest at 0.91. The fit is better by about 11 in -2 ln L, and the local law falls 18 to 19 behind. This is the strongest hint against the local law here. It was tried after seeing the result, and with a smoother noise shape the gain is only 2.8, so it is not a verdict.
- **Form B's round held cloud is not tested.** With properly smooth masses inside each radius it would read t = +0.2 to +0.3 on this scale, about what is measured. It fits as well as a smooth cloud (ahead by 1.1 canonical, 1.6 alt) and better than the local law (by 8.7 and 9.6).
- **Halos fitted to each galaxy** (repeat, canonical): the local law is ahead of an NFW halo by 10.3, level with a soft-cored one, 10.6 behind a squeezed one. With the noise shape that fits best all lie within 4.
- **Blur is not the reason.** Sharp or corrected curves: +0.14 +- 0.57; the rest: +0.37 +- 0.31.
- **Noise.** Fixed noise models give -0.01 to +0.27 (first program). A smoother shared part fits far better and gives +0.42 +- 0.32, with the local law and the smooth cloud level (repeat).
- **Odds.** With the noise and damping of the real curves, a value as low as measured came up in 0 of 60 made-up samples per footing with the local law true (repeat: 1 of 80), and one as high or higher in 15 and 12 of 100 with a smooth cloud true (repeat: 11 of 80). Faults of the models are left out of these odds.

## What it says, and what not

- SPARC's ripples give the local law no help and lean against it. They do not rule it out: stars that differ from the assumed mass, gas ripples that are not real or blurred outer parts can lower t to 0.6 to 0.8 with the law true.
- They do not favour a halo over form B either. The round cloud, a squeezed halo and a smooth halo all fit.
- **A few galaxies steer the value both ways** (repeat, canonical). Without the five that favour the law most (DDO161, NGC2915, NGC3741, DDO154, NGC3198) it is +0.05 +- 0.22; without the five that oppose it most (UGC04278, UGC02953 and NGC6946 lead them) +0.92 +- 0.39; without all ten +0.47 +- 0.30, still NOT DECIDED.
- Close earlier work: [Ko et al. 2025](https://arxiv.org/abs/2508.03569) looked for single features in SPARC and found no clear evidence for the rule of thumb behind this. New here: one number over all galaxies, damping kept apart from the extra pull.
- **No second sample.** PROBES (496 usable galaxies) ends where the extra pull begins. Better: gas-rich galaxies followed far out, at a resolution well below a disc length.

Files: `FROZEN_CRITERIA.md` (15a86abaf8, alone, before any real speed), `rip1.py`, `rip1.out`, `rip1_power.out`, rehearsals, `rip1_after.py` and outputs, `DEPARTURES.md`, `BLIND/`.
