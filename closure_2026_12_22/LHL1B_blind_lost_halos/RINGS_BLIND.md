# LHL1B, second job: which rings object, and what could they have read? (LHL1 addendum A2, blind)

2026-12-23. `rings_blind.out` was written before the first program's rings and power files were opened, and not changed after. No vote. Canonical / alt, never pooled.

**Answer: the first program's count holds. The power numbers agree everywhere to 0.24, and all words of the main cut (beyond 200 kpc) are the same.**

| score | as it was | mended, t 1.56 | speed from C | none lost | power, over the four skies |
|---|---|---|---|---|---|
| soft clock with light (W1), all rings | 3.52 / 4.23 | 1.58 / 2.45 | 2.97 / 3.61 | 0.83 / 1.97 | 2.3 to 2.5 / 3.0 to 3.4 |
| the same, beyond 200 kpc | 1.47 / 1.94 | 1.34 / 1.76 | 1.44 / 1.86 | 1.13 / 1.51 | 0.9 to 1.0 / 1.2 to 1.4: NO POWER |
| 2 per Mpc, pairs alone, all rings | 5.94 / 6.11 | 4.60 / 4.71 | 5.42 / 5.57 | 4.24 / 4.35 | 4.4 to 4.7 / 4.5 to 4.8 |
| the same, beyond 200 kpc | 3.54 / 3.62 | 3.32 / 3.36 | 3.51 / 3.58 | 2.97 / 3.09 | 2.4 to 2.6 / 2.5 to 2.7: NO POWER |
| threshold 0.08 with light, all rings | 4.30 / 4.07 | 2.73 / 2.38 | 3.76 / 3.57 | 2.33 / 2.04 | 3.3 to 3.4 / 3.1 to 3.3 |

Stiffness 0 and 3.5, threshold 0.13, the other cuts and t 1.51 are in the `.out`.

**Is the power a fair measure?** It is a middle value, not a limit. I drew 4,000 skies in which pairs fall in the ordinary way (ring errors, 5 per cent more per ring, the weight), in each simulated sky:

| reads | middle, 16 to 84 per cent (mended) | above 3, over the skies | above 5, over the skies |
|---|---|---|---|
| soft clock with light, all rings | 2.1 (0.0 to 3.0) / 2.8 (1.5 to 3.6) | 14 to 22 / 42 to 52 per cent | at most 5 of 20,000 (longer run, not in the `.out`) |
| 2 per Mpc, all rings | 4.6 (3.7 to 5.6) / 4.8 (3.8 to 5.7) | 95 / 96 per cent or more | 33 to 41 / 39 to 48 per cent |
| soft clock, beyond 200 kpc | 0.8 (0.0 to 1.6) / 1.2 (0.0 to 2.0) | 0 / 0.4 per cent | none |
| 2 per Mpc, beyond 200 kpc | 2.7 (1.8 to 3.7) / 2.8 (1.8 to 3.7) | 39 / 41 per cent | 1 per cent |

- For the soft clock NO POWER beyond 200 kpc is right in its full sense. For 2 per Mpc it is right by the letter only: that score is counted directly, so ordinary scatter goes into it (no clock at all reads 1.8 with all rings). Its 3.3 beyond 200 kpc is met by 27 per cent of ordinary skies, so it says little against the clock.
- The soft clock's reading in the sky as it was is met by 6 per cent of ordinary skies; the mended one by about 65 per cent.

**Forecast, both errors halved (mended):** soft clock 4.0 / 4.1, 2 per Mpc 7.3 / 7.5, threshold 0.08 5.4 / 4.6. The soft clock would pass 5 in only 3 / 2 per cent of ordinary skies. Pairs twice as good would most likely still not shut it.

**Against the first program.** 440 of 448 numbers agree to 0.25. The other eight are scores, none is a power: seven for the soft clock with light or the threshold clock at 0.13, up to 0.57, in the skies "speed from C" and "none lost"; one 2 per Mpc by 0.26. Causes: other random lines of sight, and for C my cubic in t read a little below its grid (this moves 0.13 from 2.08 to 2.36 where the first has 2.65). Two words differ, both for 3.5 per Mpc outside the main cut and both on the line of 3 (inside 200 kpc on canonical, beyond 100 kpc on alt).

**The sentence for outside.** Its numbers are right (I get 2.3 to 2.5 and 3.0 to 3.4). Its "so" is not: a middle reading below 5 does not show that 5 was out of reach. The scatter shows it. It must also name the one clock, since the same pairs had a chance of a third to a half of shutting 2 per Mpc. Better:

> "If lone pairs fall in the ordinary way, today's pairs together with today's light would typically read about 2.3 to 2.5 errors against the clock that is soft where it is held on canonical, and about 3.0 to 3.4 on alt. Chance scatter moves this by about one error, and in fewer than 1 in 1,000 made-up skies does it reach the line of 5. So today's pairs could strain this clock, but had almost no chance of shutting it, whichever of our simulated skies is right. This holds for this clock only."

**Faults.** (1) The made-up skies trust the quoted errors, the 5 per cent and the weight; larger real errors would give more scatter. (2) Light is held at what was measured, not drawn; on alt it carries part of the reading. (3) A2 does not say in which sky the power must be below 3 (the first program takes the largest). For stiffness 0 beyond 200 kpc the word hangs on it: the power is 2.8 to 3.1 (first program 2.9 to 3.2), on the line, so AGAINST IT IN EVERY SKY could as well be NO POWER. (4) A2 reads 2 per Mpc directly (6.01 / 6.08 in the first program), `RESULT.md` has 5.87 / 6.07 for W2: two counts, not to be mixed. (5) Not independent: data, weight, light and scoring functions are shared with the first program.

Files: `rings_blind.py`, `rings_blind.out`. The extra moved pairs (72 small files) are not kept in the repo; `rings_blind.py move` makes them again in about 11 minutes.

information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
