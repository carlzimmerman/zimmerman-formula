# WBM20, second program: what it finds

Written 2026-12-26 from `../FROZEN_CRITERIA.md`, `BRIEF.md` and the plain tables, without opening any other program or output of this lane or of WBM18. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

**Word: CANNOT TELL, because checks G2 and G3 fail, both narrowly.** Without the checks the letter would give LEANS NEWTON, FRAGILE.

| | canonical | alt |
|---|---|---|
| beta (0 Newton, 1 the law) | 0.10 +- 0.41 | 0.08 +- 0.31 |
| errors from Newton / from the law | 0.2 / 2.2 | 0.3 / 3.0 |
| scatter on 24 made-up skies, truth 0 / 1 | 0.10 / 0.10 | 0.10 / 0.08 |
| KEEP; longer or shorter hidden orbits; mass ratios; stability limit | 0.17; 0.05; 0.34; 0.02 | 0.12; 0.04; 0.25; 0.03 |
| counts; errors squared; cut; orbit shapes; largest miss; form of the law | 0.03; 0.02; 0.04; 0.03; 0.03; 0.05 | 0.02; 0.02; 0.03; 0.02; 0.03; 0.05 |
| m; c | -0.128; -0.16 | -0.129; -0.16 |
| fs: old near, old far, solved, new | 2.1, 2.5, 2.7, 3.2 | 2.1, 2.5, 2.7, 3.3 |

- **Checks.** G1 passes (0 and 1 come back within 0.03). G2 fails: seven bins of pull, chance 0.0011 (canonical); 28 cells, chance 0.0005 (alt). The largest misses are in the closest pairs, over 30 a0 (mean y 1.133 seen, 1.111 in the model over 100 a0, error 0.008); of the seven bins none below a0 is off by more than 1.7 of its errors. G3 fails on canonical: 2.6 errors (alt 2.3). G4 passes (1.1 errors), G5 passes (0.49 / 0.58). Told after the reading, without a vote (`second_after.out`): single pairs spread 1.11 times wider than my errors expect; with errors widened by that, G2 and G3 would pass on both footings, by a little.
- **Rows with another word than LEANS NEWTON** (all CANNOT TELL; beta canonical / alt): KEEP 0.40 (0.20 / 0.20), mass ratios over 0.3 (0.52 / 0.44), steeper counts (0.20 / 0.16), heavy half (0.21 / 0.20), no slope with mass (0.59 / 0.50), c = 0 +- 0.25 (0.25 / 0.22). All rows: `second_read.out`.
- **The hidden stars are the weak point.** The fast pairs ask for two to three times as many as the census says, most in the new set, and for fewer with growing separation (c is pulled two of its errors below zero).
- **Census.** The population describes the companions seen beyond 100 au on the sky (seen over foretold 0.92 to 1.04). Nearer it does not: 0.63 at 50 to 100 au, 0.30 under 50 au.
- **KEEP from the changes of motion** at 3, 4, 5 errors: near 0.53, 0.36, 0.25; far 0.50, 0.23, 0.09; together 0.51, 0.27, 0.14. No single number; 0.27 was used for the row "mine" (beta 0.12 / 0.11).

**Chosen by me:** k and C such that round and long orbits both give a mean of 1; companions' own orbits: any e from 0 to 0.9 alike, circles under 12 days; Gaia's error of one look 0.13 to 0.6 mas, RUWE from what a straight line leaves over; the share normalised at 4.6 thousand au; shorter and longer hidden orbits = middle of the period law 0.5 lower and higher; "error under 0.05" in units of the circular speed; fast pairs counted in four bins of separation, the 35 % one number a group; weights from the spread expected with fs = 1; made-up skies with fs = 1, c = 0. After the first test skies and before the reading I made the tables of Newton's orbits less noisy; both truths came back before and after.

**Unclear on the page:** the 0.05 +- 0.08 of section 2 and the c = 0 +- 0.08 of section 3 (I put s^0.05 into F0 and c on top); what the mass of a pair with a hidden star means; pairs with a companion that is seen are in the sum, but F0 counts only the unseen; the unit of "error under 0.05"; which fs the made-up skies should have; WBM3's counts and WBM18's own hidden stars are not given, so those two rows are missing.
