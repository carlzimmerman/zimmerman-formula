# CLF5, blind second program: light alone does not rule out the clocks that are left; the joint score leaves about 1.8 to 3.5 per Mpc strained on canonical, about 2.3 to 3.5 on alt, by a thin margin

2026-12-22. Written from sections 3 to 6 and 8 of the criteria only. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy, never a particle.

## Method
- **Lenses.** DESI group catalogue with MSS1's repaired masses (only the 21,528 rows with flag -1 differ), measured redshift, open pixels of FSK1's sky (623 square degrees). Lone: 6,949, 7,596, 3,918 and 2,500 in the four bins.
- **Shear.** FSK1's loop compiled into this program's own folder; 40 random points per lens in the same one of 120 sky patches; LVM1's calibration factor; covariance per bin from leaving out patches, Hartlap factor. No boost correction.
- **Halos.** In units of 1/mu and a0 a halo depends only on mu^2 G M_b/a0 and X, so one solver serves every mu and footing. Inside: integration from the centre for many values of the free constant. Outside: a table of all fields that die away, integrated inward. The edge is where the two join.
- **Company.** All other central halos within 2 Mpc and 15 Mpc in depth round lone simulated galaxies (same rule, 81 per cent measured), NFW cut at the virial radius.
- **Pairs.** S^2 = (WGH1's table)^2 - 2.0^2, straight lines between.

## Checks before the signal
| Check | Result |
|---|---|
| Loop against my own great-circle sum, 200 lenses | mean within 0.07 of its error in every ring; per lens slope 0.9993, correlation 0.9997 |
| Point mass; NFW closed form | 5e-15; 1.7e-4 |
| Law halo returned as mu falls (0.02, 0.1) | within 0.1 per cent |
| Three halos with another integrator | X to 3e-4 or better, field dies away outside |
| CLF3's term: eta(0,S) = S^2/2; flux and slope against differences of eta | 4e-8; 2e-5 |
| Planted curve through the real source counts | within 0.1 per cent |
| Made-up law, stiff, ordinary and term halos | each returned exactly (chi-square 0, own N and X) |
| Cross shear, chi-square for 11 | 14.7, 9.2, 5.8, 11.5 |
| Random points, one half against the other | 14.8, 12.8, 20.7, 9.5; cross 10.3, 21.4, 6.0, 25.6 (p 0.007, the worst of 12) |
| Sources round lenses over random, inside 100 kpc | 0.92 to 1.00, no excess |

The signal was read once. The programs that made the scores were not changed afterwards (`b_before_reading.sha`). `b_after.py` was written after the reading and gives no word.

## Signal, Msun/pc^2 (main; the 12th ring, 630 to 1000 kpc, has no vote)
| Ring, kpc | 60-71 | 71-84 | 84-100 | 100-117 | 117-137 | 137-160 | 160-186 | 186-216 | 216-250 | 250-400 | 400-630 | 630-1000 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 10.3-10.7 | 30.8 | 19.7 | 10.6 | 12.3 | 2.9 | 7.8 | 12.3 | 7.2 | 5.3 | 4.1 | 2.8 | 1.1 |
| error | 14.2 | 11.6 | 8.4 | 8.7 | 7.1 | 6.6 | 5.6 | 4.4 | 4.1 | 1.6 | 1.1 | 0.7 |
| 10.7-11.0 | 43.2 | 43.0 | 18.8 | 29.7 | 14.0 | 23.9 | 7.5 | 12.9 | 4.9 | 3.7 | 0.6 | 0.2 |
| error | 14.6 | 12.0 | 10.6 | 7.9 | 8.1 | 5.6 | 5.0 | 5.1 | 4.2 | 1.7 | 1.0 | 0.7 |
| 11.0-11.2 | 69.0 | 31.2 | 60.7 | 38.7 | 37.7 | 35.4 | 14.1 | 13.0 | 26.1 | 9.7 | 2.5 | 1.5 |
| error | 19.5 | 16.6 | 12.2 | 12.7 | 10.2 | 7.8 | 8.4 | 5.7 | 6.1 | 2.4 | 1.6 | 1.1 |
| 11.2-11.5 | 52.4 | 60.6 | 20.3 | 44.5 | 39.6 | 46.2 | 32.5 | 26.1 | 18.1 | 21.8 | 14.7 | 5.2 |
| error | 28.4 | 19.7 | 16.8 | 15.4 | 13.5 | 12.4 | 10.7 | 7.6 | 8.1 | 2.9 | 2.2 | 1.2 |

Company is 0.3 or less in every ring that votes, so A stays at 1.00 (1.02 for the heaviest failures) and the row "A 1 +- 0.3" is the main row again.

## Scores
44 points. N and X in the order of the bins. All seven voting rows were run. "Weakest" = smallest S_light over them.

| Canonical | chi-square | N | X | S_light main | weakest | S_pairs | **joint** | word |
|---|---|---|---|---|---|---|---|---|
| ONE 0 | 35.8 | 1.15 1.66 2.46 2.46 | 64 8 9 18 | 3.43 | 2.08 | 5.87 | **6.2** | RULED OUT |
| ONE 2.3 | 30.1 | 0.70 1.47 2.34 1.36 | 56 9 8 31 | 2.45 | 0.75 | 4.63 | **4.7** | STRAINED |
| ONE 3 | 35.4 | 0.70 1.40 2.29 1.20 | 54 10 7 29 | 3.37 | 1.83 | 4.22 | **4.6** | STRAINED |
| ONE 3.5 | 39.6 | 0.70 1.33 2.23 1.09 | 49 10 7 29 | 3.94 | 2.44 | 3.92 | **4.6** | STRAINED |
| TERM 6.3 | 150.1 | 1.70 1.92 3.00 3.00 | its own | 10.6 | 7.9 | not run | 7.9 by light | RULED OUT |
| ORDINARY | 37.4 | 0.70 3.00 2.59 0.70 | 43 5 10 57 | 3.65 | | | | |

| Alt | chi-square | N | X | S_light main | weakest | S_pairs | **joint** | word |
|---|---|---|---|---|---|---|---|---|
| ONE 0 | 34.6 | 0.94 1.40 2.07 2.12 | 78 10 11 21 | 3.17 | 1.88 | 6.29 | **6.6** | RULED OUT |
| ONE 2.3 | 32.2 | 0.70 1.27 2.07 1.18 | 56 11 8 33 | 2.76 | 1.30 | 4.82 | **4.99** | STRAINED, on the line |
| ONE 3 | 38.6 | 0.70 1.15 1.97 0.99 | 51 12 8 33 | 3.75 | 2.36 | 4.36 | **4.96** | STRAINED, on the line |
| ONE 3.5 | 42.9 | 0.70 1.09 1.88 0.90 | 39 12 9 33 | 4.28 | 2.63 | 4.03 | **4.8** | STRAINED |
| TERM 6.3 | 143.6 | 1.50 1.74 2.65 2.23 | its own | 10.3 | 7.5 | not run | 7.5 by light | RULED OUT |
| ORDINARY | 37.4 | as above | as above | 3.58 | | | | |

**The rest of the grid, light, weakest row (canonical / alt).** 0.5: 1.75 / 1.51. 0.95: 0.92 / 0. 1.5: 0 / 0, the best stiffness for light. 2: 0.34 / 0.82. 2.6: 1.22 / 1.79. 5: 3.13 / 3.40. 6.3: 3.77 / 4.23. 10: 5.06 / 5.35. Joint: 0.5, 0.95 and 1.5 RULED OUT on both footings (6.1, 5.7, 5.2 / 6.4, 5.8, 5.4); 2 is 4.8 STRAINED / 5.08 RULED OUT; 2.6 is 4.6 / 4.96 STRAINED. TERM 10 and 16: 10.0 and 11.6 / 9.6 and 11.4, so TERM IS TOO LIGHT on both footings.

**Words this program would give (the row decides: on the main row alone every mu asked for is RULED OUT, on the weakest row only 0):** ONLY STRAINED LEFT, from about 1.8 (canonical) and 2.3 (alt) up to at least 3.5. Above 3.5 light alone is STRAINED at 5 and 6.3; the pairs there were not run by me.

**ORDINARY fits:** 37.4 for 44 points and 8 free halo numbers. On chi-square alone it is level with a stiffness of 3 (35.4 / 38.6) and better than 3.5 (39.6 / 42.9).

## After the reading, no word
- **Simulated lone galaxies with their own halos, nothing free,** fit badly: 97 for 44. The first three bins want 0.84 +- 0.16, 0.70 +- 0.11 and 0.85 +- 0.07 of them, the heaviest 0.67 +- 0.05. Shape is fine once scaled. This may be the star mass scale at the heavy end; it was not chased.
- **Scatter in halo mass at fixed star mass** (0.3 dex; the simulation has 0.23 to 0.38) barely moves ORDINARY (36.4) but helps the stiff clocks: 3.5 goes from 39.6 to 31.6 (canonical) and 42.9 to 33.9 (alt), because it smears the sharp edge. Main row S_light at 3.5 is then 2.8 / 3.2 instead of 3.9 / 4.3.
- **Old and fresh sky disagree about the best stiffness.** Old: 1.5 (15.9, against 36.0 at 3.5). Fresh: 3.5 (38.0, against 42.3 at 1.5). Canonical; alt alike.
- **Red carries the signal of a preferred stiffness** (25.4 at 1.5, 40.4 at 3.5); blue has none (41.8 at both).
- ORDINARY run on to 3 virial radii: 38.7.
- N held to 1 to 1.5: 1.5 stays best (28.5 / 27.1), 3.5 at 43.9 / 45.2, mu 0 at 54.1 / 44.5. X held at 59.5: 57 at best; one X for all four bins does not fit at any mu.

## What I trust least
1. **The margin.** On alt 2.3 and 3 stand at 4.99 and 4.96. WGH1's page does not give the no-slow-fall score of the row that votes, only "1.6 to 2.0". With 1.6 in place of 2.0 the canonical words stay (4.75 to 4.96 from 2 to 3.5), but alt becomes RULED OUT from 2.3 to 3 (5.14, 5.10) and stays STRAINED only at 3.5 (4.96). That number must be taken from WGH1's files.
2. **The dip at mu 1.5.** It comes from the heaviest bin, rings beyond 250 kpc, where a sharp edge happens to fit, and not from the fresh sky. S_light is counted from it.
3. **Which row votes.** Without the ring beyond 400 kpc S_light at 3.5 falls from 3.9 to 2.4. That row gives nearly every score from 2 up.
4. N sits on its lower limit 0.7 in the lightest bin from mu 2 up (alt 1.5), and on 0.7 and 3.0 for ORDINARY. The bounds are doing work.

## Errors found, and fairness
- **No error found in the physics as given.** It agrees with the equations derived again from the action density. Two remarks. An edge exists for every X from 3 to 150 at every mu and M_b tried, so the clause "where no such solution exists" was never used. For the term, an inner halo needs mu^2 G M_b/a0 below about 2 theta; no lens comes near that at 6.3.
- **Unfair to stiff clocks:** one X for a whole bin with a sharp edge, while real halos scatter. It costs them 8 to 9 in chi-square.
- **Unfair to stiff clocks:** S_light is counted from the best stiffness of the family, 1.5, which the pairs rule out. Counted from ORDINARY, the model that the pairs score is counted from, the main row at 3.5 is 1.5 (canonical) and 2.3 (alt), joint 4.2 and 4.7.
- **Unfair to the claim of a wide test:** taking the weakest of seven rows, one of them empty (A) and two of them with much of the data removed, makes RULED OUT hard to reach. In the main row alone the joint is above 5 at every mu asked for (5.2 to 6.8 / 5.6 to 7.0).
- The unmeasured-neighbour rule in the 0.6 dex row is not written down; 1.5 magnitudes were used here.
- That ONE at 1.5 beats ORDINARY by 13 in chi-square is **no evidence for form B**: that stiffness is ruled out by the pairs, the fresh sky does not share it, and ORDINARY fits.

**Not done:** TERM + REST; the pairs' programs at 5, 6.3 and 10 and for the term; the share of common sources.

Files: `b_common.py`, `b_lenses.py`, `b_shear.py`, `b_halo.py`, `b_halo_check.py`, `b_term.py`, `b_tables.py`, `b_company.py`, `b_fit.py`, `b_after.py` with their outputs. Large tables outside git in `_external_data/clf5_blind`.
