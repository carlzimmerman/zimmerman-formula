# OPR8 result: a clock that is soft inside halos does not make galaxies fall better; pairs rule it out at 2 per Mpc outside, strain it at 3.5 and 6.3, allow it from 10

> **Added 26 December 2026 ([WRD1](../../closure_2026_12_26/WRD1_words_against_their_own_rules/RESULT.md)).** The title and the table below are this program's own. The word that counts is the milder one of two programs: at 2 per Mpc lone pairs **strain** the clock and do not rule it out; no stiffness on the grid is ruled out.

2026-12-22. Criteria: `FROZEN_CRITERIA.md`, committed alone (d4e04b6ad2). Departures: `DEPARTURES.md` (D1 to D11). **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. The clock's charge is cold dark energy, never a particle. Form B as adopted carries no slow fall and is not touched.

**A blind second program (OPR8B, 4387dad383) agrees on the pairs from 3.5 up and is milder at 2. By the rule that the milder word counts, the lone pairs' word is now: STRAINED from 2 to 6.3, ALLOWED from 10, both footings; ruled out at no stiffness on the grid.** Companions stay ALLOWED from 2 (this page's word is the milder one), but OPR8B's test, which is not blind, strains them up to 3.5. Comparison at the end.

## Words

| mu_out per Mpc | Canonical | Alt |
|---|---|---|
| **Lone pairs** | **RULED OUT up to 2, STRAINED at 3.5 and 6.3, ALLOWED from 10** | **RULED OUT up to 2, STRAINED at 3.5 and 6.3, ALLOWED from 10** |
| **Companions of lone galaxies** | **ALLOWED from 2, by a test that is BLIND** | **ALLOWED from 2, by a test that is BLIND** |

The words are the same at theta 0.5, 0.8 and 0.95. The word at 2 is [FRAGILE] and so is the word at 6.3 (section "How firm"). No cell met the frozen rule for NOT EVALUABLE.

## In plain words

A galaxy that carries its halo falls too slowly, because the clock pushes back on it. The hope was that a clock soft inside halos and stiff between them would push less. It does not. Seen from outside, only the far field of a galaxy's clock counts, and that field starts to fade at the edge of the soft zone, not at the centre. So at the same stiffness outside, the push is as strong as before or up to about 1.5 times stronger (up to 10 per Mpc). Only more stiffness between galaxies helps, and lone pairs need about 10 per Mpc. Rotation curves (CLF3) pass only up to about 10. That leaves a narrow place near 10, if any.

This is no evidence for form B: at 10 the pairs are merely fitted no worse than the line of 3 errors, and no slow fall at all fits them better (1.6).

## The push

**Momentum.** The clock's energy e(|grad S|, S) depends only on the field and its gradient. So the force density on the charge is a divergence, rho d_i Xi = d_j(P_j d_i Xi - e delta_ij), and the total force on a galaxy is the flux through any surface round it. Inner details drop out. To first order in the outside push e (the push at its place with the galaxy absent):

force = -A e, and the fall is a = g - [A/(M_b + M_tau)] e, where Xi goes to G A exp(-mu r)/r far away.

**The amplitude A** is not M_tau. For one stiffness and charge in a shell at x = mu r it is M_tau exp(x)/(1 + x), always above M_tau (1.04, 1.14, 1.36 at x = 0.3, 0.6, 1). With the soft term, Qh = G M_tau mu_out^2/a0:

| Qh | 0.001 | 0.01 | 0.03 | 0.1 | 0.3 |
|---|---|---|---|---|---|
| A/M_tau, theta 0.5 | 1.15 | 1.33 | 1.48 | 1.72 | 2.05 |
| theta 0.8 | 1.18 | 1.41 | 1.60 | 1.95 | 2.48 |
| theta 0.95 | 1.20 | 1.44 | 1.65 | 2.04 | 2.67 |

**Pair.** Force = G A_1 A_2 (1 + mu d) exp(-mu d)/d^2 times C. C comes from the full two-body solution (0.4 to 1.2 in the table) because the two fields do not simply add.
**Companion inside a host's halo.** There the push is the whole pull g, so it falls at g/(1 + m), m = its halo over its ordinary matter. Beyond that halo the push fades.

Push over MGP1's at equal stiffness outside, ring medians for 50-100, 100-200, 200-350, 350-500 kpc, canonical, theta 0.8 (`opr8_use.out`): 1.12 1.01 0.97 1.00 at 2; 1.24 1.02 1.02 1.09 at 3.5; 1.42 1.07 1.12 1.24 at 6.3; 1.29 1.16 1.27 1.44 at 10.

## Limits and checks

| Check | Result |
|---|---|
| (a) key off, small charge: Yukawa force | PASS, within 0.7 per cent |
| (b) flux the same through every surface, and equal to -A e with two different insides | PASS, 0.994 to 0.999 |
| (c) two-body force by two methods | PASS in the test cells, 1 per cent. In the tables, cells off by 5 per cent or more are left out (one row of the largest charge) |
| (d) finer mesh | PASS, 0.995 to 1.004 |
| (e) one stiffness, pairs | PASS. CLF4's formula; WGH1's widths to 0.0 km/s in five rows; its scores to 0.01; the blind program's scores exactly |
| (e) one stiffness, companions | PASS. CLF4's corrected table to 0.0000 in L |
| (f) mu_out to infinity | PASS. The term then holds no halo, so there is no push and no slow fall. With halos put in by rule 6, only halos that touch push: scores 1.6 / 1.7, ALLOWED |
| Sabotage, pairs (push turned round) | PASS, words change: 5.42 to 1.45 and 4.73 to 0.80 canonical, 5.62 to 1.47 and 5.12 to 0.85 alt |
| Sabotage, companions | **No voting word changes: the test is BLIND.** The deciding row is too weak a test: it already said ALLOWED everywhere. Main-sample words do change (8 of 15 canonical, 6 of 15 alt) |
| Rerun from nothing after the restart | theta 0.5 at 6.3: exact. theta 0.8 at 3.5: 0.014 apart, all of it from an order of arithmetic changed in between (D9) |

**Second look by the lead session, with its own code** (the far field built outward from inside by trial): A/M_tau read at x = 4, still climbing with x: 1.32 against 1.33 (theta 0.5, Qh 0.01), 1.39 against 1.41 (0.8, 0.01), 1.91 against 1.95 (0.8, 0.1), 2.00 against 2.04 (0.95, 0.1). So the push really is stronger than the charge alone. The two-body solutions, the simulated pairs and the scores were not redone; a blind second program (OPR8B) is running in another session.

## Pairs

Errors away from the measured widths; lines at 3 and 5. The mildest of three programs decides. Mildest theta of each cell, with the row that decides:

| mu_out | Canonical: deciding score | Main sample | Alt: deciding score | Main sample |
|---|---|---|---|---|
| 2 | 5.39 RULED OUT (theta 0.95, DESI redshifts only) | 5.83 | 5.54 RULED OUT (theta 0.95, lag 0.5 Gyr) | 6.06 |
| 3.5 | 4.63 STRAINED (theta 0.8, lag 0.5 Gyr) | 5.14 | 4.79 STRAINED (theta 0.95, lag 0.5 Gyr) | 5.33 |
| 6.3 | 3.36 STRAINED (theta 0.5, DESI redshifts only) | 3.72 | 3.57 STRAINED (theta 0.5, DESI redshifts only) | 3.94 |
| 10 | 2.60 ALLOWED (theta 0.5, DESI redshifts only) | 2.94 | 2.58 ALLOWED (theta 0.5, DESI redshifts only) | 2.93 |
| 16 | 2.09 ALLOWED (theta 0.5, back first) | 2.51 | 2.19 ALLOWED (theta 0.5, back first) | 2.59 |

All deciding scores come from the published draw. One stiffness everywhere, weakest data row, for comparison: 2.80 / 2.91 at 6.3, 2.30 / 2.33 at 10 (`opr8_one.out`). So the soft inside makes 6.3 worse, not better.

### How firm

Weakest scores per program, and with overlapping halos given no push or the full push without decay (`opr8_grade.out`):

| Cell | Published draw | Mean of twelve | Blind | Overlap: no push | Overlap: full push |
|---|---|---|---|---|---|
| Canonical 2, theta 0.5 / 0.8 / 0.95 | 5.57 / 5.42 / 5.39 | 5.86 / 5.65 / 5.60 | 5.82 / 5.73 / 5.59 | 4.65 / 4.52 / 4.52 | 5.31 / 5.19 / 5.14 |
| Canonical 3.5 | 4.73 / 4.63 / 4.65 | 4.88 / 4.87 / 4.86 | 5.21 / 5.10 / 5.09 | 4.07 / 3.81 / 3.85 | 4.56 / 4.55 / 4.46 |
| Canonical 6.3 | 3.36 / 3.68 / 3.77 | 3.69 / 3.87 / 3.89 | 3.82 / 3.81 / 3.84 | 2.81 / 2.81 / 2.79 | 3.23 / 3.30 / 3.31 |
| Canonical 10 | 2.60 / 2.67 / 2.70 | 2.87 / 2.94 / 2.94 | 2.96 / 2.96 / 2.98 | 2.29 / 2.11 / 2.07 | 2.36 / 2.40 / 2.42 |
| Alt 2 | 5.69 / 5.62 / 5.54 | 5.85 / 5.85 / 5.84 | 5.83 / 5.88 / 5.88 | 4.73 / 4.73 / 4.70 | 5.53 / 5.37 / 5.30 |
| Alt 3.5 | 4.87 / 4.80 / 4.79 | 4.99 / 4.98 / 4.98 | 5.15 / 5.22 / 5.26 | 4.16 / 3.98 / 3.99 | 4.79 / 4.91 / 4.85 |
| Alt 6.3 | 3.57 / 3.59 / 3.70 | 3.84 / 3.84 / 3.90 | 3.89 / 3.96 / 3.96 | 2.99 / 2.96 / 2.87 | 3.28 / 3.28 / 3.37 |
| Alt 10 | 2.58 / 2.78 / 2.68 | 2.90 / 3.03 / 3.00 | 2.96 / 3.00 / 3.00 | 2.36 / 2.22 / 2.17 | 2.43 / 2.51 / 2.51 |

- **Programs.** They differ by 0.1 to 0.5. At 2 and 6.3 all three give the same word. At 3.5 the blind program alone says RULED OUT. At 10, alt, the mean of twelve or the blind program reaches 3.0 at theta 0.8 and 0.95.
- **Overlap.** No push against full push moves a score by 0.1 to 0.9. It crosses the line of 5 at 2 and the line of 3 at 6.3, so both words are [FRAGILE]. The gap stays below 1, so by the frozen rule the cells are still evaluable. At 3.5 and 10 it crosses no line.
- **The main forecast is not between those two rows.** On the same data rows it lies above both, because where halos overlap the two-body push comes out larger than the whole pull of the halos. That overlap is the part I trust least.

## Companions

Errors by which the measured light falls short of the light that the speeds call for. The weakest row votes. It is "hosts with a companion" in every cell.

| mu_out | Canonical: deciding score, theta 0.5 / 0.8 / 0.95 | Main sample | Alt: deciding score | Main sample |
|---|---|---|---|---|
| 2 | 2.2 / 2.5 / 2.5 ALLOWED | 5.2 / 5.6 / 5.6 | 1.9 / 2.2 / 2.2 ALLOWED | 4.8 / 5.2 / 5.2 |
| 3.5 | 1.3 / 1.8 / 1.9 ALLOWED | 3.8 / 4.5 / 4.8 | 1.1 / 1.5 / 1.6 ALLOWED | 3.4 / 4.1 / 4.3 |
| 6.3 | 0.6 / 0.9 / 1.0 ALLOWED | 2.6 / 3.1 / 3.3 | 0.5 / 0.7 / 0.8 ALLOWED | 2.4 / 2.8 / 3.0 |
| 10 | 0.2 / 0.4 / 0.5 ALLOWED | 1.9 / 2.3 / 2.4 | 0.1 / 0.3 / 0.4 ALLOWED | 1.8 / 2.1 / 2.2 |

- On the main sample alone, 2 would be RULED OUT or nearly so, 3.5 STRAINED, 6.3 on the line, 10 ALLOWED. That does not vote.
- If a companion holds as much as it can instead of as much as its ordinary matter (reported, no vote): weakest 4.0 to 4.8 at 2, 2.3 to 3.6 at 3.5, at most 2.0 at 6.3, at most 1.1 at 10.
- The term gives a halo to every host mass used up to 10. At 16 it fails for 25 to 35 per cent of them (theta 0.5 and 0.8).

## Joint reading with CLF3's rotation curves (no word)

Pairs allow mu_out from 10. Read as a straight line between the points at 6.3 and 10, the line of 3 is crossed at about 8 to 9 per Mpc. CLF3, theta 0.8: its count (a) passes at 6.3 (0.7 / 0.7 per cent) and fails narrowly at 10 (5.2 / 5.9 against 5); its count (c) passes at both; its strictest count (b) fails everywhere. So what is left is a narrow strip near 8 to 10, and nothing if count (b) is taken.

## Weak points

1. **What pushes.** As in MGP1, all of a galaxy's halo inside the distance pushes, held or not. If only the held charge pushes, every cell scores 1.5 to 2.5: ALLOWED everywhere, even at 2. The verdict on pairs stands on this choice.
2. **The nearest ring (50 to 100 kpc) carries the result.** Its halos overlap in 73 per cent of the pairs at 2 to 3.5 per Mpc. For 42 per cent of them at 2 (32 at 3.5, 8 at 6.3, 3 at 10) no two-body solution exists and the next one is used. Without that ring 2 is only STRAINED (4.3 to 4.5) and 6.3 ALLOWED (2.6 to 2.7).
3. Unequal pairs use the geometric mean of the charges. The charge not held is added by simple addition.
4. The clock's equations are static. How halos form, the early universe and lensing are not tested.
5. The companions were done by one program only, and their test is blind.
6. The criteria were not blind: WGH1's and CLF4's scores were known (criteria, section 2).

**Not run:** the blind program's inputs were lost in a restart of the machine; its scores are from before it and were not repeated. No Lean. No second program for the companions. "Halos times alpha" is graded in the blind program at 2 only.

## What would decide it

A two-body solution in which overlapping halos share their charge; more lone pairs inside 100 kpc with weights from lensing; a companion sample large enough that a push turned round changes the word of its weakest row.

## Expected and found

Pairs: 2 ruled out (0.85), found. 3.5 ruled out (0.5), not found: strained. 6.3 allowed (0.55), not found: strained. 10 allowed (0.8), found. Companions allowed from 2 or 3.5 (0.75), found, but blind. Some cell not evaluable (0.4), none.

## Statements worth proving in Lean (not run)

1. rho d_i Xi = d_j(P_j d_i Xi - e delta_ij) for any energy e(|grad S|, S).
2. exp(x)/(1 + x) >= 1 for x >= 0, equal only at 0: a shell's amplitude is never below its charge.
3. g/(1 + m) <= a <= g for 0 <= push <= g and m >= 0.
4. (1 + x) exp(-x) tends to 0: no push from outside as mu_out grows, at fixed distance and bounded A.

## Comparison with the blind second program (OPR8B, 4387dad383)

OPR8B was written from the criteria alone. It had not seen this page. Compared here after both were committed. Mildest theta, errors, canonical / alt:

| mu_out per Mpc | 2 | 3.5 | 6.3 | 10 | 16 |
|---|---|---|---|---|---|
| **Pairs, this page** | 5.39 / 5.54 | 4.63 / 4.79 | 3.36 / 3.57 | 2.60 / 2.58 | 2.09 / 2.19 |
| **Pairs, OPR8B** | 4.85 / 4.93 | 4.20 / 4.29 | 3.20 / 3.24 | 2.23 / 2.32 | 2.07 / 2.06 |
| Word of both together (the milder) | STRAINED | STRAINED | STRAINED | ALLOWED | ALLOWED |
| Companions, this page | 2.2 / 1.9 | 1.3 / 1.1 | 0.6 / 0.5 | 0.2 / 0.1 | - |
| Companions, OPR8B | 4.4 / 4.1 | 3.3 / 3.1 | 1.9 / 1.7 | 1.0 / 0.9 | 0.3 / 0.2 |

- **Pairs.** Same words from 3.5 up. OPR8B is lower by 0.02 to 0.6 at every step. At 2 that carries it under the line of 5, so "RULED OUT up to 2" does not stand; this page had marked it [FRAGILE]. OPR8B cuts overlapping halos at half the distance; with the charge kept whole it reads 5.7 at 2, RULED OUT again. The overlap decides the word at 2, as weak point 2 says.
- **Companions.** The two differ by one reading. OPR8B takes the host's push over the whole pull of ordinary matter and halo, as CLF4 does; over the law's own pull it gets 2.0 to 2.7 at 2, this page's 2.2 to 2.5. The frozen text can be read both ways. OPR8B's sabotage changes every companion word, so its test is not blind, while this page's is.
- **Both find the same reason and the same strip:** a soft inside does not help, and with CLF3's rotation curves about 7 to 10 per Mpc is left.
- OPR8B did not grade weak point 1 (only the held charge pushes, then all is allowed). It is still open.

## Added 22:34 on 2026-12-22, after KTP1 and OPR10

- **"Errors" on this page is too strong a word for the pairs.** The pairs' score is the root of a chi-square of four numbers. A score of 3 is about 1.9 standard errors, 4.85 about 3.9, and 5 about 4.1. The frozen lines (3 strained, 5 ruled out) and every word stay as they are.
- **KTP1** (`../KTP1_known_truth_pairs/RESULT.md`) planted the slow fall of a clock with one stiffness in a whole simulated sky: FLOOR STANDS, 0 to 2 per Mpc stay ruled out on both footings, blind program the same. Narrow at 2; it hangs on the lensing weight (fresh sky alone: FLOOR GONE) and rests on pairs with a satellite. It did not plant this page's clock, which is soft inside and stiff outside, so it moves no word here.
- **Weak point 1 is answered** by OPR10 (`../OPR10_does_loose_charge_push/RESULT.md`): in form B's equation charge that is not held pushes too. The reading in which every cell is ALLOWED is not this equation's.

OPR8; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
