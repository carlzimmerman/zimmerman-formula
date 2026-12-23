# MFG2 result: 59 Perseus dwarfs do not decide between the law on stars alone, the same law with Perseus's outside pull, a movable halo and a stiff field. The halo is ahead of the law in two programs, but the way the radii were measured produces such a lead by itself

2026-12-22. Criteria: `FROZEN_CRITERIA.md` (e2c3a55354), committed alone. Departures: `DEPARTURES.md`. **Information only; adopts nothing; no gate word moves.** kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled.

> **Corrected after review, 2026-12-22.** A blind second hand (`second_hand/`, own orbits, own result fdfb04d8c2 before it opened this page) and a third check (`mfg2_squeeze_check.py`, line fixed before its run) find a fault in the program below: it takes the published radii at face value.
> The paper's fit reads wide cluster systems as too narrow: from 3e7 to 1e9 Msun its stacks of galaxies widen from 1.22 to 3.53 kpc, its single galaxies only from 1.34 to 1.84 at the median. That alone makes the halo look better than the law.
> **So these words are withdrawn: H PREFERRED over L on alt, E STRAINED, and the sentence that a true L would give this result in at most 0.5 / 2.5 per cent of samples.** The table keeps what the frozen rules gave and shows what stands.

Star clusters sink towards the middle of a galaxy, faster if the pull comes from something that can be stirred. The question: how far have they sunk in 59 small galaxies of the Perseus cluster, seen by Euclid (Saifollahi et al. 2025)?

## What the four pictures are

- **L**: a law on ordinary matter that acts at once. **It is not form B's action.** Lane FRB1 (`../FRB1_friction_in_form_b/`, checked by a blind second hand) finds that the action's extra pull cannot follow a moving cluster at once; it brakes like H instead, 1.7 to 4 times harder on elongated orbits.
- **H**: a movable halo of the same pull. **S**: a stiff field of the same pull, which makes no wake.
- **E**: L with the Perseus cluster's outside pull. That is AQUAL's version; form B's written rule has no outside pull.

## Words

| | canonical, by the frozen rules | alt, by the frozen rules | **what stands, both footings** |
|---|---|---|---|
| L | HOLDS (p 0.18) [FRAGILE] | HOLDS (p 0.12) [FRAGILE] | **HOLDS** |
| E | STRAINED (p 0.024) [FRAGILE] | STRAINED (p 0.020) [FRAGILE] | **HOLDS**; a true E looks this bad in 0.03 to 0.13 (third check) or 0.78 to 0.88 (second hand) of samples |
| H | HOLDS (p 0.88) | HOLDS (p 0.89) | **HOLDS** |
| S | HOLDS (p 0.73) | HOLDS (p 0.71) | **HOLDS** |
| L against H | CANNOT TELL (H ahead by 5.8) [FRAGILE] | H PREFERRED (6.4) [FRAGILE] | **CANNOT TELL**, H ahead in both programs |
| L against S | CANNOT TELL (S ahead by 3.4) [FRAGILE] | CANNOT TELL (4.1) [FRAGILE] | no joint word: the second hand has S PREFERRED (12.4 / 14.7), if its copy of the fit is right |
| E against H | H PREFERRED (11.2) [FRAGILE] | H PREFERRED (10.9) [FRAGILE] | not confirmed: H ahead in both programs; a true E falls this far behind in 0.00 to 0.04 of samples in the third check, much more often in the second hand's |
| E against S | S PREFERRED (8.8) [FRAGILE] | S PREFERRED (8.6) [FRAGILE] | S PREFERRED [FRAGILE] in both programs, but in this one the measurement alone does as much to a true E in 0.46 to 0.72 of the second hand's samples |

### How often the measurement alone puts the halo ahead of a true law by 6 or more

| | canonical | alt |
|---|---|---|
| radii at face value (this program) | at most 0.03 | at most 0.03 |
| third check, clusters start where L's best fit puts them, background 0.05 to 0.10 per kpc2 | 0.17 to 0.25 | 0.12 to 0.17 |
| third check, all start at 1.6 effective radii | 0.03 to 0.04 | 0.03 to 0.05 |
| second hand's copy of the fit | 0.48 to 0.61 | 0.50 to 0.68 |

The line, written before the third check ran, was 0.05. The two copies of the fit agree on the direction and differ on the size: 3 kpc is read as 1.9 in one and 1.5 in the other. Which is closer to the paper's own fit cannot be said from here; the positions of the single clusters would tell.

Numbers: difference in -2 ln L; the line is 6, with the same side in 95 per cent of redraws. L against E and H against S get no word: too little power.

## How to read it

- **The two footings do not disagree.** 5.8 and 6.4 lie on either side of a line at 6. With four times as many orbits in the forecasts they are 5.8 and 6.1, and no word changes (added after the opening).
- **It leans away from L, but the lean may be the measurement's.** See the second table above.
- **Five galaxies carry it, which says less than it seems.** They were picked because they weigh most, and in made-up samples a real lead of this size looks the same (`second_hand/REVIEW.md`). They add up to 6.1 of the 5.8 (canonical) and 6.6 of the 6.4 (alt); the other 54 add nothing. Without them L against H is 0.4 for L (canonical) and 0.2 for H (alt).
- **How sunk clusters are counted matters as much.** If clusters that reached the middle are counted one by one in H too, not as one source, H's lead over L shrinks to 0.5 (canonical) and 1.3 (alt). 56 of the 59 galaxies have a nucleus, which speaks for one source, but it is a choice.
- **What the data show.** The clusters spread over 0.75 of the galaxy's size in light galaxies (below 1e8 Msun) and 0.91 in the others. The pattern L expects on top of mass and size (slope 1) is found at 0.22 +- 0.35 and 0.25 +- 0.38; 0 means nothing sinks.

## What each preference hangs on

- **canonical:** L against H becomes H PREFERRED or LEANS with friction x 1.5, brighter turnover, sunk clusters kept apart in L and E, clusters that pull on each other, the tidal cut, halved settling, stellar masses x 2 and / 2, break at 6e7, a scatter of its own for the light galaxies. In all 18 rows H is ahead, by 2.7 to 11.6. E against H changes only without the five galaxies that weigh most (then 1.2).
- **alt:** L against H becomes CANNOT TELL with friction x 0.67, fainter turnover, a cut halo, stellar masses / 2, break at 2e8, only galaxies with 15 clusters or more, only clean flags, without the five heaviest. H is ahead in all 18 rows, by 3.1 to 12.4. E against H changes with friction x 0.67 (6.0, just under the line) and without the five.
- E falls hardest when clusters beyond the tidal radius are taken out (misses H by 75 and 67): with the weak pull of E they could not have been held where they are seen.

## The five galaxies (canonical): EDwC-0787, 0526, 0987, 0487, 0362; on alt 0911 takes the place of 0487

Nothing in the tables marks them: ordinary dwarf ellipticals, all with a nucleus (as nearly all here), none disturbed, all with the clean flag, size errors of 0.35 to 0.46 in ln (median of all 0.42). 0787 and 0526 are among the poorest, 13 +- 6 and 10 +- 5 clusters; a second count (Marleau et al. 2025) finds
none in 0787 (-1 +- 4). They do not tell one story: in 0787, 0526 and 0362 the clusters sit closer in than L's best fit says, in 0987 and 0487 farther out. L must start its clusters wide to feed the light galaxies and then has too much spread in the heavier ones.

## Could the stars, not the clusters, have moved?

If gas loss puffed up the stars of the light galaxies, their clusters look closer in than they are, measured in galaxy sizes. That imitates L. Taking it out would push **away from L**, not towards it.

## Information row: form B's own action (no word, added after the opening)

FRB1 reads the action as H's kind of wake with another strength. H with stronger friction, -2 ln L against L and against H (negative is better), canonical / alt:

| friction | against L | against H |
|---|---|---|
| 1.7 times H | -9.4 / -7.7 | -3.6 / -1.2 |
| 2.4 times H | -10.3 / -11.4 | -4.5 / -5.0 |
| 4 times H | -11.6 / -10.4 | -5.8 / -4.0 |

These galaxies would take a stronger wake of H's kind as well as H or slightly better. This is not evidence for form B: an ordinary halo with somewhat stronger friction does the same, and the measurement leans this row the same way as H's. The orbits were run at that friction, so no cluster falls off the grid.

## Power with the real errors

Told apart (true picture ahead by 6 or more), over three start rules and both footings: L over H 0.53 to 0.88; H over L 0.02 to 0.50; E over H 0.40 to 0.83; H over E 0.07 to 0.70; L over S 0.93 to 1.00; S over L 0.02 to 0.58; E over S 0.93 to 1.00; S over E 0.07 to 0.73. A wrong picture ahead by 6: at most 0.03.
These odds take the radii at face value. With the paper's fit imitated, the sample is weaker than this: a true L no longer leads reliably. For clusters that start at 3 kpc everywhere E against H stays under one half either way: LOW POWER there.

Selection check (105 galaxies with or without a radius, clusters inside 1.5 sizes over all): canonical L against H 4.0 for H, alt 3.4; it does not speak against any word. It does show that galaxies with a radius have more of their clusters inside (0.43 against 0.24).

## Weak points, heaviest first

0. **The published radii are squeezed together by the fit they come from**, and this program did not imitate that. Found by the second hand; see the top.
1. **No wake run exists for a Sersic index above 1.1: 39 of the 59 galaxies.** The settling near the middle is carried over from flatter ones. Halving its radius strengthens H's lead (9.8 and 11.4).
2. Every preference falls without five galaxies, and the errors are large (0.42 in ln at the median).
3. The start of the clusters is unknown and fitted: four numbers and a scatter. It absorbs most of what sinking does to the averages; only the pattern from galaxy to galaxy is left.
4. The radius had to be imitated from the paper's description, with sunk clusters as one source.
5. Only galaxies rich enough for a radius are in it, mostly nucleated, all in one cluster with strong tides. Distances from the cluster's middle are seen on the sky and multiplied by 1.2.
6. Variations with 64 orbits (stellar mass, halved settling, cut halo) are a little noisier than the main case and lean against L by it.
7. My program first applied one variation (sunk clusters kept apart) to all four worlds where the criteria name L and E. Put right after the opening; both rows are printed; no main word depends on it (D12).
8. MFG1's result was known here before the opening (D11). The second hand threw out its own main reading after seeing its answer, because that reading failed on made-up samples; it says so openly. The third check tests the measurement only: it lays the clusters out as an exponential with the forecast width.
9. The table has 78 radii, not 77, and the paper kept only radii with errors under 2 kpc. The criteria named neither; all 59 values used are right.

## Checks

Chip against compiled code, friction off, MFG1's grid repeated: `mfg2_orbits_check.out`. Where a small change of the start decides whether a cluster sinks, medians of 160 to 320 orbits differ by up to 1.7 times between the two grids; 3,000 orbits lie between them or on one of them, so it is chance. The 448-orbit check covers it. Clusters at no distance are kept: `mfg2_check_zero.out`. C against Python: `mfg2_fast.out`. Known answers: `mfg2_known_answers.out`, with the real errors `mfg2_known_answers_real_errors.out`; one sample of each world through the whole
chain: `mfg2_plants.out`. Planted error (forecasts of dense and thin galaxies exchanged): L, when true, then loses to H in 0.43 and to S in 0.60 of the samples of the first row instead of 0.00: `mfg2_planted_error.out`.

## Odds written beforehand

L against H and against S CANNOT TELL 0.60: happened on canonical, not on alt. H and S ahead 0.20: H on alt. E FAILS 0.10: no, STRAINED. NEEDS FAR STARTS for L 0.15: no. One word FRAGILE 0.85: happened.

![Spread of the clusters against stellar mass](mfg2_figure.png)

The four best fits lie almost on top of each other in the averages: that is why the sample does not decide.

## Run again

`mfg2_orbits.py` (chip, about two hours in all on a busy machine), `mfg2_radii.py`, `mfg2_radii.py merge`, `mfg2_words.py power|plant|words`, `mfg2_noise.py`, `mfg2_where.py`, `mfg2_action_row.py`, `mfg2_figure.py`. Data: `mfg2_data.json` (`mfg2_queries.sh DIR open`, asked once on 22 December at 21:31, then `mfg2_open.py`).
