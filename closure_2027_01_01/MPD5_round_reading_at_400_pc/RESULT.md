# MPD5 result: on the potential at 400 pc, the round reading and the predicted halo are both CANNOT TELL by the frozen line, and never too heavy; the two light baryon rows fail for every model

2027-01-01. [Frozen page](FROZEN_CRITERIA.md) d4c92dcbf3, committed alone before any program or new model number of the
lane; sha256 `ca904b4d78e7b32a0e99a53fd5737459c936bd1826130a5b0fe4cc24e12ca67d`. [Departures](DEPARTURES.md) D1 (note) and
D2 (POST_HOC, cannot turn a word). **INFORMATION ONLY:** the measurement is public and seen (MPD1, MPD2), and the C-own
numbers were printed by MPD1 before this page. The solves on the 20 rescaled counts are new. This lane moves no gate word
and adopts nothing. kappa = 1/2, 5.41 and L* are FITTED. Footings are canonical / alt, never pooled. Cold dark energy,
never a particle.

## The words

| | canonical | alt |
|---|---|---|
| **RM-v, form B's round reading (page section 3)** | **ROUND READING CANNOT TELL** | **ROUND READING CANNOT TELL** |
| RM-v: allowed / in tension (two-sided) / too heavy (one-sided, MPD2's line), of 25 | 6 / 17 / **0** | 5 / 16 / **0** |
| RM-v on McMillan's own count | 333.7: +5.3 / **+1.9** (allowed) | 336.6: +5.8 / +2.1 (not allowed, not in tension) |
| **Predicted LCDM halo (footing-free)** | **HALO CANNOT TELL** (each of the four M200) | same |
| halo: allowed / in tension / too heavy, of 100 | 24 / 64 / **0** | same |
| ODF1's flattened shape (MPD2, quoted) | EXCLUDED: 25 / 25 too heavy | 25 / 25 too heavy |
| Known answers K1 to K5, convergence K6 | all PASS | all PASS |
| Sabotages S1, S2, S3 | all bite | all bite |

n is (model - measured) / sigma against W-A (301.8 +- 6.0) / W-B (312.9 +- 11.2), Widmark et al. 2021.

**In plain words.** The measured potential at 400 pc leaves room for only a small extra pull above the stars and gas.
The round reading adds 16 to 29 km^2/s^2 over the baryons of each count (re-derived from that count's own baryons by the
law). The predicted halo adds 23 to 33. ODF1's flattened shape adds 134 to 268 (MPD2). So on no count is the round
reading, or the halo, too heavy by MPD2's line. ODF1's shape is too heavy on every count.

The word is still CANNOT TELL, not PASSES, for two reasons fixed in the page:
- Two of the five baryon rows (low and middle1) are too light for every model on every count. Baryons alone, the round
  reading and all four halos fall 3.6 sigma or more below both measurements there. That is a failure of those star-and-gas
  rows, not of the round part (D2, POST_HOC).
- On McMillan's own count the round reading is just allowed on canonical (+1.9 sigma against W-B). On alt it is just not
  allowed (+2.1). The halo is not allowed there on any M200 (+2.3 to +2.5 against W-B, +6.1 to +6.6 against W-A).

So the round reading does at least as well as the like-for-like rival on this test, on every count. Both sit close to the
measurement on McMillan's and the heavier rows, and both are too light on the light rows.

## 1. Most and least generous cases (COMPUTED, grid f = 1; Phi400 in km^2/s^2)

| model | most generous (smallest abs n vs W-A) | least generous |
|---|---|---|
| RM-v canonical | McMillan, HF glob: 297.6, n -0.7 / -1.4 | low, McKee glob: 224.8, n -12.8 / -7.9 |
| RM-v alt | McMillan, HF glob: 300.3, n -0.2 / -1.1 | low, McKee glob: 226.5, n -12.5 / -7.7 |
| halo (any M200) | McMillan, HF glob, H_M085: 303.5, n +0.3 / -0.8 | low, McKee glob: about 230, n -12.0 / -7.4 |
| baryons alone | high, own: 302.1, n +0.1 / -1.0 | low, McKee glob: 209.3, n -15.4 / -9.2 |
| ODF1 (MPD2) | high, McKee glob: 376.1 / 397.7, n +12.4 / +5.6 (can), +16.0 / +7.6 (alt) | middle2 own: 484 / 512 |

RM-v allowed counts: canonical McMillan own, McMillan HF glob and loc, middle2 own, high own, high HF loc; alt the same
without McMillan own. The four halos are allowed on McMillan McKee loc, HF glob, HF loc, middle2 own, high own and
high HF loc, each of the four M200 on all six. Full lists in [`mpd5.out`](mpd5.out).

**Counts on which RM-v (both footings) and baryons alone are both allowed:** middle2 own and high own. On McMillan's own
count baryons alone (308.0) and RM-v canonical are allowed, RM-v alt is not (the measurement is as close to baryons alone
as a round part of 26 to 29 allows). On every rescaled count lighter than the row, baryons alone are not allowed and the
round part helps.

**Way A (additive, information):** the round share on Widmark's own baryon count (265.0 +- 16.0) gives 281 to 294, all
allowed (n -0.5 to -1.6). The halo shares give 286 to 298, all allowed.

## 2. How the models were built (page section 2)

- RM-v on each count: ODF1's own RM-v class, M_c(<r) = r v_law^2 / G - M_b(<r), with the count's own Newtonian pull and
  enclosed baryons; field = the count's Newton field + the round pull. M_c(<R0) is 36 to 45e9 Msun on McMillan's counts
  and the round density at R0 0.005 to 0.012 Msun/pc^3.
- Halo: the row's own contracted LFL1 halo held fixed (contraction not redone for a rescaled count), baryons the count's.

## 3. Checks (COMPUTED, `mpd5.py`)

| check | result |
|---|---|
| K1 RM-v McMillan own vs MPD1 333.7 / 336.6 (1 %) | 333.7 / 336.6: PASS |
| K2 halo on each row's own count vs MPD1's 20 values (1 %) | all within -0.11 to -0.13 %: PASS |
| K3 Newton McMillan vs MPD2's 308.0 (0.5 %) | 308.0: PASS |
| K4 RM-v here vs MPD1's DPS1 table, four census rows, own count (2 %) | -0.11 to -0.17 %: PASS |
| K5 rescaled models hit the census (MPD2's K2) | all 20: PASS |
| K6 f = 2 on McMillan own and on the most generous case | 0.11 % each footing: PASS |
| S1 a0 doubled in the round law | K1 gives 346.1 / 350.4: bites |
| S2 halo pull left out | K2 gives baryons alone (308.0 ...): bites |
| S3 rescaling not applied | K5 FAILS: bites |

Check by hand (SI): a round part of 26 km^2/s^2 over 0.4 kpc is a mean extra vertical pull of 26 / (0.4 x 3.086e19 m)
x 1e6 = 2.1e-12 m/s^2; ODF1's 152 is 1.2e-11 m/s^2. The measurement's 1 sigma (6.0) is 4.9e-13 m/s^2.

## 4. What it means for option B (information; no word moves)

- Option B keeps the round reading. On the one published measurement that excludes ODF1's flattened shape on every
  count, the round reading is never too heavy, does at least as well as the predicted halo on every count, and is allowed
  on McMillan's own count on canonical and within 0.1 sigma of allowed on alt. It does not get the page's PASSES word,
  because the light baryon rows fail for every model and because alt misses on McMillan's own count by a hair.
- The round reading is a reading, not a solution of the action: the action on record makes the flattened shape (ODF1).
  This lane says only that the round reading is not excluded by the measurement that excludes the flattened shape.
- How G16-P should treat this is Carl's decision; the lane adopts nothing.

## 5. Tags and limits

- COMPUTED (`mpd5.py`, importing mpd1.py and mpd2.py unchanged; sha256 in `SHA256SUMS`): every model number, score, word.
  Quoted: W-A, W-B, C-W (Widmark+2021 sec. 6, eqs. 29-31 and the paragraph after Fig. 6). FITTED: kappa, 5.41, L*.
- The halo is held fixed on rescaled counts; a halo re-contracted on lighter baryons would be slightly lighter near the
  Sun, which would move it away from the measurement on the light counts. Not run.
- One vertical profile per rescaling (MPD2's). No Lean file: no theorem is claimed. One full run (40 s). Nothing deposited.

## Files

[`FROZEN_CRITERIA.md`](FROZEN_CRITERIA.md), [`DEPARTURES.md`](DEPARTURES.md), [`mpd5.py`](mpd5.py), [`mpd5.out`](mpd5.out),
[`mpd5_results.json`](mpd5_results.json), `mpd5_checks_SABOTAGE_{none,S1,S2,S3}.out`, `SHA256SUMS`.
