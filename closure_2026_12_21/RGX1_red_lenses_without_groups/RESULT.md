# RGX1 RESULT: the extra lensing of red galaxies does not come from a few heavy groups; it climbs steadily with crowding

**Note added 2026-12-22, after FSK1 (`closure_2026_12_22/FSK1_crowding_on_fresh_sky/`): the climb with crowding below does not repeat at its old size on fresh sky.** It was found post hoc here. On 182 square degrees this lane did not have, the climb in A per quarter is +0.20 +- 0.12 (canonical; the same program gives +0.50 +- 0.10 on the old sky), and a blind second program finds -0.02 +- 0.13: word NO CLIMB on both footings, FRAGILE. A smaller climb is not ruled out. The most crowded quarter needs 3.89 [1.81, 6.78] star masses there, so 7.94 should not be quoted as the need of crowded red galaxies. The gap between red and blue does repeat. This lane's frozen word (NOT SETTLED) is unchanged.

2026-12-22. Criteria 2c57798e7b (alone, first), flags and controls 3bc743db76 (before any subset's lensing was read), departures D1 to D3 in `DEPARTURES.md`. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

| | canonical | alt |
|---|---|---|
| **Frozen word** (red against blue at the same star mass, log M* 10.9 to 11.3) | **NOT SETTLED** (for groups we can see) [FRAGILE], leaning to TYPICAL RED NEED IT, contrast -0.37 +- 0.20 (1.8 sigma) | **NOT SETTLED** (for groups we can see) [FRAGILE], same lean, -0.34 +- 0.19 (1.8 sigma) |
| Red, all: signal over the law on stars alone (A); star masses needed (N) | 2.21 +- 0.10; 4.17 [3.23, 5.39] | 2.03 +- 0.09; 3.63 [2.81, 4.69] |
| Red, groups removed | 2.04 +- 0.11; 3.63 [2.75, 4.80] | 1.87 +- 0.10; 3.16 [2.34, 4.18] |
| Blue, all / groups removed (A) | 0.94 +- 0.17 / 0.85 +- 0.16 | 0.86 +- 0.16 / 0.77 +- 0.15 |
| Share of the red-blue gap that leaves with the groups found (a lower limit, see the blind repeat) | 0.07 +- 0.05 | 0.07 +- 0.05 |

A = 1 means the law fits on the stars alone. The most that stars, hot gas and companions' stars supply is N about 2.8 (HGR1), A 1.74 on the canonical footing.

## What the numbers say
- **A few heavy groups are not the cause.** The crowding marker finds 80 per cent of X-ray groups; removing what it flags takes away 0.00 +- 0.02 of the gap, removing everything near a listed X-ray or pressure group 0.01. If the correction for missed groups is the
  X-ray one (0.80), the contrast is 4.7 sigma on the side of "not the groups" (7.1 with the crowding marker alone; computed after the fact).
- **Why the frozen word is still NOT SETTLED.** The rule takes the worse of two completeness figures. Small GAMA groups (five members or more) are caught by crowding only 31 per cent of the time, and dividing by 0.31 widens the error. The word was not changed after the fact.
- **Known answers and twins:** all hold; both twins bite at the promised size (an excess put only in flagged red lenses reads GROUPS CARRY IT, the same excess in all red lenses reads TYPICAL RED NEED IT).
- **Stress rows:** no row says GROUPS CARRY IT. Colour cut 2.0 (canonical), matching in redshift as well, and c = 1 say TYPICAL RED NEED IT; the rest stay NOT SETTLED. Star masses +0.15 dex bring the cleaned red lenses to N 2.2 / 1.9, inside the supply.

## The climb with crowding (post hoc: seen in the reported rows, then tested; `rgx1_posthoc.out`)
Red lenses in four equal parts by the number of neighbours within 500 kpc, background taken off, the same redshift mix in each part:

| quarter | red A, canonical | red N, canonical | red N, alt | blue A, canonical | companions' stars within 250 kpc, red (lens = 1) |
|---|---|---|---|---|---|
| loneliest | 1.64 +- 0.21 | 2.40 [1.23, 3.99] | 2.04 [1.07, 3.48] | 1.09 +- 0.30 | -0.11 (none) |
| second | 1.86 +- 0.17 | 3.31 [2.13, 4.80] | 2.82 [1.81, 4.18] | 0.68 +- 0.39 | 0.12 |
| third | 2.24 +- 0.16 | 4.27 [3.01, 5.91] | 3.72 [2.56, 5.15] | 0.75 +- 0.23 | 0.38 |
| most crowded | 3.20 +- 0.21 | 7.94 [5.61, 10.50] | 6.92 [4.88, 9.36] | 1.41 +- 0.58 | 0.89 |

- The red climb is 6.0 sigma, and 4.5 sigma using only the lenses whose measured redshift agrees with the photometric one. Redshift errors are alike in the four parts (1.6 to 3.3 per cent wrong by more than 0.05). DESI's star masses would raise the crowded quarter by
  0.06 dex more than the loneliest: far too little to make the climb. Shuffled crowding gives no climb (+0.005, spread 0.08).
- **The blue climb is not measured** (+0.10 +- 0.20 per quarter), so "only red galaxies climb" is not shown: red minus blue is 1.8 sigma.
- **The lonelier half of the red galaxies fits the law on what it can hold:** N 2.75 [1.81, 3.99] canonical, 2.40 [1.54, 3.48] alt, against at most 2.8. Fits is not proof: it still lenses more than the lonelier blue half by 0.85 +- 0.28, and its gas has not been measured by itself.
- **The most crowded quarter does not.** If all of the mean X-ray light of red galaxies came from it, its gas would be at most 1.8 star masses (2.5 with HGR1's 40 per cent); with its own stars and its companions' that makes at most 3.7 to 4.4, against 5.6 to 10.5 needed
  (alt 4.9 to 9.4). This is an estimate built on HGR1, not a measurement of these lenses' gas.
- **Where that puts the step.** On that supply the crowded quarter's law speed is about 280 / 290 km/s, on its stars alone about 200 / 210. FLP1 found galaxies on the law up to about 240 to 260 km/s and groups off it from 405 / 425 km/s. The crowded red galaxies, probably
  the centres of small groups, look like the first systems on the far side.

## What is not new
Heavier surroundings at fixed star mass and heavier surroundings of red galaxies are well known in lensing. CFG446 found no difference between red lenses with few and many companions in the inner bins, for lighter galaxies (log M* below 11) and against a common blue reference; its outer
bins did climb. This lane differs in mass range, marker and supply line. It does not overturn CFG446.

## Limits
- Crowding is a noisy count: the loneliest quarter holds chance underdensities as well as truly lone galaxies. That blurs the climb, it does not make it.
- eRASS1's public half covers only part of KiDS-S; the X-ray lists are shallow beyond z about 0.2.
- Lensing sees all matter along the ring, companions' own halos included. No model of them is used here; "N" is one central mass.
- A galaxy counted as the brightest within 1 Mpc can still be a satellite if its neighbour's photometric redshift is wrong (2 to 3 per cent of cases).
- The climb, the halves and the gas limit were looked at after the unsealing. They need their own frozen test before they count.

## Blind repeat
A separate agent rebuilt everything from the raw catalogues with its own code (`blind/`; paths replaced by REPO and SCRATCH). It was told the question and the rules, not the results. It was not perfectly blind: the record's index had shown it GAP1's headline and this lane's commit
message (shares flagged, completeness), none of the lensing of a subset.

| canonical | this lane | blind repeat |
|---|---|---|
| red A, all -> groups removed | 2.21 +- 0.10 -> 2.04 +- 0.11 | 2.26 +- 0.09 -> 2.10 +- 0.11 |
| blue A, all -> groups removed | 0.94 +- 0.17 -> 0.85 +- 0.16 | 1.17 +- 0.13 -> 1.11 +- 0.14 |
| share of the gap that leaves | 0.07 +- 0.05 | 0.09 +- 0.06 |
| red N by crowding quarter | 2.4, 3.3, 4.3, 7.9 | 2.3 [1.4, 3.3], 3.0 [2.2, 3.9], 5.0 [4.0, 6.0], 8.5 [7.3, 9.8] |
| climb per quarter: red; blue; red minus blue | 0.51 +- 0.08; 0.10 +- 0.20; 0.40 +- 0.22 | 0.60 +- 0.07; 0.11 +- 0.15; 0.49 +- 0.16 |

From its printed numbers the frozen contrast is about -0.21 with an error near 0.2: NOT SETTLED as well. So the word and the climb both REPEAT. The post hoc climb is repeated on the same sky and the same galaxies: that tests the code, not the luck of the sample.

**What it adds against this lane's design**
- **The removed share is a lower limit.** Only about 45 per cent of the red lenses have a measured redshift, so marker M2 cannot see the rest. Among lenses that have one, 21 per cent of the red are flagged and the gap falls by 0.23 +- 0.12 of 1.26, about 18 per cent. Removing every lens with 3 or
  more counted neighbours (instead of about 7) takes 0.22 +- 0.06 of 1.09, about 20 per cent, and still leaves a gap of 0.87 +- 0.18.
- Red lenses lie nearer than blue ones (mean redshift 0.33 against 0.38). Matched in redshift too, the removed share is not significant (0.04 +- 0.05 in A).
- North and south give a different blue level (0.82 +- 0.18 and 1.46 +- 0.19); the gap is there in both (1.41 +- 0.25 and 0.85 +- 0.26).
- Cross shear of the cleaned red lenses is p 0.027 there and 0.040 here, from one ring (100 to 160 kpc). Not explained; the absolute red level is less secure than the gap and the climb.
- The absolute red level rises from 2.26 to 2.52 when sources must lie further behind the lens.
- Random points put through the same crowding split give at most 0.12 +- 0.06 in A in the top quarter: the count itself does not make the climb.
- A rise with crowding is expected in any theory in which richer places hold more matter. It says where the extra pull is, not what it is.

## Files
`rgx1_lenses.py`, `rgx1_flags.py`, `rgx1_grade.py` (with `controls`), `rgx1_posthoc.py` and their `.out` files; `rgx1.json`, `rgx1_checks.json`; `blind/`. Data outside git: `_external_data/rgx1/`.
