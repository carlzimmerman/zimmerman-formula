# FCP1 result: a push that costs a fixed energy, tested on light, lone pairs, rotation curves and clusters

2026-12-22, on Carl's request. Rules frozen in 18b177f4de before any score; light in 44598a4e8a; pairs and words in e263359f6f. **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled.

## The words

| | canonical | alt |
|---|---|---|
| **Galaxies** (light and lone pairs) | **ONLY STRAINED**, 4.09 errors, [ROTATION CURVES AGAINST] by a hair | **ONLY STRAINED**, 4.18 errors |
| **Everything** (with clusters) | **SHUT**, 5.04, FRAGILE | **STRAINED**, 4.82, FRAGILE |
| Better than the best clock before (KWH1: 3.36 / 4.09)? | **NOT BETTER** | **NOT BETTER** |

BLQ1's one new piece does not remove the conflict. Dropping the fixed length and giving the push a fixed cost instead leaves light and lone pairs pulling in opposite directions, as strongly as before. Ordinary halos fit the same data. **Nothing here is evidence for form B.**

One thing could soften this. If the galaxies in a pair push no more than light allows them to hold, the two come within reach of each other (2.67 / 2.87). The equation as written does not say so; see below.

*(Added the same night: the word leans on some simulated pairs with doubtful speeds. With those pairs left out it would be OPEN, 2.60 / 2.59; with their speeds raised it stays ONLY STRAINED, 3.37 / 3.38. In neither is this push better than KWH1. See "The simulation's lost halos".)*

## Why it fails

The equation has one number, y0: the pull, in units of a0, at which the push lets go. It also sets the most a galaxy can hold, 1/y0 times its ordinary mass.

- **Light** round lone galaxies wants heavy halos, so a small y0. It is happy (below 2 errors) up to about 0.08 on canonical and 0.065 on alt.
- **Lone pairs** want no slowing by the push, so a large y0. They fall below 3 errors only from 0.13 on.
- No y0 brings both below 3 together.

| y0 | 0.01 | 0.03 | 0.05 | 0.08 | 0.10 | 0.13 | 0.185 |
|---|---|---|---|---|---|---|---|
| canonical: light | 0.0 | 0.6 | 1.2 | 1.9 | 2.3 | 3.1 | 4.5 |
| pairs | 6.1 | 5.7 | 5.0 | 4.0 | 3.6 | 2.7 | 2.0 |
| **together** | 6.1 | 5.7 | 5.2 | 4.5 | 4.3 | **4.1** | 4.9 |
| alt: light | 0.0 | 0.8 | 1.5 | 2.3 | 2.8 | 3.7 | 5.2 |
| pairs | 6.3 | 5.7 | 4.9 | 3.7 | 3.1 | 2.3 | 1.7 |
| **together** | 6.3 | 5.8 | 5.1 | 4.4 | **4.2** | 4.3 | 5.4 |

Each number is the kindest row, seven for light and four counts for pairs. Light is counted from the smaller of ordinary halos and this family's own best. The full tables are in `fcp1_joint.out`.

## The other counts

- **Rotation curves.** At the best y0 on canonical, 8 of 153 SPARC galaxies (5.2 per cent) are measured beyond the rim, where the law should have stopped. The line is 5 per cent, which is 7.65 galaxies, so one galaxy decides this word. On alt it is 5 of 153.
- **Clusters.** The push gives the law and no more. The 12 clusters hold 5.2 times their ordinary mass in cold dark energy, the law gives 3.0 / 3.3. That is 2.9 / 2.4 errors with a common error of 0.2.
- **Groups, no vote.** The law falls short by 0.20 to 0.36 dex on canonical and 0.16 to 0.32 on alt. The line is 0.05. Missed.
- **FILLED**, every galaxy holding the most it can, with no free share: 4.05 / 4.08, ONLY STRAINED, about as good as with a free share for each mass. So one number for all galaxies costs nothing extra here. It does not pass either.

**Do not compare "everything" with KWH1's 5.35 / 5.61.** This page counts clusters more mildly (DEPARTURES 3).

## What the galaxy word hangs on

None of the frozen rows turns the galaxy word. Zones 15 per cent smaller give 3.71 / 3.73, 15 per cent larger 4.48 / 4.54, joined zones held longer 4.32 / 4.38.

"Everything" is fragile: on canonical it turns to STRAINED with smaller zones (4.73) or a common cluster error of 0.3 (4.54); on alt it turns to SHUT with larger zones (5.14).

**The word does hang on how much of each galaxy in a pair is pushed.** Light is cut at 1/y0 times the ordinary mass. The pairs push the simulated halo, and more than half of those hold more than that inside their zone. The blind program found this gap in the frozen page. Four readings, none with a vote, all run after the main scores were seen:

| what is pushed in the pairs | canonical | alt | by the frozen lines |
|---|---|---|---|
| only charge inside a zone, which is what the equation says (DEPARTURES 6) | 3.91 | 3.85 | ONLY STRAINED |
| no more than 1/y0 times the ordinary mass (DEPARTURES 7) | 2.67 | 2.87 | OPEN, narrowly |
| only the halo that light gives each galaxy; the rest of the pair's weight falls freely | 2.23 | 2.37 | OPEN |
| the same, and the pair weighs nothing but those two halos | 7.06 | 7.16 | SHUT |

The two readings that come out OPEN are not wins. Both need a pair to hold a lot of loose charge that is not pushed. Inside a zone the equation pushes loose charge too, so that charge would have to sit outside the zones, and nobody has shown that it does. Light round lone galaxies is not asked to show it either. Without it, the last line, the pairs are too light and fail badly, whatever the push does. With clusters the capped reading gives 4.0 / 3.7, STRAINED.

**So the question comes down to how heavy lone pairs are and where that weight sits.** The closing page (CLR1) names the same thing, and lane WGH2 is measuring it on a new sky.

## The blind second program

Written from the frozen page alone, by a second solver that had not seen this one's programs or numbers. It was asked for the main rows only, so it is set beside my main rows (`fcp1_compare.out`), not beside the words above, which count the kindest row.

| main rows only | y0 | 0.03 | 0.05 | 0.065 | 0.08 | 0.10 | 0.13 |
|---|---|---|---|---|---|---|---|
| canonical, together | blind | 6.4 | 5.9 | 5.5 | 5.4 | 5.6 | 5.8 |
| | mine | 6.3 | 5.8 | 5.4 | 5.4 | 5.5 | 5.7 |
| alt, together | blind | 6.3 | 5.7 | 5.5 | 5.5 | 5.6 | 6.1 |
| | mine | 6.3 | 5.7 | 5.4 | 5.6 | 5.7 | 6.0 |

- Every pair score agrees to 0.2 and every light score to 0.2.
- **On the main rows alone both programs say SHUT on both footings.** The milder word, ONLY STRAINED, comes from the frozen rule that the kindest row counts. So the word above is the gentle reading, not the harsh one.
- The push between two bodies agrees to 0.01 up to 0.95 of the summed rims. The blind program follows the joined zone further than I could: it lets go at 1.08 for equal halos, mine at 1.05. In its own test the pair score at 0.08 moves by 0.02 with this.
- It also ran the capped reading, on its main row at 0.08: together 3.8 / 4.2, where the word would be ONLY STRAINED instead of SHUT. The same direction as mine.
- It points out that the push is plus the change of J with distance, so the state with the lower J is the one with the higher energy. HEQ3 has checked this with the action and finds the zone's edge healthy; its page is not out yet.

## Checks

- Uncapped halos give back CLF5's chi-squares at stiffness 0 in all 14 rows, to 0.05.
- A push that never ends gives 6.00 / 6.35 in the pairs (CLF5: 6.00 / 6.36). Zones shrunk to nothing give the run without a push.
- One frozen check was badly set and is replaced (DEPARTURES 1).
- Light of halos three times too heavy is RULED OUT at the best y0 of light on both footings, so the light count can fail.
- Lane HEQ3, another session, solves the same two bodies with a smooth step. In its first numbers the zones part at about 1.1 times the sum of the rims and the push is about 8 per cent stronger near the edge. That is not final, it lies inside the row "held longer", and it would make the pairs slightly worse.

## Beside lane OPR11 (another session, provisional)

OPR11 grades a near relative: a push that stays off until the pull of the cold charge passes the same limit, with no jump. Its own pair program gives scores within 0.3 of mine at all six y0 it shares with this page, and with this page's light it gets 4.08 / 4.31, ONLY STRAINED. Only when its halo may go on past the rim, which this push does not allow, does it find room for light and pairs together, in a count made after the first was known (6f94108769). That is OPR11's to settle.

## The simulation's lost halos (added after the word; no vote)

All pair scores divide by one simulated sky. In about a third of its closest pairs one galaxy has lost its halo in the simulation, and its speed comes from a recipe. Lane OPR12 (another session) made two other skies: those galaxies as fast as their neighbours, or their pairs left out. This page's pairs were scored again in both, by rules committed first (`ADDENDUM_LOST_HALOS.md`, ebc66f8358; its header says 23:35, the commit is of 23:28).

| light and pairs together, least over y0 | sky as it is | speeds raised | pairs left out |
|---|---|---|---|
| this push, canonical | 4.09 ONLY STRAINED | 3.37 ONLY STRAINED | 2.60 OPEN |
| this push, alt | 4.18 ONLY STRAINED | 3.38 ONLY STRAINED | 2.59 OPEN |
| only charge inside a zone pushed | 3.91 / 3.85 | 3.28 / 3.27 | 2.37 / 2.40 |
| KWH1, for comparison (OPR12) | 3.36 / 4.09 | 2.27 / 3.02 | 0.49 / 2.08 |
| this push with clusters | 5.04 / 4.82 | 4.47 / 4.15 | 3.92 / 3.54 |

- The galaxy word **LEANS** on the lost halos: it turns in one of the two skies, on both footings. With WGH2's new joined weight of lone pairs every word is the same (4.19 / 4.30, 3.52 / 3.54, 2.69 / 2.69).
- **NOT BETTER stands** in every sky. KWH1 gains more from the change than this push does.
- With clusters, canonical goes from SHUT to STRAINED in both skies. Nothing reaches below 3.
- Which sky is nearer the truth is not known. Leaving the pairs out is too kind, since the real sky holds such galaxies.

**Added 2026-12-23.** OPR12 is final (9d27692ae6): its blind program gives the same words in all three skies, and the numbers above do not change.
- **Which sky is right is still open.** OPR12's blind program puts the truth nearer the sky as it is. Lane LHL1 (another session, 20eb21628d) finds in a gas simulation that such galaxies move fast, but its own word is CANNOT TELL and it is under review.
- **Noise.** LHL1 and its blind program find that the random viewing directions alone move a pair score by 0.1 to 0.3. So words within about 0.3 of a line should not be told apart. Here that touches "everything" in the sky as it is (5.04 SHUT and 4.82 STRAINED: read both as on the line) and the capped reading on alt (2.87). It does not touch the galaxy word (4.09 / 4.18), nor the words in the other two skies (3.37 / 3.38 and 2.60 / 2.59).

## Limits


- Only the static equation is used. Its action, its health and what switches the push on belong to HEQ3. HEQ3 reports that in the early universe, above redshift 83 / 101, the equation has no answer at all.
- That the push is on wherever that is the lower state is a rule taken from BLQ1; the action does not give it.
- The two bodies are points in weak pull. Satellites, overlapping centres and how a halo forms are not covered.
- The data had been seen in many earlier lanes. Only the capped light and the pair speeds under this push are new.

## Against what I expected

| | expected | came out |
|---|---|---|
| galaxies | ONLY STRAINED 0.5, OPEN 0.35, SHUT 0.15 | ONLY STRAINED on both |
| everything | SHUT 0.9 | SHUT on canonical, STRAINED on alt |
| FILLED | SHUT 0.6 | ONLY STRAINED on both: I was wrong |
| rotation curves against | 0.1 | yes on canonical, by one galaxy |

## Files

`fcp1_two.py` (two bodies), `fcp1_light.py`, `fcp1_pairs.py` (known, run, rows, strict, capped), `fcp1_rest.py` (clusters, groups), `fcp1_joint.py` (the words), `fcp1_own.py` (no vote), `fcp1_facts.py`, `fcp1_compare.py`, `fcp1_orphans.py` (the lost halos, no vote), `DEPARTURES.md`; the blind program is in `../FCP1B_blind_fixed_cost/`.

Termination line: FCP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

**Note, 2026-12-23 ([OLR1](../../closure_2026_12_23/OLR1_outer_light_again/RESULT.md)).** The rule for lone galaxies hid some light beyond 300 kpc. With that repaired: 4.27 / 4.34 for galaxies (4.09 / 4.18 here), 5.19 / 4.96 with clusters (5.04 / 4.82). No word changes.
