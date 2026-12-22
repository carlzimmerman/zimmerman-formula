# SWP1 RESULT: 295 papers since the Gaia DR4 release; one new vote on the Milky Way gate, and it goes against the alt footing

Canonical a0 = 9.36e-11 m/s^2, alt 1.131e-10, never pooled. kappa = 1/2, 5.41 and L* FITTED. Criteria committed first (3bd7de03a4); not blind, and the expected words were written there. Information: the card moves only by Carl's decision, which put FAILS on alt on 22 December ([decision](../MGR1_milky_way_gate_rescore/CARLS_DECISION_2026-12-22_G12_ALT_FAILS.md)).

| test | canonical | alt |
|---|---|---|
| **T2: gate G12 under the rule of 425ad577a1, with the new paper** | **NOT DECIDED** | **FAILS** |
| T1: extra mass in the asteroid belt, form B | PASSES, nothing at risk | PASSES, nothing at risk |
| T1: the bare law with no screening | FAILS, 46 to 64 times over | FAILS, 56 to 77 times over |

## T2: the Milky Way's mass inside 50 kpc

Brooks and co-authors (arXiv:2612.27403) weigh the Milky Way with halo stars at 30 to 160 kpc and Gaia DR4 motions: 3.34, 3.27 and 3.28e11 solar masses inside 50 kpc for three ways of cutting out the Sagittarius stream. That is 169.5 +- 3.0, 167.7 +- 2.9
and 168.0 +- 3.3 km/s.

| at 50 kpc | sealed band | the three values lie below it by |
|---|---|---|
| form B canonical | 176.1 to 184.5 km/s | 2.2, 2.9, 2.5 sigma: no vote against |
| form B alt | 183.8 to 192.4 km/s | 4.7, 5.5, 4.8 sigma: against |
| halo fitted to older data | 171.0 to 176.9 km/s | 0.5, 1.1, 0.9 sigma |
| halo predicted in advance | 169.7 to 192.6 km/s | 0.1, 0.7, 0.5 sigma |

All four checks set beforehand hold: the numbers agree between the web text and the PDF; the mass is the total (it returns 237 to 238 km/s at the Sun, where the paper states about 235; read as dark mass alone it would give 290); the vote is the same with the upper
errors and with the spherical speeds; planted values read as they should. The scan of 20 December (DR4LIT7) had set this paper aside for having no speed at a sealed radius. That was wrong: the seal defines the 50 kpc row as the spherical speed, which is the mass.

## Why the vote is weaker than its sigmas (found after the vote was seen; it changes no word)

**The paper's formula for how halo stars thin out is shallower than the counts it cites.** It fixes the outer slope at 4.55 with no error, but its formula reaches that slope only far out. At 35 to 50 kpc it gives 3.3 to 4.0. The source of the 4.55 (arXiv:2404.09825)
is a broken line with 4.55 +- 0.11 everywhere beyond 19 kpc. For the same star speeds, stars that thin out faster mean a heavier galaxy.

- With the counts it cites, the paper's own method gives 176 to 181 km/s, and 184 to 197 without assuming a halo shape. The alt vote needs 174.7 or less, so it goes.
  (Checked again on 22 December, addendum A below: 175 to 189 km/s, so it probably goes, and that is not certain.)
- Twelve published counts were found, in one arXiv search and in the papers cited, and all were used (slopes 2.9 to 6). The alt vote stays in 14 of 36 cases by the paper's method and in 8 of 36 without a halo shape. Three Subaru counts of blue stars (2.9 to 3.9) leave it standing
  almost everywhere.
- The speed scatters by 15 km/s over the twelve counts, by 6 with the two lowest and two highest left out. The printed error is 3, and an extra 3.7 is enough to take the vote away.
- Our own test of the DESI stars, one of the paper's three samples (RAW1, 12 November), counted them at slopes of 4.7 to 5.3 and found form B's star speeds right within one sigma at 40 to 80 kpc on both footings. Its word was still FAILS HOT, fragile: at 30 to 40 kpc the
  stars move faster than form B allows, and faster than DESI's own halo model too. That is the opposite direction to this vote.
- The team's March paper (arXiv:2603.08788) gave 3.63 +- 0.16 in its first version and 3.36 +- 0.15 in its second, a larger change than the 4.3 per cent in mass that would remove the vote. The December paper drops every point 2 sigma or more from its
  simulations, 24 to 35 of 128, and itself says its errors may be overconfident because its halo has only two parameters.

**Other measurements disagree with it.** DESI (arXiv:2611.05518, stars with older motions) finds 4.51e11 inside 50 kpc, 197 +- 6 km/s, 4.2 sigma higher; alt is 0.8 sigma from that, canonical 2.2. Forty-eight satellites with DR4 motions (arXiv:2612.23194) give a total
mass 2.3 times larger, 4.3 sigma apart.

**Canonical is not safe either.** If the paper is right, its model continued to 60 kpc gives 161 to 163 km/s, 3.8 to 4.5 sigma below canonical and 6.5 to 7.1 below alt. It prints no number there, so this casts no vote.

Nobody's recalculation can overrule a published number under the rule, ours included, so the word stands as FAILS on alt until a published DR4 measurement says otherwise. What would settle it: the same analysis with the counts as measured, or another DR4 mass inside
30 to 60 kpc. Form B's own check is the star speeds farther out: with counts falling as r^-3.9 to r^-5.4 at every radius they should be 2 to 39 per cent faster than the paper's best model at 80 kpc and 16 to 57 per cent faster at 120 kpc. Only stars that thin
out still faster there could hide that; Gaia DR4's RR Lyrae do (10.2 +- 0.4 from 100 to 140 kpc, no completeness correction stated).

## Addendum A (22 December 2026): the note checked again. It holds, but its size is less certain

[Criteria](FROZEN_CRITERIA_ADDENDUM_A.md) frozen first (4a6896dbbd); code and numbers in [addendum_a](addendum_a/). Words: **PRINTED FORMULA** and **VOTE GOES**, the second on one of its two parts; the other is NOT EVALUABLE. No gate word moves.

- **A blind check finds the same direction and a larger size** ([report](addendum_a/blind/REPORT.md)). For the same star speeds, the counts the paper cites need 13 to 25 per cent more mass: 180 to 189 km/s, against our 176 to 181.
- **The objection it raised falls.** The paper's printed predictions follow from the shallow formula it prints (mismatch 3.0 per cent), not from the counts it cites (5.5 per cent; with the mass free 1.8 against 5.1). The gap the blind check saw belongs to orbits of anisotropy 0.6;
  the printed predictions imply 0.4.
- **With the Magellanic Cloud included, the cited counts turn the published 169.5 km/s into 175 to 189.** The vote on alt needs 174.7 or less, so it goes in all four cases, but in the lowest one by less than the error of the calculation.

What speaks against the note:

- Our copy of the paper's method gives back its mass only to 2 to 8 per cent when fitted to its printed predictions (3.28 to 3.07e11 against 3.34e11). That part failed its control of 5 per cent, so only the change from one count law to the other is used.
- As long as the halo has the paper's shape, the measured radial speeds fit the printed formula better than the cited counts: chi2 64 to 76 against 88 to 101 for 29 numbers.

What speaks against the paper's small error, in either direction: no model follows its sideways speeds (chi2 492 for 22 numbers in the best fit), and they do not agree with each other. At 44 kpc one survey gives 108 +- 2 km/s, at 36 kpc another gives 60 +- 2. In the first survey the number is
108, 76 or 63 depending on how the Sagittarius stream is cut out.

**In short: with the counts the paper cites, the vote on alt would probably go. That is not certain, and it does not move the word.**

Departure: three sets of 40,000 stars per point instead of one. With one set a planted halo came back 3.3 per cent off, against a line of 3; with three sets 1.1. The two words are the same either way (`swp1a_fit_one.out`).

## T1: the asteroid belt

Asteroid orbits from Gaia DR4 (arXiv:2612.31722) allow at most 6.8e21 kg of extra mass between 1.5 and 3.5 au, a pull of 9e-13 m/s^2 at 2.4 au. The bare law would add about a0 and is 46 to 77 times over the limits, so the law needs its screening here too. Form B's screened pull is 3e-16
m/s^2, 1e-15 at the worst on record: at most 1.5 parts in a thousand of the limit. The planets already set a line 640 times tighter.

## T3: the list

[TABLE.md](TABLE.md) has one line per paper: 249 that name Gaia or DR4 and 46 more found by topic, 2 to 19 December. **101 had never been in this record, 83 of them among the 249.** Tested here 2, tested before 12, could test later 11, inputs 36, other theories 17,
no test 217. Apart from the three already scored, no other paper gives a speed or mass of the Milky Way at a sealed
radius.

- Nearest next tests: the outer stars of the globular cluster NGC 6397 (arXiv:2612.27219) in form B's screened field; distances of 17 binary pulsars (2612.31509); globular clusters that should have sunk into their dwarf galaxies (2612.13539), which needs dynamical
  friction worked out in form B.
- One loophole closes: oval gas orbits do not explain the slowly turning gas-rich diffuse galaxies (2612.18429), on which form B already fails.
- Andromeda's sideways speed has two DR4 readings, 181 km/s (2612.07969) and 19.4 +- 7.8 (2612.10982), so no verdict is possible yet.

## Limits

Not blind. One paper, statistical errors only. 204 of the 295 were judged by title after a machine search of the abstract. The check of the star counts assumes a settled, round halo with one constant shape of orbits; it was made after the vote was seen and helps form B, so
it should be redone by someone else before it is leaned on (since then a blind check by a second AI agent and addendum A; no outside person has redone it). `swp1.py`, `swp1_counts.py` and `swp1_table.py` finish in under 20 seconds; `g12_rule.py` with the new file takes about 40.
