# WMS1: do the groups stand with better star masses?

2026-12-22. **Mostly yes.** With better masses 6 of the 119 new "Newtonian-bound" stars of the 262 list leave that group; none of its 9
"a0 line only" stars and none of the 42 new stars of the 98 list changes. Information only; publishes nothing,
adopts nothing; kappa = 1/2 is FITTED.

**What was wrong.** The masses behind the escape speeds came from a relation for normal stars between absolute magnitudes 0.6 and 11.1, and
its end values were used outside. So 331 of 1,246 star places, all fainter than 11.1, got 0.232 suns (the faintest have about 0.11), six
white dwarfs were taken for faint normal stars, and three red giants for hot stars of 2.68 suns: Bandit, Zimmerman 7 and one host star of
Zimmerman 204. The published notes say "masses from the absolute G magnitude" and do not name these limits.

**Who noticed.** A reader's follow-up on our Skydex page about "Bandit" (HD 108973), 19 December 2026, by Eric Sammons: the mass is too high,
the pair is still bound, with a thinner margin. Right. Gaia DR4 gives Bandit 4,724 K and log g 2.40, so it is a red giant, and 1.17 suns. The
speed over the Newtonian limit is 0.77, not 0.55 (the follow-up says 0.85, with 1.0 sun for the giant).

| sample | group as published | stars | same group | only narrowly | another group |
|---|---|---|---|---|---|
| 262 list, new | Newtonian-bound | 119 | 105 | 8 | 6 |
| 262 list, new | a0 line only | 9 | 8 | 1 | 0 |
| 98 list, new | Newtonian-bound | 37 | 35 | 2 | 0 |
| 98 list, new | a0 line only | 5 | 4 | 1 | 0 |
| TEN1, new | Newtonian-bound | 8 | 8 | 0 | 0 |
| WBC18, not published | Newtonian-bound | 71 | 66 | 5 | 0 |
| WBC18, not published | a0 line only | 7 | 7 | 0 | 0 |

"Narrowly": another group if every mass is 10 % lower still, a white dwarf has 0.50 and an evolved star 0.90 suns.

The six: Zimmerman 180, 253 and 292 move to "a0 line only", Zimmerman 39, 67 and 225 are faster than both limits. All six were already at
0.91 to 0.996 of the Newtonian limit. Measured against the centre of mass of the host pair, five of the six are ordinary Newtonian
companions and Zimmerman 292 is faster than both limits, with the published masses as well. In that comparison, the fairer one, the
counts for the new stars stay as published (107, 3 and 9 of the 119; 5, 2 and 2 of the 9), although five of the 119 trade places
(Zimmerman 3, 79, 112, 226, 265). A star above its Newtonian limit is no
evidence for the a0 law.

**Does it touch who is on the list?** A little. The search kept only stars slower than the a0-line limit, measured from the nearer host star.
With better masses Zimmerman 39, 67 and 225 would have missed that rule. Against the centre of mass they move at 0.28, 0.41 and 0.21 of the
Newtonian limit, so there is no reason to take them off. Companions that the search missed because of a mass that was too low (white
dwarfs) are not looked for here.

**Checks.** With the published masses all 448 escape speeds come back to 0.0001 km/s, all groups and all 262 centre-of-mass groups too. With
all masses halved 61 of the 119 change group; with all masses doubled no Newtonian star leaves.

**A limit.** The control against Gaia's own model masses (FLAME) misses its 10 % line. For stars like the Sun (absolute red magnitude 4 to 6)
the two agree within 5 %; for red dwarfs FLAME is 15 to 25 % higher. The relation used here (Giovinazzi & Blake 2022) was measured on real
pairs and agrees with the older one, so it stays. It was measured on wide pairs with Newton's law, though its authors find the same masses
as from close pairs. With FLAME masses wherever they exist (added after this difference was seen), 1 instead of 6 of the 119 changes, none of
the 9, and 2 of the 5 a0-line stars of the 98 list become Newtonian.

**Guess on record:** about 5 of the 119 (6), one or two of the 9 (0), one to three of the 37 (0), Bandit stays bound (yes).

**For the next versions of the two notes**, on Carl's yes: "Masses come from a brightness relation for normal stars that is held constant
beyond absolute magnitudes 0.6 and 11.1. With masses from the red magnitude, and Gaia's own for giants, 6 of the 119 leave the
Newtonian-bound group and none of the 9 changes" (98 list: "none of the 42 changes").

Files: `wms1_masses.py`, `wms1_systems.csv` (one row per companion), `wms1_stars.csv` (one row per star), `wms1_gaia_dr4.csv`, `wms1.out`,
`wms1_SCALE0.5.out`, `wms1_SCALE2.out`.
