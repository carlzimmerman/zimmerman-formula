# WLS1, blind second program: result

**Word, canonical: THE LIGHT STOPS SHORT OF 1 MPC, FRAGILE. Word, alt: the same, FRAGILE.** One row changes it on both: DECADE's near sources alone (L -2.98 and -2.99, CANNOT TELL). The ordinary halo by the same spin **FAILS** too: the far light is even less than it asks for.

New and alone, 145,540 galaxies. Errors of near and far hold the 0.05.

| | canonical | alt |
|---|---|---|
| near | 1.202 +- 0.112 | 1.167 +- 0.109 |
| far | -0.042 +- 0.114 | -0.041 +- 0.111 |
| Q | -0.035 +- 0.085 | -0.035 +- 0.085 |
| L | -8.6 | -8.6 |
| Hh (halo's own Q 0.559, 0.555) | -5.8 | -5.8 |
| b | 0.46 +- 0.08 | same |

Light over the law, canonical:

| ring, kpc | 20-30 | 30-45 | 45-65 | 65-95 | 95-140 | 140-205 | 205-300 | 300-440 | 440-650 | 650-1000 |
|---|---|---|---|---|---|---|---|---|---|---|
| new | -0.08 | 0.70 | 1.20 | 1.41 | 1.14 | 1.41 | 0.82 | 0.27 | -0.26 | -0.11 |
| error | 0.17 | 0.19 | 0.23 | 0.24 | 0.18 | 0.18 | 0.21 | 0.15 | 0.21 | 0.21 |

**End of the law's extra mass, height free:** 150 kpc (125 to 175 within chi2 + 4), height 0.80. No end fits: chi2 50.8 for 10 rings (alt 49.7).

**All other rows** give the same word, L -5.0 to -8.9. Light from around would have to be counted 17 times to bring far up to near.

## Other groups (canonical, no word)

| | near | far | Q |
|---|---|---|---|
| old, alone | 1.03 +- 0.09 | 0.21 +- 0.12 | 0.20 +- 0.11 |
| new and old, alone | 1.11 +- 0.09 | 0.09 +- 0.09 | 0.08 +- 0.07 |
| new, not alone | 0.93 +- 0.13 | 2.07 +- 0.22 | 2.23 +- 0.37 |
| old, not alone | 0.95 +- 0.15 | 1.94 +- 0.28 | 2.06 +- 0.39 |

Extra mass ends at 200 kpc for the old, 125 for both together.

## The main worry: far is not the lens's own light alone

Mass cannot give light below zero. Yet far is **-0.68 +- 0.19 below z 0.2** and -0.45 +- 0.17 below log star mass 10.4, in KiDS and in DECADE. Above z 0.2 it is +0.18. The two differ by 0.86 +- 0.20 (looked at after the reading).

Only thin surroundings do that. The light from around on file takes off 0.02, so it misses most of them. Simulated lone galaxies show the same: at log star mass 9.6 their last ring is -0.3 of the law, where the halo itself would give +0.2. DECADE's nearest sources are also 4 per cent too few at 140 to 300 kpc round our lenses.

So the statement that surroundings take away less than a tenth does not hold. The word follows the frozen rule, but it should not be read as "the law's extra mass ends at 150 kpc", nor as "ordinary halos fail". To save the law, surroundings must hide 1.24 of its light. That is about twice what the light below zero proves, and I cannot rule it out from these files.

## Checks, before the reading

- Planted light: near 1.004, far 1.005, Q 1.001. Ended at 200 kpc: Q 0.466, asked 0.464. Near and far right within 2.5 per cent in every slice of redshift.
- Cross shear: near 0.12 +- 0.08, far 0.01 +- 0.12; rings chi2 7.2 of 10. b from cross shear 0.13 +- 0.09, asked 0; from KiDS alone 0.26 +- 0.10, a little high.
- Random points: near -0.01, far 0.05.
- Law light against plain sums: equal to 4 digits; outside its end exactly mass over pi R^2. Halo against the closed form: 0.01 per cent. Ten raw DECADE files agree with the sorted shapes.

## Choices

- Sorted shapes, pair loop and disc masses are LSP1's blind program's, checked. New: halo, free end, random points (24 a lens, 2 to 5 Mpc), patches, b.
- Repair, settled after the counts and before the reading: DECADE as counted, KiDS never below 1. Nowhere below 1, or none: same word.
- Rows on parts of the lenses keep the main b.
- No method was changed after the reading.

## Smaller worries

- The innermost ring is low (-0.08; old 0.26). Not in near or far, but it spoils the fit of the end. From 45 kpc out the best end is 125 kpc, chi2 23.6 of 8 rings.
- The halo's Q is 0.42 from radio discs, 0.66 from optical ones.
- I saw this lane's commit titles up to the forecasts, none with a result. I opened no forbidden file.

Files: `reading.out`, `checks.out`, `check_model.out`, `looks_after.out`, `look_simulated.out`.

# After the reading: random points through the rule

Not blind: written after the light was seen. Programs `places.py`, `rule.c`, `reading_a1.py`; outputs `a1_*.out`, `places_check.out`.

**The rule makes light below zero by itself, and part 2 does nearly all of it.** My copy of the rule keeps every new lone lens (old: 99.98 per cent). Of empty places, 0.94 keep part 1, 0.90 part 2, 0.85 both.

Light round empty places over the law's, canonical (24 a lens, 2 to 5 Mpc off, sky with shear sources and DESI targets):

| places that keep | new near | new far | old near | old far |
|---|---|---|---|---|
| nothing | 0.02 +- 0.02 | -0.00 +- 0.02 | -0.02 +- 0.02 | 0.02 +- 0.02 |
| part 1 | 0.01 | -0.07 +- 0.02 | -0.02 | -0.04 +- 0.02 |
| part 2 | -0.01 | **-0.44 +- 0.02** | -0.03 | **-0.20 +- 0.03** |
| both | -0.01 | -0.48 +- 0.03 | -0.04 | -0.24 +- 0.03 |

Part 2, new, rings from 205 kpc out: -0.09, -0.29, -0.47, -0.54. KiDS and DECADE agree (-0.44, -0.43). Below z 0.2 it is -0.61. Cross shear -0.03 or smaller.

## Repaired reading (points that keep part 2, `around` off with b 0.47 +- 0.08)

| | near | far | Q | L | Hh |
|---|---|---|---|---|---|
| new, canonical | 1.21 +- 0.12 | 0.44 +- 0.11 | 0.37 +- 0.08 | -5.4 | -2.0 |
| new, alt | 1.17 +- 0.11 | 0.43 +- 0.11 | 0.36 +- 0.08 | -5.4 | -2.0 |
| new and old, canonical | 1.13 +- 0.09 | 0.43 +- 0.09 | 0.38 +- 0.06 | -6.6 | -2.3 |
| new and old, alt | 1.10 +- 0.09 | 0.42 +- 0.09 | 0.38 +- 0.06 | -6.6 | -2.3 |

**Word on both footings, new, and new with old: THE LIGHT STOPS SHORT OF 1 MPC, FRAGILE.** Only DECADE's near sources alone change it (L -1.9, CANNOT TELL). All other rows: L -3.4 to -5.7 for new, -4.1 to -7.2 for both.

**The ordinary halo by the same spin no longer fails:** FITS for new, just inside the line (Hh -1.97), STRAINED for both (-2.3).

- Points that keep both parts, nothing off for `around`: new 1.22, 0.46, Q 0.38, L -5.4, Hh -1.9; both 1.14, 0.47, Q 0.41, L -6.4, Hh -2.0. Same words.
- The same new places with no rule: far 0.01 (frozen -0.04). So the repair comes from the rule, not from new points.
- New and old now agree: far 0.44 and 0.42.
- End of the extra mass, height free: new 175 kpc (150 to 250), height 0.80, chi2 45 of 10 rings; both 175 (150 to 200), chi2 53. Still no good fit. For new alone, ends of 1 Mpc and more are only 5 worse in chi2, with height 0.70.

## No rule at all (all four groups, plain random points, canonical)

| | near | far | Q | L | Hh |
|---|---|---|---|---|---|
| nothing off for `around` | 1.10 +- 0.08 | 0.78 +- 0.08 | 0.71 +- 0.07 | **-3.1** | 1.8 |
| b of the new and alone | 1.07 +- 0.08 | 0.56 +- 0.09 | 0.52 +- 0.08 | -4.7 | -0.4 |
| b of all (0.47 +- 0.02) | 1.07 +- 0.08 | 0.55 +- 0.09 | 0.52 +- 0.07 | -4.9 | -0.5 |

Alt gives the same L and Hh within 0.05. With nothing off, light from neighbours and hosts is still in, which can only help the law; it still falls short, but barely: new alone (-2.95), old alone (-2.1) and either half in z give CANNOT TELL.

## What I now think

Most of my worry was right and is explained: the light below zero came from part 2. With it mended, far is about 0.43 of the law, near what ordinary halos by the same spin give (0.5 to 0.6). The three ways agree that it falls outwards. The frozen word stands; the frozen "ordinary halo FAILS" does not.

## Worries

- New below z 0.2 is still low: far 0.01 +- 0.20, with near 1.02 and Hh -2.3. The repair may be too small there. Empty places lose only chance targets; a lens also loses its own neighbours of unknown redshift. That would push far up further, by an amount not measured here.
- The no-rule test has no such gap, but holds satellites inside bigger halos. Without flagged satellites far is 0.44 (that flag is a choice too).
- b (0.47) is half of what the catalogue's halo masses ask for. Part 1 alone takes 0.07 off far, `around` with b takes 0.02.
- This look had many rows and was not blind.
