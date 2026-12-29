# WPD1: wide pairs of stars from first principles, and everything we have asked of them

2026-12-29, on Carl's request. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Pairs of numbers are canonical / alt, never pooled. No motion of a pair was read. One program, no rules frozen beforehand; the checks against closed forms are its only control.

## In short

1. **Three theories, three foretold speeds** for pairs far below a0: Newton x 1; the bare law with the Galaxy's pull counted x 1.15 / 1.18; the bare law without the Galaxy's pull x 1.9.
2. **The third is far outside what we measure.** The widest pairs move at 1.01 +- 0.04 / 1.02 +- 0.04 times Newton's speed ([WBM33](../../closure_2026_12_28/WBM33_the_widest_pairs/RESULT.md), FRAGILE).
3. **Our own form foretells Newton with nothing fitted to it:** cold dark energy streams past stars at some 200 km/s and cannot settle on them. So does ordinary gravity. Newton is no win.
4. **The formula behind our readings holds up,** with one soft place near a0 that nearly cancels.
5. **No reading can be free of assumptions.** Masses and hidden stars always enter. Orbit shapes do not have to.

## 1. What each theory says

"The bare law" is g^2/(a0+g) = g_N, taken as a field equation (QUMOND form). `wpd1.py` works out the pull between two equal stars, 1.5 Suns together, by a three-dimensional integral. The Galaxy pulls with 2.15e-10 m/s^2 (233 km/s at 8.2 kpc).

| Newton's pull over a0 | with the Galaxy's pull | without it | formula used in our readings |
|---|---|---|---|
| 10 | 1.030 / 1.030 | 1.031 | 1.021 / 1.020 |
| 3 | 1.079 / 1.081 | 1.087 | 1.053 / 1.053 |
| 1 | 1.133 / 1.150 | 1.199 | 1.096 / 1.103 |
| 0.3 | 1.148 / 1.177 | 1.421 | 1.134 / 1.152 |
| 0.06 | 1.151 / 1.181 | 1.932 | 1.155 / 1.182 |

(Speed over Newton's.) **Checks:** two bodies deep below a0, integral 234.8 and 242.1 against closed forms 234.3 and 241.7; Galaxy's pull on top, 1.434 and 1.267 against 1.436 and 1.269.

- **The Galaxy's pull does nearly all the work.** It holds the boost down to 15 to 18 per cent. A law that ignores outside pulls would nearly double the speeds.
- **That ties two of our results together.** Discs show no outside pull ([OPD1](../../closure_2026_12_24/OPD1_outside_pull_on_discs/RESULT.md)). If the law ignores outside pulls everywhere, it cannot act on stars at all, or the wide pairs would show it plainly.
- **The formula in our readings is too weak between 0.3 and 3 a0.** It is too weak for the strong pairs as well, and those set the scale. For the pairs we have, the contrast it gives is 0.95 / 0.99 of the full law's (`form_against_law.py`), less than the 0.05 already counted for the form. **No reading changes.**
- **Our form on record** ([the whole theory](../../closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md)): the cold dark energy inside a pair is at most 0.14 per cent of the stars' mass at 60 thousand au. **A real boost would end this form.** Form B needed its fitted length L* for the same answer; L* came from star clusters, not from pairs.

## 2. Which assumptions can go

| assumption | can it go? | how, or how much it matters |
|---|---|---|
| shapes of orbits | **yes** | for any bound pairs in steady state the mean of d/dt[G(s) s.u] is zero; checked here on round, even and long orbits, two forces, within 0.7 per cent |
| sizes of orbits | mostly | the sum needs only how many pairs there are at each separation, which is counted |
| the same mix of shapes near and far | **yes** | as above |
| masses of the stars | **no** | speed squared times separation gives the pull times the mass, never one alone. Comparing weak with strong pairs removes a common error; 1 per cent left over is 0.03 of the boost |
| hidden stars | **no** | they add speed that nothing in the motion across the sky tells from pull. Only pictures, bends or line-of-sight speeds do ([WPS1](../../closure_2026_12_28/WPS1_what_would_settle_the_wide_pairs/RESULT.md)) |
| the pairs are bound and settled | nearly | passing stars undo a pair of 60 thousand au in some 4 billion years, about 200 orbits |
| the Galaxy's tide | **yes, computed** | adds 0.05 per cent to speed squared at 20 thousand au, 0.6 at 45, 1.4 at 60: up to 0.04 of the boost at the far end, towards the boost |
| Einstein's corrections, mass lost by the stars | **yes, computed** | under a part in a million |

## 3. Everything asked so far

| question | answer | rests on | state |
|---|---|---|---|
| Newton or the bare law, fresh pairs? | [WBM32](../../closure_2026_12_28/WBM32_white_dwarfs_and_the_lightest_stars/RESULT.md) 0.01 +- 0.27 / 0.01 +- 0.23; [WBM33](../../closure_2026_12_28/WBM33_the_widest_pairs/RESULT.md) 0.04 +- 0.23 / 0.11 +- 0.20 of the boost: FAVOUR NEWTON, FRAGILE | masses, hidden stars, sizes | done, pairs used up |
| the older pairs? | 0.30 +- 0.25 / 0.24 +- 0.22, LEANS NEWTON, FRAGILE, after the fact | the same, and a guessed share of close companions | done |
| do two ways of reading them agree? | no, they differ by about 0.3 ([WBM25](../../closure_2026_12_26/WBM25_do_the_two_readings_agree/RESULT.md)) | | **open, cause not known** |
| how many hidden stars? | fast pairs: half to all hide one ([WBM30](../../closure_2026_12_27/WBM30_do_the_fast_pairs_bend/RESULT.md)); slow pairs: no word | bends, colours, line-of-sight speeds point different ways | **open, needs pictures** |
| how heavy are they? | about half are over half their star's mass ([WBM27](../../closure_2026_12_26/WBM27_heavy_or_light_seen_apart/RESULT.md)) | near stars | CANNOT TELL, FRAGILE |
| are light stars weighed too light? | not the way out ([WBM12](../../closure_2026_12_24/WBM12_are_light_stars_weighed_too_light/RESULT.md)) | 114 measured systems | in part |
| orbit shapes? | rounder than thermal far out ([WBM4](../../closure_2026_12_24/WBM4_shapes_of_the_widest_orbits/RESULT.md)) | directions of motion | done; the sum does without |
| does the pull depend on direction to the Galaxy? | none seen ([WBEFE1](../../deepseek_push/AGENTS_2026_12_21_DR4_SWING8/WBEFE1_efe_orientation_test/RESULT.md)); the law asks for 1.434 along and 1.267 across | | done |
| does it depend on the ratio of the masses? | even ([WBMQ1](../../deepseek_push/AGENTS_2026_12_21_DR4_SWING8/WBMQ1_mass_ratio_excess/RESULT.md)) | made before hidden stars were counted | done |
| speeds along the line of sight? | no power ([WBRV1](../../deepseek_push/AGENTS_2026_12_21_DR4_SWING7/WBRV1_radial_velocity_channel/RESULT.md)); 36 pairs in three dimensions NOT SEPARATED ([WB3D1](../../closure_2026_12_11/WB3D1_bare_law_on_36_binaries/VERDICT.md)) | | done |
| triples and pairs with a solved star? | CANNOT TELL ([WBM17](../../closure_2026_12_25/WBM17_pairs_with_a_solved_star/RESULT.md), [WBM19](../../closure_2026_12_25/WBM19_wide_companions_of_resolved_pairs/RESULT.md)) | few | done |
| what would settle it? | sharp pictures of about 590 weak and 590 strong pairs, or 390 and 390, at the least ([WPS1](../../closure_2026_12_28/WPS1_what_would_settle_the_wide_pairs/RESULT.md)) | a forecast | **needs a telescope** |
| the registered test? | UNDECIDED; waits for Gaia DR5 | | open |

The full list of 273 older rows, 19 of which do not stand, is in the [audit](../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/RESULT.md). This table was made from the map, its addenda and the result pages; the older lanes were not run again.

## 4. What is left to do

1. **The widest range the pairs allow** with masses taken from strong pairs and the hidden stars left wholly free, no share or weight told. It can test how solid the readings are. It is no new vote, for every pair has been read.
2. **Why two readings differ by 0.3.**
3. **Sharp pictures.** Nothing on disk replaces them.

## 5. Read with care

- The field form is one way to make a theory of the law. Another (AQUAL, or changed inertia) moves the boost by some per cent and was not worked out.
- "Far outside" for x 1.9 is by simple scaling. No reading was built for so large a boost, and the lists leave out pairs too fast to be bound by Newton.
- The time for passing stars is a rough formula, good to a factor of about two.
- **Two faults of my own on the way:** the integral first had the wrong sign (the sizes already met the closed forms), and the test orbits first shared their phases, which put the sum off by up to 6 per cent. Both were mended before any number here was used.

Files: `wpd1.py` (parts A0, A1, B, C; `part_*.out`), `form_against_law.py` (`.out`).
