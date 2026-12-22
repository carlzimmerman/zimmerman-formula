# CGL1 RESULT: the hot gas the law needs around crowded red galaxies is not seen spread out to 700 kpc; it could hide if it ends within about 400 to 450 kpc, or if it is cool. Lonely galaxies: this map cannot tell

**Note added 2026-12-22, after FSK1 (`closure_2026_12_22/FSK1_crowding_on_fresh_sky/`): read this page with a smaller need in mind.** The gas need used here for the crowded quarter, 6.05 [3.72, 8.61] / 5.03 [2.99, 7.47] star masses, comes from RGX1's split on one patch of sky. On 182 square degrees that RGX1 did not have, the climb with crowding does not repeat at its old size, and the most crowded quarter needs 3.89 [1.81, 6.78] star masses in all (canonical; blind program 2.83). Less its own stars and 0.89 of companions, as counted here, that is about **2.0 [-0.1, 4.9] of gas**, a third of the old figure; on alt about 1.5. FSK1 counts neighbours in another way and has brighter, nearer lenses, so this is a rough translation, not a new word. Against that need nothing here is short: the pressure map allows 2.05 [0.25, 3.20] to 700 kpc (alt 1.90 [0.25, 3.05]). The frozen words stand as the answer to the question as it was frozen; they are no longer good evidence that crowded red galaxies lack gas. What the map itself shows is unchanged.

2026-12-22. Criteria 6b871b065d (alone, first), addendum A1 050033eca2 (alone, before any value at a lens was read), scripts and controls 120a147b82. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

**Read this first.** The blind repeat disagreed with the first run by more than expected. The cause was found: too few empty places on the sky for the zero level. The table gives the frozen word as printed, and what is left of it with all empty places. **On the alt footing the frozen word does not hold.**

| | canonical | alt |
|---|---|---|
| **Most crowded quarter, frozen word** (3 empty places per lens) | SHORT UNLESS IT STOPS EARLY [FRAGILE] | SHORT UNLESS IT STOPS EARLY [FRAGILE] |
| **same rules, all 81 empty places** (post hoc) | **SHORT UNLESS IT STOPS EARLY** [FRAGILE] | **CANNOT TELL** (3.05 against a line at 2.99) |
| gas needed inside 250 kpc, in star masses | 6.05 [3.72, 8.61] | 5.03 [2.99, 7.47] |
| what fits, gas running on to 700 kpc: frozen | 1.30 [-1.05, 2.75] | 1.20 [-1.00, 2.55] |
| what fits to 700 kpc: all empty places | **2.05 [0.25, 3.20]** | **1.90 [0.25, 3.05]** |
| what fits, gas ending at 400 kpc: all | 3.70 [-0.45, 6.25] | 3.45 [-0.40, 5.90] |
| **Lonelier half, frozen word and all places** | **CANNOT TELL** | **CANNOT TELL** |
| gas needed / what fits to 700 kpc (all, C) | 1.75 [0.81, 2.99] / -0.25 [-1.75, 1.55] | 1.40 [0.54, 2.48] / -0.25 [-1.60, 1.45] |
| **Contrast, crowded less lonely, frozen** | NO DIFFERENCE SEEN, 1.95 +- 1.23 (4.30 needed) | NO DIFFERENCE SEEN, 1.80 +- 1.19 (3.63) |

Method in one line: gas held up against the law's own pull must press outward with a least force that does not depend on its temperature or metals; the ACT dust-cleaned pressure map is read at 14,115 crowded and 28,236 lonely red KiDS galaxies of log star mass 10.9 to 11.3.

## What stands
- **The best-estimate need (6.05 / 5.03) carried out to 700 kpc is excluded** in every run and row computed, with both codes and every set of empty places: the highest upper 2-sigma end of a four-ring fit is 4.45 (alt 4.20).
- **The least need (3.72 / 2.99) is on the edge.** It falls or survives with the gas shape (beta 0.43 and 0.50 let it live), the half of the sky and, on alt, the empty places.
- **The needed gas can hide only if it stops early:** the central need up to an edge of 400 kpc (alt 450), the least need up to 600 (700). X-ray stacks see gas around such galaxies to about 400 kpc.
- **Cool gas would not show.** The test counts gas held up by its own heat. Nothing here limits cool clouds or gas held up by motion.
- No run and no row reads ENOUGH PRESSURE.

## What the map shows (1e-8 in y, dust-cleaned, less all empty places)
| ring, kpc | 0-250 | 250-500 | 500-1000 | 1000-2000 |
|---|---|---|---|---|
| crowded, seen | 11.3 +- 4.6 | 8.9 +- 4.4 | 4.9 +- 3.5 | -0.2 +- 2.3 |
| needed gas, running to 700 kpc | 39 | 21 | 3 | 0 |
| needed gas, ending at 400 kpc | 14 | 5 | 0 | 0 |
| needed gas, ending at 250 kpc | 5 | 1 | 0 | 0 |
| lonely, seen | -8.2 +- 3.4 | -6.8 +- 2.7 | -7.7 +- 1.8 | -4.5 +- 1.8 |

- **Crowded places press more than lonely ones:** 19.5 +- 5.4, 15.7 +- 5.1, 12.5 +- 4.0, 4.4 +- 2.7. It is broad, as from the surroundings. Fitted as the galaxy's own gas it is about half of what is needed, hence the frozen word on the contrast; that word does not say the pressures are equal.
- **Hardest case, post hoc:** lonely galaxies as the zero level and all of the difference given to the crowded ones' own gas: 2.25 [0.35, 3.50] to 700 kpc (alt 2.10 [0.35, 3.30]). Below the central need; on alt above the least need.

## The blind repeat, and why the two runs differed
A separate agent wrote its own code (`blind/`; it had seen no CGL1 number). For the crowded quarter it found 15.9 +- 5.6 in the inner ring against 8.8 +- 4.8 here, and 2.60 [1.11, 3.78] star masses to 700 kpc (alt 2.44 [1.04, 3.54]) against 1.30. By its own fit the canonical word would be CANNOT TELL by 0.06. Checked one by one:
1. **The galaxies are read alike:** the two codes agree to 0.5e-8 on the group means, both maps.
2. **The models agree** to about 4 per cent.
3. **The empty places differ.** My code reads the repeat's own places as the repeat does (-5.4e-8 both). Its 8 per lens lie 4.7 +- 1.8 below 70 new ones of mine, p 0.005; my first 3 lay 1.9 +- 2.2 above. Distance from the galaxy (0.5 to 2 degrees) makes no difference for this quarter. I have no cause for the low draw other than chance, which is a rare one.
4. With its 8 places in my fit: canonical 2.30 [0.70, 3.50], SHORT UNLESS IT STOPS EARLY; alt 2.15 [0.65, 3.30], CANNOT TELL.

Lesson: three empty places per lens were too few; the criteria should have asked for at least 20. The other findings of the repeat are taken over below.

## The zero level
- Lonely galaxies read 5 to 8e-8 below random places in every ring to 2 Mpc. On the standard map the outer rings are near zero, so part of it is the dust cleaning; a sample without close neighbours against random sky that contains clusters may add to it. **The lonely half cannot be judged on this map,** in either direction.
- **The galaxy list is itself cut for isolation** (found by the repeat: listed neighbours closer than about 1 Mpc are nearly absent). "Crowded" means crowded by smaller galaxies, not by equals. The right empty places would carry the same cut; none were made. This can hide pressure in both groups; the hardest case above covers most of it for the crowded quarter.
- **No model term for gas that belongs to the neighbours.** If neighbours only add pressure, the inner ring alone is a ceiling: 2.43 [0.49, 3.82] to 700 kpc (alt 2.28 [0.46, 3.58]), deep run.

## What it means for form B
- For the crowded quarter, hot gas shaped like the gas X-rays show does not cover the central need of the law, and rule 6 leaves that gap open; the least need is not excluded. Groups already showed a shortfall at R2500 (FLP1). This map does not settle it alone.
- For the lonelier half nothing changes.
- Standard cosmology expects heavier halos and more pressure in crowded places too. The test weighs gas against the law's need; it does not favour that rival.

## Limits
- The need comes from RGX1's post hoc split. The gas shape beyond 400 kpc is carried on, not measured. Radio light from the galaxies can lower y; no radio list was used. Both runs use the same galaxies and the same map, so they are not independent data.
- The dust cleaning is a choice of the map's authors (dust index 1.0, 10.7 K).
- My expectation was ENOUGH PRESSURE (50 per cent) and CROWDED HOLD MORE (70). Neither came.

## Files
`cgl1_lib.py`, `cgl1_stage.py`, `cgl1_grade.py` (with `controls`); post hoc `cgl1_posthoc.py` (3 places), `cgl1_deep.py`, `cgl1_dist.py`, `cgl1_pool.py` (numbers of this page), `cgl1_compare.py` (the two codes against each other); their `.out` files; `cgl1.json`, `cgl1_checks.json`; `blind/` (the repeat's code, paths replaced, and its report). Data outside git: `_external_data/cgl1/`.
