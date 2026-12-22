# OVL1: can the law and a full cold halo share a galaxy without counting the same pull twice?

2026-12-22. Carl's request (2026-12-21): the galaxy problem. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled.
Rules: `FROZEN_CRITERIA.md` (94614b7250), `FROZEN_CRITERIA_THRESHOLD.md` (0236588bbf), `FROZEN_CRITERIA_LIGHT.md` (39a6302779, later sections each committed before their numbers). Every change: `DEPARTURES.md`. Proofs: `OVL1.lean`. Independent reviews: `audit/`.

## Verdict

**They can share a galaxy without double counting. Whether that buys anything is NOT EVALUABLE by this lane's own rules.**
The best version leaves growth, cosmic shear and Planck alone and fits the lenses of a galaxy that is alone. Every estimate says that round real galaxies the pull of the cosmic web ends the law before it reaches the radii where the lenses want it. But the test of that failed its own checks twice, so this is an estimate and not a verdict.

1. **The equation exists.** One field energy gives "the stronger pull wins": ordinary matter feels the law or Newton's pull of everything, whichever is larger, never both added. One solution for every arrangement of matter, no extra wave.
2. **Light in the cosmic web rules it out**, on both footings. The same equation strengthens the pull on light between galaxies. Raw KiDS-Legacy cosmic shear is worse by 170 / 218 in chi^2 (42 / 52 if the strength of structure is left free), and Planck's lensing misses its line too. The sentence "a galaxy can hold both" is withdrawn for it.
3. **That is general.** For any local field energy, light in the well mixed web is pulled at least as hard as in a galaxy's outskirts at the same pull from cold dark energy (Lean). The least such an energy must do to light costs 151 to 387 in chi^2.
4. **Three ways round it were tried, rules fixed first.**
   - A threshold under the law: the web is exactly Newton's, but the law ends 11 to 30 kpc out and does no better than the halo alone.
   - A shorter reach: shear is still strained, and the lenses gain nothing any more.
   - Only stars and cold gas feed the law, the thin gas between galaxies does not: growth, shear and Planck are untouched with nothing tuned. It also comes closest to the data for a galaxy alone (6 of 6 lens set-ups). With real galaxies in a real web the estimates leave 1 or 2 of 6; the word is NOT EVALUABLE.
5. **The likely reason is simple.** Isolated galaxies' lenses want the law from about 1 Mpc outward. There its own pull is 0.002 to 0.012 a0. The web pulls on the same galaxies with 0.008 to 0.020 / 0.007 to 0.017 a0 (the middle two thirds). "The stronger pull wins" then means that the web wins (`web_closes`, Lean).

As far as these estimates go, with a full halo in the galaxy the law has nothing left to do that the data can see. What stays open is a law that does not feel the web's pull. A thinner halo is no way out: with a third of the counted halo, a fifth or none, no set-up passes, even for a galaxy alone. For a law blind to the web, one potential does not seem to be enough: the known energies that are blind to a uniform outside pull (second derivatives, Galileon terms) cannot give flat curves with speed to the fourth power in step with mass. The algebra is proved (`no_blind_law`, Lean); that no other blind energy exists is assumed. Two potentials and higher derivatives are not covered.

Sums over balls or windows of every size are not covered by that proof either, but other lanes of the same day tried them beside a full halo, and they do not help the lenses: BLW6 (sharp balls, 438 / 414 on G11a's lenses, line 73.68, against 433 for the halo alone; its words rest on a reading chosen after the numbers) and PKW5 (peaked windows, DOES NOT JOIN, 570 / 611 at best). There it is the evenly spread matter inside the big balls that ends the law, not the web's pull. Different kinds of theory, the same end: beside a full halo the law gains nothing where the lenses look.

## The versions

y = pull on cold dark energy, y + u = pull on stars, cold gas and light; b, c = Newton's pulls of the matter that feeds the law and of the rest. F(x) = Int t^2/(a0+t), Fc(x) = Int a0 t/(a0+t).

| | energy | fed by | by hand | growth, total (2 per cent) | shear d, word | Planck (4.8) | isolated lenses | G11a (73.68) |
|---|---|---|---|---|---|---|---|---|
| 1 first | Fc(\|y\|) + F(\|y\| + \|u\|) | all ordinary matter | range n 8, xi 1.29e4 / 1.17e4 | +0.68 / +0.79 | +170 / +218 EXCLUDED | +6.1 / +7.4 FAILS | 6 of 6 | 171 / 148 |
| 2 threshold | the same + s a0 \|u\| | all | nothing sharp (xi above 36) | 0.00 | 0 CONSISTENT | 0.0 | 0 of 6 | 429 / 429 |
| 3 short reach | as 1 | all | n 4 or 6, xi 6e5 to 1.3e6 | met | +28, +30 TENSION / +71 TENSION, +84 EXCLUDED | +0.2 / +0.3 | 1 of 6 | 362 / 323 |
| 4 settled only | as 1 | stars and cold gas | that thin gas does not count | 0.00 | +1.1 CONSISTENT / +2.8 CONSISTENT | +0.1 / +0.5 | alone 6 of 6; in the web 1 of 6 / 2 of 6 (estimate) | 366 / 333 (estimate) |
| no law | | | | 0 | 0 | 0 | 0 of 6 | 429 |

Isolated lenses: set-ups of the halo's edge, surroundings and scatter that stay under 30.58. d = chi^2 beyond the best with Newton's web, 9 is three errors. All shear words: after a repair, not blind.

**Words by the frozen rules.** Version 1: theory HEALTHY EXCEPT HAND, rows FAILS (G11a, groups R2500), attacks HOLDS, light **EXCLUDED = RULED OUT BY LIGHT IN THE WEB**. Version 2: HEALTHY EXCEPT HAND, FAILS (the same two), BREAKS (E1, which every theory misses), light CONSISTENT, BETTER THAN THE FIRST: NO. Version 3: door AJAR / AJAR. Version 4: rows FAILS (the same two), door NOT EVALUABLE by section 13, OPEN / OPEN by section 15 (after two failed checks, not blind), lens advantage NOT EVALUABLE by section 13, and again by section 14.
HAND = T6 (fast bodies) and T7 (Solar System), carried from SYN11A for every version. "The galaxy problem has a field theory" may not be said for any of them.

## Version 4 with the galaxies in their places

Columns: the law's own pull at that distance. Isolated galaxies at redshift 0.3, four webs, eight strengths of the long waves.

| | 0.0235 a0 | 0.0119 a0 | 0.0060 a0 | 0.0030 a0 |
|---|---|---|---|---|
| canonical: radius round 1e10 Msun, kpc | 166 | 327 | 648 | 1284 |
| share of the law's extra pull left, field equation | 0.14 +- 0.03 | 0.10 +- 0.03 | 0.05 +- 0.03 | 0.04 +- 0.02 |
| the same, formula (kind to the law inside 1 Mpc) | 0.50 | 0.19 | 0.08 | 0.04 |
| alt: radius round 1e10 Msun, kpc | 151 | 298 | 589 | 1168 |
| share of the law's extra pull left, field equation | 0.22 +- 0.04 | 0.16 +- 0.04 | 0.08 +- 0.03 | 0.06 +- 0.03 |
| the same, formula (kind to the law inside 1 Mpc) | 0.59 | 0.26 | 0.11 | 0.05 |

**Fine boxes** (section 14: 48 isolated galaxies per footing, cells of 0.06 Mpc). Share of the law's extra pull left at 0.3 / 0.5 / 1 / 2 Mpc: canonical 0.18 / 0.10 / 0.07 / 0.07 (formula 0.36 / 0.22 / 0.10 / 0.04); alt 0.25 / 0.13 / 0.10 / 0.10 (formula 0.42 / 0.27 / 0.13 / 0.06).

The six lens set-ups (line 30.58; without the law 96, 34, 56, 74, 44, 66):

| | canonical | alt |
|---|---|---|
| best line, formula times what the fine boxes say | 66.9, 27.9, 42.0, 55.8, 32.2, 48.2 (1 of 6, G11a 366) | 54.7, 24.2, 35.0, 46.8, 29.1, 41.3 (2 of 6, G11a 333) |
| kindest line, the same but never below the formula | 56.9, 26.1, 38.3, 51.7, 32.6, 45.1 (1 of 6, G11a 331) | 45.0, 22.2, 31.1, 42.6, 30.6, 39.0 (1 of 6, G11a 297) |
| section 12, kindest of four lines | 57.0, 26.2, 38.3, 51.4, 32.6, 44.9 (1 of 6, G11a 332) | 45.8, 22.4, 31.6, 42.9, 31.2, 39.4 (1 of 6, G11a 300) |

These are estimates, not a word. Of section 14's checks the box size failed (F1): with equal cells the 40 Mpc boxes leave 0.02 / 0.05 of the law at 1 Mpc round centrals of 1.5e10 to 2e11 Msun, the 120 Mpc boxes 0.09 / 0.15. The fine boxes are cut from the 40 Mpc ones and inherit that. For what it is worth, the larger boxes' figure is near the formula's (0.10 / 0.13), and the formula by itself leaves 1 of 6. With the web's pull 10 per cent weaker the best line has 2 / 2 and the kindest 2 / 3 of 6. The rule allows no further attempt in this lane, and none was made.
By the formula, if the web pulled only 0.7, 0.5 or 0.35 times as hard, canonical 3, 5, 6; alt 5, 6, 6 of 6 would pass.
Halo thinned to a third, a fifth, none, with the web's pull: canonical 0, 0, 0; alt 0, 0, 0 of 6 (galaxy alone: canonical 0, 0, 0; alt 0, 0, 0).
Shear with the settled matter spread evenly: d +0.0, Planck +0.0 per cent / d +0.1, Planck +0.0 per cent; in its galaxies: d +1.1 (robust tests up to +1.8), Planck +0.1 per cent / d +2.8 (robust tests up to +4.6), Planck +0.5 per cent.

**Two of the checks fixed beforehand failed** (section 13): the share left near single galaxies changes with the cell size (P6', by up to 0.20), and the 40 and 120 Mpc boxes disagree on it (P8, 0.01 against 0.09). So by the rule the lens word is NOT EVALUABLE, and earlier drafts and commits that say LOST are withdrawn. Section 14 asked again with finer cells, with its own checks: the cell size is now fine enough (F2, within 0.04) and both halves of the sample agree (F3), but the size of the box still matters (F1). By its rule the word is NOT EVALUABLE again. Shear and Planck do not hang on single galaxies; section 15 reads them off the same solves, because the checks that bear on them passed (F4: the two boxes agree within 0.02). Nothing here is blind.

## How far the lenses want the law, how far shear lets it reach (section 10)

| | canonical | alt |
|---|---|---|
| lenses: all six set-ups pass if the law reaches at least | 1000 kpc (3000 with a hard end) | 3000 kpc (never with a hard end) |
| shear content, any local theory fed by all ordinary matter, law round 3e9 to 1e11 Msun | up to 75 kpc | up to 50 kpc |
| shear content, any theory at all, every such galaxy | up to 500 kpc | up to 500 kpc |
| the same, one galaxy in four | up to 3000 kpc | up to 3000 kpc |

Word: CONFLICT for local theories, by far. CONFLICT for any theory in which every such galaxy has the law, but mild (beyond 500 kpc TENSION, d 5 to 17, never EXCLUDED), and it goes away (d 0 to 6) if the mean surroundings of the galaxies are counted. OVERLAP if only one galaxy in four has it. Inside 300 kpc the law gains nothing for the lenses.

## Rows of versions 1 and 2

| test (line) | first | threshold | same halos, no law | law + halo added |
|---|---|---|---|---|
| G10a rms, dex (0.0660) | 0.0549 / 0.0581 | 0.0545 / 0.0560 | 0.0589 | 0.1251 / 0.1363 |
| X-COP (0.05) | +0.002 | +0.002 | +0.002 | -0.087 / -0.097 |
| groups R2500 (FOLLOW wanted) | NO VERDICT, -0.130 +- 0.055 | the same | the same | -0.233 / -0.243 |
| G13a, halos to 2 R200 (2) | -1.17, -1.34 / -1.06, -1.23 | -1.34, -1.52 / -1.33, -1.52 | -1.34, -1.52 | -8.5 / -9.3 |
| Milky Way V(8.1), V(20) | 230, 213 / 232, 208 NOT DECIDED | 230, 214 / 231, 210 | 246, 216 | 277, 265 / 282, 270 |
| isolated lenses, chi^2 | 17.0 to 27.5 | 33.7 to 96.2 | 33.7 to 96.2 | |

G11a is worse than with the law alone (127 / 95) and than NWT31's tuned rule (146 / 123). In the most realistic halo set-up the lead over halos alone turns round (242 / 282 against 226); with lenses 0.1 dex lighter it returns (153 / 167 against 229).
Growth of version 1 at k 1 and 3, not graded: +3.0, +3.5 / +4.0, +4.9 per cent.
**Discs.** 3,968 edge-on discs do not bend toward their neighbours. The rule fixed first said SURVIVES / STRAINED. A harder version, written after that, says STRAINED / STRAINED (2.6 / 3.8 errors), and it is not firm: without the strongest 1 per cent of forecasts 0.5 / 1.4, with halos 0.1 dex lighter 4.0 / 4.8. Not run again for versions 3 and 4.
Pal 4 (measured 0.88 +0.20 -0.17 km/s) first 1.10 / 1.20, threshold 0.93 / 0.97, Newton 0.64. Pal 3 (1.70 +- 0.34) first 0.93 / 1.04, threshold 0.74 / 0.77. No screen.

## Proved in Lean (34 theorems, standard axioms; 34 altered copies fail and are proved false)

- `max_rule`, `one_static`, `energy_fixed`, `energy_strictConvex`, `one_solution`: the rule, its one energy for parallel pulls, one solution at most.
- `same_cold`, `light_in_mix`, `fork_total`: item 3 above. It holds for the pull along the added ordinary pull and for one local energy that does not change with time. It does not cover a range, new fields with sources of their own, or the power spectrum.
- `share_window`, `no_window`: the web is left to Newton and the outskirts feel the law, at the same pull T, exactly when a0 f/(1-f) <= T < a0 p/(1-p). Empty if the web's share f is the larger one (0.156 against 0.04 to 0.08 round 1e10 Msun), open for stars and cold gas (0.011).
- `web_closes`: whatever the directions, the law is off exactly where the total pull is at least the law's own.
- `no_blind_law`, `blind_flux`: the algebra behind "one potential that cannot see a uniform outside pull has no flat curves of the right height". The form of its flux is proved for energies of second derivatives and checked by computer algebra for the Galileon terms (`ovl1_blind_check.py`).
- `swap_unseen`: if all matter always fell alike, the law could only read its sum.

## What is weak

- Version 4 has no reason why thin gas should not count. Lane TGC1 looked for one and found no clean cause. Thin gas also falls differently from light and stars then; TGC1 notes a shift of its spectral lines of 27 km/s at this range, which goes away if the potential is centred. If that came from a different light cone, fast protons inside galaxies would outrun light and lose their energy; it would have to come from the gas's mass.
- Version 4 is known in the static limit, with own webs of 40 and 120 Mpc, haloes put on counted masses, and each galaxy's settled matter at one point. Its rows were read from numbers on record, its discs and its round systems in the web's pull were not run again.
- The web's pull comes from standard structure (cold dark energy as counted). The dipole of the microwave background says the same size for the Milky Way (0.013 a0).
- The webs are coarse: with their cells the law shows too weakly inside 0.6 Mpc. The boxes are small: a box three times wider leaves more of the law round single galaxies. Both failed a check, so there is no lens word. The formula is too kind to the law inside about 1 Mpc and too hard on it beyond 1.4 Mpc.
- The lens rows of versions 1 to 3 treat each galaxy as alone.
- The shear test repaired one failed attempt (section 7); one known answer passes at its edge (web power 0.85 to 0.93 of HMcode); matter density and expansion rate were not varied; its largest d comes from tying the strength of structure to the microwave background.
- The least any local theory must do (item 3) asks for the bare rule round truly isolated galaxies.

## New and not new

Not new: "the stronger pull wins" (CFG4, CFG34, DW2, MX1, NWT31 arm M), the action's other parts (SYN11A, NWT9, NWT3, NWT26), the warning that light in the web would see such a law (L363, DE2), thin gas as the obstacle (NWT9), density keys (NWT4), a law fed by stars and not by gas (SOC1; version 4 differs in counting cold gas), the missing cause for thin gas (TGC1), and that an outside pull ends a MOND-type law.
New here: the energy for all directions and its proofs, the web test on raw shear, the bounds of section 10, version 4 and its test with galaxies in the web.
In print, nine papers on joining a MOND-type law with dark matter were read (arXiv 0811.3143, 0805.4046, 0901.3114, 0904.2935, 1005.3537, 1407.1207, 1507.01019, 1602.05961, 2305.19986). None has these; the older works they cite were not read, so this is "not found", not "first".
Settled matter: Fukugita and Peebles 2004 (https://arxiv.org/abs/astro-ph/0406095), stars 0.0027 and cold gas 0.0008 of the critical density.

## Files

Theory `ovl1_exact`, `ovl1_count`, `ovl1_background`, `ovl1_growth`, `ovl1_round`, `ovl1_fork`, `ovl1_range`, `ovl1_reach`, `ovl1_settled`. Data `ovl1_rows`, `g13a/`, `ovl1_lens`, `ovl1_faint`. Attacks `ovl1_static`, `ovl1_shells`, `ovl1_push`, `ovl1_bend`, `ovl1_discs`, `ovl1_discs_response`, `ovl1_clusters`. Light `ovl1_web` (webs and solves), `ovl1_light` (shear, Planck), `ovl1_where` and `ovl1_anytheory` (section 10), `ovl1_placed` (sections 12 and 13), `ovl1_fine` (sections 14 and 15); first, failed run in `light_run1/`. The solves of the web themselves (200 MB) are not in the repository; `ovl1_placed_solves.json` has R(k) of each, and the head of `ovl1_placed.py` says how to make them again (about 54 hours of run time in all).
Each runs as `python3 -W ignore -B <name>.py [threshold] [MUTATE]`; the head of each file says how. Lean: `bash compile.sh`, `python3 -B check_lean.py`.

Termination line: OVL1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
