# FHS2 result: DESI's speeds do not settle the far halo. One doubtful star decides the word

22 December 2026. Rules: [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), [AMENDMENT_A1.md](AMENDMENT_A1.md). What went differently: [DEPARTURES.md](DEPARTURES.md). Update of [FHS1](../FHS1_far_halo_star_speeds/RESULT.md). Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled.

**f** is the speed of the halo stars at 80 to 120 kpc divided by the speed the model needs. 83 stars with radial speeds, 144 more with sideways motions only.

| | canonical | alt | ordinary halo (DESI's, not graded) |
|---|---|---|---|
| by the rules | **0.868 +- 0.079, PASSES** (FRAGILE, CONTESTED, SPLIT) | **0.834 +- 0.077, LEANS COLD** (FRAGILE, CONTESTED, SPLIT) | 0.866 +- 0.077, would PASS |
| blind repeat | 0.866 +- 0.073, PASSES | 0.833 +- 0.072, LEANS COLD | 0.865 +- 0.072, would PASS |
| without one doubtful K giant | 0.752, FAILS COLD | 0.725, FAILS COLD | 0.756, would FAIL COLD (blind) |
| north / south, by the rules | 0.61 / 1.15 | 0.58 / 1.11 | 0.62 / 1.15 |

**What it says about form B: nothing that an ordinary halo does not share.** Form B and DESI's ordinary halo get the same number to 0.002 on canonical and 0.03 on alt, with and without the doubtful star.

**The doubtful star.** A K giant at RA 47.5132, Dec +38.0819, listed at 78 +- 15 kpc. At that distance it would move sideways at 640 +- 36 km/s, faster than any model lets a star stay. The rule removes such stars at 3 errors above 533 km/s; it is at 2.94.
Its small line-of-sight speed (+2.5 km/s) and its brightness fit an ordinary dwarf star 2 to 3 kpc away, and a fit with an allowance for wrong stars calls it wrong with a chance of 1.00 (blind repeat). So the row without it is probably nearer the truth, but it is not the rule I froze.
My first run removed it through a slip; the blind repeat found the slip.

**Why neither row should be read as a weight of the Galaxy.**
- The two halves of the sky disagree: the north is cold (0.61 +- 0.07) in every version, the south is not. One settled halo fitted to both gave a gap this large in none of 400 made-up skies (blind repeat).
- At 60 to 80 kpc the same lists give 1.05 +- 0.04 of form B's speed, or 5.3e11 Msun inside 67 kpc. Without the doubtful star 80 to 120 kpc gives 3.5e11 inside 88 kpc. Mass inside a larger ball cannot be smaller. So the outer halo is not settled, or its stars thin out differently from what was assumed.
- If the stars thin out as r^-7.5 beyond 103 kpc, f is 0.976 / 0.937. Gaia DR4's own RR Lyrae are reported to fall faster still there (r^-10 from 100 to 140 kpc, no correction for missed stars stated).
- Taking out the Outer Virgo clump of stars changes nothing (0.750 to 0.754 without the K giant).

**DESI's part.** Of its 82 far stars only 20 are usable: most of the others sit in the Sagittarius stream, whose stars are not a settled halo. Two of the 20 move impossibly fast for their listed distance, so 18 counted. DESI's speed scale is right to 1.4 +- 1.4 km/s.
The older Keck list (arXiv:1710.01276) is 44 +- 6 km/s too low; corrected, no word of FHS1 moves ([check](fhs2_erratum_fhs1.out)).

**Checks.** Made-up stars give back the truth (0.979 +- 0.005 of it, corrected for); four deliberate mistakes are all caught; the blind repeat agrees to 0.002 on the same stars. True values of 0.85 would be told from 1 only four times in ten, so a PASS here is weak.

**What would settle it:** star counts beyond 80 kpc corrected for missed stars, and speeds for far stars in the south.

Files: [stars](fhs2_stars.out), [known answers](fhs2_known.out), [deliberate mistakes](fhs2_MUTATE.out), [blind repeat](BLIND/fhs2_blind.out), [after opening](BLIND/after_opening.out), [first run](first_run_with_slip/fhs2_stars.out). Program: `fhs2.py`.
