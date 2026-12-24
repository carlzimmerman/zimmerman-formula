# CIG1 result: with CIGALE's star masses blue and red lone galaxies bend light with one a0 (1.51 and 1.44e-10), FRAGILE. It hangs on which star masses are right for blue galaxies, and other masses do not agree on that

2026-12-23. Criteria d57fa8ca7c and amendment A1 f5eeacf8ea, each alone and before any CIGALE mass was on disk; programs cb34c86957 (blind) and ce3cc8ea7c; reading b312f5df02, stored before anything after the fact. **TEST lane. Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. "Cold" means cold dark energy, never a particle.

**CORRECTED 2026-12-24 (lane CIG2, `../../closure_2026_12_24/CIG2_light_on_weighed_stars/RESULT.md`).** One line below, after the fact and without a vote, was wrong: weighed galaxies do NOT side with the old masses. They had been picked by their weighed mass and still held their dark part. Picked as the lenses are, with that part taken off, they treat blue against red as CIGALE does (-0.02 +- 0.06 dex) and not as the old masses do (+0.22 +- 0.06). CIG2 also finds both catalogues too light in total, CIGALE by a factor of about 2.4 in both colours; on weighed stars the light asks for an a0 near 0.6e-10, not 1.5. No word of this page changes.

## Answer

| 60 to 300 kpc, both skies, a0 in 1e-10 m/s^2 | blue, 20,229 lenses | red, 50,070 lenses | red less blue, dex |
|---|---|---|---|
| **CIGALE masses, gas as in Mistele et al. 2024** | **1.51 (1.21 to 1.89)** | **1.44 (1.28 to 1.61)** | **-0.02 +- 0.10** |
| the same, red star masses x 1.4 | 1.51 | 0.88 (0.78 to 0.98) | -0.24 +- 0.10 |
| old masses (FastSpecFit), same lenses, same gas | 0.82 (0.65 to 1.03) | 1.40 (1.25 to 1.57) | +0.23 +- 0.11 |

Every a0 goes x 0.79 to 1.26 for +- 0.1 dex of star mass. The blind second program gives the same words and the same numbers to 0.01.

## Words (the same in both programs)

| question | word | FRAGILE through |
|---|---|---|
| Q1 blue against canonical 0.936 | **BETWEEN** (2.1 errors) | 5 rows, 3 of them to AGREES, 2 to OFF |
| Q1 blue against alt 1.131 | **AGREES** | 3 rows |
| Q1 blue against SPARC 1.20 | **AGREES** | 2 rows |
| Q2 one a0 for both colours, red masses as catalogued | **ONE a0 FOR BOTH** | 1 row, the half of the lenses with the lower CHI2 |
| Q2, red masses x 1.4 | **CANNOT TELL** (2.3 errors, red needs less) | 6 rows |

The light does not choose between alt and SPARC. Both sets of masses fit in shape (chance 0.63 and 0.28), but the shape test cannot see wrong masses and is no support.

## What changed, and can it be trusted?

**The whole change is in the blue masses.** On these lenses CIGALE puts blue galaxies 0.25 dex below the old masses and red ones at the same place (+0.01). Blue's a0 rises by 0.27 dex, red's by 0.01. After the fact, no vote (`cig1_after_masses.out`, `cig1_after_a0.out`):

1. **Part of it is how the lenses were picked.** They were picked by the old mass, which favours galaxies whose old mass is scattered high. Picked evenly by both masses, blue galaxies of 10.6 to 11.7 are 0.15 to 0.18 dex lighter in CIGALE and red ones 0.06 heavier. So roughly 0.1 of the 0.25 is the picking, which the new masses rightly take out as far as the two errors are independent; the rest is a real difference between the two scales.
2. **Other star masses do not agree on who is right.** Read blue against red, since zero points differ:

| blue less red, dex (0: this scale treats the colours as the other does) | against the old masses | against CIGALE |
|---|---|---|
| GAMA, 642 and 1,662 of our lenses | -0.22 | **+0.04** |
| Wisconsin, 4,631 and 12,707 of our lenses | -0.09 | +0.17 |
| weighed galaxies (MaNGA), 184 and 420, not our lenses: **WRONG, see the correction above** | ~~+0.01~~ -0.22 | ~~+0.19~~ +0.02 |

   GAMA sides with CIGALE, ~~weighed galaxies with the old masses~~ (corrected: weighed galaxies too), Wisconsin lies between. The weighed masses hold the dark matter inside a half-light radius; if blue galaxies have more of it there, they would look too light in CIGALE without being so. So this is no proof against CIGALE.
3. **The height of a0 moves by a factor of two with the star masses.** On the lenses with a Wisconsin mass: blue 1.43 with CIGALE, 0.76 with the old, 0.65 with Wisconsin; red 1.34, 1.31, 0.78. All three marks lie inside that spread.
4. **The FRAGILE row is not about masses.** Blue lenses in the lower half of CHI2 give 2.50, in the upper half 0.72, 2.3 errors apart; on the old masses the same gap (1.34 and 0.39). Chance, or something about the galaxies that the lane does not know.

## What it means

- **"Red galaxies need more than twice the star mass that blue ones do" (WFI7: 2.4 against 1.0) is not safe as a strike against the law.** With another published set of star masses and the usual gas it is gone. It is not refuted either: with red masses x 1.4, or with the old blue masses, the two colours part by about 2.3 and 2.2 errors, in opposite directions.
- **No win for the law.** Ordinary halos matched to a galaxy's spin give nearly the same light inside 300 kpc (LSP1), and beyond it lone galaxies' light falls short of the law run on to 1 Mpc (WLS1). Neither is touched here.
- **No choice of a0.** Canonical lies 2.1 errors below blue with CIGALE and above it with Wisconsin. Star masses would have to be known to 0.05 dex.
- **What would settle it:** star masses of blue galaxies of 10.6 to 11.2 good to 0.05 dex against red ones. DESI's later releases bring more lenses, not that.

## Checks and limits

- Catalogue: size and sha256 as published; 1,760,045 galaxies kept; 96.2 per cent of blue and 92.6 of red lenses matched.
- Planted light back within 0.00003 dex; cross shear zero (blue +0.07 +- 0.11, red +0.03 +- 0.05); star masses the law needs on the old masses 1.16 and 2.45, as WFI7. The blind program recounted 3,000 lenses from the raw shapes: the same 1,667,821 pairs.
- **One check failed and stays failed:** blue planted 0.3 dex low is not called OFF. Q1 cannot rule out an a0 for blue 0.3 dex below a mark.
- The first program's line for check (c) was loosened after its numbers were seen (its DEPARTURES.md, P2); amendment A1 then set the line for both.
- The blind program refused the masses at first because the handover script had put a label into the file. The label was removed from the script; the blind program ran as committed.
- Not blind: the light of these lenses had been read by colour in WFI7 and WFI21. KiDS alone and DECADE alone have no power for blue.
- Errors the two sets of star masses share (same images, same redshift, same star mix) are not seen.

Files: `cig1_final.out`, `blind_second_program/b_run_final.out` (all rows), `cig1_checks.out`, `cig1_after_*.out`, `AMENDMENT_A1.md`, `DEPARTURES.md`. Masses: DESI DR1 CIGALE catalogue v1.2. Gas: [2310.15248](https://arxiv.org/abs/2310.15248).

Termination line: CIG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
