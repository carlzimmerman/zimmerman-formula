# SWI1 result: can wrong star masses save the law from the gas-share trend? CANNOT TELL, on canonical and on alt

2026-12-23. **Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. The law is tested on ordinary matter ALONE. Rules: `FROZEN_CRITERIA.md`, committed before any real edge speed was used this way. Second program, blind: `second_program/REPORT.md`.

Each galaxy weighs its own stars by its inner rotation, with the law true. Then the law has to forecast the speed of its last ring. 283 galaxies with measured curves (SPARC 119, fresh 164).

## Words

| | first program | second, blind | **lane** |
|---|---|---|---|
| canonical | CANNOT TELL, FRAGILE | CANNOT TELL, no row changes it | **CANNOT TELL** |
| alt | STAR MASSES DO NOT SAVE THE LAW, FRAGILE | CANNOT TELL, no row changes it | **CANNOT TELL** |

| joined slope with gas share, dex per factor ten | first program | blind |
|---|---|---|
| canonical | -0.045 +- 0.015, put right 0.019 (-2.4 errors) | -0.047 +- 0.026 (-1.8) |
| alt | -0.050 +- 0.015, put right 0.019 (-2.7) | -0.052 +- 0.026 (-2.0) |

The first program joined the samples as if errors shared by both were independent. Put right (`swi1_after3.py`), it says CANNOT TELL on both too.

**The second word, THE EXTRA PULL DOES NOT COUNT THE GAS, came out in both programs and may not be quoted.** The blind program found that the rules contradict themselves: gas weight 1 is the law, the second word shuts it out by 3 errors or more, and the first word does not. The error of f holds near f = 0.1, not at 1. Halos tied to star mass give the same f.

## What was found

- **Letting star masses go free does not take the trend away.** Both programs find it at the size it had before. Star masses planted wrong enough to make all of it are caught by the method (-0.066 with listed stars, -0.003 weighed inside).
- **What stands between this and a verdict is not chance** (0.009) **but two assumed errors:** star sizes wrong in step with gas share, and stars lighter per light at the edge. The second can only deepen the trend. Without both the slope is 4.1 to 4.9 errors from zero.
- **The rules could hardly give another word** (blind program: 11 to 21 per cent). So CANNOT TELL is no finding about the law.

## After the fact, first program only, no word

**Slope and level together** (`swi1_halos.py`, canonical, chance errors). Each model weighs the stars inside with itself true.

| model | slope, SPARC | slope, fresh | level in small galaxies, below 10^9 / to 10^9.75 (SPARC) |
|---|---|---|---|
| law, all ordinary matter | -0.055 +- 0.011 | -0.060 +- 0.016 | -0.024 / -0.025 |
| law, gas without extra pull | +0.007 +- 0.014 | 0.000 +- 0.018 | **+0.071 / +0.045** |
| halos tied to ordinary mass | -0.043 +- 0.012 | -0.053 +- 0.016 | +0.073 / +0.031 |
| halos tied to star mass (lensing) | -0.008 +- 0.013 | -0.007 +- 0.016 | -0.007 / +0.024 |
| the same (Moster) | -0.005 +- 0.014 | -0.006 +- 0.016 | -0.007 / +0.024, but -0.040 above 10^10.4 |

- **Gas counts on the mean, gas beyond the usual does not.** So no single gas weight will do: without extra pull from gas the slope is right and small galaxies turn faster than forecast. Halos tied to star mass do both. The step between the law and those halos, about 0.05, does not hang on where zero lies; which of the two sits at zero does.
- **This is the ordinary picture of halos, nothing new,** and the halo recipes were fitted to star masses by others. It is a lead, not a proof.
- **The age clue of GSP2 fades.** On the 94 fresh curves with a spectrum age's slope beside gas share and size is +0.178 with listed stars and +0.082 +- 0.041 with stars weighed inside; older discs ask for heavier stars. Star masses may well be most of that clue.
- **Star size matters beside gas share** (-0.080 +- 0.024 on SPARC, -0.146 +- 0.020 on fresh; with listed stars -0.091 and -0.026). The law expects none. On fresh it comes in through the inner rings, so sizes or blur may make it.
- **Do star sizes lean with gas share?** 49 galaxies in both SPARC and the atlas: -0.10 +- 0.12 dex per factor ten. Too rough to help.

## What would decide

The star mass at every radius of these same galaxies, from images in two or more colours. That replaces both assumed errors by measured ones. If the slope stays, it would be about 3 errors from zero, or a little more.

## Files

`swi1.py` (plan, check, run, row, word, mutate), `swi1_after.py`, `swi1_after2.py`, `swi1_after3.py`, `swi1_halos.py`, one `.out` each; `DEPARTURES.md`; `second_program/`. Sources: Lelli et al. 2016; Apertif and WALLABY tables and the atlas as in lane GSH1; Moster et al. 2013; Behroozi et al. 2013; Mandelbaum et al. 2016.
