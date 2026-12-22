# SYN21 frozen criteria: does the peaks law's disc pull repeat on 616 discs outside SPARC?

2026-12-22. Committed alone, before this law is compared with any speed of these galaxies.
Information only. Adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt a0 are graded apart, never pooled.

## Why

SYN20's law (the galaxy law once per peak of the smoothed matter, weight = the determinant of the peak's curvature) has its own disc pull, with no constant for discs.
In SPARC, looked at after SYN20's frozen rows, it beats the round relation in SHO39's judge: 63.4 in 2 ln L on 111 clean discs (3.2 errors), and the size of its disc effect
left free is +1.17 +- 0.18 (0 = round relation, 1 = this law): A half +0.94 +- 0.17, B half +1.52 +- 0.34, galaxies without a stated beam +0.62 +- 0.27.
SPARC has been searched by about 440 equations before. This law was not among them and was written down before its first disc number, but the galaxies are not fresh. PROBES-I is.

## What is known beforehand about these galaxies (SHO41)

The fit there leaned past the round relation, away from the action's field: size of the action's field -1.00 +- 0.31 with the stars' weight held, -0.00 +- 0.26 with it free by 0.1 dex.
SHO41 calls the stars' profile the limit and the galaxies spent for its own questions. This law's disc effect is about a third to a half of the action's. So the test is weak, and with the
stars held this law may well lose. That is known now and is no excuse later.

## The test

SHO41's sample (663 locked, 616 usable), fit, noise, priors and versions, all unchanged (`p41_fit.py`, `p41_laws.py`). Only the table T = ln(pull / round relation) of the law called
"action" there is replaced by this law's, on the same 3 star scales, 4 values of a0 and 60 radii, from the same matter (`p41_field.py`: stars, colours, gas ring, heights). No size cut L.
Numbers: P = size of this law's disc effect left free; G = gain of this law at full strength over the round relation in -2 ln L, with its error from the scatter between galaxies; H = its gain over the
action's own field (SHO41's stored table), same rules.

Versions (a0 free unless said): **V1** as frozen in SHO41; **V2** the common star scale free by 0.1 dex. Beside them: canonical and alt a0, each with the star scale free; second noise setting.

Before the one run on real speeds: simulated speeds with the truth set to this law, to the round relation and to the action's field, 8 copies each, V1. They give the power and are committed first.

## Words (V1 and V2 each; the lane's word is the worse of the two)

- **REPEATS**: P is at least 2 errors above 0 and within 2 errors of 1.
- **AGAINST IT**: P is at least 2 errors below 1 and G <= -2 errors.
- **CANNOT TELL**: everything else.
- H is reported with the same thresholds and decides nothing.
- If the simulated copies with this law true give REPEATS in less than half of the cases, the lane carries **WEAK TEST** whatever the word.
- FRAGILE if a version beside changes the word.

Expected before any number: CANNOT TELL 0.55, AGAINST IT 0.35, REPEATS 0.10.
