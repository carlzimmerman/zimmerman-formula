# GSH1 blind repeat

**Lane word, both footings: GAS SHARE MATTERS, THE LAW BREAKS [FRAGILE].** Only just: z = -3.2 canonical, -3.4 alt, against a line at 3. Not CONTESTED.

I saw no result of the first program. 8,564 discs (rules: 8,523).

## Models (beta in dex per factor ten in gas over stars)

| model | beta | error | z | word | beside the law |
|---|---|---|---|---|---|
| law, canonical | -0.073 | 0.023 | -3.2 | BREAKS | |
| law, alt | -0.075 | 0.022 | -3.4 | BREAKS | |
| count | -0.091 | 0.022 | -4.2 | BREAKS | LEVEL |
| Moster | -0.026 | 0.018 | -1.4 | HOLDS | LEVEL canonical (z^2 lower by 8.3), NEARER alt (9.3) |
| Behroozi | -0.033 | 0.018 | -1.8 | HOLDS | LEVEL (7.1, 8.1) |
| lensing | -0.026 | 0.019 | -1.4 | HOLDS | LEVEL canonical (8.5), NEARER alt (9.4) |
| Simba, above 10^9.5 | -0.006 | 0.021 | -0.3 | HOLDS | NEARER (10.5, 11.5) |
| UniverseMachine, above 10^9.5 | -0.044 | 0.019 | -2.3 | STRAINED | LEVEL |

Chance is only 0.0035. The error is shared systematics: star scale 0.015, star-mass error 0.011, gas scale 0.009, lean 0.009.

**The law's median miss, gas-poor / middle / gas-rich third:** canonical -0.012 / -0.035 / -0.067; alt -0.029 / -0.053 / -0.086. The fall is smooth over ten bins of gas share.

**Pipeline test:** planted 0 comes back as -0.0001, planted -0.1 as -0.0985. If the true star-mass error is 0.20 instead of 0.12, planted 0 reads +0.020, so larger errors hide the trend, they do not make it.

## Resolved check

115 SPARC and 75 Apertif galaxies: beta -0.008 +- 0.031 canonical, -0.010 +- 0.031 alt. Within 2 errors of zero, but only 1.7 joint errors from the new sample. It neither confirms nor contests. With all Apertif tilts from 40 to 80 (291 galaxies): -0.032 +- 0.024 (chance only).

## Variants

**Six turn the law to STRAINED on both footings** (z canonical / alt): x1 neighbours kept (-2.7 / -2.9), x4 z light (-2.7 / -2.8), x5 ring 0.7 (-2.4 / -2.6), x7 W20 (-2.8 / -2.9), x9 above 10^10.25 (-2.8 / -2.9), x11 lean not applied (-2.2 / -2.4). The other ten keep BREAKS (-3.2 to -4.0), ALFALFA's discs included (-0.081, z -3.2). None gives HOLDS.

## Strongest objections, in order (all after the fact)

1. **The lean of the width rule.** I rebuilt the calibration. My lean is -0.004 +- 0.004 (all, gas tilts), -0.002 +- 0.006 (the listed galaxies), -0.015 +- 0.010 (atlas tilts), -0.022 +- 0.008 (tilts that agree, atlas tilt). The given -0.026 is at the steep end. With my rule: beta -0.053 / -0.055, about 2.4 errors, LEANS. I could not reproduce the 128-galaxy selection.
2. **Distance.** The law's miss also grows with distance, -0.07 dex per factor ten, and distant discs are gas-richer. No model asks for that. With an own level per distance step: beta -0.052 / -0.054, about 2.3 to 2.4 errors, LEANS. Cause not found; K-corrections and width/(1+z) do not remove it. In ALFALFA the same step changes little (-0.081 to -0.076).
3. **Star mass per light that falls with gas share.** Zero needs -0.42 dex per factor ten; HOLDS needs -0.13; mere loss of BREAKS only -0.02. SDSS masses on ALFALFA discs differ from ours by -0.08 (Taylor) or +0.01 (McGaugh). So: big enough to change the word, far too small to remove the trend. At -0.08: beta -0.054. A star scale raised for all needs +0.52 dex for zero, +0.2 for HOLDS.
4. **1 to 3 together** give -0.012 / -0.015: the law would HOLD. Each is possible, all three at full size is a choice in the law's favour.
5. **Molecular gas: too small.** The usual amount (about a tenth of star mass; my recollection of published surveys, not a table here) gives -0.068, or no change if it follows atomic gas. Ten times the usual still leaves -0.037.

**Not big enough:** hydrogen selection (law true comes back as +0.002), turbulence (under 0.001), helium 1.40 (-0.076), tilt (45-55: -0.076, 72-80: -0.079; atlas and gas tilts differ by 0.003 dex per factor ten in gas share), direct-sum flux.

**What hides the trend:** dropping gas shares far off the usual (2 per cent, likely wrong matches) gives -0.085; width/(1+z) -0.079; star-mass error 0.20 gives -0.103.

**Not one trend:** -0.071 for g-r below 0.5, -0.012 +- 0.008 above 0.7; by star density third -0.085, -0.056, -0.027. The trend lives in blue discs with few stars per area.

**Confusion** was tested only by the neighbour cut (x1) and by close matches with known redshift (-0.072, unchanged).

## Choices left open by the rules

- Match: 1.5 arcmin, 500 km/s; atlas galaxies without redshift accepted (18 per cent).
- Neighbours without redshift count as neighbours. Chosen because it lands on the stated count; with known redshifts only there are 9,076 discs, not graded.
- Axis ratio to tilt with thickness 0.2; FASHI's own distances and masses.
- Density by a smooth kernel over the sample before the mass cut; galaxies sorted by moved mass.
- Slope 0.928 kept when the lean is applied.
- Moster and Behroozi: mean of log halo mass; lensing joined with a step at 10^10.24.
- Resolved check: 75 Apertif galaxies pass my cuts, not 77; masses shrunk with a two-dimensional Gaussian.
- x15: turbulence out in quadrature, rule refitted. x13: early types out by the atlas's type.
- Simba's halo-mass freedom passed on at two thirds to the inner dark mass.

## How sure

- That gas-rich discs fall below the law at equal mass in this sample: very sure (20 chance errors, in every split but the red discs, and in ALFALFA).
- That it is gravity and not calibration at the 3-error level: not sure, about even. My reading is a lean of 2.3 to 3.4 errors; BREAKS is what the frozen rules give, by a hair.
- That halos tied to star mass do better: the direction is clear, the word NEARER hangs on tenths of z^2.

## Addendum after hand-back (2026-12-22)

The coordinator pointed to one Apertif galaxy in my resolved check, AHCJ021623.5+320013, with log star mass 4.13. The atlas match is right (UGC 1750, 0.06 arcmin, same redshift), but its isophotal magnitudes are broken: g 21.95 and r 24.45, against 15.05 and 14.55 in total light. **It does not belong in the fit with that star mass**; total light gives 10.35 and a gas share of +0.64, inside the usual range. It alone had moved the resolved beta by 0.04. Error = chance and the shared scales.

| galaxies | canonical | alt |
|---|---|---|
| SPARC (115, never held it) | -0.033 +- 0.028 | -0.036 +- 0.027 |
| Apertif with it (75) | +0.012 +- 0.041 | +0.012 +- 0.041 |
| Apertif without it (74) | -0.087 +- 0.038 | -0.089 +- 0.038 |
| both with it (190) | -0.008 +- 0.031 | -0.010 +- 0.031 |
| **both without it (189)** | **-0.047 +- 0.025** | **-0.049 +- 0.025** |
| both, its star mass from total light (190) | -0.044 +- 0.025 | -0.045 +- 0.025 |

This replaces the resolved numbers above. The resolved speeds now point the same way as the new sample (0.8 joint errors apart) and lie 1.9 / 2.0 errors from zero. Still not CONTESTED; the lane word does not change. No other galaxy of the 75 has isophotal and total star light more than 0.4 dex apart. My rebuilt width rule: the galaxy was in the "all" fit only, not among the listed ids; without it the lean is -0.002 +- 0.006, so objection 1 stands.

**Main sample:** the same fault can matter only a little and hides the trend: dropping the 27 discs with broken light (3 of them with gas shares beyond 1.5 dex) moves beta from -0.073 to -0.075 (alt -0.075 to -0.077). Only 8 of the 256 discs beyond 0.8 dex show it, so "likely wrong matches" above was not justified; most of what the -0.085 cut drops are not broken light.
