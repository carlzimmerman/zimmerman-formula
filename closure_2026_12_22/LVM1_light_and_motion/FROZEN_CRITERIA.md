# LVM1 FROZEN CRITERIA: does light feel the extra pull round galaxies as strongly as moving companions do?

2026-12-22. Committed alone, before any script of this lane and before any shear round its hosts was computed. TEST lane, information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2), never pooled.

## Why
Every theory on this record takes for granted that light and matter fall in the same extra pull at 50 to 300 kpc from a galaxy. The record has bounds on theory (ARA4: a law of inertia bends light by the ordinary matter only) but no measurement: no lane set lensing against speeds round the same kind of galaxy.
Star masses, gas and the size of a0 drop out: both sides see the same extra pull, whatever makes it. So this is a test of the kind of law, not of its amount.

## Known before
RBS1 (speeds): lone red hosts need N 2.68 / 2.25 star masses, blue 1.05 / 0.88 with one number slope; with the measured number profile 3.08 / 2.59 and 1.28 / 1.07. RGX1 (lensing, other lenses, photometric redshifts, lonelier half): red 2.75 [1.81, 3.99] / 2.40, blue about 0.9. So rough agreement was already visible, with lensing errors of 40 per cent in N. LSI1 found almost no signal beyond 0.5 Mpc round lone DESI galaxies; inside 0.45 Mpc it agreed with form B.
Not seen: any shear round RBS1's kind of host.

## Hosts
RBS1's lone hosts: DESI DR1, measured redshift, LOGMSTAR 10.9 to 11.3, no measured galaxy within 1 mag (or brighter) inside 1 Mpc and 1500 km/s, no unmeasured one that bright inside 300 kpc. Red = QUIESCENT 1.
- **Motion:** RBS1's pairs as they are, z 0.02 to 0.16, all of DESI; N from `rbs1_profile.py` (measured number profile, isotropic, no outside pull), its 200 draws.
- **Light:** hosts of the same rule on KiDS-Legacy north, z 0.05 to 0.25, and apparent r < 18.5 so that a neighbour one magnitude fainter would be seen. Each colour weighted to the star-mass histogram (0.05 dex) of RBS1's hosts of that colour.

## Measure
Shear as in FSK1 (KiDS-Legacy, Z_B > z + 0.2, rings 60 to 100, 100 to 160, 160 to 250 kpc, randoms off, 20 patches), times LSC1's calibration factor for redshift distributions and shear bias (1.01 to 1.06 at these redshifts).
For each colour: D1 = the law's signal for the N that the speeds give, D0 = the same N as a bare Newtonian mass. **f = (D - D0) / (D1 - D0)**, the share of the extra pull that light feels: 1 if light and matter feel the same, 0 if light feels only Newton's pull. Least squares over the three rings; error from the shear jackknife and the draws of N together. One f for both colours by inverse variance.

## Words, per footing, on the joint f
- **LIGHT FEELS IT TOO:** f - 2 sigma > 0.5 and 1 inside f +- 2 sigma.
- **LIGHT FEELS LESS:** f + 2 sigma < 1. **LIGHT FEELS MORE:** f - 2 sigma > 1.
- **CANNOT TELL** otherwise.
- **FRAGILE** if a stress row changes the word; NOT EVALUABLE if a known answer or a twin fails.

## Known answers and twins
KA1 planted N = 1 signal comes back as f = 1 within 0.01 when N = 1 is assumed. KA2 cross shear p > 0.001 for each colour. KA3 star masses shifted by 0.15 dex on both sides move f by less than 0.05 (they must drop out). **Twins** from the real cross shear and errors: truth f = 1 must read LIGHT FEELS IT TOO, and truth f = 0 must read LIGHT FEELS LESS, each more often than any other word; the shares are printed as power before the unsealing.

## Stress rows
N from one number slope; companions' orbits beta -0.25 and +0.25; two-body force under the law; no calibration factor; sources Z_B > z + 0.3; hosts z 0.05 to 0.16 only; hosts with at least one companion only (z below 0.16); each ring left out; pairs instead of hosts weighted on the motion side.

## Reported, no word
f for each colour; the same ratio in a halo reading (stars and an NFW halo fitted to the speeds in RBS1's A1); hosts only brightest within 1 Mpc; old and fresh sky apart.

## Blind repeat
A separate agent with its own code, given this file and the catalogues only, does the light side and f with N handed to it.

## Expectation, written now
LIGHT FEELS IT TOO 0.55, CANNOT TELL 0.35, LESS 0.05, MORE 0.05.

## What may be said
FEELS IT TOO: round lone galaxies the extra pull bends light as much as it moves companions, within the error. That closes laws in which only matter in motion feels it. Standard cosmology expects the same, so it does not favour the law. Lensing against satellite speeds is an old test elsewhere (it has often found speeds giving more mass than lensing); new here are the reading as a share f and the use of one selection rule.
