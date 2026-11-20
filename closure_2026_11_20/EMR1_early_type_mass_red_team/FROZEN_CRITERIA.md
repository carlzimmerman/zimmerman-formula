# EMR1 FROZEN CRITERIA: how much of the early-type lensing excess can the stellar-mass assumptions remove? (2026-11-20, scratch, untracked)

Written before any EMR1 number is computed. kappa = 1/2 FITTED; not theory closed. Footings never pooled. Adopts nothing.
Nothing here says the data favour the framework. No LCDM-calibrated input anywhere.

## Seen before freezing
SLS1-SLS4 and the lead's checks: host-free early 1.766 +- 0.063, late 1.270 +- 0.207 (canonical, bins 1-14, jackknife,
read x 1.25); measured-redshift sorting leaves the early level at about 1.6 and the late level at about 0.85. Lane CAG6
(another session, 2026-11-20) states that a Chabrier-to-Salpeter shift removes 0.13 of the early types' 0.24 dex contrast;
EMR1 does not re-derive that by scaling but recomputes the stack, and adds a measured mass-scale comparison CAG6 did not
make. No GKV-minus-LePhare mass difference has been computed or seen.

## Part A: a measured mass-scale check (data on disk, no shear)
GAMA DR4 GKV stellar masses (total-flux photometry, Chabrier-type IMF; G09 from the 2026-10-21 fetch, G23 from the
2026-11-20 fetch) matched within 1 arcsec to KiDS-bright. Sample: GKV logmstar > 8, 0.1 <= z_spec <= 0.5,
|z_phot - z_spec| <= 0.05, catalogue log M* (LePhare MASS_MED + 0.15) in [10.2, 11.2]. Statistic: D = GKV logmstar -
(MASS_MED + 0.15), median and bootstrap error (2,000 resamples, seed 20261120), by type (u - r <= 2.0 late, > 2.0 early),
by field (G09, G23), raw and after putting the LePhare mass at the measured redshift (+ 2 log10[D_L(z_spec) /
D_L(z_phot)]); the distance-corrected, both-fields value is primary. Also for W10 lenses only and host-free lenses only.
The quantity of interest is D_early and D_late and their difference; a common offset moves both types.

## Part B: the stack under changed masses (same data, same cells)
Each lens's cells keep their physical radii (set by the catalogued M_b); only the law's prediction changes, computed with
M_b' = M* x 10^shift + M_gas, where M_gas = M_b - M* is held at its catalogued value (a different stellar mass-to-light
ratio does not change the gas). Statistic as in LTP1: host-free lenses, bins 1-14, 50-patch jackknife, Hartlap, one
amplitude, errors read x 1.25. Cases:
- B0: no shift (must reproduce 1.766 / 1.270 canonical and 1.611 / 1.161 alt to 0.001).
- B1: the measured Part A shifts, D_early on early types and D_late on late types.
- B2: B1 plus a heavier initial mass function in early types only: +0.10, +0.15, +0.20, +0.24 dex. Bracket from the
  literature, not re-derived here: Salpeter minus Chabrier is about +0.22 to +0.25 dex; dynamical and lensing studies find
  Salpeter-like values for the most massive early types and smaller shifts at lower dispersion (Treu et al. 2010;
  Cappellari et al. 2012; Conroy & van Dokkum 2012). The lenses here have median log M_b about 10.9, so +0.24 is the upper
  bracket and +0.10 to +0.15 the middle.
- KiDS-N and KiDS-S separately for B0, B1 and B2 at +0.24 (the regional split is unexplained; report it, do not hide it).

## Part C: the shift the data would need
The stellar-mass shift (dex, early types, on top of B1) at which the early amplitude equals (i) 1.122, the top of LTP1's
window, and (ii) the late-type amplitude under B1. Found by bisection on the recomputed stack; errors from moving the
early amplitude by +- 1 sigma (x 1.25).

## Verdict, per footing (early types, host-free)
Let A24 = the early amplitude under B1 plus +0.24 dex, s24 its error (x 1.25), and f = fraction of log A_E (B0) removed.
- MASS ASSUMPTIONS CARRY IT: A24 - 2 s24 <= 1.122 (the corrected level reaches the law's window at 2 sigma).
- CARRY PART: not the above, and f >= 0.20 at +0.24 dex. State f at +0.15 and +0.24.
- DO NOT CARRY IT: f < 0.20 at +0.24 dex.
The measured Part A shift is applied as found, whatever its sign.

## Checks that the lane has teeth
- M0: B0 reproduces the four known amplitudes. M1: a +0.20 dex shift applied to ALL lenses must lower every amplitude,
  by a factor between 10^-0.10 (deep regime) and 1. M2: a -0.20 dex shift must raise them.
- K1: the gas mass recovered as M_b - M* must equal the record's gas formula M* x 10^(-0.69 log M* + 6.63) to 1e-6.

## Not claimed
An initial mass function cannot be measured here; Part B2 is a bracket. A pass would say the early-type excess is within
the stated mass assumptions, not that the law is confirmed. Late types and the sealed LTP1 prediction are untouched.
