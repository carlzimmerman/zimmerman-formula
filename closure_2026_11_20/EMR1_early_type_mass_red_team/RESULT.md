# EMR1 RESULT: the stellar-mass assumptions remove half to three-quarters of the early-type lensing excess (scratch, untracked, 2026-11-20)

Criteria `FROZEN_CRITERIA.md` sha256 51d06f5b929b2d5f...; written before any number. Output `emr1.out`, `emr1.json`
(`python3 -I emr1.py`, about two minutes). kappa = 1/2 FITTED; not theory closed. Footings never pooled. Adopts nothing.
Nothing here says the data favour the framework. Checks K1, M0, M1, M2 pass on both footings.

**Frozen verdict: MASS ASSUMPTIONS CARRY IT / MASS ASSUMPTIONS CARRY IT (canonical / alt). Read it with the margin:** the
canonical footing passes by 0.004 (1.118 against the 1.122 line), at the heaviest initial mass function in the bracket and at
2 sigma. Against exactly 1.00 the canonical early level at that corner is still 4.1 sigma high, the alt one 2.4 sigma.

## Part A, measured: KiDS masses against GAMA's total-light masses (37,200 matched galaxies, G09 + G23)
GKV minus (LePhare MASS_MED + 0.15), distance-corrected: early +0.095 +- 0.001 dex, late +0.086 +- 0.002 dex, difference
+0.009 +- 0.002. The two fields agree (early +0.097 / +0.091, late +0.081 / +0.092). The offset is common to both types: it
is a mass-scale difference between two teams' catalogues, not a type effect. For host-free lenses alone it reads early
+0.083 +- 0.004, late +0.026 +- 0.008 (415 galaxies); the frozen primary is the all-matched value.

## Part B, the stack under changed masses (host-free, bins 1-14, errors x 1.25)

| case | early, canonical | early, alt | late, canonical | late, alt |
|---|---|---|---|---|
| B0 as catalogued | 1.766 +- 0.079 | 1.611 +- 0.072 | 1.270 +- 0.259 | 1.161 +- 0.236 |
| B1 GAMA mass scale (both types) | 1.598 +- 0.071 | 1.459 +- 0.065 | 1.163 +- 0.237 | 1.063 +- 0.216 |
| B1 + 0.10 dex in early types | 1.434 +- 0.064 | 1.310 +- 0.058 | | |
| B1 + 0.15 dex | 1.357 +- 0.061 | 1.240 +- 0.055 | | |
| B1 + 0.20 dex | 1.284 +- 0.057 | 1.173 +- 0.052 | | |
| B1 + 0.24 dex (Salpeter-like) | 1.227 +- 0.055 | 1.121 +- 0.050 | | |

- Fraction of the early log-excess removed: 0.46 / 0.55 at +0.15 dex, 0.64 / 0.76 at +0.24 dex. Shape stays acceptable
  (chi2 10.7 to 12.0 for 13).
- Early against late after the shifts: 1.11 sigma apart at +0.10 dex, 0.80 at +0.15, 0.26 at +0.24. The late level is
  poorly measured, so the two types cannot be told apart once the early shift is 0.10 dex or more.
- By region, early, canonical: KiDS-S 1.611 -> 1.122 +- 0.072 at B1 + 0.24; KiDS-N 2.001 -> 1.395 +- 0.086. The regional
  split is untouched by a mass shift and stays unexplained.

## Part C, what the data would need on top of the GAMA scale
To bring the early level to 1.122: +0.319 dex canonical (+0.279 to +0.356), +0.240 dex alt (+0.199 to +0.278). To equal the
late level: +0.287 dex (+0.12 to +0.48). The literature bracket for a heavier initial mass function is up to about +0.24.

## Reading
Two data-team assumptions sit under the "early types read 1.6-1.8 times the law" row: the mass scale (measured here:
0.09 dex below GAMA's, both types) and a universal initial mass function (bracketed, not measured). Together they take the
early level to 1.36-1.43 / 1.24-1.31 at the middle of the bracket and 1.23 / 1.12 at its top. So the excess is not
removed on the canonical footing unless early types of this mass carry a Salpeter-like function and the comparison is made
at 2 sigma; on the alt footing a Salpeter-like function is enough. Late types move from 1.27 / 1.16 to 1.16 / 1.06.

## Assumptions leaned on, and limits
GKV masses differ from LePhare's in stellar-population method as well as in total light, so Part A is a difference
between catalogues, not a calibration to truth. The initial-mass-function bracket is from the literature and its mass
dependence is not modelled; +0.24 for galaxies of median log M_b 10.9 is the top of what is argued. The sealed LTP1
prediction is frozen on the KiDS anchor and is not changed (the GAMA scale would lower its late-type reading by 3-8 %,
inside its window). Not run: the measured-redshift subsample, an IMF-free route (dynamics or two-ring lenses).
