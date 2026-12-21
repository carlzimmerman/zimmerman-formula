# CEH1 AMENDMENT A1 (2026-12-21, after the first full run, before any number below exists)

## What the first run showed (`ceh1.py`, seen)
- E = +14.4 km/s over canonical, +7.8 over alt. Same places: G = +3.1 +- 3.7 +- 3.8 (no significant gap). Both longitude halves agree in OUT (+0.2 +- 1.0) and disagree at 9.5 kpc.
- T1: b rises from 0.98 near the Sun to 1.14 at 17 kpc. (parallax - Z) - 1/d is about +8 to +11 microarcsec in every outer bin: the pattern of a constant parallax offset as much as of a distance error.
- **KA2 failed** (1.0 km/s in one bin): `cep_table` also drops stars beyond 100 kpc, which OCR1C's CLEAN did not. The check is now run on the CLEAN-only table; the
  analysis keeps the extra cut (those stars are not in the disc). Nothing else changes.

## Second stage: distance error or parallax zero point?
- **A1.1 Clouds.** OCR1's Cepheids in the Large and Small Magellanic Clouds (12 and 7 degree fields, distances 49.6 and 62.4 kpc, photometric distance 30 to 100 kpc, ruwe < 1.4).
  c_LMC, c_SMC = weighted mean of (parallax - Z) minus 1/D. Their magnitudes overlap the outer disc Cepheids; their colours do not. Error: statistics and 0.003 mas for small-scale sky variations.
- **A1.2 Two-parameter fit.** parallax - Z = b / d + c over all disc Cepheids (4 to 18 kpc, 5-sigma clip). Also in thirds of BP - RP.
- **A1.3 Distances from motion alone.** Scale k on all OUT Cepheid distances, chosen by maximum likelihood of proper motions and radial velocities together with V, vR, vz and s free in each R bin (Jacobian -2 ln k per
  star). No parallax enters. Error: likelihood width and 100 bootstraps; systematic from fitting each longitude half alone (half their difference).
- **Reading.** ZERO POINT if c (A1.1 LMC and A1.2) is >= +0.005 mas at >= 2 sigma and k (A1.3) is within 2 sigma of 1: the distances stand and T1 removes nothing. DISTANCE if k <= 0.96 at >= 2 sigma and c_LMC is within 2 sigma of 0.
  Otherwise UNRESOLVED, and E is quoted as a range.
- **A1.4 Map (information).** V_c of both tracers in OUT by 20 degrees of azimuth.
Known answer: k = 1.08 planted (distances divided by 1.08 before the fit) must move the result by 1.08 within 1 %.
