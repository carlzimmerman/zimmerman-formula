# XCS1 FROZEN CRITERIA: at equal starlight, do nearby red galaxies with faster centres shine brighter in X-rays?

2026-12-22. Committed alone, before any program of this lane and before any X-ray brightness was set against a central speed. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. No pull is computed here, so the two footings share one word; they are not pooled, there is nothing to pool.

## Why
KND1 (post hoc): with the stars weighed by the motions inside, the law needs gas round lone red galaxies that climbs with central speed at equal star mass: 0.1, 1.2 and 2.0 star masses at 150, 185 and 216 km/s (canonical). The public X-ray survey is too shallow to stack for that. This is the small version: single nearby galaxies with their own X-ray measurement. **It tests the direction, not the amount:** pointed X-ray light comes mostly from the inner tens of kpc.

## Not blind to
- The literature, from memory: X-ray light of early-type galaxies rises steeply with central speed and with starlight. A climb is expected by most astronomers and by standard cosmology.
- Seen before freezing: counts. An earlier message of this session said about 100 galaxies; that was wrong, the ATLAS3D table on disk holds no central speeds. 46 galaxies have both numbers, 22 of them X-ray detections, the rest upper limits. Range of central speeds seen: 5 to 95 per cent, 67 to 337 km/s.

## Data (on disk, nothing fetched)
- X-ray light L_X, blue starlight L_B, distance, type: O'Sullivan, Forbes and Ponman 2001, table 3. One row per position.
- Central speed v: SDSS spectrum (Wisconsin catalogue, VDISP_MEDIAN, WARNING 0) within 5 arcsec of the listed position and with a redshift distance within 0.35 D + 5 Mpc; where there is none, MaNGA's speed inside the half-light radius (within 8 arcsec).

## Measurement
log L_X = a + b (log L_B - 10.5) + c (log v - 2.3), Gaussian scatter, maximum likelihood; an upper limit counts as the chance to lie below it. Errors: 1000 bootstrap draws of the galaxies, 1 sigma from the 16 to 84 per cent range. **c** is the answer.

**Line.** The law needs far more than a doubling of the gas from 150 to 216 km/s. X-ray light goes as the square of the gas, so even a doubling asks for four times the light: c = log 4 / log(216/150) = **3.8**.

| word | when |
|---|---|
| **CLIMBS AS NEEDED** | c - 2 sigma above 0 and c + 2 sigma above 3.8 |
| **CLIMBS TOO LITTLE** | c - 2 sigma above 0 and c + 2 sigma below 3.8 |
| **DOES NOT CLIMB** | c - 2 sigma not above 0 and c + 2 sigma below 3.8 |
| **CANNOT TELL** | c - 2 sigma not above 0 and c + 2 sigma above 3.8 |

**FRAGILE** if a row changes the word: detections only; light of ordinary X-ray stars taken off (log L = 29.5 + log L_B; what is left below a tenth of the total becomes a limit); a term in log distance; log L_X above 42.5 left out (centres of groups and clusters); type -3 and earlier only; log L_B above 10.0; SDSS speeds only; the one galaxy left out that moves c most.

## Known answers and twins (first)
- KA1: L_X planted at the real L_B, v, scatter 0.5 dex and with the real pattern of limits, for c = 0, 3.8 and 6.6: c comes back within 0.5 on average, 1 sigma errors cover 55 to 80 per cent.
- KA2: the whole table without v gives the published steepness with starlight, b = 2.2 (as remembered) within 0.4.
- KA3: v shuffled among galaxies of like starlight (thirds): mean c zero within 3 errors.
- Twins: share of each word for c = 0 and c = 6.6. If c = 6.6 reads CLIMBS AS NEEDED in fewer than 70 per cent, the test is called WEAK.

## What may be said
- CLIMBS AS NEEDED: the direction the law needs is there in the inner parts. Weak support only, since it was expected without the law and the amount at 200 kpc is not measured.
- TOO LITTLE or DOES NOT CLIMB: trouble for KND1's closing of the red need, unless the outer gas does not follow the inner.
- Galaxies here are not lone; many sit in groups and clusters, where gas belongs to the surroundings. That can fake a climb.

**Second program:** an agent that sees this file and the tables, none of this lane's code or numbers.

**Expected, written now:** CLIMBS AS NEEDED 0.65, CANNOT TELL 0.30, the other two 0.05.

Termination line: XCS1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
