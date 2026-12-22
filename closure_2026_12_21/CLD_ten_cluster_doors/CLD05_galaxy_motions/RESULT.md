# CLD05 RESULT: the motions of the galaxies also make eRASS1's clusters heavier than form B says, by about what HSC's lensing says; the scale of the method is not known well enough to lean on it

Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings printed side by side (identical here), never pooled. Not blind to the lensing rows; PLAN.md was hashed before any velocity width of a real cluster was computed.

## Words (frozen lines, all errors counted)

| | h 0.672 | h 0.686 | word |
|---|---|---|---|
| form B, level at lg M_b 13.7 | **+0.189 +- 0.077** | **+0.201 +- 0.079** | **SIDES WITH HSC [FRAGILE]** |
| form B, trend per dex of baryon mass | -0.10 +- 0.09 | -0.10 +- 0.09 | **UNDECIDED** |
| standard cosmology (fixed 10 % loss), level | +0.105 +- 0.077 | +0.121 +- 0.078 | UNDECIDED |
| standard cosmology, trend | -0.10 +- 0.08 | -0.09 +- 0.08 | UNDECIDED |

Level = lg(mass from galaxy motions / predicted mass). 413 clusters and 10,165 galaxies carry the form B result. The level's error is statistics 0.032, velocity bias 0.063 (5 %), mock correction 0.03. A negative trend means light clusters are the more under-predicted ones.

**Why FRAGILE.** The same code on 21 well-studied clusters (X-COP, LoCuSS, CCCP) reads +0.096 +- 0.059 above their hydrostatic or lensing masses. That is within its error, so the known answer passes, but it leans the same way.
Taken as the zero point, it leaves eRASS1 at +0.09 +- 0.07: UNDECIDED. Compared like for like in form B (velocity bias drops out), eRASS1 minus pointed is +0.105 +- 0.081. HSC against the pointed rows would need about +0.17, KiDS and the pointed rows alone about 0 to 0.1: neither is excluded.

## By mass (form B canonical, h 0.672, mock-corrected; error is statistics only, all bins share a further 0.07)

| lg M_b | 12.65 | 12.98 | 13.26 | 13.54 | 13.88 |
|---|---|---|---|---|---|
| clusters | 19 | 63 | 163 | 132 | 36 |
| form B | +0.28 +- 0.10 | +0.21 +- 0.05 | +0.27 +- 0.03 | +0.23 +- 0.03 | +0.19 +- 0.08 |
| standard cosmology | +0.13 +- 0.08 | +0.18 +- 0.05 | +0.16 +- 0.03 | +0.16 +- 0.04 | +0.04 +- 0.07 |

- At lg M_b 13.3 form B reads +0.27, the same as eFEDS there (+0.27) and far from XXL (-0.03). With the pointed clusters as zero point it is about +0.17 +- 0.07.
- Every version of the trend is negative, none reaches 3 sigma: -0.10 (gas mass), -0.15 (inner 0.6 of R200c), -0.13 (gas errors below 0.07 dex), **-0.20 +- 0.07 with clusters ordered by X-ray luminosity**. The second ordering shares its photons with the gas mass, so it is not fully independent.
- Standard cosmology with a fixed 10 % loss is about 0.08 dex closer to the data than form B: its halos hold more mass per baryon inside R200c (10.2 against 8). It leans the same way. Neither is excluded; this is not evidence against either.

## What was done

- eRASS1 clusters at z 0.03 to 0.25 (PCONT < 0.5, gas error < 0.15 dex, redshift coverage judged outside the cluster; no cut on the number of members). Galaxies from DESI DR1 (measured redshifts only) and SDSS DR17, 0.1 to 1 of the predicted R200c.
- The SDSS files were made by the query class GALAXY, zWarning 0, z < 0.2 (0.6 in the KiDS boxes); they are not used where that limit would cut the window. DESI flag 0 agrees with SDSS within 300 km/s for 99.9 % of 127,610 galaxies; flags above 0 for only half, so they are dropped.
- Prediction: M200c of form B's own profile, then Evrard et al. 2008 (1082.9 km/s, power 0.3361: from memory, high confidence). The simulation's satellites move at 0.94 to 1.00 of it from 2e13 to 5e14, which supports both the relation and the assumed bias.
- Form B's halo shape changes the dispersion by at most 0.007 dex against NFW (0.02 dex in mass), not applied.
- Aperture, unrelated galaxies, few members and noise in the gas mass are corrected with a mock of the whole sample (Bolshoi-Planck with UniverseMachine galaxies): it returns -0.101 and slope -0.162 when nothing is planted. 30 % of that is counted as error.

## Checks

| check | result |
|---|---|
| mass chain against SBC1's stored LoCuSS level | -0.0220 against -0.0216: PASS |
| known answer, 21 pointed clusters | +0.096 +- 0.059, 0.088 in all: PASS, leaning high |
| planted in the data: predicted masses lowered by 0.14 dex | level moves +0.130: PASS |
| planted in the mock: +0.14; and +0.14 with slope -0.25 | +0.157 +- 0.010; +0.146 +- 0.013 and -0.214 +- 0.024: PASS |
| clusters moved 3 deg on the sky | 1.4 galaxies per position instead of 19, no level measurable (+0.8 +- 0.5 raw); evidence 6.0 % of the real one against my line of 5 %: **FAIL on the line**. Two more shifts, added after: 2.4 % and 2.0 % |
| second route, clipped dispersions of 333 clusters | level +0.183 +- 0.019, trend -0.083 +- 0.049: same sign, agrees |
| smaller aperture, 0.1 to 0.6 (needs almost no correction) | level +0.152 +- 0.033, trend -0.152 +- 0.081 |

## What could make it wrong, and what would settle it

1. **The velocity scale.** Galaxies moving 5 % faster than dark halos' matter (some hydrodynamic simulations say so) take 0.063 dex off. The pointed clusters suggest up to 0.10. More clusters with both pointed gas and many redshifts would fix the zero point: 21 give 0.06, 80 would give 0.03.
2. eRASS1's gas mass scale is not in these errors (0.032 dex in GDC1): the level moves by -1.07 times any change of the gas scale.
3. One simulation, one snapshot. Not done for budget: split by HSC / KiDS / rest of the sky, colours, an optical binning quantity.

Files: `cld05_words.out` (every number; run order `cld05_pred`, `_gal`, `_umx`, `_e2e`, `_main`, `_words`), `row.json` (extra row for the joint run), `DEPARTURES.md`. Needed from outside: the HeCS / HeCS-SZ cluster redshift tables (Rines et al. 2013, 2016, VizieR, a few MB) for the zero point.
