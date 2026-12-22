# APF1 FROZEN CRITERIA: do 568 fresh galaxies repeat the law's forecast?

Written 2026-12-22, committed alone, before any row of the new catalogue was fetched. Only its list of columns was read. TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
The footings (canonical a0 = 9.36e-11, alt 1.13e-10 m/s^2) are never pooled.

## 1. Question

On SPARC's outermost points the law forecasts the speed from the ordinary matter alone with no trend in mass: mean miss -0.001 dex, slope +0.004 per factor ten in mass (canonical). Standard halos, one for each galaxy's mass as the record counts them, miss with a slope of -0.055 +- 0.007.
SPARC has been looked at for years. Does the same hold in galaxies nobody here has used? The Apertif survey published 568 hydrogen rotation curves in October 2026 ([arXiv:2610.20718](https://arxiv.org/abs/2610.20718)), one telescope, one method.

## 2. Data

- Speeds, tilts, distances, hydrogen profiles: VizieR J/A+A/714/A250, tables galaxies (568 rows), kinem (2,553), density (2,656). To be fetched only with Carl's yes.
- Starlight: Siena Galaxy Atlas 2020, on disk. Put on SPARC's scale with the galaxies in both ([apf1_light.out](apf1_light.out)): r band and colour, scatter 0.11 dex. Star mass 0.5 per unit of 3.6 micron light, as on SPARC. Nothing is fitted to the fresh speeds.

**Used:** acceptance flag 1 or 2; not marked as interacting; tilt 40 to 80 deg; at least three rings; a distance, and no second one more than 0.1 dex away; found in the atlas (within 20 arcsec or a quarter of its diameter, redshift within 600 km/s) with r and g light. Fewer than 100 galaxies: NOT EVALUABLE.

## 3. Measure

One number per galaxy: y = log10(measured / forecast circular speed) at the **outermost ring**. A = mean of y at 1e10 Msun, B = slope of y with log10(ordinary mass).

Three forecasts, none adjusted to the fresh galaxies:
1. **law**: V^2 from g^2/(a0+g) = g_N, g_N from gas profile and stars at that ring.
2. **counted halos**: the record's table of halo mass against ordinary mass (NWT28), usual concentrations, no law.
3. **tuned halos**: the same, with masses moved by +0.21 - 0.32 log10(M/1e10) dex so that they are level on SPARC. Two numbers taken from SPARC, then fixed.

Errors per galaxy: listed speed error (at least 3.3 km/s), tilt 5 deg, listed distance error, star mass 0.15 dex, gas 0.05 dex. Shared by all, with priors: star mass 0.10, gas 0.04, distance 0.02 dex, halo mass 0.10 dex. Own scatter free.
**A distance error moves mass and forecast together and fakes a slope of about -0.01.** So A and B are not compared with zero but with 60 made-up samples of these very galaxies in which the forecast is true.

## 4. Words, per footing

- Each forecast: **HOLDS** if A and B both lie within 2 errors of the made-up samples, **BREAKS** if one is off by more than 3, else **STRAINED**.
- Law against halos, gap in -2 ln L of the forecasts as they stand: **LAW NEARER** if the gap is above 6 and above what 97.5 per cent of made-up samples with halos true give; **HALO NEARER** the other way round; else **CANNOT TELL**.

| lane word | when |
|---|---|
| **FORECAST REPEATS** | law HOLDS and LAW NEARER than counted halos |
| **FORECAST BREAKS** | law BREAKS or HALO NEARER |
| **NOT DECIDED** | else |

**FRAGILE** if a variant gives another word (v7, v11, v12: only if it gives the opposite one):
v1 flag 1 only; v2 one ring further in; v3 tilt 50 to 75; v4 tilts from gas and starlight agree within 10 deg; v5, v6 stars x0.7, x1.4; v7 gas is half the mass or more; v8 z band; v9 distances x0.93; v10 masses 1e9 to 1e11; v11 five rings or more; v12 ring beyond four disc lengths.

An independent agent repeats the main numbers with its own program, blind. Another lane word there: NOT REPEATED is added.

## 5. Power, from made-up galaxies (rehearsals committed before this file)

250 galaxies: law and counted halos differ in B by 0.06 with an error of about 0.01; the gap is about +92 to +187 with the law true and -102 to -3 with counted halos true. Each rehearsal gave the right side.

## 6. What each outcome would mean, fixed now

- **REPEATS:** the law's forecast, with nothing adjusted, carries over to a fresh and uniform sample, and the halos the record counts do not. It is NOT proof against halos: halos whose masses are tuned to SPARC would give the same word. The tuned row says whether even those are worse.
- **BREAKS:** form B's law misses in galaxies it was not made on. That would be said as plainly.
- **Which footing** is nearer is printed, not a word: 0.02 dex between them is as large as the shared scales.

## 7. Known before freezing

- SPARC, graded the same way ([apf1_sparc.out](apf1_sparc.out)): law HOLDS, counted halos BREAK (B -4.3 / -5.0 errors), tuned halos CANNOT TELL (+6.5 / +4.9). FORECAST REPEATS there is no evidence: both sides know SPARC.
- Another lane matched the 568 positions with ultra-diffuse galaxies and found none. No speed, mass or distance of the table has been seen by me.
- MIGHTEE / LADUMA (130 galaxies, [arXiv:2608.03576](https://arxiv.org/abs/2608.03576)) report 1.50 +- 0.05 e-10 for the acceleration scale with their own star masses, above both footings. Their curves are not public.
- **Expectation:** law HOLDS or STRAINED, LAW NEARER than counted halos; tuned halos CANNOT TELL.

## 8. Limits known now

Most curves have four rings at 30 arcsec or coarser. Tilts come from the gas itself. Star masses rest on 73 galaxies in common with SPARC. Molecular gas is left out, as on SPARC. The survey picks galaxies by hydrogen, so they are gas-rich and may sit in lighter halos than average: a miss of the counted halos can mean that and nothing more.
