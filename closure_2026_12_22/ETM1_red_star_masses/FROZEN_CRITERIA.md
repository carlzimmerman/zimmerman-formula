# ETM1 frozen criteria: how heavy are the stars of red galaxies when weighed by their motion, and does that support gate G11a's extra +0.15 dex?

2026-12-22. Committed alone, before any program of this lane and before any shift was computed. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10) graded apart, never pooled.

## Why
Gate G11a (light bending round lone galaxies, line 73.68) adds 0.15 dex to the star masses of early types (u - r > 2): the middle of a literature range for a heavier mix of small stars, not a measurement. DOR1: the least score of road R24 (the law on ordinary matter plus a spread-out, never-falling share of the cold lump) is 73.0 / 70.1 with it and 86.3 / 74.0 without it.

## What I already know (not blind)
- **Not on record as asked.** No lane has put MaNGA's weighed stars on the gate's own scale. Close to it: KND1 weighed MaNGA reds under the law at 2.08 / 2.00 times DESI's star masses (log 10.9 to 11.3); CLD08 read +0.29 over a Chabrier burst with a halo model; EMR1: the lensing itself asks for +0.32 / +0.24; LDR3: DESI's masses drift with redshift against GAMA (-0.066 per 0.05), Wisconsin's do not (0.012 +- 0.009).
- NWT32R: the gate's published scale is GAMA DR4's to +0.003 dex (Chabrier mix).
- DynPop V (Lu et al. 2024), read from the paper's figure: lg(weighed / Salpeter) = -0.103 + 0.445 (lg sigma - 2.255) with a halo, -0.074 + 0.392 (...) without. Chabrier lies 0.25 below Salpeter, so their own number at 180 km/s is about +0.15.
- **Faults of the table, found while reading the paper and older lanes:** NSA masses are in h^-2 units (0.31 dex; missed by KU1, KU2); distances use h = 0.677, so masses go down by 0.0145 dex for h = 0.7; its light has no K-correction, so its mass per light reads 0.04 to 0.09 dex high at z 0.05 to 0.1 (CLD08's +0.29 is touched). Masses inside a radius do not feel that.
- Seen so far in this lane: numbers of galaxies in common only (with quality 1 or better: KiDS 133, GAMA G09 74, DESI 1,103, Wisconsin 5,569).

## The measurement
1. **Weighed stars.** M_t = total mass inside the half-light sphere, median over the table's six models with free or no halo (tables 2, 3, 4, 5, 8, 9; tables 6 and 7 are a row, KU2 showed they fit under 1 per cent best), h = 0.7. Law: g = G M_t / r^2, ordinary matter inside M_b = M_t g / (g + a0). Stars Y = 2 M_b (late types: less the paper's cold gas times 0.3 inside). **Rival, same rule:** Y = 2 x the table's star mass inside the sphere with its fitted halo (median of tables 4, 5, 8, 9). Beside: no extra pull at all.
2. **Sample.** Quality 1 or better. Early: NSA u - r above the cut that best returns KiDS's own u - r > 2 on the galaxies in common (colours only). Late: the rest.
3. **Tie to the gate's scale m_g, seven routes:** direct to GAMA G09 (G) and to the published KiDS mass (K: best + flux scale + 0.056, moved to the measured redshift, photometric redshift within 0.03); through Wisconsin's masses to GAMA (WG) and to KiDS (WK); through DESI's masses to each (DG, DK); and mass per r-band light without any total light (L: K-corrected, against KiDS's own mass per light, carried to MaNGA's redshift; less 0.028, because the 0.056 may be light or mass). Offsets are straight lines in mass and redshift, by KiDS's type, evaluated at MaNGA's redshift.
4. **Shift** d = log Y - m_g, clipped mean in the gate's bins (9.5-10.3, 10.3-10.6, 10.6-10.8, 10.8-11.0), moved along its slope in central speed to the mean speed of the gate's own red lenses that have an SDSS speed.
5. **Headline S** = mean over bins weighted by (published weight share x early share x mass), then the plain mean of the routes whose own chance error is below 0.05.

**Error e** = root of the summed squares of: chance (bootstrap over galaxies); tie = scatter between routes; model = scatter between the six models; radius = half the change when the sphere of radius R_e replaces the half-light sphere; speed matching = half its correction; drift = half the change of KiDS or GAMA against Wisconsin between MaNGA's redshift and 0.28 (the larger); inner gas 0.01 (late 0.04); absolute scale of the dynamics 0.02 (assumed).

## Words, per footing
- **Early types, +0.15 is:** e above 0.05: NOT DECIDED. S - 0.15 above 2e: TOO SMALL. 0.15 - S above 2e: TOO LARGE. Within 2e and S above 2e: SUPPORTED. Else NOT DECIDED (zero fits too). The rival gets a word by the same lines.
- **Late types:** e above 0.05: NOT DECIDED. |S| within 2e: NO SHIFT NEEDED. Else SHIFT NEEDED.
- **Climb** of d with star mass, and with star speed at fixed mass: CLIMBS (or FALLS) if the slope is over 3 of its errors and changes d by 0.05 or more over the middle 68 per cent of the gate's red lenses; else NOT SHOWN.
- **FRAGILE** if a row changes the word: early by Sersic index above 2.5; quality 3 only; quality 0 too; z below / above 0.05; tables 6 and 7; no speed matching; equal weights per bin; mean of the masses instead of the logs; DESI quiescent label; **outer half of the stars without the extra weight** (a heavier mix only in the centre).

## Known answers, before the number counts
- KA1 half the light inside the half-light sphere (mass follows light table): 0.50 within 0.01.
- KA2 DynPop V's halo share against star speed (its table 1): medians within 0.05 of the curve in at least five of six bins.
- KA3 DynPop V's mix against speed: quality 3 early types, halo model, over Wisconsin's masses moved to Salpeter (+0.20 from Kroupa): slope 0.445 within 0.15, value at 2.255 within 0.10 of -0.103.
- KA4 light: table's light against NSA's after the K-correction, no trend with z above 0.02 dex between 0.03 and 0.10.
- KA5 planted stars of +0.15 return 0.15 within 0.01. **Sabotage:** all weighed masses times 10^-0.2 must change the early word.
- KA6 G11a: 187.2 / 137.8 (law), 284.7 / 274.0 (form B), 73.0 / 70.1 (R24) return at +0.15, with NWT32R's and DOR1's programs imported unchanged.

## Then only: the gate's score at the measured shift
Early-type addition = S, S - e, S + e, on NWT32R's repaired list (setting A for form B and the law alone; DOR1's A_own for R24), both footings; one row with each bin's own shift. Late types as the gate has them, one row with the measured late shift if its word is SHIFT NEEDED. **This changes no gate word: fixing the gate is Carl's decision.**

## Expected
S about +0.18 +- 0.05 on both footings. Odds: SUPPORTED 0.45, NOT DECIDED 0.35, TOO SMALL 0.17, TOO LARGE 0.03. A climb with star speed 0.8. Late: NOT DECIDED 0.7.

Termination line: ETM1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
