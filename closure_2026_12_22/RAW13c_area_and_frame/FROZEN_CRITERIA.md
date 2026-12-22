# RAW13c FROZEN CRITERIA: the raw cluster gas of 9 December, rerun with the right camera area and only photons inside the map

2026-12-22, committed alone before any profile is re-extracted or any gas mass refitted. Asked for by Carl on 2026-12-22 after CGL2.
Adopts nothing, moves no gate word: G13a stays NOT DECIDED until Carl dates a decision. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

## The two errors
1. **Camera area.** RAW13 and RAW13b set the on-axis area to 1237 cm2. That is the average over the field of view; the exposure maps already carry the loss off axis. RAW13b's own folding with 1237 gives 3.575e11 counts (0.6 to 2.3 keV) per erg/cm2 (0.2 to 5 keV, photon index 2, absorption 3e20);
   the survey publishes 5.253e11 (Merloni et al. 2024, Table 3). Factor **1.4693**, used here on RAW13b's area curve.
   Bracket: x1.17 more, which the survey's cluster catalogue implies (CGL2, KA2).
2. **Photons outside the map.** The tile's event list reaches beyond its image and exposure map: in five tiles looked at, 43 to 49 per cent of the listed photons lie outside. RAW13b (and GDC1, which imports it) counts every listed photon within 40 arcmin, with zero exposure there. Near a tile's edge the background
   ring is then too bright and the gas too low. Fix: keep a photon only if the exposure at its pixel is above zero. Found by CGL2's independent repeat, confirmed here by counting photons only.

## Known before (not blind)
- The area alone moves every lg gas by -0.0835 exactly. So with the area alone: A4's factors +0.148 / +0.112 / +0.094 become +0.065 / +0.029 / +0.011; GDC1's D +0.130 becomes +0.047; X-COP's +0.016 becomes -0.068.
- The gate cell with catalogue gas (+0.005) reads +3.66 / +3.38, with A4's +1.26 / +1.55 (line 2).
- The effect of the second fix is not known. Expected sign: gas up, most for near clusters with wide background rings.

## Steps
- **A.** Re-extract every RAW13b profile (326 clusters, 5 X-COP, 300 random places) and every GDC1 profile with the photon filter; nothing else changes. Refit with RAW13b's own code (APEC, 0.3 solar, 4 keV, full slope grid): d and s per third.
- **B.** GDC1's own estimator, samples and bootstrap: D = mean lg(raw / Chandra or XMM gas) over sample P. Printed for four versions: as before, area only, photons only, both.
- **C.** The gate's outer heavy cell with the new per-third factors and slope, by the record's drivers (LSC1's copy of G13A_LEGACY_RAWGAS): star share 0.034 and measured stars, shear as in the record and as calibrated by the KiDS team; and RAW13b's own KiDS-1000 grade.

## Words
**B, with both fixes:** ROUTE NOW AGREES if |D| <= 2 sigma_D and |D| < 0.05; STILL READS HIGH if D - 2 sigma_D > 0; NOW READS LOW if D + 2 sigma_D < 0; else NOT DECIDED. [FRAGILE] if any of GDC1's sweeps (temperature, metals, absorption, area x0.9 / x1.1, masks, inner radius), the median, X-COP's clusters added, dropping any
one cluster, or the area bracket x1.17 changes it.
**C:** the 16 December pass (star share 0.034, raw gas, KiDS-Legacy shear as in the record) STANDS if |Z| <= 2 in both h cells on a footing, else DOES NOT STAND. [FRAGILE] if area x0.9, x1.1, x1.17, the 1-sigma ends of d, or the calibrated shear changes it.

## Checks
- **KA** with the filter off, 12 profiles spread over the list come back exactly as stored.
- **KB** with the filter on, photons kept in a tile equal the tile's image total, every tile used.
- **KC** background flatness at the random places (no cluster): photons per exposure in the background ring over that at 0.25 to 3 Mpc, before and after. After the fix it must be within 2 per cent of 1; before is printed.
- **KD** old extraction and old area give back RAW13b's d (0.003) and GDC1's D (0.003).
- **KP** a planted +0.10 on 20 random places returns within 0.03. **K2** no gas at random places (amplitude below 3 sigma).
- **MUTATE** permuted published masses: the scatter of delta at least doubles, clusters without exposure left out (GDC1 departure 1).
If KA, KB, KC, KD or KP fails the words are NOT EVALUABLE.

## Also printed, no word
X-COP's five with their own profiles; raw over deep eFEDS gas; the calibrated factors handed to MIC1, lg F_cal = d - D (the area drops out of it). If they move by more than 0.02 dex, MIC1's and LSC1's cells that use them need a rerun, and that is said.

## Expectation
B: STILL READS HIGH 60, ROUTE NOW AGREES 25, NOT DECIDED 15. C: DOES NOT STAND 85.
