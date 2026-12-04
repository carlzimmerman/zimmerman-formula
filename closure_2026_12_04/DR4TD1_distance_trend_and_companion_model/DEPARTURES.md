# DR4TD1 departures (append-only)

## D-TD1-01 (2026-12-04, with the code, before any sky is made and before any number of this lane exists)

Clarifications of details the criteria left open; none changes a rule, a threshold or a pass line.

1. **Slice distance of the rise.** The criteria give x_j per pool; the rise mixes two pools. The rise's L1 / L2 fits use the
   wide pool's x_j (the close pool's medians are printed beside them).
2. **TW-T per form.** TW-T gates every word of its template through the wide-level L1 twin, as frozen. The same twin count is
   also made for each statistic and form (information); a word whose own-form twin fails (separable but AT in fewer than 6 of
   10) carries the flag "[own-form twin failed]".
3. **Second path wide membership** uses its own s = theta / parallax_1 (the builder's formula, recomputed), not the
   catalogue's sep_kAU, so a few pairs at the 2 and 30 kAU edges may differ from the main path. Its photocentre fit solves the
   normal equations (vectorised) where `tr1_second_path.inner` loops `lstsq`; its residual variance divides by 66.
4. **Model values.** If a model sky leaves a cell that the data use with fewer than 2 pairs below the vtilde cap, that cell
   is dropped for that sky and the data weights are renormalised (never expected for cells the data hold with n >= 20).
5. **Power table.** sep in the power table uses sigma_eff = max(the median own fit sigma of the C calibration skies, SD_C);
   each sky's word uses its own fit sigma, as frozen.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D-TD1-02 (2026-12-04, after td1_skies.py, td1_twins.py and td1_second.py ran once each, before td1_run.py forms any data number)

Record only; nothing was rerun or retuned.

1. **The second path FAILS its frozen tolerance.** n-weighted central D_UV: main path +0.0319, second path +0.0508 +- 0.0024;
   difference +0.0189 against the tolerance 0.010 + 0.25 x 0.0319 = 0.0180. By section 6 the Q1 words therefore read **NO WORD
   (second path failed)**; the data run prints the rule's own reading beside it, as information. Likely cause (not tested):
   the second path's mocks are unconditioned, so the host cuts that remove pairs with a large added proper motion (the
   orbital-motion cut dmu < dmu_orb + 2 sigma and the parallax-consistency cuts) never act. Its slice levels run +0.063 to
   +0.229, about twice the main path's +0.034 to +0.109, while its near-far difference is about 1.6 times the main path's.
   Both paths agree that the model makes a positive D_UV and a level that rises with distance; they disagree on the size.
2. **TP6 is not separable from companions-only at the zero-distance limit, on either footing, in any statistic or form**
   (largest sep 2.75 sigma_eff: TP6a wide D2; wide L1 2.20 / 2.66). Every TP6 word is therefore NOT SEPARABLE (no power),
   whatever the data say, as the criteria fix. BL is separable in the wide level and the rise (sep 3.6-8.2; except BLc rise D at 2.93; P_AT 0.81-1.00,
   false AT on companions-only skies 0-2 %, on Newton skies 0-4 %).
3. All gating twins passed (TW-N, TW-C, TW-Q1t; TW-T BLc 9/10, BLa 10/10; TW-T TP6 not gating). TW-C (b) passed at its line
   exactly (8 / 10).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
