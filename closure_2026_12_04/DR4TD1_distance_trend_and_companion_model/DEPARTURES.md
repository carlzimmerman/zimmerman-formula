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
