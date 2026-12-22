# CCF1 departures from FROZEN_CRITERIA (b6ecbb1d02) and ADDENDUM_A1 (0a6f61a9e6)

1. **The main flux score was looked at early.** Once all 192 parts it needs (cases R, Ec3, CC, all 12 bins, 8 seeds, both footings) were on disk, D was computed with the frozen formula, before
   the gas brackets, the other ceilings and the remaining checks had run. Nothing was changed afterwards: the run order, the parts still to come, the grader and the lines were already fixed
   (scripts cc427f97cd, grader ebbe543758). The number in RESULT.md is the grader's.
2. **The flux run was split** by footing and by group of cases, to fit in memory. A split part was compared with the same part run whole: largest relative difference 0.
3. **ADDENDUM_A1** (the capacity limit) was written after the matter-level scores were known. It is post hoc and says so.
4. **Halo counts carry a standard-cosmology fit.** The model side inherits FRZ1's halo counts (Tinker 2008), clustering (Tinker 2010) and concentrations (Duffy 2008), all fitted to simulations of
   the standard model, with NFW-shaped reference haloes, and the CMB-fitted starting spectrum. The data side is the measured DESI flux power. `ccf1_nolcdm.py` was added afterwards to
   see how far the matter-level scores rest on them: analytic Press-Schechter counts with Mo-White clustering, and concentrations x 0.7 / 1.3. It sets no word.
5. **Membership in other rows** (`ccf1_other_rows.py`) was added afterwards, as section 9 asks for those rows. It counts which side of the ceiling each system falls on and sets no word.
