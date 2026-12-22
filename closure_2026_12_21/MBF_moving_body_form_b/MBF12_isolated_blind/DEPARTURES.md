# MBF12_isolated_blind: departures and stated choices

Every item below was logged after the numbers; nothing in CANDIDATES.md (5d162057a0) was changed.

1. **Files read beyond the brief's list (data only, named in CANDIDATES before any number).** Chae et al. 2021 Table 3
   (`real_research/reviews/directional_efe_2026/laneB_data/chae21_env.csv`), because B2 counts against "e_N on disk" and
   the EFT1 per-galaxy set holds only 82 of the 109 galaxies with a field; EFT1's `U` equals Chae's maxclu at all 82
   (control C4). The record's census inputs (`closure_2026_12_07/MWC1_milky_way_census_bracket/run/mwc1_inputs.json`)
   for the census masses (C0 5.43e10, L1 2.64e10) and its gas note only. No result or derivation file was opened.
2. **Control C2 failed at readings (i) and (iii); the expectation was wrong, not the code.** NGC 2841 was expected to be
   unexposed at every reading. Its last point (63.64 kpc) has g_bar = 6.00e-12 m/s^2, below the reading (i) push
   6.97e-12 (canonical) and 7.64e-12 (alt); checked by hand from the rotmod row and by the independent recount
   (`mbf12_handcheck.out`). It is unexposed at reading (ii) (push 4.83e-13). The count includes it.
3. **Disc pull method.** CANDIDATES said "direct summation over each disc surface, softened by its scale height". The
   script sums rings with the angle integral done in closed form (complete elliptic integral), potential taken at
   height z = scale height, pull by central difference. Same integral, same softening; checked against Freeman's exact
   razor-thin exponential disc at 10, 20 and 30 kpc (ratios 0.9998, 1.0000, 1.0000; control C3b, added).
4. **Additions after CANDIDATES, none of which moves a count or word:** the tidal case (step 4d) of the analytic
   identity; the independent recount script; the `DR4_curve_measured_on_disk` set beside the graded `R<=30` set, so that
   the 30 kpc region edge (a radius chosen in CANDIDATES, not a measured tracer) is not read as a measured point; the
   footing-units variant of e_N was listed in CANDIDATES and run in the second pass.
5. **Reading (iii) on SPARC.** The record's per-galaxy field is itself a Newtonian field of baryons (EFT1 INVENTORY), so
   (iii) coincides with (i) on maxclu (stated in CANDIDATES). The noclu variant (observed baryons only) is information.
   If the lead reads (iii) for SPARC as NOT EVALUABLE (no field distinct from (i) on disk), the SPARC part of (iii) is
   that word and the Milky Way part (information) stands.
6. **Readings (ii) are footing-independent by construction** (the number taken as the actual field in SI, for SPARC and
   for the Milky Way), so canonical and alt give the same numbers there. They are reported per footing, not pooled.
7. **Milky Way baryons-only number.** The decision file's e_N 0.0027 was read on the canonical footing
   (g_N = 2.527e-13 m/s^2) and converted for alt; 0.0027 on both footings is reported beside (alt g_X 6.03e-12
   instead of 5.47e-12). Information only.
8. **DR4 curve region.** No published DR4 rotation-curve table is on disk under a data name; the DR3-era curves of
   Ou 2024 (to 27.31 kpc) and Eilers 2019 (to 24.82 kpc) are the radius anchors, with the region graded to 30 kpc and
   35 kpc as information (as in CANDIDATES). Bird 2022 gives only last-bin medians (73 and 52 kpc) for the outer halo
   tracers, not each star's radius.
9. **The analytic bound is for spherical baryons and a rigid shift.** The disc geometry of the restoring bound and a
   non-rigid rearrangement of the charge are not treated here.

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
