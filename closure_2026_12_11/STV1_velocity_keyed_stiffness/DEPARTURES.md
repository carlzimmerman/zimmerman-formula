# STV1 DEPARTURES

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

D1. **The brief's galaxy row.** The brief asked that galaxies at 50-300 km/s stay stiff at >= 198 per Mpc. In the
    record, 198.25 is the z 3400 background floor (MK1 row 1; OSP2 T1 "z 3400"), and the galaxy row is SPARC's
    upper bound <= 7.08 / 5.62 (MK1 row 5). DSC1 CLUES row 28 already flags the band "198 at galaxy density" as an
    erratum candidate. As frozen (criteria section 2), the record's rows set the word and the brief's rows are
    graded beside as reading B. Reading B is also empty for p = 2, 3.
D2. **The proposal's KiDS velocities.** 400-1200 km/s are group or cluster dispersions. The record's KiDS host row
    (MK1 row 6, the G11a line) is 1e10-1e12 Msun baryonic hosts. The grade used the record's hosts as frozen. The
    proposal's numbers appear only in the K1 control.
D3. **The forest's relative velocity** (20-80 km/s) is the proposal's own number. The record holds none (frozen in
    section 2).
D4. **The joint mu_0 floor in reading H is set by R0 (198.25), not R1.** The rows named in the word are those that
    fail pairwise with R1, as frozen. They would fail with R0 as well.
D5. **PF1's mu_0.** The frozen rule was "the largest mu_0 any cell allows, or 2.512e4, whichever is larger". Every
    reading-H cell is empty, so 2.512e4 was used, with Mars's ceiling 1.417e5 beside. Both pass by more than 4
    decades.
D6. **Script edit after the first run.** `stv1_rows.py` gained per-row constraints in its JSON so the SI check could
    compare full-precision values. No printed number changed; both runs were re-made from the edited script.
D7. **MUTATE exit code.** The numeric MUTATE run exits 1 by convention. The bite is read from its printed line
    (K1 cells 5 -> 0 on each footing).
D8. **Lean twin M2.** Its first version stopped at a `simp made no progress` step. Before any commit, it was changed
    to `congr_deriv (by norm_num)`, so that the error lands on the planted value (unsolved goal at the derivative
    -1 = 0). M1's errors are on the planted inequality. 3 errors, exit 1.
D9. **Lean build.** Standalone (`lean -R`), like CTS1, so `fable_independent_2026/lean_2026/lakefile.toml` was read
    and not edited. That file carries other sessions' uncommitted edits, which this lane does not touch.
