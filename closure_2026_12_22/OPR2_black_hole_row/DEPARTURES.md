# OPR2 departures from the frozen criteria

1. **The statement file is unchanged.** `OPR2_Statement.lean` type-checked as frozen. No statement was moved, weakened or
   replaced.
2. **The build script.** The first version ran one Lean process at a time from an empty folder. The computer restarted on
   22 December at 19:58 and the compiled files were lost. The script now keeps, in one folder, a module whose source has
   the same SHA-256, and takes the number of processes as an option. The record is therefore built in steps:
   `opr2_need.txt` (the record modules this lane's files import) and `opr2_build.txt` (this lane's files, then the other
   graded lanes, axioms, twins, controls). Every line says whether a module was compiled in that step or kept.
   **Eight record modules (DRV1: Disc, G8bChain, Health, PNDerive, PPN, Perturb, Scalar, Spine) were not compiled here.**
   Their compiled files were taken from lane OPR3, which built them from source the same evening with the same Lean and
   Mathlib. Six other DRV1 modules that both lanes built are byte for byte the same. They come in through the import
   list of HIL1's certificate file; the axiom report follows every proof through them.
3. **Files added after the criteria**: the proof files `OPR2_Flow`, `OPR2_Local`, `OPR2_Cart`, `OPR2_Orbits`, `OPR2_Main`,
   `OPR2_Clock`, and four altered files with their controls in `twins/`. They add no statement to the capstone.
4. One slip in the plan, found while writing: the lowered g_00 of the hole M = 1 at r = 2 is 0 (the horizon), not -1. It
   was used only to pick the point where twin B fails; the coefficient there is not zero either way.
5. **Two repairs to `OPR2_Cart.lean`**, made by the coordinating session at 22:10 after the first compile and checked
   here. Both change proof steps only, no statement: (a) in `hole_isFlow`, field `cs` (the symmetry of the second
   derivatives), the closing step is `first | ring1 | (ring_nf; simp)`; six cases needed the `simp`. (b) in
   `cartesian_hole` the chart membership is written out before `rad (toCart x) = x 1` is used. Before that, this lane had
   repaired steps in `OPR2_Flow` and `OPR2_Orbits` in the same way.
6. **One earlier lane does not compile.** The criteria ask that the graded lanes be compiled again from source.
   `QW5S18PHI.lean` exits with code 1. It was left unfinished on 12 December and has no build of record. It is tried last in
   the build and its exit code is written down; no theorem of this lane or of the table uses it. This is why the word is
   PART DONE and not DONE, although every proof clause of DONE is met.
