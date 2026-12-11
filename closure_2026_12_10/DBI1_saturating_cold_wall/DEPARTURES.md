# DBI1 departures from FROZEN_CRITERIA.md (commit 3a935c01a9)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

1. **T1 grid, floating-point cancellation (fixed, disclosed).** The first run computed s(w_F) - s(w_e) by direct
   subtraction and printed max depth/bound = 1.000001 at w_F = 8.55e3, R = 1.016 (both s near 1, R^2 - 1 = 0.032), i.e.
   "VIOLATED", and the step-1 word EVADES. That was cancellation in the script, not in the bound (Lean proves the strict
   inequality). The script now uses the exact identity s(a) - s(b) = (a^2 - b^2)/[sqrt(1+a^2) sqrt(1+b^2)
   (a sqrt(1+b^2) + b sqrt(1+a^2))]; the same 1e5 points (same seed) give 0.9999999997 (dbi1.out:5): the bound is
   approached and not crossed, as the supremum argument predicts. No other number moved.
2. **File names.** The numeric MUTATE outputs are `dbi1_num_MUTATE.*`: on this case-insensitive filesystem
   `dbi1_MUTATE.out` overwrote the Lean twin's `dbi1_mutate.out` on the first run; the Lean build was rerun.
3. **Lean twin.** One twin (bound halved to (R^2-1)/4), as frozen; it fails at `geom` (the geometric core).
