/-
G10C_FIRST_MUTATE -- the mutant file.

The certification claim is `brief_trial_105_full_boost`: with the brief's trial
edge q1 = 4/25, q2 = 4, n = 8, the 105 at its measured median q = 173/100 get
T > 99/100 (the full boost).  The mutant moves the lower edge to q1 = 2, above
the 105's median q, where T falls below 99/100; the same proof term must FAIL.
A file that still compiles with q1 = 2 would show the arithmetic does not
depend on the edge, i.e. the certificate would be vacuous.

Run: lake env lean G10C_FIRST_MUTATE.lean   (must exit 1)
-/
import Mathlib

namespace G10CFirstMutant

noncomputable def T (a b u : ℝ) : ℝ := u / (a + u) * (b / (b + u))

/-- The mutant: q1 = 2 (above the measured 105 median q = 1.73), so the band-pass
    is NOT above 99/100 at q = 173/100.  This must fail to prove. -/
theorem brief_trial_105_full_boost_MUTANT :
    (99 / 100 : ℝ) < T ((2 : ℝ) ^ 8) (4 ^ 8) ((173 / 100) ^ 8) := by
  unfold T
  norm_num

end G10CFirstMutant
