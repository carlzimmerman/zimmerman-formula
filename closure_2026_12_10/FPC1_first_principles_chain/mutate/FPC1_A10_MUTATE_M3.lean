import FPC1_A10

/-!
FPC1 addendum A10, MUTATE twin F-M3 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. Imports the main file's olean; every definition is the main file's.
Planted error: continuity with 2 (a'/a) in place of 3 (a'/a), proved by the main file's own F2 script
(`continuity`).
-/

namespace FPC1A10

theorem continuity_two_M3 {f f' f'' a a' tau v v' : ℝ → ℝ}
    (hf : ∀ q, HasDerivAt f (f' q) q) (hf' : ∀ q, HasDerivAt f' (f'' q) q)
    (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (htau : ∀ t, HasDerivAt tau (v t) t) (hv : ∀ t, HasDerivAt v (v' t) t)
    (t : ℝ) (hEL : ELtau (Lred f) a tau t = 0) :
    deriv (epsF f a tau) t + 2 * (a' t / a t) * (epsF f a tau t + pF f a tau t) = 0 := by
  rw [(continuity hf hf' ha hda htau hv t hEL).deriv]; ring

end FPC1A10
