import FPC1_A14

/-!
FPC1 addendum A14, MUTATE twin G-M2 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. Imports the main file's olean; every definition is A10's.
Planted error: continuity on I with 2 (a'/a) in place of 3 (a'/a), proved by the main file's own G1 script
(`continuity_I`).
-/

namespace FPC1A14

open FPC1A10

theorem continuity_two_I_M2 {I : Set ℝ} {f f' f'' a a' tau v v' : ℝ → ℝ}
    (hf : ∀ q, HasDerivAt f (f' q) q) (hf' : ∀ q, HasDerivAt f' (f'' q) q) (hI : IsOpen I)
    (ha : ∀ t ∈ I, 0 < a t) (hda : ∀ t ∈ I, HasDerivAt a (a' t) t)
    (htau : ∀ t ∈ I, HasDerivAt tau (v t) t) (hv : ∀ t ∈ I, HasDerivAt v (v' t) t)
    {t : ℝ} (ht : t ∈ I) (hEL : ELtau (Lred f) a tau t = 0) :
    deriv (epsF f a tau) t + 2 * (a' t / a t) * (epsF f a tau t + pF f a tau t) = 0 := by
  rw [(continuity_I hf hf' hI ha hda htau hv ht hEL).deriv]; ring

end FPC1A14
