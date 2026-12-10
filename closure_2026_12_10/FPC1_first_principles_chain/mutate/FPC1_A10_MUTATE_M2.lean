import FPC1_A10

/-!
FPC1 addendum A10, MUTATE twin F-M2 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. Imports the main file's olean; every definition is the main file's.
Planted error: the record's quadratic cold term is EXACTLY pressureless (p = 0) at Q != 1, proved by the main file's
own F2/F3 script (`p_eq` and the definition of `fq`).
-/

namespace FPC1A10

theorem p_zero_M2 {μ K : ℝ} (hμ : 0 < μ) (hK : 0 < K) {a a' tau v v' : ℝ → ℝ}
    (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (htau : ∀ t, HasDerivAt tau (v t) t) (hv : ∀ t, HasDerivAt v (v' t) t)
    (t : ℝ) (hQ : v t ≠ 1) : pF (fq μ K) a tau t = 0 := by
  rw [p_eq (fq_hasDeriv μ K) (fq'_hasDeriv μ K) ha hda htau hv]
  unfold fq
  field_simp

end FPC1A10
