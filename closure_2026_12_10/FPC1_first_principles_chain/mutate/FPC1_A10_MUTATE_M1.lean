import FPC1_A10

/-!
FPC1 addendum A10, MUTATE twin F-M1 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. Imports the main file's olean; every definition is the main file's.
Planted error: the clock's charge conserved per a^2 (d/dt (a^2 n) = 0) instead of per a^3, proved by the main
file's own F1 script (`charge_deriv_zero`).
-/

namespace FPC1A10

theorem charge_a2_M1 {f f' f'' a a' tau v v' : ℝ → ℝ}
    (hf : ∀ q, HasDerivAt f (f' q) q) (hf' : ∀ q, HasDerivAt f' (f'' q) q)
    (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t)
    (htau : ∀ t, HasDerivAt tau (v t) t) (hv : ∀ t, HasDerivAt v (v' t) t)
    (t : ℝ) (hEL : ELtau (Lred f) a tau t = 0) :
    HasDerivAt (fun s => a s ^ 2 * nF f a tau s) 0 t :=
  charge_deriv_zero hf hf' ha hda htau hv t hEL

end FPC1A10
