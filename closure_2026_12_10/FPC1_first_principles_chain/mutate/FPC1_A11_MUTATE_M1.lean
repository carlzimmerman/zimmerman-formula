import FPC1_A11

/-!
FPC1 addendum A11, MUTATE twin L-M1 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. Imports the main file's olean (built into the temp directory by `build_a11.sh`); every
definition is the main file's.
Planted error: the lock identity L2 with the opposite sign, n' = +(Q f''(Q)) Phi' (the cold density rising out of
wells), "proved" from the main file's own L2 by matching the derivative.
-/

namespace FPC1A11

theorem L2_lock_wrong_sign_M1 {f f1 f2 Φ : ℝ → ℝ} {C r dΦ : ℝ} (hC : 0 < C)
    (hf1 : ∀ q, 0 < q → HasDerivAt f (f1 q) q) (hf2 : ∀ q, 0 < q → HasDerivAt f1 (f2 q) q)
    (hΦ : HasDerivAt Φ dΦ r) :
    HasDerivAt (dens f C Φ) ((Qh C Φ r * f2 (Qh C Φ r)) * dΦ) r := by
  have h := L2_lock hC hf1 hf2 hΦ
  refine h.congr_deriv ?_
  ring

end FPC1A11
