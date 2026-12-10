import FPC1_A12

/-!
FPC1 addendum A12 (JEANS), MUTATE twin J-M1 (must FAIL to compile). Carl's decision (2026-12-10). Information only;
adopts nothing; changes no gate word. Imports the main file's olean; every definition is the main file's.
Planted error: the linearised continuity equation without the N0 v_x term, i.e. the eps-derivative of A6's
continuity residual at eps = 0 claimed to be d_t n1 alone, proved by the main file's own route (`L1C_is_deriv`).
-/

open FPC1A6

namespace FPC1A12

theorem continuity_linear_M1 {a b chi0 : ℝ → ℝ → ℝ} (ha : Sm a) (hb : Sm b) (hc : Sm chi0)
    (hchi : ∀ t x, dx (dx chi0) t x = 0) (st sq K mu c P0 rhob ell t x : ℝ) :
    deriv (fun eps => resC st sq K mu (pert st c P0 rhob ell eps a b chi0) t x) 0
      = dt (n1 ell K mu st a b) t x := by
  rw [L1C_is_deriv ha hb hc hchi]
  simp only [L1C]
  ring

end FPC1A12
