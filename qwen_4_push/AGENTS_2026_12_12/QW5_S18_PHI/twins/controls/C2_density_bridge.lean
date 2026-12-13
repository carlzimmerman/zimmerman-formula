import QW5S18PHI

/-!
# Control C2 (must COMPILE): the density bridge with the factor 1

Twin 2's statement with the mutation undone: A7's `Phi` IS FEQ1's density on the varied configuration jet,
with no factor; the density factor is the same `Sg` on both sides (F3b).  It is exactly F2.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes
no gate word.
-/

noncomputable section
namespace QW5.S18Phi

open BHS1.A5 BHS1.A6 BHS1.A7
open QW4S18
open scoped ContDiff

variable {s M Lam : ℝ} {δ : BHS1.A7.Var} {Kc : Set X}

theorem control_density_bridge (mu gam K : ℝ) (W F : ℝ → ℝ) (hV : VarPG M Lam δ Kc) {x : X}
    (hx : x ∈ pgChart M Lam) (ε : ℝ) :
    Phi mu gam K W F (vS s M Lam) δ (ε, x) =
      Ldens mu gam K W F (FEQ1.vj (gi (vS s M Lam)) Tc FEQ1.lam0 δ ε x) :=
  Phi_eq_vj mu gam K W F hV hx ε

end QW5.S18Phi
