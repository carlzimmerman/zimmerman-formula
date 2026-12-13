import QW5S18PHI

/-!
# Control C3 (must COMPILE): the frozen Lipschitz bound

Twin 3's statement with the mutation undone: `|Phi(eps,x)| <= C |eps|` uniformly on the compact support,
for `|eps| < e`.  It is exactly F5 (`lip_bound_pg`), and the factor `|eps|` is what makes it true.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes
no gate word.
-/

noncomputable section
namespace QW5.S18Phi

open BHS1.A5 BHS1.A6 BHS1.A7
open QW4S18
open scoped ContDiff

variable {s M Lam : ℝ} {δ : BHS1.A7.Var} {Kc : Set X}

theorem control_lip_bound (hV : VarPG M Lam δ Kc) (mu gam K' : ℝ) {W F : ℝ → ℝ} {dF0' : ℝ}
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0' 0) (hF0 : F 0 = 0) :
    ∃ e > 0, ∃ C, ∀ x ∈ Kc, ∀ ε : ℝ, |ε| < e →
      |Phi mu gam K' W F (vS s M Lam) δ (ε, x)| ≤ C * |ε| :=
  lip_bound_pg (s := s) hV mu gam K' hW hW0 hF hF0

end QW5.S18Phi
