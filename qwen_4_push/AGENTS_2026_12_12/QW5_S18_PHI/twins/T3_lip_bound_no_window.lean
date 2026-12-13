import QW5S18PHI

/-!
# Twin 3 (must FAIL to compile): the Lipschitz bound without the eps-window and the |eps| factor

The claim: `Phi(eps,x)` is bounded by a constant `C` on the compact support, for EVERY `eps`, with no
`|eps|` factor and no `|eps| < e` window.  It is false: `Phi` contains `W(K sqrt(eps^2 cL))` and
`F(eps pL)`, bounded only linearly near `0`, and the `Sg` times the `mu` term grows with `eps`.  The frozen
`lip_bound_pg` gives only `|Phi| <= C |eps|` on a window, so the goal `|Phi| <= C` cannot close.
Control `C3_lip_bound` states the frozen bound, which compiles.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes
no gate word.
-/

noncomputable section
namespace QW5.S18Phi

open BHS1.A5 BHS1.A6 BHS1.A7
open QW4S18
open scoped ContDiff

variable {s M Lam : ℝ} {δ : BHS1.A7.Var} {Kc : Set X}

theorem twin_lip_bound_no_window (hV : VarPG M Lam δ Kc) (mu gam K' : ℝ) {W F : ℝ → ℝ} {dF0' : ℝ}
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0' 0) (hF0 : F 0 = 0) :
    ∃ C, ∀ x ∈ Kc, ∀ ε : ℝ, |Phi mu gam K' W F (vS s M Lam) δ (ε, x)| ≤ C := by
  obtain ⟨e, he, C, hC⟩ := lip_bound_pg (s := s) hV mu gam K' hW hW0 hF hF0
  exact ⟨C, fun x hx ε => ?_⟩

end QW5.S18Phi
