import QW5S18PHI

/-!
# Twin 2 (must FAIL to compile): the density bridge with a factor 2

The claim: A7's `Phi` is TWICE FEQ1's density on the varied jet.  It is false: the bridge is an exact
identification, the density factor `Sg` is one and the same function on both sides (F3b).  The proof rewrites
with `Phi_eq_vj` and is left with `l = 2 * l`, which does not close.  Control `C2_density_bridge` states the
factor-1 identification, which compiles.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes
no gate word.
-/

noncomputable section
namespace QW5.S18Phi

open BHS1.A5 BHS1.A6 BHS1.A7
open QW4S18
open scoped ContDiff

variable {s M Lam : ℝ} {δ : BHS1.A7.Var} {Kc : Set X}

theorem twin_density_factor_two (mu gam K : ℝ) (W F : ℝ → ℝ) (hV : VarPG M Lam δ Kc) {x : X}
    (hx : x ∈ pgChart M Lam) (ε : ℝ) :
    Phi mu gam K W F (vS s M Lam) δ (ε, x) =
      2 * Ldens mu gam K W F (FEQ1.vj (gi (vS s M Lam)) Tc FEQ1.lam0 δ ε x) := by
  rw [Phi_eq_vj mu gam K W F hV hx ε]
  ring

end QW5.S18Phi
