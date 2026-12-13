import QW5S18PHI

/-!
# Control C1 (must COMPILE): the bridge with the correct base clock

Twin 1's statement with the mutation undone: the jet bridge `Jp = FEQ1.vj` at `Gf = gi (vS s M Lam)`,
`tau = Tc`, `lam = lam0`.  It is exactly F1.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes
no gate word.
-/

noncomputable section
namespace QW5.S18Phi

open BHS1.A5 BHS1.A6 BHS1.A7
open QW4S18
open scoped ContDiff

variable {s M Lam : ℝ} {δ : BHS1.A7.Var} {Kc : Set X}

theorem control_bridge (hV : VarPG M Lam δ Kc) {x : X} (hx : x ∈ pgChart M Lam) (ε : ℝ) :
    Jp (vS s M Lam) δ (ε, x) = FEQ1.vj (gi (vS s M Lam)) Tc FEQ1.lam0 δ ε x :=
  Jp_eq_vj hV hx ε

end QW5.S18Phi
