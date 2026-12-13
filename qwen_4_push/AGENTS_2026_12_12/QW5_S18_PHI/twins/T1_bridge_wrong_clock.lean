import QW5S18PHI

/-!
# Twin 1 (must FAIL to compile): the bridge with the wrong base clock

The claim: A7's varied jet `Jp` equals FEQ1's varied configuration jet with the PG clock `Tc` replaced by the
ZERO clock `fun _ => 0`.  It is false: the clock slot `T1 = pd a Tc + eps pd a deltaT` of the left side is
`1` in the `a = 0` slot at `eps = 0`, the right side is `0` there.  The proof by `Jp_eq_vj` cannot close
(type mismatch in this file).  Control `C1_bridge` states the correct identification, which compiles.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes
no gate word.
-/

noncomputable section
namespace QW5.S18Phi

open BHS1.A5 BHS1.A6 BHS1.A7
open QW4S18
open scoped ContDiff

variable {s M Lam : ℝ} {δ : BHS1.A7.Var} {Kc : Set X}

theorem twin_bridge_wrong_clock (hV : VarPG M Lam δ Kc) {x : X} (hx : x ∈ pgChart M Lam) (ε : ℝ) :
    Jp (vS s M Lam) δ (ε, x) = FEQ1.vj (gi (vS s M Lam)) (fun _ => 0) FEQ1.lam0 δ ε x := by
  exact Jp_eq_vj hV hx ε

end QW5.S18Phi
