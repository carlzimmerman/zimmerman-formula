import QW4S18_Integrated

/-!
# Control C2 (must COMPILE): the twin's statement with the mutation undone

The (4.61) boundary term is removed by compact support inside the enlarged chart, not by a condition at
`f = 0`: the flux's INTEGRAL of its coordinate divergence vanishes.  And at the horizon of `M = 1`, `Lam = 0`
the flux itself is NOT zero (a concrete witness), which is why the twin's pointwise claim is false and the
enlarged chart needs no boundary term at `f = 0`.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
-/

noncomputable section
namespace QW4S18

open BHS1.A5 BHS1.A6 BHS1.A7
open scoped ContDiff

theorem control_flux_divergence_zero {gam dF0 : ℝ} {δ : Var} {Kc : Set X}
    (hV : VarPG M Lam δ Kc) (b : Fin 4) :
    ∫ x, pd b (Jfl gam dF0 (vS s M Lam) δ b) x = 0 :=
  div_integral_zero_pg hV b

/-- the horizon point r = 2, theta = pi/2 of `M = 1`, `Lam = 0`. -/
def horizonPt : X := fun i => if i = 1 then (2 : ℝ) else if i = 2 then Real.pi / 2 else 0

/-- a variation whose only non-zero slot at the horizon point is `P_0 = 1`. -/
def deltaP : Var := ⟨0, 0, fun c _ => if c = 0 then 1 else 0, 0⟩

/-- **the flux is not zero at the horizon**: `J_0 = -gam F'(0) sqrt(-g) g^{0c} dP_c = sin(theta) r^2 = 4`
at `r = 2`, `theta = pi/2`.  So the twin's boundary condition at `f = 0` is not a property of the chart. -/
theorem control_flux_ne_zero_at_horizon :
    Jfl 1 1 (vS 1 1 0) deltaP 0 horizonPt = 4 := by
  simp [Jfl, deltaP, horizonPt, sgcf, Fin.sum_univ_four, Matrix.cons_val]
  norm_num

end QW4S18
