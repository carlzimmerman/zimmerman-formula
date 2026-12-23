import Mathlib

/-!
# OPR10: charge that feels no push has one density; a shell inside pushes at least at the point rate

Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

The clock field `X` has an energy density `e (X, grad X)`. The action gives the charge as
`4 pi G rho = div (flux) - dV`, with `flux x = F (X x) (grad X x)` and `dV x = V (X x) (grad X x)`.
For the plain clock `F s p = p / (1 + |p|/a0)`, `V s p = mu^2 s`; CLF3's term has other `F` and `V`
of the same arguments. Nothing in it asks whether the charge is held or falls.
-/

namespace OPR10

open Set

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- The charge that goes with a clock field, for any law `F` and any restoring part `V`. `dv` stands for a
divergence: any map that reads only the derivative of the flux at the point. -/
noncomputable def charge (dv : (E →L[ℝ] (E →L[ℝ] ℝ)) → ℝ) (F : ℝ → (E →L[ℝ] ℝ) → (E →L[ℝ] ℝ))
    (V : ℝ → (E →L[ℝ] ℝ) → ℝ) (X : E → ℝ) (x : E) : ℝ :=
  dv (fderiv ℝ (fun y => F (X y) (fderiv ℝ X y)) x) - V (X x) (fderiv ℝ X x)

/-- **No push, one density.** If the clock's pull vanishes on a connected open region, the charge has the same
density at any two points there, whatever the law `F` and the restoring part `V`. -/
theorem no_push_one_density (dv : (E →L[ℝ] (E →L[ℝ] ℝ)) → ℝ)
    (F : ℝ → (E →L[ℝ] ℝ) → (E →L[ℝ] ℝ)) (V : ℝ → (E →L[ℝ] ℝ) → ℝ) (X : E → ℝ) {U : Set E}
    (hU : IsOpen U) (hc : IsPreconnected U) (hd : DifferentiableOn ℝ X U)
    (h0 : ∀ x ∈ U, fderiv ℝ X x = 0) {x y : E} (hx : x ∈ U) (hy : y ∈ U) :
    charge dv F V X x = charge dv F V X y := by
  have hX : ∀ z ∈ U, X z = X x := fun z hz => hU.is_const_of_fderiv_eq_zero hc hd h0 hz hx
  have hflux : ∀ z ∈ U, fderiv ℝ (fun w => F (X w) (fderiv ℝ X w)) z = 0 := by
    intro z hz
    have hev : (fun w => F (X w) (fderiv ℝ X w)) =ᶠ[nhds z] fun _ => F (X x) 0 := by
      filter_upwards [hU.mem_nhds hz] with w hw
      rw [hX w hw, h0 w hw]
    rw [hev.fderiv_eq]
    exact fderiv_const_apply _
  unfold charge
  rw [hflux x hx, hflux y hy, h0 x hx, h0 y hy, hX y hy]

/-- Turned round: where the density of the charge differs between two points of a connected open region, the
clock pushes somewhere in it. -/
theorem uneven_charge_is_pushed (dv : (E →L[ℝ] (E →L[ℝ] ℝ)) → ℝ)
    (F : ℝ → (E →L[ℝ] ℝ) → (E →L[ℝ] ℝ)) (V : ℝ → (E →L[ℝ] ℝ) → ℝ) (X : E → ℝ) {U : Set E}
    (hU : IsOpen U) (hc : IsPreconnected U) (hd : DifferentiableOn ℝ X U)
    {x y : E} (hx : x ∈ U) (hy : y ∈ U) (hne : charge dv F V X x ≠ charge dv F V X y) :
    ∃ z ∈ U, fderiv ℝ X z ≠ 0 := by
  by_contra h
  push Not at h
  exact hne (no_push_one_density dv F V X hU hc hd h hx hy)

/-- Push of a thin shell of charge at `s = mu r'` on a body outside it at `t = mu d`, over the shell's own pull,
in the linear regime (Yukawa's field of a shell). -/
noncomputable def shellPush (s t : ℝ) : ℝ := Real.sinh s / s * ((1 + t) * Real.exp (-t))

/-- **A shell inside pushes at least at the point rate** `(1 + mu d) exp (-mu d)`. -/
theorem shell_at_least_point {s t : ℝ} (hs : 0 < s) (ht : 0 ≤ t) :
    (1 + t) * Real.exp (-t) ≤ shellPush s t := by
  have h1 : 1 ≤ Real.sinh s / s := (one_le_div hs).2 (Real.self_le_sinh_iff.2 hs.le)
  have h2 : 0 ≤ (1 + t) * Real.exp (-t) := by positivity
  simpa [shellPush] using mul_le_mul_of_nonneg_right h1 h2

/-- Altered statement, disproved: "a clock without push allows any density" is false. With `V s p = s` on the line,
a field without push cannot carry two densities. -/
theorem twin_free_charge_any_density_false :
    ¬ ∀ a b : ℝ, ∃ X : ℝ → ℝ, Differentiable ℝ X ∧ (∀ x, fderiv ℝ X x = 0) ∧
      charge (fun _ => 0) (fun _ p => p) (fun s _ => s) X 0 = a ∧
      charge (fun _ => 0) (fun _ p => p) (fun s _ => s) X 1 = b := by
  intro h
  obtain ⟨X, hd, h0, ha, hb⟩ := h 0 1
  have := no_push_one_density (fun _ => 0) (fun _ p => p) (fun s _ => s) X isOpen_univ isPreconnected_univ
    hd.differentiableOn (fun x _ => h0 x) (mem_univ (0 : ℝ)) (mem_univ (1 : ℝ))
  rw [ha, hb] at this
  norm_num at this

/-- Without the restoring part (`mu = 0`) the same field carries no charge at all where there is no push. -/
theorem no_stiffness_no_free_charge (dv : (E →L[ℝ] (E →L[ℝ] ℝ)) → ℝ) (hdv : dv 0 = 0)
    (F : ℝ → (E →L[ℝ] ℝ) → (E →L[ℝ] ℝ)) (X : E → ℝ) {U : Set E}
    (hU : IsOpen U) (hc : IsPreconnected U) (hd : DifferentiableOn ℝ X U)
    (h0 : ∀ x ∈ U, fderiv ℝ X x = 0) {x : E} (hx : x ∈ U) :
    charge dv F (fun _ _ => 0) X x = 0 := by
  have hX : ∀ z ∈ U, X z = X x := fun z hz => hU.is_const_of_fderiv_eq_zero hc hd h0 hz hx
  have hev : (fun w => F (X w) (fderiv ℝ X w)) =ᶠ[nhds x] fun _ => F (X x) 0 := by
    filter_upwards [hU.mem_nhds hx] with w hw
    rw [hX w hw, h0 w hw]
  unfold charge
  rw [hev.fderiv_eq, show fderiv ℝ (fun _ : E => F (X x) 0) x = 0 from fderiv_const_apply _, hdv, sub_zero]

end OPR10

#print axioms OPR10.no_push_one_density
#print axioms OPR10.uneven_charge_is_pushed
#print axioms OPR10.shell_at_least_point
#print axioms OPR10.twin_free_charge_any_density_false
#print axioms OPR10.no_stiffness_no_free_charge
