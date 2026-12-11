import TKS1

/-! TKS1 MUTATE twin.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
This file must FAIL to compile, on the planted claim (the import succeeds). -/

open DJN1 TKS1 Filter Topology
open FPC1A6 (dt dx)
open scoped ContDiff

/-- M4 (planted): L5(a) claimed below k* (k^2 < Nb/l2) with the same real exponential, attempted with L5(a)'s proof -/
theorem M4_grows_below (D Nb l2 k : ℝ) (hD : 0 < D) (hNb : 0 < Nb) (hl : 0 < l2) (hk : k ^ 2 < Nb / l2) :
    let g := Real.sqrt (D * (l2 * k ^ 2 - Nb))
    0 < g ∧ ∀ t : ℝ,
      HasDerivAt (fun s => Real.exp (g * s)) (D * ((g / D) * Real.exp (g * t))) t ∧
      HasDerivAt (fun s => (g / D) * Real.exp (g * s)) (-(Nb - l2 * k ^ 2) * Real.exp (g * t)) t := by
  intro g
  have hpos : 0 < l2 * k ^ 2 - Nb := by
    have := (lt_div_iff₀ hl).1 hk; linarith
  have hprod : 0 < D * (l2 * k ^ 2 - Nb) := mul_pos hD hpos
  have hg : 0 < g := Real.sqrt_pos.2 hprod
  have hg2 : g ^ 2 = D * (l2 * k ^ 2 - Nb) := Real.sq_sqrt hprod.le
  refine ⟨hg, fun t => ⟨?_, ?_⟩⟩
  · have := ((hasDerivAt_id' t).const_mul g).exp
    refine this.congr_deriv ?_
    field_simp
  · have := (((hasDerivAt_id' t).const_mul g).exp).const_mul (g / D)
    refine this.congr_deriv ?_
    have hD0 : D ≠ 0 := hD.ne'
    rw [show g / D * (Real.exp (g * t) * (g * 1)) = g ^ 2 / D * Real.exp (g * t) by ring, hg2]
    field_simp; ring
