import ELV2.Unique
import ELV1.FormB3

/-!
# ELV2.Wire — uniqueness of the stationary points of form B's 3-D action (B4 wired to ELV1 addendum A1)

Lane ELV2 (closure_2026_12_10/ELV2_3d_uniqueness). Carl's decision (2026-12-10). Information only;
kappa = 1/2, 5.41 and L* FITTED.

ELV1 addendum A1 (`ELV1.D3.formB_stationary3_iff`, origin e4716ef59b) proves: for phi C^2 with grad phi != 0 on the
closed box and rho continuous, phi is a stationary point of form B's static functional
S[phi] = integral over the box of [ (a0^2/(8 pi G)) F(|grad phi|^2/a0^2) + rho phi ] iff
div(mu(|grad phi|/a0) grad phi) = 4 pi G rho on the open box.

* `flux_agree`: ELV2's J_B(grad phi) is ELV1's mu(sqrt(gsq phi)/a0) d_i phi, componentwise (definitional data).
* `stationary_is_weak`: a stationary point (ELV1's sense) is a weak solution in ELV2's Dirichlet class.
* `stationary_unique`: two stationary points with the same rho and the same boundary values agree on the box.
  The action's stationary point, where it exists, is unique: the field equation's solution is fixed by rho and the
  boundary data. Existence is not claimed (R-C1).
-/

open Set Filter Topology MeasureTheory Finset

namespace ELV2

variable {n : ℕ}

theorem openBox_eq (a b : Fin (n + 1) → ℝ) : ELV1.D3.openBox a b = openBox a b := rfl

theorem flux_agree (a0 : ℝ) (φ : (Fin (n + 1) → ℝ) → ℝ) :
    (fun i y => JB a0 (grad φ y) i) =
      fun i y => DRV1.muB (Real.sqrt (ELV1.D3.gsq φ y) / a0) * ELV1.D3.pdi φ i y := by
  funext i y
  simp only [JB, nrm, dot, grad, ELV1.D3.gsq, Pi.smul_apply, smul_eq_mul, sq]
  rfl

/-- a stationary point of form B's 3-D action (ELV1 A1's sense) is a weak solution, Dirichlet test class -/
theorem stationary_is_weak {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ : (Fin (n + 1) → ℝ) → ℝ}
    {a b : Fin (n + 1) → ℝ} (hab : a ≤ b) (hφ : ContDiff ℝ 2 φ) (hρ : ContinuousOn ρ (Icc a b))
    (hnz : ∀ x ∈ Icc a b, 0 < ELV1.D3.gsq φ x)
    (hst : ELV1.D3.Stationary3 (fun s => a0 ^ 2 / (8 * Real.pi * G) * DRV1.F (s / a0 ^ 2)) ρ a b φ) :
    IsWeakSol (JB a0) (fun x => 4 * Real.pi * G * ρ x) a b φ := by
  have hEL := (ELV1.D3.formB_stationary3_iff hG ha hab hφ hρ hnz).1 hst
  have hpi := Real.pi_pos
  have hW : IsOpen {x | 0 < ELV1.D3.gsq φ x} :=
    isOpen_lt continuous_const (ELV1.D3.contDiff_gsq hφ).continuous
  refine strong_is_weak_on hab hW hnz ?_ ?_
  · intro i
    have hF := (contDiffOn_const (c := 4 * Real.pi * G)).mul (ELV1.D3.flux_contDiffOn (G := G) ha hφ i)
    refine hF.congr (fun y hy => ?_)
    have e := ELV1.D3.flux_eq hG ha (show 0 < ELV1.D3.gsq φ y from hy) i
    have e2 := congrFun (congrFun (flux_agree a0 φ) i) y
    rw [e2, e]
    field_simp
  · intro x hx
    rw [flux_agree]
    exact hEL x hx

/-- UNIQUENESS OF THE STATIONARY POINT: two stationary points of form B's 3-D action on a box (C^2, grad != 0 on the
    closed box, same continuous rho) that agree on the boundary agree on the whole box -/
theorem stationary_unique {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) {ρ φ₁ φ₂ : (Fin (n + 1) → ℝ) → ℝ}
    {a b : Fin (n + 1) → ℝ} (hab : a ≤ b) (h1 : ContDiff ℝ 2 φ₁) (h2 : ContDiff ℝ 2 φ₂)
    (hρ : ContinuousOn ρ (Icc a b))
    (hnz1 : ∀ x ∈ Icc a b, 0 < ELV1.D3.gsq φ₁ x) (hnz2 : ∀ x ∈ Icc a b, 0 < ELV1.D3.gsq φ₂ x)
    (hs1 : ELV1.D3.Stationary3 (fun s => a0 ^ 2 / (8 * Real.pi * G) * DRV1.F (s / a0 ^ 2)) ρ a b φ₁)
    (hs2 : ELV1.D3.Stationary3 (fun s => a0 ^ 2 / (8 * Real.pi * G) * DRV1.F (s / a0 ^ 2)) ρ a b φ₂)
    (hbd : ∀ x ∈ Icc a b, x ∉ openBox a b → φ₁ x = φ₂ x) :
    ∀ x ∈ Icc a b, φ₁ x = φ₂ x :=
  formB_weak_unique ha hab (h1.of_le (by norm_num)) (h2.of_le (by norm_num))
    (stationary_is_weak hG ha hab h1 hρ hnz1 hs1) (stationary_is_weak hG ha hab h2 hρ hnz2 hs2) hbd

end ELV2
