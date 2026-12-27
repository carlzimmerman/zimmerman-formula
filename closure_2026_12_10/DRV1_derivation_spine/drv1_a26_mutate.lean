import drv1_a26b_join

/-! DRV1 A26: six altered statements given the true proofs (m5, m6: second freeze). Lean must refuse all six. -/
noncomputable section
open BHS1.A5 BHS1.A6 HIL1 FEQ1 OPR2
open scoped ContDiff
namespace DRV1.A26.Altered

/-- J1 with the opposite sign of the cosmological constant in the answer -/
theorem m1 : ∀ Lam mu gam K : ℝ, K ≠ 0 → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 → ∀ (I : Set ℝ) (v s : ℝ → ℝ), IsOpen I →
    IsPreconnected I → I ⊆ Set.Ioi 0 → ContDiffOn ℝ ∞ v I → ContDiffOn ℝ ∞ s I → (∀ r ∈ I, 0 < s r + v r ^ 2) →
      (Stationary Lam mu gam K W F (D6 I) (gS v s) Tc ↔
        ∃ E M : ℝ, 0 < E ∧ ∀ r ∈ I, s r = fS M (-Lam) r ∧ s r + v r ^ 2 = E ^ 2) := metricForced

/-- J1 without K ≠ 0 -/
theorem m2 : ∀ Lam mu gam K : ℝ, ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 → ∀ (I : Set ℝ) (v s : ℝ → ℝ), IsOpen I →
    IsPreconnected I → I ⊆ Set.Ioi 0 → ContDiffOn ℝ ∞ v I → ContDiffOn ℝ ∞ s I → (∀ r ∈ I, 0 < s r + v r ^ 2) →
      (Stationary Lam mu gam K W F (D6 I) (gS v s) Tc ↔
        ∃ E M : ℝ, 0 < E ∧ ∀ r ∈ I, s r = fS M Lam r ∧ s r + v r ^ 2 = E ^ 2) := metricForced

/-- J2 with the time of the line element turned the wrong way, dt = (dT + (v/f) dr)/E -/
theorem m3 : ∀ (M Lam E : ℝ) (I : Set ℝ) (v s : ℝ → ℝ), 0 < E → IsOpen I → IsPreconnected I → I ⊆ Set.Ioi 0 →
    ContDiffOn ℝ ∞ v I → (∀ r ∈ I, s r = fS M Lam r ∧ s r + v r ^ 2 = E ^ 2) →
      (∀ x ∈ D6 I, fS M Lam (x 1) ≠ 0 → ∀ u : X, ∑ a, ∑ b, low (gS v s) a b x * u a * u b =
        -fS M Lam (x 1) * ((u 0 + v (x 1) / fS M Lam (x 1) * u 1) / E) ^ 2 + u 1 ^ 2 / fS M Lam (x 1) +
          x 1 ^ 2 * (u 2 ^ 2 + Real.sin (x 2) ^ 2 * u 3 ^ 2)) :=
  fun M Lam E I v s hE hI hc hp hv h => (sameHole M Lam E I v s hE hI hc hp hv h).1

/-- J3 with u.chi = -E in place of -1 -/
theorem m4 : ∀ Lam mu gam K M E : ℝ, 0 < E → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 → ∀ I : Set ℝ, IsOpen I →
    (∀ r ∈ I, 0 < r ∧ fS M Lam r < E ^ 2) →
      MBg (D6 I) (gE E M Lam) Tc lam0 ∧ Stationary Lam mu gam K W F (D6 I) (gE E M Lam) Tc ∧
        ∀ x ∈ D6 I, FEQ1.Qc (gE E M Lam) Tc x = 1 ∧ (∀ m, (bj (gE E M Lam) Tc lam0 x).A m = 0) ∧
          (∀ m, clockCur mu K (gE E M Lam) Tc m x = 0) ∧ (∀ a b, pd 0 (gE E M Lam a b) x = 0) ∧
            (bj (gE E M Lam) Tc lam0 x).nl 0 = -E := clockFree

/-- J4 with the radius of the second case 1/Lam in place of 1/sqrt(Lam) -/
theorem m5 : ∀ Lam mu gam K : ℝ, K ≠ 0 → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 → ∀ (I : Set ℝ) (v s R : ℝ → ℝ), IsOpen I →
    IsPreconnected I → I.Nonempty → ContDiffOn ℝ ∞ v I → ContDiffOn ℝ ∞ s I → ContDiffOn ℝ ∞ R I →
      (∀ y ∈ I, 0 < R y ∧ 0 < s y + v y ^ 2) → Stationary Lam mu gam K W F (D6 I) (gR v s R) Tc →
        (∃ E M : ℝ, 0 < E ∧ ∀ y ∈ I, deriv R y ≠ 0 ∧ deriv R y ^ 2 * s y = fS M Lam (R y) ∧
            deriv R y ^ 2 * (s y + v y ^ 2) = E ^ 2) ∨
          (0 < Lam ∧ ∀ y ∈ I, R y = Lam⁻¹) := radiusFree

/-- J6 with s = 1 + Lam y^2 in place of 1 - Lam y^2 -/
theorem m6 : ∀ Lam mu gam K : ℝ, 0 < Lam → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 →
    MBg (D6 Set.univ) (gR (fun y => Real.sqrt Lam * y) (fun y => 1 + Lam * y ^ 2) fun _ => (Real.sqrt Lam)⁻¹) Tc lam0 ∧
      Stationary Lam mu gam K W F (D6 Set.univ)
        (gR (fun y => Real.sqrt Lam * y) (fun y => 1 + Lam * y ^ 2) fun _ => (Real.sqrt Lam)⁻¹) Tc := otherSpace
end DRV1.A26.Altered
