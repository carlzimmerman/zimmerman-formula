import drv1_a27_rays
import drv1_a27_clocks

/-! DRV1 A27: six altered statements given the true proofs. Each is false. Lean must refuse all six. -/
noncomputable section
open BHS1.A5 BHS1.A6 HIL1 FEQ1 OPR2 DRV1.A26
open Filter Set
open scoped Topology ContDiff
namespace DRV1.A27.Altered

/-- R1 with the edge at 6 M in place of 3 sqrt 3 M -/
theorem m1 : ∀ (M : ℝ) (x0 k0 : X), 0 < M → FromAfar M x0 k0 → impact M x0 k0 < 6 * M →
    ∃ (S : ℝ) (x k : ℝ → X), Whole M (Iio S) x k x0 k0 ∧ StrictAntiOn (fun s => rad (x s)) (Iio S) ∧
      Tendsto (fun s => rad (x s)) atBot atTop ∧ Tendsto (fun s => rad (x s)) (𝓝[<] S) (𝓝 0) := fallsIn

/-- R2 with the least radius above 4 M in place of 3 M -/
theorem m2 : ∀ (M : ℝ) (x0 k0 : X), 0 < M → FromAfar M x0 k0 → 3 * Real.sqrt 3 * M < impact M x0 k0 →
    ∃ (s1 : ℝ) (x k : ℝ → X), Whole M univ x k x0 k0 ∧ 0 < s1 ∧ 4 * M < rad (x s1) ∧
      StrictAntiOn (fun s => rad (x s)) (Iic s1) ∧ StrictMonoOn (fun s => rad (x s)) (Ici s1) ∧
      Tendsto (fun s => rad (x s)) atBot atTop ∧ Tendsto (fun s => rad (x s)) atTop atTop := turnsRound

/-- R3 with the circle at 2 M in place of 3 M -/
theorem m3 : ∀ (M : ℝ) (x0 k0 : X), 0 < M → FromAfar M x0 k0 → impact M x0 k0 = 3 * Real.sqrt 3 * M →
    ∃ x k : ℝ → X, Whole M univ x k x0 k0 ∧ StrictAnti (fun s => rad (x s)) ∧ (∀ s, 3 * M < rad (x s)) ∧
      Tendsto (fun s => rad (x s)) atBot atTop ∧ Tendsto (fun s => rad (x s)) atTop (𝓝 (2 * M)) := windsDown

/-- R6 from 4 M in place of 3 M -/
theorem m4 : ∀ (M : ℝ) (x0 k0 : X), 0 < M → Aim M x0 k0 → rad x0 ≤ 4 * M → Inward x0 k0 →
    ∃ (J : Set ℝ) (S : ℝ) (x k : ℝ → X), Whole M J x k x0 k0 ∧ 0 < S ∧ Ico 0 S ⊆ J ∧
      StrictAntiOn (fun s => rad (x s)) (Ico 0 S) ∧ Tendsto (fun s => rad (x s)) (𝓝[<] S) (𝓝 0) := closeIn

/-- R7 with 9 M^2 Lambda < 2 in place of < 1 -/
theorem m5 : ∀ s M Lam : ℝ, s ^ 2 = 1 → 0 < M → ∀ x ∈ D6 (BHW1.UW M Lam), Real.cos (x 2) = 0 →
    ((∃ kT kP : ℝ, kT ≠ 0 ∧ kP ≠ 0 ∧ ∑ b, ∑ c, g (vS s M Lam) b c x * ![kT, 0, 0, kP] b * ![kT, 0, 0, kP] c = 0 ∧
        ∀ a, ∑ b, ∑ c, Gam (vS s M Lam) a b c x * ![kT, 0, 0, kP] b * ![kT, 0, 0, kP] c = 0) ↔
      x 1 = 3 * M ∧ 9 * M ^ 2 * Lam < 2) := circles

/-- C1 with the clock forced onto E = 1 -/
theorem m6 : ∀ Lam mu gam K : ℝ, K ≠ 0 → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 → ∀ (M : ℝ) (I : Set ℝ) (v : ℝ → ℝ),
    IsOpen I → IsPreconnected I → I ⊆ Ioi 0 → ContDiffOn ℝ ∞ v I → (∀ r ∈ I, 0 < fS M Lam r + v r ^ 2) →
      (Stationary Lam mu gam K W F (D6 I) (gS v (fS M Lam)) Tc ↔
        ∃ E : ℝ, 0 < E ∧ ∀ x ∈ D6 I, rate v (fS M Lam) x ^ 2 = 1 ^ 2 - fS M Lam (x 1)) := everyClock
end DRV1.A27.Altered
