import SOB1.DQ

/-!
# SOB1.NirBase — A2 stage R2: tools for Nirenberg's difference quotients on R^d

Translation of integrals, the weak gradient of the zero extension of U a on R^d, Cauchy-Schwarz in the form used, and
L^2 facts for compactly supported continuous multipliers.
-/

open MeasureTheory Real Set Filter Topology

namespace SOB1

namespace Box

variable {n : ℕ} (B : Box n)

/-- zero extension of a vector field in L^2(Q; R^d) -/
noncomputable def zeV (y : B.Y) : Pt n → Vec n := B.Q.indicator (y : Pt n → Vec n)

theorem zeV_memLp (y : B.Y) : MemLp (B.zeV y) 2 volume :=
  (memLp_indicator_iff_restrict B.Q_meas).2 (Lp.memLp y)

theorem integral_shift_mul (f g : Pt n → ℝ) (c : Pt n) : ∫ x, f (x + c) * g x = ∫ x, f x * g (x - c) := by
  rw [← integral_add_right_eq_self (fun x => f x * g (x - c)) c]
  simp

theorem pdi_shift (φ : Pt n → ℝ) (c : Pt n) (i : Fin (n + 1)) (x : Pt n) :
    ELV1.D3.pdi (fun y => φ (y + c)) i x = ELV1.D3.pdi φ i (x + c) := by
  unfold ELV1.D3.pdi; rw [fderiv_comp_add_right]

theorem cs_sqrt {f g : Pt n → ℝ} (hf0 : ∀ x, 0 ≤ f x) (hg0 : ∀ x, 0 ≤ g x) (hf : MemLp f 2 volume)
    (hg : MemLp g 2 volume) : ∫ x, f x * g x ≤ sqrt (∫ x, f x ^ 2) * sqrt (∫ x, g x ^ 2) := by
  have h := integral_mul_le_Lp_mul_Lq_of_nonneg (μ := volume) (p := 2) (q := 2) Real.HolderConjugate.two_two
    (Eventually.of_forall hf0) (Eventually.of_forall hg0) (by simpa using hf) (by simpa using hg)
  simp only [Real.rpow_two] at h
  rwa [Real.sqrt_eq_rpow, Real.sqrt_eq_rpow, show (1:ℝ) / 2 = 1 / 2 from rfl]

/-- the weak gradient of the zero extension of U a, against test functions on Q, as integrals over R^d -/
theorem ze_weak (a : V n) {φ : Pt n → ℝ} (hφ : ELV1.D3.IsTestU B.Q φ) (i : Fin (n + 1)) :
    ∫ x, B.ze (B.U a) x * ELV1.D3.pdi φ i x = -∫ x, B.zeV (B.Grad a) x i * φ x := by
  have h := B.U_weak a hφ i
  have e1 : (fun x => B.ze (B.U a) x * ELV1.D3.pdi φ i x)
      = B.Q.indicator (fun x => (B.U a : Pt n → ℝ) x * ELV1.D3.pdi φ i x) := by
    funext x; by_cases hq : x ∈ B.Q <;> simp [ze, hq]
  have e2 : (fun x => B.zeV (B.Grad a) x i * φ x)
      = B.Q.indicator (fun x => (B.Grad a : Pt n → Vec n) x i * φ x) := by
    funext x; by_cases hq : x ∈ B.Q <;> simp [zeV, hq]
  rw [e1, e2, integral_indicator B.Q_meas, integral_indicator B.Q_meas]
  exact h

end Box

end SOB1
