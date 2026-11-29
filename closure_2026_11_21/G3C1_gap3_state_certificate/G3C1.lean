/-
G3C1: Lean certificate of the state of gap 3 (building the standing halo) on 2026-11-23.
kappa = 1/2 FITTED; not theory closed. Adopts nothing.

This certifies algebra and printed graded numbers. It does not certify any simulation, and it derives nothing about
kappa: kappa enters as a hypothesis (FITTED). The theory is NOT closed. What it certifies is why the dwarf shortfall
found by CLA2-CLA4, ESW1, DRQ1 and SNK1 is structural.

  T1  the a0 law's held-charge fraction X(x) = (sqrt(1 + 4 x^2) - 1)/2 obeys X^2 + X = x^2, is positive for x > 0,
      and is strictly increasing on x >= 0
  T2  with R_k proportional to M^(1/3) and r_M = sqrt(G M_b / a0) proportional to M^(1/2) (written with m = M^(1/6)),
      x_k = R_k / r_M = (A/B)/m, so x_k falls as the mass rises
  T3  so the law's demand per baryon X(x_k) is strictly larger for a lighter galaxy, and a delivered charge per baryon
      that is the same at every mass gives a delivery D = S / X(x_k) that is strictly smaller for the lighter galaxy
  T4  a mass-independent gain G cannot lift a dwarf to the band floor (0.794) while keeping a giant at or below the
      ceiling (1.26) once D_giant * 0.794 > 1.26 * D_dwarf; instance: DRQ1's canonical 9.0 D_ext 0.5504 and CLA2's
      10.45 value 1.163 admit no such G
  T5  SNK1's lowest measured eps-0.5 giant gain (2.34) on the lower 10.45 reference (0.559, SNK1's own control)
      still oversupplies: 0.559 x 2.34 > 1.26
  T6  with rho_L = Lambda c^2 / (8 pi G) and a0^2 = kappa^2 c^2 G rho_L, kappa = 1/2 gives Lambda = 32 pi a0^2 / c^4
      (the identity only; kappa = 1/2 is the hypothesis, not a result)
-/
import Mathlib

namespace G3C1

noncomputable def X (x : ℝ) : ℝ := (Real.sqrt (1 + 4 * x ^ 2) - 1) / 2

theorem T1_relation (x : ℝ) : X x ^ 2 + X x = x ^ 2 := by
  unfold X
  have h : Real.sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := Real.sq_sqrt (by positivity)
  set s := Real.sqrt (1 + 4 * x ^ 2)
  have e : ((s - 1) / 2) ^ 2 + (s - 1) / 2 = (s ^ 2 - 1) / 4 := by ring
  rw [e, h]; ring

theorem T1_pos (x : ℝ) (hx : 0 < x) : 0 < X x := by
  unfold X
  have h : Real.sqrt 1 < Real.sqrt (1 + 4 * x ^ 2) :=
    Real.sqrt_lt_sqrt (by norm_num) (by nlinarith)
  rw [Real.sqrt_one] at h
  linarith

theorem T1_mono (x y : ℝ) (hx : 0 ≤ x) (hxy : x < y) : X x < X y := by
  unfold X
  have h : Real.sqrt (1 + 4 * x ^ 2) < Real.sqrt (1 + 4 * y ^ 2) :=
    Real.sqrt_lt_sqrt (by positivity) (by nlinarith)
  linarith

noncomputable def xk (A B m : ℝ) : ℝ := (A * m ^ 2) / (B * m ^ 3)

theorem T2_scaling (A B m : ℝ) (hB : 0 < B) (hm : 0 < m) : xk A B m = (A / B) / m := by
  unfold xk
  field_simp

theorem T2_falls (A B m1 m2 : ℝ) (hA : 0 < A) (hB : 0 < B) (h1 : 0 < m1) (h12 : m1 < m2) :
    xk A B m2 < xk A B m1 := by
  rw [T2_scaling A B m1 hB h1, T2_scaling A B m2 hB (by linarith)]
  have hc : 0 < A / B := div_pos hA hB
  gcongr

theorem T3_demand (A B m1 m2 : ℝ) (hA : 0 < A) (hB : 0 < B) (h1 : 0 < m1) (h12 : m1 < m2) :
    X (xk A B m2) < X (xk A B m1) := by
  apply T1_mono
  · rw [T2_scaling A B m2 hB (by linarith)]; exact le_of_lt (div_pos (div_pos hA hB) (by linarith))
  · exact T2_falls A B m1 m2 hA hB h1 h12

theorem T3_delivery (A B S m1 m2 : ℝ) (hA : 0 < A) (hB : 0 < B) (hS : 0 < S) (h1 : 0 < m1)
    (h12 : m1 < m2) : S / X (xk A B m1) < S / X (xk A B m2) := by
  have hpos : 0 < X (xk A B m2) := by
    apply T1_pos; rw [T2_scaling A B m2 hB (by linarith)]; exact div_pos (div_pos hA hB) (by linarith)
  have hlt := T3_demand A B m1 m2 hA hB h1 h12
  gcongr

theorem T4_general (d1 d2 G a b : ℝ) (hd1 : 0 ≤ d1) (hd2 : 0 ≤ d2)
    (h1 : a ≤ G * d1) (h2 : G * d2 ≤ b) : d2 * a ≤ b * d1 := by
  nlinarith [mul_le_mul_of_nonneg_left h1 hd2, mul_le_mul_of_nonneg_right h2 hd1]

theorem T4_instance : ¬ ∃ G : ℝ, 0 < G ∧ (0.794 : ℝ) ≤ G * 0.5504 ∧ G * 1.163 ≤ (1.26 : ℝ) := by
  rintro ⟨G, hG, h1, h2⟩
  nlinarith

theorem T5_snk1_lower_reference : (0.559 : ℝ) * 2.34 > 1.26 := by norm_num

theorem T6_lambda (c G Λ κ a0 ρ : ℝ) (hc : 0 < c) (hG : 0 < G)
    (hρ : ρ = Λ * c ^ 2 / (8 * Real.pi * G)) (ha : a0 ^ 2 = κ ^ 2 * c ^ 2 * G * ρ) (hk : κ = 1 / 2) :
    Λ = 32 * Real.pi * a0 ^ 2 / c ^ 4 := by
  have hp : 0 < Real.pi := Real.pi_pos
  subst hk; subst hρ
  rw [ha]
  field_simp
  ring

/-- T7 (EFD1): the boost that delivers dwarfs (A3) oversupplies the 10.45 giant (1.53 > 1.26, canonical z 0 k 2), and
at the smaller boost A2 the forest misses its gate by thousands (HB3 canonical D - 2 SE = 26013 - 2 x 2010 > 4). -/
theorem T7_efd1 : (1.53 : ℝ) > 1.26 ∧ (26013 : ℝ) - 2 * 2010 > 4 := by
  constructor <;> norm_num

end G3C1
