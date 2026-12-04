import Mathlib
/-!
H2N1 MUTATE (planted twin; MUST FAIL to compile). Criteria d10bb6a4cc, section 6.
M1: L4 with the hypothesis G > 0 removed (the sign of the Pi^6 stiffness left free).
M2: L1 with the hypotheses h_i ≥ K removed (W's convexity dropped).
M3: L3 with G > 0 flipped to G < 0.
The proofs are those of H2N1.lean, unchanged. kappa = 1/2 and 5.41 FITTED. Adopts nothing.
-/

namespace H2N1M

noncomputable def root0 (K G rho q k : ℝ) : ℝ := rho * (k * (1 + G * q) / q - K)
noncomputable def c2 (K G rho nu : ℝ) : ℝ := rho * G * K / (K + G * nu)

theorem M1_root0_pos_sign_free (K G rho q k : ℝ) (hK : 0 < K) (hrho : 0 < rho) (hq : 0 < q)
    (hk : 0 < k) (hKq : K * q ≤ k) : 0 < root0 K G rho q k := by
  unfold root0
  have e : k * (1 + G * q) / q - K = (k - K * q) / q + G * k := by
    field_simp; ring
  rw [e]
  have : 0 ≤ (k - K * q) / q := div_nonneg (by linarith) hq.le
  positivity

theorem M2_SP_posdef_no_convexity (K G h1 h2 h3 x1 x2 x3 v1 v2 v3 : ℝ) (hK : 0 < K) (hG : 0 ≤ G)
    (hv : 0 < v1 ^ 2 + v2 ^ 2 + v3 ^ 2) :
    0 < h1 * v1 ^ 2 + h2 * v2 ^ 2 + h3 * v3 ^ 2 + G * (x1 * v1 + x2 * v2 + x3 * v3) ^ 2 := by
  have a4 : 0 ≤ G * (x1 * v1 + x2 * v2 + x3 * v3) ^ 2 := mul_nonneg hG (sq_nonneg _)
  have a5 : 0 < K * (v1 ^ 2 + v2 ^ 2 + v3 ^ 2) := mul_pos hK hv
  nlinarith

theorem M3_c2_pos_flipped (K G rho nu : ℝ) (hK : 0 < K) (hG : G < 0) (hrho : 0 < rho) (hnu : 0 ≤ nu) :
    0 < c2 K G rho nu := by
  unfold c2
  have : 0 < K + G * nu := by nlinarith
  positivity

end H2N1M
