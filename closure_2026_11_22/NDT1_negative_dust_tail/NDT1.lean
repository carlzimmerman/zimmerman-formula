/-
NDT1 algebra certificate (2026-11-23). Lane closure_2026_11_22/NDT1_negative_dust_tail.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Certifies only algebraic steps the lane uses; no number or word.
c = mu_K^2/K > 0. L(Q) = c (Q-1)^2/2 is the K(Q) Lagrangian (QX17), L_Q = c (Q-1).
  K1 rho_K = Q L_Q - L = c (Q^2 - 1)/2 = c (Q-1) + L.
  K2 for Q > 0: rho_K < 0 iff Q < 1 (negative charge = negative K-sector energy density).
  K3 for 0 < Q < 1: rho_K + p_K = c Q (Q-1) < 0 (the K sector alone violates the NEC).
  K4 the summed density rho_K + W + Pi equals N_tot + L + W with N_tot = c (Q-1) + Pi (what gravitates is the total).
  E1 static frame, total: rho + p_r = N_tot + 2L >= 0 and rho + p_t = N_tot + 2L + PA >= 0 when N_tot >= 0, L >= 0, PA >= 0.
  S1 constraint: m >= 0, kap > 0, (m + k^2/kap) dh = 0 implies dh = 0 (the dust part is not perturbable apart from N_tot).
  S2 dispersion sign: K > 0, mu > 0, N0 >= 0, 0 <= s < 1, mu^2 <= s (2-s) k^2 implies
     -K N0 (mu^2 - s(2-s) k^2) / (mu^2 + (1-s)^2 k^2) >= 0.
  S3 rule-5 tail (N0 = N_tot = 0): omega^2 = 0.
  T0 the truncated tail (M' = 0, M > 0, r > 0): the dust numerator -2 M^2 r is negative (HRE1 T-S with M' = 0).
-/
import Mathlib

namespace NDT1

theorem K1_rhoK (c Q : ℝ) :
    Q * (c * (Q - 1)) - c * (Q - 1) ^ 2 / 2 = c * (Q ^ 2 - 1) / 2 ∧
    c * (Q ^ 2 - 1) / 2 = c * (Q - 1) + c * (Q - 1) ^ 2 / 2 := by
  constructor <;> ring

theorem K2_negative_iff (c Q : ℝ) (hc : 0 < c) (hQ : 0 < Q) :
    c * (Q ^ 2 - 1) / 2 < 0 ↔ Q < 1 := by
  constructor
  · intro h
    by_contra hn; push_neg at hn
    have : 0 ≤ Q ^ 2 - 1 := by nlinarith
    have : 0 ≤ c * (Q ^ 2 - 1) / 2 := by positivity
    linarith
  · intro h
    have : Q ^ 2 - 1 < 0 := by nlinarith
    have : c * (Q ^ 2 - 1) < 0 := mul_neg_of_pos_of_neg hc this
    linarith

theorem K3_NEC_K (c Q : ℝ) (hc : 0 < c) (hQ : 0 < Q) (h1 : Q < 1) :
    c * (Q ^ 2 - 1) / 2 + c * (Q - 1) ^ 2 / 2 = c * Q * (Q - 1) ∧ c * Q * (Q - 1) < 0 := by
  refine ⟨by ring, ?_⟩
  have : Q - 1 < 0 := by linarith
  have : c * Q * (Q - 1) = (c * Q) * (Q - 1) := by ring
  rw [this]; exact mul_neg_of_pos_of_neg (by positivity) (by linarith)

theorem K4_total (c Q W Pi : ℝ) :
    c * (Q ^ 2 - 1) / 2 + W + Pi = (c * (Q - 1) + Pi) + c * (Q - 1) ^ 2 / 2 + W := by ring

theorem E1_total_NEC (N L W PA : ℝ) (hN : 0 ≤ N) (hL : 0 ≤ L) (hPA : 0 ≤ PA) :
    0 ≤ (N + L + W) + (L - W) ∧ 0 ≤ (N + L + W) + (L - W + PA) := by
  constructor <;> nlinarith

theorem S1_constraint (m kap k dh : ℝ) (hm : 0 ≤ m) (hk : 0 < kap) (hk0 : k ≠ 0)
    (h : (m + k ^ 2 / kap) * dh = 0) : dh = 0 := by
  have hpos : 0 < k ^ 2 / kap := div_pos (by positivity) hk
  have hne : m + k ^ 2 / kap ≠ 0 := by linarith
  rcases mul_eq_zero.mp h with h1 | h1
  · exact absurd h1 hne
  · exact h1

theorem S2_dispersion_sign (K mu N0 s k : ℝ) (hK : 0 < K) (hmu : 0 < mu) (hN : 0 ≤ N0) (hs0 : 0 ≤ s) (hs1 : s < 1)
    (hk : mu ^ 2 ≤ s * (2 - s) * k ^ 2) :
    0 ≤ -K * N0 * (mu ^ 2 - s * (2 - s) * k ^ 2) / (mu ^ 2 + (1 - s) ^ 2 * k ^ 2) := by
  have hden : 0 < mu ^ 2 + (1 - s) ^ 2 * k ^ 2 := by positivity
  apply div_nonneg _ hden.le
  have h1 : mu ^ 2 - s * (2 - s) * k ^ 2 ≤ 0 := by linarith
  have h2 : 0 ≤ K * N0 := mul_nonneg hK.le hN
  nlinarith [mul_nonneg h2 (by linarith : (0:ℝ) ≤ -(mu ^ 2 - s * (2 - s) * k ^ 2))]

theorem S3_rule5_tail_neutral (K mu s k : ℝ) :
    -K * 0 * (mu ^ 2 - s * (2 - s) * k ^ 2) / (mu ^ 2 + (1 - s) ^ 2 * k ^ 2) = 0 := by ring

theorem T0_truncated_tail_negative_dust (r M : ℝ) (hr : 0 < r) (hM : 0 < M) :
    (0 : ℝ) * ((r ^ 2 + M) ^ 2 - r ^ 4) - 2 * M ^ 2 * r < 0 := by
  have : 0 < 2 * M ^ 2 * r := by positivity
  linarith

end NDT1
