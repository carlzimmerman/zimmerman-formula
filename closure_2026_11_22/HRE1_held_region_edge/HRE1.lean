/-
HRE1 algebra certificate (2026-11-22). Lane closure_2026_11_22/HRE1_held_region_edge.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Certifies only algebraic steps the lane uses; no number or word.
  G1 Gauss: enclosed polarization charge 4 pi R^2 P(R) is zero when P(R) = 0.
  G2 gate square: with s = sqrt(2m) > 0 and a = sqrt W(P_X), the gate force a^2 + 2 a N/s + N^2/s^2 = (a + N/s)^2 >= 0.
  G3 gate zero: if a > 0 the gate force vanishes only for N = -a s < 0 (negative skin charge).
  S1 static slaving, law form: a0 s/(1-s) = g with 0 <= s < 1, a0 > 0 gives s (a0 + g) = g; so s = 0 iff g = 0.
  T1 spherical static (T-S): r > 0, M > 0, M' r^4 + 2 M^2 r <= 0 (div P <= 0) implies
     M' ((r^2+M)^2 - r^4) - 2 M^2 r < 0 (N_dust < 0).
  T2 law-on exterior (E4): r > 0, M > 0, M' ((r^2+M)^2 - r^4) = 2 M^2 r implies M' > 0 and M' r^4 + 2 M^2 r > 0.
  X1 deep bound (T-X): y >= 0, y^2/(1+y) >= c implies y^2 >= c.
  B1 Bernoulli (T-B): v^2 = -2 I with I > 0 is impossible.
-/
import Mathlib

namespace HRE1

theorem G1_gauss (R P : ℝ) (hP : P = 0) : 4 * Real.pi * R ^ 2 * P = 0 := by
  rw [hP]; ring

theorem G2_gate_square (a s N : ℝ) (hs : 0 < s) :
    a ^ 2 + 2 * a * N / s + N ^ 2 / s ^ 2 = (a + N / s) ^ 2 ∧ 0 ≤ a ^ 2 + 2 * a * N / s + N ^ 2 / s ^ 2 := by
  have hs0 : s ≠ 0 := ne_of_gt hs
  have e : a ^ 2 + 2 * a * N / s + N ^ 2 / s ^ 2 = (a + N / s) ^ 2 := by field_simp; ring
  exact ⟨e, by rw [e]; exact sq_nonneg _⟩

theorem G3_gate_zero_needs_negative (a s N : ℝ) (hs : 0 < s) (ha : 0 < a)
    (h0 : a ^ 2 + 2 * a * N / s + N ^ 2 / s ^ 2 = 0) : N < 0 := by
  have e := (G2_gate_square a s N hs).1
  rw [e] at h0
  have h1 : a + N / s = 0 := pow_eq_zero_iff (n := 2) (by norm_num) |>.mp h0
  have h2 : N = -(a * s) := by
    have hs0 : s ≠ 0 := ne_of_gt hs
    field_simp at h1; linarith
  rw [h2]; have := mul_pos ha hs; linarith

theorem S1_slaving (a0 s g : ℝ) (ha : 0 < a0) (hs1 : s < 1) (h : a0 * s / (1 - s) = g) :
    s * (a0 + g) = g ∧ (s = 0 ↔ g = 0) := by
  have h1 : (1 - s) ≠ 0 := by linarith
  have hg : g * (1 - s) = a0 * s := by rw [← h]; field_simp
  refine ⟨by linarith, ?_⟩
  constructor
  · intro hs; rw [hs] at hg; nlinarith [hg]
  · intro hg0; rw [hg0] at hg
    have : a0 * s = 0 := by linarith
    rcases mul_eq_zero.mp this with h2 | h2
    · linarith
    · exact h2

theorem T1_static_edge_needs_negative_dust (r M Mp : ℝ) (hr : 0 < r) (hM : 0 < M)
    (hdiv : Mp * r ^ 4 + 2 * M ^ 2 * r ≤ 0) :
    Mp * ((r ^ 2 + M) ^ 2 - r ^ 4) - 2 * M ^ 2 * r < 0 := by
  have hr4 : 0 < r ^ 4 := by positivity
  have hMp : Mp < 0 := by
    by_contra hc; push_neg at hc
    have : 0 < 2 * M ^ 2 * r := by positivity
    nlinarith [mul_nonneg hc hr4.le]
  have hq : 0 < (r ^ 2 + M) ^ 2 - r ^ 4 := by
    have : (r ^ 2 + M) ^ 2 - r ^ 4 = M * (2 * r ^ 2 + M) := by ring
    rw [this]; positivity
  have h1 : Mp * ((r ^ 2 + M) ^ 2 - r ^ 4) < 0 := mul_neg_of_neg_of_pos hMp hq
  have h2 : 0 < 2 * M ^ 2 * r := by positivity
  linarith

theorem T2_law_on_exterior_positive (r M Mp : ℝ) (hr : 0 < r) (hM : 0 < M)
    (h : Mp * ((r ^ 2 + M) ^ 2 - r ^ 4) = 2 * M ^ 2 * r) :
    0 < Mp ∧ 0 < Mp * r ^ 4 + 2 * M ^ 2 * r := by
  have hq : 0 < (r ^ 2 + M) ^ 2 - r ^ 4 := by
    have : (r ^ 2 + M) ^ 2 - r ^ 4 = M * (2 * r ^ 2 + M) := by ring
    rw [this]; positivity
  have h2 : 0 < 2 * M ^ 2 * r := by positivity
  have hMp : 0 < Mp := by
    by_contra hc; push_neg at hc
    have : Mp * ((r ^ 2 + M) ^ 2 - r ^ 4) ≤ 0 := mul_nonpos_of_nonpos_of_nonneg hc hq.le
    linarith
  refine ⟨hMp, ?_⟩
  have : 0 < Mp * r ^ 4 := by positivity
  linarith

theorem X1_deep_bound (y c : ℝ) (hy : 0 ≤ y) (h : c ≤ y ^ 2 / (1 + y)) : c ≤ y ^ 2 := by
  have h1 : 0 < 1 + y := by linarith
  have h2 : y ^ 2 / (1 + y) ≤ y ^ 2 := by
    rw [div_le_iff₀ h1]; nlinarith [sq_nonneg y]
  linarith

theorem B1_bernoulli (v I : ℝ) (hI : 0 < I) : ¬ (v ^ 2 = -2 * I) := by
  intro h; nlinarith [sq_nonneg v]

end HRE1
