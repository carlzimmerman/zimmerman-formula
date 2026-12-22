/-
NWT14: the inverse problem (CANDIDATES.md, nwt14.py). What is exact.
1. The certificate: for every vector y, the misfit of every allowed model is at least 2 y.w - |y|^2 - 2 h, h = the most y.m can be in the class.
2. h itself: for non-negative steps with a capped sum, y.m is at most cap * (largest gain), and for free steps with no positive gain it is at most 0.
3. Reading A: what cold adds under the law, D = F(M,q) - F(M_b,q) with F(M,q) = M/2 + sqrt(M^2/4 + M q), q = a0 r^2/G, is >= 0 and never falls outward.
4. The printed certified floors against the line 73.68 (literals of nwt14.out).
Lean certifies these statements, not the data, the response matrix or the floating-point evaluation of h. Says nothing about nature.
Build: compile.sh
-/
import Mathlib

namespace NWT14

open Finset

/-- weak duality: a bound that holds for every model m whose gain along y is at most h -/
theorem certificate {n : ℕ} (w y m : Fin n → ℝ) {h : ℝ} (hm : ∑ i, y i * m i ≤ h) :
    2 * ∑ i, y i * w i - ∑ i, y i ^ 2 - 2 * h ≤ ∑ i, (w i - m i) ^ 2 := by
  have key : ∑ i, (w i - m i) ^ 2 - (2 * ∑ i, y i * w i - ∑ i, y i ^ 2 - 2 * ∑ i, y i * m i) = ∑ i, (w i - m i - y i) ^ 2 := by
    simp only [Finset.mul_sum, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun i _ => by ring
  have pos : 0 ≤ ∑ i, (w i - m i - y i) ^ 2 := Finset.sum_nonneg fun i _ => sq_nonneg _
  linarith

/-- capped, non-negative steps x with gains c <= g, g >= 0: the total gain is at most U g -/
theorem capped_gain {ι : Type*} (s : Finset ι) (x c : ι → ℝ) {U g : ℝ} (hx : ∀ i ∈ s, 0 ≤ x i) (hU : ∑ i ∈ s, x i ≤ U)
    (hc : ∀ i ∈ s, c i ≤ g) (hg : 0 ≤ g) : ∑ i ∈ s, c i * x i ≤ U * g := by
  calc ∑ i ∈ s, c i * x i ≤ ∑ i ∈ s, g * x i := Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hc i hi) (hx i hi)
    _ = g * ∑ i ∈ s, x i := by rw [Finset.mul_sum]
    _ ≤ g * U := mul_le_mul_of_nonneg_left hU hg
    _ = U * g := mul_comm _ _

/-- free, non-negative steps with no positive gain add no gain at all -/
theorem free_gain {ι : Type*} (s : Finset ι) (x c : ι → ℝ) (hx : ∀ i ∈ s, 0 ≤ x i) (hc : ∀ i ∈ s, c i ≤ 0) : ∑ i ∈ s, c i * x i ≤ 0 :=
  Finset.sum_nonpos fun i hi => mul_nonpos_of_nonpos_of_nonneg (hc i hi) (hx i hi)

/-- the enclosed mass that the law's field shows -/
noncomputable def F (M q : ℝ) : ℝ := M / 2 + Real.sqrt (M ^ 2 / 4 + M * q)

/-- F solves the law: F^2 = M (F + q), i.e. g^2/(a0 + g) = g_N -/
theorem F_law {M q : ℝ} (hM : 0 ≤ M) (hq : 0 ≤ q) : F M q ^ 2 = M * (F M q + q) := by
  have h : 0 ≤ M ^ 2 / 4 + M * q := by positivity
  have := Real.sq_sqrt h
  unfold F
  nlinarith

/-- more mass, more field mass -/
theorem F_mono {M N q : ℝ} (hM : 0 ≤ M) (hMN : M ≤ N) (hq : 0 ≤ q) : F M q ≤ F N q := by
  unfold F
  have : Real.sqrt (M ^ 2 / 4 + M * q) ≤ Real.sqrt (N ^ 2 / 4 + N * q) := by
    apply Real.sqrt_le_sqrt
    have := mul_le_mul_of_nonneg_right hMN hq
    nlinarith
  linarith

/-- the growth of F with q at fixed mass is larger for the larger mass -/
theorem F_supermodular {M N q p : ℝ} (hM : 0 ≤ M) (hMN : M ≤ N) (hq : 0 ≤ q) (hqp : q ≤ p) : F N q - F M q ≤ F N p - F M p := by
  have hN : 0 ≤ N := hM.trans hMN
  have hp : 0 ≤ p := hq.trans hqp
  unfold F
  set a := Real.sqrt (N ^ 2 / 4 + N * q) with ha
  set b := Real.sqrt (M ^ 2 / 4 + M * p) with hb
  set c := Real.sqrt (N ^ 2 / 4 + N * p) with hc
  set d := Real.sqrt (M ^ 2 / 4 + M * q) with hd
  have a0 : 0 ≤ a := Real.sqrt_nonneg _
  have b0 : 0 ≤ b := Real.sqrt_nonneg _
  have c0 : 0 ≤ c := Real.sqrt_nonneg _
  have d0 : 0 ≤ d := Real.sqrt_nonneg _
  have a2 : a ^ 2 = N ^ 2 / 4 + N * q := Real.sq_sqrt (by positivity)
  have b2 : b ^ 2 = M ^ 2 / 4 + M * p := Real.sq_sqrt (by positivity)
  have c2 : c ^ 2 = N ^ 2 / 4 + N * p := Real.sq_sqrt (by positivity)
  have d2 : d ^ 2 = M ^ 2 / 4 + M * q := Real.sq_sqrt (by positivity)
  have hprod : (a * b - c * d) * (a * b + c * d) = N * M * ((N - M) * (p - q)) / 4 := by
    have e1 : (a * b) ^ 2 = (N ^ 2 / 4 + N * q) * (M ^ 2 / 4 + M * p) := by rw [mul_pow, a2, b2]
    have e2 : (c * d) ^ 2 = (N ^ 2 / 4 + N * p) * (M ^ 2 / 4 + M * q) := by rw [mul_pow, c2, d2]
    have e3 : (a * b - c * d) * (a * b + c * d) = (a * b) ^ 2 - (c * d) ^ 2 := by ring
    rw [e3, e1, e2]; ring
  have h1 : 0 ≤ (N - M) * (p - q) := mul_nonneg (by linarith) (by linarith)
  have hsum : a ^ 2 + b ^ 2 + (N - M) * (p - q) = c ^ 2 + d ^ 2 := by rw [a2, b2, c2, d2]; ring
  have cd_ge : N * M / 4 ≤ c * d := by
    have hc1 : N / 2 ≤ c := Real.le_sqrt_of_sq_le (by have := mul_nonneg hN hp; nlinarith)
    have hd1 : M / 2 ≤ d := Real.le_sqrt_of_sq_le (by have := mul_nonneg hM hq; nlinarith)
    calc N * M / 4 = (N / 2) * (M / 2) := by ring
      _ ≤ c * d := mul_le_mul hc1 hd1 (by linarith) c0
  have ab_ge : N * M / 4 ≤ a * b := by
    have ha1 : N / 2 ≤ a := Real.le_sqrt_of_sq_le (by have := mul_nonneg hN hq; nlinarith)
    have hb1 : M / 2 ≤ b := Real.le_sqrt_of_sq_le (by have := mul_nonneg hM hp; nlinarith)
    calc N * M / 4 = (N / 2) * (M / 2) := by ring
      _ ≤ a * b := mul_le_mul ha1 hb1 (by linarith) a0
  have hab : 2 * (a * b - c * d) ≤ (N - M) * (p - q) := by
    by_contra hcon
    have hcon' := not_le.mp hcon
    have tpos : 0 < a * b - c * d := by linarith
    have low : (a * b - c * d) * (N * M / 2) ≤ (a * b - c * d) * (a * b + c * d) := mul_le_mul_of_nonneg_left (by linarith) tpos.le
    have hNM : 0 ≤ N * M := mul_nonneg hN hM
    rcases hNM.eq_or_lt with h0 | h0
    · rw [← h0] at hprod
      have : 0 < a * b + c * d := by have := mul_nonneg c0 d0; linarith
      have := mul_pos tpos this
      linarith
    · have := mul_lt_mul_of_pos_left hcon' h0
      nlinarith
  have hs : (a + b) ^ 2 ≤ (c + d) ^ 2 := by
    have e1 : (a + b) ^ 2 = a ^ 2 + b ^ 2 + 2 * (a * b) := by ring
    have e2 : (c + d) ^ 2 = c ^ 2 + d ^ 2 + 2 * (c * d) := by ring
    linarith
  have := (abs_le_of_sq_le_sq' hs (by linarith : (0:ℝ) ≤ c + d)).2
  linarith

/-- reading A: with the enclosed cold mass rising outward (N1 <= N2) and q1 <= q2, what cold adds to the law's mass never falls, and is >= 0 -/
theorem added_mass_rises {Mb N1 N2 q1 q2 : ℝ} (hb : 0 ≤ Mb) (h1 : Mb ≤ N1) (h12 : N1 ≤ N2) (hq : 0 ≤ q1) (hq12 : q1 ≤ q2) :
    0 ≤ F N1 q1 - F Mb q1 ∧ F N1 q1 - F Mb q1 ≤ F N2 q2 - F Mb q2 := by
  refine ⟨by linarith [F_mono hb h1 hq], ?_⟩
  have s := F_supermodular hb h1 hq hq12
  have m := F_mono (hb.trans h1) h12 (hq.trans hq12)
  linarith

/-- printed certified floors above the line 73.68: reading B canonical, smooth, strict set (0.30, 0.15, 0.10, 0.05 dex); reading A with the whole share
inside r_ta (canonical, alt), and with half of it -/
theorem floors_above_line : (73.68 : ℝ) < 84.04 ∧ (73.68 : ℝ) < 78.61 ∧ (73.68 : ℝ) < 78.47 ∧ (73.68 : ℝ) < 77.16 ∧ (73.68 : ℝ) < 279.08 ∧ (73.68 : ℝ) < 379.61
    ∧ (73.68 : ℝ) < 111.25 ∧ (73.68 : ℝ) < 158.39 := by norm_num

/-- printed values under the line, strict set: A smooth 0.30 dex (canonical, alt), B alt smooth 0.30 dex, B canonical thin shells -/
theorem found_under_line : (65.49 : ℝ) < 73.68 ∧ (65.94 : ℝ) < 73.68 ∧ (73.54 : ℝ) < 73.68 ∧ (70.84 : ℝ) < 73.68 := by norm_num

/-- the certificate with h counted once instead of twice is false -/
theorem half_certificate_false : ¬ ∀ w y m h : ℝ, y * m ≤ h → 2 * (y * w) - y ^ 2 - h ≤ (w - m) ^ 2 := by
  intro H
  have := H 1 (1 / 2) 1 (1 / 2) (by norm_num)
  norm_num at this

#print axioms certificate
#print axioms capped_gain
#print axioms free_gain
#print axioms F_law
#print axioms F_supermodular
#print axioms added_mass_rises
#print axioms floors_above_line
#print axioms found_under_line
#print axioms half_certificate_false

end NWT14
