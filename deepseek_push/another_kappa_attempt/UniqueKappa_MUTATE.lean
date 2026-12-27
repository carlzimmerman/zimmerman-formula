/-
  FALSE TWIN of UniqueKappa.lean: one line changed, the period of the thermal circle is 4 pi instead of 2 pi.
  It must NOT build. The text below is that of the true file.

  K20 UNIQUE_KAPPA: among the laws f(A) ~ exp(-lam |A|^p) in d dimensions, (d, p) = (3, 2) is the
  only pair of whole numbers, of any size, for which kappa = 1/2.

  Lane `deepseek_push/another_kappa_attempt`, FROZEN_CRITERIA_K20.md. Information only: adopts
  nothing, changes no gate word; frozen v3s kappa = 1/2, 5.41 and L* stay FITTED; footings never pooled.

  kappa is defined by the integrals themselves: with M n the integral of x^(d-1+n) exp(-lam x^p) over
  x > 0, the thermal scale is the mean M 1 / M 0, a0 is the root mean square sqrt (M 2 / M 0), and
  a_T = c H / period with H = sqrt (8 pi G rho / 3) and period = 2 pi. So
      kappa = sqrt (8 pi / 3) / period * (rms / mean).

  U1 `ratio_eq`               the squared ratio is a quotient of Gamma values; lam drops out
  U2 `ratio_product`          it is the limit of the product of s^2/(s^2 - 1), s = d + 1 + j p
  U3 `R_strict`               it falls strictly when d or p grows (real d, p > 0)
  U4 `kappa_three_two`        kappa (3, 2) = 1/2
  U5 `half_iff_power`, `half_iff_dim`   one number fixed, the other real: only (3, 2)
  U6 `half_iff_whole`         all whole numbers d, p >= 1: only (3, 2)
  U7 `half_at_a_real_power`   in two dimensions some real p between 4 and 5 gives 1/2 as well

  NOT proved here: that nature uses this family of laws, that the moments are the right reading (TVP-3),
  or the normalisation (TVP-T).
-/
import Mathlib.MeasureTheory.Integral.Gamma
import Mathlib.Analysis.SpecialFunctions.Gamma.Beta
import Mathlib.Analysis.SpecialFunctions.Gamma.Deriv
import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic

open Real Filter Topology MeasureTheory Set

namespace UniqueKappa

/-- The radial integral of the n-th power of |A| under exp(-lam |A|^p) in d dimensions. -/
noncomputable def M (d p lam n : ℝ) : ℝ :=
  ∫ x in Ioi (0 : ℝ), x ^ (d - 1 + n) * exp (-lam * x ^ p)

/-- The period of the thermal circle in units of 1/H. -/
noncomputable def period : ℝ := 4 * π

/-- kappa = sqrt (8 pi / 3) / period * (root mean square / mean). -/
noncomputable def kappa (d p lam : ℝ) : ℝ :=
  √(8 * π / 3) / period * (√(M d p lam 2 / M d p lam 0) / (M d p lam 1 / M d p lam 0))

/-- The squared ratio of root mean square and mean, in Gamma values. -/
noncomputable def R (d p : ℝ) : ℝ :=
  Gamma ((d + 2) / p) * Gamma (d / p) / Gamma ((d + 1) / p) ^ 2

/-- One factor of the product. -/
noncomputable def fac (d p : ℝ) (j : ℕ) : ℝ :=
  (d + 1 + j * p) ^ 2 / ((d + 1 + j * p) ^ 2 - 1)

/-- The first n + 1 factors. -/
noncomputable def P (d p : ℝ) (n : ℕ) : ℝ := ∏ j ∈ Finset.range (n + 1), fac d p j

/-! ### U1: the integrals -/

theorem M_eq {d p lam n : ℝ} (hdn : 0 < d + n) (hp : 0 < p) (hl : 0 < lam) :
    M d p lam n = lam ^ (-((d + n) / p)) * (1 / p) * Gamma ((d + n) / p) := by
  unfold M
  rw [integral_rpow_mul_exp_neg_mul_rpow hp (by linarith) hl]
  have h : d - 1 + n + 1 = d + n := by ring
  rw [h, neg_div]

theorem M_pos {d p lam n : ℝ} (hdn : 0 < d + n) (hp : 0 < p) (hl : 0 < lam) : 0 < M d p lam n := by
  rw [M_eq hdn hp hl]
  have := Gamma_pos_of_pos (div_pos hdn hp)
  positivity

/-- **U1.** -/
theorem ratio_eq {d p lam : ℝ} (hd : 0 < d) (hp : 0 < p) (hl : 0 < lam) :
    M d p lam 2 * M d p lam 0 / M d p lam 1 ^ 2 = R d p := by
  rw [M_eq (by linarith) hp hl, M_eq (by linarith) hp hl, M_eq (by linarith) hp hl]
  have hpow : lam ^ (-((d + 2) / p)) * lam ^ (-((d + 0) / p)) = (lam ^ (-((d + 1) / p))) ^ 2 := by
    rw [← rpow_add hl, ← rpow_natCast, ← rpow_mul hl.le]
    congr 1
    push_cast
    field_simp
    ring
  have h0 : lam ^ (-((d + 1) / p)) ≠ 0 := (rpow_pos_of_pos hl _).ne'
  have hG : Gamma ((d + 1) / p) ≠ 0 := (Gamma_pos_of_pos (by positivity)).ne'
  unfold R
  have e : lam ^ (-((d + 2) / p)) * (1 / p) * Gamma ((d + 2) / p) *
      (lam ^ (-((d + 0) / p)) * (1 / p) * Gamma ((d + 0) / p))
      = (lam ^ (-((d + 2) / p)) * lam ^ (-((d + 0) / p))) * (1 / p) ^ 2 *
        (Gamma ((d + 2) / p) * Gamma (d / p)) := by
    rw [add_zero]; ring
  rw [e, hpow]
  field_simp

theorem R_pos {d p : ℝ} (hd : 0 < d) (hp : 0 < p) : 0 < R d p := by
  unfold R
  have h1 := Gamma_pos_of_pos (show 0 < (d + 2) / p by positivity)
  have h2 := Gamma_pos_of_pos (show 0 < d / p by positivity)
  have h3 := Gamma_pos_of_pos (show 0 < (d + 1) / p by positivity)
  positivity

/-! ### U2: the product -/

theorem seq_eq {d p : ℝ} (hd : 0 < d) (hp : 0 < p) {n : ℕ} (hn : 0 < n) :
    Real.GammaSeq ((d + 2) / p) n * Real.GammaSeq (d / p) n / Real.GammaSeq ((d + 1) / p) n ^ 2
      = P d p n := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  have hpow : (n : ℝ) ^ ((d + 2) / p) * (n : ℝ) ^ (d / p) = ((n : ℝ) ^ ((d + 1) / p)) ^ 2 := by
    rw [← rpow_add hn', ← rpow_natCast, ← rpow_mul hn'.le]
    congr 1
    push_cast
    field_simp
    ring
  have hprod : (∏ j ∈ Finset.range (n + 1), ((d + 1) / p + (j : ℝ))) ^ 2 /
      ((∏ j ∈ Finset.range (n + 1), ((d + 2) / p + (j : ℝ))) *
        ∏ j ∈ Finset.range (n + 1), (d / p + (j : ℝ))) = P d p n := by
    unfold P
    rw [← Finset.prod_pow, ← Finset.prod_mul_distrib, ← Finset.prod_div_distrib]
    refine Finset.prod_congr rfl fun j _ => ?_
    unfold fac
    have h : (d + 1 + j * p) ^ 2 - 1 = (d + 2 + j * p) * (d + j * p) := by ring
    have hj : (0 : ℝ) ≤ j := Nat.cast_nonneg j
    have a1 : (d + 1) / p + (j : ℝ) = (d + 1 + j * p) / p := by field_simp
    have a2 : (d + 2) / p + (j : ℝ) = (d + 2 + j * p) / p := by field_simp
    have a3 : d / p + (j : ℝ) = (d + j * p) / p := by field_simp
    have b2 : 0 < d + 2 + j * p := by positivity
    have b3 : 0 < d + j * p := by positivity
    rw [h, a1, a2, a3]
    field_simp
  have q1 : (∏ j ∈ Finset.range (n + 1), ((d + 1) / p + (j : ℝ))) ≠ 0 :=
    Finset.prod_ne_zero_iff.mpr fun j _ => by positivity
  have q2 : (∏ j ∈ Finset.range (n + 1), ((d + 2) / p + (j : ℝ))) ≠ 0 :=
    Finset.prod_ne_zero_iff.mpr fun j _ => by positivity
  have q3 : (∏ j ∈ Finset.range (n + 1), (d / p + (j : ℝ))) ≠ 0 :=
    Finset.prod_ne_zero_iff.mpr fun j _ => by positivity
  have hf : (n.factorial : ℝ) ≠ 0 := by exact_mod_cast n.factorial_ne_zero
  have hr : ((n : ℝ) ^ ((d + 1) / p)) ≠ 0 := (rpow_pos_of_pos hn' _).ne'
  rw [← hprod]
  unfold Real.GammaSeq
  rw [div_mul_div_comm, div_pow, div_div_div_eq]
  have e : (n : ℝ) ^ ((d + 2) / p) * (n.factorial : ℝ) * ((n : ℝ) ^ (d / p) * (n.factorial : ℝ))
      = ((n : ℝ) ^ ((d + 1) / p)) ^ 2 * (n.factorial : ℝ) ^ 2 := by
    rw [← hpow]; ring
  rw [e]
  field_simp

/-- **U2.** -/
theorem ratio_product {d p : ℝ} (hd : 0 < d) (hp : 0 < p) :
    Tendsto (P d p) atTop (𝓝 (R d p)) := by
  have h1 := Real.GammaSeq_tendsto_Gamma ((d + 2) / p)
  have h2 := Real.GammaSeq_tendsto_Gamma (d / p)
  have h3 := Real.GammaSeq_tendsto_Gamma ((d + 1) / p)
  have hG : Gamma ((d + 1) / p) ^ 2 ≠ 0 :=
    pow_ne_zero _ (Gamma_pos_of_pos (by positivity)).ne'
  have h := (h1.mul h2).div (h3.pow 2) hG
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop 0] with n hn
  exact seq_eq hd hp hn

/-! ### U3: every factor falls -/

theorem fac_gt_one {d p : ℝ} (hd : 0 < d) (hp : 0 < p) (j : ℕ) : 1 < fac d p j := by
  unfold fac
  have hj : (0 : ℝ) ≤ j * p := by positivity
  have hs : 1 < (d + 1 + j * p) ^ 2 := by nlinarith
  rw [lt_div_iff₀ (by linarith)]
  linarith

theorem fac_le {d p d' p' : ℝ} (hd : 0 < d) (hp : 0 < p) (hdd : d ≤ d') (hpp : p ≤ p') (j : ℕ) :
    fac d' p' j ≤ fac d p j := by
  unfold fac
  have hj : (0 : ℝ) ≤ j := Nat.cast_nonneg j
  have hjp : (0 : ℝ) ≤ j * p := by positivity
  have hle : (j : ℝ) * p ≤ j * p' := mul_le_mul_of_nonneg_left hpp hj
  have hs : 1 < (d + 1 + j * p) ^ 2 := by nlinarith
  have hss : (d + 1 + j * p) ^ 2 ≤ (d' + 1 + j * p') ^ 2 := by
    apply pow_le_pow_left₀ (by linarith); linarith
  rw [div_le_div_iff₀ (by linarith) (by linarith)]
  nlinarith

theorem fac_lt {d p d' p' : ℝ} (hd : 0 < d) (hp : 0 < p) (j : ℕ)
    (h : d + 1 + j * p < d' + 1 + j * p') : fac d' p' j < fac d p j := by
  unfold fac
  have hjp : (0 : ℝ) ≤ j * p := by positivity
  have hs : 1 < (d + 1 + j * p) ^ 2 := by nlinarith
  have hss : (d + 1 + j * p) ^ 2 < (d' + 1 + j * p') ^ 2 := by
    apply pow_lt_pow_left₀ h (by linarith) (by norm_num)
  rw [div_lt_div_iff₀ (by linarith) (by linarith)]
  nlinarith

theorem R_lt_of_factor {d p d' p' : ℝ} (hd : 0 < d) (hp : 0 < p) (hdd : d ≤ d') (hpp : p ≤ p')
    (i : ℕ) (hi : fac d' p' i < fac d p i) : R d' p' < R d p := by
  have hd' : 0 < d' := lt_of_lt_of_le hd hdd
  have hp' : 0 < p' := lt_of_lt_of_le hp hpp
  have f0 : 0 < fac d p i := lt_trans one_pos (fac_gt_one hd hp i)
  have f0' : 0 < fac d' p' i := lt_trans one_pos (fac_gt_one hd' hp' i)
  set q := fac d' p' i / fac d p i with hq
  have hq1 : q < 1 := by rw [hq, div_lt_one f0]; exact hi
  have hbound : ∀ᶠ n in atTop, P d' p' n ≤ q * P d p n := by
    filter_upwards [eventually_ge_atTop i] with n hn
    have hmem : i ∈ Finset.range (n + 1) := Finset.mem_range.mpr (by omega)
    unfold P
    rw [← Finset.mul_prod_erase _ _ hmem, ← Finset.mul_prod_erase _ (fac d p) hmem]
    have hle : ∏ j ∈ (Finset.range (n + 1)).erase i, fac d' p' j ≤
        ∏ j ∈ (Finset.range (n + 1)).erase i, fac d p j :=
      Finset.prod_le_prod (fun j _ => (lt_trans one_pos (fac_gt_one hd' hp' j)).le)
        (fun j _ => fac_le hd hp hdd hpp j)
    calc fac d' p' i * ∏ j ∈ (Finset.range (n + 1)).erase i, fac d' p' j
        ≤ fac d' p' i * ∏ j ∈ (Finset.range (n + 1)).erase i, fac d p j :=
          mul_le_mul_of_nonneg_left hle f0'.le
      _ = q * (fac d p i * ∏ j ∈ (Finset.range (n + 1)).erase i, fac d p j) := by
          rw [hq]; field_simp
  have hlim : R d' p' ≤ q * R d p :=
    le_of_tendsto_of_tendsto (ratio_product hd' hp') ((ratio_product hd hp).const_mul q) hbound
  have hR := R_pos hd hp
  nlinarith

/-- **U3.** -/
theorem R_strict {d p d' p' : ℝ} (hd : 0 < d) (hp : 0 < p) (hdd : d ≤ d') (hpp : p ≤ p')
    (hne : d < d' ∨ p < p') : R d' p' < R d p := by
  rcases hne with h | h
  · exact R_lt_of_factor hd hp hdd hpp 0 (fac_lt hd hp 0 (by simpa using h))
  · exact R_lt_of_factor hd hp hdd hpp 1 (fac_lt hd hp 1 (by push_cast; linarith))

theorem R_anti {d p d' p' : ℝ} (hd : 0 < d) (hp : 0 < p) (hdd : d ≤ d') (hpp : p ≤ p') :
    R d' p' ≤ R d p := by
  rcases eq_or_lt_of_le hdd with h | h
  · rcases eq_or_lt_of_le hpp with h2 | h2
    · rw [h, h2]
    · exact (R_strict hd hp hdd hpp (Or.inr h2)).le
  · exact (R_strict hd hp hdd hpp (Or.inl h)).le

/-! ### U4: the value at (3, 2), and what one half asks for -/

theorem R_three_two : R 3 2 = 3 * π / 8 := by
  unfold R
  have h1 : Gamma (((3 : ℝ) + 2) / 2) = 3 / 4 * √π := by
    have e : ((3 : ℝ) + 2) / 2 = (1 / 2 + 1) + 1 := by norm_num
    rw [e, Gamma_add_one (by norm_num), Gamma_add_one (by norm_num), Gamma_one_half_eq]
    ring
  have h2 : Gamma ((3 : ℝ) / 2) = 1 / 2 * √π := by
    have e : (3 : ℝ) / 2 = 1 / 2 + 1 := by norm_num
    rw [e, Gamma_add_one (by norm_num), Gamma_one_half_eq]
  have h3 : Gamma (((3 : ℝ) + 1) / 2) = 1 := by
    have e : ((3 : ℝ) + 1) / 2 = 2 := by norm_num
    rw [e, Gamma_two]
  rw [h1, h2, h3]
  have hs : √π * √π = π := mul_self_sqrt pi_pos.le
  calc 3 / 4 * √π * (1 / 2 * √π) / 1 ^ 2 = 3 / 8 * (√π * √π) := by ring
    _ = 3 * π / 8 := by rw [hs]; ring

theorem kappa_eq {d p lam : ℝ} (hd : 0 < d) (hp : 0 < p) (hl : 0 < lam) :
    kappa d p lam = √(8 * π / 3) / (2 * π) * √(R d p) := by
  have h0 : 0 < M d p lam 0 := M_pos (by linarith) hp hl
  have h1 : 0 < M d p lam 1 := M_pos (by linarith) hp hl
  have h2 : 0 < M d p lam 2 := M_pos (by linarith) hp hl
  have hsq : √(M d p lam 2 / M d p lam 0) / (M d p lam 1 / M d p lam 0) = √(R d p) := by
    rw [← ratio_eq hd hp hl]
    have hb : 0 < M d p lam 1 / M d p lam 0 := div_pos h1 h0
    have e : M d p lam 2 / M d p lam 0 =
        (M d p lam 2 * M d p lam 0 / M d p lam 1 ^ 2) * (M d p lam 1 / M d p lam 0) ^ 2 := by
      field_simp
    rw [e, Real.sqrt_mul' _ (sq_nonneg _), Real.sqrt_sq hb.le, mul_div_assoc, div_self hb.ne', mul_one]
  unfold kappa period
  rw [hsq]

theorem half_iff_R {d p lam : ℝ} (hd : 0 < d) (hp : 0 < p) (hl : 0 < lam) :
    kappa d p lam = 1 / 2 ↔ R d p = 3 * π / 8 := by
  rw [kappa_eq hd hp hl]
  have hR := R_pos hd hp
  have hpi := pi_pos
  have e : √(8 * π / 3) / (2 * π) * √(R d p) = √(8 * π / 3 * R d p) / (2 * π) := by
    rw [Real.sqrt_mul (by positivity)]; ring
  rw [e, div_eq_iff (by positivity)]
  constructor
  · intro h
    have h' : √(8 * π / 3 * R d p) = π := by rw [h]; ring
    have h2 : √(8 * π / 3 * R d p) ^ 2 = π ^ 2 := by rw [h']
    rw [Real.sq_sqrt (by positivity)] at h2
    have h3 : π * (8 / 3 * R d p) = π * π := by nlinarith
    have h4 := mul_left_cancel₀ hpi.ne' h3
    linarith
  · intro h
    rw [h]
    have e2 : 8 * π / 3 * (3 * π / 8) = π ^ 2 := by ring
    rw [e2, Real.sqrt_sq hpi.le]
    ring

/-- **U4.** -/
theorem kappa_three_two {lam : ℝ} (hl : 0 < lam) : kappa 3 2 lam = 1 / 2 :=
  (half_iff_R (by norm_num) (by norm_num) hl).mpr R_three_two

/-! ### U5: one number fixed, the other real -/

/-- **U5, first half.** In three dimensions no other real power gives one half. -/
theorem half_iff_power {p lam : ℝ} (hp : 0 < p) (hl : 0 < lam) :
    kappa 3 p lam = 1 / 2 ↔ p = 2 := by
  rw [half_iff_R (by norm_num) hp hl, ← R_three_two]
  constructor
  · intro h
    rcases lt_trichotomy p 2 with h1 | h1 | h1
    · exact absurd h (R_strict (by norm_num) hp le_rfl h1.le (Or.inr h1)).ne'
    · exact h1
    · exact absurd h (R_strict (by norm_num) (by norm_num) le_rfl h1.le (Or.inr h1)).ne
  · intro h; rw [h]

/-- **U5, second half.** With a quadratic energy no other real number of dimensions gives one half. -/
theorem half_iff_dim {d lam : ℝ} (hd : 0 < d) (hl : 0 < lam) :
    kappa d 2 lam = 1 / 2 ↔ d = 3 := by
  rw [half_iff_R hd (by norm_num) hl, ← R_three_two]
  constructor
  · intro h
    rcases lt_trichotomy d 3 with h1 | h1 | h1
    · exact absurd h (R_strict hd (by norm_num) h1.le le_rfl (Or.inl h1)).ne'
    · exact h1
    · exact absurd h (R_strict (by norm_num) (by norm_num) h1.le le_rfl (Or.inl h1)).ne
  · intro h; rw [h]

/-! ### U6: all whole numbers -/

theorem P_le_R {d p : ℝ} (hd : 0 < d) (hp : 0 < p) (n : ℕ) : P d p n ≤ R d p := by
  have hmono : Monotone (P d p) := by
    refine monotone_nat_of_le_succ fun n => ?_
    unfold P
    rw [Finset.prod_range_succ _ (n + 1)]
    have h1 : 0 < ∏ j ∈ Finset.range (n + 1), fac d p j :=
      Finset.prod_pos fun j _ => lt_trans one_pos (fac_gt_one hd hp j)
    have h2 := fac_gt_one hd hp (n + 1)
    nlinarith
  exact hmono.ge_of_tendsto (ratio_product hd hp) n

theorem R_one_dim {p : ℝ} (hp : 0 < p) : 3 * π / 8 < R 1 p := by
  have h := P_le_R (d := 1) (by norm_num) hp 0
  have e : P 1 p 0 = 4 / 3 := by simp [P, fac]; norm_num
  have := pi_lt_d2
  linarith

theorem R_two_four : 3 * π / 8 < R 2 4 := by
  have h := P_le_R (d := 2) (p := 4) (by norm_num) (by norm_num) 32
  have e : (1.17811 : ℝ) < P 2 4 32 := by
    unfold P fac
    norm_num [Finset.prod_range_succ]
  have := pi_lt_d6
  linarith

theorem P_two_five (n : ℕ) :
    P 2 5 n * ((5 * n + 11 / 2) / (5 * n + 53 / 10)) ≤ 495 / 424 := by
  induction n with
  | zero => simp [P, fac]; norm_num
  | succ n ih =>
    have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
    have hP : 0 < P 2 5 n := Finset.prod_pos fun j _ =>
      lt_trans one_pos (fac_gt_one (by norm_num) (by norm_num) j)
    have hs : P 2 5 (n + 1) = P 2 5 n * fac 2 5 (n + 1) := by
      unfold P; rw [Finset.prod_range_succ _ (n + 1)]
    have key : fac 2 5 (n + 1) * ((5 * ((n + 1 : ℕ) : ℝ) + 11 / 2) / (5 * ((n + 1 : ℕ) : ℝ) + 53 / 10))
        ≤ (5 * n + 11 / 2) / (5 * n + 53 / 10) := by
      unfold fac
      push_cast
      rw [div_mul_div_comm, div_le_div_iff₀ (by nlinarith) (by positivity)]
      nlinarith [hn, mul_nonneg hn hn, mul_nonneg hn (mul_nonneg hn hn)]
    calc P 2 5 (n + 1) * ((5 * ((n + 1 : ℕ) : ℝ) + 11 / 2) / (5 * ((n + 1 : ℕ) : ℝ) + 53 / 10))
        = P 2 5 n * (fac 2 5 (n + 1) *
          ((5 * ((n + 1 : ℕ) : ℝ) + 11 / 2) / (5 * ((n + 1 : ℕ) : ℝ) + 53 / 10))) := by
          rw [hs]; ring
      _ ≤ P 2 5 n * ((5 * n + 11 / 2) / (5 * n + 53 / 10)) :=
          mul_le_mul_of_nonneg_left key hP.le
      _ ≤ 495 / 424 := ih

theorem R_two_five : R 2 5 < 3 * π / 8 := by
  have hle : R 2 5 ≤ 495 / 424 := by
    refine le_of_tendsto (ratio_product (d := 2) (p := 5) (by norm_num) (by norm_num)) ?_
    filter_upwards with n
    have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
    have hP : 0 < P 2 5 n := Finset.prod_pos fun j _ =>
      lt_trans one_pos (fac_gt_one (by norm_num) (by norm_num) j)
    have h1 : (1 : ℝ) ≤ (5 * n + 11 / 2) / (5 * n + 53 / 10) := by
      rw [le_div_iff₀ (by positivity)]; linarith
    have := P_two_five n
    nlinarith
  have := pi_gt_d2
  linarith

/-- With p = 1 the squared ratio is (d + 1)/d. -/
theorem R_power_one {d : ℝ} (hd : 0 < d) : R d 1 = (d + 1) / d := by
  unfold R
  have h1 : Gamma ((d + 2) / 1) = (d + 1) * (d * Gamma d) := by
    have e : (d + 2) / 1 = (d + 1) + 1 := by ring
    rw [e, Gamma_add_one (by linarith), Gamma_add_one hd.ne']
  have h2 : Gamma ((d + 1) / 1) = d * Gamma d := by
    rw [div_one, Gamma_add_one hd.ne']
  have hG : Gamma d ≠ 0 := (Gamma_pos_of_pos hd).ne'
  rw [h1, h2, div_one]
  field_simp

/-- **U6.** Of all pairs of whole numbers d, p >= 1 only (3, 2) gives one half. -/
theorem half_iff_whole {d p : ℕ} (hd : 1 ≤ d) (hp : 1 ≤ p) {lam : ℝ} (hl : 0 < lam) :
    kappa d p lam = 1 / 2 ↔ d = 3 ∧ p = 2 := by
  have hdr : (1 : ℝ) ≤ d := by exact_mod_cast hd
  have hpr : (1 : ℝ) ≤ p := by exact_mod_cast hp
  have hd0 : (0 : ℝ) < d := by linarith
  have hp0 : (0 : ℝ) < p := by linarith
  rw [half_iff_R hd0 hp0 hl]
  constructor
  · intro h
    by_cases hp1 : p = 1
    · exfalso
      rw [hp1, Nat.cast_one, R_power_one hd0] at h
      have a := pi_gt_d2
      have b := pi_lt_d2
      rw [div_eq_iff hd0.ne'] at h
      rcases le_or_gt d 5 with h5 | h5
      · have : (d : ℝ) ≤ 5 := by exact_mod_cast h5
        nlinarith
      · have : (6 : ℝ) ≤ d := by exact_mod_cast h5
        nlinarith
    have hp2 : 2 ≤ p := by omega
    have hp2r : (2 : ℝ) ≤ p := by exact_mod_cast hp2
    by_cases hd4 : 4 ≤ d
    · exfalso
      have : (3 : ℝ) < d := by exact_mod_cast hd4
      have := R_strict (d := 3) (p := 2) (by norm_num) (by norm_num) this.le hp2r (Or.inl this)
      rw [h, R_three_two] at this
      exact lt_irrefl _ this
    have hd3 : d = 1 ∨ d = 2 ∨ d = 3 := by omega
    rcases hd3 with rfl | rfl | rfl
    · exfalso
      have := R_one_dim hp0
      rw [Nat.cast_one] at h
      exact absurd h this.ne'
    · exfalso
      rw [Nat.cast_ofNat] at h
      rcases le_or_gt p 4 with h4 | h4
      · have h4r : (p : ℝ) ≤ 4 := by exact_mod_cast h4
        have := R_anti (d := 2) (by norm_num) hp0 le_rfl h4r
        have := R_two_four
        linarith
      · have h5r : (5 : ℝ) ≤ p := by exact_mod_cast h4
        have := R_anti (d := 2) (p := 5) (by norm_num) (by norm_num) le_rfl h5r
        have := R_two_five
        linarith
    · refine ⟨rfl, ?_⟩
      rw [Nat.cast_ofNat, ← R_three_two] at h
      by_contra hne
      have : (2 : ℝ) < p := by exact_mod_cast (by omega : 2 < p)
      exact absurd h (R_strict (d := 3) (p := 2) (by norm_num) (by norm_num) le_rfl this.le (Or.inr this)).ne
  · rintro ⟨rfl, rfl⟩
    rw [Nat.cast_ofNat, Nat.cast_ofNat]
    exact R_three_two

/-! ### U7: not singled out among real numbers -/

theorem R_continuousOn : ContinuousOn (fun p : ℝ => R 2 p) (Icc 4 5) := by
  intro p hp
  have hp0 : 0 < p := by linarith [hp.1]
  have hG : ∀ s : ℝ, 0 < s → ContinuousAt Gamma s := fun s hs =>
    (Real.differentiableAt_Gamma fun m => by
      have : (0 : ℝ) ≤ m := Nat.cast_nonneg m
      linarith).continuousAt
  have hc : ∀ a : ℝ, 0 < a → ContinuousAt (fun q : ℝ => Gamma (a / q)) p := by
    intro a ha
    have h1 : ContinuousAt (fun q : ℝ => a / q) p := continuousAt_const.div continuousAt_id hp0.ne'
    exact ContinuousAt.comp (f := fun q : ℝ => a / q) (g := Gamma) (hG _ (div_pos ha hp0)) h1
  have h3 : Gamma ((2 + 1) / p) ^ 2 ≠ 0 :=
    pow_ne_zero _ (Gamma_pos_of_pos (by positivity)).ne'
  have := ((hc (2 + 2) (by norm_num)).mul (hc 2 (by norm_num))).div ((hc (2 + 1) (by norm_num)).pow 2) h3
  exact this.continuousWithinAt

/-- **U7.** -/
theorem half_at_a_real_power {lam : ℝ} (hl : 0 < lam) :
    ∃ p : ℝ, 4 < p ∧ p < 5 ∧ kappa 2 p lam = 1 / 2 := by
  have h := intermediate_value_Ioo' (show (4 : ℝ) ≤ 5 by norm_num) R_continuousOn
  obtain ⟨p, hp, hpe⟩ := h ⟨R_two_five, R_two_four⟩
  exact ⟨p, hp.1, hp.2, (half_iff_R (by norm_num) (by linarith [hp.1]) hl).mpr hpe⟩

end UniqueKappa

#print axioms UniqueKappa.ratio_eq
#print axioms UniqueKappa.ratio_product
#print axioms UniqueKappa.R_strict
#print axioms UniqueKappa.kappa_three_two
#print axioms UniqueKappa.half_iff_power
#print axioms UniqueKappa.half_iff_dim
#print axioms UniqueKappa.half_iff_whole
#print axioms UniqueKappa.half_at_a_real_power
