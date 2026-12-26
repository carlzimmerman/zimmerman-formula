import WPW1_Clock
import WPW1_Calc
/-! What could bring it about: R1 to R4, and the altered statement X4. -/
open MeasureTheory Set Filter Topology
namespace WPW1
open NCC1

/-! ### R1, the hole -/

lemma hole_slope (M q h : ℝ) {r : ℝ} (r0 : r ≠ 0) : HasDerivAt (hole M q h) (2 * M / r ^ 2 - 2 * q ^ 2 / r ^ 3 - 2 * h * r) r := by
  have i := hasDerivAt_id' r
  have a := ((hasDerivAt_const r (2 * M)).fun_div i r0)
  have b := ((hasDerivAt_const r (q ^ 2)).fun_div (i.fun_pow 2) (pow_ne_zero 2 r0))
  have c := (i.fun_pow 2).const_mul h
  refine ((((hasDerivAt_const r (1 : ℝ)).fun_sub a).fun_add b).fun_sub c).congr_deriv ?_
  field_simp; ring

lemma hole_slope2 (M q h : ℝ) {r : ℝ} (r0 : r ≠ 0) : deriv (deriv (hole M q h)) r = -(4 * M / r ^ 3) + 6 * q ^ 2 / r ^ 4 - 2 * h := by
  have near : deriv (hole M q h) =ᶠ[𝓝 r] fun r => 2 * M / r ^ 2 - 2 * q ^ 2 / r ^ 3 - 2 * h * r := by
    filter_upwards [isOpen_ne.mem_nhds r0] with s hs; exact (hole_slope M q h hs).deriv
  rw [near.deriv_eq]
  have i := hasDerivAt_id' r
  have a := ((hasDerivAt_const r (2 * M)).fun_div (i.fun_pow 2) (pow_ne_zero 2 r0))
  have b := ((hasDerivAt_const r (2 * q ^ 2)).fun_div (i.fun_pow 3) (pow_ne_zero 3 r0))
  have c := i.const_mul (2 * h)
  refine ((a.fun_sub b).fun_sub c).deriv.trans ?_
  field_simp; ring

lemma hole_smooth (M q h : ℝ) {r : ℝ} (r0 : r ≠ 0) : ContDiffAt ℝ 2 (hole M q h) r := by
  unfold hole
  exact ((contDiffAt_const.sub (contDiffAt_const.div contDiffAt_id r0)).add (contDiffAt_const.div (contDiffAt_id.pow 2) (pow_ne_zero 2 r0))).sub (contDiffAt_const.mul (contDiffAt_id.pow 2))

theorem r1a (G M q h : ℝ) (x : Event) (hG : 0 < G) (r0 : 0 < x 1) (h2 : x 2 ∈ Ioo 0 Real.pi) (f0 : 0 < hole M q h (x 1)) :
    let N : ℝ → ℝ := fun r => √(hole M q h r)
    let A : ℝ → ℝ := fun r => 1 / √(hole M q h r)
    Einstein G (round N A) (fun z a b => field G (fun s => s) (round N A z) ![-N (z 1), 0, 0, 0] ![0, A (z 1), 0, 0] (q / z 1 ^ 2) a b - 3 * h / (8 * Real.pi * G) * round N A z a b) x := by
  intro N A i j
  have e := ein_clock (hole_smooth M q h r0.ne') f0 r0 h2 i j
  refine e.trans ?_
  have p0 := Real.pi_pos.ne'
  have G0 := hG.ne'
  have r1 := r0.ne'
  have f1 := f0.ne'
  have ws : √(hole M q h (x 1)) ^ 2 = hole M q h (x 1) := Real.sq_sqrt f0.le
  have w0 : √(hole M q h (x 1)) ≠ 0 := (Real.sqrt_pos.2 f0).ne'
  have L : lagr G (fun s => s) (q / x 1 ^ 2) = (q / x 1 ^ 2) ^ 2 / 2 / (4 * Real.pi * G) := by unfold lagr; rw [integral_id]; ring
  have k1 : (1 - hole M q h (x 1)) / x 1 ^ 2 - deriv (hole M q h) (x 1) / x 1 = q ^ 2 / x 1 ^ 4 + 3 * h := by
    rw [(hole_slope M q h r1).deriv]; unfold hole; field_simp; ring
  have k2 : deriv (deriv (hole M q h)) (x 1) / 2 + deriv (hole M q h) (x 1) / x 1 = q ^ 2 / x 1 ^ 4 - 3 * h := by
    rw [(hole_slope M q h r1).deriv, hole_slope2 M q h r1]; field_simp; ring
  rw [k1, k2]
  simp only [field, L, NCC1.round, N, A]
  generalize hole M q h (x 1) = f at *
  generalize √f = w at *
  subst ws
  generalize Real.sin (x 2) = s at *
  generalize x 1 = r at *
  clear L k1 k2 e
  fin_cases i <;> fin_cases j <;> simp [Matrix.diagonal] <;> field_simp <;> ring

/-- the edges fix M and q: with d = 1 - h (p + c)^2 everything has a sign -/
lemma edges {M q h p c : ℝ} (p0 : 0 < p) (pc : p < c) (h1 : hole M q h p = 0) (h2 : hole M q h c = 0) :
    2 * M = (p + c) * (1 - h * (p ^ 2 + c ^ 2)) ∧ q ^ 2 = p * c * (1 - h * (p ^ 2 + p * c + c ^ 2)) := by
  have c0 := p0.trans pc
  have e1 : p ^ 2 - 2 * M * p + q ^ 2 - h * p ^ 4 = 0 := by
    have : p ^ 2 - 2 * M * p + q ^ 2 - h * p ^ 4 = p ^ 2 * hole M q h p := by unfold hole; field_simp
    rw [this, h1, mul_zero]
  have e2 : c ^ 2 - 2 * M * c + q ^ 2 - h * c ^ 4 = 0 := by
    have : c ^ 2 - 2 * M * c + q ^ 2 - h * c ^ 4 = c ^ 2 * hole M q h c := by unfold hole; field_simp
    rw [this, h2, mul_zero]
  have m : 2 * M = (p + c) * (1 - h * (p ^ 2 + c ^ 2)) := by
    have d : (c - p) * (2 * M - (p + c) * (1 - h * (p ^ 2 + c ^ 2))) = 0 := by linear_combination e1 - e2
    have := (mul_eq_zero.1 d).resolve_left (by linarith : 0 < c - p).ne'
    linarith
  exact ⟨m, by linear_combination e1 + p * m⟩

theorem r1b {M q h p c : ℝ} (q0 : 0 ≤ q) (h0 : 0 < h) (p0 : 0 < p) (pc : p < c) (h1 : hole M q h p = 0) (h2 : hole M q h c = 0) (up : 0 ≤ deriv (hole M q h) p) :
    (-deriv (hole M q h) c < deriv (hole M q h) p ↔ q < M) ∧ (deriv (hole M q h) p = -deriv (hole M q h) c ↔ M = q) := by
  have c0 := p0.trans pc
  obtain ⟨m, qq⟩ := edges p0 pc h1 h2
  have M2 : M = (p + c) * (1 - h * (p ^ 2 + c ^ 2)) / 2 := by linarith
  -- the sum of the two slopes
  have sum : deriv (hole M q h) p + deriv (hole M q h) c = -((p + c) * (c - p) ^ 2 / (p ^ 2 * c ^ 2) * (1 - h * (p + c) ^ 2)) := by
    rw [(hole_slope M q h p0.ne').deriv, (hole_slope M q h c0.ne').deriv, qq, M2]; field_simp; ring
  -- the slope at the hole's own edge
  have own : deriv (hole M q h) p = (c - p) / p ^ 2 * (2 * h * p ^ 2 - (1 - h * (p + c) ^ 2)) := by
    rw [(hole_slope M q h p0.ne').deriv, qq, M2]; field_simp; ring
  have gap : 4 * (M ^ 2 - q ^ 2) = (1 - h * (p + c) ^ 2) * ((c - p) ^ 2 * (1 - h * (p + c) ^ 2) - 4 * h * p ^ 2 * c ^ 2) := by
    rw [qq, M2]; ring
  have D : 0 < c - p := by linarith
  have dl : 1 - h * (p + c) ^ 2 ≤ 2 * h * p ^ 2 := by
    rw [own] at up
    have := (mul_nonneg_iff_of_pos_left (by positivity : 0 < (c - p) / p ^ 2)).1 up
    linarith
  generalize hd : 1 - h * (p + c) ^ 2 = d at *
  have K : 0 < (p + c) * (c - p) ^ 2 / (p ^ 2 * c ^ 2) := by positivity
  -- the second factor of the gap is negative
  have neg : (c - p) ^ 2 * d - 4 * h * p ^ 2 * c ^ 2 < 0 := by
    have a : (c - p) ^ 2 * d ≤ (c - p) ^ 2 * (2 * h * p ^ 2) := mul_le_mul_of_nonneg_left dl (sq_nonneg _)
    have b : (c - p) ^ 2 < c ^ 2 := pow_lt_pow_left₀ (by linarith) D.le two_ne_zero
    have e : (c - p) ^ 2 * (2 * h * p ^ 2) < c ^ 2 * (2 * h * p ^ 2) := mul_lt_mul_of_pos_right b (by positivity)
    have f : 0 < h * p ^ 2 * c ^ 2 := by positivity
    linarith
  have M0 : 0 < M := by
    have s : 0 ≤ 1 - h * (p ^ 2 + p * c + c ^ 2) := by
      by_contra k
      have := mul_neg_of_pos_of_neg (mul_pos p0 c0) (not_le.1 k)
      linarith [sq_nonneg q]
    have t : 0 < h * (p * c) := by positivity
    have : 0 < (p + c) * (1 - h * (p ^ 2 + c ^ 2)) := mul_pos (by linarith) (by nlinarith)
    linarith
  have sq : q < M ↔ 0 < M ^ 2 - q ^ 2 := by rw [sub_pos]; exact (pow_lt_pow_iff_left₀ q0 M0.le two_ne_zero).symm
  have sq' : M = q ↔ M ^ 2 - q ^ 2 = 0 := by rw [sub_eq_zero]; exact (pow_left_inj₀ M0.le q0 two_ne_zero).symm
  have d1 : 0 < M ^ 2 - q ^ 2 ↔ d < 0 := by
    constructor
    · intro k; by_contra n
      have := mul_nonpos_of_nonneg_of_nonpos (not_lt.1 n) neg.le
      linarith
    · intro k; have := mul_pos_of_neg_of_neg k neg; linarith
  have d2 : M ^ 2 - q ^ 2 = 0 ↔ d = 0 := by
    constructor
    · intro k
      have : d * ((c - p) ^ 2 * d - 4 * h * p ^ 2 * c ^ 2) = 0 := by linarith
      exact (mul_eq_zero.1 this).resolve_right neg.ne
    · intro k; rw [k, zero_mul] at gap; linarith
  constructor
  · rw [sq, d1, neg_lt_iff_pos_add, sum]
    constructor
    · intro k; by_contra n; have := mul_nonneg K.le (not_lt.1 n); linarith
    · intro k; have := mul_neg_of_pos_of_neg K k; linarith
  · rw [sq', d2, eq_neg_iff_add_eq_zero, sum, neg_eq_zero, mul_eq_zero]
    exact ⟨fun k => k.resolve_left K.ne', Or.inr⟩

theorem r1 : R1 := by
  refine ⟨r1a, fun M q h p c q0 h0 p0 pc h1 h2 up => r1b q0 h0 p0 pc h1 h2 up, ?_, ?_, ?_, ?_⟩
  · unfold hole; norm_num
  · unfold hole; norm_num
  · rw [(hole_slope 1 1 (9 / 256) (by norm_num : (4 / 3 : ℝ) ≠ 0)).deriv]; norm_num
  · rw [(hole_slope 1 1 (9 / 256) (by norm_num : (4 : ℝ) ≠ 0)).deriv]; norm_num

theorem not_x4 : ¬ X4 := fun X => by
  have q2 : √(8 / 5 : ℝ) ^ 2 = 8 / 5 := Real.sq_sqrt (by norm_num)
  have h := X (9 / 7) (√(8 / 5)) (1 / 35) 1 4 (Real.sqrt_nonneg _) (by norm_num) one_pos (by norm_num) (by unfold hole; rw [q2]; norm_num) (by unfold hole; rw [q2]; norm_num)
  rw [(hole_slope _ _ _ (one_ne_zero (α := ℝ))).deriv, (hole_slope _ _ _ (by norm_num : (4 : ℝ) ≠ 0)).deriv, q2] at h
  have a : √(8 / 5 : ℝ) < 9 / 7 := (Real.sqrt_lt' (by norm_num)).2 (by norm_num)
  have := h.2 a
  norm_num at this

/-! ### R2, nothing but its push -/

theorem r2 : R2 := by
  refine ⟨fun m0 e m h => ?_, fun m0 e h => ?_⟩
  · have t : Tendsto (fun eps : ℝ => -eps + √(eps ^ 2 + 2 * m0 * eps + e ^ 2)) (𝓝[>] 0) (𝓝 |e|) := by
      have c : Continuous fun eps : ℝ => -eps + √(eps ^ 2 + 2 * m0 * eps + e ^ 2) := by fun_prop
      have := c.tendsto 0
      simp only [neg_zero, mul_zero, zero_add, add_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, Real.sqrt_sq_eq_abs] at this
      exact this.mono_left nhdsWithin_le_nhds
    refine t.congr' ?_
    filter_upwards [h, self_mem_nhdsWithin] with eps ⟨m1, hm⟩ e0
    have e1 : (0 : ℝ) < eps := e0
    have s : (m eps + eps) ^ 2 = eps ^ 2 + 2 * m0 * eps + e ^ 2 := by
      have : 2 * eps * m eps = 2 * eps * m0 + e ^ 2 - m eps ^ 2 := by
        conv_lhs => rw [hm]
        field_simp
      linarith [this]
    rw [← s, Real.sqrt_sq (by linarith)]; ring
  · have c0 : e ^ 2 - m0 ^ 2 ≠ 0 := by rw [sub_ne_zero]; exact fun k => h ((sq_eq_sq_iff_abs_eq_abs e m0).1 k)
    have a : Tendsto (fun R : ℝ => |e ^ 2 - m0 ^ 2| / 2 * R⁻¹ - |m0|) (𝓝[>] 0) atTop :=
      tendsto_atTop_add_const_right _ _ (tendsto_inv_nhdsGT_zero.const_mul_atTop (by have := abs_pos.2 c0; positivity))
    refine tendsto_atTop_mono' _ ?_ a
    filter_upwards [self_mem_nhdsWithin] with R hR
    have R0 : (0 : ℝ) < R := hR
    have e1 : |e ^ 2 - m0 ^ 2| / 2 * R⁻¹ = |(e ^ 2 - m0 ^ 2) / (2 * R)| := by rw [abs_div, abs_of_pos (by positivity : 0 < 2 * R)]; field_simp
    rw [e1]
    have := abs_sub_abs_le_abs_sub ((e ^ 2 - m0 ^ 2) / (2 * R)) (-m0)
    rw [abs_neg, sub_neg_eq_add, add_comm ((e ^ 2 - m0 ^ 2) / (2 * R))] at this
    exact this

/-! ### R3, the warmth of empty space -/

theorem r3 : R3 := fun H hH => by
  intro Q
  have pos : ∀ s, 0 < s → 0 < Q s ∧ Q s < s := fun s hs => by
    have a : √(s ^ 2 + H ^ 2) < s + H := (Real.sqrt_lt' (by linarith)).2 (by nlinarith [mul_pos hs hH])
    have b : H < √(s ^ 2 + H ^ 2) := (Real.lt_sqrt hH.le).2 (by nlinarith [mul_pos hs hs])
    exact ⟨by show 0 < s - (√(s ^ 2 + H ^ 2) - H); linarith, by show s - (√(s ^ 2 + H ^ 2) - H) < s; linarith⟩
  have hQ : Fluid Q := by
    refine ⟨by show ContinuousOn (fun s => s - (√(s ^ 2 + H ^ 2) - H)) _; fun_prop, fun s hs t ht st => ?_, fun s hs => (pos s hs).1.le⟩
    show s - (√(s ^ 2 + H ^ 2) - H) ≤ t - (√(t ^ 2 + H ^ 2) - H)
    have s0 : (0 : ℝ) < s := hs
    have a0 : s ≤ √(s ^ 2 + H ^ 2) := Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg H])
    have k : √(t ^ 2 + H ^ 2) ≤ √(s ^ 2 + H ^ 2) + (t - s) := by
      refine Real.sqrt_le_iff.2 ⟨by linarith, ?_⟩
      have q := Real.sq_sqrt (by positivity : 0 ≤ s ^ 2 + H ^ 2)
      have m := mul_le_mul_of_nonneg_right a0 (by linarith : 0 ≤ t - s)
      nlinarith
    linarith
  have eq : Equal Q (2 * H) := by
    have c : Tendsto (fun s : ℝ => 1 / (√(s ^ 2 + H ^ 2) + H)) (𝓝 0) (𝓝 (1 / (√(0 ^ 2 + H ^ 2) + H))) := by
      refine ContinuousAt.tendsto (f := fun s : ℝ => 1 / (√(s ^ 2 + H ^ 2) + H)) ?_
      have : √((0 : ℝ) ^ 2 + H ^ 2) + H ≠ 0 := by have := Real.sqrt_nonneg ((0 : ℝ) ^ 2 + H ^ 2); linarith
      fun_prop (disch := assumption)
    have z : (1 : ℝ) / (√(0 ^ 2 + H ^ 2) + H) = 1 / (2 * H) := by rw [zero_pow two_ne_zero, zero_add, Real.sqrt_sq hH.le, two_mul]
    rw [z] at c
    refine (c.mono_left nhdsWithin_le_nhds).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have s0 : (0 : ℝ) < s := hs
    have q := Real.sq_sqrt (by positivity : 0 ≤ s ^ 2 + H ^ 2)
    have d : 0 < √(s ^ 2 + H ^ 2) + H := by have := Real.sqrt_nonneg (s ^ 2 + H ^ 2); linarith
    show 1 / (√(s ^ 2 + H ^ 2) + H) = (s - (s - (√(s ^ 2 + H ^ 2) - H))) / s ^ 2
    rw [div_eq_div_iff d.ne' (by positivity)]
    linear_combination -q
  exact ⟨hQ, pos, eq, fun G hG => g3 G (2 * H) Q hG (by positivity) hQ (fun s hs => (pos s hs).2.le) eq⟩

/-! ### R4, a free ruler -/

lemma r4a (F : ℝ → ℝ) (C s : ℝ) (s0 : 0 < s) (h : IsLUB ((fun l : ℝ => l ^ 3 * F (1 / l)) '' Ioi 0) C) : IsLUB ((fun l : ℝ => l ^ 3 * F (s / l)) '' Ioi 0) (C * s ^ 3) := by
  have s3 : 0 < s ^ 3 := by positivity
  refine ⟨?_, fun b hb => ?_⟩
  · rintro _ ⟨l, l0, rfl⟩
    have l1 : (0 : ℝ) < l := l0
    have k := h.1 ⟨l / s, (div_pos l1 s0 : (0 : ℝ) < l / s), rfl⟩
    have e : l ^ 3 * F (s / l) = (l / s) ^ 3 * F (1 / (l / s)) * s ^ 3 := by rw [one_div_div]; field_simp
    show l ^ 3 * F (s / l) ≤ C * s ^ 3
    rw [e]; exact mul_le_mul_of_nonneg_right k s3.le
  · rw [← le_div_iff₀ s3]
    refine h.2 ?_
    rintro _ ⟨l, l0, rfl⟩
    have l1 : (0 : ℝ) < l := l0
    have k := hb ⟨l * s, (mul_pos l1 s0 : (0 : ℝ) < l * s), rfl⟩
    show l ^ 3 * F (1 / l) ≤ b / s ^ 3
    rw [le_div_iff₀ s3]
    have e : s / (l * s) = 1 / l := by field_simp
    calc l ^ 3 * F (1 / l) * s ^ 3 = (l * s) ^ 3 * F (s / (l * s)) := by rw [e]; ring
      _ ≤ b := k

lemma r4b {Q : ℝ → ℝ} (hQ : Fluid Q) (le : ∀ s > 0, Q s ≤ s) (hb : BddAbove ((fun l : ℝ => l ^ 3 * ((1 / l) ^ 2 / 2 - ∫ z in (0 : ℝ)..(1 / l), Q z)) '' Ioi 0)) : Tendsto (fun s => Q s / s) (𝓝[>] 0) (𝓝 1) := by
  obtain ⟨b, hb⟩ := hb
  have K0 : 0 < |b| + 1 := by positivity
  -- gravity's s^2/2 beats the push's Lagrangian by no more than K s^3, and is never beaten
  have top : ∀ s > 0, s ^ 2 / 2 - pot Q s ≤ (|b| + 1) * s ^ 3 := fun s hs => by
    have k : (1 / s) ^ 3 * ((1 / (1 / s)) ^ 2 / 2 - ∫ z in (0 : ℝ)..(1 / (1 / s)), Q z) ≤ b := hb ⟨1 / s, (by positivity : (0 : ℝ) < 1 / s), rfl⟩
    rw [one_div_one_div] at k
    have e : (1 / s) ^ 3 * (s ^ 2 / 2 - ∫ z in (0 : ℝ)..s, Q z) = (s ^ 2 / 2 - pot Q s) / s ^ 3 := by unfold pot; field_simp
    rw [e, div_le_iff₀ (by positivity)] at k
    exact k.trans (mul_le_mul_of_nonneg_right (by linarith [le_abs_self b]) (by positivity))
  have low : ∀ s > 0, 0 ≤ s ^ 2 / 2 - pot Q s := fun s hs => by
    have := intervalIntegral.integral_mono_on_of_le_Ioo hs.le (Q_int hQ hs.le) ((by fun_prop : Continuous fun z : ℝ => z).intervalIntegrable _ _) fun x hx => le x hx.1
    rw [integral_id] at this
    unfold pot; linarith
  -- so Q itself cannot fall short of s by much, as it never falls
  have key : ∀ s > 0, ∀ e ∈ Ioo (0 : ℝ) 1, 1 - e / 2 - (|b| + 1) * s / e ≤ Q s / s := fun s hs e he => by
    have a0 : 0 < s * (1 - e) := mul_pos hs (by linarith [he.2])
    have h := (en_step hQ a0 hs).1
    have h1 : s * (1 - e) < s := by nlinarith [he.1]
    have h2 : e * s * Q s ≥ pot Q s - pot Q (s * (1 - e)) := by unfold en at h; unfold pot; linarith
    have h3 := top s hs
    have h4 := low _ a0
    have h5 : (1 - e / 2) * (e * s ^ 2) - (|b| + 1) * s ^ 3 ≤ e * s * Q s := by linarith
    have e0 := he.1
    rw [le_div_iff₀ hs]
    have : (1 - e / 2 - (|b| + 1) * s / e) * s = ((1 - e / 2) * (e * s ^ 2) - (|b| + 1) * s ^ 3) / (e * s) := by field_simp
    rw [this, div_le_iff₀ (by positivity)]; linarith
  rw [Metric.tendsto_nhdsWithin_nhds]
  intro ε ε0
  have m0 : 0 < min ε 1 / 2 := by positivity
  have m1 : min ε 1 / 2 < 1 := by linarith [min_le_right ε 1]
  have m2 : min ε 1 / 2 ≤ ε / 2 := by linarith [min_le_left ε 1]
  refine ⟨ε * (min ε 1 / 2) / (2 * (|b| + 1)), by positivity, fun {s} hs hs1 => ?_⟩
  have s0 : (0 : ℝ) < s := hs
  rw [dist_zero_right, Real.norm_of_nonneg s0.le, lt_div_iff₀ (by positivity)] at hs1
  have k := key s s0 _ ⟨m0, m1⟩
  have k1 : (|b| + 1) * s / (min ε 1 / 2) < ε / 2 := by rw [div_lt_iff₀ m0]; linarith
  have k2 : Q s / s ≤ 1 := (div_le_one s0).2 (le s s0)
  rw [Real.dist_eq, abs_sub_comm, abs_of_nonneg (by linarith)]
  linarith

lemma r4c {V : ℝ} (V0 : 0 < V) : IsLUB ((fun l : ℝ => l ^ 3 * ((1 / l) ^ 2 / 2 - V)) '' Ioi 0) (1 / (3 * √(6 * V))) := by
  have w0 : 0 < √(6 * V) := Real.sqrt_pos.2 (by positivity)
  have ws : √(6 * V) ^ 2 = 6 * V := Real.sq_sqrt (by positivity)
  generalize √(6 * V) = w at *
  have hV : V = w ^ 2 / 6 := by linarith
  refine IsGreatest.isLUB ⟨⟨1 / w, (by positivity : (0 : ℝ) < 1 / w), ?_⟩, ?_⟩
  · show (1 / w) ^ 3 * ((1 / (1 / w)) ^ 2 / 2 - V) = 1 / (3 * w)
    rw [hV]; field_simp; norm_num
  · rintro _ ⟨l, l0, rfl⟩
    have l1 : (0 : ℝ) < l := l0
    show l ^ 3 * ((1 / l) ^ 2 / 2 - V) ≤ 1 / (3 * w)
    have e : 1 / (3 * w) - l ^ 3 * ((1 / l) ^ 2 / 2 - V) = (w * l - 1) ^ 2 * (w * l + 2) / (6 * w) := by rw [hV]; field_simp; ring
    have : 0 ≤ (w * l - 1) ^ 2 * (w * l + 2) / (6 * w) := by positivity
    linarith

lemma r4d {V : ℝ} (V0 : V ≤ 0) : ¬ BddAbove ((fun l : ℝ => l ^ 3 * ((1 / l) ^ 2 / 2 - V)) '' Ioi 0) := fun ⟨b, hb⟩ => by
  have l1 : (0 : ℝ) < 2 * |b| + 1 := by positivity
  have k := hb ⟨2 * |b| + 1, l1, rfl⟩
  have e : (2 * |b| + 1) ^ 3 * ((1 / (2 * |b| + 1)) ^ 2 / 2 - V) = (2 * |b| + 1) / 2 + (2 * |b| + 1) ^ 3 * -V := by field_simp; ring
  have p : 0 ≤ (2 * |b| + 1) ^ 3 * -V := mul_nonneg (by positivity) (by linarith)
  have k' : (2 * |b| + 1) ^ 3 * ((1 / (2 * |b| + 1)) ^ 2 / 2 - V) ≤ b := k
  rw [e] at k'
  linarith [le_abs_self b]

theorem r4 : R4 := ⟨r4a, fun _ hQ le hb => r4b hQ le hb, fun _ V0 => r4c V0, fun _ V0 => r4d V0⟩
end WPW1
