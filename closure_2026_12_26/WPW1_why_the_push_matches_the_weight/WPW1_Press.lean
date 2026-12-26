import WPW1_Calc
/-! The words on the fluid alone: W2, W3, W5, W6, W7, W9, and the altered statements X1, X2, X3. -/
open MeasureTheory Set Filter Topology
namespace WPW1
open NCC1

lemma to_zero (c : ℝ) : Tendsto (fun s : ℝ => c * s) (𝓝[>] 0) (𝓝 0) := by
  have : Tendsto (fun s : ℝ => c * s) (𝓝 0) (𝓝 (c * 0)) := tendsto_id.const_mul c
  rw [mul_zero] at this; exact this.mono_left nhdsWithin_le_nhds

/-- press in the excess: the push's share of the weight is 1 + 3 s exc - press/s^2 -/
lemma share_eq {Q : ℝ → ℝ} {s : ℝ} (hs : 0 < s) : Q s / s = 3 * (s * exc Q s) + 1 - press Q s / s ^ 2 := by
  unfold exc press pot; field_simp; ring

theorem w2 : W2 := fun Q hQ => by
  refine ⟨fun h => ?_, fun h => ?_⟩
  · have h1 : Tendsto (fun s => (s - Q s) / s ^ 1) (𝓝[>] 0) (𝓝 0) := by
      have := (tendsto_const_nhds (x := (1 : ℝ))).sub h
      rw [sub_self] at this
      refine this.congr' ?_
      filter_upwards [self_mem_nhdsWithin] with s hs
      have : (s : ℝ) ≠ 0 := ne_of_gt hs
      field_simp
    have h2 := ((pot_limit hQ h1).const_mul (-3)).add ((tendsto_const_nhds (x := (1 : ℝ))).sub h)
    norm_num at h2
    refine h2.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have : (s : ℝ) ≠ 0 := ne_of_gt hs
    unfold press pot; field_simp; ring
  · have h1 : Tendsto (fun z => z ^ 2 * (-press Q z / z ^ 4)) (𝓝[>] 0) (𝓝 0) := by
      have := h.neg; rw [neg_zero] at this
      refine this.congr' ?_
      filter_upwards [self_mem_nhdsWithin] with s hs
      have : (s : ℝ) ≠ 0 := ne_of_gt hs
      field_simp
    have h2 := (((drift_zero (fun z hz => exc_slope hQ hz) h1).const_mul 3).add_const 1).sub h
    norm_num at h2
    refine h2.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    exact (share_eq hs).symm

/-- pressures that add up to exactly nothing below s1, and the shape of Q there -/
lemma none_iff {Q : ℝ → ℝ} (hQ : Fluid Q) {s1 : ℝ} (h1 : 0 < s1) : (∀ s ∈ Ioo 0 s1, press Q s = 0) ↔ ∃ k, ∀ s ∈ Ioo 0 s1, Q s = s - k * s ^ 2 := by
  refine ⟨fun h => ⟨-3 * exc Q (s1 / 2), fun s hs => ?_⟩, fun ⟨k, hk⟩ s hs => ?_⟩
  · have still : ∀ z ∈ Ioo 0 s1, HasDerivAt (exc Q) 0 z := fun z hz => (exc_slope hQ hz.1).congr_deriv (by rw [h z hz]; simp)
    have e := left_eq (Q := Q) hs.1
    rw [h s hs, drift_none still hs (t := s1 / 2) ⟨by linarith, by linarith⟩, zero_div, add_zero, div_eq_iff (pow_ne_zero 2 hs.1.ne')] at e
    linarith
  · have I : ∫ z in (0 : ℝ)..s, Q z = s ^ 2 / 2 - k * s ^ 3 / 3 := by
      have e : ∫ z in (0 : ℝ)..s, Q z = ∫ z in (0 : ℝ)..s, (z - k * z ^ 2) := by
        rw [intervalIntegral.integral_of_le hs.1.le, intervalIntegral.integral_of_le hs.1.le]
        exact setIntegral_congr_fun measurableSet_Ioc fun z hz => hk z ⟨hz.1, hz.2.trans_lt hs.2⟩
      rw [e, intervalIntegral.integral_sub ((by fun_prop : Continuous fun z : ℝ => z).intervalIntegrable _ _) ((by fun_prop : Continuous fun z : ℝ => k * z ^ 2).intervalIntegrable _ _), intervalIntegral.integral_const_mul, integral_id, integral_pow]
      push_cast; ring
    unfold press; rw [I, hk s hs]; ring

theorem w3 : W3 := fun Q hQ => by
  refine ⟨fun s hs => ?_, fun s1 h1 => none_iff hQ h1⟩
  have q : HasDerivAt (fun l : ℝ => s / l) (-s) 1 := ((hasDerivAt_const (1 : ℝ) s).fun_div (hasDerivAt_id' 1) one_ne_zero).congr_deriv (by ring)
  have P : HasDerivAt (fun l : ℝ => pot Q (s / l)) (Q s * -s) 1 := by
    have p1 : HasDerivAt (pot Q) (Q s) (s / 1) := by rw [div_one]; exact pot_slope hQ hs
    exact p1.comp (1 : ℝ) q
  have h := ((hasDerivAt_id' (1 : ℝ)).fun_pow 3).fun_mul (((q.fun_pow 2).div_const 2).fun_sub P)
  refine h.congr_deriv ?_
  unfold press pot
  simp only [div_one]
  push_cast; ring

/-- (s - Q)/s^2 and the law -/
lemma law_of_limit {Q : ℝ → ℝ} (hQ : Fluid Q) (less : ∀ s, 0 < s → 0 < Q s ∧ Q s < s) {k : ℝ} (h : Tendsto (fun s => (s - Q s) / s ^ 2) (𝓝[>] 0) (𝓝 k)) :
    (0 < k → ∀ G > 0, Law G (1 / k) Q) ∧ (k = 0 → ∀ G > 0, ∀ a0 > 0, ¬ Law G a0 Q) := by
  refine ⟨fun k0 G hG => (law_iff_equal hG (by positivity) hQ less).2 (by unfold Equal; rwa [one_div_one_div]), fun k0 G hG a0 ha law => ?_⟩
  have eq := (law_iff_equal hG ha hQ less).1 law
  have := tendsto_nhds_unique eq h
  rw [k0] at this
  exact one_div_ne_zero ha.ne' this

lemma left_pos {Q : ℝ → ℝ} (less : ∀ s, 0 < s → 0 < Q s ∧ Q s < s) {k : ℝ} (h : Tendsto (fun s => (s - Q s) / s ^ 2) (𝓝[>] 0) (𝓝 k)) : 0 ≤ k := by
  refine ge_of_tendsto h ?_
  filter_upwards [self_mem_nhdsWithin] with s hs
  exact div_nonneg (by linarith [(less s hs).2]) (sq_nonneg _)

theorem w6 : W6 := fun Q K s1 hQ less h1 hK => by
  have bd : ∀ z ∈ Ioo 0 s1, |-press Q z / z ^ 4| ≤ K := fun z hz => by
    rw [abs_div, abs_neg, abs_of_pos (pow_pos hz.1 4), div_le_iff₀ (pow_pos hz.1 4)]; exact hK z hz
  obtain ⟨c, hc⟩ := drift_limit h1 (fun z hz => exc_slope hQ hz.1) bd
  have small : Tendsto (fun s => press Q s / s ^ 3) (𝓝[>] 0) (𝓝 0) := by
    refine squeeze_zero_norm' ?_ (to_zero K)
    filter_upwards [Ioo_mem_nhdsGT h1] with s hs
    rw [Real.norm_eq_abs, abs_div, abs_of_pos (pow_pos hs.1 3), div_le_iff₀ (pow_pos hs.1 3)]
    calc |press Q s| ≤ K * s ^ 4 := hK s hs
      _ = _ := by ring
  have lim : Tendsto (fun s => (s - Q s) / s ^ 2) (𝓝[>] 0) (𝓝 (-3 * c)) := by
    have := (hc.const_mul (-3)).add small
    rw [add_zero] at this
    refine this.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    exact (left_eq hs).symm
  exact ⟨-3 * c, left_pos less lim, lim, law_of_limit hQ less lim⟩

theorem w7 : W7 := fun G a0 Q hG ha hQ less law => by
  have eq := (law_iff_equal hG ha hQ less).1 law
  have h := eq.add ((pot_limit hQ eq).const_mul (-3))
  have z : 1 / a0 + -3 * (1 / a0 / (((2 : ℕ) : ℝ) + 1)) = 0 := by push_cast; ring
  rw [z] at h
  refine h.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with s hs
  have : (s : ℝ) ≠ 0 := ne_of_gt hs
  unfold press pot; field_simp; ring

theorem w5 : W5 := fun G b Q Q1 hG hQ less q0 smooth second => by
  have t : Tendsto (fun s => Q s / s) (𝓝[>] 0) (𝓝 (Q1 0)) := by
    have t : Tendsto (slope Q 0) (𝓝[>] 0) (𝓝 (Q1 0)) := (hasDerivAt_iff_tendsto_slope.1 smooth.self_of_nhds).mono_left (nhdsWithin_mono _ fun x hx => (ne_of_gt hx : x ≠ 0))
    refine t.congr fun s => ?_
    rw [slope_def_field, q0, sub_zero, sub_zero]
  have back : ∀ a0 > 0, Law G a0 Q → Q1 0 = 1 ∧ b = -2 / a0 := fun a0 ha law => (equal_slopes q0 smooth second ((law_iff_equal hG ha hQ less).1 law)).2
  refine ⟨⟨fun ⟨a0, ha, law⟩ => ?_, fun ⟨h, b0⟩ => ?_⟩, fun a0 ha law => ?_⟩
  · obtain ⟨k1, hb⟩ := back a0 ha law
    rw [k1] at t
    exact ⟨(w2 Q hQ).1 t, by rw [hb]; exact div_ne_zero (by norm_num) ha.ne'⟩
  · have k1 : Q1 0 = 1 := tendsto_nhds_unique t ((w2 Q hQ).2 h)
    have b1 : b / 2 ≤ 0 := by
      refine le_of_tendsto (second_order q0 smooth k1 second) ?_
      filter_upwards [self_mem_nhdsWithin] with s hs
      have : (0 : ℝ) < s := hs
      exact div_nonpos_of_nonpos_of_nonneg (by linarith [(less s this).2]) (sq_nonneg _)
    have b2 : b < 0 := lt_of_le_of_ne (by linarith) b0
    have a0 : 0 < -2 / b := div_pos_of_neg_of_neg (by norm_num) b2
    exact ⟨-2 / b, a0, g3 G (-2 / b) Q hG a0 hQ (fun s hs => (less s hs).2.le) ((g6 Q Q1 1 b q0 smooth k1 second).1 rfl b2)⟩
  · obtain ⟨_, hb⟩ := back a0 ha law
    rw [hb]; field_simp

/-! ### fluids that level off -/

/-- s - k s^(n+2) up to the place c, level from there on -/
noncomputable def level (k c : ℝ) (n : ℕ) (s : ℝ) : ℝ := min s c - k * min s c ^ (n + 2)

lemma level_fluid {k c : ℝ} {n : ℕ} (c0 : 0 < c) (k0 : 0 < k) (up : MonotoneOn (fun s : ℝ => s - k * s ^ (n + 2)) (Icc 0 c)) (small : k * c ^ (n + 1) < 1) :
    Fluid (level k c n) ∧ (∀ s, 0 < s → 0 < level k c n s ∧ level k c n s < s) ∧ ∀ s ∈ Ioo 0 c, level k c n s = s - k * s ^ (n + 2) := by
  have pos : ∀ s, 0 < s → 0 < level k c n s ∧ level k c n s < s := fun s hs => by
    have m0 : 0 < min s c := lt_min hs c0
    have m1 : k * min s c ^ (n + 1) < 1 := (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ m0.le (min_le_right s c) _) k0.le).trans_lt small
    have e : level k c n s = min s c * (1 - k * min s c ^ (n + 1)) := by unfold level; ring
    have m2 : 0 < k * min s c ^ (n + 2) := by positivity
    refine ⟨by rw [e]; exact mul_pos m0 (by linarith), ?_⟩
    unfold level; linarith [min_le_left s c]
  refine ⟨⟨by unfold level; fun_prop, fun s hs t ht st => ?_, fun s hs => (pos s hs).1.le⟩, pos, fun s hs => ?_⟩
  · exact up ⟨(lt_min hs c0).le, min_le_right s c⟩ ⟨(lt_min ht c0).le, min_le_right t c⟩ (min_le_min_right c st)
  · unfold level; rw [min_eq_left hs.2.le]

/-- the fluid of W9 -/
lemma cold_fluid {a0 : ℝ} (ha : 0 < a0) : Fluid (level (1 / a0) (a0 / 2) 0) ∧ (∀ s, 0 < s → 0 < level (1 / a0) (a0 / 2) 0 s ∧ level (1 / a0) (a0 / 2) 0 s < s) ∧
    ∀ s ∈ Ioo 0 (a0 / 2), level (1 / a0) (a0 / 2) 0 s = s - 1 / a0 * s ^ 2 := by
  refine level_fluid (by positivity) (by positivity) (fun s hs t ht st => ?_) (by field_simp; norm_num; exact ha)
  have h : (t - 1 / a0 * t ^ 2) - (s - 1 / a0 * s ^ 2) = (t - s) * (a0 - (t + s)) / a0 := by field_simp; ring
  have : 0 ≤ (t - s) * (a0 - (t + s)) / a0 := div_nonneg (mul_nonneg (by linarith) (by linarith [ht.2, hs.2])) ha.le
  show s - 1 / a0 * s ^ (0 + 2) ≤ t - 1 / a0 * t ^ (0 + 2)
  norm_num at h this ⊢
  linarith

lemma limit_of_shape {Q : ℝ → ℝ} {k c : ℝ} (c0 : 0 < c) (h : ∀ s ∈ Ioo 0 c, Q s = s - k * s ^ 2) : Tendsto (fun s => (s - Q s) / s ^ 2) (𝓝[>] 0) (𝓝 k) := by
  refine tendsto_const_nhds.congr' ?_
  filter_upwards [Ioo_mem_nhdsGT c0] with s hs
  have := hs.1.ne'
  rw [h s hs]; field_simp; ring

theorem w9 : W9 := fun G a0 hG ha => by
  obtain ⟨hQ, less, shape⟩ := cold_fluid ha
  have h2 : 0 < a0 / 2 := by positivity
  have law := (law_of_limit hQ less (limit_of_shape h2 shape)).1 (by positivity) G hG
  rw [one_div_one_div] at law
  refine ⟨_, hQ, less, (none_iff hQ h2).2 ⟨_, shape⟩, law, fun g g0 => ?_⟩
  obtain ⟨R, B, R0, gal, all⟩ := g7 G g 1 _ hG hQ g0 (less g g0).2 (less g g0).1 one_pos
  exact ⟨R, B, R0, gal, fun r hr => ⟨(all r hr).1, (all r hr).2.2.1, (all r hr).2.2.2.1, (all r hr).2.2.2.2.1⟩⟩

/-! ### altered statements -/

theorem not_x1 : ¬ X1 := fun h => by
  have sq : Fluid fun s : ℝ => s ^ 2 := ⟨by fun_prop, fun s hs t _ st => pow_le_pow_left₀ (le_of_lt hs) st 2, fun s _ => sq_nonneg s⟩
  have t := h _ sq (fun s hs => by positivity) (fun s _ => by
    show 3 * (∫ z in (0 : ℝ)..s, z ^ 2) - s * s ^ 2 = 0
    rw [integral_pow]; push_cast; ring)
  have t0 : Tendsto (fun s : ℝ => s ^ 2 / s) (𝓝[>] 0) (𝓝 0) := by
    refine (to_zero 1).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have : (s : ℝ) ≠ 0 := ne_of_gt hs
    field_simp
  exact one_ne_zero (tendsto_nhds_unique t t0)

theorem not_x2 : ¬ X2 := fun h => by
  obtain ⟨hQ, less, shape⟩ := level_fluid (k := 1) (c := 1 / 2) (n := 1) (by norm_num) one_pos (fun s hs t ht st => by
    show s - 1 * s ^ 3 ≤ t - 1 * t ^ 3
    have h1 : (t - 1 * t ^ 3) - (s - 1 * s ^ 3) = (t - s) * (1 - (t ^ 2 + t * s + s ^ 2)) := by ring
    have a1 : t ^ 2 ≤ (1 / 2) ^ 2 := pow_le_pow_left₀ ht.1 ht.2 2
    have a2 : s ^ 2 ≤ (1 / 2) ^ 2 := pow_le_pow_left₀ hs.1 hs.2 2
    have a3 : t * s ≤ 1 / 2 * (1 / 2) := mul_le_mul ht.2 hs.2 hs.1 (by norm_num)
    have : 0 ≤ (t - s) * (1 - (t ^ 2 + t * s + s ^ 2)) := mul_nonneg (by linarith) (by norm_num at a1 a2 a3 ⊢; linarith)
    linarith) (by norm_num)
  have near : ∀ᶠ s in 𝓝[>] (0 : ℝ), s ∈ Ioo (0 : ℝ) (1 / 2) := Ioo_mem_nhdsGT (by norm_num)
  have half : Tendsto (fun s => level 1 (1 / 2) 1 s / s) (𝓝[>] 0) (𝓝 1) := by
    have t : Tendsto (fun s : ℝ => 1 - s * s) (𝓝 0) (𝓝 (1 - 0 * 0)) := tendsto_const_nhds.sub (tendsto_id.mul tendsto_id)
    rw [zero_mul, sub_zero] at t
    refine (t.mono_left nhdsWithin_le_nhds).congr' ?_
    filter_upwards [near] with s hs
    have := hs.1.ne'
    rw [shape s hs]; field_simp; ring
  have rest : Tendsto (fun s => (s - level 1 (1 / 2) 1 s) / s ^ 2) (𝓝[>] 0) (𝓝 0) := by
    refine (to_zero 1).congr' ?_
    filter_upwards [near] with s hs
    have := hs.1.ne'
    rw [shape s hs]; field_simp; ring
  obtain ⟨a0, ha, law⟩ := h _ hQ less ((w2 _ hQ).1 half)
  exact (law_of_limit hQ less rest).2 rfl 1 one_pos a0 ha law

theorem not_x3 : ¬ X3 := fun ⟨a0, ha, h⟩ => by
  have h1 : 0 < a0 + 1 := by linarith
  have h2 : 0 < (a0 + 1) / 2 := by positivity
  obtain ⟨hQ, less, shape⟩ := cold_fluid h1
  have eq := (law_iff_equal one_pos ha hQ less).1 (h _ hQ less ⟨_, h2, (none_iff hQ h2).2 ⟨_, shape⟩⟩)
  have := tendsto_nhds_unique eq (limit_of_shape h2 shape)
  field_simp at this
  linarith
end WPW1
