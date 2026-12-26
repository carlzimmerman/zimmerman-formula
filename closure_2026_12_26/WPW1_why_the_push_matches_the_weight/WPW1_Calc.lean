import WPW1_Statement
import NCC1_Vary
/-! Calculus used by the proofs: the integral of Q, its excess over s^2/2 divided by s^3, and limits at 0. Nothing here is a target. -/
open MeasureTheory Set Filter Topology
namespace WPW1
open NCC1

/-- the integral of Q from 0 to s -/
noncomputable def pot (Q : ℝ → ℝ) (s : ℝ) : ℝ := ∫ z in (0 : ℝ)..s, Q z
/-- the field energy's excess over gravity's s^2/2, over s^3 -/
noncomputable def exc (Q : ℝ → ℝ) (s : ℝ) : ℝ := (pot Q s - s ^ 2 / 2) / s ^ 3

section
variable {Q : ℝ → ℝ} (hQ : Fluid Q)
include hQ

lemma pot_slope {s : ℝ} (hs : 0 < s) : HasDerivAt (pot Q) (Q s) s :=
  intervalIntegral.integral_hasDerivAt_right (Q_int hQ hs.le) (hQ.cont.stronglyMeasurableAtFilter isOpen_Ioi s hs) (hQ.cont.continuousAt (isOpen_Ioi.mem_nhds hs))

lemma pot_range {s : ℝ} (hs : 0 < s) : 0 ≤ pot Q s ∧ pot Q s ≤ s * Q s := by
  have h := en_range hQ hs
  unfold en at h
  exact ⟨by unfold pot; linarith [h.2], by unfold pot; linarith [h.1]⟩

lemma pot_zero : Tendsto (pot Q) (𝓝[>] 0) (𝓝 0) := by
  have hi : Tendsto (fun s : ℝ => s * Q 1) (𝓝[>] 0) (𝓝 0) := by
    have : Tendsto (fun s : ℝ => s * Q 1) (𝓝 0) (𝓝 (0 * Q 1)) := tendsto_id.mul_const _
    rw [zero_mul] at this; exact this.mono_left nhdsWithin_le_nhds
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds hi ?_ ?_
  · filter_upwards [self_mem_nhdsWithin] with s hs; exact (pot_range hQ hs).1
  · filter_upwards [self_mem_nhdsWithin, Ioo_mem_nhdsGT (zero_lt_one' ℝ)] with s hs h1
    have h0 : (0 : ℝ) < s := hs
    exact (pot_range hQ h0).2.trans (mul_le_mul_of_nonneg_left (hQ.mono h0 (zero_lt_one' ℝ) h1.2.le) h0.le)

/-- the excess changes at the rate -press/s^4 -/
lemma exc_slope {s : ℝ} (hs : 0 < s) : HasDerivAt (exc Q) (-press Q s / s ^ 4) s := by
  have h := ((pot_slope hQ hs).fun_sub (((hasDerivAt_id' s).fun_pow 2).div_const 2)).fun_div ((hasDerivAt_id' s).fun_pow 3) (pow_ne_zero 3 hs.ne')
  refine h.congr_deriv ?_
  unfold press pot
  field_simp
  ring

omit hQ in
/-- what is left over, in the excess and the pressure -/
lemma left_eq {s : ℝ} (hs : 0 < s) : (s - Q s) / s ^ 2 = -3 * exc Q s + press Q s / s ^ 3 := by
  unfold exc press pot; field_simp; ring

/-- L'Hopital: if (s - Q)/s^m tends to c, then (s^2/2 - pot)/s^(m+1) tends to c/(m+1) -/
lemma pot_limit {m : ℕ} {c : ℝ} (h : Tendsto (fun s => (s - Q s) / s ^ m) (𝓝[>] 0) (𝓝 c)) : Tendsto (fun s => (s ^ 2 / 2 - pot Q s) / s ^ (m + 1)) (𝓝[>] 0) (𝓝 (c / (m + 1))) := by
  refine HasDerivAt.lhopital_zero_nhdsGT (f' := fun s => s - Q s) (g' := fun s => ((m : ℝ) + 1) * s ^ m) ?_ ?_ ?_ ?_ ?_ ?_
  · filter_upwards [self_mem_nhdsWithin] with s hs
    exact ((((hasDerivAt_id' s).fun_pow 2).div_const 2).fun_sub (pot_slope hQ hs)).congr_deriv (by simp)
  · filter_upwards with s
    exact ((hasDerivAt_id' s).fun_pow (m + 1)).congr_deriv (by push_cast; simp)
  · filter_upwards [self_mem_nhdsWithin] with s hs
    have : (0 : ℝ) < s := hs
    positivity
  · have a : Tendsto (fun s : ℝ => s ^ 2 / 2) (𝓝[>] 0) (𝓝 0) := by
      have : Tendsto (fun s : ℝ => s ^ 2 / 2) (𝓝 0) (𝓝 ((0 : ℝ) ^ 2 / 2)) := by apply Continuous.tendsto; fun_prop
      simpa using this.mono_left nhdsWithin_le_nhds
    simpa using a.sub (pot_zero hQ)
  · have : Tendsto (fun s : ℝ => s ^ (m + 1)) (𝓝 0) (𝓝 ((0 : ℝ) ^ (m + 1))) := by apply Continuous.tendsto; fun_prop
    rw [zero_pow (Nat.succ_ne_zero m)] at this
    exact this.mono_left nhdsWithin_le_nhds
  · refine (h.div_const ((m : ℝ) + 1)).congr fun s => ?_
    rw [div_div, mul_comm]
end

/-! ### a function whose slope is bounded near 0 -/

/-- a slope up to e/z^2 can move f by no more than e/s between s and any t above it -/
lemma drift {f f' : ℝ → ℝ} {e d s t : ℝ} (e0 : 0 ≤ e) (hd : ∀ z ∈ Ioo 0 d, HasDerivAt f (f' z) z) (hb : ∀ z ∈ Ioo 0 d, |f' z| ≤ e / z ^ 2) (hs : 0 < s) (st : s ≤ t) (td : t < d) : |f s - f t| ≤ e / s := by
  have t0 : 0 < t := hs.trans_le st
  have mem : ∀ z ∈ Icc s t, z ∈ Ioo 0 d := fun z hz => ⟨hs.trans_le hz.1, hz.2.trans_lt td⟩
  have inv : ∀ z ∈ Icc s t, HasDerivAt (fun z => e / z) (-(e / z ^ 2)) z := fun z hz => by
    have z0 := (mem z hz).1.ne'
    exact ((hasDerivAt_const z e).fun_div (hasDerivAt_id' z) z0).congr_deriv (by ring)
  have up : f s - e / s ≤ f t - e / t := by
    have m : MonotoneOn (fun z => f z - e / z) (Icc s t) := monotoneOn_of_deriv_nonneg (convex_Icc s t)
      (fun z hz => ((hd z (mem z hz)).fun_sub (inv z hz)).continuousAt.continuousWithinAt) (fun z hz => ((hd z (mem z (interior_subset hz))).fun_sub (inv z (interior_subset hz))).differentiableAt.differentiableWithinAt)
      (fun z hz => by
        rw [((hd z (mem z (interior_subset hz))).fun_sub (inv z (interior_subset hz))).deriv]
        have := (abs_le.1 (hb z (mem z (interior_subset hz)))).1; linarith)
    exact m (left_mem_Icc.2 st) (right_mem_Icc.2 st) st
  have dn : f t + e / t ≤ f s + e / s := by
    have m : AntitoneOn (fun z => f z + e / z) (Icc s t) := antitoneOn_of_deriv_nonpos (convex_Icc s t)
      (fun z hz => ((hd z (mem z hz)).fun_add (inv z hz)).continuousAt.continuousWithinAt) (fun z hz => ((hd z (mem z (interior_subset hz))).fun_add (inv z (interior_subset hz))).differentiableAt.differentiableWithinAt)
      (fun z hz => by
        rw [((hd z (mem z (interior_subset hz))).fun_add (inv z (interior_subset hz))).deriv]
        have := (abs_le.1 (hb z (mem z (interior_subset hz)))).2; linarith)
    exact m (left_mem_Icc.2 st) (right_mem_Icc.2 st) st
  have p : 0 ≤ e / t := by positivity
  exact abs_le.2 ⟨by linarith, by linarith⟩

/-- if z^2 f'(z) goes to nothing at 0, so does s f(s) -/
lemma drift_zero {f f' : ℝ → ℝ} (hd : ∀ z > 0, HasDerivAt f (f' z) z) (h : Tendsto (fun z => z ^ 2 * f' z) (𝓝[>] 0) (𝓝 0)) : Tendsto (fun s => s * f s) (𝓝[>] 0) (𝓝 0) := by
  rw [Metric.tendsto_nhdsWithin_nhds] at h ⊢
  intro ε ε0
  obtain ⟨d, d0, H⟩ := h (ε / 2) (by positivity)
  have hb : ∀ z ∈ Ioo 0 d, |f' z| ≤ ε / 2 / z ^ 2 := fun z hz => by
    have k := H (x := z) hz.1 (by rw [dist_zero_right, Real.norm_of_nonneg hz.1.le]; exact hz.2)
    rw [dist_zero_right, Real.norm_eq_abs, abs_mul, abs_of_pos (pow_pos hz.1 2)] at k
    rw [le_div_iff₀ (pow_pos hz.1 2), mul_comm]; exact k.le
  -- one fixed place t; close enough to 0 its value no longer matters
  have t0 : 0 < d / 2 := by positivity
  refine ⟨min (d / 2) (ε / 2 / (|f (d / 2)| + 1)), by positivity, fun {s} hs hs1 => ?_⟩
  have s0 : (0 : ℝ) < s := hs
  rw [dist_zero_right, Real.norm_of_nonneg s0.le] at hs1
  have a1 : s ≤ d / 2 := (hs1.trans_le (min_le_left _ _)).le
  have a2 : s * (|f (d / 2)| + 1) < ε / 2 := (lt_div_iff₀ (by positivity)).1 (hs1.trans_le (min_le_right _ _))
  have k := drift (by positivity) (fun z hz => hd z hz.1) hb s0 a1 (by linarith)
  have k2 : |f s| ≤ |f (d / 2)| + ε / 2 / s := by
    calc |f s| = |f (d / 2) + (f s - f (d / 2))| := by ring_nf
      _ ≤ |f (d / 2)| + |f s - f (d / 2)| := abs_add_le _ _
      _ ≤ _ := by linarith
  rw [dist_zero_right, Real.norm_eq_abs, abs_mul, abs_of_pos s0]
  calc s * |f s| ≤ s * (|f (d / 2)| + ε / 2 / s) := mul_le_mul_of_nonneg_left k2 s0.le
    _ = s * |f (d / 2)| + ε / 2 := by field_simp
    _ < ε := by linarith

/-- a function with a bounded slope has a limit at 0 -/
lemma drift_limit {f f' : ℝ → ℝ} {K d : ℝ} (d0 : 0 < d) (hd : ∀ z ∈ Ioo 0 d, HasDerivAt f (f' z) z) (hb : ∀ z ∈ Ioo 0 d, |f' z| ≤ K) : ∃ c, Tendsto f (𝓝[>] 0) (𝓝 c) := by
  have K0 : 0 ≤ K := (abs_nonneg _).trans (hb (d / 2) ⟨by positivity, by linarith⟩)
  have lip : LipschitzOnWith K.toNNReal f (Ioo 0 d) := (convex_Ioo 0 d).lipschitzOnWith_of_nnnorm_hasDerivWithin_le (fun z hz => (hd z hz).hasDerivWithinAt) fun z hz => by
    rw [← NNReal.coe_le_coe, coe_nnnorm, Real.coe_toNNReal K K0]; exact hb z hz
  obtain ⟨g, hg, e⟩ := lip.extend_real
  refine ⟨g 0, (hg.continuous.tendsto 0 |>.mono_left nhdsWithin_le_nhds).congr' ?_⟩
  filter_upwards [Ioo_mem_nhdsGT d0] with z hz
  exact (e hz).symm

/-- the same slope, 0: the function stands still -/
lemma drift_none {f : ℝ → ℝ} {d : ℝ} (hd : ∀ z ∈ Ioo 0 d, HasDerivAt f 0 z) {s t : ℝ} (hs : s ∈ Ioo 0 d) (ht : t ∈ Ioo 0 d) : f s = f t :=
  isOpen_Ioo.is_const_of_deriv_eq_zero isPreconnected_Ioo (fun z hz => (hd z hz).differentiableAt.differentiableWithinAt) (fun z hz => (hd z hz).deriv) hs ht
end WPW1
