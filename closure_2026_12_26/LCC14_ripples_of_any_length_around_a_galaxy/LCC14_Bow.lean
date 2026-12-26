import LCC14_Two
import LCC9_Law
/-! The push's energy W to second order in a change of the flux's size. -/
open MeasureTheory Set Filter Topology
namespace LCC14
open LCC1
open LCC9 (stiff door carry slope_under slope_carry slope_deriv fpg pars door_pos)
variable (c : Par)

lemma W_bent (p t : ℝ) : |c.W (p + t) - c.W p - c.slope p * t| ≤ c.K * t ^ 2 := by
  -- the mean of slopes between
  have d : ∀ s, HasDerivAt (fun s => c.W (p + s) - c.slope p * s) (c.slope (p + s) - c.slope p) s := fun s => by
    have k := (c.W_deriv (p + s)).comp_const_add p s
    exact k.sub (by simpa using (hasDerivAt_id s).const_mul (c.slope p))
  have b : ∀ s ∈ uIcc 0 t, ‖c.slope (p + s) - c.slope p‖ ≤ c.K * |t| := fun s hs => by
    have l := c.slope_lip.dist_le_mul (p + s) p
    rw [Real.dist_eq, Real.dist_eq, add_sub_cancel_left, Real.coe_toNNReal _ c.K_pos.le] at l
    rw [Real.norm_eq_abs]; refine l.trans (mul_le_mul_of_nonneg_left ?_ c.K_pos.le)
    rcases le_total 0 t with h | h
    · rw [uIcc_of_le h] at hs; rw [abs_of_nonneg hs.1, abs_of_nonneg h]; exact hs.2
    · rw [uIcc_of_ge h] at hs; rw [abs_of_nonpos hs.2, abs_of_nonpos h]; linarith [hs.1]
  have k := (convex_uIcc (0 : ℝ) t).norm_image_sub_le_of_norm_hasDerivWithin_le (f := fun s => c.W (p + s) - c.slope p * s) (fun s _ => (d s).hasDerivWithinAt) b left_mem_uIcc right_mem_uIcc
  simp only [Real.norm_eq_abs, add_zero, mul_zero, sub_zero] at k
  rw [show c.W (p + t) - c.slope p * t - c.W p = c.W (p + t) - c.W p - c.slope p * t by ring, mul_assoc, abs_mul_abs_self] at k
  rw [sq]; exact k

/-- how fast the push rises: nothing where there is none -/
noncomputable def risen (c : Par) (p : ℝ) : ℝ := if c.slope p = 0 then 0 else stiff c (c.slope p)
lemma slope_pos {p : ℝ} (h : door c < p) : 0 < c.slope p := by
  have k := LCC9.steep c le_rfl h.le
  rw [LCC9.slope_door] at k
  have : 0 < 4 * Real.pi * c.G / (1 + c.eps) * (p - door c) := mul_pos (div_pos (fpg c) (by linarith [c.he])) (by linarith)
  linarith
lemma carry_slope {p : ℝ} (h : door c < p) : carry c (c.slope p) = p := by
  have s := slope_pos c h
  obtain ⟨hG, ha, -, -, hp⟩ := pars c
  have k := (c.spec p).2.2 (div_pos s ha)
  have e := LCC9.k_carry c (c.slope p)
  rw [← k] at e; exact mul_left_cancel₀ c.k_pos.ne' e
/-- the push rises evenly but at the threshold and at the edge -/
lemma slope_rise (h1 : c.D0 < 1) {p : ℝ} (hd : p ≠ door c) (he : c.slope p ≠ c.edge) : HasDerivAt c.slope (risen c p) p := by
  rcases lt_or_gt_of_ne hd with h | h
  · have z : c.slope p = 0 := slope_under c h.le
    rw [risen, if_pos z]
    refine (hasDerivAt_const p (0 : ℝ)).congr_of_eventuallyEq ?_
    filter_upwards [Iio_mem_nhds h] with q hq; exact slope_under c (le_of_lt hq)
  · have s := slope_pos c h
    rw [risen, if_neg s.ne']
    have k := slope_deriv c h1 s he
    rwa [carry_slope c h] at k
lemma W_second (h1 : c.D0 < 1) {p : ℝ} (hd : p ≠ door c) (he : c.slope p ≠ c.edge) :
    Tendsto (fun t => (c.W (p + t) - c.W p - c.slope p * t) / t ^ 2) (𝓝[≠] 0) (𝓝 (risen c p / 2)) := by
  have s := (slope_rise c h1 hd he)
  rw [Metric.tendsto_nhdsWithin_nhds]
  intro ε e0
  have o := s.isLittleO.def (show 0 < ε / 2 by positivity)
  obtain ⟨δ, d0, hδ⟩ := Metric.eventually_nhds_iff.1 o
  refine ⟨δ, d0, fun {t} ht hδt => ?_⟩
  have t0 : t ≠ 0 := ht
  rw [Real.dist_eq, sub_zero] at hδt
  have d : ∀ s, HasDerivAt (fun s => c.W (p + s) - c.slope p * s - risen c p / 2 * s ^ 2) (c.slope (p + s) - c.slope p - risen c p * s) s := fun s => by
    have k := (c.W_deriv (p + s)).comp_const_add p s
    have k2 := (hasDerivAt_pow 2 s).const_mul (risen c p / 2)
    have k3 := (k.sub (by simpa using (hasDerivAt_id s).const_mul (c.slope p))).sub k2
    refine k3.congr_deriv ?_; norm_num; ring
  have b : ∀ s ∈ uIcc 0 t, ‖c.slope (p + s) - c.slope p - risen c p * s‖ ≤ ε / 2 * |t| := fun s hs => by
    have a : |s| ≤ |t| := by
      rcases le_total 0 t with h | h
      · rw [uIcc_of_le h] at hs; rw [abs_of_nonneg hs.1, abs_of_nonneg h]; exact hs.2
      · rw [uIcc_of_ge h] at hs; rw [abs_of_nonpos hs.2, abs_of_nonpos h]; linarith [hs.1]
    have k := @hδ (p + s) (by rw [Real.dist_eq, add_sub_cancel_left]; exact a.trans_lt hδt)
    rw [add_sub_cancel_left, smul_eq_mul, Real.norm_eq_abs s] at k
    rw [mul_comm (risen c p)]; exact k.trans (mul_le_mul_of_nonneg_left a (by positivity))
  have k := (convex_uIcc (0 : ℝ) t).norm_image_sub_le_of_norm_hasDerivWithin_le (f := fun s => c.W (p + s) - c.slope p * s - risen c p / 2 * s ^ 2) (fun s _ => (d s).hasDerivWithinAt) b left_mem_uIcc right_mem_uIcc
  simp only [Real.norm_eq_abs, add_zero, mul_zero, sub_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow] at k
  have t2 : 0 < t ^ 2 := by positivity
  rw [Real.dist_eq, show (c.W (p + t) - c.W p - c.slope p * t) / t ^ 2 - risen c p / 2 = (c.W (p + t) - c.slope p * t - risen c p / 2 * t ^ 2 - c.W p) / t ^ 2 by field_simp; ring, abs_div, abs_of_pos t2, div_lt_iff₀ t2]
  rw [mul_assoc, abs_mul_abs_self] at k
  nlinarith

variable {ι : Type*} {A : Set ι} {f : ι → ℝ → ℝ} {a b d : ι → ℝ}
/-- W of a flux whose size is known to second order -/
lemma Two.W (h1 : c.D0 < 1) (h : Two A f a b d) (hd : ∀ i ∈ A, a i ≠ door c) (he : ∀ i ∈ A, c.slope (a i) ≠ c.edge) :
    Two A (fun i r => c.W (f i r)) (fun i => c.W (a i)) (fun i => c.slope (a i) * b i) fun i => c.slope (a i) * d i + risen c (a i) / 2 * b i ^ 2 := by
  obtain ⟨K, δ, K0, δ0, δ1, h2⟩ := h.near
  refine h.comp (F := c.W) (F1 := fun i => c.slope (a i)) (F2 := fun i => risen c (a i) / 2) ?_ fun i hi => W_second c h1 (hd i hi) (he i hi)
  obtain ⟨M, hM⟩ := (isCompact_Icc (a := -K) (b := K)).exists_bound_of_continuousOn (f := c.W) (fun p _ => (c.W_deriv p).continuousAt.continuousWithinAt)
  obtain ⟨M', hM'⟩ := (isCompact_Icc (a := -K) (b := K)).exists_bound_of_continuousOn (f := c.slope) c.slope_cont.continuousOn
  refine ⟨max (max M M') c.K, 1, one_pos, fun i hi => ⟨?_, ?_, fun t _ => ?_⟩⟩
  · exact (hM _ (abs_le.1 (h2 i hi).1)).trans ((le_max_left _ _).trans (le_max_left _ _))
  · exact (hM' _ (abs_le.1 (h2 i hi).1)).trans ((le_max_right _ _).trans (le_max_left _ _))
  · exact (W_bent c _ _).trans (mul_le_mul_of_nonneg_right (le_max_right _ _) (sq_nonneg _))
/-- on two pieces -/
lemma Two.union {A' : Set ι} (h : Two A f a b d) (h' : Two A' f a b d) : Two (A ∪ A') f a b d := by
  obtain ⟨K, δ, K0, δ0, δ1, k⟩ := h.bd; obtain ⟨K', δ', K0', δ0', δ1', k'⟩ := h'.bd
  refine ⟨⟨max K K', min δ δ', K0.trans (le_max_left _ _), lt_min δ0 δ0', (min_le_left _ _).trans δ1, fun i hi => ?_⟩, fun i hi => hi.elim (h.lim i) (h'.lim i)⟩
  rcases hi with hi | hi
  · obtain ⟨x, y, z⟩ := k i hi
    exact ⟨x.trans (le_max_left _ _), y.trans (le_max_left _ _), fun r hr => (z r (hr.trans (min_le_left _ _))).trans (mul_le_mul_of_nonneg_right (le_max_left _ _) (sq_nonneg _))⟩
  · obtain ⟨x, y, z⟩ := k' i hi
    exact ⟨x.trans (le_max_right _ _), y.trans (le_max_right _ _), fun r hr => (z r (hr.trans (min_le_right _ _))).trans (mul_le_mul_of_nonneg_right (le_max_right _ _) (sq_nonneg _))⟩
end LCC14
