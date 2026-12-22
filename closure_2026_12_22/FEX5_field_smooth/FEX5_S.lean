import FEX5_Statement

/-! FEX5, part S: on every sphere a function differs from its mean by at most half its squared slope along the sphere, in mean square,
integrated over the radius with any nonnegative continuous weight of bounded reach.
Plan: latitude t and azimuth s. Split the function into its mean over s and the rest. The rest is treated by Parseval on each circle and a completed
square in t; the mean is treated by two completed squares in t. Then spherical coordinates (polar coordinates in the plane, twice). -/
noncomputable section
open MeasureTheory Metric Set Real
open scoped ContDiff ENNReal
namespace FEX5.S
open Astra63.Gap (Space)

/-! One circle: a periodic function with mean zero is at most its derivative, in mean square (Parseval). -/

lemma circle {g g' : ℝ → ℝ} (hg : ∀ x, HasDerivAt g (g' x) x) (hc : Continuous g') (per : g (-π) = g π)
    (mean : (∫ x in (-π)..π, g x) = 0) : (∫ x in (-π)..π, g x ^ 2) ≤ ∫ x in (-π)..π, g' x ^ 2 := by
  have hab : -π < π := by linarith [pi_pos]
  have cg : Continuous g := continuous_iff_continuousAt.2 fun x => (hg x).continuousAt
  have L : ∀ {u : ℝ → ℝ}, Continuous u → MemLp (fun x => (u x : ℂ)) 2 (volume.restrict (Ioc (-π) π)) := fun {u} hu => by
    obtain ⟨C, hC⟩ := (isCompact_Icc (a := -π) (b := π)).exists_bound_of_continuousOn hu.continuousOn
    refine MemLp.of_bound (Complex.continuous_ofReal.comp hu).aestronglyMeasurable C ?_
    filter_upwards [ae_restrict_mem measurableSet_Ioc] with x hx
    simpa using hC x (Ioc_subset_Icc_self hx)
  have s1 := hasSum_sq_fourierCoeffOn hab (L cg)
  have s2 := hasSum_sq_fourierCoeffOn hab (L hc)
  have key : ∀ n : ℤ, ‖fourierCoeffOn hab (fun x => (g x : ℂ)) n‖ ^ 2 ≤ ‖fourierCoeffOn hab (fun x => (g' x : ℂ)) n‖ ^ 2 := by
    intro n
    by_cases hn : n = 0
    · subst hn
      have : fourierCoeffOn hab (fun x => (g x : ℂ)) 0 = 0 := by
        rw [fourierCoeffOn_eq_integral]
        simp [intervalIntegral.integral_ofReal, mean]
      rw [this]; simp
    · rw [fourierCoeffOn_of_hasDerivAt hab hn (fun x _ => (hg x).ofReal_comp)
        ((Complex.continuous_ofReal.comp hc).intervalIntegrable _ _), per]
      have hn1 : (1 : ℝ) ≤ |(n : ℝ)| := by exact_mod_cast Int.one_le_abs hn
      have e1 : (((π : ℝ) : ℂ) - ((-π : ℝ) : ℂ)) = ((2 * π : ℝ) : ℂ) := by push_cast; ring
      apply pow_le_pow_left₀ (norm_nonneg _)
      rw [sub_self, mul_zero, zero_sub, e1, norm_mul, norm_neg, norm_mul, norm_div]
      simp only [norm_mul, norm_one, norm_neg, Complex.norm_real, Complex.norm_I, Complex.norm_intCast, Real.norm_eq_abs,
        Complex.norm_ofNat, abs_of_pos pi_pos, abs_two, mul_one]
      set A := ‖fourierCoeffOn hab (fun x => (g' x : ℂ)) n‖
      have hA : 0 ≤ A := norm_nonneg _
      rw [show 1 / (2 * π * |(n:ℝ)|) * (2 * π * A) = A / |(n:ℝ)| by field_simp]
      exact div_le_self hA hn1
  have h := hasSum_le key s1 s2
  simp only [Complex.norm_real, Real.norm_eq_abs, sq_abs, smul_eq_mul] at h
  exact le_of_mul_le_mul_left h (by have := pi_pos; rw [inv_pos]; linarith)

/-! Integrals with a parameter. -/

lemma dint {u u' : ℝ → ℝ → ℝ} (a b : ℝ) (hu : Continuous fun p : ℝ × ℝ => u p.1 p.2) (hu' : Continuous fun p : ℝ × ℝ => u' p.1 p.2)
    (hd : ∀ t s, HasDerivAt (fun t => u t s) (u' t s) t) (t : ℝ) :
    HasDerivAt (fun t => ∫ s in a..b, u t s) (∫ s in a..b, u' t s) t := by
  obtain ⟨C, hC⟩ := ((isCompact_closedBall t 1).prod (isCompact_uIcc (a := a) (b := b))).exists_bound_of_continuousOn hu'.continuousOn
  refine (intervalIntegral.hasDerivAt_integral_of_dominated_loc_of_deriv_le (bound := fun _ => C) (ball_mem_nhds t one_pos)
    (.of_forall fun x => ?_) ?_ ?_ ?_ ?_ ?_).2
  · exact (hu.comp (Continuous.prodMk_right x)).aestronglyMeasurable
  · exact (hu.comp (Continuous.prodMk_right t)).intervalIntegrable _ _
  · exact (hu'.comp (Continuous.prodMk_right t)).aestronglyMeasurable
  · exact .of_forall fun s hs x hx => hC (x, s) ⟨ball_subset_closedBall hx, uIoc_subset_uIcc hs⟩
  · exact intervalIntegrable_const
  · exact .of_forall fun s _ x _ => hd x s

lemma cint {u : ℝ → ℝ → ℝ} (a b : ℝ) (hu : Continuous fun p : ℝ × ℝ => u p.1 p.2) : Continuous fun t => ∫ s in a..b, u t s :=
  intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' (f := u) hu a b

/-! The part with mean zero on every circle of latitude. -/

lemma waves {h hθ Φ : ℝ → ℝ → ℝ} (ch : Continuous fun p : ℝ × ℝ => h p.1 p.2) (cθ : Continuous fun p : ℝ × ℝ => hθ p.1 p.2)
    (cΦ : Continuous fun p : ℝ × ℝ => Φ p.1 p.2) (dθ : ∀ t s, HasDerivAt (fun t => h t s) (hθ t s) t)
    (dφ : ∀ t s, HasDerivAt (h t) (sin t * Φ t s) s) (per : ∀ t, h t (-π) = h t π) (mean : ∀ t, (∫ s in (-π)..π, h t s) = 0)
    (h0 : ∀ s, h 0 s = 0) (h1 : ∀ s, h π s = 0) :
    2 * (∫ t in (0:ℝ)..π, sin t * ∫ s in (-π)..π, h t s ^ 2) ≤
      ∫ t in (0:ℝ)..π, sin t * ((∫ s in (-π)..π, hθ t s ^ 2) + ∫ s in (-π)..π, Φ t s ^ 2) := by
  have hab : -π ≤ π := by linarith [pi_pos]
  have cE := cint (u := fun t s => h t s ^ 2) (-π) π (by fun_prop)
  have cA := cint (u := fun t s => hθ t s ^ 2) (-π) π (by fun_prop)
  have cB := cint (u := fun t s => Φ t s ^ 2) (-π) π (by fun_prop)
  have dE := dint (u := fun t s => h t s ^ 2) (u' := fun t s => 2 * h t s * hθ t s) (-π) π (by fun_prop) (by fun_prop)
    (fun t s => by have := (dθ t s).fun_pow 2; simpa using this)
  have sec : ∀ t, Continuous (h t) ∧ Continuous (hθ t) ∧ Continuous (Φ t) := fun t =>
    ⟨ch.comp (Continuous.prodMk_right t), cθ.comp (Continuous.prodMk_right t), cΦ.comp (Continuous.prodMk_right t)⟩
  set E := fun t => ∫ s in (-π)..π, h t s ^ 2
  set A := fun t => ∫ s in (-π)..π, hθ t s ^ 2
  set B := fun t => ∫ s in (-π)..π, Φ t s ^ 2
  have hE : ∀ t, E t ≤ sin t ^ 2 * B t := fun t => by
    have := circle (dφ t) (by have := (sec t).2.2; fun_prop) (per t) (mean t)
    simp only [mul_pow, intervalIntegral.integral_const_mul] at this
    exact this
  have k := intervalIntegral.sub_le_integral_of_hasDeriv_right_of_le (g := fun t => cos t * E t)
    (g' := fun t => -sin t * E t + cos t * ∫ s in (-π)..π, 2 * h t s * hθ t s) (φ := fun t => sin t * (A t + B t) - 2 * (sin t * E t))
    pi_pos.le (by fun_prop) (fun t _ => ((hasDerivAt_cos t).mul (dE t)).hasDerivWithinAt)
    ((by fun_prop : Continuous _).integrableOn_Icc) (fun t ht => ?_)
  · rw [intervalIntegral.integral_sub (Continuous.intervalIntegrable (by fun_prop) _ _) (Continuous.intervalIntegrable (by fun_prop) _ _),
      intervalIntegral.integral_const_mul] at k
    have z0 : E 0 = 0 := by simp [E, h0]
    have z1 : E π = 0 := by simp [E, h1]
    simp only [z0, z1, mul_zero, sub_zero] at k
    linarith
  · have sp : 0 < sin t := sin_pos_of_pos_of_lt_pi ht.1 ht.2
    obtain ⟨c1, c2, c3⟩ := sec t
    have sq : 0 ≤ ∫ s in (-π)..π, (sin t * hθ t s - cos t * h t s) ^ 2 :=
      intervalIntegral.integral_nonneg hab fun s _ => sq_nonneg _
    have ex : (∫ s in (-π)..π, (sin t * hθ t s - cos t * h t s) ^ 2) =
        sin t ^ 2 * A t - sin t * cos t * (∫ s in (-π)..π, 2 * h t s * hθ t s) + cos t ^ 2 * E t := by
      simp only [A, E]
      rw [← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_const_mul,
        ← intervalIntegral.integral_sub (Continuous.intervalIntegrable (by fun_prop) _ _) (Continuous.intervalIntegrable (by fun_prop) _ _),
        ← intervalIntegral.integral_add (Continuous.intervalIntegrable (by fun_prop) _ _) (Continuous.intervalIntegrable (by fun_prop) _ _)]
      congr 1; ext s; ring
    rw [ex] at sq
    have hE := hE t
    have cs : cos t ^ 2 = 1 - sin t ^ 2 := by rw [cos_sq']
    rw [cs] at sq
    refine le_of_mul_le_mul_left ?_ sp
    nlinarith

/-! The part that depends on the latitude only. -/

lemma quot_cont {k s : ℝ → ℝ} {p d : ℝ} (hk : HasDerivAt k 0 p) (hs : HasDerivAt s d p) (hd : d ≠ 0) (k0 : k p = 0) (s0 : s p = 0) :
    ContinuousAt (fun t => k t / s t) p := by
  rw [continuousAt_iff_punctured_nhds]
  have h := (hasDerivAt_iff_tendsto_slope.1 hk).div (hasDerivAt_iff_tendsto_slope.1 hs) hd
  simp only [k0, zero_div] at h ⊢
  refine h.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with t ht
  have : t - p ≠ 0 := sub_ne_zero.2 ht
  simp only [Pi.div_apply, slope_def_field, k0, s0, sub_zero]
  rw [div_div_div_cancel_right₀ this]

lemma zonal {m m' : ℝ → ℝ} (dm : ∀ t, HasDerivAt m (m' t) t) (cm' : Continuous m') {c : ℝ} (hc : c = 1 / 2 * ∫ t in (0:ℝ)..π, sin t * m t) :
    2 * (∫ t in (0:ℝ)..π, sin t * (m t - c) ^ 2) ≤ ∫ t in (0:ℝ)..π, sin t * m' t ^ 2 := by
  have cm : Continuous m := continuous_iff_continuousAt.2 fun x => (dm x).continuousAt
  set k := fun t => ∫ s in (0:ℝ)..t, sin s * (m s - c) with hk
  have dk : ∀ t, HasDerivAt k (sin t * (m t - c)) t := fun t =>
    (show Continuous fun s => sin s * (m s - c) by fun_prop).integral_hasStrictDerivAt 0 t |>.hasDerivAt
  have k0 : k 0 = 0 := by simp [hk]
  have k1 : k π = 0 := by
    simp only [hk, mul_sub]
    rw [intervalIntegral.integral_sub (Continuous.intervalIntegrable (by fun_prop) _ _) (Continuous.intervalIntegrable (by fun_prop) _ _),
      intervalIntegral.integral_mul_const, integral_sin, hc]
    simp; ring
  have ck : Continuous k := continuous_iff_continuousAt.2 fun x => (dk x).continuousAt
  have cq : ContinuousOn (fun t => k t / sin t) (Icc 0 π) := by
    intro t ht
    apply ContinuousAt.continuousWithinAt
    rcases eq_or_lt_of_le ht.1 with h | h
    · subst h
      exact quot_cont (by simpa using dk 0) (hasDerivAt_sin 0) (by simp) k0 sin_zero
    rcases eq_or_lt_of_le ht.2 with h' | h'
    · subst h'
      exact quot_cont (by simpa using dk π) (hasDerivAt_sin π) (by simp) k1 sin_pi
    · exact ck.continuousAt.div continuous_sin.continuousAt (sin_pos_of_pos_of_lt_pi h h').ne'
  have K := intervalIntegral.sub_le_integral_of_hasDeriv_right_of_le
    (g := fun t => -4 * ((m t - c) * k t) + 4 * (cos t * (k t / sin t) ^ 2))
    (g' := fun t => -4 * (m' t * k t + (m t - c) * (sin t * (m t - c))) + 4 * (-sin t * (k t / sin t) ^ 2 +
      cos t * (2 * (k t / sin t) * ((sin t * (m t - c) * sin t - k t * cos t) / sin t ^ 2))))
    (φ := fun t => sin t * m' t ^ 2 - 2 * (sin t * (m t - c) ^ 2)) pi_pos.le
    ((by fun_prop : Continuous fun t => -4 * ((m t - c) * k t)).continuousOn.add
      (continuousOn_const.mul (continuous_cos.continuousOn.mul (cq.pow 2))))
    (fun t ht => ?_) ((by fun_prop : Continuous _).integrableOn_Icc) (fun t ht => ?_)
  · rw [intervalIntegral.integral_sub (Continuous.intervalIntegrable (by fun_prop) _ _) (Continuous.intervalIntegrable (by fun_prop) _ _),
      intervalIntegral.integral_const_mul] at K
    simp only [k0, k1, zero_div] at K
    norm_num at K
    linarith
  · have sp : sin t ≠ 0 := (sin_pos_of_pos_of_lt_pi ht.1 ht.2).ne'
    have d1 := ((dm t).sub_const c).mul (dk t)
    have d2 := (hasDerivAt_cos t).mul (((dk t).fun_div (hasDerivAt_sin t) sp).fun_pow 2)
    have := (d1.const_mul (-4)).add (d2.const_mul 4)
    refine (this.congr_deriv ?_).hasDerivWithinAt
    simp
  · have sp : 0 < sin t := sin_pos_of_pos_of_lt_pi ht.1 ht.2
    have cs : cos t ^ 2 = 1 - sin t ^ 2 := by rw [cos_sq']
    have : (sin t * m' t ^ 2 - 2 * (sin t * (m t - c) ^ 2)) - (-4 * (m' t * k t + (m t - c) * (sin t * (m t - c))) + 4 * (-sin t * (k t / sin t) ^ 2 +
      cos t * (2 * (k t / sin t) * ((sin t * (m t - c) * sin t - k t * cos t) / sin t ^ 2)))) =
        (m' t * sin t + 2 * k t) ^ 2 / sin t + 2 * (sin t * (m t - c) - 2 * cos t * k t / sin t) ^ 2 / sin t := by
      field_simp
      ring_nf
      try simp only [cs]
      try ring
    have p : 0 ≤ (m' t * sin t + 2 * k t) ^ 2 / sin t + 2 * (sin t * (m t - c) - 2 * cos t * k t / sin t) ^ 2 / sin t := by positivity
    linarith

/-! One sphere, in latitude and longitude. -/

lemma split {u : ℝ → ℝ} (cu : Continuous u) {μ : ℝ} (hμ : μ = 1 / (2 * π) * ∫ s in (-π)..π, u s) (c : ℝ) :
    (∫ s in (-π)..π, (u s - c) ^ 2) = (∫ s in (-π)..π, (u s - μ) ^ 2) + 2 * π * (μ - c) ^ 2 := by
  have hp := pi_pos
  have hI : (∫ s in (-π)..π, u s) = 2 * π * μ := by rw [hμ]; field_simp
  have : ∀ a : ℝ, (∫ s in (-π)..π, (u s - a) ^ 2) = (∫ s in (-π)..π, u s ^ 2) - 2 * a * (2 * π * μ) + 2 * π * a ^ 2 := fun a => by
    rw [← hI, ← intervalIntegral.integral_const_mul]
    have : (2 * π * a ^ 2) = ∫ _ in (-π)..π, a ^ 2 := by rw [intervalIntegral.integral_const, smul_eq_mul]; ring
    rw [this, ← intervalIntegral.integral_sub (Continuous.intervalIntegrable (by fun_prop) _ _) (Continuous.intervalIntegrable (by fun_prop) _ _),
        ← intervalIntegral.integral_add (Continuous.intervalIntegrable (by fun_prop) _ _) (Continuous.intervalIntegrable (by fun_prop) _ _)]
    congr 1; ext s; ring
  rw [this c, this μ]; ring

lemma sphere {F Fθ Φ : ℝ → ℝ → ℝ} (ch : Continuous fun p : ℝ × ℝ => F p.1 p.2) (cθ : Continuous fun p : ℝ × ℝ => Fθ p.1 p.2)
    (cΦ : Continuous fun p : ℝ × ℝ => Φ p.1 p.2) (dθ : ∀ t s, HasDerivAt (fun t => F t s) (Fθ t s) t)
    (dφ : ∀ t s, HasDerivAt (F t) (sin t * Φ t s) s) (per : ∀ t, F t (-π) = F t π)
    (h0 : ∀ s, F 0 s = F 0 0) (h1 : ∀ s, F π s = F π 0) {c : ℝ}
    (hc : c = 1 / 2 * ∫ t in (0:ℝ)..π, sin t * (1 / (2 * π) * ∫ s in (-π)..π, F t s)) :
    (∫ t in (0:ℝ)..π, ∫ s in (-π)..π, sin t * (F t s - c) ^ 2) ≤
      1 / 2 * ∫ t in (0:ℝ)..π, ∫ s in (-π)..π, sin t * (Fθ t s ^ 2 + Φ t s ^ 2) := by
  have hp := pi_pos
  have sec : ∀ t, Continuous (F t) ∧ Continuous (Fθ t) ∧ Continuous (Φ t) := fun t =>
    ⟨ch.comp (Continuous.prodMk_right t), cθ.comp (Continuous.prodMk_right t), cΦ.comp (Continuous.prodMk_right t)⟩
  have cI := cint (-π) π ch
  have cI' := cint (-π) π cθ
  set m := fun t => 1 / (2 * π) * ∫ s in (-π)..π, F t s with hm
  set m' := fun t => 1 / (2 * π) * ∫ s in (-π)..π, Fθ t s with hm'
  have cm : Continuous m := continuous_const.mul cI
  have cm' : Continuous m' := continuous_const.mul cI'
  have dm : ∀ t, HasDerivAt m (m' t) t := fun t => (dint (-π) π ch cθ dθ t).const_mul _
  have pole : ∀ t, (∀ s, F t s = F t 0) → ∀ s, F t s - m t = 0 := fun t h s => by
    simp only [hm, h]; simp; field_simp; ring
  have w := waves (h := fun t s => F t s - m t) (hθ := fun t s => Fθ t s - m' t) (Φ := Φ) (by fun_prop) (by fun_prop) cΦ
    (fun t s => (dθ t s).sub (dm t)) (fun t s => (dφ t s).sub_const _) (fun t => by rw [per t])
    (fun t => by
      have := (sec t).1
      rw [intervalIntegral.integral_sub (Continuous.intervalIntegrable (by fun_prop) _ _) (Continuous.intervalIntegrable (by fun_prop) _ _)]
      simp [hm]; field_simp; ring) (pole 0 h0) (pole π h1)
  have z := zonal dm cm' hc
  have c1 := cint (u := fun t s => (F t s - m t) ^ 2) (-π) π (by fun_prop)
  have c2 := cint (u := fun t s => (Fθ t s - m' t) ^ 2) (-π) π (by fun_prop)
  have c3 := cint (u := fun t s => Φ t s ^ 2) (-π) π (by fun_prop)
  have eL : (∫ t in (0:ℝ)..π, ∫ s in (-π)..π, sin t * (F t s - c) ^ 2) =
      (∫ t in (0:ℝ)..π, sin t * ∫ s in (-π)..π, (F t s - m t) ^ 2) + 2 * π * ∫ t in (0:ℝ)..π, sin t * (m t - c) ^ 2 := by
    rw [← intervalIntegral.integral_const_mul,
      ← intervalIntegral.integral_add (Continuous.intervalIntegrable (by fun_prop) _ _) (Continuous.intervalIntegrable (by fun_prop) _ _)]
    congr 1; ext t
    rw [intervalIntegral.integral_const_mul, split (sec t).1 (μ := m t) rfl c]; ring
  have eR : (∫ t in (0:ℝ)..π, ∫ s in (-π)..π, sin t * (Fθ t s ^ 2 + Φ t s ^ 2)) =
      (∫ t in (0:ℝ)..π, sin t * ((∫ s in (-π)..π, (Fθ t s - m' t) ^ 2) + ∫ s in (-π)..π, Φ t s ^ 2)) +
        2 * π * ∫ t in (0:ℝ)..π, sin t * m' t ^ 2 := by
    rw [← intervalIntegral.integral_const_mul,
      ← intervalIntegral.integral_add (Continuous.intervalIntegrable (by fun_prop) _ _) (Continuous.intervalIntegrable (by fun_prop) _ _)]
    congr 1; ext t
    obtain ⟨-, a2, a3⟩ := sec t
    have := split (sec t).2.1 (μ := m' t) rfl 0
    simp only [sub_zero] at this
    rw [intervalIntegral.integral_const_mul, intervalIntegral.integral_add (Continuous.intervalIntegrable (by fun_prop) _ _)
      (Continuous.intervalIntegrable (by fun_prop) _ _), this]; ring
  rw [eL, eR]
  have := mul_le_mul_of_nonneg_left z (show 0 ≤ 2 * π by positivity)
  linarith

/-! Spherical coordinates in space. -/

/-- the point with radius r, polar angle t and azimuth s -/
def pt (r t s : ℝ) : Space := !₂[r * sin t * cos s, r * sin t * sin s, r * cos t]

lemma flat (g : Space → ℝ≥0∞) (hg : Measurable g) :
    (∫⁻ x, g x) = ∫⁻ z : ℝ, ∫⁻ p : ℝ × ℝ, g !₂[p.1, p.2, z] := by
  have m1 := PiLp.volume_preserving_ofLp (Fin 3)
  have m2 := volume_preserving_piFinSuccAbove (fun _ : Fin 3 => ℝ) 2
  have m3 := (MeasurePreserving.id (volume : Measure ℝ)).prod (volume_preserving_finTwoArrow ℝ)
  have hG : Measurable fun p : ℝ × (ℝ × ℝ) => g !₂[p.2.1, p.2.2, p.1] := by
    refine hg.comp ?_
    apply (PiLp.volume_preserving_toLp (Fin 3)).measurable.comp
    refine measurable_pi_lambda _ fun i => ?_
    fin_cases i <;> simp <;> fun_prop
  have := (m3.comp (m2.comp m1)).lintegral_comp hG
  rw [← Measure.volume_eq_prod, Measure.volume_eq_prod, lintegral_prod _ hG.aemeasurable] at this
  rw [← this]
  refine lintegral_congr fun x => ?_
  congr 1
  ext i
  fin_cases i <;> rfl

lemma polar (H : ℝ × ℝ → ℝ≥0∞) (hH : Measurable H) :
    (∫⁻ p, H p) = ∫⁻ r in Ioi (0:ℝ), ∫⁻ t in Ioo (-π) π, ENNReal.ofReal r * H (r * cos t, r * sin t) := by
  rw [← lintegral_comp_polarCoord_symm, polarCoord_target, Measure.volume_eq_prod, ← Measure.prod_restrict, lintegral_prod]
  · rfl
  · apply Measurable.aemeasurable
    simp only [polarCoord_symm_apply, smul_eq_mul]
    fun_prop

lemma spherical (g : Space → ℝ≥0∞) (hg : Measurable g) :
    (∫⁻ x, g x) = ∫⁻ r in Ioi (0:ℝ), ∫⁻ t in Ioo 0 π, ∫⁻ s in Ioo (-π) π, ENNReal.ofReal (r ^ 2 * sin t) * g (pt r t s) := by
  have mp : Measurable fun q : (ℝ × ℝ) × ℝ => (!₂[q.1.1, q.1.2, q.2] : Space) := by
    apply (PiLp.volume_preserving_toLp (Fin 3)).measurable.comp
    refine measurable_pi_lambda _ fun i => ?_
    fin_cases i <;> simp <;> fun_prop
  have mg := hg.comp mp
  set J : ℝ × ℝ → ℝ≥0∞ := fun p => ∫⁻ s in Ioo (-π) π, ENNReal.ofReal p.2 * g !₂[p.2 * cos s, p.2 * sin s, p.1] with hJ
  have mJ : Measurable J := by
    refine Measurable.lintegral_prod_right' (f := fun q : (ℝ × ℝ) × ℝ => ENNReal.ofReal q.1.2 * g !₂[q.1.2 * cos q.2, q.1.2 * sin q.2, q.1.1]) ?_
    refine Measurable.mul (by fun_prop) ?_
    exact mg.comp (show Measurable fun q : (ℝ × ℝ) × ℝ => ((q.1.2 * cos q.2, q.1.2 * sin q.2), q.1.1) by fun_prop)
  have mS : MeasurableSet {p : ℝ × ℝ | 0 < p.2} := measurableSet_lt measurable_const measurable_snd
  have mH := mJ.indicator mS
  have a1 : (∫⁻ x, g x) = ∫⁻ p : ℝ × ℝ, indicator {p : ℝ × ℝ | 0 < p.2} J p := by
    rw [flat g hg]
    refine Eq.trans ?_ (lintegral_prod (μ := volume) (ν := volume) _ mH.aemeasurable).symm
    refine lintegral_congr fun z => ?_
    refine (polar _ (mg.comp (show Measurable fun p : ℝ × ℝ => (p, z) by fun_prop))).trans ?_
    rw [← lintegral_indicator measurableSet_Ioi]
    refine lintegral_congr fun r => ?_
    by_cases hr : 0 < r
    · rw [indicator_of_mem (show r ∈ Ioi (0:ℝ) from hr), indicator_of_mem (show (z, r) ∈ {p : ℝ × ℝ | 0 < p.2} from hr)]; rfl
    · rw [indicator_of_notMem (show r ∉ Ioi (0:ℝ) from hr), indicator_of_notMem (show (z, r) ∉ {p : ℝ × ℝ | 0 < p.2} from hr)]
  rw [a1, polar _ mH]
  refine setLIntegral_congr_fun measurableSet_Ioi fun r hr => ?_
  have hr : 0 < r := hr
  rw [← lintegral_indicator measurableSet_Ioo, ← lintegral_indicator measurableSet_Ioo]
  refine lintegral_congr fun t => ?_
  by_cases ht : t ∈ Ioo 0 π
  · have sp := sin_pos_of_pos_of_lt_pi ht.1 ht.2
    rw [indicator_of_mem (show t ∈ Ioo (-π) π from ⟨by linarith [ht.1, pi_pos], ht.2⟩), indicator_of_mem ht,
      indicator_of_mem (show (r * cos t, r * sin t) ∈ {p : ℝ × ℝ | 0 < p.2} from mul_pos hr sp)]
    simp only [hJ]
    rw [← lintegral_const_mul' _ _ ENNReal.ofReal_ne_top]
    refine lintegral_congr fun s => ?_
    rw [← mul_assoc, ← ENNReal.ofReal_mul hr.le]
    simp only [pt]; congr 2; ring
  · rw [indicator_of_notMem ht]
    by_cases ht' : t ∈ Ioo (-π) π
    · have : t ≤ 0 := not_lt.1 fun h => ht ⟨h, ht'.2⟩
      rw [indicator_of_mem ht', indicator_of_notMem, mul_zero]
      simp only [mem_ofPred_eq, not_lt]
      exact mul_nonpos_of_nonneg_of_nonpos hr.le (sin_nonpos_of_nonpos_of_neg_pi_le this ht'.1.le)
    · rw [indicator_of_notMem ht']

/-- a double integral of a continuous nonnegative function, in both languages -/
lemma dbl {u : ℝ → ℝ → ℝ} (cu : Continuous fun p : ℝ × ℝ => u p.1 p.2) (hu : ∀ t ∈ Ioo 0 π, ∀ s, 0 ≤ u t s) :
    (∫⁻ t in Ioo 0 π, ∫⁻ s in Ioo (-π) π, ENNReal.ofReal (u t s)) = ENNReal.ofReal (∫ t in (0:ℝ)..π, ∫ s in (-π)..π, u t s) := by
  have hab : -π ≤ π := by linarith [pi_pos]
  have ci := cint (-π) π cu
  rw [intervalIntegral.integral_of_le pi_pos.le, integral_Ioc_eq_integral_Ioo, ofReal_integral_eq_lintegral_ofReal]
  · refine setLIntegral_congr_fun measurableSet_Ioo fun t ht => ?_
    have := cu.comp (Continuous.prodMk_right t)
    rw [intervalIntegral.integral_of_le hab, integral_Ioc_eq_integral_Ioo, ofReal_integral_eq_lintegral_ofReal]
    · exact (this.integrableOn_Icc (a := -π) (b := π)).mono_set Ioo_subset_Icc_self
    · exact .of_forall fun s => hu t ht s
  · exact ci.integrableOn_Icc.mono_set Ioo_subset_Icc_self
  · filter_upwards [ae_restrict_mem measurableSet_Ioo] with t ht
    exact intervalIntegral.integral_nonneg hab fun s _ => hu t ht s

/-! A function on space seen on the sphere of radius r. -/

lemma pt_eq (r t s : ℝ) : pt r t s = (r * sin t * cos s) • e 0 + (r * sin t * sin s) • e 1 + (r * cos t) • e 2 := by
  ext i; fin_cases i <;> simp [pt, e]

lemma pt_cont : Continuous fun p : ℝ × ℝ × ℝ => pt p.1 p.2.1 p.2.2 := by
  simp only [pt_eq]; fun_prop

lemma pt_norm_sq (r t s : ℝ) : ‖pt r t s‖ ^ 2 = r ^ 2 := by
  rw [EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_three]
  simp only [pt, PiLp.toLp_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
  linear_combination (r ^ 2 * sin t ^ 2) * sin_sq_add_cos_sq s + r ^ 2 * sin_sq_add_cos_sq t

lemma pt_norm {r : ℝ} (hr : 0 ≤ r) (t s : ℝ) : ‖pt r t s‖ = r :=
  (pow_left_inj₀ (norm_nonneg _) hr two_ne_zero).1 (pt_norm_sq r t s)

lemma grad_coord (f : Space → ℝ) (x : Space) (i : Fin 3) : gradient f x i = fderiv ℝ f x (e i) := by
  have : inner ℝ (gradient f x) (e i) = fderiv ℝ f x (e i) := by simp [gradient]
  rw [← this, e, EuclideanSpace.inner_single_right]; simp

/-- slope along the meridian -/
def sθ (f : Space → ℝ) (r t s : ℝ) : ℝ := r * cos t * cos s * fderiv ℝ f (pt r t s) (e 0) + r * cos t * sin s * fderiv ℝ f (pt r t s) (e 1)
  - r * sin t * fderiv ℝ f (pt r t s) (e 2)
/-- slope along the circle of latitude -/
def sφ (f : Space → ℝ) (r t s : ℝ) : ℝ := -(r * sin s) * fderiv ℝ f (pt r t s) (e 0) + r * cos s * fderiv ℝ f (pt r t s) (e 1)

lemma slopes (f : Space → ℝ) (r t s : ℝ) :
    ‖pt r t s‖ ^ 2 * ‖gradient f (pt r t s)‖ ^ 2 - inner ℝ (pt r t s) (gradient f (pt r t s)) ^ 2 = sθ f r t s ^ 2 + sφ f r t s ^ 2 := by
  have i1 : inner ℝ (pt r t s) (gradient f (pt r t s)) = r * sin t * cos s * fderiv ℝ f (pt r t s) (e 0) +
      r * sin t * sin s * fderiv ℝ f (pt r t s) (e 1) + r * cos t * fderiv ℝ f (pt r t s) (e 2) := by
    rw [PiLp.inner_apply, Fin.sum_univ_three]
    simp only [grad_coord]
    simp [pt]; ring
  rw [i1, pt_norm_sq, EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_three]
  simp only [grad_coord, sθ, sφ]
  generalize fderiv ℝ f (pt r t s) (e 0) = a
  generalize fderiv ℝ f (pt r t s) (e 1) = b
  generalize fderiv ℝ f (pt r t s) (e 2) = d
  have h1 : cos s ^ 2 = 1 - sin s ^ 2 := cos_sq' s
  have h2 : cos t ^ 2 = 1 - sin t ^ 2 := cos_sq' t
  ring_nf
  simp only [h1, h2]
  ring

lemma one_sphere {f : Space → ℝ} (hf : ContDiff ℝ ∞ f) (r : ℝ) {c : ℝ}
    (hc : c = 1 / 2 * ∫ t in (0:ℝ)..π, sin t * (1 / (2 * π) * ∫ s in (-π)..π, f (pt r t s))) :
    (∫ t in (0:ℝ)..π, ∫ s in (-π)..π, sin t * (f (pt r t s) - c) ^ 2) ≤
      1 / 2 * ∫ t in (0:ℝ)..π, ∫ s in (-π)..π, sin t * (sθ f r t s ^ 2 + sφ f r t s ^ 2) := by
  have cp : Continuous fun p : ℝ × ℝ => pt r p.1 p.2 := pt_cont.comp (Continuous.prodMk_right r)
  have cD : ∀ i, Continuous fun p : ℝ × ℝ => fderiv ℝ f (pt r p.1 p.2) (e i) := fun i =>
    ((hf.continuous_fderiv (by simp)).comp cp).clm_apply continuous_const
  have c0 := cD 0
  have c1 := cD 1
  have c2 := cD 2
  have cf := hf.continuous.comp cp
  have df : ∀ x, HasFDerivAt f (fderiv ℝ f x) x := fun x => (hf.differentiable (by simp) x).hasFDerivAt
  refine sphere (F := fun t s => f (pt r t s)) (Fθ := sθ f r) (Φ := sφ f r) cf (by unfold sθ; fun_prop) (by unfold sφ; fun_prop)
    (fun t s => ?_) (fun t s => ?_) (fun t => ?_) (fun s => ?_) (fun s => ?_) hc
  · have h : HasDerivAt (fun t => pt r t s) ((r * cos t * cos s) • e 0 + (r * cos t * sin s) • e 1 + (r * -sin t) • e 2) t := by
      simp only [pt_eq]
      exact ((((hasDerivAt_sin t).const_mul r).mul_const _ |>.smul_const _).add
        (((hasDerivAt_sin t).const_mul r).mul_const _ |>.smul_const _)).add ((hasDerivAt_cos t).const_mul r |>.smul_const _)
    refine ((df _).comp_hasDerivAt t h).congr_deriv ?_
    simp only [map_add, map_smul, smul_eq_mul, sθ]; ring
  · have h : HasDerivAt (fun s => pt r t s) ((r * sin t * -sin s) • e 0 + (r * sin t * cos s) • e 1) s := by
      simp only [pt_eq]
      exact (((hasDerivAt_cos s).const_mul (r * sin t) |>.smul_const _).add
        ((hasDerivAt_sin s).const_mul (r * sin t) |>.smul_const _)).add_const _
    refine ((df _).comp_hasDerivAt s h).congr_deriv ?_
    simp only [map_add, map_smul, smul_eq_mul, sφ]; ring
  · simp [pt]
  · simp [pt]
  · simp [pt]

lemma ring_int (r : ℝ) {W : Space → ℝ} (cW : Continuous W) (hW : ∀ x, 0 ≤ W x) :
    (∫⁻ t in Ioo 0 π, ∫⁻ s in Ioo (-π) π, ENNReal.ofReal (r ^ 2 * sin t) * ENNReal.ofReal (W (pt r t s))) =
      ENNReal.ofReal (∫ t in (0:ℝ)..π, ∫ s in (-π)..π, r ^ 2 * sin t * W (pt r t s)) := by
  have cp : Continuous fun p : ℝ × ℝ => W (pt r p.1 p.2) := cW.comp (pt_cont.comp (Continuous.prodMk_right r))
  have sp : ∀ t ∈ Ioo 0 π, 0 ≤ r ^ 2 * sin t := fun t ht => mul_nonneg (sq_nonneg _) (sin_pos_of_pos_of_lt_pi ht.1 ht.2).le
  rw [← dbl ((by fun_prop : Continuous fun p : ℝ × ℝ => r ^ 2 * sin p.1).mul cp) fun t ht s => mul_nonneg (sp t ht) (hW _)]
  refine setLIntegral_congr_fun measurableSet_Ioo fun t ht => ?_
  exact lintegral_congr fun s => (ENNReal.ofReal_mul (sp t ht)).symm

end FEX5.S
open Astra63.Gap (Space)

/-- S. The Poincare inequality on spheres, with any weight in the radius. The proof gives the best constant 1/2. -/
theorem FEX5.sphereGap : FEX5.SphereGap := by
  intro f hf
  set c : ℝ → ℝ := fun r => 1 / 2 * ∫ t in (0:ℝ)..π, sin t * (1 / (2 * π) * ∫ s in (-π)..π, f (S.pt r t s)) with hc
  have cc : Continuous c := by
    have h1 : Continuous fun p : ℝ × ℝ => ∫ s in (-π)..π, f (S.pt p.1 p.2 s) :=
      intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' (f := fun (p : ℝ × ℝ) s => f (S.pt p.1 p.2 s))
        (hf.continuous.comp (S.pt_cont.comp (show Continuous fun q : (ℝ × ℝ) × ℝ => (q.1.1, q.1.2, q.2) by fun_prop))) _ _
    exact continuous_const.mul (S.cint (u := fun r t => sin t * (1 / (2 * π) * ∫ s in (-π)..π, f (S.pt r t s))) 0 π (by fun_prop))
  refine ⟨c, cc, fun q cq hq ⟨ρ, hρ⟩ => ?_⟩
  have cf := hf.continuous
  have cg : Continuous (gradient f) := (InnerProductSpace.toDual ℝ Space).symm.continuous.comp (hf.continuous_fderiv (by simp))
  set L : Space → ℝ := fun x => q (‖x‖ ^ 2) * (f x - c ‖x‖) ^ 2
  set R : Space → ℝ := fun x => q (‖x‖ ^ 2) * (‖x‖ ^ 2 * ‖gradient f x‖ ^ 2 - inner ℝ x (gradient f x) ^ 2)
  have cL : Continuous L := by fun_prop
  have cR : Continuous R := by fun_prop
  have pL : ∀ x, 0 ≤ L x := fun x => mul_nonneg (hq _) (sq_nonneg _)
  have pR : ∀ x, 0 ≤ R x := fun x => mul_nonneg (hq _) (by
    have := sq_le_sq' (neg_le_of_abs_le (abs_real_inner_le_norm x (gradient f x))) (le_of_abs_le (abs_real_inner_le_norm x (gradient f x)))
    rw [mul_pow] at this; linarith)
  have iR : Integrable R := by
    refine cR.integrable_of_hasCompactSupport (HasCompactSupport.of_support_subset_isCompact (isCompact_closedBall (0 : Space) (max ρ 1)) fun x hx => ?_)
    rw [mem_closedBall_zero_iff]
    by_contra h
    push Not at h
    have a1 := (le_max_left ρ 1).trans_lt h
    have a2 := (le_max_right ρ 1).trans_lt h
    exact hx (by simp only [R]; rw [hρ _ (by nlinarith), zero_mul])
  have key : (∫⁻ x, ENNReal.ofReal (L x)) ≤ ∫⁻ x, ENNReal.ofReal (289 / 400 * R x) := by
    rw [S.spherical _ cL.measurable.ennreal_ofReal, S.spherical _ (cR.measurable.const_mul _).ennreal_ofReal]
    refine setLIntegral_mono' measurableSet_Ioi fun r hr => ?_
    have hr : 0 < r := hr
    rw [S.ring_int r cL pL, S.ring_int r (W := fun x => 289 / 400 * R x) (continuous_const.mul cR) fun x => mul_nonneg (by norm_num) (pR x)]
    apply ENNReal.ofReal_le_ofReal
    have e1 : ∀ t s, r ^ 2 * sin t * L (S.pt r t s) = r ^ 2 * q (r ^ 2) * (sin t * (f (S.pt r t s) - c r) ^ 2) := fun t s => by
      simp only [L]; rw [S.pt_norm hr.le]; ring
    have e2 : ∀ t s, r ^ 2 * sin t * (289 / 400 * R (S.pt r t s)) =
        r ^ 2 * q (r ^ 2) * 289 / 400 * (sin t * (S.sθ f r t s ^ 2 + S.sφ f r t s ^ 2)) := fun t s => by
      simp only [R]; rw [S.slopes, S.pt_norm hr.le]; ring
    simp only [e1, e2, intervalIntegral.integral_const_mul]
    have o := S.one_sphere hf r (c := c r) rfl
    simp only [intervalIntegral.integral_const_mul] at o
    have pos : 0 ≤ ∫ t in (0:ℝ)..π, sin t * ∫ s in (-π)..π, (S.sθ f r t s ^ 2 + S.sφ f r t s ^ 2) :=
      intervalIntegral.integral_nonneg pi_pos.le fun t ht => mul_nonneg (sin_nonneg_of_nonneg_of_le_pi ht.1 ht.2)
        (intervalIntegral.integral_nonneg (by linarith [pi_pos]) fun s _ => by positivity)
    have w : 0 ≤ r ^ 2 * q (r ^ 2) := mul_nonneg (sq_nonneg _) (hq _)
    calc _ ≤ r ^ 2 * q (r ^ 2) * (289 / 400 * ∫ t in (0:ℝ)..π, sin t * ∫ s in (-π)..π, (S.sθ f r t s ^ 2 + S.sφ f r t s ^ 2)) :=
          mul_le_mul_of_nonneg_left (by linarith) w
      _ = _ := by ring
  rw [← ofReal_integral_eq_lintegral_ofReal (iR.const_mul _) (.of_forall fun x => mul_nonneg (by norm_num) (pR x)), integral_const_mul] at key
  rw [integral_eq_lintegral_of_nonneg_ae (.of_forall pL) cL.aestronglyMeasurable]
  exact ENNReal.toReal_le_of_le_ofReal (mul_nonneg (by norm_num) (integral_nonneg pR)) key

#print axioms FEX5.sphereGap
