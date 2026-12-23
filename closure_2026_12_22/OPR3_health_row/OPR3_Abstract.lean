import Mathlib

/-!
# OPR3, part A: energy conservation and no growing mode for finite-energy waves

Lane OPR3 (spine row S14b). Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED.

V is the form domain, H the L^2 space with the mass weight, J : V -> H the inclusion, and the form of the medium is
a(u,v) = <u,v>_V - <Ju,Jv>_H. Nothing is asked of the medium: no derivative, no positivity (for conservation), no
compact support, no second time derivative with values in H.
-/

open Set Filter Topology MeasureTheory

noncomputable section

namespace OPR3

variable {V H : Type*} [NormedAddCommGroup V] [InnerProductSpace ℂ V] [NormedAddCommGroup H] [InnerProductSpace ℂ H]

/-- a finite-energy weak solution of K u_tt = div(G grad u): u(t) in the form domain, w = u_t in H -/
structure Wave (J : V →L[ℂ] H) (u : ℝ → V) (w : ℝ → H) : Prop where
  cont_u : Continuous u
  cont_w : Continuous w
  vel : ∀ t, HasDerivAt (fun s => J (u s)) (w t) t
  weak : ∀ φ : V, ∀ t, HasDerivAt (fun s => inner ℂ (J φ) (w s)) (-(inner ℂ φ (u t) - inner ℂ (J φ) (J (u t)))) t

/-- E = (1/2)(int K |u_t|^2 + a(u,u)) -/
def energy (J : V →L[ℂ] H) (u : ℝ → V) (w : ℝ → H) (t : ℝ) : ℝ :=
  (1 / 2) * (‖w t‖ ^ 2 + (‖u t‖ ^ 2 - ‖J (u t)‖ ^ 2))

variable {J : V →L[ℂ] H} {u : ℝ → V} {w : ℝ → H}

/-- the energy written with complex inner products -/
theorem energy_inner (t : ℝ) : ((2 * energy J u w t : ℝ) : ℂ) =
    inner ℂ (w t) (w t) + (inner ℂ (u t) (u t) - inner ℂ (J (u t)) (J (u t))) := by
  simp only [inner_self_eq_norm_sq_to_K, energy]
  push_cast
  simp only [Complex.coe_algebraMap]
  ring

section Conservation

variable [CompleteSpace V]

/-- the running time integral of u -/
def prim (u : ℝ → V) (t : ℝ) : V := ∫ s in (0 : ℝ)..t, u s

theorem prim_hasDeriv (hu : Continuous u) (t : ℝ) : HasDerivAt (prim u) (u t) t :=
  intervalIntegral.integral_hasDerivAt_right (hu.intervalIntegrable _ _)
    hu.stronglyMeasurable.stronglyMeasurableAtFilter hu.continuousAt

/-- the weak equation integrated once in time -/
theorem weak_integrated (h : Wave J u w) (φ : V) (t : ℝ) :
    inner ℂ (J φ) (w t) + (inner ℂ φ (prim u t) - inner ℂ (J φ) (J (prim u t))) = inner ℂ (J φ) (w 0) := by
  have hP := prim_hasDeriv h.cont_u
  have hJP : ∀ t, HasDerivAt (fun s => J (prim u s)) (J (u t)) t := fun t =>
    ((J.restrictScalars ℝ).hasFDerivAt.comp_hasDerivAt t (hP t))
  have hd : ∀ t, HasDerivAt (fun s => inner ℂ (J φ) (w s) +
      (inner ℂ φ (prim u s) - inner ℂ (J φ) (J (prim u s)))) 0 t := by
    intro t
    have h1 := (hasDerivAt_const t φ).inner ℂ (hP t)
    have h2 := (hasDerivAt_const t (J φ)).inner ℂ (hJP t)
    have h3 := (h.weak φ t).add (h1.sub h2)
    refine h3.congr_deriv ?_
    simp
  have hc := is_const_of_deriv_eq_zero (fun t => (hd t).differentiableAt) (fun t => (hd t).deriv) t 0
  beta_reduce at hc
  rw [hc]
  simp [prim]

/-- the time average of the wave over [t, t+h] and its velocity -/
def avg (h : ℝ) (u : ℝ → V) (t : ℝ) : V := h⁻¹ • (prim u (t + h) - prim u t)

theorem hasDeriv_shift {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {f f' : ℝ → E}
    (hf : ∀ t, HasDerivAt f (f' t) t) (h t : ℝ) :
    HasDerivAt (fun s => h⁻¹ • (f (s + h) - f s)) (h⁻¹ • (f' (t + h) - f' t)) t := by
  have h1 : HasDerivAt (fun s => f (s + h)) (f' (t + h)) t := (hf (t + h)).comp_add_const t h
  exact (h1.sub (hf t)).const_smul h⁻¹

/-- the averaged wave conserves its energy: it may be tested with its own velocity -/
theorem avg_energy_const (hw : Wave J u w) (h s t : ℝ) :
    energy J (avg h u) (fun r => h⁻¹ • (J (u (r + h)) - J (u r))) s =
      energy J (avg h u) (fun r => h⁻¹ • (J (u (r + h)) - J (u r))) t := by
  set W : ℝ → H := fun r => h⁻¹ • (J (u (r + h)) - J (u r)) with hW
  set v : ℝ → V := fun r => h⁻¹ • (u (r + h) - u r) with hv
  have hJv : ∀ r, J (v r) = W r := fun r => by
    simp only [hv, hW]
    rw [← Complex.coe_smul, ← Complex.coe_smul, map_smul, map_sub]
  have dU : ∀ r, HasDerivAt (avg h u) (v r) r := hasDeriv_shift (prim_hasDeriv hw.cont_u) h
  have dJU : ∀ r, HasDerivAt (fun r => J (avg h u r)) (W r) r := fun r => by
    rw [← hJv]
    exact ((J.restrictScalars ℝ).hasFDerivAt.comp_hasDerivAt r (dU r))
  have key : ∀ (φ : V) r, inner ℂ (J φ) (h⁻¹ • (w (r + h) - w r)) =
      -(inner ℂ φ (avg h u r) - inner ℂ (J φ) (J (avg h u r))) := by
    intro φ r
    have e1 := weak_integrated hw φ (r + h)
    have e2 := weak_integrated hw φ r
    simp only [avg]
    rw [← Complex.coe_smul, ← Complex.coe_smul, map_smul, map_sub]
    simp only [inner_smul_right, inner_sub_right]
    linear_combination ((h⁻¹ : ℝ) : ℂ) * (e1 - e2)
  have dW : ∀ r, HasDerivAt W (h⁻¹ • (w (r + h) - w r)) r := hasDeriv_shift hw.vel h
  have dE : ∀ r, HasDerivAt (fun r => inner ℂ (W r) (W r) + (inner ℂ (avg h u r) (avg h u r) -
      inner ℂ (J (avg h u r)) (J (avg h u r)))) 0 r := by
    intro r
    have h3 := ((dW r).inner ℂ (dW r)).add (((dU r).inner ℂ (dU r)).sub ((dJU r).inner ℂ (dJU r)))
    refine h3.congr_deriv ?_
    have k1 := key (v r) r
    rw [hJv] at k1
    have k2 := congrArg (starRingEnd ℂ) k1
    simp only [map_neg, map_sub, inner_conj_symm] at k2
    linear_combination k1 + k2
  have hc := is_const_of_deriv_eq_zero (fun t => (dE t).differentiableAt) (fun t => (dE t).deriv) s t
  beta_reduce at hc
  have e := (energy_inner (J := J) (u := avg h u) (w := W) s).trans
    (hc.trans (energy_inner (J := J) (u := avg h u) (w := W) t).symm)
  have := Complex.ofReal_injective e
  linarith

theorem avg_energy_tendsto (hw : Wave J u w) (t : ℝ) :
    Tendsto (fun h => energy J (avg h u) (fun r => h⁻¹ • (J (u (r + h)) - J (u r))) t) (𝓝[≠] 0)
      (𝓝 (energy J u w t)) := by
  have h1 : Tendsto (fun h => avg h u t) (𝓝[≠] 0) (𝓝 (u t)) :=
    (prim_hasDeriv hw.cont_u t).tendsto_slope_zero
  have h2 : Tendsto (fun h : ℝ => h⁻¹ • (J (u (t + h)) - J (u t))) (𝓝[≠] 0) (𝓝 (w t)) :=
    (hw.vel t).tendsto_slope_zero
  have h3 : Tendsto (fun h => J (avg h u t)) (𝓝[≠] 0) (𝓝 (J (u t))) := (J.continuous.tendsto _).comp h1
  unfold energy
  exact ((h2.norm.pow 2).add ((h1.norm.pow 2).sub (h3.norm.pow 2))).const_mul _

/-- A1: THE ENERGY OF EVERY FINITE-ENERGY WAVE IS CONSERVED. No smoothness, positivity or support is used -/
theorem energy_conserved (hw : Wave J u w) (s t : ℝ) : energy J u w s = energy J u w t := by
  refine tendsto_nhds_unique (avg_energy_tendsto hw s) ?_
  refine (avg_energy_tendsto hw t).congr fun h => ?_
  exact avg_energy_const hw h t s

end Conservation

/-- A2: a nonnegative medium gives a nonnegative energy -/
theorem energy_nonneg (hJ : ∀ v, ‖J v‖ ≤ ‖v‖) (u : ℝ → V) (w : ℝ → H) (t : ℝ) : 0 ≤ energy J u w t := by
  have := pow_le_pow_left₀ (norm_nonneg _) (hJ (u t)) 2
  unfold energy
  nlinarith [sq_nonneg ‖w t‖]

variable [CompleteSpace V]

/-- the velocity never exceeds what the energy allows -/
theorem vel_le (hJ : ∀ v, ‖J v‖ ≤ ‖v‖) (hw : Wave J u w) (t : ℝ) : ‖w t‖ ≤ Real.sqrt (2 * energy J u w 0) := by
  rw [energy_conserved hw 0 t]
  refine Real.le_sqrt_of_sq_le ?_
  have := pow_le_pow_left₀ (norm_nonneg _) (hJ (u t)) 2
  unfold energy
  linarith

/-- A3: AT MOST LINEAR GROWTH -/
theorem growth_linear (hJ : ∀ v, ‖J v‖ ≤ ‖v‖) (hw : Wave J u w) (t : ℝ) :
    ‖J (u t)‖ ≤ ‖J (u 0)‖ + Real.sqrt (2 * energy J u w 0) * |t| := by
  have h := Convex.norm_image_sub_le_of_norm_hasDerivWithin_le (s := univ) (f := fun s => J (u s)) (f' := w)
    (fun x _ => (hw.vel x).hasDerivWithinAt) (fun x _ => vel_le hJ hw x) convex_univ (mem_univ 0) (mem_univ t)
  rw [sub_zero, Real.norm_eq_abs] at h
  have h2 := norm_le_norm_add_norm_sub' (J (u t)) (J (u 0))
  linarith

theorem exp_beats_linear {a b c lam : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 < c) (hl : 0 < lam) :
    ∃ t : ℝ, 0 ≤ t ∧ a + b * t < c * Real.exp (lam * t) := by
  have hk : 0 < c * lam ^ 2 := by positivity
  set q := 2 * (a + b + 1) / (c * lam ^ 2) with hq
  have hq0 : 0 ≤ q := by positivity
  have hq1 : c * lam ^ 2 * q = 2 * (a + b + 1) := by rw [hq]; field_simp
  refine ⟨q + 1, by linarith, ?_⟩
  have h1 := Real.quadratic_le_exp_of_nonneg (x := lam * (q + 1)) (by positivity)
  have h2 : c * ((lam * (q + 1)) ^ 2 / 2) ≤ c * Real.exp (lam * (q + 1)) :=
    mul_le_mul_of_nonneg_left (by nlinarith [mul_nonneg hl.le (by linarith : (0:ℝ) ≤ q + 1)]) hc.le
  have h3 : c * ((lam * (q + 1)) ^ 2 / 2) = (c * lam ^ 2 * q + c * lam ^ 2) * (q + 1) / 2 := by ring
  rw [h3, hq1] at h2
  nlinarith [mul_nonneg ha hq0, mul_nonneg hk.le (by linarith : (0:ℝ) ≤ q + 1)]

/-- A4: NO GROWING MODE: the L^2 norm cannot keep up with any growing exponential -/
theorem no_exponential_growth (hJ : ∀ v, ‖J v‖ ≤ ‖v‖) (hw : Wave J u w) {c lam : ℝ} (hc : 0 < c) (hl : 0 < lam) :
    ¬ ∀ t : ℝ, 0 ≤ t → c * Real.exp (lam * t) ≤ ‖J (u t)‖ := by
  intro h
  obtain ⟨t, ht, h1⟩ := exp_beats_linear (norm_nonneg (J (u 0))) (Real.sqrt_nonneg (2 * energy J u w 0)) hc hl
  have h2 := growth_linear hJ hw t
  rw [abs_of_nonneg ht] at h2
  linarith [h t ht]

omit [CompleteSpace V] in
/-- time reversal -/
theorem Wave.reverse (hw : Wave J u w) : Wave J (fun t => u (-t)) (fun t => -w (-t)) where
  cont_u := hw.cont_u.comp continuous_neg
  cont_w := (hw.cont_w.comp continuous_neg).neg
  vel t := by
    have := (hw.vel (-t)).scomp t (hasDerivAt_neg t)
    simpa [Function.comp_def] using this
  weak φ t := by
    have := ((hw.weak φ (-t)).scomp t (hasDerivAt_neg t)).neg
    simp only [inner_neg_right]
    refine this.congr_deriv ?_
    simp

/-- A4, mode form: a mode exp(z t) f has a purely oscillating frequency -/
theorem mode_oscillates (hJ : ∀ v, ‖J v‖ ≤ ‖v‖) {z : ℂ} {f : V} (hf : J f ≠ 0)
    (hw : Wave J (fun t : ℝ => Complex.exp (z * t) • f) w) : z.re = 0 := by
  have hn : ∀ t : ℝ, ‖J (Complex.exp (z * t) • f)‖ = ‖J f‖ * Real.exp (z.re * t) := fun t => by
    rw [map_smul, norm_smul, Complex.norm_exp, mul_comm]; simp
  rcases lt_trichotomy z.re 0 with h | h | h
  · refine absurd ?_ (no_exponential_growth hJ hw.reverse (norm_pos_iff.2 hf) (neg_pos.2 h))
    intro t _
    have := hn (-t)
    beta_reduce at this ⊢
    rw [this]
    exact le_of_eq (by ring_nf)
  · exact h
  · exact absurd (fun t _ => (hn t).ge) (no_exponential_growth hJ hw (norm_pos_iff.2 hf) h)

omit [CompleteSpace V] in
theorem Wave.sub {u' : ℝ → V} {w' : ℝ → H} (h : Wave J u w) (h' : Wave J u' w') :
    Wave J (fun t => u t - u' t) (fun t => w t - w' t) where
  cont_u := h.cont_u.sub h'.cont_u
  cont_w := h.cont_w.sub h'.cont_w
  vel t := by
    simp only [map_sub]
    exact (h.vel t).sub (h'.vel t)
  weak φ t := by
    simp only [inner_sub_right, map_sub]
    refine ((h.weak φ t).sub (h'.weak φ t)).congr_deriv ?_
    ring

/-- the wave is controlled at every time by its data -/
theorem wave_bound (hJ : ∀ v, ‖J v‖ ≤ ‖v‖) (hw : Wave J u w) (t : ℝ) :
    ‖w t‖ ≤ ‖u 0‖ + ‖w 0‖ ∧ ‖u t‖ ≤ (2 + |t|) * (‖u 0‖ + ‖w 0‖) := by
  set d := ‖u 0‖ + ‖w 0‖
  have hd : 0 ≤ d := by positivity
  have hE : 2 * energy J u w 0 ≤ d ^ 2 := by
    unfold energy
    nlinarith [mul_nonneg (norm_nonneg (u 0)) (norm_nonneg (w 0)), sq_nonneg ‖J (u 0)‖]
  have hs : Real.sqrt (2 * energy J u w 0) ≤ d := Real.sqrt_le_iff.2 ⟨hd, hE⟩
  refine ⟨(vel_le hJ hw t).trans hs, ?_⟩
  have h1 := growth_linear hJ hw t
  have h2 : ‖J (u t)‖ ≤ (1 + |t|) * d := by
    have := mul_le_mul_of_nonneg_right hs (abs_nonneg t)
    have : ‖J (u 0)‖ ≤ d := (hJ _).trans (by simp [d])
    linarith
  have h3 : ‖u t‖ ^ 2 ≤ d ^ 2 + ((1 + |t|) * d) ^ 2 := by
    have e := energy_conserved hw 0 t
    have e2 : 2 * energy J u w t = ‖w t‖ ^ 2 + (‖u t‖ ^ 2 - ‖J (u t)‖ ^ 2) := by unfold energy; ring
    have := pow_le_pow_left₀ (norm_nonneg _) h2 2
    nlinarith [sq_nonneg ‖w t‖]
  refine le_of_sq_le_sq (h3.trans ?_) (by positivity)
  nlinarith [mul_nonneg (abs_nonneg t) (sq_nonneg d), sq_nonneg d]

/-- A5: the data fix the wave (J need not even be injective) -/
theorem wave_unique {u' : ℝ → V} {w' : ℝ → H} (hJ : ∀ v, ‖J v‖ ≤ ‖v‖) (h : Wave J u w) (h' : Wave J u' w')
    (h0 : u 0 = u' 0) (h1 : w 0 = w' 0) : u = u' ∧ w = w' := by
  have hb := wave_bound hJ (h.sub h')
  simp only [h0, h1, sub_self, norm_zero, add_zero, mul_zero] at hb
  exact ⟨funext fun t => sub_eq_zero.1 (norm_le_zero_iff.1 (hb t).2),
    funext fun t => sub_eq_zero.1 (norm_le_zero_iff.1 (hb t).1)⟩

/-- X, THE ALTERED TWIN: without a >= 0 the growth bound is false. Here a(u,u) = -(16/9)|u|^2 and u = exp(4t/5) -/
theorem twin_negative_medium : ∃ (J : ℂ →L[ℂ] ℂ) (u : ℝ → ℂ) (w : ℝ → ℂ), Wave J u w ∧
    (∀ v : ℂ, v ≠ 0 → ‖v‖ ^ 2 - ‖J v‖ ^ 2 < 0) ∧
    ∃ t, ‖J (u 0)‖ + Real.sqrt (2 * energy J u w 0) * |t| < ‖J (u t)‖ := by
  have dE : ∀ t : ℝ, HasDerivAt (fun s : ℝ => Complex.exp (4 / 5 * s)) (4 / 5 * Complex.exp (4 / 5 * t)) t := by
    intro t
    have h1 : HasDerivAt (fun s : ℝ => (4 / 5 : ℂ) * s) (4 / 5) t := by
      simpa using (Complex.ofRealCLM.hasDerivAt (x := t)).const_mul (4 / 5 : ℂ)
    simpa [mul_comm] using h1.cexp
  have hc : Continuous fun s : ℝ => Complex.exp (4 / 5 * s) := by fun_prop
  refine ⟨(5 / 3 : ℂ) • ContinuousLinearMap.id ℂ ℂ, fun t => Complex.exp (4 / 5 * t),
    fun t => 4 / 3 * Complex.exp (4 / 5 * t), ⟨hc, continuous_const.mul hc, fun t => ?_, fun φ t => ?_⟩, ?_, ?_⟩
  · refine ((dE t).const_mul (5 / 3 : ℂ)).congr_deriv ?_ |>.congr_of_eventuallyEq ?_
    · ring
    · exact .of_forall fun s => by simp
  · have := ((dE t).const_mul (4 / 3 : ℂ)).mul_const (starRingEnd ℂ (5 / 3 * φ))
    refine (this.congr_deriv ?_).congr_of_eventuallyEq (.of_forall fun s => by simp [mul_comm])
    simp [Complex.conj_ofNat]
    ring
  · intro v hv
    have : 0 < ‖v‖ := norm_pos_iff.2 hv
    simp only [smul_apply, ContinuousLinearMap.id_apply, smul_eq_mul, norm_mul]
    norm_num
    nlinarith
  · have hE := exp_beats_linear (a := ‖((5 / 3 : ℂ) • ContinuousLinearMap.id ℂ ℂ) (Complex.exp (4 / 5 * (0 : ℝ)))‖)
      (norm_nonneg _) (Real.sqrt_nonneg (2 * energy ((5 / 3 : ℂ) • ContinuousLinearMap.id ℂ ℂ)
        (fun t : ℝ => Complex.exp (4 / 5 * t)) (fun t : ℝ => 4 / 3 * Complex.exp (4 / 5 * t)) 0))
      (by norm_num : (0 : ℝ) < 5 / 3) (by norm_num : (0 : ℝ) < 4 / 5)
    obtain ⟨t, ht, h⟩ := hE
    refine ⟨t, ?_⟩
    rw [abs_of_nonneg ht]
    refine h.trans_eq ?_
    simp [Complex.norm_exp]

end OPR3

#print axioms OPR3.energy_conserved
#print axioms OPR3.energy_nonneg
#print axioms OPR3.growth_linear
#print axioms OPR3.no_exponential_growth
#print axioms OPR3.mode_oscillates
#print axioms OPR3.wave_unique
#print axioms OPR3.twin_negative_medium
