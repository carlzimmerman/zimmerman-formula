import LCC22_Statement
/-! FROM SIZE TO DISTANCE AND BACK. The world is written by its size t = lam r B(r); the distance is r = C t exp J(t), and this has an inverse. Also: the mean of a function over a ball, which the flows are made of. -/
open MeasureTheory Set Filter Topology
namespace LCC22

/-- the integral from the centre out, zero on the far side of the centre -/
noncomputable def Jt (j : ℝ → ℝ) (t : ℝ) : ℝ := ∫ v in (0 : ℝ)..(max t 0), j v
section
variable {j : ℝ → ℝ} (cj : Continuous j)
include cj
lemma Jt_c : Continuous (Jt j) := by
  have a : Continuous fun u : ℝ => ∫ v in (0 : ℝ)..u, j v := intervalIntegral.continuous_primitive (fun _ _ => cj.intervalIntegrable _ _) 0
  exact a.comp (continuous_id.max continuous_const)
lemma Jt_D {t : ℝ} (h : 0 < t) : HasDerivAt (Jt j) (j t) t := by
  refine (cj.integral_hasStrictDerivAt 0 t).hasDerivAt.congr_of_eventuallyEq ?_
  filter_upwards [Ioi_mem_nhds h] with v hv
  unfold Jt; rw [max_eq_left (le_of_lt hv)]
omit cj in
lemma Jt_0 {t : ℝ} (h : t ≤ 0) : Jt j t = 0 := by unfold Jt; rw [max_eq_right h, intervalIntegral.integral_same]
variable (j0 : ∀ v, 0 ≤ j v)
include j0
lemma Jt_mono : Monotone (Jt j) := fun p q h => by
  have a : Jt j q - Jt j p = ∫ v in (max p 0)..(max q 0), j v := intervalIntegral.integral_interval_sub_left (cj.intervalIntegrable _ _) (cj.intervalIntegrable _ _)
  have b : 0 ≤ ∫ v in (max p 0)..(max q 0), j v := intervalIntegral.integral_nonneg (max_le_max_right 0 h) fun v _ => j0 v
  linarith
lemma Jt_nn (t : ℝ) : 0 ≤ Jt j t := by
  have := Jt_mono cj j0 (min_le_left t 0); rwa [Jt_0 (min_le_right t 0)] at this
end
/-- the distance at size t -/
noncomputable def rho (j : ℝ → ℝ) (C t : ℝ) : ℝ := C * t * Real.exp (Jt j t)
section
variable {j : ℝ → ℝ} (cj : Continuous j) (j0 : ∀ v, 0 ≤ j v) {C : ℝ} (C0 : 0 < C)
include cj j0 C0
lemma rho_mono : StrictMono (rho j C) := fun p q h => by
  unfold rho
  rcases lt_or_ge p 0 with hp | hp
  · rcases le_or_gt q 0 with hq | hq
    · rw [Jt_0 hp.le, Jt_0 hq]; simp; exact mul_lt_mul_of_pos_left h C0
    · exact (mul_neg_of_neg_of_pos (mul_neg_of_pos_of_neg C0 hp) (Real.exp_pos _)).trans (by positivity)
  · refine mul_lt_mul (mul_lt_mul_of_pos_left h C0) (Real.exp_le_exp.2 (Jt_mono cj j0 h.le)) (Real.exp_pos _) (by have := hp.trans h.le; positivity)
lemma rho_onto : Function.Surjective (rho j C) := by
  have c : Continuous (rho j C) := (continuous_const.mul continuous_id).mul (Real.continuous_exp.comp (Jt_c cj))
  refine c.surjective ?_ ?_
  · refine tendsto_atTop_mono' atTop ?_ (Tendsto.const_mul_atTop C0 tendsto_id)
    filter_upwards [eventually_ge_atTop (0 : ℝ)] with t ht
    exact le_mul_of_one_le_right (mul_nonneg C0.le ht) (Real.one_le_exp (Jt_nn cj j0 t))
  · refine (Tendsto.const_mul_atBot C0 tendsto_id).congr' ?_
    filter_upwards [eventually_le_atBot (0 : ℝ)] with t ht
    show C * t = C * t * Real.exp (Jt j t); rw [Jt_0 ht, Real.exp_zero, mul_one]
/-- the size at distance r -/
theorem size_at : ∃ τ : ℝ → ℝ, Continuous τ ∧ StrictMono τ ∧ (∀ t, τ (rho j C t) = t) ∧ (∀ r, rho j C (τ r) = r) ∧ (∀ r, 0 < τ r ↔ 0 < r) ∧
    ∀ (S : ℝ → ℝ) (r : ℝ), 0 < r → 0 < S (τ r) → j (τ r) * (τ r * S (τ r)) = 1 - S (τ r) → HasDerivAt τ (τ r * S (τ r) / r) r := by
  let o := (rho_mono cj j0 C0).orderIsoOfSurjective _ (rho_onto cj j0 C0)
  have l : ∀ t, o.symm (rho j C t) = t := fun t => o.symm_apply_apply t
  have l' : ∀ r, rho j C (o.symm r) = r := fun r => o.apply_symm_apply r
  have z : rho j C 0 = 0 := by unfold rho; ring
  have pos : ∀ r, 0 < o.symm r ↔ 0 < r := fun r => by
    conv_rhs => rw [← l' r, ← z]
    exact (rho_mono cj j0 C0).lt_iff_lt.symm
  refine ⟨o.symm, o.symm.continuous, o.symm.strictMono, l, l', pos, fun S r hr hS h => ?_⟩
  have t0 := (pos r).2 hr
  set t := o.symm r with ht
  have d : HasDerivAt (rho j C) (r / (t * S t)) t := by
    have a := ((hasDerivAt_id t).const_mul C).fun_mul (Jt_D cj t0).exp
    refine HasDerivAt.congr_deriv (f := rho j C) a ?_
    have e := l' r; rw [← ht] at e; unfold rho at e
    have hS' := hS.ne'; have t0' := t0.ne'
    rw [eq_div_iff (by positivity)]
    simp only [id_eq, mul_one]
    linear_combination (C * t * Real.exp (Jt j t)) * h + e
  have := d.of_local_left_inverse (f := rho j C) (g := o.symm) (a := r) o.symm.continuous.continuousAt (by positivity) (Eventually.of_forall l')
  exact this.congr_deriv (by rw [inv_div])
end

/-! ### the mean over a ball -/
/-- (1/r^2) times the integral of v^2 h(v) from the centre to r -/
noncomputable def swell (h : ℝ → ℝ) (r : ℝ) : ℝ := (∫ v in (0 : ℝ)..r, v ^ 2 * h v) / r ^ 2
lemma swell_D {h : ℝ → ℝ} (ch : Continuous h) {r : ℝ} (hr : 0 < r) : HasDerivAt (swell h) (h r - 2 * swell h r / r) r := by
  have a : HasDerivAt (fun r => ∫ v in (0 : ℝ)..r, v ^ 2 * h v) (r ^ 2 * h r) r := (Continuous.integral_hasStrictDerivAt (f := fun v => v ^ 2 * h v) (by fun_prop) 0 r).hasDerivAt
  refine HasDerivAt.congr_deriv (f := swell h) (a.fun_div ((hasDerivAt_id r).fun_pow 2) (by simp; exact hr.ne')) ?_
  have := hr.ne'
  unfold swell; simp only [id_eq]; field_simp; ring
lemma swell_c {h : ℝ → ℝ} (ch : Continuous h) : Continuous (swell h) := by
  have e : swell h = fun r => r * ∫ v in (0 : ℝ)..1, v ^ 2 * h (r * v) := funext fun r => by
    unfold swell
    rcases eq_or_ne r 0 with hr | hr
    · subst hr; simp
    · have := intervalIntegral.mul_integral_comp_mul_left (f := fun v => v ^ 2 * h v) (a := 0) (b := 1) r
      rw [mul_zero, mul_one] at this
      rw [← this]
      have q : ∫ v in (0 : ℝ)..1, (r * v) ^ 2 * h (r * v) = r ^ 2 * ∫ v in (0 : ℝ)..1, v ^ 2 * h (r * v) := by
        rw [← intervalIntegral.integral_const_mul]; exact intervalIntegral.integral_congr fun v _ => by ring
      rw [q]; field_simp
  rw [e]
  refine continuous_id.mul (intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' (f := fun r v => v ^ 2 * h (r * v)) (by unfold Function.uncurry; fun_prop) 0 1)
end LCC22
