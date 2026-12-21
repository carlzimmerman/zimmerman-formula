import Mathlib

/-!
# SHO2: do the action's own conditions fix where the law ends?

x = g/a0.  `muS x = x/(1+x)` is the adopted law.  `boost mu x = x (1 - mu x)` is the extra
field in units of a0.  `IsDelta mu D` says that D = 2 Int_0^inf x (1 - mu x) dx and that the
integral exists.  Under premises P1 and P2 of the frozen criteria, kappa^2 = 8 pi / D.
P1 and P2 are NOT proved here; they are used only to translate D into kappa.

Nothing below certifies a physical premise.  Physical premises are hypotheses or definitions
with a comment naming them.
-/

open Set MeasureTheory Filter Topology
open scoped ContDiff

noncomputable section

namespace SHO2

/-- The adopted law. -/
def muS (x : ℝ) : ℝ := x / (1 + x)

/-- The extra field, in units of a0. -/
def boost (mu : ℝ → ℝ) (x : ℝ) : ℝ := x * (1 - mu x)

/-- `D` is the finite vacuum number of the law `mu`. -/
def IsDelta (mu : ℝ → ℝ) (D : ℝ) : Prop :=
  IntegrableOn (boost mu) (Ioi 0) ∧ 2 * ∫ x in Ioi (0:ℝ), boost mu x = D

/-- The vacuum number of the adopted law cut sharply at `x`. -/
def gap (x : ℝ) : ℝ := 2 * (x - Real.log (1 + x))

/-- Condition A (static health, single-potential form): `mu > 0`, `mu ≤ 1` (the boost is not
negative), `mu` non-decreasing, and `d(x mu)/dx > 0` (ellipticity, strict convexity of the
static energy). -/
def Healthy (mu : ℝ → ℝ) : Prop :=
  ∀ x, 0 < x → 0 < mu x ∧ mu x ≤ 1 ∧ 0 ≤ deriv mu x ∧ 0 < deriv (fun s => s * mu s) x

/-- Condition B, capped form.  The longitudinal speed squared of a single-field fluctuation is
`1 + x mu'/mu` (theorem `speed_ratio`).  The adopted law reaches 2 at low field.  The cap asks
that the end of the law is never faster than that. -/
def SpeedCapped (mu : ℝ → ℝ) : Prop := ∀ x, 0 < x → x * deriv mu x ≤ mu x

/-! ## Elementary facts about `gap` -/

lemma gap_hasDeriv {x : ℝ} (hx : 0 ≤ x) : HasDerivAt gap (2 * (x / (1 + x))) x := by
  have h1 : (1 + x) ≠ 0 := by positivity
  have h := ((hasDerivAt_id x).sub (((hasDerivAt_id x).const_add 1).log h1)).const_mul 2
  have e : 2 * (x / (1 + x)) = 2 * (1 - 1 / (1 + x)) := by field_simp; ring
  rw [e]; exact h

lemma gap_strictMono : StrictMonoOn gap (Ici 0) := by
  apply strictMonoOn_of_deriv_pos (convex_Ici 0)
  · exact fun x hx => (gap_hasDeriv hx).continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ici] at hx
    have hx' : (0:ℝ) < x := hx
    rw [(gap_hasDeriv hx'.le).deriv]; positivity

lemma gap_zero : gap 0 = 0 := by simp [gap]

lemma integral_simple {X : ℝ} (hX : 0 ≤ X) : ∫ x in (0:ℝ)..X, x / (1 + x) = gap X / 2 := by
  have hc : ContinuousOn (fun x : ℝ => x / (1 + x)) (uIcc 0 X) := by
    rw [uIcc_of_le hX]
    apply ContinuousOn.div continuousOn_id (by fun_prop)
    intro x hx; have := hx.1; positivity
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt (a := 0) (b := X)
    (f := fun x => gap x / 2) (f' := fun x => x / (1 + x))
    (fun x hx => by
      rw [uIcc_of_le hX] at hx
      have := (gap_hasDeriv hx.1).div_const 2
      rwa [mul_div_cancel_left₀ _ (two_ne_zero)] at this) hc.intervalIntegrable
  rw [h, gap_zero]; ring

/-! ## The C-infinity profile and its slope bound -/

lemma glue_hasDeriv {t : ℝ} (ht : 0 < t) :
    HasDerivAt expNegInvGlue (Real.exp (-t⁻¹) * (t ^ 2)⁻¹) t := by
  have h1 : HasDerivAt (fun s : ℝ => Real.exp (-s⁻¹)) (Real.exp (-t⁻¹) * (t ^ 2)⁻¹) t := by
    have := ((hasDerivAt_inv ht.ne').neg).exp
    simpa using this
  apply h1.congr_of_eventuallyEq
  filter_upwards [lt_mem_nhds ht] with s hs
  simp [expNegInvGlue, not_le.mpr hs]

lemma glue_deriv_le {t : ℝ} (ht : 0 < t) :
    Real.exp (-t⁻¹) * (t ^ 2)⁻¹ ≤ 4 * Real.exp (-2) := by
  set s := t⁻¹ with hs
  have hspos : 0 < s := inv_pos.mpr ht
  have e : (t ^ 2)⁻¹ = s ^ 2 := by rw [hs, inv_pow]
  rw [e]
  have h1 : s / 2 ≤ Real.exp (s / 2 - 1) := by have := Real.add_one_le_exp (s / 2 - 1); linarith
  have h2 : (s / 2) ^ 2 ≤ Real.exp (s / 2 - 1) ^ 2 := pow_le_pow_left₀ (by positivity) h1 2
  have h3 : Real.exp (s / 2 - 1) ^ 2 = Real.exp (s - 2) := by
    rw [← Real.exp_nat_mul]; congr 1; push_cast; ring
  rw [h3] at h2
  have h4 : Real.exp (-s) * Real.exp (s - 2) = Real.exp (-2) := by rw [← Real.exp_add]; congr 1; ring
  have h5 := mul_le_mul_of_nonneg_left h2 (Real.exp_pos (-s)).le
  rw [h4] at h5
  nlinarith

lemma glue_denom_ge {t : ℝ} (h0 : 0 < t) (h1 : t < 1) :
    Real.exp (-2) ≤ expNegInvGlue t + expNegInvGlue (1 - t) := by
  have key : ∀ s : ℝ, 1 / 2 ≤ s → Real.exp (-2) ≤ expNegInvGlue s := by
    intro s hs
    have hs0 : 0 < s := by linarith
    simp only [expNegInvGlue, not_le.mpr hs0, ite_false]
    apply Real.exp_le_exp.mpr
    have : s⁻¹ ≤ 2 := by rw [inv_le_comm₀ hs0 (by norm_num)]; linarith
    linarith
  rcases le_total (1 / 2) t with h | h
  · have := key t h; have := expNegInvGlue.nonneg (1 - t); linarith
  · have := key (1 - t) (by linarith); have := expNegInvGlue.nonneg t; linarith

/-- Shorthand for Mathlib's C-infinity step. -/
abbrev T : ℝ → ℝ := Real.smoothTransition

lemma T_differentiable : Differentiable ℝ T :=
  (Real.smoothTransition.contDiff (n := 1)).differentiable (by norm_num)

lemma T_deriv_nonneg (t : ℝ) : 0 ≤ deriv T t := Real.smoothTransition.monotone.deriv_nonneg

lemma T_deriv_left {t : ℝ} (ht : t ≤ 0) : deriv T t = 0 := by
  apply IsLocalMin.deriv_eq_zero
  apply Filter.Eventually.of_forall
  intro s
  simp only [T, Real.smoothTransition.zero_of_nonpos ht]
  exact Real.smoothTransition.nonneg s

lemma T_deriv_right {t : ℝ} (ht : 1 ≤ t) : deriv T t = 0 := by
  apply IsLocalMax.deriv_eq_zero
  apply Filter.Eventually.of_forall
  intro s
  simp only [T, Real.smoothTransition.one_of_one_le ht]
  exact Real.smoothTransition.le_one s

/-- The slope of the C-infinity step never exceeds 8. -/
lemma T_deriv_le (t : ℝ) : deriv T t ≤ 8 := by
  rcases le_or_gt t 0 with h | h0
  · rw [T_deriv_left h]; norm_num
  rcases le_or_gt 1 t with h | h1
  · rw [T_deriv_right h]; norm_num
  have h1' : 0 < 1 - t := by linarith
  set a := expNegInvGlue t with ha
  set b := expNegInvGlue (1 - t) with hb
  have ha0 : 0 ≤ a := expNegInvGlue.nonneg t
  have hb0 : 0 ≤ b := expNegInvGlue.nonneg (1 - t)
  set a' := Real.exp (-t⁻¹) * (t ^ 2)⁻¹ with ha'
  set b' := Real.exp (-(1 - t)⁻¹) * ((1 - t) ^ 2)⁻¹ with hb'
  have hda : HasDerivAt expNegInvGlue a' t := glue_hasDeriv h0
  have hdb : HasDerivAt (fun s => expNegInvGlue (1 - s)) (-b') t := by
    have h : HasDerivAt (fun s => expNegInvGlue (1 - s)) (b' * -1) t :=
      (glue_hasDeriv h1').comp t ((hasDerivAt_id t).const_sub 1)
    rwa [mul_neg_one] at h
  have hpos : 0 < a + b := Real.smoothTransition.pos_denom t
  have hT : HasDerivAt T ((a' * (a + b) - a * (a' + -b')) / (a + b) ^ 2) t :=
    hda.div (hda.add hdb) hpos.ne'
  rw [hT.deriv, div_le_iff₀ (by positivity)]
  have hE := Real.exp_pos (-2)
  have h4a : a' ≤ 4 * Real.exp (-2) := glue_deriv_le h0
  have h4b : b' ≤ 4 * Real.exp (-2) := glue_deriv_le h1'
  have hd : Real.exp (-2) ≤ a + b := glue_denom_ge h0 h1
  have ka : a' ≤ 4 * (a + b) := by linarith
  have kb : b' ≤ 4 * (a + b) := by linarith
  have m1 : a' * b ≤ 4 * (a + b) * (a + b) := by
    calc a' * b ≤ 4 * (a + b) * b := mul_le_mul_of_nonneg_right ka hb0
      _ ≤ 4 * (a + b) * (a + b) := mul_le_mul_of_nonneg_left (by linarith) (by positivity)
  have m2 : a * b' ≤ 4 * (a + b) * (a + b) := by
    calc a * b' ≤ a * (4 * (a + b)) := mul_le_mul_of_nonneg_left kb ha0
      _ ≤ (a + b) * (4 * (a + b)) := mul_le_mul_of_nonneg_right (by linarith) (by positivity)
      _ = _ := by ring
  nlinarith

/-! ## The family: the adopted law up to `x1`, then a C-infinity return to Newton of width `w` -/

/-- `fam x1 w` equals `x/(1+x)` for `x ≤ x1` and `1` for `x ≥ x1 + w`. -/
def fam (x1 w : ℝ) (x : ℝ) : ℝ := 1 - (1 / (1 + x)) * (1 - T ((x - x1) / w))

lemma fam_agree {x1 w x : ℝ} (hw : 0 < w) (h0 : 0 ≤ x) (hx : x ≤ x1) : fam x1 w x = muS x := by
  have : T ((x - x1) / w) = 0 :=
    Real.smoothTransition.zero_of_nonpos (div_nonpos_of_nonpos_of_nonneg (by linarith) hw.le)
  have h1 : (1 + x) ≠ 0 := by positivity
  simp only [fam, this, muS]; field_simp; ring

lemma fam_end {x1 w x : ℝ} (hw : 0 < w) (hx : x1 + w ≤ x) : fam x1 w x = 1 := by
  have : T ((x - x1) / w) = 1 :=
    Real.smoothTransition.one_of_one_le (by rw [le_div_iff₀ hw]; linarith)
  simp [fam, this]

lemma fam_smooth (x1 w : ℝ) : ContDiffOn ℝ ∞ (fam x1 w) (Ioi (-1)) := by
  unfold fam
  have hT : ContDiff ℝ ∞ (fun x : ℝ => T ((x - x1) / w)) :=
    (Real.smoothTransition.contDiff (n := ⊤)).comp ((contDiff_id.sub contDiff_const).div_const w)
  apply ContDiffOn.sub contDiffOn_const
  apply ContDiffOn.mul
  · apply ContDiffOn.div contDiffOn_const (contDiff_const.add contDiff_id).contDiffOn
    intro x hx
    have : (-1:ℝ) < x := hx
    simp only [id]; linarith
  · exact contDiffOn_const.sub hT.contDiffOn

lemma fam_hasDeriv {x1 w x : ℝ} (hx : 0 < x) :
    HasDerivAt (fam x1 w)
      ((1 - T ((x - x1) / w)) / (1 + x) ^ 2 + deriv T ((x - x1) / w) / w / (1 + x)) x := by
  have h1 : (1 + x) ≠ 0 := by positivity
  have hi : HasDerivAt (fun s : ℝ => 1 / (1 + s)) (-1 / (1 + x) ^ 2) x := by
    have h : HasDerivAt (fun s : ℝ => (1 + s)⁻¹) (-1 / (1 + x) ^ 2) x :=
      ((hasDerivAt_id x).const_add 1).inv h1
    simpa only [one_div] using h
  have hl : HasDerivAt (fun s : ℝ => (s - x1) / w) (1 / w) x :=
    ((hasDerivAt_id x).sub_const x1).div_const w
  have hT : HasDerivAt (fun s => T ((s - x1) / w)) (deriv T ((x - x1) / w) * (1 / w)) x :=
    (T_differentiable _).hasDerivAt.comp x hl
  have := (hi.mul (hT.const_sub 1)).const_sub 1
  exact this.congr_deriv (by field_simp; ring)

lemma fam_healthy {x1 w : ℝ} (hw : 0 < w) : Healthy (fam x1 w) := by
  intro x hx
  have hT0 := Real.smoothTransition.nonneg ((x - x1) / w)
  have hT1 := Real.smoothTransition.le_one ((x - x1) / w)
  have hd := T_deriv_nonneg ((x - x1) / w)
  have h1 : 0 < 1 + x := by positivity
  have e : fam x1 w x = (x + T ((x - x1) / w)) / (1 + x) := by
    simp only [fam]; field_simp; ring
  have hpos : 0 < fam x1 w x := by rw [e]; positivity
  have hder := fam_hasDeriv (x1 := x1) (w := w) hx
  have hdn : 0 ≤ deriv (fam x1 w) x := by
    rw [hder.deriv]
    have : 0 ≤ 1 - T ((x - x1) / w) := by linarith
    positivity
  refine ⟨hpos, ?_, hdn, ?_⟩
  · rw [e, div_le_one h1]; linarith
  · have h2 := (hasDerivAt_id x).mul hder
    have h3 : deriv (fun s => s * fam x1 w s) x = 1 * fam x1 w x + x * deriv (fam x1 w) x := by
      rw [hder.deriv]; exact h2.deriv
    rw [h3]; positivity

lemma fam_capped {x1 w : ℝ} (hx1 : 0 < x1) (hw : 8 * (1 + x1) / x1 ≤ w) :
    SpeedCapped (fam x1 w) := by
  have hw0 : 0 < w := lt_of_lt_of_le (by positivity) hw
  intro x hx
  rw [(fam_hasDeriv hx).deriv]
  set τ := T ((x - x1) / w) with hτ
  set δ := deriv T ((x - x1) / w) with hδ
  have hT0 : 0 ≤ τ := Real.smoothTransition.nonneg _
  have h1 : 0 < 1 + x := by positivity
  have e : fam x1 w x = (x + τ) / (1 + x) := by simp only [fam]; field_simp; ring
  rw [e]
  have main : (1 - τ) / (1 + x) + δ / w ≤ 1 := by
    rcases le_or_gt x x1 with h | h
    · have hneg : (x - x1) / w ≤ 0 := div_nonpos_of_nonpos_of_nonneg (by linarith) hw0.le
      have : δ = 0 := T_deriv_left hneg
      rw [this, zero_div, add_zero, div_le_one h1]; linarith
    · have a1 : (1 - τ) / (1 + x) ≤ 1 / (1 + x1) := by
        rw [div_le_div_iff₀ h1 (by positivity)]
        nlinarith
      have a2 : δ / w ≤ x1 / (1 + x1) := by
        rw [div_le_div_iff₀ hw0 (by positivity)]
        have h8 : δ ≤ 8 := T_deriv_le _
        have := (div_le_iff₀ hx1).mp hw
        nlinarith
      have a3 : 1 / (1 + x1) + x1 / (1 + x1) = 1 := by field_simp
      linarith
  have e2 : x * ((1 - τ) / (1 + x) ^ 2 + δ / w / (1 + x))
      = x * ((1 - τ) / (1 + x) + δ / w) / (1 + x) := by field_simp
  rw [e2]
  apply div_le_div_of_nonneg_right _ h1.le
  nlinarith

/-! ### The vacuum number of the family -/

/-- Extra part of the vacuum number that comes from the return, as a function of its width. -/
def extra (x1 w : ℝ) : ℝ :=
  2 * (w * ∫ t in (0:ℝ)..1, (|x1 + w * t| / (1 + |x1 + w * t|)) * (1 - T t))

lemma extra_continuous (x1 : ℝ) : Continuous (extra x1) := by
  unfold extra
  refine continuous_const.mul (continuous_id.mul ?_)
  apply intervalIntegral.continuous_parametric_intervalIntegral_of_continuous'
  have hT : Continuous T := Real.smoothTransition.continuous
  have : Continuous fun p : ℝ × ℝ => |x1 + p.1 * p.2| / (1 + |x1 + p.1 * p.2|) := by
    apply Continuous.div (by fun_prop) (by fun_prop)
    intro p; positivity
  exact this.mul (continuous_const.sub (hT.comp continuous_snd))

lemma T_mass_pos : 0 < ∫ t in (0:ℝ)..1, (1 - T t) := by
  have hT : Continuous T := Real.smoothTransition.continuous
  apply intervalIntegral.integral_pos (by norm_num) (by fun_prop)
  · intro t _; have := Real.smoothTransition.le_one t; simp only [T]; linarith
  · exact ⟨0, by simp, by simp [T, Real.smoothTransition.zero]⟩

lemma extra_integrable (x1 w : ℝ) :
    IntervalIntegrable (fun t => (|x1 + w * t| / (1 + |x1 + w * t|)) * (1 - T t)) volume 0 1 := by
  have hT : Continuous T := Real.smoothTransition.continuous
  apply Continuous.intervalIntegrable
  apply Continuous.mul _ (by fun_prop)
  apply Continuous.div (by fun_prop) (by fun_prop)
  intro p; positivity

lemma extra_lower {x1 w : ℝ} (hx1 : 0 < x1) (hw : 0 ≤ w) :
    2 * (w * (x1 / (1 + x1) * ∫ t in (0:ℝ)..1, (1 - T t))) ≤ extra x1 w := by
  unfold extra
  have hT : Continuous T := Real.smoothTransition.continuous
  rw [← intervalIntegral.integral_const_mul]
  have : ∫ t in (0:ℝ)..1, x1 / (1 + x1) * (1 - T t)
      ≤ ∫ t in (0:ℝ)..1, (|x1 + w * t| / (1 + |x1 + w * t|)) * (1 - T t) := by
    apply intervalIntegral.integral_mono_on (by norm_num)
      ((by fun_prop : Continuous fun t => x1 / (1 + x1) * (1 - T t)).intervalIntegrable _ _)
      (extra_integrable x1 w)
    intro t ht
    have h1 : 0 ≤ 1 - T t := by have := Real.smoothTransition.le_one t; simp only [T]; linarith
    apply mul_le_mul_of_nonneg_right _ h1
    have hwt : 0 ≤ w * t := mul_nonneg hw ht.1
    rw [abs_of_nonneg (by linarith), div_le_div_iff₀ (by linarith) (by linarith)]
    nlinarith
  have := mul_le_mul_of_nonneg_left this hw
  linarith

lemma extra_upper {x1 w : ℝ} (hw : 0 ≤ w) : extra x1 w ≤ 2 * w := by
  unfold extra
  have : ∫ t in (0:ℝ)..1, (|x1 + w * t| / (1 + |x1 + w * t|)) * (1 - T t)
      ≤ ∫ _t in (0:ℝ)..1, (1:ℝ) := by
    apply intervalIntegral.integral_mono_on (by norm_num) (extra_integrable x1 w) (by simp)
    intro t _
    have h0 : 0 ≤ T t := Real.smoothTransition.nonneg t
    have h1 : T t ≤ 1 := Real.smoothTransition.le_one t
    have h2 : |x1 + w * t| / (1 + |x1 + w * t|) ≤ 1 := by
      rw [div_le_one (by positivity)]; linarith [abs_nonneg (x1 + w * t)]
    have h3 : 0 ≤ |x1 + w * t| / (1 + |x1 + w * t|) := by positivity
    nlinarith
  have h1 : ∫ _t in (0:ℝ)..1, (1:ℝ) = 1 := by simp
  rw [h1] at this
  nlinarith

lemma fam_isDelta {x1 w : ℝ} (hx1 : 0 < x1) (hw : 0 < w) :
    IsDelta (fam x1 w) (gap x1 + extra x1 w) := by
  have hT : Continuous T := Real.smoothTransition.continuous
  set B : ℝ → ℝ := fun x => (|x| / (1 + |x|)) * (1 - T ((x - x1) / w)) with hB
  have hBc : Continuous B := by
    apply Continuous.mul _ (by fun_prop)
    apply Continuous.div (by fun_prop) (by fun_prop)
    intro p; positivity
  have hbB : ∀ x, 0 ≤ x → boost (fam x1 w) x = B x := by
    intro x hx
    have : (1 + x) ≠ 0 := by positivity
    simp only [boost, fam, hB, abs_of_nonneg hx]; field_simp; ring
  have hzero : ∀ x ∈ Ioi (x1 + w), boost (fam x1 w) x = 0 := by
    intro x hx; simp [boost, fam_end hw (le_of_lt hx)]
  have hsplit : Ioi (0:ℝ) = Ioc 0 (x1 + w) ∪ Ioi (x1 + w) :=
    (Ioc_union_Ioi_eq_Ioi (by linarith)).symm
  have hI1 : IntegrableOn (boost (fam x1 w)) (Ioc 0 (x1 + w)) := by
    have : IntegrableOn B (Ioc 0 (x1 + w)) :=
      (hBc.integrableOn_Icc).mono_set Ioc_subset_Icc_self
    exact this.congr_fun (fun x hx => (hbB x hx.1.le).symm) measurableSet_Ioc
  have hI2 : IntegrableOn (boost (fam x1 w)) (Ioi (x1 + w)) :=
    integrableOn_zero.congr_fun (fun x hx => (hzero x hx).symm) measurableSet_Ioi
  refine ⟨by rw [hsplit]; exact hI1.union hI2, ?_⟩
  rw [hsplit, setIntegral_union (Ioc_disjoint_Ioi le_rfl) measurableSet_Ioi hI1 hI2,
    setIntegral_congr_fun measurableSet_Ioi hzero]
  rw [setIntegral_congr_fun measurableSet_Ioc (fun x hx => hbB x hx.1.le),
    ← intervalIntegral.integral_of_le (by linarith : (0:ℝ) ≤ x1 + w),
    ← intervalIntegral.integral_add_adjacent_intervals (hBc.intervalIntegrable 0 x1)
      (hBc.intervalIntegrable x1 (x1 + w))]
  have p1 : ∫ x in (0:ℝ)..x1, B x = gap x1 / 2 := by
    rw [← integral_simple hx1.le]
    apply intervalIntegral.integral_congr
    intro x hx
    rw [uIcc_of_le hx1.le] at hx
    have : T ((x - x1) / w) = 0 :=
      Real.smoothTransition.zero_of_nonpos
        (div_nonpos_of_nonpos_of_nonneg (by linarith [hx.2]) hw.le)
    simp only [hB, this, abs_of_nonneg hx.1]; ring
  have p2 : ∫ x in x1..(x1 + w), B x
      = w * ∫ t in (0:ℝ)..1, (|x1 + w * t| / (1 + |x1 + w * t|)) * (1 - T t) := by
    have := intervalIntegral.mul_integral_comp_add_mul (a := 0) (b := 1) (f := B) w x1
    rw [mul_zero, add_zero, mul_one] at this
    rw [← this]
    congr 1
    apply intervalIntegral.integral_congr
    intro t _
    have : (x1 + w * t - x1) / w = t := by field_simp; ring
    simp only [hB, this]
  rw [p1, p2]
  simp only [integral_zero, extra]; ring

/-! ## Main theorem 1: no selection by the static conditions -/

/-- **No selection.**  For every matching point `x1 > 0` and every number `D` above the sharp-cut
value `gap x1` there is a C-infinity law that equals `x/(1+x)` up to `x1`, is healthy at every
field, is exactly Newtonian beyond some field, and has vacuum number exactly `D`.  If moreover
`D ≥ gap x1 + 16 (1+x1)/x1`, its fluctuations are never faster than the adopted law's own
low-field value. -/
theorem no_selection {x1 D : ℝ} (hx1 : 0 < x1) (hD : gap x1 < D) :
    ∃ mu : ℝ → ℝ, ContDiffOn ℝ ∞ mu (Ioi (-1)) ∧ (∀ x, 0 ≤ x → x ≤ x1 → mu x = muS x) ∧
      Healthy mu ∧ (∃ X, x1 < X ∧ ∀ x, X ≤ x → mu x = 1) ∧ IsDelta mu D ∧
      (gap x1 + 16 * (1 + x1) / x1 ≤ D → SpeedCapped mu) := by
  set r := D - gap x1 with hr
  have hr0 : 0 < r := by linarith
  set m := ∫ t in (0:ℝ)..1, (1 - T t) with hm
  have hm0 : 0 < m := T_mass_pos
  have hc : 0 < 2 * (x1 / (1 + x1) * m) := by positivity
  set M := r / (2 * (x1 / (1 + x1) * m)) with hM
  have hM0 : 0 < M := by positivity
  have hlow : r ≤ extra x1 M := by
    have h := extra_lower hx1 hM0.le
    have e : 2 * (M * (x1 / (1 + x1) * m)) = r := by rw [hM]; field_simp
    linarith
  have hz : extra x1 0 = 0 := by simp [extra]
  obtain ⟨w, hwI, hw⟩ := intermediate_value_Icc hM0.le (extra_continuous x1).continuousOn
    (show r ∈ Icc (extra x1 0) (extra x1 M) from ⟨by rw [hz]; exact hr0.le, hlow⟩)
  have hw0 : 0 < w := by
    rcases hwI.1.eq_or_lt with h | h
    · rw [← h, hz] at hw; linarith
    · exact h
  refine ⟨fam x1 w, fam_smooth x1 w, fun x h0 hx => fam_agree hw0 h0 hx, fam_healthy hw0,
    ⟨x1 + w, by linarith, fun x hx => fam_end hw0 hx⟩, ?_, ?_⟩
  · have := fam_isDelta hx1 hw0
    rwa [hw, hr, add_sub_cancel] at this
  · intro hcap
    apply fam_capped hx1
    have h2 := extra_upper (x1 := x1) hw0.le
    have e : 16 * (1 + x1) / x1 = 2 * (8 * (1 + x1) / x1) := by ring
    rw [e] at hcap
    linarith

/-! ## Main theorem 2: the converse, so the range is exact -/

/-- **Sharp lower bound.**  Any continuous law with no negative boost that equals `x/(1+x)` up to
`x1` has vacuum number strictly above `gap x1`. -/
theorem delta_lower_bound {mu : ℝ → ℝ} {x1 D : ℝ} (hx1 : 0 < x1)
    (hc : ContinuousOn mu (Ioi 0)) (hle : ∀ x, 0 < x → mu x ≤ 1)
    (hag : ∀ x, 0 ≤ x → x ≤ x1 → mu x = muS x) (hD : IsDelta mu D) : gap x1 < D := by
  obtain ⟨hI, hD⟩ := hD
  have hbc : ContinuousOn (boost mu) (Ioi 0) := by
    unfold boost; exact continuousOn_id.mul (continuousOn_const.sub hc)
  have hnn : ∀ x ∈ Ioi (0:ℝ), 0 ≤ boost mu x := fun x hx =>
    mul_nonneg (le_of_lt hx) (by linarith [hle x hx])
  have hx1v : 0 < boost mu x1 := by
    have h1 : (1 + x1) ≠ 0 := by positivity
    have : boost mu x1 = x1 / (1 + x1) := by
      simp only [boost, hag x1 hx1.le le_rfl, muS]; field_simp; ring
    rw [this]; positivity
  have hsub1 : Ioc 0 x1 ⊆ Ioi (0:ℝ) := Ioc_subset_Ioi_self
  have hsub2 : Ioi x1 ⊆ Ioi (0:ℝ) := Ioi_subset_Ioi hx1.le
  have hs : ∫ x in Ioi (0:ℝ), boost mu x
      = (∫ x in Ioc 0 x1, boost mu x) + ∫ x in Ioi x1, boost mu x := by
    rw [← Ioc_union_Ioi_eq_Ioi hx1.le]
    exact setIntegral_union (Ioc_disjoint_Ioi le_rfl) measurableSet_Ioi (hI.mono_set hsub1)
      (hI.mono_set hsub2)
  have h1 : ∫ x in Ioc 0 x1, boost mu x = gap x1 / 2 := by
    rw [← integral_simple hx1.le, intervalIntegral.integral_of_le hx1.le]
    apply setIntegral_congr_fun measurableSet_Ioc
    intro x hx
    have : (1 + x) ≠ 0 := by have := hx.1; positivity
    simp only [boost, hag x hx.1.le hx.2, muS]; field_simp; ring
  have h2 : 0 < ∫ x in Ioi x1, boost mu x := by
    have hsub3 : Ioc x1 (x1 + 1) ⊆ Ioi x1 := Ioc_subset_Ioi_self
    have hle' : ∫ x in Ioc x1 (x1 + 1), boost mu x ≤ ∫ x in Ioi x1, boost mu x :=
      setIntegral_mono_set (hI.mono_set hsub2)
        ((ae_restrict_iff' measurableSet_Ioi).mpr
          (Eventually.of_forall fun x hx => hnn x (hsub2 hx))) hsub3.eventuallyLE
    refine lt_of_lt_of_le ?_ hle'
    rw [← intervalIntegral.integral_of_le (by linarith)]
    apply intervalIntegral.integral_pos (by linarith)
    · exact hbc.mono fun x hx => lt_of_lt_of_le hx1 hx.1
    · intro x hx; exact hnn x (hx1.trans hx.1)
    · exact ⟨x1, ⟨le_rfl, by linarith⟩, hx1v⟩
  rw [hs, h1] at hD
  linarith

/-- **Exact range.**  The vacuum numbers reachable by healthy C-infinity laws that follow
`x/(1+x)` up to `x1` are exactly the open half-line above `gap x1`. -/
theorem attainable_iff {x1 D : ℝ} (hx1 : 0 < x1) :
    (∃ mu : ℝ → ℝ, ContDiffOn ℝ ∞ mu (Ioi (-1)) ∧ (∀ x, 0 ≤ x → x ≤ x1 → mu x = muS x) ∧
      Healthy mu ∧ IsDelta mu D) ↔ gap x1 < D := by
  constructor
  · rintro ⟨mu, hs, hag, hh, hD⟩
    exact delta_lower_bound hx1
      (hs.continuousOn.mono (Ioi_subset_Ioi (by norm_num))) (fun x hx => (hh x hx).2.1) hag hD
  · intro h
    obtain ⟨mu, h1, h2, h3, _, h5, _⟩ := no_selection hx1 h
    exact ⟨mu, h1, h2, h3, h5⟩

/-! ## The kappa window -/

lemma log29 : (10:ℝ) / 3 < Real.log 29 := by
  have h : (10:ℝ) < 3 * Real.log 29 := by
    have e : 3 * Real.log 29 = Real.log (29 ^ 3) := by rw [Real.log_pow]; norm_num
    rw [e, Real.lt_log_iff_exp_lt (by norm_num)]
    have h1 : Real.exp 10 = Real.exp 1 ^ 10 := by rw [← Real.exp_nat_mul]; norm_num
    rw [h1]
    calc Real.exp 1 ^ 10 < 2.7182818286 ^ 10 :=
          pow_lt_pow_left₀ Real.exp_one_lt_d9 (Real.exp_pos 1).le (by norm_num)
      _ < 29 ^ 3 := by norm_num
  linarith

lemma log19 : (5:ℝ) / 2 < Real.log 19 := by
  have h : (5:ℝ) < 2 * Real.log 19 := by
    have e : 2 * Real.log 19 = Real.log (19 ^ 2) := by rw [Real.log_pow]; norm_num
    rw [e, Real.lt_log_iff_exp_lt (by norm_num)]
    have h1 : Real.exp 5 = Real.exp 1 ^ 5 := by rw [← Real.exp_nat_mul]; norm_num
    rw [h1]
    calc Real.exp 1 ^ 5 < 2.7182818286 ^ 5 :=
          pow_lt_pow_left₀ Real.exp_one_lt_d9 (Real.exp_pos 1).le (by norm_num)
      _ < 19 ^ 2 := by norm_num
  linarith

lemma eight_pi_div {k K : ℝ} (hk : 0 < k) (hkK : k ≤ K) :
    8 * Real.pi / K ^ 2 ≤ 8 * Real.pi / k ^ 2 := by
  apply div_le_div_of_nonneg_left (by positivity) (by positivity)
  exact pow_le_pow_left₀ hk.le hkK 2

/-- **Every kappa in (0, 0.713] is reached** (this contains the measured window [0.47, 0.71]) by a
C-infinity healthy law equal to `x/(1+x)` up to 28 a0.  `8 pi/kappa^2` is the vacuum number that
P1 and P2 assign to kappa. -/
theorem kappa_window_no_selection {k : ℝ} (hk : 0 < k) (hk' : k ≤ 0.713) :
    ∃ mu : ℝ → ℝ, ContDiffOn ℝ ∞ mu (Ioi (-1)) ∧ (∀ x, 0 ≤ x → x ≤ 28 → mu x = muS x) ∧
      Healthy mu ∧ (∃ X, 28 < X ∧ ∀ x, X ≤ x → mu x = 1) ∧ IsDelta mu (8 * Real.pi / k ^ 2) := by
  have h1 : gap 28 < 8 * Real.pi / k ^ 2 := by
    refine lt_of_lt_of_le ?_ (eight_pi_div hk hk')
    have := log29
    have hp := Real.pi_gt_d4
    rw [lt_div_iff₀ (by norm_num)]
    have e : gap 28 = 2 * (28 - Real.log 29) := by simp only [gap]; norm_num
    rw [e]; nlinarith
  obtain ⟨mu, a, b, c, d, e, _⟩ := no_selection (by norm_num) h1
  exact ⟨mu, a, b, c, d, e⟩

/-- The same with the speed cap of condition B, for laws that follow `x/(1+x)` up to 18 a0. -/
theorem kappa_window_no_selection_capped {k : ℝ} (hk : 0 < k) (hk' : k ≤ 0.711) :
    ∃ mu : ℝ → ℝ, ContDiffOn ℝ ∞ mu (Ioi (-1)) ∧ (∀ x, 0 ≤ x → x ≤ 18 → mu x = muS x) ∧
      Healthy mu ∧ SpeedCapped mu ∧ IsDelta mu (8 * Real.pi / k ^ 2) := by
  have h1 : gap 18 + 16 * (1 + 18) / 18 ≤ 8 * Real.pi / k ^ 2 := by
    refine le_trans ?_ (eight_pi_div hk hk')
    have := log19
    have hp := Real.pi_gt_d4
    rw [le_div_iff₀ (by norm_num)]
    have e : gap 18 = 2 * (18 - Real.log 19) := by simp only [gap]; norm_num
    rw [e]; nlinarith
  obtain ⟨mu, a, b, c, _, e, f⟩ := no_selection (x1 := 18) (by norm_num)
    (lt_of_lt_of_le (by norm_num) h1)
  exact ⟨mu, a, b, c, f h1, e⟩

/-- **A bound that data can use.**  Under P1 and P2, if the law holds unchanged up to 54.3 a0 and
the boost is never negative, then kappa < 1/2. -/
theorem kappa_half_needs_end_before {mu : ℝ → ℝ} {k : ℝ}
    (hc : ContinuousOn mu (Ioi 0)) (hle : ∀ x, 0 < x → mu x ≤ 1)
    (hag : ∀ x, 0 ≤ x → x ≤ 54.3 → mu x = muS x)
    (hD : IsDelta mu (8 * Real.pi / k ^ 2)) : k < 1 / 2 := by
  have h := delta_lower_bound (by norm_num) hc hle hag hD
  by_contra hcon
  push Not at hcon
  have h2 := eight_pi_div (by norm_num : (0:ℝ) < 1 / 2) hcon
  have hp := Real.pi_lt_d4
  have hlog : Real.log 55.3 ≤ 4.02 := by
    rw [Real.log_le_iff_le_exp (by norm_num)]
    have e1 : Real.exp 4.02 = Real.exp 1 ^ 4 * Real.exp 0.02 := by
      rw [← Real.exp_nat_mul, ← Real.exp_add]; norm_num
    have e2 : (2.7182818283:ℝ) ^ 4 ≤ Real.exp 1 ^ 4 :=
      pow_le_pow_left₀ (by norm_num) Real.exp_one_gt_d9.le 4
    have e3 : (1.02:ℝ) ≤ Real.exp 0.02 := by
      have := Real.add_one_le_exp (0.02:ℝ); linarith
    rw [e1]
    calc (55.3:ℝ) ≤ 2.7182818283 ^ 4 * 1.02 := by norm_num
      _ ≤ _ := mul_le_mul e2 e3 (by norm_num) (by positivity)
  have e : gap 54.3 = 2 * (54.3 - Real.log 55.3) := by simp only [gap]; norm_num
  rw [e] at h
  have e4 : 8 * Real.pi / (1 / 2) ^ 2 = 32 * Real.pi := by ring
  rw [e4] at h2
  linarith

/-! ## Condition B: the two fluctuation coefficients -/

/-- Longitudinal over transverse coefficient of the static quadratic form: with flux `x mu`, the
transverse coefficient is `mu` and the longitudinal one is `d(x mu)/dx`. -/
theorem speed_ratio {mu : ℝ → ℝ} {x m' : ℝ} (hm : HasDerivAt mu m' x) (h : mu x ≠ 0) :
    deriv (fun s => s * mu s) x / mu x = 1 + x * m' / mu x := by
  have h2 : deriv (fun s => s * mu s) x = 1 * mu x + x * m' := ((hasDerivAt_id x).mul hm).deriv
  rw [h2]; field_simp

/-- The adopted law: the ratio is `(2+x)/(1+x)`, above 1 at every field and below 2. -/
theorem speed_ratio_adopted {x : ℝ} (hx : 0 < x) :
    deriv (fun s => s * muS s) x / muS x = (2 + x) / (1 + x) ∧
      1 < (2 + x) / (1 + x) ∧ (2 + x) / (1 + x) < 2 := by
  have h1 : (1 + x) ≠ 0 := by positivity
  have hd : HasDerivAt muS (1 / (1 + x) ^ 2) x := by
    have := (hasDerivAt_id x).div ((hasDerivAt_id x).const_add 1) h1
    exact this.congr_deriv (by simp only [id]; ring)
  have hne : muS x ≠ 0 := by unfold muS; positivity
  refine ⟨?_, ?_, ?_⟩
  · rw [speed_ratio hd hne]; unfold muS; field_simp; ring
  · rw [lt_div_iff₀ (by positivity)]; linarith
  · rw [div_lt_iff₀ (by positivity)]; linarith

/-! ## The adopted action's own form forbids an end of the law -/

lemma not_integrable_of_floor {f : ℝ → ℝ} {x0 c : ℝ} (hx0 : 0 ≤ x0) (hc : 0 < c)
    (hf : ∀ x, x0 ≤ x → c ≤ f x) : ¬ IntegrableOn f (Ioi 0) := by
  intro hI
  have h1 : IntegrableOn f (Ioi x0) := hI.mono_set (Ioi_subset_Ioi hx0)
  have h2 : IntegrableOn (fun _ : ℝ => c) (Ioi x0) := by
    apply Integrable.mono' h1 aestronglyMeasurable_const
    refine (ae_restrict_iff' measurableSet_Ioi).mpr (Eventually.of_forall fun x hx => ?_)
    rw [Real.norm_of_nonneg hc.le]; exact hf x (le_of_lt hx)
  rw [integrableOn_const_iff] at h2
  rcases h2 with h | h
  · exact hc.ne' (by simpa using h)
  · simp at h

/-- **The (P, W) action has no finite vacuum number.**  Premise (the adopted action (A), static,
screening off): the independent field P enters as `P.A - W(K|P|)`, so its equation is
`w (p x) = x`, with `w` the slope of W in units of a0 and `p x = x (1 - mu x) = K|P|/a0`.
`w` is any function, not only the adopted one, that vanishes at P = 0 and is continuous there.
The solution branch `p` is arbitrary and may jump.  Then no finite vacuum number exists. -/
theorem PW_action_no_finite_delta {w mu : ℝ → ℝ} (hw0 : w 0 = 0)
    (hwc : ContinuousWithinAt w (Ici 0) 0)
    (hle : ∀ x, 0 < x → mu x ≤ 1)
    (heq : ∀ x, 0 < x → w (boost mu x) = x) : ¬ ∃ D, IsDelta mu D := by
  rintro ⟨D, hI, _⟩
  have hnear : ∀ᶠ p in 𝓝[Ici 0] (0:ℝ), w p < 1 := by
    apply hwc.eventually_lt_const; rw [hw0]; norm_num
  obtain ⟨δ, hδ, hball⟩ := Metric.mem_nhdsWithin_iff.mp hnear
  refine not_integrable_of_floor (x0 := 1) (c := δ) (by norm_num) hδ ?_ hI
  intro x hx
  by_contra hcon
  push Not at hcon
  have hx0 : 0 < x := by linarith
  have hb : 0 ≤ boost mu x := mul_nonneg hx0.le (by linarith [hle x hx0])
  have hmem : boost mu x ∈ Metric.ball (0:ℝ) δ ∩ Ici 0 :=
    ⟨by rw [Metric.mem_ball, Real.dist_eq, sub_zero, abs_of_nonneg hb]; exact hcon, hb⟩
  have : w (boost mu x) < 1 := hball hmem
  rw [heq x hx0] at this
  linarith

/-- The premise of `PW_action_no_finite_delta` is not empty: the adopted law meets it with the
adopted slope `w p = p/(1-p)`. -/
theorem adopted_law_solves_PW {x : ℝ} (hx : 0 < x) :
    (fun p : ℝ => p / (1 - p)) (boost muS x) = x := by
  have h1 : (1 + x) ≠ 0 := by positivity
  have e : boost muS x = x / (1 + x) := by simp only [boost, muS]; field_simp; ring
  have e2 : 1 - x / (1 + x) = 1 / (1 + x) := by field_simp; ring
  simp only [e, e2]; field_simp

/-- The adopted law itself has no finite vacuum number. -/
theorem adopted_law_no_finite_delta : ¬ ∃ D, IsDelta muS D := by
  apply PW_action_no_finite_delta (w := fun p : ℝ => p / (1 - p)) (by simp)
  · apply ContinuousAt.continuousWithinAt
    apply ContinuousAt.div continuousAt_id (by fun_prop) (by norm_num)
  · intro x hx; unfold muS; rw [div_le_one (by positivity)]; linarith
  · intro x hx; exact adopted_law_solves_PW hx

/-- **Any number of auxiliary fields, any W.**  Premise: the law's Lagrangian is a maximum over
auxiliary fields that couple linearly to the acceleration (QX17 K0 for the adopted action).
P1 needs that Lagrangian to stay bounded above.  Then there is no boost at any field. -/
theorem auxiliary_max_no_boost {ι : Type*} {p W : ι → ℝ} {L mu : ℝ → ℝ} {B : ℝ}
    (hL : ∀ x, 0 ≤ x → IsLUB (range fun i => p i * x - W i) (L x))
    (hB : ∀ x, 0 ≤ x → L x ≤ B)
    (hd : ∀ x, 0 < x → HasDerivAt L (2 * boost mu x) x) :
    ∀ x, 0 < x → 1 ≤ mu x := by
  have hconv : ConvexOn ℝ (Ici 0) L := by
    refine ⟨convex_Ici 0, ?_⟩
    intro x hx y hy a b ha hb hab
    have hx' : (0:ℝ) ≤ x := hx
    have hy' : (0:ℝ) ≤ y := hy
    simp only [smul_eq_mul]
    apply (hL (a * x + b * y) (by positivity)).2
    rintro _ ⟨i, rfl⟩
    have h1 : p i * x - W i ≤ L x := (hL x hx').1 ⟨i, rfl⟩
    have h2 : p i * y - W i ≤ L y := (hL y hy').1 ⟨i, rfl⟩
    have e : p i * (a * x + b * y) - W i = a * (p i * x - W i) + b * (p i * y - W i) := by
      have : W i = (a + b) * W i := by rw [hab, one_mul]
      linear_combination -this
    simp only [e]
    exact add_le_add (mul_le_mul_of_nonneg_left h1 ha) (mul_le_mul_of_nonneg_left h2 hb)
  intro x hx
  by_contra hcon
  push Not at hcon
  have hs : 0 < 2 * boost mu x := by unfold boost; have : 0 < 1 - mu x := by linarith
                                     positivity
  set s := 2 * boost mu x with hsdef
  -- tangent line at x lies below L and grows without bound
  set z := x + (|B - L x| + 1) / s with hz
  have hzx : x < z := by rw [hz]; have : 0 < (|B - L x| + 1) / s := by positivity
                         linarith
  have hslope : s ≤ slope L x z :=
    hconv.le_slope_of_hasDerivAt (mem_Ici.mpr hx.le) (mem_Ici.mpr (hx.trans hzx).le) hzx (hd x hx)
  rw [slope_def_field, le_div_iff₀ (by linarith)] at hslope
  have e : s * (z - x) = |B - L x| + 1 := by rw [hz]; field_simp; ring
  rw [e] at hslope
  have := hB z (hx.trans hzx).le
  have := le_abs_self (B - L x)
  linarith

/-- **Lapse elimination.**  Quadratic clock action at high wavenumber (premise, RESULT.md section
A2): potential part `4 f z + a f^2 + 2 z^2` with `f` the lapse, `z` the curvature mode and `a` the
acceleration stiffness.  At the stationary lapse it is `-2 z^2 (2-a)/a`, so with a positive kinetic
term the squared speed has the sign of `(2-a)/a`, which is positive exactly for `0 < a < 2`. -/
theorem lapse_elimination {a z : ℝ} (ha : a ≠ 0) :
    (4 * z + 2 * a * (-2 * z / a) = 0) ∧
    4 * (-2 * z / a) * z + a * (-2 * z / a) ^ 2 + 2 * z ^ 2 = -2 * z ^ 2 * ((2 - a) / a) ∧
    (0 < (2 - a) / a ↔ 0 < a ∧ a < 2) := by
  refine ⟨by field_simp; ring, by field_simp; ring, ?_⟩
  constructor
  · intro h
    rcases div_pos_iff.mp h with ⟨h1, h2⟩ | ⟨h1, h2⟩
    · exact ⟨h2, by linarith⟩
    · linarith
  · rintro ⟨h1, h2⟩; exact div_pos (by linarith) h1

/-- The stiffness along the field is `a = 2 d/dx[x (1-mu)]`; `a < 2` is ellipticity and `a > 0` is
the extra clock condition. -/
theorem stiffness_split {mu : ℝ → ℝ} {x : ℝ} (h : DifferentiableAt ℝ mu x) :
    2 * deriv (boost mu) x < 2 ↔ 0 < deriv (fun s => s * mu s) x := by
  have h1 : HasDerivAt (fun s => s * mu s) (1 * mu x + x * deriv mu x) x :=
    (hasDerivAt_id x).mul h.hasDerivAt
  have h2 : HasDerivAt (boost mu) (1 * (1 - mu x) + x * (-deriv mu x)) x :=
    (hasDerivAt_id x).mul (h.hasDerivAt.const_sub 1)
  rw [h1.deriv, h2.deriv]
  constructor <;> intro h <;> linarith

/-- **Clock-field health forbids an end.**  Premise: around a static field the clock mode is
healthy only if its longitudinal stiffness `d/dx [x (1 - mu)]` is not negative (derived in
RESULT.md, from the lapse constraint).  With a boost somewhere, no finite vacuum number exists. -/
theorem clock_health_no_finite_delta {mu : ℝ → ℝ}
    (hdiff : DifferentiableOn ℝ (boost mu) (Ioi 0))
    (hstiff : ∀ x, 0 < x → 0 ≤ deriv (boost mu) x)
    (hb : ∃ x0, 0 < x0 ∧ mu x0 < 1) : ¬ ∃ D, IsDelta mu D := by
  rintro ⟨D, hI, _⟩
  obtain ⟨x0, hx0, hm⟩ := hb
  have hmono : MonotoneOn (boost mu) (Ioi 0) := by
    apply monotoneOn_of_deriv_nonneg (convex_Ioi 0) hdiff.continuousOn
    · rwa [interior_Ioi]
    · rw [interior_Ioi]; exact hstiff
  refine not_integrable_of_floor (x0 := x0) (c := boost mu x0) hx0.le ?_ ?_ hI
  · unfold boost; have : 0 < 1 - mu x0 := by linarith
    positivity
  · intro x hx; exact hmono hx0 (hx0.trans_le hx) hx

/-! ## Condition C: phase balance.  Energies in units a0^2 / (8 pi G) -/

/-- Static energy density of the Newtonian phase. -/
def EN (x : ℝ) : ℝ := x ^ 2

/-- Static energy density of the law phase, carrying the vacuum energy `V` (premise: the dark
energy sits in the law phase; P1 and P2 give `V = 8 pi / kappa^2`). -/
def EL (V x : ℝ) : ℝ := x ^ 2 - gap x + V

/-- Flux (field derivative of the energy, halved) of the law phase. -/
def flux (u : ℝ) : ℝ := u ^ 2 / (1 + u)

/-- SWT1's wall function. -/
def Wall (u : ℝ) : ℝ := u - Real.log (1 + u) - u ^ 2 / (2 * (1 + u) ^ 2)

/-- Same field on both sides (field along the wall).  The law phase has the lower energy exactly
ABOVE the balance point. -/
theorem law_on_above_fixed_field {V X x : ℝ} (hX : 0 ≤ X) (hbal : gap X = V) (hx : 0 ≤ x) :
    EL V x < EN x ↔ X < x := by
  unfold EL EN
  rw [← hbal]
  constructor
  · intro h
    exact (gap_strictMono.lt_iff_lt (mem_Ici.mpr hX) (mem_Ici.mpr hx)).mp (by linarith)
  · intro h
    have := gap_strictMono (mem_Ici.mpr hX) (mem_Ici.mpr hx) h
    linarith

lemma EL_hasDeriv {V x : ℝ} (hx : 0 ≤ x) : HasDerivAt (EL V) (2 * flux x) x := by
  have h1 : (1 + x) ≠ 0 := by positivity
  have hsq : HasDerivAt (fun s : ℝ => s ^ 2) (2 * x) x := by
    have := hasDerivAt_pow 2 x
    simpa using this
  have := (hsq.sub (gap_hasDeriv hx)).add_const V
  exact this.congr_deriv (by unfold flux; field_simp; ring)

/-- At flux `flux u` the law phase settles at field `u`: it minimises `E - 2 y x`. -/
theorem law_branch_minimises {V u x : ℝ} (hu : 0 ≤ u) (hx : 0 ≤ x) :
    EL V u - 2 * flux u * u ≤ EL V x - 2 * flux u * x := by
  set h : ℝ → ℝ := fun s => EL V s - 2 * flux u * s with hh
  have hder : ∀ s, 0 ≤ s → HasDerivAt h (2 * flux s - 2 * flux u) s := by
    intro s hs
    have h : HasDerivAt h (2 * flux s - 2 * flux u * 1) s :=
      (EL_hasDeriv (V := V) hs).sub ((hasDerivAt_id s).const_mul (2 * flux u))
    rwa [mul_one] at h
  have fmono : ∀ a b : ℝ, 0 ≤ a → a ≤ b → flux a ≤ flux b := by
    intro a b ha hab
    have hb : 0 ≤ b := ha.trans hab
    unfold flux
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    nlinarith [mul_nonneg ha hb, mul_nonneg (mul_nonneg ha hb) (sub_nonneg.mpr hab),
      mul_nonneg (add_nonneg ha hb) (sub_nonneg.mpr hab)]
  rcases le_total u x with hux | hxu
  · have : MonotoneOn h (Icc u x) := by
      apply monotoneOn_of_deriv_nonneg (convex_Icc u x)
      · exact fun s hs => (hder s (hu.trans hs.1)).continuousAt.continuousWithinAt
      · intro s hs; rw [interior_Icc] at hs
        exact (hder s (hu.trans hs.1.le)).differentiableAt.differentiableWithinAt
      · intro s hs; rw [interior_Icc] at hs
        rw [(hder s (hu.trans hs.1.le)).deriv]
        have := fmono u s hu hs.1.le; linarith
    exact this (left_mem_Icc.mpr hux) (right_mem_Icc.mpr hux) hux
  · have : AntitoneOn h (Icc x u) := by
      apply antitoneOn_of_deriv_nonpos (convex_Icc x u)
      · exact fun s hs => (hder s (hx.trans hs.1)).continuousAt.continuousWithinAt
      · intro s hs; rw [interior_Icc] at hs
        exact (hder s (hx.trans hs.1.le)).differentiableAt.differentiableWithinAt
      · intro s hs; rw [interior_Icc] at hs
        rw [(hder s (hx.trans hs.1.le)).deriv]
        have := fmono s u (hx.trans hs.1.le) hs.2.le; linarith
    exact this (left_mem_Icc.mpr hxu) (right_mem_Icc.mpr hxu) hxu

/-- **Flux-continuous balance.**  At flux y the Newtonian phase sits at `x = y`.  The difference of
the two Legendre energies is `V - 2 Wall u`. -/
theorem flux_balance_identity {V u : ℝ} (hu : 0 ≤ u) :
    (EL V u - 2 * flux u * u) - (EN (flux u) - 2 * flux u * flux u) = V - 2 * Wall u := by
  have h1 : (1 + u) ≠ 0 := by positivity
  simp only [EL, EN, Wall, gap, flux]
  field_simp
  ring

lemma Wall_hasDeriv {u : ℝ} (hu : 0 ≤ u) :
    HasDerivAt Wall (u ^ 2 * (2 + u) / (1 + u) ^ 3) u := by
  have h1 : (1 + u) ≠ 0 := by positivity
  have hq : HasDerivAt (fun s : ℝ => 2 * (1 + s) ^ 2) (2 * (2 * (1 + u))) u := by
    have := (((hasDerivAt_id u).const_add 1).pow 2).const_mul 2
    simpa using this
  have hsq : HasDerivAt (fun s : ℝ => s ^ 2) (2 * u) u := by simpa using hasDerivAt_pow 2 u
  have h := ((hasDerivAt_id u).sub (((hasDerivAt_id u).const_add 1).log h1)).sub
    (hsq.div hq (by positivity))
  exact h.congr_deriv (by simp only [id]; field_simp; ring)

lemma Wall_strictMono : StrictMonoOn Wall (Ici 0) := by
  apply strictMonoOn_of_deriv_pos (convex_Ici 0)
  · exact fun x hx => (Wall_hasDeriv hx).continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ici] at hx
    have hx' : (0:ℝ) < x := hx
    rw [(Wall_hasDeriv hx'.le).deriv]; positivity

/-- **Direction of the wall.**  With flux continuity and Legendre balance at `us`, the law phase
has the lower energy exactly ABOVE the wall.  The law is off below it: the wrong direction. -/
theorem law_on_above_fixed_flux {V us u : ℝ} (hs : 0 ≤ us) (hbal : 2 * Wall us = V)
    (hu : 0 ≤ u) :
    EL V u - 2 * flux u * u < EN (flux u) - 2 * flux u * flux u ↔ us < u := by
  have h := flux_balance_identity (V := V) hu
  constructor
  · intro hlt
    exact (Wall_strictMono.lt_iff_lt (mem_Ici.mpr hs) (mem_Ici.mpr hu)).mp (by linarith)
  · intro hlt
    have := Wall_strictMono (mem_Ici.mpr hs) (mem_Ici.mpr hu) hlt
    linarith

/-- At kappa = 1/2 (`V = 32 pi`) the Newtonian phase wins for every law field up to 54 a0, that is
for every Newtonian field up to 2916/55 = 53.02 a0. -/
theorem law_off_below_53 {u : ℝ} (hu : 0 ≤ u) (hu' : u ≤ 54) :
    EN (flux u) - 2 * flux u * flux u < EL (32 * Real.pi) u - 2 * flux u * u := by
  have h := flux_balance_identity (V := 32 * Real.pi) hu
  have hm : Wall u ≤ Wall 54 :=
    Wall_strictMono.monotoneOn (mem_Ici.mpr hu) (mem_Ici.mpr (by norm_num)) hu'
  have hlog : (10:ℝ) / 3 < Real.log 55 :=
    log29.trans (Real.log_lt_log (by norm_num) (by norm_num))
  have hp := Real.pi_gt_d4
  have h54 : Wall 54 = 54 - Real.log 55 - 54 ^ 2 / (2 * 55 ^ 2) := by simp only [Wall]; norm_num
  have : Wall 54 < 16 * Real.pi := by rw [h54]; norm_num; linarith
  linarith

/-- Balance alone is a curve, not a value: every vacuum number has its own balance point. -/
theorem balance_is_a_curve {V : ℝ} (hV : 0 < V) : ∃ u, 0 < u ∧ 2 * Wall u = V := by
  have h0 : Wall 0 = 0 := by simp [Wall]
  set b := V + 4 with hb
  have hb0 : 0 < b := by linarith
  have hbig : V / 2 ≤ Wall b := by
    have hlog : Real.log (1 + b) ≤ b / 2 + 1 := by
      have h1 := Real.log_le_sub_one_of_pos (show 0 < (1 + b) / 2 by positivity)
      have h2 : Real.log ((1 + b) / 2) = Real.log (1 + b) - Real.log 2 :=
        Real.log_div (by positivity) (by norm_num)
      have h3 : Real.log 2 < 1 := by linarith [Real.log_two_lt_d9]
      linarith
    have hq : b ^ 2 / (2 * (1 + b) ^ 2) ≤ 1 := by
      rw [div_le_one (by positivity)]; nlinarith
    unfold Wall; linarith
  obtain ⟨u, hu, he⟩ := intermediate_value_Icc hb0.le
    (fun x hx => (Wall_hasDeriv hx.1).continuousAt.continuousWithinAt)
    (show V / 2 ∈ Icc (Wall 0) (Wall b) from ⟨by rw [h0]; linarith, hbig⟩)
  refine ⟨u, ?_, by linarith⟩
  rcases hu.1.eq_or_lt with h | h
  · rw [← h, h0] at he; linarith
  · exact h

/-- **Two conditions together.**  The flux balance and P1 (equivalently the fixed-field balance)
cannot both hold at one field unless that field, and the vacuum energy, are zero. -/
theorem balance_and_P1_incompatible {V u : ℝ} (hu : 0 ≤ u) (h1 : 2 * Wall u = V)
    (h2 : gap u = V) : u = 0 ∧ V = 0 := by
  have h3 : u ^ 2 / (2 * (1 + u) ^ 2) = 0 := by unfold Wall at h1; unfold gap at h2; linarith
  have h4 : u = 0 := by
    rcases div_eq_zero_iff.mp h3 with h | h
    · exact pow_eq_zero_iff (by norm_num) |>.mp h
    · exfalso; have : 0 < 2 * (1 + u) ^ 2 := by positivity
      linarith
  exact ⟨h4, by rw [← h2, h4, gap_zero]⟩

/-! ## Conditions D and E -/

/-- **The vacuum energy is never used up.**  In units a0^2/(8 pi G) the local energy density of the
law's sector, without its divergence (phantom-mass) part, is `V - gap x + 2 x boost`.  For the
adopted law it is at least `V` at every field, so no energy condition ends the law. -/
theorem energy_density_never_used_up {V x : ℝ} (hx : 0 ≤ x) :
    V ≤ V - gap x + 2 * x * boost muS x := by
  have h1 : 0 < 1 + x := by positivity
  have e : 2 * x * boost muS x - gap x = 2 * (Real.log (1 + x) - x / (1 + x)) := by
    simp only [boost, muS, gap]; field_simp; ring
  have h2 : x / (1 + x) ≤ Real.log (1 + x) := by
    have h := Real.one_sub_inv_le_log_of_pos h1
    have e2 : 1 - (1 + x)⁻¹ = x / (1 + x) := by field_simp; ring
    linarith
  linarith

/-- **The vacuum's own acceleration cannot be the end.**  With `V = gap X` (P1, sharp end), the
acceleration c^2 sqrt(Lambda) is `sqrt V` in units of a0.  An end at `q sqrt V` with `0 < q ≤ 1`
(this includes c^2 sqrt(Lambda), c H and c sqrt(G rho)) has no solution. -/
theorem vacuum_scale_not_the_end {q X : ℝ} (hq : 0 < q) (hq1 : q ≤ 1) (hX : 0 < X) :
    X ≠ q * Real.sqrt (gap X) := by
  intro h
  have hg0 : 0 ≤ gap X := by
    have := gap_strictMono (mem_Ici.mpr le_rfl) (mem_Ici.mpr hX.le) hX
    rw [gap_zero] at this; exact this.le
  have hlog := Real.le_log_one_add_of_nonneg hX.le
  have hlt : gap X < X ^ 2 := by
    have : X - 2 * X / (X + 2) < X ^ 2 / 2 := by
      have e : X - 2 * X / (X + 2) = X ^ 2 / (X + 2) := by field_simp; ring
      rw [e]
      apply div_lt_div_of_pos_left (by positivity) (by norm_num) (by linarith)
    unfold gap; linarith
  have h2 : X ^ 2 = q ^ 2 * gap X := by
    calc X ^ 2 = (q * Real.sqrt (gap X)) ^ 2 := by rw [← h]
      _ = q ^ 2 * gap X := by rw [mul_pow, Real.sq_sqrt hg0]
  have h3 : q ^ 2 ≤ 1 := by nlinarith
  nlinarith

end SHO2

#print axioms SHO2.gap_hasDeriv
#print axioms SHO2.gap_strictMono
#print axioms SHO2.gap_zero
#print axioms SHO2.integral_simple
#print axioms SHO2.glue_hasDeriv
#print axioms SHO2.glue_deriv_le
#print axioms SHO2.glue_denom_ge
#print axioms SHO2.T_differentiable
#print axioms SHO2.T_deriv_nonneg
#print axioms SHO2.T_deriv_left
#print axioms SHO2.T_deriv_right
#print axioms SHO2.T_deriv_le
#print axioms SHO2.fam_agree
#print axioms SHO2.fam_end
#print axioms SHO2.fam_smooth
#print axioms SHO2.fam_hasDeriv
#print axioms SHO2.fam_healthy
#print axioms SHO2.fam_capped
#print axioms SHO2.extra_continuous
#print axioms SHO2.T_mass_pos
#print axioms SHO2.extra_integrable
#print axioms SHO2.extra_lower
#print axioms SHO2.extra_upper
#print axioms SHO2.fam_isDelta
#print axioms SHO2.no_selection
#print axioms SHO2.delta_lower_bound
#print axioms SHO2.attainable_iff
#print axioms SHO2.log29
#print axioms SHO2.log19
#print axioms SHO2.eight_pi_div
#print axioms SHO2.kappa_window_no_selection
#print axioms SHO2.kappa_window_no_selection_capped
#print axioms SHO2.kappa_half_needs_end_before
#print axioms SHO2.speed_ratio
#print axioms SHO2.speed_ratio_adopted
#print axioms SHO2.not_integrable_of_floor
#print axioms SHO2.PW_action_no_finite_delta
#print axioms SHO2.adopted_law_solves_PW
#print axioms SHO2.adopted_law_no_finite_delta
#print axioms SHO2.auxiliary_max_no_boost
#print axioms SHO2.lapse_elimination
#print axioms SHO2.stiffness_split
#print axioms SHO2.clock_health_no_finite_delta
#print axioms SHO2.law_on_above_fixed_field
#print axioms SHO2.EL_hasDeriv
#print axioms SHO2.law_branch_minimises
#print axioms SHO2.flux_balance_identity
#print axioms SHO2.Wall_hasDeriv
#print axioms SHO2.Wall_strictMono
#print axioms SHO2.law_on_above_fixed_flux
#print axioms SHO2.law_off_below_53
#print axioms SHO2.balance_is_a_curve
#print axioms SHO2.balance_and_P1_incompatible
#print axioms SHO2.energy_density_never_used_up
#print axioms SHO2.vacuum_scale_not_the_end
