import LCC24_Cone

/-!
# LCC24, beyond the brief: part A in every static round space-time

ds^2 = -alpha(r)^2 dt^2 + beta(r)^2 dr^2 + r^2 (round part), alpha and beta any positive continuous functions of r > 0: around a body, in a
halo at rest, or around a singular centre. A slice is t = f(r), with alpha abs(f') < beta. The part along r of its unit normal is
n = f' / (beta^2 sqrt(1/alpha^2 - f'^2/beta^2)), and the trace of its bending is K = (alpha beta r^2)^-1 d/dr (alpha beta r^2 n): an even
slice has alpha beta r^2 n = C, the pull of the centre.

With the rule there is exactly one even slice for each far time, t = T. Without it, if light from the centre comes out in a finite time:
one for every number C if the centre is singular at all times, and exactly two if only one event of it is.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology
open scoped ContDiff

namespace LCC24

noncomputable section

/-- a static round space-time -/
structure Static (α β : ℝ → ℝ) : Prop where
  clock : ∀ r, 0 < r → 0 < α r
  length : ∀ r, 0 < r → 0 < β r
  clock_cont : ContinuousOn α (Ioi 0)
  length_cont : ContinuousOn β (Ioi 0)

/-- the part along r of the unit normal of the slice t = f(r) -/
def normalS (α β f : ℝ → ℝ) (r : ℝ) : ℝ := deriv f r / (β r ^ 2 * √(1 / α r ^ 2 - deriv f r ^ 2 / β r ^ 2))

/-- the pull: alpha beta r^2 times that part -/
def pullS (α β f : ℝ → ℝ) (r : ℝ) : ℝ := α r * β r * r ^ 2 * normalS α β f r

/-- a round even slice outside the centre -/
structure StaticEven (α β f : ℝ → ℝ) : Prop where
  diff : ∀ r, 0 < r → DifferentiableAt ℝ f r
  space : ∀ r, 0 < r → α r * |deriv f r| < β r
  even : ∀ r, 0 < r → HasDerivAt (pullS α β f) 0 r

/-- one that reaches the centre at a finite time -/
structure StaticSlice (α β f : ℝ → ℝ) : Prop extends StaticEven α β f where
  symm : ∀ r, f (-r) = f r
  cont : ContinuousAt f 0

/-- the slope of the even slice with pull C -/
def slopeS (α β : ℝ → ℝ) (C r : ℝ) : ℝ := β r / α r * slope (C / α r) r

/-- in closed form: C beta / (alpha sqrt(alpha^2 r^4 + C^2)) -/
theorem slopeS_eq {α β : ℝ → ℝ} (C : ℝ) {r : ℝ} (hr : 0 < r) (ha : 0 < α r) :
    slopeS α β C r = C * β r / (α r * √(α r ^ 2 * r ^ 4 + C ^ 2)) := by
  have e : α r ^ 2 * r ^ 4 + C ^ 2 = α r ^ 2 * (r ^ 4 + (C / α r) ^ 2) := by field_simp
  have hq : 0 < √(r ^ 4 + (C / α r) ^ 2) := Real.sqrt_pos.mpr (by positivity)
  rw [e, Real.sqrt_mul (by positivity), Real.sqrt_sq ha.le, slopeS, slope]
  field_simp

/-- at each place: the pull is C exactly when the slope is that of the closed form -/
theorem pull_at_place {α β f : ℝ → ℝ} {r : ℝ} (hr : 0 < r) (ha : 0 < α r) (hb : 0 < β r) (hs : α r * |deriv f r| < β r) {C : ℝ} :
    pullS α β f r = C ↔ deriv f r = slopeS α β C r := by
  set v := deriv f r with hv
  have hu : |α r * v / β r| < 1 := by
    rw [abs_div, abs_mul, abs_of_pos ha, abs_of_pos hb, div_lt_one hb]; exact hs
  have h1 : 0 < 1 - (α r * v / β r) ^ 2 := by
    have := abs_lt.mp hu
    nlinarith [this.1, this.2]
  have hw := Real.sqrt_pos.mpr h1
  have e1 : √(1 / α r ^ 2 - v ^ 2 / β r ^ 2) = √(1 - (α r * v / β r) ^ 2) / α r := by
    rw [show 1 / α r ^ 2 - v ^ 2 / β r ^ 2 = (1 - (α r * v / β r) ^ 2) / α r ^ 2 by field_simp, Real.sqrt_div h1.le,
      Real.sqrt_sq ha.le]
  have e2 : pullS α β f r = α r * (r ^ 2 * ((α r * v / β r) / √(1 - (α r * v / β r) ^ 2))) := by
    rw [pullS, normalS, ← hv, e1]; field_simp
  have h2 := pull_eq_iff (C := C / α r) hr hu
  rw [e2, slopeS]
  constructor
  · intro h3
    have h4 := h2.mp (by rw [← h3]; field_simp)
    rw [← h4]; field_simp
  · intro h3
    have h4 := h2.mpr (by rw [h3]; field_simp)
    rw [h4]; field_simp

section

variable {α β : ℝ → ℝ} (h : Static α β)
include h

theorem pullS_eq_iff {f : ℝ → ℝ} {r : ℝ} (hr : 0 < r) (hs : α r * |deriv f r| < β r) {C : ℝ} :
    pullS α β f r = C ↔ deriv f r = slopeS α β C r := pull_at_place hr (h.clock r hr) (h.length r hr) hs

omit h in
/-- **First integral.** -/
theorem static_first_integral {f : ℝ → ℝ} (e : StaticEven α β f) : ∃! C : ℝ, ∀ r, 0 < r → pullS α β f r = C := by
  refine ⟨pullS α β f 1, fun r hr => ?_, fun C hC => (hC 1 one_pos).symm⟩
  exact isOpen_Ioi.is_const_of_deriv_eq_zero isPreconnected_Ioi
    (fun x hx => (e.even x hx).differentiableAt.differentiableWithinAt)
    (fun x hx => (e.even x hx).deriv) hr (mem_Ioi.mpr one_pos)

theorem slopeS_space (C : ℝ) {r : ℝ} (hr : 0 < r) : α r * |slopeS α β C r| < β r := by
  have ha := h.clock r hr
  have hb := h.length r hr
  have h1 := slope_abs_lt (C / α r) hr
  have e : α r * |slopeS α β C r| = β r * |slope (C / α r) r| := by
    rw [slopeS, abs_mul, abs_of_pos (div_pos hb ha)]; field_simp
  rw [e]; nlinarith

theorem slopeS_cont (C : ℝ) : ContinuousOn (slopeS α β C) (Ioi 0) := by
  have h0 : ∀ r ∈ Ioi (0 : ℝ), α r ≠ 0 := fun r hr => (h.clock r hr).ne'
  have h1 : ContinuousOn (fun r => C / α r) (Ioi 0) := continuousOn_const.div h.clock_cont h0
  unfold slopeS slope
  exact (h.length_cont.div h.clock_cont h0).mul (h1.div (((continuousOn_pow 4).add (h1.pow 2)).sqrt) fun r hr => by
    have hr0 : (0 : ℝ) < r := hr
    exact (Real.sqrt_pos.mpr (by positivity)).ne')

theorem slopeS_lt {C D r : ℝ} (hr : 0 < r) (hCD : C < D) : slopeS α β C r < slopeS α β D r := by
  have ha := h.clock r hr
  have hb := h.length r hr
  exact mul_lt_mul_of_pos_left (slope_lt hr ((div_lt_div_iff_of_pos_right ha).mpr hCD)) (div_pos hb ha)

omit h in
theorem slopeS_zero (r : ℝ) : slopeS α β 0 r = 0 := by rw [slopeS, zero_div, slope_zero, mul_zero]

omit h in
theorem slopeS_neg (C r : ℝ) : slopeS α β (-C) r = -slopeS α β C r := by
  rw [slopeS, slopeS, neg_div, slope, slope, neg_sq]; ring

/-! ## The rule -/

/-- the rule: the equation holds tested with every smooth phi of bounded reach, also where phi is not zero at the centre -/
def StaticWithRule (α β f : ℝ → ℝ) : Prop := ∀ φ : ℝ → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ →
  ∫ r in Ioi (0 : ℝ), pullS α β f r * deriv φ r = 0

/-- no rule for the one event p = (centre, time 0) -/
def StaticWithoutRule (α β f : ℝ → ℝ) : Prop := ∀ φ : ℝ → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → (f 0 = 0 → φ 0 = 0) →
  ∫ r in Ioi (0 : ℝ), pullS α β f r * deriv φ r = 0

omit h in
theorem static_tested {f : ℝ → ℝ} {C : ℝ} (hC : ∀ r, 0 < r → pullS α β f r = C) {φ : ℝ → ℝ} (h1 : ContDiff ℝ ∞ φ)
    (h2 : HasCompactSupport φ) : ∫ r in Ioi (0 : ℝ), pullS α β f r * deriv φ r = -C * φ 0 := by
  have e : ∫ r in Ioi (0 : ℝ), pullS α β f r * deriv φ r = ∫ r in Ioi (0 : ℝ), C * deriv φ r :=
    setIntegral_congr_fun measurableSet_Ioi fun r hr => by rw [hC r hr]
  rw [e, integral_const_mul, h2.integral_Ioi_deriv_eq (h1.of_le (by exact_mod_cast le_top)) 0]; ring

omit h in
theorem static_rule_iff {f : ℝ → ℝ} {C : ℝ} (hC : ∀ r, 0 < r → pullS α β f r = C) : StaticWithRule α β f ↔ C = 0 := by
  constructor
  · intro h
    obtain ⟨φ, h1, h2, h3⟩ := bump_one
    have := h φ h1 h2
    rw [static_tested hC h1 h2, h3] at this; linarith
  · rintro rfl φ h1 h2
    rw [static_tested hC h1 h2]; ring

omit h in
theorem static_without_iff {f : ℝ → ℝ} {C : ℝ} (hC : ∀ r, 0 < r → pullS α β f r = C) :
    StaticWithoutRule α β f ↔ C = 0 ∨ f 0 = 0 := by
  constructor
  · intro h
    by_cases h0 : f 0 = 0
    · exact Or.inr h0
    · obtain ⟨φ, h1, h2, h3⟩ := bump_one
      have := h φ h1 h2 (fun h => absurd h h0)
      rw [static_tested hC h1 h2, h3] at this
      exact Or.inl (by linarith)
  · rintro (rfl | h0) φ h1 h2 h3
    · rw [static_tested hC h1 h2]; ring
    · rw [static_tested hC h1 h2, h3 h0]; ring

/-- two slices with the same pull differ by a constant -/
theorem static_same_pull {f g : ℝ → ℝ} (hf : StaticSlice α β f) (hg : StaticSlice α β g) {C : ℝ}
    (h1 : ∀ r, 0 < r → pullS α β f r = C) (h2 : ∀ r, 0 < r → pullS α β g r = C) (r : ℝ) : f r - g r = f 0 - g 0 := by
  have hd : ∀ x ∈ Ioi (0 : ℝ), deriv (fun r => f r - g r) x = 0 := fun x hx => by
    rw [deriv_fun_sub (hf.diff x hx) (hg.diff x hx), (pullS_eq_iff h hx (hf.space x hx)).mp (h1 x hx),
      (pullS_eq_iff h hx (hg.space x hx)).mp (h2 x hx), sub_self]
  have h3 : ∀ x ∈ Ioi (0 : ℝ), f x - g x = f 1 - g 1 := fun x hx =>
    isOpen_Ioi.is_const_of_deriv_eq_zero isPreconnected_Ioi
      (fun x hx => ((hf.diff x hx).sub (hg.diff x hx)).differentiableWithinAt) hd hx (mem_Ioi.mpr one_pos)
  have h4 : f 0 - g 0 = f 1 - g 1 := by
    have h5 := ((hf.cont.sub hg.cont).tendsto).mono_left (nhdsWithin_le_nhds (s := Ioi 0))
    refine tendsto_nhds_unique h5 (tendsto_const_nhds.congr' ?_)
    filter_upwards [self_mem_nhdsWithin] with x hx using (h3 x hx).symm
  rcases lt_trichotomy r 0 with hr | rfl | hr
  · rw [← hf.symm, ← hg.symm, h4]; exact h3 (-r) (by simpa using hr)
  · rfl
  · rw [h4]; exact h3 r hr

theorem rest_slice (T : ℝ) : StaticSlice α β (fun _ => T) where
  diff r _ := differentiableAt_const T
  space r hr := by simpa using h.length r hr
  even r _ := (hasDerivAt_const r (0 : ℝ)).congr_of_eventuallyEq (Eventually.of_forall fun x => by simp [pullS, normalS])
  symm _ := rfl
  cont := continuousAt_const

omit h in
theorem rest_pull (T r : ℝ) : pullS α β (fun _ => T) r = 0 := by simp [pullS, normalS]

/-- **With the rule: exactly one even slice for each far time, in every static round space-time.** It is t = T: the moment of the clocks that
stay where they are. -/
theorem static_one_with_rule (T : ℝ) : ∃! f : ℝ → ℝ, StaticSlice α β f ∧ Tendsto f atTop (𝓝 T) ∧ StaticWithRule α β f := by
  refine ⟨fun _ => T, ⟨rest_slice h T, tendsto_const_nhds, (static_rule_iff fun r _ => rest_pull T r).mpr rfl⟩, ?_⟩
  rintro f ⟨h1, h2, h3⟩
  obtain ⟨C, hC, -⟩ := static_first_integral h1.toStaticEven
  obtain rfl := (static_rule_iff hC).mp h3
  have h4 := static_same_pull h h1 (rest_slice h T) hC fun r _ => rest_pull T r
  have h5 : Tendsto (fun r => f r - T) atTop (𝓝 0) := by simpa using h2.sub_const T
  have h6 : f 0 - T = 0 := tendsto_nhds_unique tendsto_const_nhds (h5.congr fun r => h4 r)
  funext r
  have h7 : f r - T = f 0 - T := h4 r
  linarith

/-! ## Without the rule -/

/-- slices with a greater pull gain on those with a smaller one, all the way out -/
theorem static_gain {f g : ℝ → ℝ} (hf : StaticSlice α β f) (hg : StaticSlice α β g) {C D : ℝ}
    (h1 : ∀ r, 0 < r → pullS α β f r = C) (h2 : ∀ r, 0 < r → pullS α β g r = D) (hCD : C < D) :
    StrictMonoOn (fun r => g r - f r) (Ici 0) := by
  refine strictMonoOn_of_deriv_pos (convex_Ici 0) (fun r hr => ?_) fun r hr => ?_
  · rcases (mem_Ici.mp hr).eq_or_lt with rfl | hr0
    · exact (hg.cont.sub hf.cont).continuousWithinAt
    · exact ((hg.diff r hr0).continuousAt.sub (hf.diff r hr0).continuousAt).continuousWithinAt
  · rw [interior_Ici] at hr
    rw [deriv_fun_sub (hg.diff r hr) (hf.diff r hr), (pullS_eq_iff h hr (hf.space r hr)).mp (h1 r hr),
      (pullS_eq_iff h hr (hg.space r hr)).mp (h2 r hr)]
    exact sub_pos.mpr (slopeS_lt h hr hCD)

/-- two even slices with the same time at the centre and the same far time are equal -/
theorem static_hanging_unique {f g : ℝ → ℝ} (hf : StaticSlice α β f) (hg : StaticSlice α β g) {T : ℝ}
    (f1 : Tendsto f atTop (𝓝 T)) (g1 : Tendsto g atTop (𝓝 T)) (h0 : f 0 = g 0) : f = g := by
  have key : ∀ f g : ℝ → ℝ, StaticSlice α β f → StaticSlice α β g → Tendsto f atTop (𝓝 T) → Tendsto g atTop (𝓝 T) → f 0 = g 0 →
      ∀ C D : ℝ, (∀ r, 0 < r → pullS α β f r = C) → (∀ r, 0 < r → pullS α β g r = D) → ¬ C < D := by
    intro f g hf hg f1 g1 h0 C D hC hD hCD
    have h3 := static_gain h hf hg hC hD hCD
    have h4 : 0 < g 1 - f 1 := by
      have := h3 self_mem_Ici (mem_Ici.mpr zero_le_one) one_pos
      simp only [h0, sub_self] at this; exact this
    have h5 : g 1 - f 1 ≤ T - T := ge_of_tendsto (g1.sub f1) (by
      filter_upwards [Ici_mem_atTop 1] with r hr
      exact h3.monotoneOn (mem_Ici.mpr zero_le_one) (mem_Ici.mpr (zero_le_one.trans hr)) hr)
    linarith
  obtain ⟨C, hC, -⟩ := static_first_integral hf.toStaticEven
  obtain ⟨D, hD, -⟩ := static_first_integral hg.toStaticEven
  have hCD : C = D := le_antisymm (not_lt.mp (key g f hg hf g1 f1 h0.symm D C hD hC)) (not_lt.mp (key f g hf hg f1 g1 h0 C D hC hD))
  subst hCD
  funext r
  have := static_same_pull h hf hg hC hD r
  rw [h0, sub_self] at this
  exact sub_eq_zero.mp this

end

/-- Light from the centre comes out in a finite time (Int beta/alpha dr is finite at the centre), and far away the space is nearly flat. -/
structure Visible (α β : ℝ → ℝ) : Prop extends Static α β where
  near : IntegrableOn (fun r => β r / α r) (Ioc 0 1)
  far : IntegrableOn (fun r => β r / (α r ^ 2 * r ^ 2)) (Ioi 1)

section

variable {α β : ℝ → ℝ} (h : Visible α β)
include h

theorem slopeS_bound {C M r : ℝ} (hr : 0 < r) (hM : |C| ≤ M) : |slopeS α β C r| ≤
    (Ioc 0 1).indicator (fun r => β r / α r) r + (Ioi 1).indicator (fun r => M * (β r / (α r ^ 2 * r ^ 2))) r := by
  have ha := h.clock r hr
  have hb := h.length r hr
  have h1 : |slopeS α β C r| = β r / α r * |slope (C / α r) r| := by rw [slopeS, abs_mul, abs_of_pos (div_pos hb ha)]
  rcases le_or_gt r 1 with h2 | h2
  · rw [indicator_of_mem (show r ∈ Ioc (0 : ℝ) 1 from ⟨hr, h2⟩), indicator_of_notMem (by simpa using h2), add_zero, h1]
    exact mul_le_of_le_one_right (div_pos hb ha).le (slope_abs_lt _ hr).le
  · rw [indicator_of_notMem (fun h => absurd h.2 (not_le.mpr h2)), indicator_of_mem (mem_Ioi.mpr h2), zero_add, h1]
    have h3 : |slope (C / α r) r| ≤ |C| / (α r * r ^ 2) := by
      have h4 : r ^ 2 ≤ √(r ^ 4 + (C / α r) ^ 2) := Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg (C / α r)])
      have h5 : 0 < √(r ^ 4 + (C / α r) ^ 2) := lt_of_lt_of_le (by positivity) h4
      rw [slope, abs_div, abs_div, abs_of_pos h5, abs_of_pos ha, div_div]
      exact div_le_div_of_nonneg_left (abs_nonneg C) (by positivity) (mul_le_mul_of_nonneg_left h4 ha.le)
    calc β r / α r * |slope (C / α r) r| ≤ β r / α r * (|C| / (α r * r ^ 2)) := mul_le_mul_of_nonneg_left h3 (div_pos hb ha).le
      _ = |C| * (β r / (α r ^ 2 * r ^ 2)) := by field_simp
      _ ≤ M * (β r / (α r ^ 2 * r ^ 2)) := mul_le_mul_of_nonneg_right hM (by positivity)

theorem bound_integrable (M : ℝ) : Integrable fun r : ℝ =>
    (Ioc 0 1).indicator (fun r => β r / α r) r + (Ioi 1).indicator (fun r => M * (β r / (α r ^ 2 * r ^ 2))) r :=
  ((integrable_indicator_iff measurableSet_Ioc).mpr h.near).add ((integrable_indicator_iff measurableSet_Ioi).mpr (h.far.const_mul M))

theorem slopeS_integrable (C : ℝ) : IntegrableOn (slopeS α β C) (Ioi 0) := by
  refine (bound_integrable h |C|).integrableOn.mono' ((slopeS_cont h.toStatic C).aestronglyMeasurable measurableSet_Ioi) ?_
  filter_upwards [ae_restrict_mem measurableSet_Ioi] with r hr using slopeS_bound h hr le_rfl

/-- the even slice with pull C and time 0 at the centre -/
def hangS (α β : ℝ → ℝ) (C r : ℝ) : ℝ := ∫ s in (0 : ℝ)..|r|, (Ioi 0).indicator (slopeS α β C) s

/-- its time far away -/
def farS (α β : ℝ → ℝ) (C : ℝ) : ℝ := ∫ s in Ioi (0 : ℝ), slopeS α β C s

theorem hangS_deriv (C : ℝ) {r : ℝ} (hr : 0 < r) : HasDerivAt (hangS α β C) (slopeS α β C r) r := by
  have hi : Integrable ((Ioi 0).indicator (slopeS α β C)) := (integrable_indicator_iff measurableSet_Ioi).mpr (slopeS_integrable h C)
  have h1 : (Ioi 0).indicator (slopeS α β C) =ᶠ[𝓝 r] slopeS α β C := by
    filter_upwards [lt_mem_nhds hr] with x hx using indicator_of_mem (mem_Ioi.mpr hx) _
  have h2 : ContinuousAt ((Ioi 0).indicator (slopeS α β C)) r :=
    ((slopeS_cont h.toStatic C).continuousAt (Ioi_mem_nhds hr)).congr h1.symm
  have h3 := intervalIntegral.integral_hasDerivAt_right (a := 0) hi.intervalIntegrable
    hi.aestronglyMeasurable.stronglyMeasurableAtFilter h2
  rw [h1.eq_of_nhds] at h3
  refine h3.congr_of_eventuallyEq ?_
  filter_upwards [lt_mem_nhds hr] with x hx
  rw [hangS, abs_of_pos hx]

theorem hangS_add_slice (a C : ℝ) : StaticSlice α β (fun r => a + hangS α β C r) ∧
    ∀ r, 0 < r → pullS α β (fun r => a + hangS α β C r) r = C := by
  have hd : ∀ r, 0 < r → HasDerivAt (fun r => a + hangS α β C r) (slopeS α β C r) r := fun r hr => (hangS_deriv h C hr).const_add a
  have hs : ∀ r, 0 < r → α r * |deriv (fun r => a + hangS α β C r) r| < β r := fun r hr => by
    rw [(hd r hr).deriv]; exact slopeS_space h.toStatic C hr
  have hp : ∀ r, 0 < r → pullS α β (fun r => a + hangS α β C r) r = C := fun r hr =>
    (pullS_eq_iff h.toStatic hr (hs r hr)).mpr (hd r hr).deriv
  refine ⟨⟨⟨fun r hr => (hd r hr).differentiableAt, hs, fun r hr => ?_⟩, fun r => by simp only [hangS, abs_neg], ?_⟩, hp⟩
  · refine (hasDerivAt_const r C).congr_of_eventuallyEq ?_
    filter_upwards [lt_mem_nhds hr] with x hx using hp x hx
  · have hi : Integrable ((Ioi 0).indicator (slopeS α β C)) :=
      (integrable_indicator_iff measurableSet_Ioi).mpr (slopeS_integrable h C)
    exact (continuous_const.add ((intervalIntegral.continuous_primitive (fun _ _ => hi.intervalIntegrable) 0).comp
      continuous_abs)).continuousAt

omit h in
theorem hangS_centre (C : ℝ) : hangS α β C 0 = 0 := by simp [hangS]

theorem hangS_far (C : ℝ) : Tendsto (hangS α β C) atTop (𝓝 (farS α β C)) := by
  have hi : Integrable ((Ioi 0).indicator (slopeS α β C)) := (integrable_indicator_iff measurableSet_Ioi).mpr (slopeS_integrable h C)
  have h1 := intervalIntegral_tendsto_integral_Ioi 0 hi.integrableOn tendsto_id
  rw [setIntegral_congr_fun (g := slopeS α β C) measurableSet_Ioi fun r hr => indicator_of_mem hr _] at h1
  refine h1.congr' ?_
  filter_upwards [Ioi_mem_atTop 0] with r hr
  rw [hangS, abs_of_pos hr]; rfl

/-- **A centre that is singular at all times.** If light comes out of it in a finite time there are, without a rule, infinitely many even
slices for each far time: one for every pull C. -/
theorem static_infinitely_many (T : ℝ) : {f : ℝ → ℝ | StaticSlice α β f ∧ Tendsto f atTop (𝓝 T)}.Infinite := by
  refine infinite_of_injective_forall_mem (f := fun C r => T - farS α β C + hangS α β C r) (fun C D hCD => ?_) fun C => ?_
  · have h1 := (hangS_add_slice h (T - farS α β C) C).2 1 one_pos
    have h2 := (hangS_add_slice h (T - farS α β D) D).2 1 one_pos
    have h3 : (fun r => T - farS α β C + hangS α β C r) = fun r => T - farS α β D + hangS α β D r := hCD
    rw [h3] at h1
    exact h1.symm.trans h2
  · refine ⟨(hangS_add_slice h _ C).1, ?_⟩
    simpa using (hangS_far h C).const_add (T - farS α β C)

/-! ## One singular event at the centre -/

theorem farS_continuous : Continuous (farS α β) := continuous_iff_continuousAt.mpr fun C => by
  refine continuousAt_of_dominated (bound := fun r => (Ioc 0 1).indicator (fun r => β r / α r) r
    + (Ioi 1).indicator (fun r => (|C| + 1) * (β r / (α r ^ 2 * r ^ 2))) r) ?_ ?_ (bound_integrable h _).integrableOn ?_
  · exact Eventually.of_forall fun D => (slopeS_cont h.toStatic D).aestronglyMeasurable measurableSet_Ioi
  · filter_upwards [Metric.ball_mem_nhds C one_pos] with D hD
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with r hr
    refine slopeS_bound h hr ?_
    rw [Metric.mem_ball, Real.dist_eq] at hD
    have := abs_sub_abs_le_abs_sub D C
    linarith
  · filter_upwards [ae_restrict_mem measurableSet_Ioi] with r hr
    have hr0 : (0 : ℝ) < r := hr
    unfold slopeS slope
    have h1 : ∀ D : ℝ, √(r ^ 4 + (D / α r) ^ 2) ≠ 0 := fun D => (Real.sqrt_pos.mpr (by positivity)).ne'
    exact ((continuous_const.mul ((continuous_id.div_const _).div (by fun_prop) h1))).continuousAt

omit h in
theorem farS_neg (C : ℝ) : farS α β (-C) = -farS α β C := by
  unfold farS; simp only [slopeS_neg]; exact integral_neg _

/-- if light takes for ever to come from infinity, a strong enough pull reaches any far time -/
theorem farS_unbounded (forever : ¬ IntegrableOn (fun r => β r / α r) (Ioi 1)) (T : ℝ) : ∃ C, 0 < C ∧ T ≤ farS α β C := by
  have hg : ContinuousOn (fun r => β r / α r) (Ioi 0) := h.length_cont.div h.clock_cont fun r hr => (h.clock r hr).ne'
  have hsub : ∀ R : ℝ, Icc 1 R ⊆ Ioi 0 := fun R x hx => lt_of_lt_of_le one_pos hx.1
  obtain ⟨R, hR1, hR⟩ : ∃ R : ℝ, 1 ≤ R ∧ 2 * T < ∫ r in (1 : ℝ)..R, ‖β r / α r‖ := by
    by_contra hcon
    push Not at hcon
    refine forever (integrableOn_Ioi_of_intervalIntegral_norm_bounded (2 * T) 1 (b := fun n : ℕ => (n : ℝ)) (l := atTop)
      (fun n => ?_) tendsto_natCast_atTop_atTop ?_)
    · exact ((hg.mono (hsub n)).integrableOn_Icc).mono_set Ioc_subset_Icc_self
    · filter_upwards [Filter.Ici_mem_atTop 1] with n hn
      exact hcon n (by exact_mod_cast hn)
  obtain ⟨A, hA⟩ := isCompact_Icc.exists_bound_of_continuousOn
    (show ContinuousOn (fun r => α r * r ^ 2) (Icc 1 R) from ((h.clock_cont.mono (hsub R)).mul (continuousOn_pow 2)))
  have hA0 : 0 ≤ A := (norm_nonneg _).trans (hA 1 (left_mem_Icc.mpr hR1))
  refine ⟨A + 1, by positivity, ?_⟩
  have hlow : ∀ r ∈ Ioc 1 R, ‖β r / α r‖ / 2 ≤ slopeS α β (A + 1) r := fun r hr => by
    have hr0 : 0 < r := lt_trans one_pos hr.1
    have ha := h.clock r hr0
    have hb := h.length r hr0
    have h1 := hA r ⟨hr.1.le, hr.2⟩
    rw [Real.norm_of_nonneg (by positivity)] at h1
    have h2 : 1 / 2 ≤ slope ((A + 1) / α r) r := by
      have h3 : √(r ^ 4 + ((A + 1) / α r) ^ 2) ≤ 2 * ((A + 1) / α r) := by
        rw [Real.sqrt_le_left (by positivity)]
        have h4 : r ^ 2 ≤ (A + 1) / α r := by rw [le_div_iff₀ ha]; linarith
        nlinarith [sq_nonneg r]
      have h5 : 0 < √(r ^ 4 + ((A + 1) / α r) ^ 2) := Real.sqrt_pos.mpr (by positivity)
      rw [slope, div_le_div_iff₀ two_pos h5]; linarith
    rw [Real.norm_of_nonneg (div_pos hb ha).le, slopeS]
    have := mul_le_mul_of_nonneg_left h2 (div_pos hb ha).le
    linarith
  have hnn : ∀ r, 0 < r → 0 ≤ slopeS α β (A + 1) r := fun r hr => by
    have := slopeS_lt h.toStatic hr (show (0 : ℝ) < A + 1 by positivity)
    rw [slopeS_zero] at this; exact this.le
  have h1 : ∫ r in Ioc 1 R, ‖β r / α r‖ / 2 ≤ ∫ r in Ioc 1 R, slopeS α β (A + 1) r :=
    setIntegral_mono_on ((((hg.mono (hsub R)).integrableOn_Icc).mono_set Ioc_subset_Icc_self).norm.div_const 2)
      ((slopeS_integrable h (A + 1)).mono_set fun r hr => lt_trans one_pos hr.1) measurableSet_Ioc hlow
  have h2 : ∫ r in Ioc 1 R, slopeS α β (A + 1) r ≤ farS α β (A + 1) :=
    setIntegral_mono_set (slopeS_integrable h (A + 1)) (by
      filter_upwards [ae_restrict_mem measurableSet_Ioi] with r hr using hnn r hr)
      (LE.le.eventuallyLE fun r hr => lt_trans one_pos hr.1)
  rw [intervalIntegral.integral_of_le hR1] at hR
  rw [integral_div] at h1
  linarith

/-- **For every far time exactly one even slice hangs on the event p = (centre, time 0).** -/
theorem static_one_hangs (forever : ¬ IntegrableOn (fun r => β r / α r) (Ioi 1)) (T : ℝ) :
    ∃! f : ℝ → ℝ, StaticSlice α β f ∧ Tendsto f atTop (𝓝 T) ∧ f 0 = 0 := by
  obtain ⟨C₁, h0, h1⟩ := farS_unbounded h forever |T|
  obtain ⟨C, -, hC⟩ : T ∈ farS α β '' Icc (-C₁) C₁ := by
    refine intermediate_value_Icc (by linarith) (farS_continuous h).continuousOn ⟨?_, (le_abs_self T).trans h1⟩
    rw [farS_neg]; linarith [neg_abs_le T]
  have h2 := hangS_add_slice h 0 C
  simp only [zero_add] at h2
  refine ⟨hangS α β C, ⟨h2.1, hC ▸ hangS_far h C, hangS_centre C⟩, ?_⟩
  rintro f ⟨f1, f2, f3⟩
  exact static_hanging_unique h.toStatic f1 h2.1 f2 (hC ▸ hangS_far h C) (by rw [f3, hangS_centre])

/-- **The gap in every such space-time.** With one singular event p at the centre, light coming out of the centre in a finite time and
taking for ever to come from infinity: exactly two round even slices for every far time but that of p. -/
theorem static_two_without_rule (forever : ¬ IntegrableOn (fun r => β r / α r) (Ioi 1)) {T : ℝ} (hT : T ≠ 0) :
    {f : ℝ → ℝ | StaticSlice α β f ∧ Tendsto f atTop (𝓝 T) ∧ StaticWithoutRule α β f}.ncard = 2 := by
  obtain ⟨g, ⟨g1, g2, g3⟩, hu⟩ := static_one_hangs h forever T
  have e : {f : ℝ → ℝ | StaticSlice α β f ∧ Tendsto f atTop (𝓝 T) ∧ StaticWithoutRule α β f} = {(fun _ => T), g} := by
    ext f
    simp only [mem_ofPred_eq, mem_insert_iff, mem_singleton_iff]
    constructor
    · rintro ⟨f1, f2, f3⟩
      obtain ⟨C, hC, -⟩ := static_first_integral f1.toStaticEven
      rcases (static_without_iff hC).mp f3 with h0 | h0
      · exact Or.inl ((static_one_with_rule h.toStatic T).unique ⟨f1, f2, (static_rule_iff hC).mpr h0⟩
          ⟨rest_slice h.toStatic T, tendsto_const_nhds, (static_rule_iff fun r _ => rest_pull T r).mpr rfl⟩)
      · exact Or.inr (hu f ⟨f1, f2, h0⟩)
    · rintro (rfl | rfl)
      · exact ⟨rest_slice h.toStatic T, tendsto_const_nhds, (static_without_iff fun r _ => rest_pull T r).mpr (Or.inl rfl)⟩
      · obtain ⟨C, hC, -⟩ := static_first_integral g1.toStaticEven
        exact ⟨g1, g2, (static_without_iff hC).mpr (Or.inr g3)⟩
  rw [e]
  exact ncard_pair fun h1 => hT (by rw [← g3, ← h1])

end

/-! ## Examples: the hypotheses can be met -/

theorem inv_sq_integrable : IntegrableOn (fun r : ℝ => 1 / r ^ 2) (Ioi 1) := by
  refine ((integrable_inv_one_add_sq.const_mul 2).integrableOn (s := Ioi (1 : ℝ))).mono' ?_ ?_
  · exact (measurable_const.div (measurable_id.pow_const 2)).aestronglyMeasurable
  · filter_upwards [ae_restrict_mem measurableSet_Ioi] with r hr
    have hr1 : (1 : ℝ) < r := hr
    have hr2 : 0 < r ^ 2 := by positivity
    rw [Real.norm_of_nonneg (by positivity), ← div_eq_mul_inv, div_le_div_iff₀ hr2 (by positivity)]
    nlinarith

/-- flat space -/
theorem flat_visible : Visible (fun _ => 1) (fun _ => 1) where
  clock _ _ := one_pos
  length _ _ := one_pos
  clock_cont := continuousOn_const
  length_cont := continuousOn_const
  near := by simp
  far := by simpa using inv_sq_integrable

/-- **A curved example with a centre that is singular at all times and seen from everywhere:** the empty space-time around a point with the
negative mass -m, alpha^2 = 1 + 2m/r, beta = 1/alpha (Schwarzschild's form). -/
theorem negative_mass_visible {m : ℝ} (hm : 0 < m) : Visible (fun r => √(1 + 2 * m / r)) (fun r => 1 / √(1 + 2 * m / r)) := by
  have hq : ∀ r : ℝ, 0 < r → 1 ≤ 1 + 2 * m / r := fun r hr => by
    have : 0 < 2 * m / r := by positivity
    linarith
  have hs : ∀ r : ℝ, 0 < r → 1 ≤ √(1 + 2 * m / r) := fun r hr => Real.one_le_sqrt.mpr (hq r hr)
  have hc : ContinuousOn (fun r : ℝ => √(1 + 2 * m / r)) (Ioi 0) :=
    (continuousOn_const.add (continuousOn_const.div continuousOn_id fun r hr => ne_of_gt hr)).sqrt
  have hl : ContinuousOn (fun r : ℝ => 1 / √(1 + 2 * m / r)) (Ioi 0) :=
    continuousOn_const.div hc fun r hr => (lt_of_lt_of_le one_pos (hs r hr)).ne'
  refine ⟨⟨fun r hr => lt_of_lt_of_le one_pos (hs r hr), fun r hr => one_div_pos.mpr (lt_of_lt_of_le one_pos (hs r hr)), hc, hl⟩, ?_, ?_⟩
  · refine Integrable.mono' (g := fun _ => 1) (by simp) ?_ ?_
    · exact ((hl.div hc fun r hr => (lt_of_lt_of_le one_pos (hs r hr)).ne').mono fun r hr => hr.1).aestronglyMeasurable measurableSet_Ioc
    · filter_upwards [ae_restrict_mem measurableSet_Ioc] with r hr
      have h1 := hs r hr.1
      have h2 : 0 < √(1 + 2 * m / r) := by linarith
      rw [Real.norm_of_nonneg (by positivity), div_div, div_le_one (by positivity)]
      nlinarith
  · refine inv_sq_integrable.mono' ?_ ?_
    · exact ((hl.div ((hc.pow 2).mul (continuousOn_pow 2)) fun r hr => by
        have h1 : 0 < √(1 + 2 * m / r) := lt_of_lt_of_le one_pos (hs r hr)
        have hr0 : (0 : ℝ) < r := hr
        exact (mul_pos (pow_pos h1 2) (pow_pos hr0 2)).ne').mono (Ioi_subset_Ioi zero_le_one : Ioi (1 : ℝ) ⊆ Ioi 0)).aestronglyMeasurable measurableSet_Ioi
    · filter_upwards [ae_restrict_mem measurableSet_Ioi] with r hr
      have hr0 : (0 : ℝ) < r := lt_trans one_pos hr
      have h1 := hs r hr0
      have h2 : 0 < √(1 + 2 * m / r) := by linarith
      rw [Real.norm_of_nonneg (by positivity), div_div]
      refine one_div_le_one_div_of_le (by positivity) ?_
      have h3 : 1 ≤ √(1 + 2 * m / r) * √(1 + 2 * m / r) ^ 2 := by
        have : 1 ≤ √(1 + 2 * m / r) ^ 2 := one_le_pow₀ h1
        nlinarith
      have hr2 : 0 < r ^ 2 := by positivity
      nlinarith

/-- around that point: infinitely many even slices for each far time without a rule, exactly one with it -/
theorem negative_mass {m : ℝ} (hm : 0 < m) (T : ℝ) :
    {f : ℝ → ℝ | StaticSlice (fun r => √(1 + 2 * m / r)) (fun r => 1 / √(1 + 2 * m / r)) f ∧ Tendsto f atTop (𝓝 T)}.Infinite ∧
      ∃! f : ℝ → ℝ, StaticSlice (fun r => √(1 + 2 * m / r)) (fun r => 1 / √(1 + 2 * m / r)) f ∧ Tendsto f atTop (𝓝 T) ∧
        StaticWithRule (fun r => √(1 + 2 * m / r)) (fun r => 1 / √(1 + 2 * m / r)) f :=
  ⟨static_infinitely_many (negative_mass_visible hm) T, static_one_with_rule (negative_mass_visible hm).toStatic T⟩

/-- light takes for ever to come from infinity in flat space, so the theorem of the two slices has an instance -/
theorem flat_forever : ¬ IntegrableOn (fun _ : ℝ => (1 : ℝ) / 1) (Ioi 1) := by
  simp [integrableOn_const_iff]

end

end LCC24

#print axioms LCC24.slopeS_eq
#print axioms LCC24.pull_at_place
#print axioms LCC24.pullS_eq_iff
#print axioms LCC24.static_first_integral
#print axioms LCC24.slopeS_space
#print axioms LCC24.slopeS_cont
#print axioms LCC24.slopeS_lt
#print axioms LCC24.slopeS_zero
#print axioms LCC24.slopeS_neg
#print axioms LCC24.static_tested
#print axioms LCC24.static_rule_iff
#print axioms LCC24.static_without_iff
#print axioms LCC24.static_same_pull
#print axioms LCC24.rest_slice
#print axioms LCC24.rest_pull
#print axioms LCC24.static_one_with_rule
#print axioms LCC24.static_gain
#print axioms LCC24.static_hanging_unique
#print axioms LCC24.slopeS_bound
#print axioms LCC24.bound_integrable
#print axioms LCC24.slopeS_integrable
#print axioms LCC24.hangS_deriv
#print axioms LCC24.hangS_add_slice
#print axioms LCC24.hangS_centre
#print axioms LCC24.hangS_far
#print axioms LCC24.static_infinitely_many
#print axioms LCC24.farS_continuous
#print axioms LCC24.farS_neg
#print axioms LCC24.farS_unbounded
#print axioms LCC24.static_one_hangs
#print axioms LCC24.static_two_without_rule
#print axioms LCC24.inv_sq_integrable
#print axioms LCC24.flat_visible
#print axioms LCC24.negative_mass_visible
#print axioms LCC24.negative_mass
#print axioms LCC24.flat_forever
