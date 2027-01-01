import LCC28_Frame

/-!
# LCC28, part 7: on the large scale the slice hardly rises (T3)

A slice that hardly leans has a small slope: `(df/dr)² ≤ 4 (1 - q) + 2 om²`. So by T1, where the unsteadiness is small, the size of
`df/dr`, averaged over all directions, is as small as one likes far out, and the averages of `f` over two spheres differ by a small part of
the distance between them.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ENNReal

namespace LCC28

noncomputable section

variable {Z : Zone} {S : Slice} {T : ℝ}

/-- a spacelike slice has the slope 1.1 at most along every ray -/
theorem ray_slope_le (h1 : H1 Z T S) {w : Space} (hw : ‖w‖ = 1) {r : ℝ} (hr : Z.R1 < r) : |deriv (ray S.f w) r| ≤ 1.1 := by
  rw [← Real.norm_eq_abs]
  refine norm_deriv_le_of_lip' (by norm_num) ?_
  filter_upwards [lt_mem_nhds hr] with s hs
  have h5 : segment ℝ (s • w) (r • w) ⊆ far Z.R1 := by
    rintro _ ⟨α, β, hα, hβ, hαβ, rfl⟩
    rw [smul_smul, smul_smul, ← add_smul]
    refine ray_mem Z.R1_pos.le hw ?_
    have hβ' : β = 1 - α := by linarith
    subst hβ'
    rcases hα.eq_or_lt with rfl | hα0
    · linarith
    · nlinarith
  have h6 := h1.spacelike _ _ h5
  rwa [← sub_smul, norm_smul, hw, mul_one] at h6

/-- **T3, the slope.** -/
theorem slope_sq (h1 : H1 Z T S) (h2 : H2 Z S) (h3 : H3 Z S) (h4 : H4' Z S) {w : Space} (hw : ‖w‖ = 1) {r : ℝ} (hr : Z.R1 < r) :
    deriv (ray S.f w) r ^ 2 ≤ 4 * (1 - q S (r • w)) + 2 * Z.om r ^ 2 := by
  have hx := ray_mem Z.R1_pos.le hw hr
  have ho := Z.om_nonneg r
  have hge := h3.ga_ge _ hx
  have hl := lean_le h2 h3 hx
  have hq := q_range h2 h3 hx
  rw [← sq_abs]
  have ha := abs_nonneg (deriv (ray S.f w) r)
  rcases lt_or_ge (S.ga (r • w)) 2 with hg | hg
  · have h5 := h4 w hw r hr hg
    rw [min_eq_left (by linarith)] at hl
    have h6 : 0 ≤ 1 - 1 / S.ga (r • w) ^ 2 := by
      rw [sub_nonneg, div_le_one (by positivity)]; nlinarith
    have h7 := Real.sq_sqrt h6
    have h8 : 1 - 1 / S.ga (r • w) ^ 2 ≤ 2 * (S.ga (r • w) - 1) := by
      rw [sub_le_iff_le_add, ← sub_le_iff_le_add', le_div_iff₀ (by positivity)]
      nlinarith [mul_nonneg (sub_nonneg.mpr hge) (sub_nonneg.mpr hge)]
    have h9 := Real.sqrt_nonneg (1 - 1 / S.ga (r • w) ^ 2)
    nlinarith [sq_nonneg (√(1 - 1 / S.ga (r • w) ^ 2) - Z.om r)]
  · have h5 := ray_slope_le h1 hw hr
    rw [min_eq_right (by linarith)] at hl
    nlinarith [sq_nonneg (Z.om r)]

/-- the same without squares on the left: three free steps, one number `e` -/
theorem slope_split4 (h1 : H1 Z T S) (h2 : H2 Z S) (h3 : H3 Z S) (h4 : H4' Z S) {w : Space} (hw : ‖w‖ = 1) {r e : ℝ} (hr : Z.R1 < r) (he : 0 < e)
    (ho : Z.om r ≤ e / 3) :
    |deriv (ray S.f w) r| ≤ 3 / 4 * e + 16 / e ^ 3 * (1 - q S (r • w)) ^ 2 := by
  have h6 := slope_sq h1 h2 h3 h4 hw hr
  have h5 := Z.om_nonneg r
  rw [← sq_abs] at h6
  set D := |deriv (ray S.f w) r|
  set p := 1 - q S (r • w)
  have e1 : D ≤ e / 4 + D ^ 2 / e := by
    have : 0 ≤ (D - e / 2) ^ 2 / e := by positivity
    have e2 : (D - e / 2) ^ 2 / e = e / 4 + D ^ 2 / e - D := by field_simp; ring
    linarith
  have e3 : D ^ 2 / e ≤ 4 * p / e + 2 * (e / 3) ^ 2 / e := by
    rw [← add_div]; gcongr
    nlinarith
  have e4 : 4 * p / e ≤ e / 4 + 16 / e ^ 3 * p ^ 2 := by
    have : 0 ≤ (e ^ 2 - 8 * p) ^ 2 / (4 * e ^ 3) := by positivity
    have e5 : (e ^ 2 - 8 * p) ^ 2 / (4 * e ^ 3) = e / 4 + 16 / e ^ 3 * p ^ 2 - 4 * p / e := by field_simp; ring
    linarith
  have e6 : 2 * (e / 3) ^ 2 / e ≤ e / 4 := by
    have : 2 * (e / 3) ^ 2 / e = 2 / 9 * e := by field_simp; ring
    linarith
  linarith

/-- **T3, the average slope.** If the energy and the unsteadiness are small at `r0`, then beyond `r0` the average of `|df/dr|` over all
directions is at most `e`. -/
theorem mean_slope (h1 : H1 Z T S) (h2 : H2 Z S) (h3 : H3 Z S) (h4 : H4' Z S) {r0 r J e : ℝ} (hr0 : Z.R1 < r0) (hr : r0 ≤ r) (he : 0 < e) (he1 : e ≤ 1)
    (ho : ∀ s, r0 ≤ s → Z.om s ≤ e / 3) (hJ0 : 0 ≤ J) (hJ : Settles S r0 J) (hsmall : Z.E / r0 + J ^ 2 ≤ e ^ 4 / 110592) :
    ∫⁻ w : Dir, ENNReal.ofReal |deriv (ray S.f w) r| ∂dirs ≤ ENNReal.ofReal (4 * Real.pi * e) := by
  have hr1 := hr0.trans_le hr
  have hr00 := Z.R1_pos.trans hr0
  have hrp := Z.R1_pos.trans hr1
  have hE := Z.E_pos
  have hpi := Real.pi_pos
  have h5 := sum_of_q h2 h3 hr1 (fun s hs => (ho s (hr.trans hs)).trans (by linarith)) hJ0 (hJ.further hr)
  calc _ ≤ ∫⁻ w : Dir, (ENNReal.ofReal (3 / 4 * e) + ENNReal.ofReal (16 / e ^ 3) * ENNReal.ofReal ((1 - q S (r • (w : Space))) ^ 2)) ∂dirs :=
        lintegral_mono fun w => by
          rw [← ENNReal.ofReal_mul (by positivity), ← ENNReal.ofReal_add (by positivity) (by positivity)]
          exact ENNReal.ofReal_le_ofReal (slope_split4 h1 h2 h3 h4 (dir_norm w) hr1 he (ho r hr))
    _ = ENNReal.ofReal (3 / 4 * e) * ENNReal.ofReal (4 * Real.pi)
        + ENNReal.ofReal (16 / e ^ 3) * ∫⁻ w : Dir, ENNReal.ofReal ((1 - q S (r • (w : Space))) ^ 2) ∂dirs := by
        rw [lintegral_add_left measurable_const, lintegral_const_mul' _ _ ENNReal.ofReal_ne_top, lintegral_const, dirs_univ]
    _ ≤ ENNReal.ofReal (3 / 4 * e) * ENNReal.ofReal (4 * Real.pi)
        + ENNReal.ofReal (16 / e ^ 3) * ENNReal.ofReal (6912 * Real.pi * (Z.E / r + J ^ 2)) := by gcongr
    _ = ENNReal.ofReal (3 / 4 * e * (4 * Real.pi) + 16 / e ^ 3 * (6912 * Real.pi * (Z.E / r + J ^ 2))) := by
        rw [← ENNReal.ofReal_mul (by positivity), ← ENNReal.ofReal_mul (by positivity),
          ← ENNReal.ofReal_add (by positivity) (by positivity)]
    _ ≤ _ := by
        refine ENNReal.ofReal_le_ofReal ?_
        have h6 : Z.E / r + J ^ 2 ≤ e ^ 4 / 110592 :=
          le_trans (by gcongr) hsmall
        have h7 : 16 / e ^ 3 * (6912 * Real.pi * (Z.E / r + J ^ 2)) ≤ 16 / e ^ 3 * (6912 * Real.pi * (e ^ 4 / 110592)) := by gcongr
        have h8 : 16 / e ^ 3 * (6912 * Real.pi * (e ^ 4 / 110592)) = Real.pi * e := by field_simp; norm_num
        linarith

/-- the slope along a ray is the slope of `f` in the direction of the ray -/
theorem ray_deriv (h1 : H1 Z T S) {w : Space} (hw : ‖w‖ = 1) {r : ℝ} (hr : Z.R1 < r) :
    deriv (ray S.f w) r = fderiv ℝ S.f (r • w) w := by
  have h := (h1.slopes _ (ray_mem Z.R1_pos.le hw hr)).hasFDerivAt
  have h2 : HasDerivAt (fun s : ℝ => s • w) w r := by simpa using (hasDerivAt_id r).smul_const w
  exact (h.comp_hasDerivAt r h2).deriv

/-- **The averages over directions change slowly beyond `r0`:** by at most `e` for one unit of distance, in the sum of sizes -/
def SlowFrom (S : Slice) (r0 e : ℝ) : Prop :=
  ∀ a b, r0 ≤ a → a ≤ b → ∫⁻ w : Dir, ENNReal.ofReal |S.f (b • (w : Space)) - S.f (a • (w : Space))| ∂dirs
    ≤ ENNReal.ofReal (4 * Real.pi * (e * (b - a)))

/-- **T3.** A small average slope beyond `r0` makes the averages of `f` change slowly there. -/
theorem slow (h1 : H1 Z T S) {r0 e : ℝ} (hr0 : Z.R1 < r0) (he : 0 ≤ e)
    (h : ∀ r, r0 ≤ r → ∫⁻ w : Dir, ENNReal.ofReal |deriv (ray S.f w) r| ∂dirs ≤ ENNReal.ofReal (4 * Real.pi * e)) :
    SlowFrom S r0 e := fun a b ha hab => by
  have hpi := Real.pi_pos
  have hm : Measurable fun p : Dir × ℝ => ENNReal.ofReal |fderiv ℝ S.f (p.2 • (p.1 : Space)) (p.1 : Space)| := by
    have h2 : Measurable fun p : Dir × ℝ => (fderiv ℝ S.f (p.2 • (p.1 : Space)), (p.1 : Space)) := by
      refine Measurable.prodMk ((measurable_fderiv ℝ S.f).comp ?_) (by fun_prop)
      exact (by fun_prop : Continuous fun p : Dir × ℝ => p.2 • (p.1 : Space)).measurable
    exact ((ContinuousLinearMap.measurable_apply₂.comp h2).abs).ennreal_ofReal
  have e1 : ∀ w : Dir, ∫⁻ s in Ioc a b, ENNReal.ofReal |deriv (ray S.f w) s|
      = ∫⁻ s in Ioc a b, ENNReal.ofReal |fderiv ℝ S.f (s • (w : Space)) (w : Space)| := fun w =>
    setLIntegral_congr_fun measurableSet_Ioc fun s hs => by
      simp only [ray_deriv h1 (dir_norm w) (hr0.trans (ha.trans_lt hs.1))]
  calc _ ≤ ∫⁻ w : Dir, (∫⁻ s in Ioc a b, ENNReal.ofReal |deriv (ray S.f w) s|) ∂dirs :=
        lintegral_mono fun w => rise_le hab fun s hs => ray_slope h1 (dir_norm w) (hr0.trans_le (ha.trans hs.1))
    _ = ∫⁻ w : Dir, (∫⁻ s in Ioc a b, ENNReal.ofReal |fderiv ℝ S.f (s • (w : Space)) (w : Space)|) ∂dirs := lintegral_congr e1
    _ = ∫⁻ s in Ioc a b, (∫⁻ w : Dir, ENNReal.ofReal |fderiv ℝ S.f (s • (w : Space)) (w : Space)| ∂dirs) :=
        lintegral_lintegral_swap hm.aemeasurable
    _ ≤ ∫⁻ s in Ioc a b, ENNReal.ofReal (4 * Real.pi * e) := by
        refine setLIntegral_mono' measurableSet_Ioc fun s hs => ?_
        refine le_trans (le_of_eq (lintegral_congr fun w => ?_)) (h s (ha.trans hs.1.le))
        rw [ray_deriv h1 (dir_norm w) (hr0.trans (ha.trans_lt hs.1))]
    _ = _ := by
        rw [setLIntegral_const, Real.volume_Ioc, ← ENNReal.ofReal_mul (by positivity)]
        congr 1; ring

/-- the average of `f` over the sphere of radius r -/
def mean (f : Space → ℝ) (r : ℝ) : ℝ := (∫ w : Dir, f (r • (w : Space)) ∂dirs) / (4 * Real.pi)

/-- **T3, in averages:** the averages over two spheres differ by at most `e` times the distance between them -/
theorem mean_close (h1 : H1 Z T S) {r0 e : ℝ} (hr0 : Z.R1 < r0) (he : 0 ≤ e) (h : SlowFrom S r0 e) {a b : ℝ} (ha : r0 ≤ a) (hab : a ≤ b) :
    |mean S.f b - mean S.f a| ≤ e * (b - a) := by
  have hpi := Real.pi_pos
  have hc : ∀ r, Z.R1 < r → Integrable (fun w : Dir => S.f (r • (w : Space))) dirs := fun r hr => by
    have h2 : Continuous fun w : Dir => S.f (r • (w : Space)) := by
      refine continuous_iff_continuousAt.mpr fun w => ?_
      exact ContinuousAt.comp (f := fun w : Dir => r • (w : Space)) (h1.slopes _ (ray_mem Z.R1_pos.le (dir_norm w) hr)).continuousAt
        (by fun_prop)
    exact h2.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  have h3 := h a b ha hab
  have h4 : |∫ w : Dir, (S.f (b • (w : Space)) - S.f (a • (w : Space))) ∂dirs| ≤ 4 * Real.pi * (e * (b - a)) := by
    have h5 := (enorm_integral_le_lintegral_enorm (μ := dirs) fun w : Dir => S.f (b • (w : Space)) - S.f (a • (w : Space)))
    rw [Real.enorm_eq_ofReal_abs] at h5
    have h6 := h5.trans ((le_of_eq (lintegral_congr fun w => Real.enorm_eq_ofReal_abs _)).trans h3)
    exact (ENNReal.ofReal_le_ofReal_iff (mul_nonneg (by positivity) (mul_nonneg he (by linarith)))).mp h6
  rw [integral_sub (hc b (hr0.trans_le (ha.trans hab))) (hc a (hr0.trans_le ha))] at h4
  unfold mean
  rw [← sub_div, abs_div, abs_of_pos (by positivity : 0 < 4 * Real.pi), div_le_iff₀ (by positivity)]
  linarith

end

end LCC28
