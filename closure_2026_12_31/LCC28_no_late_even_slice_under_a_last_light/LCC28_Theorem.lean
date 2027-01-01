import LCC28_Floor

/-!
# LCC28, part 12: the floor holds (T5), and there is no late even slice (T6, T10)

A late even slice would have to be low at a twentieth of T, because of the last light, and to lie above the floor at 4T. But T1 to T3 say
that its averages over directions hardly change in between.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped Gradient InnerProductSpace ENNReal

namespace LCC28

noncomputable section

variable {Z : Zone} {S : Slice} {T : ℝ}

/-- `floorH1` is the slope of `floorH` all around a place -/
theorem floorH_near {x : Space} (hx : 0 < ‖x‖) : ∀ᶠ y in 𝓝 (‖x‖ ^ 2), HasDerivAt (floorH T) (floorH1 T y) y :=
  (lt_mem_nhds (show 0 < ‖x‖ ^ 2 by positivity)).mono fun _ hy => floorH_slope T hy

/-- **T5, the floor.** If `f < r/2` beyond T and `T ≥ (200 C)²`, an even slice of far time T lies on or above the floor beyond T. -/
theorem above_floor (h1 : H1 Z T S) (h8 : H8 Z S) (hT1 : Z.R1 < T) (hT : (200 * Z.C) ^ 2 ≤ T) (hlow : LowBeyond Z S T)
    {x : Space} (hx : T ≤ ‖x‖) : floor T x ≤ S.f x := by
  have hT0 : 0 < T := Z.R1_pos.trans hT1
  by_contra hcon
  rw [not_le] at hcon
  set F : Space → ℝ := fun y => floorH T (‖y‖ ^ 2) with hF
  set g : Space → ℝ := fun y => S.f y - F y with hg
  set K : Set Space := {y | T ≤ ‖y‖} with hK
  have hKpos : ∀ y ∈ K, 0 < ‖y‖ := fun y hy => hT0.trans_le hy
  have hKfar : ∀ y ∈ K, y ∈ far Z.R1 := fun y hy => hT1.trans_le hy
  have hFd : ∀ y ∈ K, DifferentiableAt ℝ F y := fun y hy =>
    (round_slope (floorH_slope T (show 0 < ‖y‖ ^ 2 by have := hKpos y hy; positivity))).differentiableAt
  have hKc : IsClosed K := isClosed_le continuous_const continuous_norm
  have hgc : ContinuousOn g K := fun y hy =>
    ((h1.slopes y (hKfar y hy)).continuousAt.sub (hFd y hy).continuousAt).continuousWithinAt
  have hFe : ∀ y ∈ K, F y = floor T y := fun y hy => (floor_eq hT0.le (hKpos y hy)).symm
  have hgx : g x < 0 := by rw [hg]; simp only; rw [hFe x hx]; linarith
  have hgfar : Tendsto (fun y => S.f y - floor T y) (cocompact Space) (𝓝 (T - 4 / 5 * T)) := h1.far_time.sub (floor_far T)
  obtain ⟨x1, hx1, hmin⟩ := hgc.exists_isMinOn' hKc (x₀ := x) hx (by
    rw [eventually_inf_principal]
    filter_upwards [hgfar.eventually (lt_mem_nhds (show (0 : ℝ) < T - 4 / 5 * T by linarith))] with y hy hyK
    rw [hg]; simp only
    rw [hFe y hyK]
    have : g x = S.f x - F x := rfl
    linarith)
  have hg1 : g x1 < 0 := (hmin hx).trans_lt hgx
  have hf0 := h1.after_start x1 (hKfar x1 hx1)
  have hfl : floor T x1 ≤ 4 / 5 * T := by
    have := Real.sqrt_nonneg (T / ‖x1‖)
    unfold floor; nlinarith
  have hg1' : S.f x1 < floor T x1 := by
    have h9 : g x1 = S.f x1 - F x1 := rfl
    rw [h9, hFe x1 hx1] at hg1; linarith
  have hT1x : T < ‖x1‖ := by
    refine lt_of_le_of_ne hx1 fun e => ?_
    rw [floor, ← e, div_self hT0.ne', Real.sqrt_one] at hg1'
    linarith
  have hnear : K ∈ 𝓝 x1 := by
    have : {y : Space | T < ‖y‖} ∈ 𝓝 x1 := (isOpen_lt continuous_const continuous_norm).mem_nhds hT1x
    exact mem_of_superset this fun y hy => (le_of_lt hy : T ≤ ‖y‖)
  have hloc : IsLocalMin g x1 := hmin.isLocalMin hnear
  have hxp := hKpos x1 hx1
  have hyp : 0 < ‖x1‖ ^ 2 := by positivity
  -- the slopes agree
  have hgd : ∀ᶠ y in 𝓝 x1, DifferentiableAt ℝ g y := by
    filter_upwards [hnear] with y hy using (h1.slopes y (hKfar y hy)).sub (hFd y hy)
  have hgrad : ∇ S.f x1 = (2 * floorH1 T (‖x1‖ ^ 2)) • x1 := by
    have h9 := hloc.fderiv_eq_zero
    have h10 : fderiv ℝ g x1 = fderiv ℝ S.f x1 - fderiv ℝ F x1 :=
      fderiv_sub (h1.slopes x1 (hKfar x1 hx1)) (hFd x1 hx1)
    rw [h10, sub_eq_zero] at h9
    rw [← round_grad (floorH_slope T hyp)]
    unfold gradient
    rw [h9]
  -- the second slopes are ordered
  have hF2 := round_second (floorH_near hxp) (floorH1_slope T hyp)
  have hfd : fderiv ℝ g =ᶠ[𝓝 x1] fun y => fderiv ℝ S.f y - fderiv ℝ F y := by
    filter_upwards [hnear] with y hy using fderiv_sub (h1.slopes y (hKfar y hy)) (hFd y hy)
  have hg2 : HasFDerivAt (fderiv ℝ g) (fderiv ℝ (fderiv ℝ S.f) x1 - fderiv ℝ (fderiv ℝ F) x1) x1 :=
    ((h1.second_slopes x1 (hKfar x1 hx1)).hasFDerivAt.sub hF2.differentiableAt.hasFDerivAt).congr_of_eventuallyEq hfd
  have hpos : ∀ v, 0 ≤ (fderiv ℝ (fderiv ℝ S.f) x1 - fderiv ℝ (fderiv ℝ F) x1) v v := fun v => by
    have h9 := lowest_second hloc hgd hg2.differentiableAt v
    rwa [hg2.fderiv] at h9
  have hlowx := (hlow x1 (hKfar x1 hx1) hT1x).le
  -- the slope of the floor is at most 1/2
  have hp : ‖∇ S.f x1‖ ≤ 1 / 2 := by
    have hk := floorH1_eq (T := T) hxp
    have hqT := Real.sqrt_pos.mpr hT0
    have hqr := Real.sqrt_pos.mpr hxp
    have hk0 : 0 < floorH1 T (‖x1‖ ^ 2) := by rw [hk]; positivity
    rw [hgrad, norm_smul, Real.norm_of_nonneg (by positivity)]
    have h9 : 2 * floorH1 T (‖x1‖ ^ 2) * ‖x1‖ = 2 / 5 * ((T * √T) / (‖x1‖ * √‖x1‖)) := by rw [hk]; field_simp
    rw [h9]
    have h10 : (T * √T) / (‖x1‖ * √‖x1‖) ≤ 1 := by
      rw [div_le_one (by positivity)]
      exact mul_le_mul hT1x.le (Real.sqrt_le_sqrt hT1x.le) hqT.le hxp.le
    linarith
  have hw := weighed (h8.positive x1 (hKfar x1 hx1) _ _ hf0 hlowx hp) hpos
  refine floor_bends h8 hT1 hT hx1 hf0 hlowx (hg1'.le.trans hfl) hgrad (hw.trans (le_of_eq ?_))
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  congr 1
  rw [← round_slope2 (floorH_near hxp) (floorH1_slope T hyp) i j]
  rfl

/-- **T5, in words:** for every far zone there is a length from which on no even slice passes below the floor; four times T out the floor
stands at 2/5 T. -/
theorem floor_holds (Z : Zone) : ∃ L, ∀ T, L ≤ T → ∀ S, H1 Z T S → H8 Z S → LowBeyond Z S T →
    (∀ x, T ≤ ‖x‖ → floor T x ≤ S.f x) ∧ ∀ x, ‖x‖ = 4 * T → 2 / 5 * T ≤ S.f x := by
  refine ⟨max (Z.R1 + 1) ((200 * Z.C) ^ 2), fun T hT S h1 h8 hlow => ?_⟩
  have hT1 : Z.R1 < T := by have := (le_max_left _ _).trans hT; linarith
  have hT0 : 0 < T := Z.R1_pos.trans hT1
  have key : ∀ x, T ≤ ‖x‖ → floor T x ≤ S.f x := fun x hx => above_floor h1 h8 hT1 ((le_max_right _ _).trans hT) hlow hx
  refine ⟨key, fun x hx => ?_⟩
  refine le_trans (le_of_eq ?_) (key x (by rw [hx]; linarith))
  rw [floor, hx, show T / (4 * T) = (1 / 2) ^ 2 by field_simp; norm_num, Real.sqrt_sq (by norm_num)]; ring

/-- **T6 with numbers.** Let `r` be a distance beyond which `om ≤ 1/120000` and with `r ≥ start Z (1/40000)`. Then there is no even slice of
far time `T ≥ 20 r`, `T ≥ (200 C)²`. -/
theorem none_later {r : ℝ} (hr : FarEnough Z r) (hT : 20 * r ≤ T) (hTC : (200 * Z.C) ^ 2 ≤ T) (S : Slice) : ¬ EvenEnough Z T S := by
  rintro ⟨h1, h2, h3, h4, h5, h6, h8⟩
  have hfar := hr.further (show r ≤ T / 20 by linarith)
  set r0 := T / 20 with hr0
  have hT0 : T = 20 * r0 := by rw [hr0]; ring
  have hr00 : 0 < r0 := Z.R1_pos.trans hfar.1
  have hT1 : Z.R1 < T := by linarith [hfar.1]
  have hpi := Real.pi_pos
  have hlow : ∀ x : Space, T ≤ ‖x‖ → S.f x < ‖x‖ / 2 := fun x hx => low_beyond h1 h2 h3 h4 h5 h6 hr (hT.trans hx)
  have hslow := slow_beyond h1 h2 h3 h4 h5 hfar.1 (show (0 : ℝ) < 1 / 40000 by norm_num) (by norm_num)
    (fun s hs => (hfar.2.1 s hs).trans (by norm_num)) hfar.2.2
  have h9 := hslow r0 (4 * T) le_rfl (by linarith)
  have key : ∀ w : Dir, 699 / 100 * r0 ≤ |S.f ((4 * T) • (w : Space)) - S.f (r0 • (w : Space))| := fun w => by
    have hw := dir_norm w
    have hn : ‖(4 * T) • (w : Space)‖ = 4 * T := ray_norm hw (by linarith)
    have h10 := above_floor h1 h8 hT1 hTC (fun x _ hx => hlow x hx.le) (x := (4 * T) • (w : Space)) (by rw [hn]; linarith)
    rw [floor, hn, show T / (4 * T) = (1 / 2) ^ 2 by rw [hT0]; field_simp; norm_num, Real.sqrt_sq (by norm_num)] at h10
    have h11 := h6 _ (ray_mem Z.R1_pos.le hw hfar.1)
    rw [ray_norm hw hr00.le] at h11
    have h12 := hfar.2.1 r0 le_rfl
    refine le_trans ?_ (le_abs_self _)
    nlinarith
  have h10 : ENNReal.ofReal (699 / 100 * r0) * ENNReal.ofReal (4 * Real.pi) ≤ ENNReal.ofReal (4 * Real.pi * (1 / 40000 * (4 * T - r0))) := by
    refine le_trans ?_ h9
    rw [← dirs_univ, ← lintegral_const]
    exact lintegral_mono fun w => ENNReal.ofReal_le_ofReal (key w)
  rw [← ENNReal.ofReal_mul (by positivity), ENNReal.ofReal_le_ofReal_iff (by rw [hT0]; nlinarith)] at h10
  rw [hT0] at h10
  nlinarith [mul_pos hpi hr00]

/-- **The theorem with what it really uses.** For a given far zone (`E`, `C`, `om`, `R1`) there is a finite time `T*` such that no even slice
reaches a far time `T ≥ T*`. Asked are H1, H2, H3, H6, H8, of H4 the second line, of H5 the first and the last, and H7 not at all. -/
theorem no_late_slice (Z : Zone) : ∃ Tstar : ℝ, ∀ T, Tstar ≤ T → ∀ S : Slice, ¬ EvenEnough Z T S := by
  obtain ⟨r, hr⟩ := exists_farEnough Z
  exact ⟨max (20 * r) ((200 * Z.C) ^ 2), fun T hT S => none_later hr ((le_max_left _ _).trans hT) ((le_max_right _ _).trans hT) S⟩

/-- **T6, the theorem.** For a given far zone under a last light (`E`, `C`, `δ`, `om`, `R1` given) there is a finite time `T*` such that no even
slice, as H1 to H8 have it, reaches a far time `T ≥ T*`. -/
theorem no_late_even_slice (Z : Zone) : ∃ Tstar : ℝ, ∀ T, Tstar ≤ T → ∀ S : Slice, ¬ EvenSlice Z T S := by
  obtain ⟨Tstar, h⟩ := no_late_slice Z
  exact ⟨Tstar, fun T hT S hS => h T hT S hS.enough⟩

/-- **T10, an explicit time.** `R` any distance beyond which `om ≤ 1/120000`, `R > R1`. Then no even slice reaches a far time beyond
the largest of `20 R`, `20 (110592 · 40000⁴ (E + (28 C)²))³` and `(200 C)²`. -/
theorem explicit_time (Z : Zone) {R : ℝ} (hR : Z.R1 < R) (hom : ∀ s, R ≤ s → Z.om s ≤ 1 / 120000) {T : ℝ} (h1 : 20 * R ≤ T)
    (h2 : 20 * (110592 * 40000 ^ 4 * (Z.E + (28 * Z.C) ^ 2)) ^ 3 ≤ T) (h3 : (200 * Z.C) ^ 2 ≤ T) (S : Slice) : ¬ EvenEnough Z T S := by
  have e : start Z (1 / 40000) = (110592 * 40000 ^ 4 * (Z.E + (28 * Z.C) ^ 2)) ^ 3 := by
    rw [start]; congr 1; ring
  refine none_later (r := max R (start Z (1 / 40000))) ⟨hR.trans_le (le_max_left _ _), fun s hs => hom s ((le_max_left _ _).trans hs), le_max_right _ _⟩
    ?_ h3 S
  rw [mul_max_of_nonneg _ _ (by norm_num), max_le_iff, e]
  exact ⟨h1, h2⟩

end

end LCC28
