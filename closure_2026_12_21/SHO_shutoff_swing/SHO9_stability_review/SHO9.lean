import Mathlib

/-!
SHO9. Final implications only. The physics input is the function
`Aang p p' x C = 2 ((p/x)(1-C) + p' C)` (C = cos^2 of the angle to the background pull),
derived in sho9a and sho9b. Nothing here certifies that derivation.
-/

namespace SHO9

open Set MeasureTheory Filter Topology

/-- Coefficient of the clock's gradient term; `P` is the pull, `D` its slope. -/
noncomputable def Aang (P D x C : ℝ) : ℝ := 2 * ((P / x) * (1 - C) + D * C)

/-- With `p = x (1 - mu)`, the slope of `p` is `1 - (x mu)'`. -/
theorem slope_of_pull {mu : ℝ → ℝ} {m x : ℝ} (h : HasDerivAt mu m x) :
    HasDerivAt (fun y => y * (1 - mu y)) (1 - (mu x + x * m)) x := by
  have := (hasDerivAt_id' x).mul (h.const_sub 1)
  exact this.congr_deriv (by ring)

/-- No bad direction at any angle: pull and slope are both nonnegative. -/
theorem health_gives_signs {P D x : ℝ} (hx : 0 < x)
    (h : ∀ C ∈ Icc (0 : ℝ) 1, 0 ≤ Aang P D x C) : 0 ≤ P ∧ 0 ≤ D := by
  have h0 := h 0 ⟨le_refl _, zero_le_one⟩
  have h1 := h 1 ⟨zero_le_one, le_refl _⟩
  simp only [Aang] at h0 h1
  constructor
  · have h2 : 0 ≤ P / x := by linarith
    have h3 : P / x * x = P := div_mul_cancel₀ P hx.ne'
    rw [← h3]; exact mul_nonneg h2 hx.le
  · linarith

/-- Health at every acceleration makes the pull non-decreasing. -/
theorem health_gives_monotone {p p' : ℝ → ℝ}
    (hd : ∀ x, 0 < x → HasDerivAt p (p' x) x)
    (h : ∀ x, 0 < x → ∀ C ∈ Icc (0 : ℝ) 1, 0 ≤ Aang (p x) (p' x) x C) :
    MonotoneOn p (Ioi 0) := by
  apply monotoneOn_of_deriv_nonneg (convex_Ioi 0)
  · exact fun x hx => (hd x hx).continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ioi] at hx
    exact (hd x hx).differentiableAt.differentiableWithinAt
  · intro x hx
    rw [interior_Ioi] at hx
    rw [(hd x hx).deriv]
    exact (health_gives_signs hx (h x hx)).2

/-- A non-decreasing pull that is positive somewhere has a divergent integral. -/
theorem integral_diverges {p : ℝ → ℝ} (hm : MonotoneOn p (Ioi 0))
    {x0 : ℝ} (hx0 : 0 < x0) (hp : 0 < p x0) :
    Tendsto (fun X => ∫ x in x0..X, p x) atTop atTop := by
  have hlin : Tendsto (fun X : ℝ => (X - x0) * p x0) atTop atTop :=
    (tendsto_atTop_add_const_right atTop (-x0) tendsto_id).atTop_mul_const hp
  apply tendsto_atTop_mono' atTop _ hlin
  filter_upwards [eventually_ge_atTop x0] with X hX
  have hsub : uIcc x0 X ⊆ Ioi 0 := by
    rw [uIcc_of_le hX]
    exact fun y hy => lt_of_lt_of_le hx0 hy.1
  have hi : IntervalIntegrable p volume x0 X := (hm.mono hsub).intervalIntegrable
  have hc : IntervalIntegrable (fun _ : ℝ => p x0) volume x0 X := intervalIntegrable_const
  have := intervalIntegral.integral_mono_on hX hc hi
    (fun y hy => hm hx0 (lt_of_lt_of_le hx0 hy.1) hy.1)
  simpa using this

/-- Healthy at every acceleration and finite total integral: no extra pull at all. -/
theorem healthy_and_finite_is_zero {p p' : ℝ → ℝ}
    (hd : ∀ x, 0 < x → HasDerivAt p (p' x) x)
    (h : ∀ x, 0 < x → ∀ C ∈ Icc (0 : ℝ) 1, 0 ≤ Aang (p x) (p' x) x C)
    (hfin : IntegrableOn p (Ioi 0)) : ∀ x, 0 < x → p x = 0 := by
  intro x0 hx0
  by_contra hne
  have hpos : 0 < p x0 :=
    lt_of_le_of_ne (health_gives_signs hx0 (h x0 hx0)).1 (Ne.symm hne)
  have hdiv := integral_diverges (health_gives_monotone hd h) hx0 hpos
  have hlim := intervalIntegral_tendsto_integral_Ioi x0
    (hfin.mono_set (Ioi_subset_Ioi hx0.le)) tendsto_id
  exact not_tendsto_nhds_of_tendsto_atTop hdiv _ hlim

/-- A falling positive pull: for either sign of the kinetic coefficient `Z` there are
angles at which the squared rate `(4/A - 2)/Z` lies below any bound. -/
theorem falling_pull_unbounded {P D x Z : ℝ} (hx : 0 < x) (hP : 0 < P) (hD : D < 0)
    (hZ : Z ≠ 0) (M : ℝ) :
    ∃ C ∈ Ioo (0 : ℝ) 1, Aang P D x C ≠ 0 ∧ (4 / Aang P D x C - 2) / Z < -M := by
  have hq : 0 < P / x := div_pos hP hx
  set q := P / x with hqdef
  have hs : 0 < q - D := by linarith
  -- any small value of A of either sign is reached inside (0,1)
  have key : ∀ e : ℝ, 2 * D < e → e < 2 * q →
      ∃ C ∈ Ioo (0 : ℝ) 1, Aang P D x C = e := by
    intro e h1 h2
    refine ⟨(q - e / 2) / (q - D), ⟨div_pos (by linarith) hs, ?_⟩, ?_⟩
    · rw [div_lt_one hs]; linarith
    · simp only [Aang, ← hqdef]
      field_simp
      ring
  set B := |Z| * (|M| + 1) + 2 with hB
  have hZa : 0 < |Z| := abs_pos.mpr hZ
  have hBpos : 0 < B := by positivity
  obtain ⟨d, hd0, hdq, hdD, hdB⟩ : ∃ d : ℝ, 0 < d ∧ d < 2 * q ∧ d < -(2 * D) ∧ d * B ≤ 4 := by
    refine ⟨min (min q (-D)) (4 / B), ?_, ?_, ?_, ?_⟩
    · exact lt_min (lt_min hq (by linarith)) (by positivity)
    · have := (min_le_left (min q (-D)) (4 / B)).trans (min_le_left _ _); linarith
    · have := (min_le_left (min q (-D)) (4 / B)).trans (min_le_right _ _); linarith
    · have := min_le_right (min q (-D)) (4 / B)
      calc _ ≤ 4 / B * B := mul_le_mul_of_nonneg_right this hBpos.le
        _ = 4 := div_mul_cancel₀ _ hBpos.ne'
  have h4 : B ≤ 4 / d := by rw [le_div_iff₀ hd0]; linarith
  have hM : -|M| ≤ -M := neg_le_neg (le_abs_self M)
  rcases lt_or_gt_of_ne hZ with hneg | hposZ
  · obtain ⟨C, hC, hA⟩ := key d (by linarith) hdq
    refine ⟨C, hC, by rw [hA]; exact hd0.ne', ?_⟩
    rw [hA, div_lt_iff_of_neg hneg]
    rw [abs_of_neg hneg] at hB
    nlinarith [le_abs_self M]
  · obtain ⟨C, hC, hA⟩ := key (-d) (by linarith) (by linarith)
    refine ⟨C, hC, by rw [hA]; exact neg_ne_zero.mpr hd0.ne', ?_⟩
    rw [hA, div_lt_iff₀ hposZ, div_neg]
    rw [abs_of_pos hposZ] at hB
    nlinarith [le_abs_self M]

/-- `beta+lambda = 0`, coupled to stable matter of squared frequency `w`: a negative clock
kinetic term `-k` with positive extra density `r` leaves a growing mode. -/
theorem matter_does_not_help {k r w g : ℝ} (hk : 0 < k) (hr : 0 < r) (hw : 0 < w)
    (hg : 0 ≤ g) : ∃ Om < 0, (k * Om + r) * (Om - w) + g * Om = 0 := by
  let f : ℝ → ℝ := fun Om => (k * Om + r) * (Om - w) + g * Om
  have hc : ContinuousOn f (Icc (-((r + g) / k)) 0) := by
    apply Continuous.continuousOn; fun_prop
  have hle : -((r + g) / k) ≤ 0 := neg_nonpos.mpr (by positivity)
  have h0 : f 0 < 0 := by simp only [f]; nlinarith [mul_pos hr hw]
  have h1 : 0 ≤ f (-((r + g) / k)) := by
    have e : k * (-((r + g) / k)) = -(r + g) := by field_simp
    have : f (-((r + g) / k)) = g * w := by
      simp only [f]; rw [e]; ring
    rw [this]; positivity
  obtain ⟨Om, hOm, hz⟩ := intermediate_value_Icc' hle hc ⟨h0.le, h1⟩
  refine ⟨Om, lt_of_le_of_ne hOm.2 ?_, hz⟩
  rintro rfl
  exact h0.ne hz

/-- Separate scalar: `gN = G f`, slope of `G` positive on the range, so the force rises. -/
theorem scalar_force_rises {G G' : ℝ → ℝ} (hd : ∀ f, 0 < f → HasDerivAt G (G' f) f)
    (hpos : ∀ f, 0 < f → 0 < G' f) {f1 f2 : ℝ} (h1 : 0 < f1) (h2 : 0 < f2)
    (hg : G f1 < G f2) : f1 < f2 := by
  have hm : StrictMonoOn G (Ioi 0) := by
    apply strictMonoOn_of_deriv_pos (convex_Ioi 0)
    · exact fun x hx => (hd x hx).continuousAt.continuousWithinAt
    · intro x hx
      rw [interior_Ioi] at hx
      rw [(hd x hx).deriv]; exact hpos x hx
  exact (hm.lt_iff_lt h1 h2).mp hg

#print axioms slope_of_pull
#print axioms health_gives_signs
#print axioms health_gives_monotone
#print axioms integral_diverges
#print axioms healthy_and_finite_is_zero
#print axioms falling_pull_unbounded
#print axioms matter_does_not_help
#print axioms scalar_force_rises

end SHO9
