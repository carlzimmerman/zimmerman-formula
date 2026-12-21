import Mathlib

/-!
# SHO19: what a mechanism that fixes kappa must break, and three regions where the constant is not free

Units: accelerations in a0, energies in a0^2/(8 pi G).  x total pull, y Newtonian pull, p = x - y extra pull,
W(x) = V + Int_0^x 2 (s - p s) ds energy function with the vacuum constant V, kappa^2 = 8 pi / V.
Lean certifies that conclusions follow from premises.  It does not certify the premises.
-/

open Set MeasureTheory Filter Topology intervalIntegral

noncomputable section
namespace SHO19

/-! ## 1. The central statement: a rescaling that respects every premise forbids a fixed kappa -/

/-- PREMISES: `P` = everything assumed about a theory; `D l` = a change of its parameters; `hinv`: D respects P;
`hk`: D multiplies kappa by l; one theory with kappa > 0 exists.  Then every kappa > 0 occurs. -/
theorem orbit_no_selection {T : Type*} (P : T → Prop) (kap : T → ℝ) (D : ℝ → T → T)
    (hinv : ∀ l > 0, ∀ t, P t → P (D l t)) (hk : ∀ l > 0, ∀ t, kap (D l t) = l * kap t)
    (t0 : T) (h0 : P t0) (hpos : 0 < kap t0) :
    ∀ k > 0, ∃ t, P t ∧ kap t = k := by
  intro k hk0
  have hl : 0 < k / kap t0 := div_pos hk0 hpos
  exact ⟨D (k / kap t0) t0, hinv _ hl _ h0, by rw [hk _ hl]; field_simp⟩

/-- The same as a necessary condition: premises that do fix kappa are broken by some rescaling. -/
theorem selection_breaks_orbit {T : Type*} (P : T → Prop) (kap : T → ℝ) (D : ℝ → T → T)
    (hk : ∀ l > 0, ∀ t, kap (D l t) = l * kap t) (t0 : T) (h0 : P t0) (k : ℝ) (hk0 : 0 < k)
    (hsel : ∀ t, P t → kap t = k) : ∃ l > 0, ¬ P (D l t0) := by
  by_contra h
  push Not at h
  have h1 := hsel _ (h 2 (by norm_num))
  rw [hk 2 (by norm_num), hsel _ h0] at h1
  linarith

/-- Zero mode.  Any energy function W can be shifted by a constant: every derivative (all static equations) is
unchanged and kappa^2 = 8 pi / W(0) takes any wanted value. -/
theorem zero_mode (W W' : ℝ → ℝ) (hW : ∀ x, HasDerivAt W (W' x) x) (k : ℝ) (hk : 0 < k) :
    ∃ C : ℝ, (∀ x, HasDerivAt (fun s => W s + C) (W' x) x) ∧ 0 < W 0 + C ∧
      k ^ 2 = 8 * Real.pi / (W 0 + C) := by
  refine ⟨8 * Real.pi / k ^ 2 - W 0, fun x => (hW x).add_const _, ?_, ?_⟩
  · have := Real.pi_pos
    have : 0 < 8 * Real.pi / k ^ 2 := by positivity
    linarith
  · have := Real.pi_pos
    have h : W 0 + (8 * Real.pi / k ^ 2 - W 0) = 8 * Real.pi / k ^ 2 := by ring
    rw [h]; field_simp

/-- pi count.  If kappa^2 is 8 pi (or any one odd power of pi) times a rational, kappa is never 1/2. -/
theorem one_pi_never_half (q : ℚ) (k : ℝ) (h : k ^ 2 = 8 * Real.pi * q) : k ≠ 1 / 2 := by
  intro hk
  rw [hk] at h
  have hq : (q : ℝ) ≠ 0 := by
    rintro h0; rw [h0] at h; norm_num at h
  apply irrational_pi
  refine ⟨1 / (32 * q), ?_⟩
  push_cast
  field_simp
  linarith

/-! ## 2. Region A: the law's own function drives the expansion, no constant

PREMISES: action R - 2J with J' = -(1 - mu), J(0) = 0, the same function on the expansion side; expansion scalar 3 w H^2,
u^2 = 3 w (c H/a0)^2.  Half of the time-time equation of an empty universe is then
  even continuation:  u^2/w + 2 Int_0^u p - 2 u p(u) = 0
  odd continuation:   u^2/w - 2 Int_0^u p + 2 u p(u) = 0
(derived in RESULT.md, checked in sho19.py). -/

/-- Odd continuation: a pull that never falls gives no expanding empty universe, for any strength w > 0. -/
theorem odd_no_self_acceleration (p : ℝ → ℝ) (w u : ℝ) (hw : 0 < w) (hu : 0 < u)
    (hmono : MonotoneOn p (Icc 0 u)) :
    0 < u ^ 2 / w - 2 * (∫ s in (0:ℝ)..u, p s) + 2 * u * p u := by
  have hint : IntervalIntegrable p volume 0 u := by
    apply MonotoneOn.intervalIntegrable; rwa [uIcc_of_le hu.le]
  have h1 : (∫ s in (0:ℝ)..u, p s) ≤ ∫ _s in (0:ℝ)..u, p u :=
    integral_mono_on hu.le hint intervalIntegrable_const
      (fun s hs => hmono hs (right_mem_Icc.2 hu.le) hs.2)
  rw [intervalIntegral.integral_const, smul_eq_mul, sub_zero] at h1
  have h2 : 0 < u ^ 2 / w := by positivity
  linarith

/-- Even continuation: if the Newtonian pull s - p(s) rises strictly (a static law that is well posed), there is no
expanding empty universe for any strength w <= 1. -/
theorem even_no_self_acceleration (p : ℝ → ℝ) (w u : ℝ) (hw : 0 < w) (hw1 : w ≤ 1) (hu : 0 < u)
    (hc : ContinuousOn p (Icc 0 u)) (hmono : StrictMonoOn (fun s => s - p s) (Icc 0 u)) :
    0 < u ^ 2 / w + 2 * (∫ s in (0:ℝ)..u, p s) - 2 * u * p u := by
  have hcy : ContinuousOn (fun s => s - p s) (Icc 0 u) := continuousOn_id.sub hc
  have h1 : (∫ s in (0:ℝ)..u, (s - p s)) < ∫ _s in (0:ℝ)..u, (u - p u) := by
    apply integral_lt_integral_of_continuousOn_of_le_of_exists_lt hu hcy continuousOn_const
    · intro s hs
      exact hmono.monotoneOn (Ioc_subset_Icc_self hs) (right_mem_Icc.2 hu.le) hs.2
    · exact ⟨0, left_mem_Icc.2 hu.le, hmono (left_mem_Icc.2 hu.le) (right_mem_Icc.2 hu.le) hu⟩
  have hint : IntervalIntegrable p volume 0 u := by
    apply ContinuousOn.intervalIntegrable; rwa [uIcc_of_le hu.le]
  rw [integral_sub intervalIntegrable_id hint, intervalIntegral.integral_const, smul_eq_mul, sub_zero] at h1
  have hid : (∫ s in (0:ℝ)..u, s) = u ^ 2 / 2 := by rw [integral_id]; ring
  rw [hid] at h1
  have h2 : u ^ 2 ≤ u ^ 2 / w := by
    rw [le_div_iff₀ hw]; nlinarith [sq_nonneg u]
  nlinarith

/-! ## 3. Region B: a symmetry that exchanges the vacuum constant with the Newtonian term -/

/-- PREMISE: the energy function is unchanged by x -> b/x with the weight that keeps Newton's x^2. -/
def Inversion (W : ℝ → ℝ) (b : ℝ) : Prop := ∀ x > 0, W x = x ^ 2 / b * W (b / x)

lemma tendsto_div_zero (b : ℝ) (hb : 0 < b) : Tendsto (fun x : ℝ => b / x) atTop (𝓝[>] 0) := by
  apply tendsto_nhdsWithin_iff.2
  exact ⟨tendsto_const_nhds.div_atTop tendsto_id,
    (eventually_gt_atTop 0).mono fun x hx => div_pos hb hx⟩

/-- With Newton at strong field, the vacuum constant is fixed by the symmetry: V = b. -/
theorem inversion_fixes_vacuum (W : ℝ → ℝ) (b V : ℝ) (hb : 0 < b) (hI : Inversion W b)
    (h0 : Tendsto W (𝓝[>] 0) (𝓝 V)) (hN : Tendsto (fun x => W x / x ^ 2) atTop (𝓝 1)) : V = b := by
  have h1 : Tendsto (fun x => W (b / x) / b) atTop (𝓝 (V / b)) :=
    (h0.comp (tendsto_div_zero b hb)).div_const b
  have h2 : (fun x => W x / x ^ 2) =ᶠ[atTop] fun x => W (b / x) / b := by
    filter_upwards [eventually_gt_atTop 0] with x hx
    rw [hI x hx]; field_simp
  have h3 := tendsto_nhds_unique (hN.congr' h2) h1
  field_simp at h3
  linarith

/-- The symmetry also removes the level pull: if W has no linear term at zero field, W - x^2 has none at strong field. -/
theorem inversion_no_level_pull (W : ℝ → ℝ) (b : ℝ) (hb : 0 < b) (hI : Inversion W b)
    (h0 : Tendsto (fun x => (W x - b) / x) (𝓝[>] 0) (𝓝 0)) :
    Tendsto (fun x => (W x - x ^ 2) / x) atTop (𝓝 0) := by
  refine (h0.comp (tendsto_div_zero b hb)).congr' ?_
  filter_upwards [eventually_gt_atTop 0] with x hx
  simp only [Function.comp]
  rw [hI x hx]; field_simp

/-- Hence no healthy single carrier: if the extra pull p >= 0 never falls, the symmetry leaves no extra pull at all. -/
theorem inversion_excludes_rising_pull (W p : ℝ → ℝ) (b : ℝ) (hb : 0 < b) (hI : Inversion W b)
    (hW : ∀ x > 0, W x = b + x ^ 2 - 2 * ∫ s in (0:ℝ)..x, p s)
    (hp : ∀ x, 0 ≤ p x) (hmono : Monotone p)
    (h0 : Tendsto (fun x => (W x - b) / x) (𝓝[>] 0) (𝓝 0)) : ∀ x, p x = 0 := by
  intro x1
  by_contra hne
  have hpos : 0 < p x1 := lt_of_le_of_ne (hp x1) (Ne.symm hne)
  set x0 := max x1 1 with hx0
  have hx0p : 0 < x0 := lt_of_lt_of_le one_pos (le_max_right _ _)
  have hp0 : 0 < p x0 := lt_of_lt_of_le hpos (hmono (le_max_left _ _))
  have hlim := inversion_no_level_pull W b hb hI h0
  have hB : Tendsto (fun x : ℝ => b / x) atTop (𝓝 0) := tendsto_const_nhds.div_atTop tendsto_id
  have ev1 := hlim.eventually (lt_mem_nhds (show -(p x0 / 2) < 0 by linarith))
  have ev2 := hB.eventually (gt_mem_nhds (show (0:ℝ) < p x0 / 4 by linarith))
  obtain ⟨x, h1, h2, h3⟩ := (ev1.and (ev2.and (eventually_ge_atTop (2 * x0)))).exists
  have hx : 0 < x := by linarith
  have hsplit : (∫ s in (0:ℝ)..x, p s) = (∫ s in (0:ℝ)..x0, p s) + ∫ s in x0..x, p s :=
    (integral_add_adjacent_intervals hmono.intervalIntegrable hmono.intervalIntegrable).symm
  have hA : 0 ≤ ∫ s in (0:ℝ)..x0, p s := integral_nonneg hx0p.le fun s _ => hp s
  have hC : (x - x0) * p x0 ≤ ∫ s in x0..x, p s := by
    have := integral_mono_on (μ := volume) (a := x0) (b := x) (f := fun _ => p x0) (g := p) (by linarith)
      intervalIntegrable_const hmono.intervalIntegrable (fun s hs => hmono hs.1)
    rwa [intervalIntegral.integral_const, smul_eq_mul] at this
  rw [hW x hx, lt_div_iff₀ hx] at h1
  rw [div_lt_iff₀ hx] at h2
  nlinarith [mul_le_mul_of_nonneg_right h3 hp0.le]

/-- With the adopted law mu = x/(1+x) below the self-dual point s, "no corner at s" (s W'(s) = W(s)) has no solution. -/
theorem adopted_no_self_dual_point (s : ℝ) (hs : 0 < s) :
    s ^ 2 + (s ^ 2 - 2 * s + 2 * Real.log (1 + s)) ≠ 2 * s ^ 2 * (s / (1 + s)) := by
  intro h
  have h1 : (0:ℝ) < 1 + s := by linarith
  have h2 : Real.log ((1 + s)⁻¹) < (1 + s)⁻¹ - 1 :=
    Real.log_lt_sub_one_of_pos (by positivity) (by intro h; field_simp at h; linarith)
  rw [Real.log_inv] at h2
  have h3 : 2 * s ^ 2 * (s / (1 + s)) = 2 * s ^ 2 - 2 * s + 2 * (1 - (1 + s)⁻¹) := by
    field_simp; ring
  linarith

/-- On the source side the symmetry needs 2 Int_0^s x dy = s^2.  Any boost x > y forbids it. -/
theorem source_side_no_solution (x : ℝ → ℝ) (s : ℝ) (hs : 0 < s) (hc : ContinuousOn x (Icc 0 s))
    (hboost : ∀ y ∈ Ioc 0 s, y < x y) : 2 * (∫ y in (0:ℝ)..s, x y) ≠ s ^ 2 := by
  have h1 : (∫ y in (0:ℝ)..s, y) < ∫ y in (0:ℝ)..s, x y :=
    integral_lt_integral_of_continuousOn_of_le_of_exists_lt hs continuousOn_id hc
      (fun y hy => (hboost y hy).le) ⟨s, right_mem_Icc.2 hs.le, hboost s ⟨hs, le_refl s⟩⟩
  rw [integral_id] at h1
  intro h
  nlinarith

/-! ## 4. Region D: action linear in the lapse, no lapse gradient -/

/-- PREMISE: varying the lapse gives f(R3) = 0 outside bodies, with f one-to-one.  Then R3 is one constant there:
the space knows nothing of an acceleration scale. -/
theorem lapse_linear_no_law {X : Type*} (f : ℝ → ℝ) (hf : Function.Injective f) (R3 : X → ℝ)
    (hout : ∀ x, f (R3 x) = 0) : ∀ x y, R3 x = R3 y := by
  intro x y
  exact hf ((hout x).trans (hout y).symm)


/-! ## Wrong twins: every one must fail -/

theorem orbit_no_selection_BAD {T : Type*} (P : T → Prop) (kap : T → ℝ) (D : ℝ → T → T)
    (hinv : ∀ l > 0, ∀ t, P t → P (D l t)) (hk : ∀ l > 0, ∀ t, kap (D l t) = kap t)
    (t0 : T) (h0 : P t0) (hpos : 0 < kap t0) :
    ∀ k > 0, ∃ t, P t ∧ kap t = k := by
  intro k hk0
  have hl : 0 < k / kap t0 := div_pos hk0 hpos
  exact ⟨D (k / kap t0) t0, hinv _ hl _ h0, by rw [hk _ hl]; field_simp⟩

theorem selection_breaks_orbit_BAD {T : Type*} (P : T → Prop) (kap : T → ℝ) (D : ℝ → T → T)
    (hk : ∀ l > 0, ∀ t, kap (D l t) = kap t) (t0 : T) (h0 : P t0) (k : ℝ) (hk0 : 0 < k)
    (hsel : ∀ t, P t → kap t = k) : ∃ l > 0, ¬ P (D l t0) := by
  by_contra h
  push Not at h
  have h1 := hsel _ (h 2 (by norm_num))
  rw [hk 2 (by norm_num), hsel _ h0] at h1
  linarith

theorem zero_mode_BAD (W W' : ℝ → ℝ) (hW : ∀ x, HasDerivAt W (W' x) x) (k : ℝ) (hk : 0 < k) :
    ∃ C : ℝ, (∀ x, HasDerivAt (fun s => W s + C) (W' x + C) x) ∧ 0 < W 0 + C ∧
      k ^ 2 = 8 * Real.pi / (W 0 + C) := by
  refine ⟨8 * Real.pi / k ^ 2 - W 0, fun x => (hW x).add_const _, ?_, ?_⟩
  · have := Real.pi_pos
    have : 0 < 8 * Real.pi / k ^ 2 := by positivity
    linarith
  · have := Real.pi_pos
    have h : W 0 + (8 * Real.pi / k ^ 2 - W 0) = 8 * Real.pi / k ^ 2 := by ring
    rw [h]; field_simp

theorem one_pi_never_half_BAD (q : ℚ) (k : ℝ) (h : k ^ 2 = 8 * q) : k ≠ 1 / 2 := by
  intro hk
  rw [hk] at h
  have hq : (q : ℝ) ≠ 0 := by
    rintro h0; rw [h0] at h; norm_num at h
  apply irrational_pi
  refine ⟨1 / (32 * q), ?_⟩
  push_cast
  field_simp
  linarith

theorem odd_no_self_acceleration_BAD (p : ℝ → ℝ) (w u : ℝ) (hw : 0 < w) (hu : 0 < u)
    (hmono : AntitoneOn p (Icc 0 u)) :
    0 < u ^ 2 / w - 2 * (∫ s in (0:ℝ)..u, p s) + 2 * u * p u := by
  have hint : IntervalIntegrable p volume 0 u := by
    apply MonotoneOn.intervalIntegrable; rwa [uIcc_of_le hu.le]
  have h1 : (∫ s in (0:ℝ)..u, p s) ≤ ∫ _s in (0:ℝ)..u, p u :=
    integral_mono_on hu.le hint intervalIntegrable_const
      (fun s hs => hmono hs (right_mem_Icc.2 hu.le) hs.2)
  rw [intervalIntegral.integral_const, smul_eq_mul, sub_zero] at h1
  have h2 : 0 < u ^ 2 / w := by positivity
  linarith

theorem even_no_self_acceleration_BAD (p : ℝ → ℝ) (w u : ℝ) (hw : 0 < w) (hw1 : w ≤ 3) (hu : 0 < u)
    (hc : ContinuousOn p (Icc 0 u)) (hmono : StrictMonoOn (fun s => s - p s) (Icc 0 u)) :
    0 < u ^ 2 / w + 2 * (∫ s in (0:ℝ)..u, p s) - 2 * u * p u := by
  have hcy : ContinuousOn (fun s => s - p s) (Icc 0 u) := continuousOn_id.sub hc
  have h1 : (∫ s in (0:ℝ)..u, (s - p s)) < ∫ _s in (0:ℝ)..u, (u - p u) := by
    apply integral_lt_integral_of_continuousOn_of_le_of_exists_lt hu hcy continuousOn_const
    · intro s hs
      exact hmono.monotoneOn (Ioc_subset_Icc_self hs) (right_mem_Icc.2 hu.le) hs.2
    · exact ⟨0, left_mem_Icc.2 hu.le, hmono (left_mem_Icc.2 hu.le) (right_mem_Icc.2 hu.le) hu⟩
  have hint : IntervalIntegrable p volume 0 u := by
    apply ContinuousOn.intervalIntegrable; rwa [uIcc_of_le hu.le]
  rw [integral_sub intervalIntegrable_id hint, intervalIntegral.integral_const, smul_eq_mul, sub_zero] at h1
  have hid : (∫ s in (0:ℝ)..u, s) = u ^ 2 / 2 := by rw [integral_id]; ring
  rw [hid] at h1
  have h2 : u ^ 2 ≤ u ^ 2 / w := by
    rw [le_div_iff₀ hw]; nlinarith [sq_nonneg u]
  nlinarith

theorem inversion_fixes_vacuum_BAD (W : ℝ → ℝ) (b V : ℝ) (hb : 0 < b) (hI : Inversion W b)
    (h0 : Tendsto W (𝓝[>] 0) (𝓝 V)) (hN : Tendsto (fun x => W x / x ^ 2) atTop (𝓝 1)) : V = 2 * b := by
  have h1 : Tendsto (fun x => W (b / x) / b) atTop (𝓝 (V / b)) :=
    (h0.comp (tendsto_div_zero b hb)).div_const b
  have h2 : (fun x => W x / x ^ 2) =ᶠ[atTop] fun x => W (b / x) / b := by
    filter_upwards [eventually_gt_atTop 0] with x hx
    rw [hI x hx]; field_simp
  have h3 := tendsto_nhds_unique (hN.congr' h2) h1
  field_simp at h3
  linarith

theorem inversion_no_level_pull_BAD (W : ℝ → ℝ) (b : ℝ) (hb : 0 < b) (hI : Inversion W b)
    (h0 : Tendsto (fun x => (W x - b) / x) (𝓝[>] 0) (𝓝 0)) :
    Tendsto (fun x => (W x - x ^ 2) / x) atTop (𝓝 1) := by
  refine (h0.comp (tendsto_div_zero b hb)).congr' ?_
  filter_upwards [eventually_gt_atTop 0] with x hx
  simp only [Function.comp]
  rw [hI x hx]; field_simp

theorem inversion_excludes_rising_pull_BAD (W p : ℝ → ℝ) (b : ℝ) (hb : 0 < b) (hI : Inversion W b)
    (hW : ∀ x > 0, W x = b + x ^ 2 - 2 * ∫ s in (0:ℝ)..x, p s)
    (hp : ∀ x, 0 ≤ p x) (hmono : Antitone p)
    (h0 : Tendsto (fun x => (W x - b) / x) (𝓝[>] 0) (𝓝 0)) : ∀ x, p x = 0 := by
  intro x1
  by_contra hne
  have hpos : 0 < p x1 := lt_of_le_of_ne (hp x1) (Ne.symm hne)
  set x0 := max x1 1 with hx0
  have hx0p : 0 < x0 := lt_of_lt_of_le one_pos (le_max_right _ _)
  have hp0 : 0 < p x0 := lt_of_lt_of_le hpos (hmono (le_max_left _ _))
  have hlim := inversion_no_level_pull W b hb hI h0
  have hB : Tendsto (fun x : ℝ => b / x) atTop (𝓝 0) := tendsto_const_nhds.div_atTop tendsto_id
  have ev1 := hlim.eventually (lt_mem_nhds (show -(p x0 / 2) < 0 by linarith))
  have ev2 := hB.eventually (gt_mem_nhds (show (0:ℝ) < p x0 / 4 by linarith))
  obtain ⟨x, h1, h2, h3⟩ := (ev1.and (ev2.and (eventually_ge_atTop (2 * x0)))).exists
  have hx : 0 < x := by linarith
  have hsplit : (∫ s in (0:ℝ)..x, p s) = (∫ s in (0:ℝ)..x0, p s) + ∫ s in x0..x, p s :=
    (integral_add_adjacent_intervals hmono.intervalIntegrable hmono.intervalIntegrable).symm
  have hA : 0 ≤ ∫ s in (0:ℝ)..x0, p s := integral_nonneg hx0p.le fun s _ => hp s
  have hC : (x - x0) * p x0 ≤ ∫ s in x0..x, p s := by
    have := integral_mono_on (μ := volume) (a := x0) (b := x) (f := fun _ => p x0) (g := p) (by linarith)
      intervalIntegrable_const hmono.intervalIntegrable (fun s hs => hmono hs.1)
    rwa [intervalIntegral.integral_const, smul_eq_mul] at this
  rw [hW x hx, lt_div_iff₀ hx] at h1
  rw [div_lt_iff₀ hx] at h2
  nlinarith [mul_le_mul_of_nonneg_right h3 hp0.le]

theorem adopted_no_self_dual_point_BAD (s : ℝ) (hs : 0 < s) :
    s ^ 2 + (s ^ 2 - 2 * s + Real.log (1 + s)) ≠ 2 * s ^ 2 * (s / (1 + s)) := by
  intro h
  have h1 : (0:ℝ) < 1 + s := by linarith
  have h2 : Real.log ((1 + s)⁻¹) < (1 + s)⁻¹ - 1 :=
    Real.log_lt_sub_one_of_pos (by positivity) (by intro h; field_simp at h; linarith)
  rw [Real.log_inv] at h2
  have h3 : 2 * s ^ 2 * (s / (1 + s)) = 2 * s ^ 2 - 2 * s + 2 * (1 - (1 + s)⁻¹) := by
    field_simp; ring
  linarith

theorem source_side_no_solution_BAD (x : ℝ → ℝ) (s : ℝ) (hs : 0 < s) (hc : ContinuousOn x (Icc 0 s))
    (hboost : ∀ y ∈ Ioc 0 s, x y < y) : 2 * (∫ y in (0:ℝ)..s, x y) ≠ s ^ 2 := by
  have h1 : (∫ y in (0:ℝ)..s, y) < ∫ y in (0:ℝ)..s, x y :=
    integral_lt_integral_of_continuousOn_of_le_of_exists_lt hs continuousOn_id hc
      (fun y hy => (hboost y hy).le) ⟨s, right_mem_Icc.2 hs.le, hboost s ⟨hs, le_refl s⟩⟩
  rw [integral_id] at h1
  intro h
  nlinarith

theorem lapse_linear_no_law_BAD {X : Type*} (f : ℝ → ℝ) (hf : Function.Surjective f) (R3 : X → ℝ)
    (hout : ∀ x, f (R3 x) = 0) : ∀ x y, R3 x = R3 y := by
  intro x y
  exact hf ((hout x).trans (hout y).symm)

end SHO19
