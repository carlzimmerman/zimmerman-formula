import LCC28_Needed

/-!
# LCC28, part 16, extra: where H3 and H4 come from (T9)

H3 and H4 are not free guesses. They follow point by point from special relativity's form, the product rule and a far zone that is nearly flat.
At an event of the slice let `V` be the observer of the far frame and `n` the slice's own. Then `ga = -⟨V, n⟩`, the part of `V` along the
slice has the length `√(ga² - 1)`, and along a step `X` on the slice `d ga = -K(X, V_along) - ⟨dV, n⟩`.
Vectors along a ray are taken as carried by the space-time itself (parallel transport), so that its slope along the ray is the plain slope.
Information only; adopts nothing; moves no gate word.
-/

open Filter Topology Set
open scoped InnerProductSpace

namespace LCC28

noncomputable section

variable {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℝ F]

/-- special relativity's form for two steps, each a step in time and a step in place -/
def lor (X Y : ℝ × F) : ℝ := ⟪X.2, Y.2⟫_ℝ - X.1 * Y.1

/-- the form is symmetric -/
theorem lor_comm (X Y : ℝ × F) : lor X Y = lor Y X := by rw [lor, lor, real_inner_comm, mul_comm]

/-- the form is linear in its first place -/
theorem lor_sub_smul (X Y W : ℝ × F) (c : ℝ) : lor (X - c • Y) W = lor X W - c * lor Y W := by
  simp only [lor, Prod.fst_sub, Prod.snd_sub, Prod.smul_fst, Prod.smul_snd, inner_sub_left, real_inner_smul_left, smul_eq_mul]; ring

/-- the form is linear in its second place -/
theorem lor_sub_smul_right (W X Y : ℝ × F) (c : ℝ) : lor W (X - c • Y) = lor W X - c * lor W Y := by
  rw [lor_comm, lor_sub_smul, lor_comm X, lor_comm Y]

/-- **the product rule** for that form -/
theorem lor_slope {a b : ℝ → ℝ × F} {a' b' : ℝ × F} {r : ℝ} (ha : HasDerivAt a a' r) (hb : HasDerivAt b b' r) :
    HasDerivAt (fun s => lor (a s) (b s)) (lor a' (b r) + lor (a r) b') r := by
  have a1 : HasDerivAt (fun s => (a s).1) a'.1 r := (ContinuousLinearMap.fst ℝ ℝ F).hasFDerivAt.comp_hasDerivAt r ha
  have a2 : HasDerivAt (fun s => (a s).2) a'.2 r := (ContinuousLinearMap.snd ℝ ℝ F).hasFDerivAt.comp_hasDerivAt r ha
  have b1 : HasDerivAt (fun s => (b s).1) b'.1 r := (ContinuousLinearMap.fst ℝ ℝ F).hasFDerivAt.comp_hasDerivAt r hb
  have b2 : HasDerivAt (fun s => (b s).2) b'.2 r := (ContinuousLinearMap.snd ℝ ℝ F).hasFDerivAt.comp_hasDerivAt r hb
  refine ((a2.inner ℝ b2).sub (a1.mul b1)).congr_deriv ?_
  simp only [lor]; ring

/-- **the size of the bending,** `ka² = Σ K_ij²` over three directions at right angles on the slice, bounds the bending on any two steps -/
theorem bending_size (K : Fin 3 → Fin 3 → ℝ) (X Y : Fin 3 → ℝ) :
    |∑ i, ∑ j, K i j * (X i * Y j)| ≤ √(∑ i, ∑ j, K i j ^ 2) * √(∑ i, X i ^ 2) * √(∑ j, Y j ^ 2) := by
  rw [← Real.sqrt_mul (by positivity), ← Real.sqrt_mul (by positivity)]
  refine Real.abs_le_sqrt ?_
  have h1 := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset (Fin 3 × Fin 3)) (fun p => K p.1 p.2) (fun p => X p.1 * Y p.2)
  simp only [Fintype.sum_prod_type] at h1
  refine h1.trans (le_of_eq ?_)
  rw [mul_assoc, Finset.sum_mul_sum (s := Finset.univ) (t := Finset.univ) (f := fun i => X i ^ 2)]
  simp only [mul_pow]

/-- **The slice seen at its event over `r • w`.** `V`, `n` along the ray; their slopes `V'`, `n'`; one step outward on the slice, `X`. The far
zone is nearly flat, so `X` has the time part `df/dr` and a place part of length one, but for `om/2`. The bending is `K(X, Y) = ⟨n', Y⟩`, its
size `ka`. The unsteadiness `N` is the largest slope of `V` on a step of length one. -/
structure Seen (F : Type*) [NormedAddCommGroup F] [InnerProductSpace ℝ F] (Z : Zone) (S : Slice) (w : Space) (r : ℝ) where
  V : ℝ → ℝ × F
  n : ℝ → ℝ × F
  V' : ℝ × F
  n' : ℝ × F
  X : ℝ × F
  V_slope : HasDerivAt V V' r
  n_slope : HasDerivAt n n' r
  V_unit : ∀ᶠ s in 𝓝 r, lor (V s) (V s) = -1
  n_unit : ∀ᶠ s in 𝓝 r, lor (n s) (n s) = -1
  here : V r = (1, 0)
  lean : ∀ᶠ s in 𝓝 r, S.ga (s • w) = -lor (V s) (n s)
  future : 0 < S.ga (r • w)
  on_slice : lor X (n r) = 0
  time_step : |X.1 - deriv (ray S.f w) r| ≤ Z.om r / 2
  place_step : |‖X.2‖ - 1| ≤ Z.om r / 2
  v_step : |deriv (ray S.v w) r| ≤ S.nu (r • w) * √(lor X X)
  bending : ∀ Y, lor Y (n r) = 0 → |lor n' Y| ≤ S.ka (r • w) * √(lor X X) * √(lor Y Y)
  unsteady : ‖V'.2‖ ≤ S.N (r • w) * √(X.1 ^ 2 + ‖X.2‖ ^ 2)

namespace Seen

variable {Z : Zone} {S : Slice} {w : Space} {r : ℝ}

/-- the part of the slice's observer that the far frame sees moving has the length `√(ga² - 1)` -/
theorem moving (h : Seen F Z S w r) : (h.n r).1 = S.ga (r • w) ∧ ‖(h.n r).2‖ = √(S.ga (r • w) ^ 2 - 1) ∧ 1 ≤ S.ga (r • w) := by
  have h1 : (h.n r).1 = S.ga (r • w) := by rw [h.lean.self_of_nhds, h.here, lor]; simp
  have h2 := h.n_unit.self_of_nhds
  rw [lor, real_inner_self_eq_norm_sq, h1] at h2
  have h3 : ‖(h.n r).2‖ ^ 2 = S.ga (r • w) ^ 2 - 1 := by linarith
  refine ⟨h1, by rw [← h3, Real.sqrt_sq (norm_nonneg _)], ?_⟩
  nlinarith [h.future, sq_nonneg ‖(h.n r).2‖]

/-- **a small lean is a small slope:** the time part of a step on the slice is at most `√(1 - 1/ga²)` of its place part -/
theorem slope (h : Seen F Z S w r) : |h.X.1| ≤ ‖h.X.2‖ * √(1 - 1 / S.ga (r • w) ^ 2) := by
  obtain ⟨h1, h2, h3⟩ := h.moving
  have hg := h.future
  have h4 := h.on_slice
  rw [lor, h1, sub_eq_zero] at h4
  have h5 : |h.X.1| * S.ga (r • w) ≤ ‖h.X.2‖ * √(S.ga (r • w) ^ 2 - 1) := by
    calc |h.X.1| * S.ga (r • w) = |h.X.1 * S.ga (r • w)| := by rw [abs_mul, abs_of_pos hg]
      _ ≤ _ := by rw [← h4, ← h2]; exact abs_real_inner_le_norm _ _
  have h6 : √(S.ga (r • w) ^ 2 - 1) = S.ga (r • w) * √(1 - 1 / S.ga (r • w) ^ 2) := by
    rw [← Real.sqrt_sq hg.le, ← Real.sqrt_mul (by positivity), Real.sqrt_sq hg.le]; congr 1; field_simp
  rw [h6] at h5
  refine le_of_mul_le_mul_right ?_ hg
  linarith

/-- the place part of the step is at most 1 + om/2 -/
theorem place_le (h : Seen F Z S w r) : ‖h.X.2‖ ≤ 1 + Z.om r / 2 := by linarith [(abs_le.mp h.place_step).2]

/-- the root in H4 is at most 1 -/
theorem root_le_one (g : ℝ) : √(1 - 1 / g ^ 2) ≤ 1 := by
  rw [Real.sqrt_le_one]; have : 0 ≤ 1 / g ^ 2 := by positivity
  linarith

/-- the time part of the step is at most its place part: the slice is spacelike -/
theorem time_le (h : Seen F Z S w r) : |h.X.1| ≤ ‖h.X.2‖ :=
  h.slope.trans (mul_le_of_le_one_right (norm_nonneg _) (root_le_one _))

/-- the slice's own length of the step is at most its place part -/
theorem own_length (h : Seen F Z S w r) : √(lor h.X h.X) ≤ ‖h.X.2‖ := by
  refine Real.sqrt_le_iff.mpr ⟨norm_nonneg _, ?_⟩
  rw [lor, real_inner_self_eq_norm_sq]; nlinarith [mul_self_nonneg h.X.1]

/-- **the lean changes by bending and by an unsteady frame only,** each times `√(ga² - 1)` -/
theorem lean_rate (h : Seen F Z S w r) (hka : 0 ≤ S.ka (r • w)) (hN : 0 ≤ S.N (r • w)) :
    DifferentiableAt ℝ (ray S.ga w) r ∧
    |deriv (ray S.ga w) r| ≤ √(S.ga (r • w) ^ 2 - 1) * ((1 + Z.om r / 2) * (S.ka (r • w) + √2 * S.N (r • w))) := by
  obtain ⟨h1, h2, h3⟩ := h.moving
  set g := S.ga (r • w) with hg
  have hlean0 : lor (h.V r) (h.n r) = -g := by rw [hg, h.lean.self_of_nhds, neg_neg]
  -- a unit vector does not change along itself
  have hV : lor h.V' (h.V r) = 0 := by
    have e1 := lor_slope h.V_slope h.V_slope
    have e2 : HasDerivAt (fun s => lor (h.V s) (h.V s)) 0 r := (hasDerivAt_const r (-1 : ℝ)).congr_of_eventuallyEq h.V_unit
    have e3 := e1.unique e2
    rw [lor_comm (h.V r)] at e3; linarith
  have hn : lor h.n' (h.n r) = 0 := by
    have e1 := lor_slope h.n_slope h.n_slope
    have e2 : HasDerivAt (fun s => lor (h.n s) (h.n s)) 0 r := (hasDerivAt_const r (-1 : ℝ)).congr_of_eventuallyEq h.n_unit
    have e3 := e1.unique e2
    rw [lor_comm (h.n r)] at e3; linarith
  -- the product rule for the lean
  have hd : HasDerivAt (ray S.ga w) (-(lor h.V' (h.n r) + lor (h.V r) h.n')) r :=
    ((lor_slope h.V_slope h.n_slope).neg).congr_of_eventuallyEq h.lean
  refine ⟨hd.differentiableAt, ?_⟩
  rw [hd.deriv, abs_neg]
  -- the far observer's part along the slice
  set P : ℝ × F := h.V r - g • h.n r with hP
  have hnn := h.n_unit.self_of_nhds
  have hVV := h.V_unit.self_of_nhds
  have hP1 : lor P (h.n r) = 0 := by rw [hP, lor_sub_smul, hlean0, hnn]; ring
  have hP2 : lor P P = g ^ 2 - 1 := by
    rw [hP, lor_sub_smul_right, ← hP, hP1, hP, lor_sub_smul, hVV, lor_comm (h.n r), hlean0]; ring
  have hP3 : lor (h.V r) h.n' = lor h.n' P := by rw [hP, lor_sub_smul_right, hn, lor_comm]; ring
  have hg1 : 0 ≤ g ^ 2 - 1 := by nlinarith
  have hsq := Real.sqrt_nonneg (g ^ 2 - 1)
  have hX := h.place_le
  have ho := Z.om_nonneg r
  have b1 : |lor (h.V r) h.n'| ≤ S.ka (r • w) * (1 + Z.om r / 2) * √(g ^ 2 - 1) := by
    rw [hP3, ← hP2]
    refine (h.bending P hP1).trans ?_
    gcongr
    exact h.own_length.trans hX
  have b2 : |lor h.V' (h.n r)| ≤ S.N (r • w) * (√2 * (1 + Z.om r / 2)) * √(g ^ 2 - 1) := by
    have e1 : lor h.V' (h.n r) = ⟪h.V'.2, (h.n r).2⟫_ℝ := by
      have : h.V'.1 = 0 := by rw [h.here, lor] at hV; simpa using hV
      rw [lor, this]; ring
    have e2 : √(h.X.1 ^ 2 + ‖h.X.2‖ ^ 2) ≤ √2 * (1 + Z.om r / 2) := by
      refine Real.sqrt_le_iff.mpr ⟨by positivity, ?_⟩
      rw [mul_pow, Real.sq_sqrt (by norm_num)]
      have e3 : h.X.1 ^ 2 ≤ ‖h.X.2‖ ^ 2 := by rw [← sq_abs]; gcongr; exact h.time_le
      have e4 : ‖h.X.2‖ ^ 2 ≤ (1 + Z.om r / 2) ^ 2 := by gcongr
      linarith
    rw [e1, ← h2]
    refine (abs_real_inner_le_norm _ _).trans ?_
    gcongr
    exact h.unsteady.trans (by gcongr)
  refine (abs_add_le _ _).trans ?_
  linarith

end Seen

/-- **T9. H3 and H4 from special relativity's form and the product rule.** If at every event of the slice in the far zone it can be seen as in
`Seen`, then the lean is at least one and changes as H3 says, `v` too, and H4 holds. -/
theorem lean_and_slope_from_lorentz (Z : Zone) (S : Slice) (hka : ∀ x ∈ far Z.R1, 0 ≤ S.ka x) (hnu : ∀ x ∈ far Z.R1, 0 ≤ S.nu x)
    (hN : ∀ x ∈ far Z.R1, 0 ≤ S.N x) (h : ∀ w : Space, ‖w‖ = 1 → ∀ r, Z.R1 < r → Nonempty (Seen F Z S w r)) :
    (∀ x ∈ far Z.R1, 1 ≤ S.ga x) ∧
    (∀ w : Space, ‖w‖ = 1 → ∀ r, Z.R1 < r → DifferentiableAt ℝ (ray S.ga w) r) ∧
    (∀ w : Space, ‖w‖ = 1 → ∀ r, Z.R1 < r → S.ga (r • w) < 2 →
      |deriv (ray S.ga w) r| ≤ (1 + Z.om r) * (√3 * S.ka (r • w) + 7 * S.N (r • w))) ∧
    (∀ w : Space, ‖w‖ = 1 → ∀ r, Z.R1 < r → |deriv (ray S.v w) r| ≤ (1 + Z.om r) * S.nu (r • w)) ∧ H4 Z S := by
  have hmem : ∀ w : Space, ‖w‖ = 1 → ∀ r, Z.R1 < r → r • w ∈ far Z.R1 := fun w hw r hr => ray_mem Z.R1_pos.le hw hr
  refine ⟨fun x hx => ?_, fun w hw r hr => ?_, fun w hw r hr hg => ?_, fun w hw r hr => ?_, ⟨fun w hw r hr => ?_, fun w hw r hr _ => ?_⟩⟩
  · have hx0 : 0 < ‖x‖ := far_norm Z hx
    have hw : ‖(‖x‖⁻¹ • x)‖ = 1 := by rw [norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ hx0.ne']
    obtain ⟨s⟩ := h _ hw ‖x‖ hx
    have h9 := s.moving.2.2
    rwa [smul_smul, mul_inv_cancel₀ hx0.ne', one_smul] at h9
  · obtain ⟨s⟩ := h w hw r hr
    exact (s.lean_rate (hka _ (hmem w hw r hr)) (hN _ (hmem w hw r hr))).1
  · obtain ⟨s⟩ := h w hw r hr
    have hk := hka _ (hmem w hw r hr)
    have hn := hN _ (hmem w hw r hr)
    have ho := Z.om_nonneg r
    have h1 := s.moving.2.2
    have h2 : √(S.ga (r • w) ^ 2 - 1) ≤ √3 := Real.sqrt_le_sqrt (by nlinarith)
    refine (s.lean_rate hk hn).2.trans ?_
    have h3 : √3 * √2 ≤ 7 := by
      rw [← Real.sqrt_mul (by norm_num)]; exact Real.sqrt_le_iff.mpr ⟨by norm_num, by norm_num⟩
    calc √(S.ga (r • w) ^ 2 - 1) * ((1 + Z.om r / 2) * (S.ka (r • w) + √2 * S.N (r • w)))
        ≤ √3 * ((1 + Z.om r) * (S.ka (r • w) + √2 * S.N (r • w))) := by gcongr; linarith
      _ = (1 + Z.om r) * (√3 * S.ka (r • w) + (√3 * √2) * S.N (r • w)) := by ring
      _ ≤ _ := by gcongr
  · obtain ⟨s⟩ := h w hw r hr
    have hn := hnu _ (hmem w hw r hr)
    have ho := Z.om_nonneg r
    refine s.v_step.trans ?_
    rw [mul_comm]
    gcongr
    exact s.own_length.trans (s.place_le.trans (by linarith))
  · obtain ⟨s⟩ := h w hw r hr
    have h1 := s.time_step
    have h2 := s.time_le.trans s.place_le
    rw [abs_sub_comm] at h1
    have h3 := abs_sub_abs_le_abs_sub (deriv (ray S.f w) r) s.X.1
    linarith
  · obtain ⟨s⟩ := h w hw r hr
    have h1 := s.time_step
    rw [abs_sub_comm] at h1
    have h3 := abs_sub_abs_le_abs_sub (deriv (ray S.f w) r) s.X.1
    have h4 := s.slope
    have h5 := Seen.root_le_one (S.ga (r • w))
    have h6 := s.place_le
    have h7 := Real.sqrt_nonneg (1 - 1 / S.ga (r • w) ^ 2)
    have ho := Z.om_nonneg r
    nlinarith

/-- three sums used for the view of the hanging slice, `g² = 1 + c²` -/
theorem view_sums {c g : ℝ} (hg : 0 < g) (h : g ^ 2 = 1 + c ^ 2) (d q : ℝ) :
    -(2 * d) * q - -(2 * d * c / g) * (c * q / g) = -(2 * d * q / g ^ 2) ∧ 1 - c / g * (c / g) = (1 / g) ^ 2 ∧
      q ^ 2 / g ^ 2 = q ^ 2 - c * q / g * (c * q / g) := by
  have h9 : g ^ 2 ≠ 0 := by positivity
  have h8 : 1 + c ^ 2 - g ^ 2 = 0 := by rw [h, sub_self]
  have h7 : g ^ 2 - (1 + c ^ 2) = 0 := by rw [h, sub_self]
  refine ⟨?_, ?_, ?_⟩
  · have : -(2 * d) * q - -(2 * d * c / g) * (c * q / g) - -(2 * d * q / g ^ 2) = 2 * d * q * (1 + c ^ 2 - g ^ 2) / g ^ 2 := by field_simp; ring
    rw [h8, mul_zero, zero_div] at this; linarith
  · have : 1 - c / g * (c / g) - (1 / g) ^ 2 = (g ^ 2 - (1 + c ^ 2)) / g ^ 2 := by field_simp; ring
    rw [h7, zero_div] at this; linarith
  · have : q ^ 2 / g ^ 2 - (q ^ 2 - c * q / g * (c * q / g)) = q ^ 2 * (1 + c ^ 2 - g ^ 2) / g ^ 2 := by field_simp; ring
    rw [h8, mul_zero, zero_div] at this; linarith

/-- **such views exist,** also of a slice that leans: the hanging slice of parts 14 and 15 in flat space-time, with the lean and the bending written
there. So its `ka` is no less than its true bending outward. -/
theorem hang_seen (Z : Zone) {a r : ℝ} (ha : 0 < a) {w : Space} (hw : ‖w‖ = 1) (hr : Z.R1 < r) : Nonempty (Seen Space Z (hang a) w r) := by
  have hr0 : 0 < r := Z.R1_pos.trans hr
  have ho := Z.om_nonneg r
  have hga : ∀ s, 0 < s → ray (hang a).ga w s = √(1 + (a / s) ^ 4) := fun s hs => by
    change √(1 + (a / ‖s • w‖) ^ 4) = _
    rw [ray_norm hw hs.le]
  have hww : ⟪w, w⟫_ℝ = 1 := by rw [real_inner_self_eq_norm_sq, hw]; norm_num
  have h0 : HasDerivAt (fun s : ℝ => a / s) (-(a / r ^ 2)) r := by
    refine ((hasDerivAt_inv hr0.ne').const_mul a).congr_deriv ?_
    rw [div_eq_mul_inv]; ring
  have h2 : HasDerivAt (fun s : ℝ => (a / s) ^ 2 • w) ((-(2 * (a ^ 2 / r ^ 3))) • w) r := by
    refine ((h0.pow 2).smul_const w).congr_deriv ?_
    congr 1; simp only [Nat.cast_ofNat, Nat.add_one_sub_one, pow_one]; field_simp
  have hg0 : 0 < √(1 + (a / r) ^ 4) := Real.sqrt_pos.mpr (by positivity)
  have hg2 : √(1 + (a / r) ^ 4) ^ 2 = 1 + ((a / r) ^ 2) ^ 2 := by rw [Real.sq_sqrt (by positivity)]; ring
  have hg1 : g1 (r / a) * √(1 + (a / r) ^ 4) = (a / r) ^ 2 := by
    have : √(1 + (r / a) ^ 4) = (r / a) ^ 2 * √(1 + (a / r) ^ 4) := by
      rw [show 1 + (r / a) ^ 4 = ((r / a) ^ 2) ^ 2 * (1 + (a / r) ^ 4) by field_simp; ring, Real.sqrt_mul (by positivity),
        Real.sqrt_sq (by positivity)]
    rw [g1, this]; field_simp
  have hdga := hang_ga (a := a) hw hr0
  have hdf := (hang_ray ha hw hr0).deriv
  have hnr : ray (hang a).ga w r = √(1 + (a / r) ^ 4) := hga r hr0
  set g := √(1 + (a / r) ^ 4) with hg
  refine ⟨{
    V := fun _ => (1, 0)
    n := fun s => (ray (hang a).ga w s, (a / s) ^ 2 • w)
    V' := 0
    n' := (-(2 * a ^ 4 / (r ^ 5 * g)), (-(2 * (a ^ 2 / r ^ 3))) • w)
    X := (g1 (r / a), w)
    V_slope := hasDerivAt_const _ _
    n_slope := hdga.prodMk h2
    V_unit := .of_forall fun s => by simp [lor]
    n_unit := by
      filter_upwards [lt_mem_nhds hr0] with s hs
      rw [lor, hga s hs, real_inner_self_eq_norm_sq, norm_smul, hw, Real.norm_of_nonneg (by positivity), Real.mul_self_sqrt (by positivity)]
      ring
    here := rfl
    lean := .of_forall fun s => by simp [lor, ray]
    future := by rw [show (hang a).ga (r • w) = ray (hang a).ga w r from rfl, hnr]; exact hg0
    on_slice := by
      rw [lor, hnr, hg1, real_inner_smul_right, hww]; ring
    time_step := by rw [hdf, sub_self, abs_zero]; positivity
    place_step := by rw [hw, sub_self, abs_zero]; positivity
    v_step := by
      have : deriv (ray (hang a).v w) r = 0 := deriv_const _ _
      rw [this, abs_zero]; change 0 ≤ 0 * _; rw [zero_mul]
    bending := ?_
    unsteady := by rw [Prod.snd_zero, norm_zero]; change 0 ≤ 0 * _; rw [zero_mul] }⟩
  rintro ⟨b, y⟩ hY
  set q := ⟪w, y⟫_ℝ with hq
  set c := (a / r) ^ 2 with hc
  set d := a ^ 2 / r ^ 3 with hd
  have hd0 : 0 < d := by positivity
  have hcd : c = d * r := by rw [hc, hd]; field_simp
  have hY1 : c * q = b * g := by
    rw [lor, hnr, real_inner_smul_right, real_inner_comm, ← hq] at hY; linarith
  have hb : b = c * q / g := by rw [hY1]; field_simp
  have e1 : lor (-(2 * a ^ 4 / (r ^ 5 * g)), (-(2 * d)) • w) (b, y) = -(2 * d * q / g ^ 2) := by
    rw [lor, real_inner_smul_left, ← hq]
    have e9 : 2 * a ^ 4 / (r ^ 5 * g) = 2 * d * c / g := by rw [hc, hd]; field_simp
    simp only [e9, hb]
    exact (view_sums hg0 hg2 d q).1
  have e2 : √(lor (g1 (r / a), w) (g1 (r / a), w)) = 1 / g := by
    have e9 : g1 (r / a) = c / g := by rw [← hg1]; field_simp
    have e8 : lor (g1 (r / a), w) (g1 (r / a), w) = (1 / g) ^ 2 := by
      rw [lor, hww, e9]
      exact (view_sums hg0 hg2 d q).2.1
    rw [e8, Real.sqrt_sq (by positivity)]
  have e3 : |q| / g ≤ √(lor (b, y) (b, y)) := by
    refine Real.le_sqrt_of_sq_le ?_
    rw [div_pow, sq_abs, lor, real_inner_self_eq_norm_sq, hb]
    have e9 : q ^ 2 ≤ ‖y‖ ^ 2 := by
      have := abs_real_inner_le_norm w y
      rw [hw, one_mul, ← hq] at this
      rw [← sq_abs]; gcongr
    rw [(view_sums hg0 hg2 d q).2.2]
    simp only
    linarith
  rw [e1, e2, abs_neg, abs_div, abs_mul, abs_of_pos (by positivity : 0 < 2 * d), abs_of_pos (by positivity : 0 < g ^ 2)]
  change _ ≤ √6 * a ^ 2 / ‖r • w‖ ^ 3 * (1 / g) * _
  rw [ray_norm hw hr0.le, show √6 * a ^ 2 / r ^ 3 = √6 * d by rw [hd]; ring]
  have h6 : 2 ≤ √6 := Real.le_sqrt_of_sq_le (by norm_num)
  calc 2 * d * |q| / g ^ 2 = 2 * d * (1 / g) * (|q| / g) := by field_simp
    _ ≤ √6 * d * (1 / g) * √(lor (b, y) (b, y)) := by gcongr

/-- so H3 and H4 of the hanging slice come out of its views once more -/
theorem hang_h4_again (Z : Zone) {a : ℝ} (ha : 0 < a) : H4 Z (hang a) :=
  (lean_and_slope_from_lorentz (F := Space) Z (hang a) (fun x _ => by change 0 ≤ √6 * a ^ 2 / ‖x‖ ^ 3; positivity) (fun _ _ => le_rfl)
    (fun _ _ => le_rfl) fun _ hw _ hr => hang_seen Z ha hw hr).2.2.2.2

end

end LCC28
