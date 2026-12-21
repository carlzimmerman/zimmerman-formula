import Mathlib

/-!
# SHO26 TWIN: true statements kept, four wrong copies (_WRONG) added, each must fail. Own short encoding of the sign theorem, premises from DERIVATION.md

Units: x = pull / a0, p = extra pull, j = c^4 J / a0^2, dark energy positive iff j 0 > 0, kappa^2 * j 0 = 8 pi.
PREMISE (field equation, DERIVATION section 1): dj/dx = -2 p.  PREMISE (lapse variation, uniform field): energy density j + 2 x p.
Lean certifies conclusions from premises, not the premises.
-/

open Set Filter Topology

noncomputable section
namespace SHO26

/-- PREMISE: the action function of a law with extra pull p. -/
def ActionOf (p j : ℝ → ℝ) : Prop := ∀ x, 0 ≤ x → HasDerivAt j (-2 * p x) x

/-- For a pull that never falls the energy density never drops below its zero-field value. -/
lemma energy_ge {p j : ℝ → ℝ} (h : ActionOf p j) (hp : MonotoneOn p (Ici 0)) {X : ℝ} (hX : 0 ≤ X) :
    j 0 ≤ j X + 2 * X * p X := by
  have hd : ∀ t, 0 ≤ t → HasDerivAt (fun t => j t + 2 * p X * t) (-2 * p t + 2 * p X * 1) t :=
    fun t ht => (h t ht).add ((hasDerivAt_id t).const_mul (2 * p X))
  have hm : MonotoneOn (fun t => j t + 2 * p X * t) (Icc 0 X) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc 0 X)
    · exact fun t ht => (hd t ht.1).continuousAt.continuousWithinAt
    · exact fun t ht => (hd t (interior_subset ht).1).differentiableAt.differentiableWithinAt
    · intro t ht
      have ht' := interior_subset ht
      rw [(hd t ht'.1).deriv]
      linarith [hp ht'.1 hX ht'.2]
  have := hm (left_mem_Icc.2 hX) (right_mem_Icc.2 hX) hX
  simp only [mul_zero, add_zero] at this
  linarith

/-- **S1.** Zero energy density at strong field: no positive dark energy, no kappa. -/
theorem energy_zero_nonpos {p j : ℝ → ℝ} (h : ActionOf p j) (hp : MonotoneOn p (Ici 0))
    (h0 : Tendsto (fun X => j X + 2 * X * p X) atTop (𝓝 0)) :
    j 0 ≤ 0 ∧ ¬ ∃ k : ℝ, k ^ 2 * j 0 = 8 * Real.pi := by
  have hj : j 0 ≤ 0 := by
    refine ge_of_tendsto h0 ?_
    filter_upwards [eventually_ge_atTop (0:ℝ)] with X hX using energy_ge h hp hX
  refine ⟨hj, ?_⟩
  rintro ⟨k, hk⟩
  nlinarith [Real.pi_pos, mul_nonneg (sq_nonneg k) (neg_nonneg.2 hj)]

/-- **S2.** The other choice.  Excess energy over Newton at EQUAL SOURCE is j + p^2.  If the Newtonian pull x - p rises (p' <= 1),
its zero at any field X gives j 0 >= 0: the opposite sign. -/
theorem equal_source_nonneg {p p' j : ℝ → ℝ} (h : ActionOf p j) (hp0 : p 0 = 0) (hpos : ∀ x, 0 ≤ x → 0 ≤ p x)
    (hd : ∀ x, 0 ≤ x → HasDerivAt p (p' x) x) (hle : ∀ x, 0 ≤ x → p' x ≤ 1) {X : ℝ} (hX : 0 ≤ X)
    (h0 : j X + p X ^ 2 = 0) : 0 ≤ j 0 := by
  have he : ∀ t, 0 ≤ t → HasDerivAt (fun t => j t + p t ^ 2) (-2 * p t + 2 * p t * p' t) t := by
    intro t ht
    refine ((h t ht).add ((hd t ht).pow 2)).congr_deriv ?_
    push_cast; ring
  have hm : AntitoneOn (fun t => j t + p t ^ 2) (Icc 0 X) := by
    apply antitoneOn_of_deriv_nonpos (convex_Icc 0 X)
    · exact fun t ht => (he t ht.1).continuousAt.continuousWithinAt
    · exact fun t ht => (he t (interior_subset ht).1).differentiableAt.differentiableWithinAt
    · intro t ht
      have ht' := interior_subset ht
      rw [(he t ht'.1).deriv]
      nlinarith [hpos t ht'.1, hle t ht'.1]
  have := hm (left_mem_Icc.2 hX) (right_mem_Icc.2 hX) hX
  simp only [hp0] at this
  linarith

/-- **S3.** Any admixture n of p^2: V <= (n - 1) L^2.  Not positive for n <= 1; for n = 2 at most the level squared. -/
theorem admixture_bound {p j : ℝ → ℝ} {L n : ℝ} (h : ActionOf p j) (hp : MonotoneOn p (Ici 0))
    (hpos : ∀ x, 0 ≤ x → 0 ≤ p x) (hmu : ∀ x, 0 ≤ x → p x ≤ x) (hL : Tendsto p atTop (𝓝 L))
    (h0 : Tendsto (fun X => j X + 2 * X * p X - n * p X ^ 2) atTop (𝓝 0)) : j 0 ≤ (n - 1) * L ^ 2 := by
  have h1 := h0.add ((hL.pow 2).const_mul (n - 1))
  rw [zero_add] at h1
  refine ge_of_tendsto h1 ?_
  filter_upwards [eventually_ge_atTop (0:ℝ)] with X hX
  have hP0 := hpos X hX
  have hPX := hmu X hX
  have hd1 : ∀ t, 0 ≤ t → HasDerivAt (fun t => j t + t ^ 2) (-2 * p t + 2 * t) t := by
    intro t ht
    refine ((h t ht).add ((hasDerivAt_id t).pow 2)).congr_deriv ?_
    simp
  have m1 : MonotoneOn (fun t => j t + t ^ 2) (Icc 0 (p X)) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc _ _)
    · exact fun t ht => (hd1 t ht.1).continuousAt.continuousWithinAt
    · exact fun t ht => (hd1 t (interior_subset ht).1).differentiableAt.differentiableWithinAt
    · intro t ht
      have ht' := interior_subset ht
      rw [(hd1 t ht'.1).deriv]; linarith [hmu t ht'.1]
  have hd2 : ∀ t, 0 ≤ t → HasDerivAt (fun t => j t + 2 * p X * t) (-2 * p t + 2 * p X * 1) t :=
    fun t ht => (h t ht).add ((hasDerivAt_id t).const_mul (2 * p X))
  have m2 : MonotoneOn (fun t => j t + 2 * p X * t) (Icc (p X) X) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc _ _)
    · exact fun t ht => (hd2 t (hP0.trans ht.1)).continuousAt.continuousWithinAt
    · exact fun t ht => (hd2 t (hP0.trans (interior_subset ht).1)).differentiableAt.differentiableWithinAt
    · intro t ht
      have ht' := interior_subset ht
      rw [(hd2 t (hP0.trans ht'.1)).deriv]; linarith [hp (hP0.trans ht'.1) hX ht'.2]
  have e1 := m1 (left_mem_Icc.2 hP0) (right_mem_Icc.2 hP0) hP0
  have e2 := m2 (left_mem_Icc.2 hPX) (right_mem_Icc.2 hPX) hPX
  simp only at e1 e2
  nlinarith

lemma sqrt_gap : Tendsto (fun s : ℝ => Real.sqrt (1 + s) - Real.sqrt s) atTop (𝓝 0) := by
  have hs : Tendsto (fun s : ℝ => (Real.sqrt s)⁻¹) atTop (𝓝 0) :=
    tendsto_inv_atTop_zero.comp Real.tendsto_sqrt_atTop
  refine squeeze_zero' ?_ ?_ hs
  · filter_upwards with s
    exact sub_nonneg.2 (Real.sqrt_le_sqrt (by linarith))
  · filter_upwards [eventually_gt_atTop (0:ℝ)] with s h
    have h1 := Real.sqrt_pos.2 h
    have h2 := Real.sq_sqrt h.le
    have h3 := Real.sq_sqrt (show (0:ℝ) ≤ 1 + s by linarith)
    have h4 : Real.sqrt s ≤ Real.sqrt (1 + s) := Real.sqrt_le_sqrt (by linarith)
    rw [← one_div, le_div_iff₀ h1]
    nlinarith

/-- The law p = (3/2)(1 - 1/sqrt(1 + 4x/3)): rises, level 3/2, missing area infinite. -/
def pHalf (x : ℝ) : ℝ := 3 / 2 * (1 - (Real.sqrt (1 + 4 / 3 * x))⁻¹)
/-- Its action function with j 0 = 9/2. -/
def jHalf (x : ℝ) : ℝ := 9 / 2 * Real.sqrt (1 + 4 / 3 * x) - 3 * x

/-- **S4.** A rising pull with a level can have a POSITIVE finite part once its missing area is infinite: remove the level term 3x and
the pure power sqrt x, nothing is left at strong field, and j 0 = 9/2 > 0. -/
theorem rising_law_positive_part : ActionOf pHalf jHalf ∧ MonotoneOn pHalf (Ici 0) ∧
    Tendsto (fun x => jHalf x + 3 * x - 9 / 2 * Real.sqrt (4 / 3 * x)) atTop (𝓝 0) ∧ jHalf 0 = 9 / 2 := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro x hx
    have h0 : (0:ℝ) < 1 + 4 / 3 * x := by positivity
    have h1 : HasDerivAt (fun x : ℝ => 1 + 4 / 3 * x) (4 / 3) x := by
      simpa using ((hasDerivAt_id x).const_mul (4 / 3 : ℝ)).const_add 1
    refine (((h1.sqrt h0.ne').const_mul (9 / 2 : ℝ)).sub ((hasDerivAt_id x).const_mul 3)).congr_deriv ?_
    have := (Real.sqrt_pos.2 h0).ne'
    unfold pHalf
    field_simp
    ring
  · intro a ha b _ hab
    have ha' : (0:ℝ) ≤ a := ha
    have h0 : (0:ℝ) < Real.sqrt (1 + 4 / 3 * a) := Real.sqrt_pos.2 (by positivity)
    have h1 : Real.sqrt (1 + 4 / 3 * a) ≤ Real.sqrt (1 + 4 / 3 * b) := Real.sqrt_le_sqrt (by linarith)
    have h2 := inv_anti₀ h0 h1
    unfold pHalf; linarith
  · have hs : Tendsto (fun x : ℝ => 4 / 3 * x) atTop atTop := tendsto_id.const_mul_atTop (by norm_num)
    have h1 := (sqrt_gap.comp hs).const_mul (9 / 2 : ℝ)
    rw [mul_zero] at h1
    refine h1.congr fun x => ?_
    simp only [Function.comp, jHalf]; ring
  · simp [jHalf]

/-! ## Wrong twins -/

theorem energy_zero_nonpos_WRONG {p j : ℝ → ℝ} (h : ActionOf p j) (hp : MonotoneOn p (Ici 0))
    (h0 : Tendsto (fun X => j X + 2 * X * p X) atTop (𝓝 0)) :
    0 ≤ j 0 ∧ ¬ ∃ k : ℝ, k ^ 2 * j 0 = 8 * Real.pi := by
  have hj : 0 ≤ j 0 := by
    refine ge_of_tendsto h0 ?_
    filter_upwards [eventually_ge_atTop (0:ℝ)] with X hX using energy_ge h hp hX
  refine ⟨hj, ?_⟩
  rintro ⟨k, hk⟩
  nlinarith [Real.pi_pos, mul_nonneg (sq_nonneg k) (neg_nonneg.2 hj)]

theorem equal_source_nonneg_WRONG {p p' j : ℝ → ℝ} (h : ActionOf p j) (hp0 : p 0 = 0) (hpos : ∀ x, 0 ≤ x → 0 ≤ p x)
    (hd : ∀ x, 0 ≤ x → HasDerivAt p (p' x) x) (hle : ∀ x, 0 ≤ x → p' x ≤ 1) {X : ℝ} (hX : 0 ≤ X)
    (h0 : j X + p X ^ 2 = 0) : j 0 ≤ 0 := by
  have he : ∀ t, 0 ≤ t → HasDerivAt (fun t => j t + p t ^ 2) (-2 * p t + 2 * p t * p' t) t := by
    intro t ht
    refine ((h t ht).add ((hd t ht).pow 2)).congr_deriv ?_
    push_cast; ring
  have hm : AntitoneOn (fun t => j t + p t ^ 2) (Icc 0 X) := by
    apply antitoneOn_of_deriv_nonpos (convex_Icc 0 X)
    · exact fun t ht => (he t ht.1).continuousAt.continuousWithinAt
    · exact fun t ht => (he t (interior_subset ht).1).differentiableAt.differentiableWithinAt
    · intro t ht
      have ht' := interior_subset ht
      rw [(he t ht'.1).deriv]
      nlinarith [hpos t ht'.1, hle t ht'.1]
  have := hm (left_mem_Icc.2 hX) (right_mem_Icc.2 hX) hX
  simp only [hp0] at this
  linarith

theorem admixture_bound_WRONG {p j : ℝ → ℝ} {L n : ℝ} (h : ActionOf p j) (hp : MonotoneOn p (Ici 0))
    (hpos : ∀ x, 0 ≤ x → 0 ≤ p x) (hmu : ∀ x, 0 ≤ x → p x ≤ x) (hL : Tendsto p atTop (𝓝 L))
    (h0 : Tendsto (fun X => j X + 2 * X * p X - n * p X ^ 2) atTop (𝓝 0)) : j 0 ≤ (n - 2) * L ^ 2 := by
  have h1 := h0.add ((hL.pow 2).const_mul (n - 2))
  rw [zero_add] at h1
  refine ge_of_tendsto h1 ?_
  filter_upwards [eventually_ge_atTop (0:ℝ)] with X hX
  have hP0 := hpos X hX
  have hPX := hmu X hX
  have hd1 : ∀ t, 0 ≤ t → HasDerivAt (fun t => j t + t ^ 2) (-2 * p t + 2 * t) t := by
    intro t ht
    refine ((h t ht).add ((hasDerivAt_id t).pow 2)).congr_deriv ?_
    simp
  have m1 : MonotoneOn (fun t => j t + t ^ 2) (Icc 0 (p X)) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc _ _)
    · exact fun t ht => (hd1 t ht.1).continuousAt.continuousWithinAt
    · exact fun t ht => (hd1 t (interior_subset ht).1).differentiableAt.differentiableWithinAt
    · intro t ht
      have ht' := interior_subset ht
      rw [(hd1 t ht'.1).deriv]; linarith [hmu t ht'.1]
  have hd2 : ∀ t, 0 ≤ t → HasDerivAt (fun t => j t + 2 * p X * t) (-2 * p t + 2 * p X * 1) t :=
    fun t ht => (h t ht).add ((hasDerivAt_id t).const_mul (2 * p X))
  have m2 : MonotoneOn (fun t => j t + 2 * p X * t) (Icc (p X) X) := by
    apply monotoneOn_of_deriv_nonneg (convex_Icc _ _)
    · exact fun t ht => (hd2 t (hP0.trans ht.1)).continuousAt.continuousWithinAt
    · exact fun t ht => (hd2 t (hP0.trans (interior_subset ht).1)).differentiableAt.differentiableWithinAt
    · intro t ht
      have ht' := interior_subset ht
      rw [(hd2 t (hP0.trans ht'.1)).deriv]; linarith [hp (hP0.trans ht'.1) hX ht'.2]
  have e1 := m1 (left_mem_Icc.2 hP0) (right_mem_Icc.2 hP0) hP0
  have e2 := m2 (left_mem_Icc.2 hPX) (right_mem_Icc.2 hPX) hPX
  simp only at e1 e2
  nlinarith

theorem rising_law_positive_part_WRONG : ActionOf pHalf jHalf ∧ MonotoneOn pHalf (Ici 0) ∧
    Tendsto (fun x => jHalf x + 3 * x - 9 / 2 * Real.sqrt (4 / 3 * x)) atTop (𝓝 0) ∧ jHalf 0 = -(9 / 2) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro x hx
    have h0 : (0:ℝ) < 1 + 4 / 3 * x := by positivity
    have h1 : HasDerivAt (fun x : ℝ => 1 + 4 / 3 * x) (4 / 3) x := by
      simpa using ((hasDerivAt_id x).const_mul (4 / 3 : ℝ)).const_add 1
    refine (((h1.sqrt h0.ne').const_mul (9 / 2 : ℝ)).sub ((hasDerivAt_id x).const_mul 3)).congr_deriv ?_
    have := (Real.sqrt_pos.2 h0).ne'
    unfold pHalf
    field_simp
    ring
  · intro a ha b _ hab
    have ha' : (0:ℝ) ≤ a := ha
    have h0 : (0:ℝ) < Real.sqrt (1 + 4 / 3 * a) := Real.sqrt_pos.2 (by positivity)
    have h1 : Real.sqrt (1 + 4 / 3 * a) ≤ Real.sqrt (1 + 4 / 3 * b) := Real.sqrt_le_sqrt (by linarith)
    have h2 := inv_anti₀ h0 h1
    unfold pHalf; linarith
  · have hs : Tendsto (fun x : ℝ => 4 / 3 * x) atTop atTop := tendsto_id.const_mul_atTop (by norm_num)
    have h1 := (sqrt_gap.comp hs).const_mul (9 / 2 : ℝ)
    rw [mul_zero] at h1
    refine h1.congr fun x => ?_
    simp only [Function.comp, jHalf]; ring
  · simp [jHalf]

end SHO26
