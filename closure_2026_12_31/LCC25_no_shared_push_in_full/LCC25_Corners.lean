import LCC25_NoSharedPush

/-! LCC25, part 10: energies with corners, as the threshold on record makes one. The energy need have no
slope anywhere, only a plane that touches it from below at every value of the flux (any convex energy has
that). The push may jump, the charge may jump. -/
namespace LCC25
open Finset MeasureTheory Set Filter Topology
open scoped NNReal

/-- **Fields with corners.** `y` is the potential of the push: the push is its slope. Nothing is said yet
about what happens far out. -/
structure CornerFields (Ψ : V → ℝ) (U : Set V) (y : V → ℝ) (P : V → V) (ρ : V → ℝ) (P0 h0 : V) : Prop where
  /-- the push is the slope of a potential and bounded; it may jump -/
  potential : ∃ C : ℝ≥0, LipschitzWith C y
  /-- the flux is measurable and bounded, its values lie in `U`, the host's among them -/
  flux_measurable : Measurable P
  energy_measurable : Measurable fun x => Ψ (P x)
  flux_bounded : ∃ B, ∀ x, ‖P x‖ ≤ B
  values : ∀ x, P x ∈ U
  value0 : P0 ∈ U
  /-- at almost every place the push is a slope of `Ψ` at the flux: `Ψ` lies above the plane with that
  slope through its value there. Where `Ψ` has a corner there are many such slopes. -/
  law : ∀ᵐ x, ∀ v ∈ U, Ψ (P x) + ∑ k, D k y x * (v k - P x k) ≤ Ψ v
  /-- and so is the host's push `h0` at the host's flux -/
  host : ∀ v ∈ U, Ψ P0 + ∑ k, h0 k * (v k - P0 k) ≤ Ψ v
  /-- the source of the flux is the charge: Gauss's law, tested with every Lipschitz function of compact
  support, so that flux and charge may jump -/
  source : ∀ f : V → ℝ, (∃ C : ℝ≥0, LipschitzWith C f) → HasCompactSupport f →
    ∫ x, ∑ j, P x j * D j f x = -∫ x, ρ x * f x
  /-- the satellite's charge is integrable -/
  charge : Integrable ρ

/-- **The setting with corners:** such fields, and away from the satellite flux and push are the host's. -/
structure CornerSetting (Ψ : V → ℝ) (U : Set V) (y : V → ℝ) (P : V → V) (ρ : V → ℝ) (P0 h0 : V) (K : ℝ) : Prop
    extends CornerFields Ψ U y P ρ P0 h0 where
  far : ∀ x, 1 ≤ ‖x‖ → ‖P x - P0‖ ≤ K / ‖x‖ ^ 2
  far_push : ∀ ε > 0, ∃ R : ℝ, ∀ᵐ x, R ≤ ‖x‖ → ∀ k, |D k y x - h0 k| ≤ ε

/-! ### Lipschitz functions -/

theorem abs_D_le {f : V → ℝ} {C : ℝ≥0} (hf : LipschitzWith C f) (k : Fin 3) (x : V) : |D k f x| ≤ C :=
  (abs_apply_single_le _ k).trans (norm_fderiv_le_of_lipschitz ℝ hf)

theorem measurable_D (k : Fin 3) (f : V → ℝ) : Measurable (D k f) := measurable_fderiv_apply_const ℝ f _

/-- the slope of a Lipschitz function of compact support adds up to nothing -/
theorem integral_D_eq_zero {f : V → ℝ} {C : ℝ≥0} (hf : LipschitzWith C f) (hs : HasCompactSupport f)
    (k : Fin 3) : ∫ x, D k f x = 0 := by
  have h := (LipschitzWith.const (1 : ℝ) : LipschitzWith 0 fun _ : V => (1 : ℝ)).integral_lineDeriv_mul_eq
    (μ := volume) hf hs (-Pi.single k 1)
  have h1 (x : V) : lineDeriv ℝ (fun _ : V => (1 : ℝ)) x (-Pi.single k 1) = 0 := by
    unfold lineDeriv; simp
  simp only [h1, zero_mul, integral_zero, neg_neg, mul_one] at h
  have h2 : ∀ᵐ x, lineDeriv ℝ f x (Pi.single k 1) = D k f x := by
    filter_upwards [hf.ae_differentiableAt (μ := volume)] with x hx using hx.lineDeriv_eq_fderiv
  rw [← integral_congr_ae h2, ← h]

/-- the product of two bounded Lipschitz functions is Lipschitz -/
theorem lipschitz_mul {f g : V → ℝ} {C E : ℝ≥0} {A B : ℝ≥0} (hf : LipschitzWith C f) (hg : LipschitzWith E g)
    (hA : ∀ x, |f x| ≤ A) (hB : ∀ x, |g x| ≤ B) : LipschitzWith (A * E + B * C) fun x => f x * g x := by
  refine LipschitzWith.of_dist_le_mul fun x z => ?_
  have h1 := hf.dist_le_mul x z
  have h2 := hg.dist_le_mul x z
  rw [Real.dist_eq] at h1 h2 ⊢
  have e : f x * g x - f z * g z = f x * (g x - g z) + g z * (f x - f z) := by ring
  rw [e]
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_mul]
  push_cast
  calc |f x| * |g x - g z| + |g z| * |f x - f z| ≤ A * (E * dist x z) + B * (C * dist x z) := by
        gcongr
        · exact hA x
        · exact hB z
    _ = (A * E + B * C) * dist x z := by ring

/-- bounded, measurable, nil outside a ball: integrable -/
theorem integrable_of_ball {f : V → ℝ} {B R : ℝ} (hm : AEStronglyMeasurable f) (hb : ∀ᵐ x, |f x| ≤ B)
    (hs : ∀ x, R < ‖x‖ → f x = 0) : Integrable f := by
  have h1 : IntegrableOn f (Metric.closedBall 0 R) :=
    Measure.integrableOn_of_bounded (M := B) (isCompact_closedBall _ _).measure_lt_top.ne hm
      (ae_restrict_of_ae (hb.mono fun x hx => by rwa [Real.norm_eq_abs]))
  refine (integrableOn_iff_integrable_of_support_subset fun x hx => ?_).1 h1
  by_contra h
  exact hx (hs x (by simpa using h))

/-! ### The cut-off -/

/-- 1 within distance `L`, 0 beyond `2L`, falling evenly in between -/
noncomputable def cut (L : ℝ) (x : V) : ℝ := max 0 (min 1 (2 - ‖x‖ / L))

theorem cut_nonneg (L : ℝ) (x : V) : 0 ≤ cut L x := le_max_left _ _
theorem cut_le_one (L : ℝ) (x : V) : cut L x ≤ 1 := max_le zero_le_one (min_le_left _ _)

theorem cut_in {L : ℝ} (hL : 0 < L) {x : V} (h : ‖x‖ ≤ L) : cut L x = 1 := by
  have : 1 ≤ 2 - ‖x‖ / L := by have := (div_le_one hL).2 h; linarith
  simp [cut, min_eq_left this]

theorem cut_out {L : ℝ} (hL : 0 < L) {x : V} (h : 2 * L ≤ ‖x‖) : cut L x = 0 := by
  have : 2 - ‖x‖ / L ≤ 0 := by have := (le_div_iff₀ hL).2 h; linarith
  simp [cut, this]

theorem lipschitz_cut {L : ℝ} (hL : 0 < L) : LipschitzWith ⟨L⁻¹, (inv_pos.2 hL).le⟩ (cut L) := by
  have h1 : LipschitzWith ⟨L⁻¹, (inv_pos.2 hL).le⟩ fun x : V => 2 - ‖x‖ / L := by
    refine LipschitzWith.of_dist_le_mul fun x z => ?_
    rw [Real.dist_eq, dist_eq_norm]
    have e : 2 - ‖x‖ / L - (2 - ‖z‖ / L) = L⁻¹ * (‖z‖ - ‖x‖) := by field_simp; ring
    rw [e, abs_mul, abs_of_pos (inv_pos.2 hL), abs_sub_comm]
    exact mul_le_mul_of_nonneg_left (abs_norm_sub_norm_le x z) (inv_pos.2 hL).le
  exact (h1.const_min 1).const_max 0

theorem support_cut {L : ℝ} (hL : 0 < L) : HasCompactSupport (cut L) := by
  refine HasCompactSupport.intro (isCompact_closedBall (0 : V) (2 * L)) fun x hx => cut_out hL ?_
  simp only [mem_closedBall_zero_iff, not_le] at hx
  exact hx.le

/-- the cut-off changes only between `L` and `2L` -/
theorem D_cut_in {L : ℝ} (hL : 0 < L) {x : V} (h : ‖x‖ < L) (k : Fin 3) : D k (cut L) x = 0 := by
  have : cut L =ᶠ[𝓝 x] fun _ => 1 := by
    filter_upwards [(isOpen_lt continuous_norm continuous_const).mem_nhds h] with z hz using cut_in hL (show ‖z‖ < L from hz).le
  unfold D; rw [this.fderiv_eq]; simp

theorem D_cut_out {L : ℝ} (hL : 0 < L) {x : V} (h : 2 * L < ‖x‖) (k : Fin 3) : D k (cut L) x = 0 := by
  have : cut L =ᶠ[𝓝 x] fun _ => 0 := by
    filter_upwards [(isOpen_lt continuous_const continuous_norm).mem_nhds h] with z hz using cut_out hL (show 2 * L < ‖z‖ from hz).le
  unfold D; rw [this.fderiv_eq]; simp

end LCC25
#print axioms LCC25.integral_D_eq_zero
#print axioms LCC25.lipschitz_mul
#print axioms LCC25.integrable_of_ball
#print axioms LCC25.lipschitz_cut
#print axioms LCC25.D_cut_in
