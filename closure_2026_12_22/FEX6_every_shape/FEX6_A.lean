import FEX6_Statement
import FEX5_F
import FEX2_Main
import Mathlib

/-! FEX6, part A: a bounded source without total mass is the weak divergence of a square integrable field that is zero outside a ball,
and every isolated body, edges and jumps allowed, has a field.

Route for A1: on a ball that holds the source, the Poincare inequality bounds the integral of h times φ by the mean square of the gradient of φ.
So it is a bounded functional of the gradient; extended to all of L2 of the ball (Hahn-Banach) it is the inner product with one field H (Riesz). -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
namespace FEX6.A
open Astra63.Gap (Space Source energy)
open FEX1 (Test Potential Solves)
open FEX2 (Isolated)

/-- a linear functional bounded by the size of T v is the inner product of T v with one fixed vector -/
lemma riesz {V E : Type*} [AddCommGroup V] [Module ℝ V] [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]
    (T : V →ₗ[ℝ] E) (l : V →ₗ[ℝ] ℝ) (C : ℝ) (h : ∀ v, |l v| ≤ C * ‖T v‖) : ∃ w : E, ∀ v, inner ℝ w (T v) = l v := by
  obtain ⟨s, hs⟩ := T.rangeRestrict.exists_rightInverse_of_surjective T.range_rangeRestrict
  have hs' : ∀ y : LinearMap.range T, T (s y) = y := fun y => congrArg Subtype.val (LinearMap.congr_fun hs y)
  have hb : ∀ y : LinearMap.range T, ‖(l ∘ₗ s) y‖ ≤ C * ‖y‖ := by
    intro y
    have := h (s y)
    rw [hs'] at this
    simpa using this
  obtain ⟨g, hg, -⟩ := _root_.exists_extension_norm_eq (LinearMap.range T) ((l ∘ₗ s).mkContinuous C hb)
  refine ⟨(InnerProductSpace.toDual ℝ E).symm g, fun v => ?_⟩
  rw [InnerProductSpace.toDual_symm_apply]
  have h1 := hg ⟨T v, LinearMap.mem_range_self T v⟩
  have h2 := h (s ⟨T v, LinearMap.mem_range_self T v⟩ - v)
  rw [map_sub T, hs', sub_self, norm_zero, mul_zero, map_sub] at h2
  have h3 := sub_eq_zero.1 (abs_nonpos_iff.1 h2)
  exact h1.trans h3

/-- the test functions as a linear space -/
def tests : Submodule ℝ (Space → ℝ) where
  carrier := {φ | Test φ}
  zero_mem' := ⟨contDiff_const, HasCompactSupport.zero⟩
  add_mem' := fun h k => ⟨h.1.add k.1, h.2.add k.2⟩
  smul_mem' := fun _ _ h => ⟨contDiff_const.smul h.1, h.2.smul_left⟩

lemma grad_add {φ ψ : Space → ℝ} (h : Test φ) (k : Test ψ) : gradient (φ + ψ) = gradient φ + gradient ψ := by
  funext x
  simp [gradient, fderiv_add (h.1.differentiable (by simp) x) (k.1.differentiable (by simp) x)]

lemma grad_smul {φ : Space → ℝ} (c : ℝ) (h : Test φ) : gradient (c • φ) = c • gradient φ := by
  funext x
  simp [gradient, fderiv_const_smul (h.1.differentiable (by simp) x) c]

lemma grad_L2 {φ : Space → ℝ} (h : Test φ) : MemLp (gradient φ) 2 (volume : Measure Space) :=
  (FEX1.C.grad_cont h).1.memLp_of_hasCompactSupport (FEX1.C.grad_cont h).2

/-- the gradient of a test function as an element of L2 of the ball -/
def T (R : ℝ) : tests →ₗ[ℝ] Lp Space 2 (volume.restrict (ball (0 : Space) R)) where
  toFun φ := ((grad_L2 φ.2).restrict _).toLp _
  map_add' φ ψ := by
    rw [← MemLp.toLp_add]
    exact MemLp.toLp_congr _ _ (Eventually.of_forall fun x => congrFun (grad_add φ.2 ψ.2) x)
  map_smul' c φ := by
    rw [RingHom.id_apply, ← MemLp.toLp_const_smul]
    exact MemLp.toLp_congr _ _ (Eventually.of_forall fun x => congrFun (grad_smul c φ.2) x)

lemma T_sq (R : ℝ) (φ : tests) : ‖T R φ‖ ^ 2 = ∫ x in ball (0 : Space) R, ‖gradient (φ : Space → ℝ) x‖ ^ 2 := by
  rw [← real_inner_self_eq_norm_sq, L2.inner_def]
  refine integral_congr_ae ?_
  filter_upwards [((grad_L2 φ.2).restrict (ball (0 : Space) R)).coeFn_toLp] with x hx
  change inner ℝ ((((grad_L2 φ.2).restrict (ball (0 : Space) R)).toLp _ : Space → Space) x)
    ((((grad_L2 φ.2).restrict (ball (0 : Space) R)).toLp _ : Space → Space) x) = _
  rw [hx, real_inner_self_eq_norm_sq]

lemma body_int {f : Space → ℝ} (hf : Body f) : Integrable f volume := by
  obtain ⟨hm, hc, m, hb⟩ := hf
  have h1 : IntegrableOn f (tsupport f) volume :=
    Measure.integrableOn_of_bounded hc.isCompact.measure_lt_top.ne hm.aestronglyMeasurable (Eventually.of_forall hb)
  exact (integrableOn_iff_integrable_of_support_subset (subset_tsupport f)).1 h1

lemma body_mul {f φ : Space → ℝ} (hf : Body f) (hφ : Continuous φ) (hc : HasCompactSupport φ) : Integrable (fun x => f x * φ x) volume := by
  obtain ⟨hm, -, m, hb⟩ := hf
  exact (hφ.integrable_of_hasCompactSupport hc).bdd_mul hm.aestronglyMeasurable (Eventually.of_forall hb)

/-- a source without total mass, tested with φ, is at most a constant times the mean square of the gradient on the ball -/
lemma source_bound {h : Space → ℝ} (hh : Body h) (h0 : (∫ x, h x) = 0) {R : ℝ} (hR : 0 < R) (hs : ∀ x, R ≤ ‖x‖ → h x = 0) :
    ∃ C : ℝ, ∀ φ : tests, |∫ x, h x * (φ : Space → ℝ) x| ≤ C * ‖T R φ‖ := by
  obtain ⟨C, hC, hP⟩ := FEX5.F.scalar0
  have hi := body_int hh
  have hB : IsFiniteMeasure (volume.restrict (ball (0 : Space) R)) := ⟨by rw [Measure.restrict_apply_univ]; exact measure_ball_lt_top⟩
  have h2 : MemLp h 2 (volume.restrict (ball (0 : Space) R)) := by
    obtain ⟨hm, -, m, hb⟩ := hh
    exact MemLp.of_bound hm.aestronglyMeasurable m (Eventually.of_forall hb)
  set Q := ∫ x in ball (0 : Space) R, h x ^ 2 with hQ
  have hQ0 : 0 ≤ Q := integral_nonneg fun x => sq_nonneg _
  refine ⟨√(Q * (C * R ^ 2)), fun φ => ?_⟩
  obtain ⟨m, hm⟩ := hP R hR φ (φ.2.1.of_le (by simp))
  rw [← T_sq] at hm
  have hφc : Continuous (φ : Space → ℝ) := φ.2.1.continuous
  have k2 : MemLp (fun x => (φ : Space → ℝ) x - m) 2 (volume.restrict (ball (0 : Space) R)) :=
    (FEX5.F.cont_memLp (hφc.sub continuous_const) (isCompact_closedBall 0 R)).mono_measure (Measure.restrict_mono ball_subset_closedBall le_rfl)
  have e1 : (∫ x, h x * (φ : Space → ℝ) x) = ∫ x in ball (0 : Space) R, h x * ((φ : Space → ℝ) x - m) := by
    rw [setIntegral_eq_integral_of_forall_compl_eq_zero]
    · simp only [mul_sub]
      rw [integral_sub (body_mul hh hφc φ.2.2) (hi.mul_const m), integral_mul_const, h0, zero_mul, sub_zero]
    · intro x hx
      rw [hs x (by simpa using hx), zero_mul]
  -- Cauchy-Schwarz in L2 of the ball
  have cs : (∫ x in ball (0 : Space) R, h x * ((φ : Space → ℝ) x - m)) ^ 2 ≤ Q * ∫ x in ball (0 : Space) R, ((φ : Space → ℝ) x - m) ^ 2 := by
    have nn : ∀ {k : Space → ℝ} (hk : MemLp k 2 (volume.restrict (ball (0 : Space) R))), ‖hk.toLp k‖ ^ 2 = ∫ x in ball (0 : Space) R, k x ^ 2 := by
      intro k hk
      rw [← real_inner_self_eq_norm_sq, L2.inner_def]
      refine integral_congr_ae ?_
      filter_upwards [hk.coeFn_toLp] with x hx
      rw [hx, real_inner_self_eq_norm_sq, Real.norm_eq_abs, sq_abs]
    have ii : inner ℝ (h2.toLp h) (k2.toLp _) = ∫ x in ball (0 : Space) R, h x * ((φ : Space → ℝ) x - m) := by
      rw [L2.inner_def]
      refine integral_congr_ae ?_
      filter_upwards [h2.coeFn_toLp, k2.coeFn_toLp] with x hx hy
      rw [hx, hy]; simp [mul_comm]
    rw [hQ, ← nn h2, ← nn k2, ← ii, ← mul_pow]
    exact sq_le_sq' (by linarith [neg_abs_le (inner ℝ (h2.toLp h) (k2.toLp _)), abs_real_inner_le_norm (h2.toLp h) (k2.toLp _)]) (real_inner_le_norm _ _)
  rw [e1]
  apply abs_le_of_sq_le_sq _ (by positivity)
  rw [mul_pow, Real.sq_sqrt (by positivity)]
  calc _ ≤ _ := cs
    _ ≤ Q * (C * R ^ 2 * ‖T R φ‖ ^ 2) := mul_le_mul_of_nonneg_left hm hQ0
    _ = _ := by ring

/-- A1. a body without total mass is the weak divergence of a square integrable field that is zero outside a ball -/
theorem boundedSource : FEX6.BoundedSource := by
  intro h hh h0
  obtain ⟨R, hR, hs⟩ : ∃ R : ℝ, 0 < R ∧ ∀ x, R ≤ ‖x‖ → h x = 0 := by
    obtain ⟨r, hr⟩ := hh.2.1.isCompact.isBounded.subset_ball (0 : Space)
    refine ⟨max r 1, by positivity, fun x hx => ?_⟩
    by_contra hn
    have h1 : ‖x‖ < r := by simpa using hr (subset_tsupport h hn)
    linarith [le_max_left r 1]
  obtain ⟨C, hC⟩ := source_bound hh h0 hR hs
  let l : tests →ₗ[ℝ] ℝ :=
    { toFun := fun φ => - ∫ x, h x * (φ : Space → ℝ) x
      map_add' := fun φ ψ => by
        simp only [Submodule.coe_add, Pi.add_apply, mul_add]
        rw [integral_add (body_mul hh φ.2.1.continuous φ.2.2) (body_mul hh ψ.2.1.continuous ψ.2.2), neg_add]
      map_smul' := fun c φ => by
        simp only [Submodule.coe_smul, Pi.smul_apply, smul_eq_mul, RingHom.id_apply, mul_left_comm _ c]
        rw [integral_const_mul]; ring }
  obtain ⟨w, hw⟩ := riesz (T R) l C (fun φ => by simpa [l] using hC φ)
  have hB : IsFiniteMeasure (volume.restrict (ball (0 : Space) R)) := ⟨by rw [Measure.restrict_apply_univ]; exact measure_ball_lt_top⟩
  have w2 : MemLp (w : Space → Space) 2 (volume.restrict (ball (0 : Space) R)) := Lp.memLp w
  have W2 : MemLp ((ball (0 : Space) R).indicator (w : Space → Space)) 2 volume := (memLp_indicator_iff_restrict measurableSet_ball).2 w2
  have W1 : Integrable ((ball (0 : Space) R).indicator (w : Space → Space)) volume :=
    (integrable_indicator_iff measurableSet_ball).2 (w2.integrable (by norm_num))
  refine ⟨(ball (0 : Space) R).indicator (w : Space → Space), ⟨W2.1, W1.norm, FEX5.F.sq_int W2⟩, ⟨R, fun x hx => ?_⟩, fun φ hφ => ?_⟩
  · exact Set.indicator_of_notMem (by simpa using hx) _
  · have k := hw ⟨φ, hφ⟩
    rw [L2.inner_def] at k
    change _ = - ∫ x, h x * φ x at k
    rw [← k, ← integral_indicator measurableSet_ball]
    have e : (fun x => inner ℝ ((ball (0 : Space) R).indicator (w : Space → Space) x) (gradient φ x)) =
        (ball (0 : Space) R).indicator fun x => inner ℝ ((w : Space → Space) x) (gradient φ x) := by
      funext x
      by_cases hx : x ∈ ball (0 : Space) R
      · simp only [Set.indicator_of_mem hx]
      · simp only [Set.indicator_of_notMem hx, inner_zero_left]
    rw [e, integral_indicator measurableSet_ball, integral_indicator measurableSet_ball]
    refine integral_congr_ae ?_
    filter_upwards [((grad_L2 hφ).restrict (ball (0 : Space) R)).coeFn_toLp] with x hx
    change _ = inner ℝ _ ((((grad_L2 hφ).restrict (ball (0 : Space) R)).toLp _ : Space → Space) x)
    rw [hx]

/-- the round lump's equation, the source field and the minimiser's equation add up to the body's equation -/
lemma solves_add {K : SOB1.Coef} {f f0 : Space → ℝ} {p q H : Space → Space} (hf : Body f) (h0 : Continuous f0)
    (hS : Solves K f0 p) (Hc : Source volume H) (Hw : ∀ φ, Test φ → (∫ x, inner ℝ (H x) (gradient φ x)) = - ∫ x, (f x - f0 x) * φ x)
    (qw : ∀ φ : Space → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ →
        Integrable (fun x => inner ℝ (K.Df (p x + q x) - K.Df (p x) - H x) (gradient φ x)) volume ∧
        (∫ x, inner ℝ (K.Df (p x + q x) - K.Df (p x) - H x) (gradient φ x)) = 0) : Solves K f (fun x => p x + q x) := by
  intro φ hφ
  obtain ⟨a1, a2⟩ := qw φ hφ.1 hφ.2
  obtain ⟨b1, b2⟩ := hS φ hφ
  have H2 : MemLp H 2 volume := (memLp_two_iff_integrable_sq_norm Hc.measurable).2 Hc.second
  have c1 : Integrable (fun x => inner ℝ (H x) (gradient φ x)) volume := by
    refine (L2.integrable_inner (𝕜 := ℝ) (H2.toLp H) ((grad_L2 hφ).toLp _)).congr ?_
    filter_upwards [H2.coeFn_toLp, (grad_L2 hφ).coeFn_toLp] with x hx hy
    rw [hx, hy]
  have d := Hw φ hφ
  have eq1 : (fun x => inner ℝ (K.Df (p x + q x)) (gradient φ x)) = fun x => (inner ℝ (K.Df (p x + q x) - K.Df (p x) - H x) (gradient φ x) +
      inner ℝ (K.Df (p x)) (gradient φ x)) + inner ℝ (H x) (gradient φ x) := by
    funext x; simp only [inner_sub_left]; ring
  have k1 : Integrable (fun x => f x * φ x) volume := body_mul hf hφ.1.continuous hφ.2
  have k0 : Integrable (fun x => f0 x * φ x) volume := (h0.mul hφ.1.continuous).integrable_of_hasCompactSupport hφ.2.mul_left
  have ab : Integrable (fun x => inner ℝ (K.Df (p x + q x) - K.Df (p x) - H x) (gradient φ x) + inner ℝ (K.Df (p x)) (gradient φ x)) volume := a1.add b1
  refine ⟨by rw [eq1]; exact ab.add c1, ?_⟩
  rw [eq1, integral_add ab c1, integral_add a1 b1, a2, b2, d]
  simp only [sub_mul]
  rw [integral_sub k1 k0]; ring

/-- a body less a continuous lump is a body -/
lemma body_sub {f f0 : Space → ℝ} (hf : Body f) (h0 : Continuous f0) (c0 : HasCompactSupport f0) : Body fun x => f x - f0 x := by
  obtain ⟨hm, hc, m, hb⟩ := hf
  obtain ⟨m0, hb0⟩ := h0.bounded_above_of_compact_support c0
  refine ⟨hm.sub h0.measurable, hc.sub c0, m + m0, fun x => ?_⟩
  have h1 := hb0 x
  rw [Real.norm_eq_abs] at h1
  exact (abs_sub _ _).trans (add_le_add (hb x) h1)

/-- A2. every isolated body, edges and jumps allowed, has a field -/
theorem bodyField (hA : FEX6.BoundedSource) (K : SOB1.Coef) : FEX6.BodyField K := by
  intro f hf hf0
  obtain ⟨f0, u0, p, s0, c0, n0, ro, hM, hRd, hP, hS⟩ := FEX1.A23.roundReference K (∫ x, f x) (integral_nonneg hf0)
  have i0 : Integrable f0 volume := s0.continuous.integrable_of_hasCompactSupport c0
  obtain ⟨H, Hs, -, Hw⟩ := hA (fun x => f x - f0 x) (body_sub hf s0.continuous c0) (by rw [integral_sub (body_int hf) i0, hM, sub_self])
  obtain ⟨q, qm, -, qs, qw⟩ := Astra63.Gap.whole_space K hRd.cont Hs
  obtain ⟨v, hv⟩ := FEX1.B.hasPotential K q qm.1.meas qm.1.approx fun R => qs _ measure_ball_lt_top
  have e : (fun x => p x + q x - p x) = q := by funext x; abel
  refine ⟨fun x => p x + q x, ⟨fun x => u0 x + v x, FEX1.C.Potential.add hP hv⟩, solves_add hf s0.continuous hS Hs Hw qw, f0, p,
    ⟨s0, c0, n0, ro, hM, hRd, hS⟩, ?_⟩
  rw [e]; exact qm.1.finite

end FEX6.A

/-- A1 -/
theorem FEX6.boundedSource : FEX6.BoundedSource := FEX6.A.boundedSource

/-- A2, from A1 -/
theorem FEX6.bodyField (hA : FEX6.BoundedSource) (K : SOB1.Coef) : FEX6.BodyField K := FEX6.A.bodyField hA K

#print axioms FEX6.boundedSource
#print axioms FEX6.bodyField
