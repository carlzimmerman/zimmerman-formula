import FEX1_Main
import FEX2_P
import FEX2_M
import FEX2_U

/-! FEX2, the main statements from the parts: one field for one isolated body, and for a round body that field is the law. -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
namespace FEX2.C
open Astra63.Gap (Space gradients Minimizer energy)
open FEX1 (Test Potential Solves Round)

/-- the size of a round lump's field where all the mass M is inside r: the positive root of t^2/(a0+t) = M/(4 pi r^2 d) -/
def yy (K : SOB1.Coef) (M r : ℝ) : ℝ := M / (4 * Real.pi * r ^ 2 * (2 * K.c / K.a0 ^ 2))
def tt (a y : ℝ) : ℝ := (y + √(y ^ 2 + 4 * a * y)) / 2
def ss (K : SOB1.Coef) (M r : ℝ) : ℝ := tt K.a0 (yy K M r)

lemma dpos (K : SOB1.Coef) : 0 < 2 * K.c / K.a0 ^ 2 := by have := K.c_pos; have := K.a0_pos; positivity

lemma yy_nonneg (K : SOB1.Coef) {M : ℝ} (hM : 0 ≤ M) (r : ℝ) : 0 ≤ yy K M r := by
  unfold yy; have := dpos K; positivity

lemma tt_nonneg {a y : ℝ} (hy : 0 ≤ y) : 0 ≤ tt a y := by unfold tt; positivity

lemma tt_mono {a y z : ℝ} (ha : 0 < a) (hy : 0 ≤ y) (h : y ≤ z) : tt a y ≤ tt a z := by
  unfold tt
  have : √(y ^ 2 + 4 * a * y) ≤ √(z ^ 2 + 4 * a * z) := Real.sqrt_le_sqrt (by nlinarith)
  linarith

lemma tt_four {a y : ℝ} (ha : 0 < a) (hy : 0 ≤ y) : tt a (4 * y) ≤ 4 * tt a y := by
  unfold tt
  have : √((4 * y) ^ 2 + 4 * a * (4 * y)) ≤ 4 * √(y ^ 2 + 4 * a * y) := by
    apply Real.sqrt_le_iff.2
    refine ⟨by positivity, ?_⟩
    rw [mul_pow 4 (√_), Real.sq_sqrt (by positivity)]
    nlinarith [mul_nonneg ha.le hy]
  linarith

/-- the root is the only nonnegative one -/
lemma tt_unique {a y t : ℝ} (ha : 0 < a) (ht : 0 ≤ t) (h : t ^ 2 / (a + t) = y) : t = tt a y := by
  have h1 : t ^ 2 = y * (a + t) := by rw [← h]; field_simp
  have hy : 0 ≤ y := by rw [← h]; positivity
  have h2 : y ^ 2 + 4 * a * y = (2 * t - y) ^ 2 := by nlinarith
  have h3 : 0 ≤ 2 * t - y := by
    by_contra hn
    push Not at hn
    nlinarith [mul_nonneg hy ha.le]
  unfold tt; rw [h2, Real.sqrt_sq h3]; ring

/-- outside its matter a round lump's field depends on the mass alone -/
theorem far {K : SOB1.Coef} {M : ℝ} {f0 : Space → ℝ} {p : Space → Space} (h : RoundLump K M f0 p) :
    ∃ R1 : ℝ, 0 < R1 ∧ ∀ x, R1 ≤ ‖x‖ → ‖p x‖ = ss K M ‖x‖ ∧ p x = (ss K M ‖x‖ / ‖x‖) • x := by
  obtain ⟨R, hR⟩ := (h.compact.isCompact.isBounded).subset_ball (0 : Space)
  refine ⟨max R 1, by positivity, fun x hx => ?_⟩
  have hx0 : 0 < ‖x‖ := lt_of_lt_of_le (by positivity) hx
  have hi : (∫ y in ball (0 : Space) ‖x‖, f0 y) = M := by
    rw [← h.mass, setIntegral_eq_integral_of_forall_compl_eq_zero]
    intro y hy
    by_contra hn
    exact hy (ball_subset_ball ((le_max_left _ _).trans hx) (hR (subset_tsupport _ hn)))
  have hl := h.field.law x (norm_pos_iff.1 hx0)
  rw [hi] at hl
  have hd := dpos K
  have hs : ‖p x‖ = ss K M ‖x‖ := by
    apply tt_unique K.a0_pos (norm_nonneg _)
    have hA : 0 < 4 * Real.pi * ‖x‖ ^ 2 * (2 * K.c / K.a0 ^ 2) := by positivity
    unfold yy
    rw [eq_div_iff hA.ne', ← hl]; ring
  refine ⟨hs, ?_⟩
  obtain ⟨k, hk, hp⟩ := h.field.along x
  have : ‖p x‖ = k * ‖x‖ := by rw [hp, norm_smul, Real.norm_of_nonneg hk]
  rw [← hs, this, mul_div_assoc, div_self hx0.ne', mul_one]; exact hp

lemma mass_nonneg {K : SOB1.Coef} {M : ℝ} {f0 : Space → ℝ} {p : Space → Space} (h : RoundLump K M f0 p) : 0 ≤ M := by
  rw [← h.mass]; exact integral_nonneg h.nonneg

lemma ss_anti (K : SOB1.Coef) {M : ℝ} (hM : 0 ≤ M) {R1 : ℝ} (h1 : 0 < R1) : AntitoneOn (ss K M) (Set.Ici R1) := by
  intro r hr t ht hrt
  have hr0 : 0 < r := lt_of_lt_of_le h1 hr
  have hd := dpos K
  apply tt_mono K.a0_pos (yy_nonneg K hM _)
  unfold yy
  apply div_le_div_of_nonneg_left hM (by positivity)
  gcongr

lemma ss_four (K : SOB1.Coef) {M : ℝ} (hM : 0 ≤ M) {r : ℝ} (hr : 0 < r) : ss K M r ≤ 4 * ss K M (2 * r) := by
  have : yy K M r = 4 * yy K M (2 * r) := by
    unfold yy; have := dpos K; field_simp; ring
  unfold ss; rw [this]
  exact tt_four K.a0_pos (yy_nonneg K hM _)

lemma energy_le (K : SOB1.Coef) (p q : Space → Space) (x : Space) : energy K p q x ≤ 6 * K.c / K.a0 ^ 2 * ‖q x‖ ^ 2 := by
  have h := (Spine4.S2b.formB_bregman_two_sided K (p x) (q x)).2
  have ha := K.a0_pos
  have hc := K.c_pos
  refine h.trans ?_
  have hpn := norm_nonneg (p x)
  have hqn := norm_nonneg (q x)
  have h1 : (‖p x‖ + ‖q x‖) / (K.a0 + (‖p x‖ + ‖q x‖)) ≤ 1 := by rw [div_le_one (by linarith)]; linarith
  have h2 : (‖p x‖ + ‖q x‖) / (K.a0 + (‖p x‖ + ‖q x‖)) * ‖q x‖ ^ 2 ≤ 1 * ‖q x‖ ^ 2 := mul_le_mul_of_nonneg_right h1 (sq_nonneg _)
  have h3 : 0 ≤ 6 * (K.c / K.a0 ^ 2) := by positivity
  calc _ ≤ 6 * (K.c / K.a0 ^ 2) * (1 * ‖q x‖ ^ 2) := mul_le_mul_of_nonneg_left h2 h3
    _ = _ := by ring

/-- finite energy does not depend on which round lump is used -/
theorem same_class {K : SOB1.Coef} {M : ℝ} {f0 f1 : Space → ℝ} {p p' g : Space → Space} (h : RoundLump K M f0 p) (h' : RoundLump K M f1 p')
    (hg : AEStronglyMeasurable g volume) (hs : ∀ R : ℝ, IntegrableOn (fun x => ‖g x‖ ^ 2) (ball 0 R) volume)
    (hi : Integrable (energy K p' (fun x => g x - p' x)) volume) : Integrable (energy K p (fun x => g x - p x)) volume := by
  obtain ⟨R1, r1, e1⟩ := far h
  obtain ⟨R2, r2, e2⟩ := far h'
  have hpm := h.field.cont.aestronglyMeasurable (μ := (volume : Measure Space))
  have hme : AEStronglyMeasurable (energy K p (fun x => g x - p x)) volume := Astra63.Gap.energy_meas K hpm (hg.sub hpm)
  rw [← integrableOn_univ, ← Set.union_compl_self (ball (0 : Space) (max R1 R2)), integrableOn_union]
  constructor
  · have hb : IntegrableOn (fun x => ‖p x‖ ^ 2) (ball (0 : Space) (max R1 R2)) volume :=
      ((h.field.cont.norm.pow 2).continuousOn.integrableOn_compact (isCompact_closedBall (0 : Space) (max R1 R2))).mono_set ball_subset_closedBall
    have hu := (((hs (max R1 R2)).const_mul 2).add (hb.const_mul 2)).const_mul (6 * K.c / K.a0 ^ 2)
    apply hu.mono' hme.restrict
    refine Eventually.of_forall fun x => ?_
    rw [Real.norm_of_nonneg (Astra63.Gap.energy_nn K p _ x)]
    refine (energy_le K p _ x).trans ?_
    have hc : 0 ≤ 6 * K.c / K.a0 ^ 2 := by have := K.c_pos; have := K.a0_pos; positivity
    apply mul_le_mul_of_nonneg_left _ hc
    change ‖g x - p x‖ ^ 2 ≤ 2 * ‖g x‖ ^ 2 + 2 * ‖p x‖ ^ 2
    nlinarith [norm_sub_le (g x) (p x), sq_nonneg (‖g x‖ - ‖p x‖), norm_nonneg (g x - p x), norm_nonneg (g x), norm_nonneg (p x)]
  · apply (hi.integrableOn (s := (ball (0 : Space) (max R1 R2))ᶜ)).congr_fun _ measurableSet_ball.compl
    intro x hx
    have hx' : max R1 R2 ≤ ‖x‖ := by simpa using hx
    have : p x = p' x := by
      rw [(e1 x ((le_max_left _ _).trans hx')).2, (e2 x ((le_max_right _ _).trans hx')).2]
    change Spine4.S2b.formBBregman K (p' x) (g x - p' x) = Spine4.S2b.formBBregman K (p x) (g x - p x)
    rw [this]

/-- two fields of one isolated body agree -/
theorem unique (hU : ∀ K, UniqueCore K) {K : SOB1.Coef} {f : Space → ℝ} {g g' : Space → Space} (h : Isolated K f g) (h' : Isolated K f g') :
    g =ᵐ[volume] g' := by
  obtain ⟨⟨u, hu⟩, hs, f0, p, hr, he⟩ := h
  obtain ⟨⟨u', hu'⟩, hs', f1, p', hr', he'⟩ := h'
  have he2 := same_class hr hr' hu'.meas_g hu'.sq_g he'
  obtain ⟨R1, r1, e1⟩ := far hr
  have hM := mass_nonneg hr
  exact hU K f g g' p (ss K (∫ x, f x)) R1 hr.field.cont r1 (fun r => tt_nonneg (yy_nonneg K hM r)) (ss_anti K hM r1)
    (fun r hr' => ss_four K hM (lt_of_lt_of_le r1 hr')) (fun x hx => (e1 x hx).1) ⟨u, hu⟩ ⟨u', hu'⟩ hs hs' he he2

/-- the round lump's equation, the vector source and the minimiser's equation add up to the body's equation -/
lemma solves_add {K : SOB1.Coef} {f f0 : Space → ℝ} {p q H : Space → Space} (hf : Continuous f) (h0 : Continuous f0)
    (hS : Solves K f0 p) (Hc : Continuous H) (Hw : ∀ φ, Test φ → (∫ x, inner ℝ (H x) (gradient φ x)) = - ∫ x, (f x - f0 x) * φ x)
    (qw : ∀ φ : Space → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ →
        Integrable (fun x => inner ℝ (K.Df (p x + q x) - K.Df (p x) - H x) (gradient φ x)) volume ∧
        (∫ x, inner ℝ (K.Df (p x + q x) - K.Df (p x) - H x) (gradient φ x)) = 0) : Solves K f (fun x => p x + q x) := by
  intro φ hφ
  obtain ⟨a1, a2⟩ := qw φ hφ.1 hφ.2
  obtain ⟨b1, b2⟩ := hS φ hφ
  obtain ⟨gc, gs⟩ := FEX1.C.grad_cont hφ
  have c1 : Integrable (fun x => inner ℝ (H x) (gradient φ x)) volume := by
    apply (Hc.inner gc).integrable_of_hasCompactSupport
    apply gs.mono
    intro x hx h0
    exact hx (by simp only [h0, inner_zero_right])
  have d := Hw φ hφ
  have eq1 : (fun x => inner ℝ (K.Df (p x + q x)) (gradient φ x)) = fun x => (inner ℝ (K.Df (p x + q x) - K.Df (p x) - H x) (gradient φ x) +
      inner ℝ (K.Df (p x)) (gradient φ x)) + inner ℝ (H x) (gradient φ x) := by
    funext x; simp only [inner_sub_left]; ring
  have k1 : Integrable (fun x => f x * φ x) volume := (hf.mul hφ.1.continuous).integrable_of_hasCompactSupport hφ.2.mul_left
  have k0 : Integrable (fun x => f0 x * φ x) volume := (h0.mul hφ.1.continuous).integrable_of_hasCompactSupport hφ.2.mul_left
  have ab : Integrable (fun x => inner ℝ (K.Df (p x + q x) - K.Df (p x) - H x) (gradient φ x) + inner ℝ (K.Df (p x)) (gradient φ x)) volume := a1.add b1
  refine ⟨by rw [eq1]; exact ab.add c1, ?_⟩
  rw [eq1, integral_add ab c1, integral_add a1 b1, a2, b2, d]
  simp only [sub_mul]
  rw [integral_sub k1 k0]; ring

/-- every isolated body has a field -/
theorem exists_field (K : SOB1.Coef) (f : Space → ℝ) (hf : Continuous f) (hfc : HasCompactSupport f) (hf0 : ∀ x, 0 ≤ f x) : ∃ g, Isolated K f g := by
  obtain ⟨f0, u0, p, s0, c0, n0, ro, hM, hRd, hP, hS⟩ := FEX1.A23.roundReference K (∫ x, f x) (integral_nonneg hf0)
  have i0 : Integrable f0 volume := s0.continuous.integrable_of_hasCompactSupport c0
  have i1 : Integrable f volume := hf.integrable_of_hasCompactSupport hfc
  obtain ⟨H, Hc, Hs, Hw⟩ := FEX1.A1.vectorSource (fun x => f x - f0 x) (hf.sub s0.continuous) (hfc.sub c0) (by rw [integral_sub i1 i0, hM, sub_self])
  obtain ⟨q, qm, -, qs, qw⟩ := Astra63.Gap.whole_space K hRd.cont (Astra63.Gap.compact_source Hc Hs)
  obtain ⟨v, hv⟩ := FEX1.B.hasPotential K q qm.1.meas qm.1.approx fun R => qs _ measure_ball_lt_top
  have e : (fun x => p x + q x - p x) = q := by funext x; abel
  refine ⟨fun x => p x + q x, ⟨fun x => u0 x + v x, FEX1.C.Potential.add hP hv⟩, solves_add hf s0.continuous hS Hc Hw qw, f0, p,
    ⟨s0, c0, n0, ro, hM, hRd, hS⟩, ?_⟩
  rw [e]; exact qm.1.finite

theorem oneField (hU : ∀ K, UniqueCore K) (K : SOB1.Coef) : OneField K := by
  intro f hf hfc hf0
  obtain ⟨g, hg⟩ := exists_field K f hf hfc hf0
  exact ⟨g, hg, fun g' h' => unique hU h' hg⟩

theorem roundIsLaw (hU : ∀ K, UniqueCore K) (K : SOB1.Coef) : RoundIsLaw K := by
  intro f hf hfc hf0 hr
  obtain ⟨u, p, hR, hP, hS⟩ := FEX1.A23.roundGalaxy K f hf hfc hf0 hr
  refine ⟨p, hR, fun g hg => unique hU hg ⟨⟨u, hP⟩, hS, f, p, ⟨hf, hfc, hf0, hr, rfl, hR, hS⟩, ?_⟩⟩
  have : energy K p (fun x => p x - p x) = fun _ => (0 : ℝ) := by
    funext x; simp [energy, Spine4.S2b.formBBregman]
  rw [this]; exact integrable_zero _ _ _
end FEX2.C

/-- the main statement: an isolated body of any shape has exactly one field -/
theorem FEX2.oneField (K : SOB1.Coef) : FEX2.OneField K := FEX2.C.oneField (FEX2.U.uniqueCore FEX2.P.modularPoincare FEX2.M.smoothApprox) K

/-- and if the body is round, that one field is the law -/
theorem FEX2.roundIsLaw (K : SOB1.Coef) : FEX2.RoundIsLaw K := FEX2.C.roundIsLaw (FEX2.U.uniqueCore FEX2.P.modularPoincare FEX2.M.smoothApprox) K

#print axioms FEX2.oneField
#print axioms FEX2.roundIsLaw
