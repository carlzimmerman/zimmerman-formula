import FEX5_Main
import FEX5_Sharp
import Mathlib
/-! Independent review of FEX5, written by a reader who wrote none of the proofs. Both targets again from scratch, honest consequences, and statements that must be false. Definitions from Mathlib notions alone; nothing of FEX/SOB1/Astra occurs in `Final` or the defs before it. -/
noncomputable section
namespace Rev
abbrev E3 := EuclideanSpace ℝ (Fin 3)
def Tst (φ : E3 → ℝ) : Prop := ContDiff ℝ (((⊤ : ℕ∞) : WithTop ℕ∞)) φ ∧ HasCompactSupport φ
def flux (a0 : ℝ) (w : E3) : E3 := (‖w‖ / (a0 + ‖w‖)) • w
/-- a primitive of flux/(4 pi G) -/
def W (G a0 : ℝ) (w : E3) : ℝ := a0 ^ 2 / (8 * Real.pi * G) * ((‖w‖ / a0) ^ 2 - 2 * (‖w‖ / a0) + 2 * Real.log (1 + ‖w‖ / a0))
def Pot (u : E3 → ℝ) (g : E3 → E3) : Prop :=
  MeasureTheory.AEStronglyMeasurable u MeasureTheory.volume ∧ MeasureTheory.AEStronglyMeasurable g MeasureTheory.volume ∧
  (∀ R : ℝ, MeasureTheory.IntegrableOn (fun x => u x ^ 2) (Metric.ball 0 R) MeasureTheory.volume) ∧
  (∀ R : ℝ, MeasureTheory.IntegrableOn (fun x => ‖g x‖ ^ 2) (Metric.ball 0 R) MeasureTheory.volume) ∧
  ∀ ψ, Tst ψ → ∀ v : E3, MeasureTheory.integral MeasureTheory.volume (fun x => u x * inner ℝ (gradient ψ x) v) =
    - MeasureTheory.integral MeasureTheory.volume (fun x => ψ x * inner ℝ (g x) v)
def Sol (G a0 : ℝ) (ρ : E3 → ℝ) (g : E3 → E3) : Prop := ∀ φ, Tst φ →
  MeasureTheory.Integrable (fun x => inner ℝ (flux a0 (g x)) (gradient φ x)) MeasureTheory.volume ∧
  MeasureTheory.integral MeasureTheory.volume (fun x => inner ℝ (flux a0 (g x)) (gradient φ x)) =
    -(4 * Real.pi * G) * MeasureTheory.integral MeasureTheory.volume (fun x => ρ x * φ x)
/-- a round smooth lump f0 of the mass of ρ, its field p by the law -/
def Lump (G a0 : ℝ) (ρ f0 : E3 → ℝ) (p : E3 → E3) : Prop :=
  ContDiff ℝ (((⊤ : ℕ∞) : WithTop ℕ∞)) f0 ∧ HasCompactSupport f0 ∧ (∀ x, 0 ≤ f0 x) ∧ (∀ x y, ‖x‖ = ‖y‖ → f0 x = f0 y) ∧
  MeasureTheory.integral MeasureTheory.volume f0 = MeasureTheory.integral MeasureTheory.volume ρ ∧ Continuous p ∧
  (∀ x, ∃ k : ℝ, 0 ≤ k ∧ p x = k • x) ∧
  (∀ x, x ≠ 0 → ‖p x‖ ^ 2 / (a0 + ‖p x‖) = G * (MeasureTheory.integral (MeasureTheory.volume.restrict (Metric.ball 0 ‖x‖)) f0) / ‖x‖ ^ 2) ∧ Sol G a0 f0 p
def Iso (G a0 : ℝ) (ρ : E3 → ℝ) (g : E3 → E3) : Prop := (∃ u, Pot u g) ∧ Sol G a0 ρ g ∧ ∃ f0 p, Lump G a0 ρ f0 p ∧
  MeasureTheory.Integrable (fun x => W G a0 (g x) - W G a0 (p x) - (4 * Real.pi * G)⁻¹ * inner ℝ (flux a0 (p x)) (g x - p x)) MeasureTheory.volume

/-- target 1, from scratch, and global instead of ball by ball -/
def Final1 : Prop := ∀ (G a0 : ℝ), 0 < G → 0 < a0 → ∀ (ρ u : E3 → ℝ) (g : E3 → E3), Continuous ρ → HasCompactSupport ρ → Pot u g → Sol G a0 ρ g →
  ∃ φ : E3 → ℝ, ContDiff ℝ 1 φ ∧ (∀ᵐ x ∂(MeasureTheory.volume : MeasureTheory.Measure E3), φ x = u x) ∧
    (∀ᵐ x ∂(MeasureTheory.volume : MeasureTheory.Measure E3), gradient φ x = g x) ∧ (∀ x, HasGradientAt φ (gradient φ x) x) ∧ Continuous (fun x => gradient φ x)
/-- target 2, from scratch -/
def Final2 : Prop := ∀ (G a0 : ℝ), 0 < G → 0 < a0 → ∀ ρ : E3 → ℝ, Continuous ρ → HasCompactSupport ρ → (∀ x, 0 ≤ ρ x) →
  ∃ g : E3 → E3, Continuous g ∧ Iso G a0 ρ g ∧ (∃ u : E3 → ℝ, ContDiff ℝ 1 u ∧ ∀ x, HasGradientAt u (g x) x) ∧
    ∀ g', Iso G a0 ρ g' → Continuous g' → ∀ x, g' x = g x

open MeasureTheory Metric Filter Topology
open scoped ContDiff
variable {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0)
lemma pot_iff {u : E3 → ℝ} {g : E3 → E3} : Pot u g ↔ FEX1.Potential u g :=
  ⟨fun h => ⟨h.1, h.2.1, h.2.2.1, h.2.2.2.1, h.2.2.2.2⟩, fun h => ⟨h.1, h.2, h.3, h.4, h.5⟩⟩
include hG ha
lemma df (w : E3) : (FEX2.law G a0 hG ha).Df w = (4 * Real.pi * G)⁻¹ • flux a0 w := by
  rw [FEX1.A23.Df_eq, FEX2.law_d, flux, smul_smul]; rfl
lemma pf (w : E3) : (FEX2.law G a0 hG ha).Pf w = W G a0 w := by
  have h : ‖(FEX2.law G a0 hG ha).a0⁻¹ • w‖ = ‖w‖ / a0 := (FEX2.law G a0 hG ha).norm_scale w
  unfold SOB1.Coef.Pf; rw [h]; rfl
lemma sol_iff {ρ : E3 → ℝ} {g : E3 → E3} : Sol G a0 ρ g ↔ FEX1.Solves (FEX2.law G a0 hG ha) ρ g := by
  have hp : (4 * Real.pi * G) ≠ 0 := by have := Real.pi_pos; positivity
  have e : ∀ φ : E3 → ℝ, (fun x => inner ℝ ((FEX2.law G a0 hG ha).Df (g x)) (gradient φ x)) =
      fun x => (4 * Real.pi * G)⁻¹ * inner ℝ (flux a0 (g x)) (gradient φ x) := fun φ => by
    funext x; rw [df hG ha, real_inner_smul_left]
  constructor
  · intro h φ hφ
    obtain ⟨h1, h2⟩ := h φ hφ
    rw [e]; refine ⟨h1.const_mul _, ?_⟩
    rw [integral_const_mul, h2]; field_simp
  · intro h φ hφ
    obtain ⟨h1, h2⟩ := h φ hφ
    rw [e] at h1 h2
    refine ⟨(integrable_const_mul_iff (IsUnit.mk0 _ (inv_ne_zero hp)) _).1 h1, ?_⟩
    rw [integral_const_mul, inv_mul_eq_iff_eq_mul₀ hp] at h2
    rw [h2]; ring
lemma lump_iff {ρ f0 : E3 → ℝ} {p : E3 → E3} : Lump G a0 ρ f0 p ↔ FEX2.RoundLump (FEX2.law G a0 hG ha) (∫ x, ρ x) f0 p := by
  have hp := Real.pi_pos
  constructor
  · rintro ⟨h1, h2, h3, h4, h5, h6, h7, h8, h9⟩
    refine ⟨h1, h2, h3, h4, h5, ⟨h6, h7, fun x hx => ?_⟩, (sol_iff hG ha).1 h9⟩
    have hx' : ‖x‖ ≠ 0 := norm_ne_zero_iff.2 hx
    rw [FEX2.law_d]
    change 4 * Real.pi * ‖x‖ ^ 2 * (4 * Real.pi * G)⁻¹ * (‖p x‖ ^ 2 / (a0 + ‖p x‖)) = _
    rw [h8 x hx]; field_simp
  · intro h
    exact ⟨h.smooth, h.compact, h.nonneg, h.round, h.mass, h.field.cont, h.field.along, FEX2.round_law G a0 hG ha h.field, (sol_iff hG ha).2 h.solves⟩
lemma iso_iff {ρ : E3 → ℝ} {g : E3 → E3} : Iso G a0 ρ g ↔ FEX2.Isolated (FEX2.law G a0 hG ha) ρ g := by
  have e : ∀ p : E3 → E3, (fun x => W G a0 (g x) - W G a0 (p x) - (4 * Real.pi * G)⁻¹ * inner ℝ (flux a0 (p x)) (g x - p x)) =
      Astra63.Gap.energy (FEX2.law G a0 hG ha) p (fun x => g x - p x) := fun p => by
    funext x
    simp only [Astra63.Gap.energy, Spine4.S2b.formBBregman, add_sub_cancel]
    rw [pf hG ha, pf hG ha, df hG ha, real_inner_smul_left]
  constructor
  · rintro ⟨⟨u, hu⟩, h2, f0, p, h3, h4⟩
    exact ⟨⟨u, pot_iff.1 hu⟩, (sol_iff hG ha).1 h2, f0, p, (lump_iff hG ha).1 h3, e p ▸ h4⟩
  · rintro ⟨⟨u, hu⟩, h2, f0, p, h3, h4⟩
    exact ⟨⟨u, pot_iff.2 hu⟩, (sol_iff hG ha).2 h2, f0, p, (lump_iff hG ha).2 h3, (e p).symm ▸ h4⟩
omit hG ha

/-- the honest consequence: one C^1 version on ALL of space, value and gradient -/
theorem global (K : SOB1.Coef) {f u : E3 → ℝ} {g : E3 → E3} (hf : Continuous f) (hc : HasCompactSupport f) (hu : FEX1.Potential u g) (hs : FEX1.Solves K f g) :
    ∃ φ : E3 → ℝ, ContDiff ℝ 1 φ ∧ φ =ᵐ[volume] u ∧ (fun x => gradient φ x) =ᵐ[volume] g := by
  obtain ⟨v, v1, v2⟩ := FEX4.C.glue (FEX5.interiorC1 K f u g hf hc hu hs)
  obtain ⟨φ, p1, p2, p3⟩ := FEX5.classicalPotential u g (fun x => gradient v x) hu (FEX4.C.grad_continuous v1) v2
  exact ⟨φ, p1, p2, by simpa only [p3] using v2⟩

theorem final1 : Final1 := by
  intro G a0 hG ha ρ u g hc hs hu hS
  obtain ⟨φ, p1, p2, p3⟩ := global (FEX2.law G a0 hG ha) hc hs (pot_iff.1 hu) ((sol_iff hG ha).1 hS)
  exact ⟨φ, p1, p2, p3, fun x => (p1.differentiable (by norm_num) x).hasGradientAt, FEX4.C.grad_continuous p1⟩
theorem final2 : Final2 := by
  intro G a0 hG ha ρ hc hs h0
  obtain ⟨g, g1, g2, ⟨u, u1, u2⟩, g4⟩ := FEX5.oneSmoothField (FEX2.law G a0 hG ha) ρ hc hs h0
  exact ⟨g, g2, (iso_iff hG ha).2 g1, ⟨u, u1, fun x => u2 x ▸ (u1.differentiable (by norm_num) x).hasGradientAt⟩,
    fun g' h' c' x => congrFun (g4 g' ((iso_iff hG ha).1 h') c') x⟩

/-- every solution is essentially bounded on every ball -/
theorem bounded (K : SOB1.Coef) {f u : E3 → ℝ} {g : E3 → E3} (hf : Continuous f) (hc : HasCompactSupport f) (hu : FEX1.Potential u g) (hs : FEX1.Solves K f g) (R : ℝ) :
    ∃ C : ℝ, ∀ᵐ x ∂(volume : Measure E3), x ∈ ball (0 : E3) R → ‖g x‖ ≤ C ∧ |u x| ≤ C := by
  obtain ⟨φ, p1, p2, p3⟩ := global K hf hc hu hs
  obtain ⟨A, hA⟩ := (isCompact_closedBall (0 : E3) R).exists_bound_of_continuousOn (FEX4.C.grad_continuous p1).continuousOn
  obtain ⟨B, hB⟩ := (isCompact_closedBall (0 : E3) R).exists_bound_of_continuousOn p1.continuous.continuousOn
  refine ⟨max A B, ?_⟩
  filter_upwards [p2, p3] with x h1 h2 hx
  rw [← h1, ← h2]
  exact ⟨(hA x (ball_subset_closedBall hx)).trans (le_max_left _ _), (hB x (ball_subset_closedBall hx)).trans (le_max_right _ _)⟩

/-- for a round smooth body FEX5's field IS the law's field of FEX4, at every point -/
theorem agrees (K : SOB1.Coef) {f : E3 → ℝ} (hf : ContDiff ℝ ∞ f) (hc : HasCompactSupport f) (h0 : ∀ x, 0 ≤ f x) (hr : ∀ x y, ‖x‖ = ‖y‖ → f x = f y) :
    ∃ p u, FEX1.Round K f p ∧ FEX2.Isolated K f p ∧ Continuous p ∧ ContDiff ℝ 1 u ∧ (∀ x, gradient (𝕜 := ℝ) u x = p x) ∧
      ∀ g, FEX2.Isolated K f g → Continuous g → g = p := by
  obtain ⟨g, g1, g2, ⟨u, u1, u2⟩, g4⟩ := FEX5.oneSmoothField K f hf.continuous hc h0
  obtain ⟨p, r1, r2, r3, r4⟩ := FEX4.roundSmooth K f hf hc h0 hr
  have : g = p := r4 g g1 g2
  subst this; exact ⟨g, u, r1, g1, g2, u1, u2, g4⟩

/-- altered statement 2 is not only refused, it is FALSE -/
theorem mutant2_false (K : SOB1.Coef) : ¬ ∀ f : E3 → ℝ, Continuous f → HasCompactSupport f → (∀ x, 0 ≤ f x) →
    ∃ g, FEX2.Isolated K f g ∧ Continuous g ∧ (∃ u, ContDiff ℝ 2 u ∧ ∀ x, gradient (𝕜 := ℝ) u x = g x) ∧ ∀ g', FEX2.Isolated K f g' → Continuous g' → g' = g := by
  intro h
  let b : ContDiffBump (0 : E3) := ⟨1, 2, by norm_num, by norm_num⟩
  have hr : ∀ x y : E3, ‖x‖ = ‖y‖ → Real.smoothTransition (2 - ‖x‖ ^ 2) = Real.smoothTransition (2 - ‖y‖ ^ 2) := fun x y e => by rw [e]
  have hs : ContDiff ℝ ∞ fun x : E3 => Real.smoothTransition (2 - ‖x‖ ^ 2) := Real.smoothTransition.contDiff.comp (contDiff_const.sub (contDiff_norm_sq ℝ))
  have hc : HasCompactSupport fun x : E3 => Real.smoothTransition (2 - ‖x‖ ^ 2) :=
    HasCompactSupport.of_support_subset_isCompact (isCompact_closedBall (0 : E3) 2) fun x hx => by
      by_contra hn
      rw [mem_closedBall_zero_iff, not_le] at hn
      exact hx (Real.smoothTransition.zero_of_nonpos (by nlinarith))
  have h0 : ∀ x : E3, 0 ≤ Real.smoothTransition (2 - ‖x‖ ^ 2) := fun x => Real.smoothTransition.nonneg _
  obtain ⟨g, g1, -, ⟨u, u1, u2⟩, -⟩ := h _ hs.continuous hc h0
  have e : (fun x => gradient (𝕜 := ℝ) u x) = g := funext u2
  exact FEX5.Sh.no_C2_potential K _ hs hc h0 hr (Real.smoothTransition.pos_of_pos (by norm_num)) u (e.symm ▸ g1) u1

/-- a constant field solves the equation of empty space -/
lemma const_solves (K : SOB1.Coef) (v : E3) : FEX1.Solves K (fun _ => 0) (fun _ => v) := by
  intro φ hφ
  obtain ⟨gc, gs⟩ := FEX2.U.grad_cont hφ
  refine ⟨(continuous_const.inner gc).integrable_of_hasCompactSupport (gs.comp_left (g := fun z => inner ℝ (K.Df v) z) (inner_zero_right _)), ?_⟩
  have h : (∫ x, fderiv ℝ φ x (K.Df v)) = 0 := by
    have := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (μ := (volume : Measure E3)) (𝕜 := ℝ) (f := fun _ : E3 => (1 : ℝ)) (g := φ) (v := K.Df v)
      (by simp) (by simpa using (((hφ.1.continuous_fderiv (by simp)).clm_apply continuous_const).integrable_of_hasCompactSupport ((hφ.2.fderiv_apply (𝕜 := ℝ) (K.Df v)))))
      (by simpa using hφ.1.continuous.integrable_of_hasCompactSupport hφ.2) (fun _ _ => differentiableAt_const _) (fun x _ => hφ.1.differentiable (by simp) x)
    simpa using this
  simp only [zero_mul, integral_zero, neg_zero]
  rw [← h]; exact integral_congr_ae (Eventually.of_forall fun x => by
    change inner ℝ (K.Df v) (gradient φ x) = _
    rw [real_inner_comm, FEX2.U.grad_inner])

/-- FALSE: uniqueness of the continuous solution without the condition far away -/
theorem no_unique_without_far (K : SOB1.Coef) : ¬ ∀ f : E3 → ℝ, Continuous f → HasCompactSupport f → (∀ x, 0 ≤ f x) →
    ∃ g : E3 → E3, FEX1.Solves K f g ∧ Continuous g ∧ ∀ g', FEX1.Solves K f g' → Continuous g' → g' = g := by
  intro h
  obtain ⟨g, -, -, hu⟩ := h (fun _ => 0) continuous_const HasCompactSupport.zero (fun _ => le_rfl)
  have h1 := congrFun ((hu _ (const_solves K (FEX5.e 0)) continuous_const).trans (hu _ (const_solves K 0) continuous_const).symm) 0
  have : ‖FEX5.e 0‖ = 1 := by simp [FEX5.e]
  rw [h1] at this; simp at this

/-- FALSE: every field of an isolated body is itself continuous (only a version of it is) -/
theorem not_every_version (K : SOB1.Coef) : ¬ ∀ (f : E3 → ℝ) (g : E3 → E3), Continuous f → HasCompactSupport f → (∀ x, 0 ≤ f x) → FEX2.Isolated K f g → Continuous g := by
  intro h
  obtain ⟨g, g1, g2, -, -⟩ := FEX5.oneSmoothField K (fun _ => 0) continuous_const HasCompactSupport.zero (fun _ => le_rfl)
  have ae0 : ∀ᵐ x ∂(volume : Measure E3), x ≠ 0 := by simp [ae_iff]
  have e : Function.update g 0 (g 0 + FEX5.e 0) =ᵐ[volume] g := ae0.mono fun x hx => Function.update_of_ne hx _ _
  have h2 := FEX4.C.eq_of_continuous g2 (h _ _ continuous_const HasCompactSupport.zero (fun _ => le_rfl) (FEX4.C.isolated_congr g1 e)) e
  have h3 := congrFun h2 0
  rw [Function.update_self, add_eq_left] at h3
  have : ‖FEX5.e 0‖ = 1 := by simp [FEX5.e]
  rw [h3] at this; simp at this
end Rev
#print axioms Rev.final1
#print axioms Rev.final2
#print axioms Rev.bounded
#print axioms Rev.agrees
#print axioms Rev.mutant2_false
#print axioms Rev.no_unique_without_far
#print axioms Rev.not_every_version
