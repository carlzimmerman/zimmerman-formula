import FEX2_Main
import FEX2_twins
import FEX3_U
import FEX2_Physical
import Mathlib

/-! Tests of the content, written by the independent reviewer: the formulas by hand, an empty space, a constant field, a body of two lumps, the reversed sign. -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
namespace Rev
abbrev S := EuclideanSpace ℝ (Fin 3)

/-- flux density, by hand -/
def flux (d a : ℝ) (w : S) : S := (d * (‖w‖ / (a + ‖w‖))) • w
/-- antiderivative by hand -/
def Q (c a : ℝ) (w : S) : ℝ := c * ((‖w‖/a)^2 - 2*(‖w‖/a) + 2*Real.log (1 + ‖w‖/a))

lemma Df_hand (K : SOB1.Coef) (w : S) : K.Df w = flux (2*K.c/K.a0^2) K.a0 w := FEX1.A23.Df_eq K w
lemma Pf_hand (K : SOB1.Coef) (w : S) : K.Pf w = Q K.c K.a0 w := by
  unfold SOB1.Coef.Pf Q DRV1.LAT.fB; rw [K.norm_scale]
lemma en_hand (K : SOB1.Coef) (p q : S → S) (x : S) : Astra63.Gap.energy K p q x =
   Q K.c K.a0 (p x + q x) - Q K.c K.a0 (p x) - inner ℝ (flux (2*K.c/K.a0^2) K.a0 (p x)) (q x) := by
  simp only [Astra63.Gap.energy, Spine4.S2b.formBBregman, Pf_hand, Df_hand]

-- exact types
example : ∀ K : SOB1.Coef, FEX2.OneField K := FEX2.oneField
example : ∀ K : SOB1.Coef, FEX2.RoundIsLaw K := FEX2.roundIsLaw
example : ∀ K : SOB1.Coef, FEX3.MassFromAfar K := FEX3.U.massFromAfar
example : ∀ K : SOB1.Coef, ¬ FEX3.U.ReversedField K := FEX3.U.signMatters
example : FEX2.ModularPoincare := FEX2.P.modularPoincare
example : FEX2.SmoothApprox := FEX2.M.smoothApprox
-- the unfolded main statement
example (K : SOB1.Coef) : ∀ f : S → ℝ, Continuous f → HasCompactSupport f → (∀ x, 0 ≤ f x) → ∃ g : S → S,
   ((∃ u, FEX1.Potential u g) ∧ FEX1.Solves K f g ∧ ∃ f0 p, FEX2.RoundLump K (∫ x, f x) f0 p ∧
      Integrable (fun x => K.Pf (p x + (g x - p x)) - K.Pf (p x) - inner ℝ (K.Df (p x)) (g x - p x)) volume) ∧
   ∀ g', FEX2.Isolated K f g' → ∀ᵐ x, g' x = g x := FEX2.oneField K

theorem uniq {K : SOB1.Coef} {f : S → ℝ} {g g' : S → S} (h : FEX2.Isolated K f g) (h' : FEX2.Isolated K f g') : g =ᵐ[volume] g' :=
  FEX2.C.unique (FEX2.U.uniqueCore FEX2.P.modularPoincare FEX2.M.smoothApprox) h h'

/-- empty space: the field is zero -/
theorem empty_zero {K : SOB1.Coef} {g : S → S} (h : FEX2.Isolated K (fun _ => 0) g) : g =ᵐ[volume] 0 := by
  obtain ⟨p, hp, hu⟩ := FEX2.roundIsLaw K (fun _ => 0) contDiff_const HasCompactSupport.zero (fun _ => le_rfl) (fun _ _ _ => rfl)
  refine (hu g h).trans ?_
  have : ∀ᵐ x : S ∂volume, x ≠ 0 := by simp [ae_iff]
  filter_upwards [this] with x hx
  have h1 := hp.law x hx
  simp only [integral_zero] at h1
  have hd := FEX2.C.dpos K
  have ha := K.a0_pos
  have hx' := norm_pos_iff.2 hx
  have h2 : ‖p x‖ ^ 2 / (K.a0 + ‖p x‖) = 0 := (mul_eq_zero.1 h1).resolve_left (by positivity)
  have h3 := (div_eq_zero_iff.1 h2).resolve_right (by positivity)
  simpa using h3

/-- zero really is a member -/
theorem empty_has (K : SOB1.Coef) : ∃ g, FEX2.Isolated K (fun _ => 0) g ∧ g =ᵐ[volume] 0 := by
  obtain ⟨g, h, -⟩ := FEX2.oneField K _ continuous_const HasCompactSupport.zero (fun _ => le_rfl)
  exact ⟨g, h, empty_zero h⟩

theorem const_out (K : SOB1.Coef) {a : S} (ha : a ≠ 0) : ¬ FEX2.Isolated K (fun _ => 0) (fun _ => a) := by
  intro h
  obtain ⟨x, hx⟩ := (empty_zero h).exists
  exact ha hx

/-- directly from the energy clause, not via uniqueness: with the constant field the two other clauses hold and the energy clause alone fails -/
theorem const_only_energy (K : SOB1.Coef) {a : S} (ha : a ≠ 0) :
   (∃ u, FEX1.Potential u (fun _ => a)) ∧ FEX1.Solves K (fun _ => 0) (fun _ => a) ∧
   ∀ f0 p, FEX2.RoundLump K 0 f0 p → ¬ Integrable (Astra63.Gap.energy K p (fun x => a - p x)) volume := by
  obtain ⟨h1, h2⟩ := FEX2.Twins.const_ok K a
  refine ⟨h1, h2, fun f0 p hr hi => const_out K ha ⟨h1, h2, f0, p, by simpa using hr, hi⟩⟩

/-- no body has two such fields that differ by a constant -/
theorem shift_out {K : SOB1.Coef} {f : S → ℝ} {g : S → S} {a : S} (ha : a ≠ 0) (h : FEX2.Isolated K f g) : ¬ FEX2.Isolated K f (fun x => g x + a) := by
  intro h'
  obtain ⟨x, hx⟩ := (uniq h h').exists
  exact ha (by simpa using hx)

lemma Df_iso (K : SOB1.Coef) (L : S ≃ₗᵢ[ℝ] S) (w : S) : K.Df (L w) = L (K.Df w) := by
  rw [Df_hand, Df_hand]; simp [flux]

/-- a field with a symmetry has a source with that symmetry -/
theorem source_sym {K : SOB1.Coef} {f : S → ℝ} {g : S → S} (hf : Continuous f) (h : FEX1.Solves K f g) (L : S ≃ₗᵢ[ℝ] S)
    (hg : ∀ᵐ x, g (L x) = L (g x)) : ∀ x, f (L x) = f x := by
  have mp : MeasurePreserving L (volume : Measure S) volume := L.measurePreserving
  have key : FEX1.Solves K (fun x => f (L x)) g := by
    intro φ hφ
    let ψ : S → ℝ := fun x => φ (L.symm x)
    have hψ : FEX1.Test ψ := ⟨hφ.1.comp L.symm.contDiff, hφ.2.comp_homeomorph L.symm.toHomeomorph⟩
    have hgr : ∀ x, gradient φ x = L.symm (gradient ψ (L x)) := by
      intro x
      apply ext_inner_right ℝ
      intro v
      rw [L.symm.inner_map_eq_flip]
      have e : φ = ψ ∘ L := by funext y; simp [ψ]
      have hd : DifferentiableAt ℝ ψ (L x) := (hψ.1.differentiable (by simp)) _
      have : fderiv ℝ φ x v = fderiv ℝ ψ (L x) (L v) := by
        have hL : fderiv ℝ (⇑L) x v = L v := by
          rw [show (⇑L : S → S) = ⇑(L.toContinuousLinearEquiv : S →L[ℝ] S) from rfl, ContinuousLinearMap.fderiv]
        rw [e, fderiv_comp x hd L.differentiableAt]
        simp only [ContinuousLinearMap.comp_apply]
        rw [hL]
      simpa [gradient] using this
    have e : (fun x => inner ℝ (K.Df (g x)) (gradient φ x)) =ᵐ[volume] fun x => (fun y => inner ℝ (K.Df (g y)) (gradient ψ y)) (L x) := by
      filter_upwards [hg] with x hx
      rw [hgr, hx, Df_iso, ← L.symm.inner_map_map (L _), L.symm_apply_apply]
    obtain ⟨i, v⟩ := h ψ hψ
    refine ⟨((mp.integrable_comp_emb L.toHomeomorph.measurableEmbedding).2 i).congr e.symm, ?_⟩
    rw [integral_congr_ae e, mp.integral_comp L.toHomeomorph.measurableEmbedding (fun y => inner ℝ (K.Df (g y)) (gradient ψ y)), v,
      ← mp.integral_comp L.toHomeomorph.measurableEmbedding (fun y => f y * ψ y)]
    simp [ψ]
  intro x
  exact congrFun (FEX2.field_determines K (hf.comp L.continuous) hf key h EventuallyEq.rfl) x

def bmp (a : S) : ContDiffBump a := ⟨1, 2, one_pos, by norm_num⟩
def ee (i : Fin 3) : S := EuclideanSpace.single i (5:ℝ)
/-- two separate lumps, centred at (5,0,0) and (-5,0,0) -/
def two (x : S) : ℝ := bmp (ee 0) x + bmp (-ee 0) x
def swp : S ≃ₗᵢ[ℝ] S := LinearIsometryEquiv.piLpCongrLeft 2 ℝ ℝ (Equiv.swap 0 1)

lemma two_at : 1 ≤ two (ee 0) := by
  have h1 : bmp (ee 0) (ee 0) = 1 := (bmp _).one_of_mem_closedBall (mem_closedBall_self (by simp [bmp]))
  have h2 : 0 ≤ bmp (-ee 0) (ee 0) := (bmp _).nonneg
  unfold two; linarith

lemma two_off : two (ee 1) = 0 := by
  have a1 : (2:ℝ) ≤ dist (ee 1) (ee 0) := by
    rw [EuclideanSpace.dist_eq, Fin.sum_univ_three]; apply Real.le_sqrt_of_sq_le; simp [ee, Real.dist_eq]; norm_num
  have a2 : (2:ℝ) ≤ dist (ee 1) (-ee 0) := by
    rw [EuclideanSpace.dist_eq, Fin.sum_univ_three]; apply Real.le_sqrt_of_sq_le; simp [ee, Real.dist_eq]; norm_num
  unfold two
  rw [(bmp (ee 0)).zero_of_le_dist a1, (bmp (-ee 0)).zero_of_le_dist a2, add_zero]

/-- a body of two separate lumps has exactly one field, that field is not zero, and it is not round: it does not turn with every rotation or mirror -/
theorem two_lumps (K : SOB1.Coef) : ∃ g, FEX2.Isolated K two g ∧ (∀ g', FEX2.Isolated K two g' → g' =ᵐ[volume] g) ∧
    ¬ g =ᵐ[volume] 0 ∧ (¬ ∀ᵐ x, g (swp x) = swp (g x)) ∧ ∀ f0 p, FEX1.Round K f0 p → FEX1.Solves K f0 p → Continuous f0 →
      (∀ x y, ‖x‖ = ‖y‖ → f0 x = f0 y) → ¬ g =ᵐ[volume] p := by
  have hc : Continuous two := (bmp _).continuous.add (bmp _).continuous
  have h0 : ∀ x, 0 ≤ two x := fun x => add_nonneg (bmp _).nonneg (bmp _).nonneg
  obtain ⟨g, hg, hu⟩ := FEX2.oneField K two hc ((bmp _).hasCompactSupport.add (bmp _).hasCompactSupport) h0
  have hsw : swp (ee 0) = ee 1 := by
    ext i; fin_cases i <;> simp [swp, ee, LinearIsometryEquiv.piLpCongrLeft_apply]
  refine ⟨g, hg, hu, FEX2.not_hollow K hc (lt_of_lt_of_le one_pos two_at) hg.2.1, fun h => ?_, fun f0 p _ hs hc0 hr e => ?_⟩
  · have := source_sym hc hg.2.1 swp h (ee 0)
    rw [hsw, two_off] at this
    linarith [two_at]
  · have h := FEX2.field_determines K hc hc0 hg.2.1 hs e
    have : two (ee 0) = two (ee 1) := by rw [h]; exact hr _ _ (by simp [ee])
    rw [two_off] at this
    linarith [two_at]

lemma Df_neg (K : SOB1.Coef) (w : S) : K.Df (-w) = -K.Df w := by rw [Df_hand, Df_hand]; simp [flux]

/-- reversing the matter is the same as reversing the field -/
theorem neg_iff (K : SOB1.Coef) (f : S → ℝ) (g : S → S) : FEX1.Twins.SolvesNeg K f g ↔ FEX1.Solves K f (fun x => - g x) := by
  unfold FEX1.Twins.SolvesNeg FEX1.Solves
  refine forall_congr' fun φ => imp_congr_right fun _ => ?_
  simp only [Df_neg, inner_neg_left, integral_neg, neg_inj]
  rw [show (fun x => -inner ℝ (K.Df (g x)) (gradient φ x)) = -(fun x => inner ℝ (K.Df (g x)) (gradient φ x)) from rfl, integrable_neg_iff]

/-- the control is stronger than stated: NO body with any matter has a reversed field -/
theorem reversed_never (K : SOB1.Coef) {f : S → ℝ} (hf : Continuous f) (hc : HasCompactSupport f) (h0 : ∀ x, 0 ≤ f x) {x0 : S} (hx : 0 < f x0) :
   ¬ ∃ (g : S → S) (f0 : S → ℝ) (p : S → S), (∃ u, FEX1.Potential u g) ∧ FEX1.Twins.SolvesNeg K f g ∧
    FEX2.RoundLump K (∫ x, f x) f0 p ∧ Integrable (Astra63.Gap.energy K p (fun x => g x - p x)) volume := by
  rintro ⟨g, f0, p, hu, hs, hr, hE⟩
  have hs' : FEX1.Solves K (fun x => -f x) g := fun φ hφ => by
    refine ⟨(hs φ hφ).1, ?_⟩; rw [(hs φ hφ).2]; simp only [neg_mul, integral_neg, neg_neg]
  have hm := FEX3.U.massFromAfar K _ f0 g p _ hf.neg hc.neg hu hs' hr hE
  have hm : -(∫ x, f x) = ∫ x, f x := by rw [← integral_neg]; exact hm
  have : 0 < ∫ x, f x := hf.integral_pos_of_hasCompactSupport_nonneg_nonzero hc h0 hx.ne'
  linarith

/-- but with the comparison field reversed too, the reversed equation has a field for every body -/
theorem reversed_mirror (K : SOB1.Coef) {f : S → ℝ} (hf : Continuous f) (hc : HasCompactSupport f) (h0 : ∀ x, 0 ≤ f x) :
   ∃ (g : S → S) (f0 : S → ℝ) (p : S → S), FEX1.Twins.SolvesNeg K f g ∧
    FEX2.RoundLump K (∫ x, f x) f0 p ∧ Integrable (Astra63.Gap.energy K (fun x => -p x) (fun x => g x - -p x)) volume := by
  obtain ⟨g, ⟨-, hs, f0, p, hr, hE⟩, -⟩ := FEX2.oneField K f hf hc h0
  refine ⟨fun x => -g x, f0, p, (neg_iff K f _).2 (by simpa using hs), hr, ?_⟩
  convert hE using 1
  funext x
  rw [en_hand, en_hand]
  have e1 : -p x + (-g x - -p x) = -(p x + (g x - p x)) := by abel
  have e2 : -g x - -p x = -(g x - p x) := by abel
  rw [e1, e2]
  have fl : flux (2*K.c/K.a0^2) K.a0 (-p x) = - flux (2*K.c/K.a0^2) K.a0 (p x) := by simp [flux]
  have q1 : ∀ w : S, Q K.c K.a0 (-w) = Q K.c K.a0 w := fun w => by simp [Q]
  rw [fl, q1, q1, inner_neg_neg]

/-- the energy clause is as strong as mean cube/square smallness of the difference -/
theorem energy_controls {K : SOB1.Coef} {p g : S → S} (hp : AEStronglyMeasurable p volume) (hg : AEStronglyMeasurable g volume)
    (h : Integrable (Astra63.Gap.energy K p (fun x => g x - p x)) volume) :
    Integrable (fun x => ‖g x - p x‖ ^ 3 / (K.a0 + ‖g x - p x‖)) volume := by
  have h1 := (Spine4.S2b.formB_bregman_integrable_iff volume K hp (hg.sub hp)).1 h
  have ha := K.a0_pos
  have hm : Continuous fun t : S => ‖t‖ ^ 3 / (K.a0 + ‖t‖) := by
    refine Continuous.div (by fun_prop) (by fun_prop) fun t => by positivity
  refine h1.mono' (hm.comp_aestronglyMeasurable (hg.sub hp)) (Eventually.of_forall fun x => ?_)
  rw [Real.norm_of_nonneg (by positivity)]
  have := FEX2.U.mu_mono ha (norm_nonneg (g x - p x)) (le_add_of_nonneg_left (norm_nonneg (p x)))
  have h2 := mul_le_mul_of_nonneg_right this (sq_nonneg ‖g x - p x‖)
  unfold FEX2.U.mu at h2
  calc _ = ‖g x - p x‖ / (K.a0 + ‖g x - p x‖) * ‖g x - p x‖ ^ 2 := by ring
    _ ≤ _ := h2
end Rev
#print axioms Rev.empty_zero
#print axioms Rev.empty_has
#print axioms Rev.const_out
#print axioms Rev.const_only_energy
#print axioms Rev.shift_out
#print axioms Rev.source_sym
#print axioms Rev.two_lumps
#print axioms Rev.reversed_never
#print axioms Rev.reversed_mirror
#print axioms Rev.energy_controls
#print axioms FEX2.oneField
#print axioms FEX2.roundIsLaw
#print axioms FEX3.U.massFromAfar
#print axioms FEX3.U.signMatters
#print axioms FEX2.Twins.twin4
