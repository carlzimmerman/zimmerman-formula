import Mathlib
/-! CPT1. Capture from the conservation of charge: the mathematics of steps D2, D3 and D5 of the frozen page.
  same_path        : two bodies of matter obeying the same equation of motion (a Lipschitz field in phase space) from the same start move together.
  same_flow_ratio  : if the same flow carries both, measures proportional at the start stay proportional (cold = X times gas in every region, ever after).
  patch_bound      : cold = X times the ordinary matter of the patch, and what got in is at most that, so cold is at least X times what got in.
  rest_stays_bound : a bit at rest is bound after any sudden loss of a share f < 1 of the mass inside it.
  circular_unbound_iff : a bit on a circular orbit is unbound by a sudden loss of a share f exactly when f >= 1/2.
  largest_loss     : gas that leaves takes at most a share 1/(1+X) of the mass; for X >= 1 that is at most 1/2.
Nothing here is about nature: mathematics only. Whether cold charge and gas obey the same equation is the physics step (the threshold, T1).
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
namespace CPT1
open Set MeasureTheory

/-- D2: the same equation and the same start give the same path (phase space E, field F t Lipschitz with constant K). -/
theorem same_path {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (F : ℝ → E → E) (K : NNReal) (hF : ∀ t, LipschitzWith K (F t))
    {a b : ℝ} {c g : ℝ → E}
    (hc : ContinuousOn c (Icc a b)) (hc' : ∀ t ∈ Ico a b, HasDerivWithinAt c (F t (c t)) (Ici t) t)
    (hg : ContinuousOn g (Icc a b)) (hg' : ∀ t ∈ Ico a b, HasDerivWithinAt g (F t (g t)) (Ici t) t)
    (h0 : c a = g a) : EqOn c g (Icc a b) :=
  ODE_solution_unique hF hc hc' hg hg' h0

/-- D2: one flow phi carries both; if cold = X times gas at the start (as measures), so it is after. -/
theorem same_flow_ratio {α β : Type*} [MeasurableSpace α] [MeasurableSpace β]
    (φ : α → β) (μb μc : Measure α) (X : ENNReal) (h : μc = X • μb) :
    μc.map φ = X • μb.map φ := by
  subst h; exact Measure.map_smul X μb φ

/-- the same in every region: the cold in any measurable region is X times the gas there. -/
theorem same_flow_region {α β : Type*} [MeasurableSpace α] [MeasurableSpace β]
    (φ : α → β) (μb μc : Measure α) (X : ENNReal) (h : μc = X • μb) (s : Set β) :
    (μc.map φ) s = X * (μb.map φ) s := by
  rw [same_flow_ratio φ μb μc X h]; rfl

/-- D3: cold = X times the patch's ordinary matter, and what got in is at most the patch's, so cold >= X times what got in. -/
theorem patch_bound (X Mp Min Mc : ℝ) (hX : 0 ≤ X) (hc : Mc = X * Mp) (hin : Min ≤ Mp) :
    X * Min ≤ Mc := by
  rw [hc]; exact mul_le_mul_of_nonneg_left hin hX

/-- D5: a bit at rest at radius r > 0 inside mass M > 0 keeps negative energy after a sudden loss of a share f < 1. -/
theorem rest_stays_bound (G M r f : ℝ) (hG : 0 < G) (hM : 0 < M) (hr : 0 < r) (hf : f < 1) :
    (0:ℝ) ^ 2 / 2 - (1 - f) * G * M / r < 0 := by
  have : 0 < (1 - f) * G * M / r := by
    apply div_pos _ hr; exact mul_pos (mul_pos (by linarith) hG) hM
  simp; linarith

/-- D5: circular speed v^2 = G M / r; after a sudden loss of a share f the energy is >= 0 exactly when f >= 1/2. -/
theorem circular_unbound_iff (G M r f : ℝ) (hG : 0 < G) (hM : 0 < M) (hr : 0 < r) :
    0 ≤ (G * M / r) / 2 - (1 - f) * G * M / r ↔ 1 / 2 ≤ f := by
  have hk : 0 < G * M / r := div_pos (mul_pos hG hM) hr
  have e : (G * M / r) / 2 - (1 - f) * G * M / r = (G * M / r) * (f - 1 / 2) := by
    field_simp; ring
  rw [e]; constructor
  · intro h; by_contra hn; rw [not_le] at hn
    have : (G * M / r) * (f - 1 / 2) < 0 := mul_neg_of_pos_of_neg hk (by linarith)
    linarith
  · intro h; exact mul_nonneg hk.le (by linarith)

/-- D5: cold X per unit of ordinary matter fallen in; losing lost <= 1 of that unit takes a share lost/(1+X) <= 1/(1+X) of the mass; for X >= 1 at most 1/2. -/
theorem largest_loss (X lost : ℝ) (hX : 1 ≤ X) (_h0 : 0 ≤ lost) (h1 : lost ≤ 1) :
    lost / (1 + X) ≤ 1 / (1 + X) ∧ 1 / (1 + X) ≤ 1 / 2 := by
  have hp : 0 < 1 + X := by linarith
  refine ⟨div_le_div_of_nonneg_right h1 hp.le, ?_⟩
  rw [div_le_div_iff₀ hp (by norm_num)]; linarith

/-- with the record's X = 5.41 the largest share is below 0.157, so circular orbits are never unbound (f < 1/2). -/
theorem record_share : (1:ℝ) / (1 + 5.41) < 0.157 := by norm_num

end CPT1
