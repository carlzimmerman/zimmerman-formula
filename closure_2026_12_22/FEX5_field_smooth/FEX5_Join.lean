import FEX5_Statement
import FEX2_U

/-! FEX5, the join: decay of the flux, a continuous version, reading the field back and a classical potential give the gap named in FEX4.
The parts enter here as hypotheses; FEX5_Main.lean puts their proofs in. -/
noncomputable section
open MeasureTheory Metric Filter
open scoped ContDiff
open Astra63.Gap (Space)
open FEX1 (Potential Solves)

theorem FEX5.join (K : SOB1.Coef) (hd : FEX5.FluxDecay K) (hc : FEX5.ContinuousVersion) (hb : FEX5.ReadBack K) (hp : FEX5.ClassicalPotential) : FEX5.Target1 K := by
  intro f u g hf hfc hu hs R _
  have ha := K.a0_pos
  have hcp := K.c_pos
  obtain ⟨W, W1, W2⟩ := hc (fun x => K.Df (g x)) (K.Df_continuous.comp_aestronglyMeasurable hu.meas_g) (fun R => by
    refine Integrable.mono' ((hu.sq_g R).const_mul ((2 * K.c / K.a0 ^ 2) ^ 2)) ((K.Df_continuous.comp_aestronglyMeasurable hu.meas_g).norm.pow 2).restrict
      (Eventually.of_forall fun x => ?_)
    have h1 : ‖K.Df (g x)‖ ≤ 2 * K.c / K.a0 ^ 2 * ‖g x‖ := by
      rw [FEX2.U.Df_eq, norm_smul, Real.norm_of_nonneg (mul_nonneg (by positivity) (FEX2.U.mu_nn ha (norm_nonneg _)))]
      exact mul_le_mul_of_nonneg_right (mul_le_of_le_one_right (by positivity) (FEX2.U.mu_le_one ha (norm_nonneg _))) (norm_nonneg _)
    rw [Real.norm_of_nonneg (by positivity), ← mul_pow]
    exact pow_le_pow_left₀ (norm_nonneg _) h1 2) (hd f u g hf hfc hu hs)
  obtain ⟨B, B1, B2⟩ := hb
  obtain ⟨φ, p1, p2, p3⟩ := hp u g (fun x => B (W x)) hu (B1.comp W1) (W2.mono fun x hx => by simp only [hx, B2])
  refine ⟨φ, p1.contDiffOn, ?_⟩
  filter_upwards [p2, W2] with x h2 h3 _
  exact ⟨h2, by rw [p3 x, h3, B2]⟩
#print axioms FEX5.join
