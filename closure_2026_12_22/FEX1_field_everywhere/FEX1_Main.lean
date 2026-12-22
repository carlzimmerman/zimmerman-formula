import FEX1_A1
import FEX1_A23
import FEX1_B

/-! FEX1, the main statement from its three parts: a vector source (A1), the round reference (A2) and the potential (B). -/
noncomputable section
open MeasureTheory Metric Filter
open scoped ContDiff
namespace FEX1.C
open Astra63.Gap (Space gradients Minimizer Adherent Source)

/-- a function square integrable on balls times a continuous one of compact support is integrable -/
lemma mul_int {w ζ : Space → ℝ} (hw : AEStronglyMeasurable w volume) (hs : ∀ R : ℝ, IntegrableOn (fun x => w x ^ 2) (ball 0 R) volume)
    (hζ : Continuous ζ) (hc : HasCompactSupport ζ) : Integrable (fun x => w x * ζ x) volume := by
  obtain ⟨R, hR⟩ := (hc.isCompact.isBounded).subset_ball (0 : Space)
  have h2 : Integrable (fun x => ζ x ^ 2) volume := (hζ.pow 2).integrable_of_hasCompactSupport (by simpa only [pow_two] using hc.mul_left)
  have hI : Integrable ((ball (0 : Space) R).indicator fun x => w x ^ 2) volume := (integrable_indicator_iff measurableSet_ball).2 (hs R)
  apply (hI.add h2).mono' (hw.mul hζ.aestronglyMeasurable)
  refine Eventually.of_forall fun x => ?_
  change |w x * ζ x| ≤ (ball (0 : Space) R).indicator (fun x => w x ^ 2) x + ζ x ^ 2
  rw [abs_mul]
  by_cases hx : x ∈ ball (0 : Space) R
  · rw [Set.indicator_of_mem hx]
    nlinarith [sq_nonneg (|w x| - |ζ x|), sq_abs (w x), sq_abs (ζ x), abs_nonneg (w x), abs_nonneg (ζ x)]
  · have h0 : ζ x = 0 := by
      by_contra h
      exact hx (hR (subset_tsupport _ h))
    rw [Set.indicator_of_notMem hx, h0]; simp

lemma grad_cont {ψ : Space → ℝ} (h : Test ψ) : Continuous (gradient ψ) ∧ HasCompactSupport (gradient ψ) :=
  Astra63.Gap.grad_reg _ (Astra63.Gap.of_test h.1 h.2)

/-- potentials add -/
lemma Potential.add {u v : Space → ℝ} {p q : Space → Space} (h : Potential u p) (k : Potential v q) :
    Potential (fun x => u x + v x) (fun x => p x + q x) where
  meas_u := h.meas_u.add k.meas_u
  meas_g := h.meas_g.add k.meas_g
  sq_u R := by
    apply (((h.sq_u R).const_mul 2).add ((k.sq_u R).const_mul 2)).mono' (((h.meas_u.add k.meas_u).pow 2).restrict)
    refine Eventually.of_forall fun x => ?_
    change |(u x + v x) ^ 2| ≤ 2 * u x ^ 2 + 2 * v x ^ 2
    rw [abs_of_nonneg (by positivity)]
    nlinarith [sq_nonneg (u x - v x)]
  sq_g R := by
    apply (((h.sq_g R).const_mul 2).add ((k.sq_g R).const_mul 2)).mono' (((h.meas_g.add k.meas_g).norm.pow 2).restrict)
    refine Eventually.of_forall fun x => ?_
    change |‖p x + q x‖ ^ 2| ≤ 2 * ‖p x‖ ^ 2 + 2 * ‖q x‖ ^ 2
    rw [abs_of_nonneg (by positivity)]
    nlinarith [norm_add_le (p x) (q x), sq_nonneg (‖p x‖ - ‖q x‖), norm_nonneg (p x + q x), norm_nonneg (p x), norm_nonneg (q x)]
  weak ψ hψ v' := by
    obtain ⟨gc, gs⟩ := grad_cont hψ
    have c1 : Continuous fun x => inner ℝ (gradient ψ x) v' := gc.inner continuous_const
    have s1 : HasCompactSupport fun x => inner ℝ (gradient ψ x) v' := gs.comp_left (g := fun y : Space => inner ℝ y v') (inner_zero_left _)
    have s2 : HasCompactSupport fun x => ψ x * ‖v'‖ := hψ.2.mul_right
    have i1 := mul_int h.meas_u h.sq_u c1 s1
    have i2 := mul_int k.meas_u k.sq_u c1 s1
    have ip : ∀ {r : Space → Space}, AEStronglyMeasurable r volume → (∀ R : ℝ, IntegrableOn (fun x => ‖r x‖ ^ 2) (ball 0 R) volume) →
        Integrable (fun x => ψ x * inner ℝ (r x) v') volume := by
      intro r hr hs
      have := mul_int hr.norm hs (hψ.1.continuous.mul continuous_const : Continuous fun x => ψ x * ‖v'‖) s2
      apply this.mono (hψ.1.continuous.aestronglyMeasurable.mul (hr.inner aestronglyMeasurable_const))
      refine Eventually.of_forall fun x => ?_
      change ‖ψ x * inner ℝ (r x) v'‖ ≤ ‖‖r x‖ * (ψ x * ‖v'‖)‖
      rw [norm_mul, norm_mul, norm_mul, norm_norm, norm_norm]
      nlinarith [mul_le_mul_of_nonneg_left (norm_inner_le_norm (𝕜 := ℝ) (r x) v') (norm_nonneg (ψ x))]
    have j1 := ip h.meas_g h.sq_g
    have j2 := ip k.meas_g k.sq_g
    calc (∫ x, (u x + v x) * inner ℝ (gradient ψ x) v')
        = ∫ x, (u x * inner ℝ (gradient ψ x) v' + v x * inner ℝ (gradient ψ x) v') := by simp only [add_mul]
      _ = _ := by
        rw [integral_add i1 i2, h.weak ψ hψ v', k.weak ψ hψ v', ← neg_add, ← integral_add j1 j2]
        simp only [inner_add_left, mul_add]

/-- the main statement from its parts -/
theorem assemble (hA : VectorSource) (hR : ∀ K, RoundReference K) (hB : ∀ K, HasPotential K) (K : SOB1.Coef) : FieldEverywhere K := by
  intro f hf hfc hf0
  obtain ⟨f0, u0, p, s0, c0, -, -, hM, hRd, hP, hS⟩ := hR K (∫ x, f x) (integral_nonneg hf0)
  have i0 : Integrable f0 volume := s0.continuous.integrable_of_hasCompactSupport c0
  have i1 : Integrable f volume := hf.integrable_of_hasCompactSupport hfc
  obtain ⟨H, Hc, Hs, Hw⟩ := hA (fun x => f x - f0 x) (hf.sub s0.continuous) (hfc.sub c0) (by rw [integral_sub i1 i0, hM, sub_self])
  obtain ⟨q, qm, qu, qs, qw⟩ := Astra63.Gap.whole_space K hRd.cont (Astra63.Gap.compact_source Hc Hs)
  have qb : ∀ R : ℝ, IntegrableOn (fun x => ‖q x‖ ^ 2) (ball 0 R) volume := fun R => qs _ measure_ball_lt_top
  obtain ⟨v, hv⟩ := hB K q qm.1.meas qm.1.approx qb
  have e : (fun x => p x + q x - p x) = q := by funext x; abel
  refine ⟨fun x => u0 x + v x, fun x => p x + q x, f0, p, H, Potential.add hP hv, ?_, hM, hRd, hS, ?_, ?_, ?_⟩
  · intro φ hφ
    obtain ⟨a1, a2⟩ := qw φ hφ.1 hφ.2
    obtain ⟨b1, b2⟩ := hS φ hφ
    obtain ⟨gc, gs⟩ := grad_cont hφ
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
    have k0 : Integrable (fun x => f0 x * φ x) volume := (s0.continuous.mul hφ.1.continuous).integrable_of_hasCompactSupport hφ.2.mul_left
    refine ⟨by rw [eq1]; exact (a1.add b1).add c1, ?_⟩
    have ab : Integrable (fun x => inner ℝ (K.Df (p x + q x) - K.Df (p x) - H x) (gradient φ x) + inner ℝ (K.Df (p x)) (gradient φ x)) volume := a1.add b1
    rw [eq1, integral_add ab c1, integral_add a1 b1, a2, b2, d]
    simp only [sub_mul]
    rw [integral_sub k1 k0]; ring
  · rw [e]; exact qm
  · rw [e]; exact qu
  · have ha := K.a0_pos
    have hc := K.c_pos
    have hfin := qm.1.finite.const_mul (8 * (K.a0 ^ 2 / K.c))
    have hcont : Continuous fun y : Space => ‖y‖ ^ 3 / (K.a0 + ‖y‖) :=
      (continuous_norm.pow 3).div (continuous_const.add continuous_norm) fun y => by positivity
    simp only [add_sub_cancel_left]
    apply hfin.mono' (hcont.comp_aestronglyMeasurable qm.1.meas)
    refine Eventually.of_forall fun x => ?_
    have hb := Spine4.S2b.formB_bregman_lower K (p x) (q x)
    have hn := norm_nonneg (q x)
    rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
    have h1 : ‖q x‖ ^ 3 / (K.a0 + ‖q x‖) ≤ 8 * ((‖q x‖ / 2) ^ 3 / (K.a0 + ‖q x‖ / 2)) := by
      rw [mul_div_assoc', div_le_div_iff₀ (by positivity) (by positivity)]
      nlinarith [pow_nonneg hn 3, pow_nonneg hn 4]
    have h2 : 8 * ((‖q x‖ / 2) ^ 3 / (K.a0 + ‖q x‖ / 2)) = 8 * (K.a0 ^ 2 / K.c) * (K.c / K.a0 ^ 2 * ((‖q x‖ / 2) ^ 3 / (K.a0 + ‖q x‖ / 2))) := by
      field_simp
    exact h1.trans (h2.le.trans (mul_le_mul_of_nonneg_left hb (by positivity)))
end FEX1.C

/-- C, the main statement: the field of the law exists on all of space for every continuous lump of matter -/
theorem FEX1.fieldEverywhere (K : SOB1.Coef) : FEX1.FieldEverywhere K :=
  FEX1.C.assemble FEX1.A1.vectorSource FEX1.A23.roundReference FEX1.B.hasPotential K

#print axioms FEX1.A1.vectorSource
#print axioms FEX1.A23.roundGalaxy
#print axioms FEX1.A23.roundReference
#print axioms FEX1.B.hasPotential
#print axioms FEX1.fieldEverywhere
