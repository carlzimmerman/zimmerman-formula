import S2b.FormB
import Mathlib

/-! Whole-space direct method for the shifted Form B energy.
No boundedness of the shifted operator or of the volume is assumed. -/
noncomputable section
open MeasureTheory Filter Topology Spine4.S2b
namespace Astra63.Gap

def split (a t : ℝ) := min (t^3/a) (t^2)

lemma split_bound {a t : ℝ} (ha : 0 < a) (ht : 0 ≤ t) :
    split a t ≤ 80 * ((t/4)^3 / (a+t/4)) := by
  have h₁ : split a t * a ≤ t^3 := (le_div_iff₀ ha).mp (min_le_left _ _)
  have h₂ : split a t * t ≤ t^2 * t := mul_le_mul_of_nonneg_right (min_le_right _ _) ht
  rw [← mul_div_assoc,le_div_iff₀ (by positivity)]
  linarith only [h₁,h₂]

variable {X E : Type*} [MeasurableSpace X] [NormedAddCommGroup E] [InnerProductSpace ℝ E]
variable {μ : Measure X} (K : SOB1.Coef) {p q r : X → E}

def energy (p q : X → E) (x : X) := formBBregman K (p x) (q x)
def mid (q r : X → E) (x : X) := (1/2 : ℝ) • (q x + r x)
def distanceCost (q r : X → E) (x : X) := split K.a0 ‖q x - r x‖
def scale := 80 / (K.c / K.a0^2)

lemma scale_pos : 0 < scale K := by unfold scale; positivity [K.c_pos,K.a0_pos]

omit [MeasurableSpace X] in
lemma bound (p q r : X → E) (x : X) :
    distanceCost K q r x ≤ scale K *
      ((energy K p q x + energy K p r x)/2 - energy K p (mid q r) x) := by
  have h := formB_midpoint_gap K (p x) (q x) (r x)
  have hc : 0 < K.c/K.a0^2 := by positivity [K.c_pos,K.a0_pos]
  apply (split_bound K.a0_pos (norm_nonneg _)).trans
  rw [show scale K = 80 / (K.c / K.a0^2) from rfl,div_mul_eq_mul_div,le_div_iff₀ hc]
  unfold energy mid
  linarith only [h]

/-- Two finite-energy corrections give a finite-energy midpoint and
an integrable mixed cost of their difference on the entire measure space. -/
theorem integrated (hp : AEStronglyMeasurable p μ)
    (hq : AEStronglyMeasurable q μ) (hr : AEStronglyMeasurable r μ)
    (iq : Integrable (energy K p q) μ) (ir : Integrable (energy K p r) μ) :
    Integrable (energy K p (mid q r)) μ ∧ Integrable (distanceCost K q r) μ ∧
    (∫ x, distanceCost K q r x ∂μ) ≤ scale K *
      (((∫ x, energy K p q x ∂μ) + (∫ x, energy K p r x ∂μ))/2 -
        ∫ x, energy K p (mid q r) x ∂μ) := by
  have ha := K.a0_pos
  have hc := K.c_pos
  have hm : AEStronglyMeasurable (mid q r) μ := (hq.add hr).const_smul (1/2 : ℝ)
  have hb : Continuous (fun z : E × E => formBBregman K z.1 z.2) :=
    ((K.Pf_continuous.comp (continuous_fst.add continuous_snd)).sub
      (K.Pf_continuous.comp continuous_fst)).sub ((K.Df_continuous.comp continuous_fst).inner continuous_snd)
  have hd : Continuous (fun z : E => split K.a0 ‖z‖) := by unfold split; fun_prop
  have hnn (x : X) : 0 ≤ distanceCost K q r x := by
    unfold distanceCost split
    exact le_min (by positivity) (by positivity)
  have iavg : Integrable (fun x => (energy K p q x + energy K p r x)/2) μ :=
    (iq.add ir).div_const 2
  have im : Integrable (energy K p (mid q r)) μ := by
    apply iavg.mono' (hb.comp_aestronglyMeasurable (hp.prodMk hm))
    refine Eventually.of_forall fun x => ?_
    have h0 : 0 ≤ energy K p (mid q r) x :=
      le_trans (by positivity [K.a0_pos,K.c_pos]) (formB_bregman_lower K (p x) (mid q r x))
    change ‖energy K p (mid q r) x‖ ≤ _
    rw [Real.norm_eq_abs,abs_of_nonneg h0]
    exact sub_nonneg.mp (nonneg_of_mul_nonneg_right
      ((hnn x).trans (bound K p q r x)) (scale_pos K))
  have ig := (iavg.sub im).const_mul (scale K)
  have idist : Integrable (distanceCost K q r) μ := by
    apply ig.mono' (hd.comp_aestronglyMeasurable (hq.sub hr))
    refine Eventually.of_forall fun x => ?_
    change ‖distanceCost K q r x‖ ≤ _
    rw [Real.norm_eq_abs,abs_of_nonneg (hnn x)]
    exact bound K p q r x
  refine ⟨im,idist,?_⟩
  have hint := integral_mono idist ig (fun x => bound K p q r x)
  simpa only [Pi.sub_apply,Pi.add_apply,integral_const_mul,integral_sub iavg im,
    integral_div,integral_add iq ir] using hint

/-- If the endpoint objectives approach the same lower bound that holds
at all midpoints, the sequence is Cauchy in the mixed modular.
L records the linear source values. Its midpoint values are their averages. -/
theorem minimizing {u : ℕ → X → E} {L : ℕ → ℝ} {b : ℝ}
    (hp : AEStronglyMeasurable p μ) (hu : ∀ i, AEStronglyMeasurable (u i) μ)
    (hi : ∀ i, Integrable (energy K p (u i)) μ)
    (hl : ∀ i j, b ≤ (∫ x, energy K p (mid (u i) (u j)) x ∂μ) - (L i + L j)/2)
    (ht : Tendsto (fun i => (∫ x, energy K p (u i) x ∂μ) - L i) atTop (𝓝 b)) :
    ∀ ε > 0, ∃ N : ℕ, ∀ i ≥ N, ∀ j ≥ N,
      (∫ x, distanceCost K (u i) (u j) x ∂μ) < ε := by
  intro ε he
  have hs := scale_pos K
  obtain ⟨N,hN⟩ := eventually_atTop.1 (ht.eventually
    (gt_mem_nhds (show b < b + ε/scale K by exact lt_add_of_pos_right _ (by positivity))))
  refine ⟨N,fun i hni j hnj => ?_⟩
  apply lt_of_le_of_lt (integrated K hp (hu i) (hu j) (hi i) (hi j)).2.2
  rw [mul_comm,← lt_div_iff₀ hs]
  linarith only [hN i hni,hN j hnj,hl i j]

#print axioms integrated
#print axioms minimizing
end Astra63.Gap
