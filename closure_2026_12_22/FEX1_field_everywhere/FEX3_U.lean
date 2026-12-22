import FEX2_U
import FEX2_Main
import FEX3_Statement
import FEX1_twins
import Mathlib

/-! FEX3: the field far away carries the body's whole mass, and the control: matter with its sign reversed has no field of that kind.
From FEX2_U: the cutoff, the bound on the flux difference and the two inequalities `ring_pt`, `den_pt`. From FEX2_Main: `far`.
Notation: mu a t = t / (a + t), N a t = mu a t * t^2, d = 2 c / a0^2. -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
namespace FEX3.U
open Astra63.Gap (Space energy)
open FEX1 (Test Potential Solves)
open FEX2 (RoundLump N)
open FEX2.U (mu mu_nn mu_mono N_nn ring_pt den den_pt flux_upper cutoff)
open FEX2.C (tt yy ss)

/-- the round field falls at least like 1/r far out -/
lemma fall_off (K : SOB1.Coef) {M : ℝ} (hM : 0 ≤ M) {R1 : ℝ} (h1 : 0 < R1) : ∃ B : ℝ, 0 ≤ B ∧ ∀ r, R1 ≤ r → r * ss K M r ≤ B := by
  have ha := K.a0_pos
  have hd := FEX2.C.dpos K
  set k := M / (4 * Real.pi * (2 * K.c / K.a0 ^ 2)) with hk
  have k0 : 0 ≤ k := by positivity
  refine ⟨k * K.a0 + k / R1 + 1, by positivity, fun r hr => ?_⟩
  have r0 : 0 < r := h1.trans_le hr
  have y0 := FEX2.C.yy_nonneg K hM r
  have s0 : 0 ≤ ss K M r := FEX2.C.tt_nonneg y0
  have hy : r ^ 2 * yy K M r = k := by rw [hk]; unfold yy; field_simp
  have hs : ss K M r ^ 2 = yy K M r * (K.a0 + ss K M r) := by
    have h := Real.sq_sqrt (show 0 ≤ yy K M r ^ 2 + 4 * K.a0 * yy K M r by positivity)
    unfold ss tt
    linear_combination h / 4
  have h2 : (r * ss K M r) ^ 2 = k * K.a0 + k * ss K M r := by rw [mul_pow, hs, ← hy]; ring
  have h3 : ss K M r ≤ 1 / R1 * (r * ss K M r) := by
    have : 1 / R1 * (r * ss K M r) = r / R1 * ss K M r := by ring
    rw [this]; exact le_mul_of_one_le_left s0 ((one_le_div h1).2 hr)
  have h4 := mul_le_mul_of_nonneg_left h3 k0
  have h5 : k * (1 / R1 * (r * ss K M r)) = k / R1 * (r * ss K M r) := by ring
  rw [h5] at h4
  by_contra hn
  push Not at hn
  have u1 : 0 ≤ k * K.a0 := by positivity
  have u2 : 0 ≤ k / R1 := by positivity
  have h6 : 1 ≤ r * ss K M r := by linarith
  nlinarith only [h2, h4, hn, h6, mul_le_mul_of_nonneg_left h6 u1, mul_le_mul_of_nonneg_right hn.le (show 0 ≤ r * ss K M r by linarith)]

/-- tested with a cutoff that is 1 on the matter, the law's equation gives the whole mass -/
lemma whole {K : SOB1.Coef} {f : Space → ℝ} {g : Space → Space} (h : Solves K f g) {η : Space → ℝ} (hη : Test η) {R : ℝ}
    (h1 : ∀ x ∈ ball (0 : Space) R, η x = 1) (hs : tsupport f ⊆ ball (0 : Space) R) :
    (∫ x, inner ℝ (K.Df (g x)) (gradient η x)) = - ∫ x, f x := by
  rw [(h η hη).2]
  congr 2
  funext x
  by_cases hx : x ∈ tsupport f
  · rw [h1 x (hs hx), mul_one]
  · rw [image_eq_zero_of_notMem_tsupport hx, zero_mul]

theorem massFromAfar (K : SOB1.Coef) : FEX3.MassFromAfar K := by
  intro f f0 g p M0 _ hfc ⟨u, Pg⟩ Sg hr hE
  have ha := K.a0_pos
  have hd := FEX2.C.dpos K
  set d := 2 * K.c / K.a0 ^ 2 with hdd
  obtain ⟨R1, r1, e1⟩ := FEX2.C.far hr
  obtain ⟨B, hB, hfall⟩ := fall_off K (FEX2.C.mass_nonneg hr) r1
  obtain ⟨C0, hC0, hcut⟩ := cutoff
  obtain ⟨Rf, hRf⟩ := (hfc.isCompact.isBounded).subset_ball (0 : Space)
  obtain ⟨R0, hR0⟩ := (hr.compact.isCompact.isBounded).subset_ball (0 : Space)
  have hpm : AEStronglyMeasurable p volume := hr.field.cont.aestronglyMeasurable
  let e := fun x => (‖p x‖ + ‖g x - p x‖) / (K.a0 + (‖p x‖ + ‖g x - p x‖)) * ‖g x - p x‖ ^ 2
  have ie : Integrable e volume := (Spine4.S2b.formB_bregman_integrable_iff volume K hpm (Pg.meas_g.sub hpm)).1 hE
  have e0 : ∀ x, 0 ≤ e x := fun x => by dsimp only [e]; positivity
  set V := volume.real (ball (0 : Space) 1) with hV
  set c := (C0 ^ 3 + B * C0 ^ 2) / K.a0 with hc
  have c0 : 0 ≤ c := by positivity
  -- the estimate at one radius
  have key : ∀ R l : ℝ, max R1 (max Rf R0) ≤ R → 0 < l → l ≤ 1 →
      |(∫ x, f x) - M0| ≤ 2 * d * (10 / l * (∫ x in (ball (0 : Space) R)ᶜ, e x) + l * (8 * c * V)) := by
    intro R l hR hl hl1
    have hR1 := (le_max_left _ _).trans hR
    have hRf' := (le_max_left _ _).trans ((le_max_right _ _).trans hR)
    have hR0' := (le_max_right _ _).trans ((le_max_right _ _).trans hR)
    have Rp : 0 < R := r1.trans_le hR1
    obtain ⟨η, tη, -, -, ηin, gin, gle, gout⟩ := hcut R Rp
    have ig := (Sg η tη).1
    have ip := (hr.solves η tη).1
    have wg := whole Sg tη ηin (hRf.trans (ball_subset_ball hRf'))
    have wp := whole hr.solves tη ηin (hR0.trans (ball_subset_ball hR0'))
    rw [hr.mass] at wp
    let G := fun x => 2 * d * (10 / l) * (ball (0 : Space) R)ᶜ.indicator e x
    let F := (ball (0 : Space) (2 * R)).indicator fun _ => 2 * d * (l * (c / R ^ 3))
    have iG : Integrable G volume := (ie.indicator measurableSet_ball.compl).const_mul _
    have iF : Integrable F volume := (integrable_indicator_iff measurableSet_ball).2 (integrableOn_const measure_ball_lt_top.ne)
    have pt : ∀ x, ‖inner ℝ (K.Df (g x)) (gradient η x) - inner ℝ (K.Df (p x)) (gradient η x)‖ ≤ G x + F x := by
      intro x
      have Gn : 0 ≤ G x := mul_nonneg (by positivity) (Set.indicator_nonneg (fun _ _ => e0 _) x)
      have Fn : 0 ≤ F x := Set.indicator_nonneg (fun _ _ => by positivity) x
      rw [← inner_sub_left]
      by_cases hx : x ∈ ball (0 : Space) R
      · rw [gin x hx, inner_zero_right, norm_zero]; exact add_nonneg Gn Fn
      by_cases hy : x ∈ ball (0 : Space) (2 * R)
      swap
      · rw [(gout x hy).2, inner_zero_right, norm_zero]; exact add_nonneg Gn Fn
      have hx' : R ≤ ‖x‖ := by simpa using hx
      have eG : G x = 2 * d * (10 / l) * e x := by
        change _ * (ball (0 : Space) R)ᶜ.indicator e x = _
        rw [Set.indicator_of_mem (show x ∈ (ball (0 : Space) R)ᶜ from hx)]
      have eF : F x = 2 * d * (l * (c / R ^ 3)) := Set.indicator_of_mem hy _
      have t0 : 0 ≤ C0 / R := by positivity
      have hS : ‖g x‖ + ‖p x‖ ≤ 2 * ‖p x‖ + ‖g x - p x‖ := by
        have h := norm_add_le (p x) (g x - p x)
        rw [add_sub_cancel] at h; linarith
      have q1 := ring_pt ha hl hl1 (add_nonneg (norm_nonneg (g x)) (norm_nonneg (p x))) (norm_nonneg (p x)) (norm_nonneg (g x - p x)) t0 hS
      have q2 : mu K.a0 ‖p x‖ * ‖g x - p x‖ ^ 2 + N K.a0 ‖g x - p x‖ ≤ 10 * e x := by
        have h := den_pt ha (norm_nonneg (p x)) (norm_nonneg (g x - p x)) le_rfl
        have h2 : den K.a0 ‖p x‖ ‖g x - p x‖ 0 = e x := by simp [den, e, mu]
        rwa [h2, add_zero] at h
      have q3 : N K.a0 (C0 / R) + mu K.a0 ‖p x‖ * (C0 / R) ^ 2 ≤ c / R ^ 3 := by
        have n1 : N K.a0 (C0 / R) ≤ (C0 / R) ^ 3 / K.a0 := div_le_div_of_nonneg_left (by positivity) ha (by linarith)
        have n2 : ‖p x‖ ≤ B / R := by
          rw [le_div_iff₀ Rp]
          have h := hfall ‖x‖ (hR1.trans hx')
          rw [← (e1 x (hR1.trans hx')).1] at h
          nlinarith [mul_le_mul_of_nonneg_right hx' (norm_nonneg (p x))]
        have n3 : mu K.a0 ‖p x‖ ≤ B / R / K.a0 :=
          (div_le_div_of_nonneg_left (norm_nonneg _) ha (by linarith [norm_nonneg (p x)])).trans (div_le_div_of_nonneg_right n2 ha.le)
        have n4 := mul_le_mul_of_nonneg_right n3 (sq_nonneg (C0 / R))
        have n5 : c / R ^ 3 = (C0 / R) ^ 3 / K.a0 + B / R / K.a0 * (C0 / R) ^ 2 := by rw [hc]; field_simp
        rw [n5]; exact add_le_add n1 n4
      have q4 := mul_le_mul_of_nonneg_left q2 (show 0 ≤ 1 / l by positivity)
      have q5 := mul_le_mul_of_nonneg_left q3 hl.le
      rw [eG, eF]
      calc ‖inner ℝ (K.Df (g x) - K.Df (p x)) (gradient η x)‖ ≤ ‖K.Df (g x) - K.Df (p x)‖ * ‖gradient η x‖ := norm_inner_le_norm _ _
        _ ≤ (2 * d * mu K.a0 (‖g x‖ + ‖p x‖) * ‖g x - p x‖) * (C0 / R) :=
          mul_le_mul (flux_upper K _ _) (gle x) (norm_nonneg _) ((norm_nonneg _).trans (flux_upper K _ _))
        _ = 2 * d * (mu K.a0 (‖g x‖ + ‖p x‖) * ‖g x - p x‖ * (C0 / R)) := by ring
        _ ≤ 2 * d * (1 / l * (10 * e x) + l * (c / R ^ 3)) := mul_le_mul_of_nonneg_left (by linarith) (by positivity)
        _ = _ := by ring
    have I := norm_integral_le_of_norm_le (iG.add iF) (Eventually.of_forall pt)
    rw [integral_sub ig ip, wg, wp] at I
    simp only [Pi.add_apply] at I
    rw [integral_add iG iF] at I
    have vG : (∫ x, G x) = 2 * d * (10 / l) * ∫ x in (ball (0 : Space) R)ᶜ, e x := by
      change (∫ x, 2 * d * (10 / l) * (ball (0 : Space) R)ᶜ.indicator e x) = _
      rw [integral_const_mul, integral_indicator measurableSet_ball.compl]
    have vF : (∫ x, F x) = 2 * d * (l * (8 * c * V)) := by
      change (∫ x, (ball (0 : Space) (2 * R)).indicator _ x) = _
      rw [integral_indicator measurableSet_ball, setIntegral_const, smul_eq_mul, measureReal_def, Measure.addHaar_ball_of_pos _ _ (by positivity),
        ENNReal.toReal_mul, ENNReal.toReal_ofReal (by positivity), ← measureReal_def]
      have : Module.finrank ℝ Space = 3 := by simp [Space]
      rw [this, ← hV]
      field_simp; ring
    rw [vG, vF, Real.norm_eq_abs, show -(∫ x, f x) - -M0 = -((∫ x, f x) - M0) by ring, abs_neg] at I
    linarith
  -- radius to infinity
  have tail : Tendsto (fun k : ℕ => ∫ x in (ball (0 : Space) k)ᶜ, e x) atTop (𝓝 0) := by
    have hI : (⋂ k : ℕ, (ball (0 : Space) k)ᶜ) = ∅ := by
      ext x
      simp only [Set.mem_iInter, Set.mem_compl_iff, mem_ball_zero_iff, Set.mem_empty_iff_false, iff_false, not_forall, not_not]
      exact exists_nat_gt ‖x‖
    have := tendsto_setIntegral_of_antitone (μ := volume) (f := e) (s := fun k : ℕ => (ball (0 : Space) k)ᶜ)
      (fun k => measurableSet_ball.compl) (fun i j hij => Set.compl_subset_compl.2 (ball_subset_ball (by exact_mod_cast hij)))
      ⟨0, ie.integrableOn⟩
    rwa [hI, setIntegral_empty] at this
  have hl : ∀ l : ℝ, 0 < l → l ≤ 1 → |(∫ x, f x) - M0| ≤ 2 * d * (8 * c * V) * l := by
    intro l h0 h1
    have ht := ((tail.const_mul (10 / l)).add_const (l * (8 * c * V))).const_mul (2 * d)
    rw [mul_zero, zero_add, show 2 * d * (l * (8 * c * V)) = 2 * d * (8 * c * V) * l by ring] at ht
    apply ge_of_tendsto ht
    obtain ⟨k0, hk0⟩ := exists_nat_ge (max R1 (max Rf R0))
    filter_upwards [eventually_ge_atTop k0] with k hk
    exact key k l (hk0.trans (by exact_mod_cast hk)) h0 h1
  -- the factor l to zero
  have ht : Tendsto (fun l : ℝ => 2 * d * (8 * c * V) * l) (𝓝[>] 0) (𝓝 (2 * d * (8 * c * V) * 0)) :=
    (tendsto_id.const_mul _).mono_left nhdsWithin_le_nhds
  rw [mul_zero] at ht
  have h0 : |(∫ x, f x) - M0| ≤ 0 := by
    apply ge_of_tendsto ht
    filter_upwards [Ioc_mem_nhdsGT (zero_lt_one' ℝ)] with l hl' using hl l hl'.1 hl'.2
  exact sub_eq_zero.1 (abs_nonpos_iff.1 h0)

/-- the claim that matter with its sign reversed in the equation still has a field that looks like that of the mass +M from far away -/
def ReversedField (K : SOB1.Coef) : Prop := ∀ f : Space → ℝ, Continuous f → HasCompactSupport f → (∀ x, 0 ≤ f x) →
  ∃ (g : Space → Space) (f0 : Space → ℝ) (p : Space → Space), (∃ u, Potential u g) ∧ FEX1.Twins.SolvesNeg K f g ∧
    RoundLump K (∫ x, f x) f0 p ∧ Integrable (energy K p (fun x => g x - p x)) volume

/-- control: that claim is false for every K, so the sign of the matter carries weight -/
theorem signMatters (K : SOB1.Coef) : ¬ ReversedField K := by
  intro h
  obtain ⟨b, ⟨bs, bc⟩, b1, -, b0⟩ := FEX1.Twins.bump 1 one_pos
  obtain ⟨g, f0, p, hu, hS, hr, hE⟩ := h b bs.continuous bc b0
  have hS' : Solves K (fun x => -b x) g := fun φ hφ => by
    refine ⟨(hS φ hφ).1, ?_⟩
    rw [(hS φ hφ).2]
    simp only [neg_mul, integral_neg, neg_neg]
  have hm := massFromAfar K (fun x => -b x) f0 g p _ bs.continuous.neg bc.neg hu hS' hr hE
  rw [integral_neg] at hm
  have hpos : 0 < ∫ x, b x := by
    apply bs.continuous.integral_pos_of_hasCompactSupport_nonneg_nonzero bc b0 (x := 0)
    rw [b1 0 (mem_ball_self one_pos)]; exact one_ne_zero
  linarith
end FEX3.U

#print axioms FEX3.U.massFromAfar
#print axioms FEX3.U.signMatters
