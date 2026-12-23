import FEX6_Statement

/-! FEX6, part C: from the mean square to a lower mean (C1), and the flux far from an isolated body is Newton's (C2, from FluxHolder and LowMean). -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
namespace FEX6.C
open Astra63.Gap (Space energy)
open FEX1 (Test Potential Solves)
open FEX2 (Isolated RoundLump N)

/-! ## small tools -/

lemma r32 {t : ℝ} (ht : 0 ≤ t) : t ^ (3 / 2 : ℝ) = t * √t := by
  rw [show (3 / 2 : ℝ) = 1 + 1 / 2 by norm_num, Real.rpow_add' ht (by norm_num), Real.rpow_one, Real.sqrt_eq_rpow]

lemma on_ball {F : Space → ℝ} (hF : Continuous F) (z : Space) (r : ℝ) : IntegrableOn F (ball z r) volume :=
  (hF.continuousOn.integrableOn_compact (isCompact_closedBall z r)).mono_set ball_subset_closedBall

lemma volb (x : Space) {r : ℝ} (hr : 0 ≤ r) : volume.real (ball x r) = r ^ 3 * volume.real (ball (0 : Space) 1) := by
  rw [← Measure.addHaar_real_closedBall_eq_addHaar_real_ball volume x r, Measure.addHaar_real_closedBall volume x hr, finrank_euclideanSpace_fin]

lemma vpos : 0 < volume.real (ball (0 : Space) 1) :=
  ENNReal.toReal_pos (measure_ball_pos _ _ one_pos).ne' measure_ball_lt_top.ne

/-! ## C1, the lower mean -/

/-- on a ball where |V| is at most 4 W the mean square is bounded by the lower mean -/
lemma half_int {V : Space → Space} (hV : Continuous V) {x1 z : Space} {δ ρ W : ℝ} (hW0 : 0 ≤ W) (hsub : ball x1 δ ⊆ ball z ρ)
    (hle : ∀ x ∈ ball x1 δ, ‖V x‖ ≤ 4 * W) : (∫ x in ball x1 δ, ‖V x‖ ^ 2) ≤ 2 * √W * ∫ x in ball z ρ, ‖V x‖ ^ (3 / 2 : ℝ) := by
  have c32 : Continuous fun x => ‖V x‖ ^ (3 / 2 : ℝ) := hV.norm.rpow_const fun x => Or.inr (by norm_num)
  have c2 : Continuous fun x => ‖V x‖ ^ 2 := hV.norm.pow 2
  have c3 : Continuous fun x => 2 * √W * ‖V x‖ ^ (3 / 2 : ℝ) := continuous_const.mul c32
  have b1 : (∫ x in ball x1 δ, ‖V x‖ ^ 2) ≤ ∫ x in ball x1 δ, 2 * √W * ‖V x‖ ^ (3 / 2 : ℝ) := by
    apply setIntegral_mono_on (on_ball c2 _ _) (on_ball c3 _ _) measurableSet_ball
    intro x hx
    have n0 := norm_nonneg (V x)
    have s1 : √‖V x‖ ≤ 2 * √W := by
      apply Real.sqrt_le_iff.2
      refine ⟨by positivity, ?_⟩
      rw [mul_pow, Real.sq_sqrt hW0]; linarith [hle x hx]
    rw [r32 n0]
    calc ‖V x‖ ^ 2 = √‖V x‖ * (‖V x‖ * √‖V x‖) := by
          rw [show √‖V x‖ * (‖V x‖ * √‖V x‖) = ‖V x‖ * (√‖V x‖ ^ 2) by ring, Real.sq_sqrt n0]; ring
      _ ≤ _ := mul_le_mul_of_nonneg_right s1 (by positivity)
  refine b1.trans ?_
  rw [integral_const_mul]
  apply mul_le_mul_of_nonneg_left _ (by positivity)
  exact setIntegral_mono_set (on_ball c32 _ _) (Eventually.of_forall fun x => by positivity) (LE.le.eventuallyLE hsub)

/-- the numbers at the largest point give the numbers at the centre -/
lemma lm_scalar {C δ ρ W Z J : ℝ} (hC : 0 < C) (hδ : 0 < δ) (hρ : 0 < ρ) (hW0 : 0 ≤ W) (hZ : 0 ≤ Z) (hJ : 0 ≤ J)
    (h3 : W ^ 2 ≤ C * ((δ ^ 3)⁻¹ * (2 * √W * J))) (hz : ρ ^ 2 * Z ≤ (2 * δ) ^ 2 * W) : Z * √Z ≤ 16 * C * ((ρ ^ 3)⁻¹ * J) := by
  have h4 : δ ^ 3 * W ^ 2 ≤ C * (2 * √W * J) := by
    refine (mul_le_mul_of_nonneg_left h3 (by positivity)).trans (le_of_eq ?_)
    field_simp
  have h5 : δ ^ 3 * (W * √W) ≤ 2 * C * J := by
    rcases hW0.eq_or_lt with h | h
    · rw [← h, zero_mul, mul_zero]
      exact mul_nonneg (mul_nonneg zero_le_two hC.le) hJ
    · have s0 : 0 < √W := Real.sqrt_pos.2 h
      have : √W * (δ ^ 3 * (W * √W)) ≤ √W * (2 * C * J) := by
        calc _ = δ ^ 3 * W * (√W ^ 2) := by ring
          _ = δ ^ 3 * W ^ 2 := by rw [Real.sq_sqrt hW0]; ring
          _ ≤ _ := h4.trans (le_of_eq (by ring))
      exact le_of_mul_le_mul_left this s0
  have s1 : ρ * √Z ≤ 2 * δ * √W := by
    have e1 : ρ * √Z = √(ρ ^ 2 * Z) := by rw [Real.sqrt_mul (by positivity), Real.sqrt_sq hρ.le]
    have e2 : 2 * δ * √W = √((2 * δ) ^ 2 * W) := by rw [Real.sqrt_mul (by positivity), Real.sqrt_sq (by positivity)]
    rw [e1, e2]; exact Real.sqrt_le_sqrt hz
  have h6 : ρ ^ 3 * (Z * √Z) ≤ 8 * (δ ^ 3 * (W * √W)) := by
    calc _ = (ρ ^ 2 * Z) * (ρ * √Z) := by ring
      _ ≤ ((2 * δ) ^ 2 * W) * (2 * δ * √W) := mul_le_mul hz s1 (by positivity) (by positivity)
      _ = _ := by ring
  have h7 : ρ ^ 3 * (16 * C * ((ρ ^ 3)⁻¹ * J)) = 16 * C * J := by field_simp
  have h8 : ρ ^ 3 * (Z * √Z) ≤ ρ ^ 3 * (16 * C * ((ρ ^ 3)⁻¹ * J)) := by rw [h7]; linarith
  exact le_of_mul_le_mul_left h8 (by positivity)

/-- C1: look at the point where (distance to the edge)^2 |V| is largest -/
theorem _root_.FEX6.lowMean : FEX6.LowMean := by
  intro C hC
  refine ⟨16 * C, by positivity, fun V z ρ hV hρ H => ?_⟩
  set J := ∫ x in ball z ρ, ‖V x‖ ^ (3 / 2 : ℝ) with hJd
  have hJ : 0 ≤ J := integral_nonneg fun x => by positivity
  by_cases h0 : V z = 0
  · rw [h0, norm_zero, Real.zero_rpow (by norm_num)]; positivity
  have hco : Continuous fun x => (ρ - ‖x - z‖) ^ 2 * ‖V x‖ := by fun_prop
  obtain ⟨x1, hx1, hmax⟩ := (isCompact_closedBall z ρ).exists_isMaxOn ⟨z, mem_closedBall_self hρ.le⟩ hco.continuousOn
  have hz : ρ ^ 2 * ‖V z‖ ≤ (ρ - ‖x1 - z‖) ^ 2 * ‖V x1‖ := by simpa using hmax (mem_closedBall_self hρ.le)
  have hx1' : ‖x1 - z‖ ≤ ρ := by simpa [dist_eq_norm] using hx1
  have hlt : ‖x1 - z‖ < ρ := by
    rcases hx1'.lt_or_eq with h | h
    · exact h
    · have : 0 < ρ ^ 2 * ‖V z‖ := by have := norm_pos_iff.2 h0; positivity
      rw [h] at hz; simp only [sub_self] at hz; nlinarith
  obtain ⟨δ, hδd⟩ : ∃ δ : ℝ, δ = (ρ - ‖x1 - z‖) / 2 := ⟨_, rfl⟩
  have hδ : 0 < δ := by rw [hδd]; linarith
  have h2 : ρ - ‖x1 - z‖ = 2 * δ := by rw [hδd]; ring
  have hsub : ball x1 δ ⊆ ball z ρ := ball_subset_ball' (by rw [dist_eq_norm]; linarith)
  obtain ⟨W, hW⟩ : ∃ W : ℝ, W = ‖V x1‖ := ⟨_, rfl⟩
  have hW0 : 0 ≤ W := hW ▸ norm_nonneg _
  have hle : ∀ x ∈ ball x1 δ, ‖V x‖ ≤ 4 * W := by
    intro x hx
    have a1 := hmax (ball_subset_closedBall (hsub hx))
    simp only [Set.mem_ofPred_eq] at a1
    rw [h2, ← hW] at a1
    have a2 : ‖x - x1‖ < δ := by simpa [dist_eq_norm] using hx
    have a3 : ‖x - z‖ ≤ ‖x - x1‖ + ‖x1 - z‖ := by simpa using norm_add_le (x - x1) (x1 - z)
    have a4 : δ ≤ ρ - ‖x - z‖ := by linarith
    have a5 : δ ^ 2 * ‖V x‖ ≤ (ρ - ‖x - z‖) ^ 2 * ‖V x‖ := by gcongr
    have a6 : δ ^ 2 * ‖V x‖ ≤ δ ^ 2 * (4 * W) := by nlinarith
    exact le_of_mul_le_mul_left a6 (by positivity)
  have h3 := (H x1 δ hδ hsub).trans (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (half_int hV hW0 hsub hle) (by positivity)) hC.le)
  rw [← hW] at h3
  rw [h2, ← hW] at hz
  rw [r32 (norm_nonneg _)]
  exact lm_scalar hC hδ hρ hW0 (norm_nonneg _) hJ h3 hz

/-! ## the law point by point -/

lemma d_pos (K : SOB1.Coef) : 0 < d K := FEX2.C.dpos K

lemma normDf (K : SOB1.Coef) (w : Space) : ‖K.Df w‖ = d K * (‖w‖ ^ 2 / (K.a0 + ‖w‖)) := by
  have := K.a0_pos; have := K.c_pos; have := norm_nonneg w
  rw [FEX1.A23.Df_eq, norm_smul, Real.norm_of_nonneg (by positivity)]
  unfold d; ring

/-- the flux changes at most like the sizes of the fields times their difference -/
lemma lipDf (K : SOB1.Coef) (w v : Space) : ‖K.Df w - K.Df v‖ ≤ d K / K.a0 * (‖w‖ + ‖v‖) * ‖w - v‖ := by
  have ha := K.a0_pos
  have hd := d_pos K
  have hw := norm_nonneg w
  have hv := norm_nonneg v
  have e : K.Df w - K.Df v = d K • ((‖w‖ / (K.a0 + ‖w‖)) • (w - v) + (‖w‖ / (K.a0 + ‖w‖) - ‖v‖ / (K.a0 + ‖v‖)) • v) := by
    rw [FEX1.A23.Df_eq, FEX1.A23.Df_eq]; unfold d; module
  have h1 : ‖w‖ / (K.a0 + ‖w‖) ≤ ‖w‖ / K.a0 := div_le_div_of_nonneg_left hw ha (by linarith)
  have h2 : |‖w‖ / (K.a0 + ‖w‖) - ‖v‖ / (K.a0 + ‖v‖)| ≤ ‖w - v‖ / K.a0 := by
    have : ‖w‖ / (K.a0 + ‖w‖) - ‖v‖ / (K.a0 + ‖v‖) = K.a0 * (‖w‖ - ‖v‖) / ((K.a0 + ‖w‖) * (K.a0 + ‖v‖)) := by field_simp; ring
    rw [this, abs_div, abs_mul, abs_of_pos ha, abs_of_pos (by positivity : 0 < (K.a0 + ‖w‖) * (K.a0 + ‖v‖)), div_le_div_iff₀ (by positivity) ha]
    have h3 := abs_norm_sub_norm_le w v
    calc K.a0 * |‖w‖ - ‖v‖| * K.a0 = |‖w‖ - ‖v‖| * (K.a0 * K.a0) := by ring
      _ ≤ ‖w - v‖ * ((K.a0 + ‖w‖) * (K.a0 + ‖v‖)) := by gcongr <;> linarith
  rw [e, norm_smul, Real.norm_of_nonneg hd.le]
  calc _ ≤ d K * (‖w‖ / K.a0 * ‖w - v‖ + ‖w - v‖ / K.a0 * ‖v‖) := by
        apply mul_le_mul_of_nonneg_left _ hd.le
        refine (norm_add_le _ _).trans ?_
        rw [norm_smul, norm_smul, Real.norm_of_nonneg (by positivity : 0 ≤ ‖w‖ / (K.a0 + ‖w‖)), Real.norm_eq_abs]
        gcongr
    _ = _ := by ring

lemma N_nonneg {a t : ℝ} (ha : 0 < a) (ht : 0 ≤ t) : 0 ≤ N a t := by unfold N; positivity

lemma N_mono {a s t : ℝ} (ha : 0 < a) (hs : 0 ≤ s) (h : s ≤ t) : N a s ≤ N a t := by
  have ht := hs.trans h
  unfold N
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have h1 : s ^ 3 ≤ t ^ 3 := pow_le_pow_left₀ hs h 3
  have h2 : s ^ 2 ≤ t ^ 2 := pow_le_pow_left₀ hs h 2
  nlinarith [mul_le_mul_of_nonneg_left h1 ha.le, mul_le_mul_of_nonneg_left h2 (mul_nonneg hs ht)]

lemma N_two {a s : ℝ} (ha : 0 < a) (hs : 0 ≤ s) : N a (2 * s) ≤ 8 * N a s := by
  unfold N
  rw [mul_div_assoc', div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [pow_nonneg hs 3, pow_nonneg hs 4]

lemma N_add {a : ℝ} (ha : 0 < a) (p q : Space) : N a ‖p + q‖ ≤ 8 * (N a ‖p‖ + N a ‖q‖) := by
  have hp := norm_nonneg p
  have hq := norm_nonneg q
  have h := norm_add_le p q
  have np := N_nonneg ha hp
  have nq := N_nonneg ha hq
  rcases le_total ‖p‖ ‖q‖ with c | c
  · linarith [(N_mono ha (norm_nonneg _) (by linarith : ‖p + q‖ ≤ 2 * ‖q‖)).trans (N_two ha hq)]
  · linarith [(N_mono ha (norm_nonneg _) (by linarith : ‖p + q‖ ≤ 2 * ‖p‖)).trans (N_two ha hp)]

/-- the power 3/2 of the flux is bounded by the energy's growth -/
lemma Df32 (K : SOB1.Coef) (w : Space) : ‖K.Df w‖ ^ (3 / 2 : ℝ) ≤ d K * √(d K / K.a0) * N K.a0 ‖w‖ := by
  have ha := K.a0_pos
  have hd := d_pos K
  have hw := norm_nonneg w
  have s1 : √‖K.Df w‖ ≤ √(d K / K.a0) * ‖w‖ := by
    apply Real.sqrt_le_iff.2
    refine ⟨by positivity, ?_⟩
    rw [mul_pow, Real.sq_sqrt (by positivity), normDf]
    calc d K * (‖w‖ ^ 2 / (K.a0 + ‖w‖)) ≤ d K * (‖w‖ ^ 2 / K.a0) := by gcongr; linarith
      _ = _ := by ring
  rw [r32 (norm_nonneg _)]
  calc _ ≤ ‖K.Df w‖ * (√(d K / K.a0) * ‖w‖) := by gcongr
    _ = _ := by rw [normDf]; unfold N; ring

/-- reading the size of the field back from a flux that falls like 1/r^2 -/
lemma back {a Y t r : ℝ} (ha : 0 < a) (hY : 0 ≤ Y) (ht : 0 ≤ t) (hr : 1 ≤ r) (h : t ^ 2 / (a + t) ≤ Y / r ^ 2) : t ≤ (Y + a) / r := by
  have r0 : 0 < r := by linarith
  rw [div_le_div_iff₀ (by positivity) (by positivity)] at h
  rw [le_div_iff₀ r0]
  by_contra hn
  push Not at hn
  have h1 : t ≤ t * r := le_mul_of_one_le_right ht hr
  have h2 : (t * r) ^ 2 ≤ Y * (a + t * r) := by nlinarith [mul_le_mul_of_nonneg_left h1 hY]
  nlinarith [mul_pos ha ha, mul_nonneg hY ha.le, mul_nonneg hY ht]

/-- the point flux x/|x|^3 changes slowly on the scale of |x| -/
lemma invcube {x y : Space} {r η : ℝ} (hr : 0 < r) (hx : ‖x‖ = r) (hy : r / 2 ≤ ‖y‖) (h : ‖x - y‖ ≤ η * r) (h0 : 0 ≤ η) (h1 : η ≤ 1) :
    ‖(‖x‖ ^ 3)⁻¹ • x - (‖y‖ ^ 3)⁻¹ • y‖ ≤ 29 * η / r ^ 2 := by
  obtain ⟨s, hs⟩ : ∃ s : ℝ, s = ‖y‖ := ⟨_, rfl⟩
  have e : (‖x‖ ^ 3)⁻¹ • x - (‖y‖ ^ 3)⁻¹ • y = (r ^ 3)⁻¹ • (x - y) + ((r ^ 3)⁻¹ - (s ^ 3)⁻¹) • y := by rw [hx, hs]; module
  rw [← hs] at hy
  have s0 : 0 < s := by linarith
  have k1 : |s - r| ≤ η * r := by
    rw [hs, ← hx, abs_sub_comm]; exact (abs_norm_sub_norm_le x y).trans (hx ▸ h)
  have k2 : s ≤ 2 * r := by nlinarith [(abs_le.1 k1).2]
  have k3 : |(r ^ 3)⁻¹ - (s ^ 3)⁻¹| ≤ 7 * η / s ^ 3 := by
    have : (r ^ 3)⁻¹ - (s ^ 3)⁻¹ = (s - r) * (s ^ 2 + s * r + r ^ 2) / (r ^ 3 * s ^ 3) := by field_simp; ring
    rw [this, abs_div, abs_mul, abs_of_pos (by positivity : 0 < s ^ 2 + s * r + r ^ 2), abs_of_pos (by positivity : 0 < r ^ 3 * s ^ 3),
      div_le_div_iff₀ (by positivity) (by positivity)]
    have k4 : s ^ 2 + s * r + r ^ 2 ≤ 7 * r ^ 2 := by nlinarith
    calc _ ≤ (η * r) * (7 * r ^ 2) * s ^ 3 := by gcongr
      _ = _ := by ring
  rw [e]
  refine (norm_add_le _ _).trans ?_
  rw [norm_smul, norm_smul, Real.norm_of_nonneg (by positivity), Real.norm_eq_abs, ← hs]
  have k5 : 7 * η / s ^ 3 * s ≤ 28 * η / r ^ 2 := by
    have : 7 * η / s ^ 3 * s = 7 * η / s ^ 2 := by field_simp
    rw [this, div_le_div_iff₀ (by positivity) (by positivity)]
    have : r ^ 2 ≤ 4 * s ^ 2 := by nlinarith
    nlinarith [mul_le_mul_of_nonneg_left this h0]
  calc _ ≤ (r ^ 3)⁻¹ * (η * r) + 7 * η / s ^ 3 * s := by gcongr
    _ ≤ (r ^ 3)⁻¹ * (η * r) + 28 * η / r ^ 2 := by linarith
    _ = _ := by field_simp; ring

/-! ## far away -/

/-- what is left of an integral far out -/
lemma tail {G : Space → ℝ} (hG : Integrable G volume) {τ : ℝ} (hτ : 0 < τ) : ∃ R : ℝ, 0 < R ∧ (∫ y in (ball (0 : Space) R)ᶜ, G y) < τ := by
  have h := tendsto_setIntegral_of_antitone (μ := (volume : Measure Space)) (f := G) (s := fun n : ℕ => (ball (0 : Space) n)ᶜ)
    (fun n => measurableSet_ball.compl) (fun m n hmn => Set.compl_subset_compl.2 (ball_subset_ball (Nat.cast_le.2 hmn))) ⟨0, hG.integrableOn⟩
  have e : (⋂ n : ℕ, (ball (0 : Space) n)ᶜ) = ∅ := by
    apply Set.eq_empty_of_forall_notMem
    intro x hx
    obtain ⟨n, hn⟩ := exists_nat_gt ‖x‖
    exact (Set.mem_iInter.1 hx n) (by simpa using hn)
  rw [e, Measure.restrict_empty, integral_zero_measure] at h
  obtain ⟨n, hn, h1⟩ := ((h.eventually_lt_const hτ).and (eventually_ge_atTop 1)).exists
  exact ⟨n, by exact_mod_cast h1, hn⟩

lemma far_in_ball {x y : Space} {s : ℝ} (h : y ∈ ball x s) : ‖x‖ - s < ‖y‖ := by
  have h1 : ‖x - y‖ < s := by rw [← dist_eq_norm, dist_comm]; exact h
  linarith [norm_sub_norm_le x y]

/-- outside its matter a round lump's flux is Newton's, exactly -/
lemma round_far {K : SOB1.Coef} {M : ℝ} {f0 : Space → ℝ} {p : Space → Space} (h : RoundLump K M f0 p) :
    ∃ R1 : ℝ, 1 ≤ R1 ∧ ∀ x, R1 ≤ ‖x‖ → K.Df (p x) = (M / (4 * Real.pi)) • ((‖x‖ ^ 3)⁻¹ • x) := by
  obtain ⟨R, hR⟩ := (h.compact.isCompact.isBounded).subset_ball (0 : Space)
  refine ⟨max R 1, le_max_right _ _, fun x hx => ?_⟩
  have hx0 : 0 < ‖x‖ := lt_of_lt_of_le (by positivity) hx
  have hi : (∫ y in ball (0 : Space) ‖x‖, f0 y) = M := by
    rw [← h.mass, setIntegral_eq_integral_of_forall_compl_eq_zero]
    intro y hy
    by_contra hn
    exact hy (ball_subset_ball ((le_max_left _ _).trans hx) (hR (subset_tsupport _ hn)))
  have hl := h.field.law x (norm_pos_iff.1 hx0)
  rw [hi] at hl
  obtain ⟨k, hk, hp⟩ := h.field.along x
  have hn : ‖p x‖ = k * ‖x‖ := by rw [hp, norm_smul, Real.norm_of_nonneg hk]
  have ha := K.a0_pos
  have hpn := norm_nonneg (p x)
  have hden : 0 < K.a0 + ‖p x‖ := by linarith
  rw [FEX1.A23.Df_eq, ← hl]
  conv_lhs => rw [hp]
  rw [smul_smul, smul_smul]
  congr 1
  rw [show ‖k • x‖ = ‖p x‖ by rw [hp]]
  have : k = ‖p x‖ / ‖x‖ := by rw [hn]; field_simp
  rw [this]
  have hpi := Real.pi_pos
  field_simp

/-- step (a): far out the flux of the body falls at least like 1/|x|^2 -/
lemma bigV (hH : FEX6.FluxHolder) (hL : FEX6.LowMean) (K : SOB1.Coef) {f u : Space → ℝ} {g p : Space → Space} (hb : Body f) (hu : Potential u g)
    (hg : Continuous g) (hs : Solves K f g) {Rm B : ℝ} (hRm : 1 ≤ Rm) (hB : 0 < B) (hf : ∀ x, Rm ≤ ‖x‖ → f x = 0)
    (hp : ∀ x, Rm ≤ ‖x‖ → ‖p x‖ ≤ B / ‖x‖) (hi : Integrable (fun x => N K.a0 ‖g x - p x‖) volume) :
    ∃ A : ℝ, 0 < A ∧ ∀ x, 2 * Rm ≤ ‖x‖ → ‖K.Df (g x)‖ ≤ A / ‖x‖ ^ 2 := by
  obtain ⟨C, hC, HH⟩ := hH
  obtain ⟨C', hC', HL⟩ := hL C hC
  have ha := K.a0_pos
  have hd := d_pos K
  have hv := vpos
  set v := volume.real (ball (0 : Space) 1) with hvd
  set I := ∫ x, N K.a0 ‖g x - p x‖ with hI
  have hI0 : 0 ≤ I := integral_nonneg fun x => N_nonneg ha (norm_nonneg _)
  set κ := d K * √(d K / K.a0) with hκ
  have hκ0 : 0 ≤ κ := by positivity
  set S := κ * 8 * (v * (B ^ 3 / K.a0) + I) with hS
  have hS0 : 0 ≤ S := by positivity
  refine ⟨4 * (1 + C' * S), by positivity, fun x hx => ?_⟩
  obtain ⟨ρ, hρd⟩ : ∃ ρ : ℝ, ρ = ‖x‖ / 2 := ⟨_, rfl⟩
  have hρ : 0 < ρ := by rw [hρd]; linarith
  have hρ1 : Rm ≤ ρ := by rw [hρd]; linarith
  have hxρ : ‖x‖ = 2 * ρ := by rw [hρd]; ring
  have hy : ∀ y ∈ ball x ρ, ρ ≤ ‖y‖ := fun y h => by have := far_in_ball h; linarith
  have cV : Continuous fun y => K.Df (g y) := K.Df_continuous.comp hg
  have c32 : Continuous fun y => ‖K.Df (g y)‖ ^ (3 / 2 : ℝ) := cV.norm.rpow_const fun x => Or.inr (by norm_num)
  have key := HL (fun y => K.Df (g y)) x ρ cV hρ fun y s s0 hsub => by
    have := (HH K f u g 0 y s hb hu hg hs s0 fun z hz => by rw [hf z (hρ1.trans (hy z (hsub hz))), abs_zero]).1
    simpa using this
  have h1 : (∫ y in ball x ρ, ‖K.Df (g y)‖ ^ (3 / 2 : ℝ)) ≤ S := by
    have cc : IntegrableOn (fun _ : Space => (B / ρ) ^ 3 / K.a0) (ball x ρ) volume := on_ball continuous_const _ _
    have i2 : IntegrableOn (fun y => κ * 8 * ((B / ρ) ^ 3 / K.a0 + N K.a0 ‖g y - p y‖)) (ball x ρ) volume :=
      (cc.add hi.integrableOn).const_mul _
    calc _ ≤ ∫ y in ball x ρ, κ * 8 * ((B / ρ) ^ 3 / K.a0 + N K.a0 ‖g y - p y‖) := by
          apply setIntegral_mono_on (on_ball c32 _ _) i2 measurableSet_ball
          intro y h
          have hyr := hy y h
          have b1 : ‖p y‖ ≤ B / ρ := (hp y (hρ1.trans hyr)).trans (div_le_div_of_nonneg_left hB.le hρ hyr)
          have b2 : N K.a0 ‖p y‖ ≤ (B / ρ) ^ 3 / K.a0 := by
            refine (N_mono ha (norm_nonneg _) b1).trans ?_
            unfold N
            have : 0 < B / ρ := by positivity
            exact div_le_div_of_nonneg_left (by positivity) ha (by linarith)
          have b3 := N_add ha (p y) (g y - p y)
          rw [add_sub_cancel] at b3
          calc _ ≤ κ * N K.a0 ‖g y‖ := Df32 K (g y)
            _ ≤ κ * (8 * ((B / ρ) ^ 3 / K.a0 + N K.a0 ‖g y - p y‖)) := by gcongr; linarith
            _ = _ := by ring
      _ = κ * 8 * (ρ ^ 3 * v * ((B / ρ) ^ 3 / K.a0) + ∫ y in ball x ρ, N K.a0 ‖g y - p y‖) := by
          rw [integral_const_mul, integral_add cc hi.integrableOn, setIntegral_const, volb x hρ.le, smul_eq_mul]
      _ ≤ κ * 8 * (v * (B ^ 3 / K.a0) + I) := by
          have e : ρ ^ 3 * v * ((B / ρ) ^ 3 / K.a0) = v * (B ^ 3 / K.a0) := by field_simp
          rw [e]
          have := setIntegral_le_integral (s := ball x ρ) hi (Eventually.of_forall fun x => N_nonneg ha (norm_nonneg _))
          gcongr
  obtain ⟨V, hV⟩ : ∃ V : ℝ, V = ‖K.Df (g x)‖ := ⟨_, rfl⟩
  have V0 : 0 ≤ V := hV ▸ norm_nonneg _
  simp only [← hV] at key ⊢
  rw [r32 V0] at key
  have h2 : (ρ ^ 2 * V) * √(ρ ^ 2 * V) ≤ C' * S := by
    rw [Real.sqrt_mul (by positivity), Real.sqrt_sq hρ.le]
    calc _ = ρ ^ 3 * (V * √V) := by ring
      _ ≤ ρ ^ 3 * (C' * ((ρ ^ 3)⁻¹ * S)) := by
          apply mul_le_mul_of_nonneg_left _ (by positivity)
          refine key.trans ?_
          gcongr
      _ = _ := by field_simp
  have h3 : ρ ^ 2 * V ≤ 1 + C' * S := by
    have : 0 ≤ C' * S := by positivity
    rcases le_total (ρ ^ 2 * V) 1 with c | c
    · linarith
    · have : 1 ≤ √(ρ ^ 2 * V) := Real.one_le_sqrt.2 c
      nlinarith
  rw [hxρ, le_div_iff₀ (by positivity)]
  linarith [show V * (2 * ρ) ^ 2 = 4 * (ρ ^ 2 * V) by ring]

lemma slow_scalar {C ε A v r X a b : ℝ} (hC : 0 < C) (hε : 0 < ε) (hA : 0 < A) (hv : 0 < v) (hr : 0 < r) (ha0 : 0 ≤ a) (hb0 : 0 ≤ b)
    (h : X ^ 2 ≤ C * a * ((r / 2) ^ 2 * 0 ^ 2 + ((r / 2) ^ 3)⁻¹ * b)) (ha : a ≤ ε ^ 2 / (C * (16 * A ^ 2 * v)))
    (hb : b ≤ (r / 2) ^ 3 * v * (4 * A / r ^ 2) ^ 2) : X ≤ ε / r ^ 2 := by
  have k1 : ((r / 2) ^ 3)⁻¹ * b ≤ v * (4 * A / r ^ 2) ^ 2 := by
    rw [inv_mul_le_iff₀ (by positivity)]
    exact hb.trans (le_of_eq (by ring))
  have k2 : C * a ≤ ε ^ 2 / (16 * A ^ 2 * v) := by
    refine (mul_le_mul_of_nonneg_left ha hC.le).trans (le_of_eq ?_)
    field_simp
  have k3 : ε ^ 2 / (16 * A ^ 2 * v) * (v * (4 * A / r ^ 2) ^ 2) = (ε / r ^ 2) ^ 2 := by
    rw [show (4 * A / r ^ 2) ^ 2 = 16 * A ^ 2 * (1 / r ^ 2) ^ 2 by ring]
    field_simp
  have k4 : X ^ 2 ≤ (ε / r ^ 2) ^ 2 := by
    rw [← k3]
    refine h.trans ?_
    rw [zero_pow two_ne_zero, mul_zero, zero_add]
    exact mul_le_mul k2 k1 (by positivity) (by positivity)
  exact le_of_sq_le_sq k4 (by positivity)

/-- the flux of the body changes slowly on the scale of |x|: a share of it that is as small as one likes, on a ball x (η |x|) -/
lemma slowV (hH : FEX6.FluxHolder) (K : SOB1.Coef) {f u : Space → ℝ} {g : Space → Space} (hb : Body f) (hu : Potential u g)
    (hg : Continuous g) (hs : Solves K f g) {Rm A : ℝ} (hRm : 1 ≤ Rm) (hA : 0 < A) (hf : ∀ x, Rm ≤ ‖x‖ → f x = 0)
    (hV : ∀ x, Rm ≤ ‖x‖ → ‖K.Df (g x)‖ ≤ A / ‖x‖ ^ 2) {ε : ℝ} (hε : 0 < ε) :
    ∃ η : ℝ, 0 < η ∧ η ≤ 1 / 32 ∧ ∀ x, 2 * Rm ≤ ‖x‖ → ∀ y, ‖x - y‖ ≤ η * ‖x‖ → ‖K.Df (g x) - K.Df (g y)‖ ≤ ε / ‖x‖ ^ 2 := by
  obtain ⟨C, hC, HH⟩ := hH
  have hv := vpos
  set v := volume.real (ball (0 : Space) 1) with hvd
  set θ := ε ^ 2 / (C * (16 * A ^ 2 * v)) with hθ
  have θ0 : 0 < θ := by positivity
  refine ⟨min (θ ^ 8 / 2) (1 / 32), by positivity, min_le_right _ _, fun x hx y hxy => ?_⟩
  obtain ⟨r, hr⟩ : ∃ r : ℝ, r = ‖x‖ := ⟨_, rfl⟩
  rw [← hr] at hx hxy ⊢
  have r0 : 0 < r := by linarith
  have hyb : ∀ y ∈ ball x (r / 2), r / 2 ≤ ‖y‖ := fun y h => by have := far_in_ball h; linarith
  have cV : Continuous fun y => K.Df (g y) := K.Df_continuous.comp hg
  have k1 : ‖x - y‖ ≤ 1 / 32 * r := hxy.trans (by gcongr; exact min_le_right _ _)
  have k2 : ‖x - y‖ ≤ θ ^ 8 / 2 * r := hxy.trans (by gcongr; exact min_le_left _ _)
  have h := (HH K f u g 0 x (r / 2) hb hu hg hs (by positivity) fun z hz => by
    rw [hf z ((by linarith : Rm ≤ r / 2).trans (hyb z hz)), abs_zero]).2 x (mem_ball_self (by positivity)) y
    (by rw [mem_ball, dist_comm, dist_eq_norm]; linarith)
  have b1 : (‖x - y‖ / (r / 2)) ^ (1 / 8 : ℝ) ≤ θ := by
    have : ‖x - y‖ / (r / 2) ≤ θ ^ 8 := by rw [div_le_iff₀ (by positivity)]; linarith
    calc _ ≤ (θ ^ 8) ^ (1 / 8 : ℝ) := Real.rpow_le_rpow (by positivity) this (by norm_num)
      _ = θ := by rw [← Real.rpow_natCast, ← Real.rpow_mul θ0.le]; norm_num
  have b2 : (∫ z in ball x (r / 2), ‖K.Df (g z)‖ ^ 2) ≤ (r / 2) ^ 3 * v * (4 * A / r ^ 2) ^ 2 := by
    calc _ ≤ ∫ z in ball x (r / 2), (4 * A / r ^ 2) ^ 2 := by
          apply setIntegral_mono_on (on_ball (cV.norm.pow 2) _ _) (on_ball continuous_const _ _) measurableSet_ball
          intro z hz
          have hz' := hyb z hz
          have q1 := hV z ((by linarith : Rm ≤ r / 2).trans hz')
          have q2 : A / ‖z‖ ^ 2 ≤ 4 * A / r ^ 2 := by
            calc _ ≤ A / (r / 2) ^ 2 := by gcongr
              _ = _ := by field_simp; ring
          exact pow_le_pow_left₀ (norm_nonneg _) (q1.trans q2) 2
      _ = _ := by rw [setIntegral_const, volb x (by positivity), smul_eq_mul]
  exact slow_scalar hC hε hA hv r0 (by positivity) (integral_nonneg fun z => by positivity) h b1 b2

/-- step (c): a flux that differs from Newton's by a fixed share at x costs a fixed energy near x -/
lemma near_cost (hH : FEX6.FluxHolder) (K : SOB1.Coef) {f u : Space → ℝ} {g p : Space → Space} (hb : Body f) (hu : Potential u g)
    (hg : Continuous g) (hs : Solves K f g) {Rm A B m : ℝ} (hRm : 1 ≤ Rm) (hA : 0 < A) (hB : 0 < B) (hm : 0 ≤ m) (hf : ∀ x, Rm ≤ ‖x‖ → f x = 0)
    (hV : ∀ x, Rm ≤ ‖x‖ → ‖K.Df (g x)‖ ≤ A / ‖x‖ ^ 2) (hgB : ∀ x, Rm ≤ ‖x‖ → ‖g x‖ ≤ B / ‖x‖) (hpB : ∀ x, Rm ≤ ‖x‖ → ‖p x‖ ≤ B / ‖x‖)
    (hP : ∀ x, Rm ≤ ‖x‖ → K.Df (p x) = m • ((‖x‖ ^ 3)⁻¹ • x)) (hi : Integrable (fun x => N K.a0 ‖g x - p x‖) volume) {ε : ℝ} (hε : 0 < ε) :
    ∃ τ : ℝ, 0 < τ ∧ ∀ x, 2 * Rm ≤ ‖x‖ → ε / ‖x‖ ^ 2 ≤ ‖K.Df (g x) - K.Df (p x)‖ → τ ≤ ∫ y in (ball (0 : Space) (‖x‖ / 2))ᶜ, N K.a0 ‖g y - p y‖ := by
  have ha := K.a0_pos
  have hd := d_pos K
  have hv := vpos
  obtain ⟨η1, h10, h11, H1⟩ := slowV hH K hb hu hg hs hRm hA hf hV (by positivity : 0 < ε / 4)
  set v := volume.real (ball (0 : Space) 1) with hvd
  set η := min η1 (ε / (116 * (m + 1))) with hη
  have η0 : 0 < η := by positivity
  have ηa : η ≤ η1 := min_le_left _ _
  have ηb : 29 * η * m ≤ ε / 4 := by
    have h1 : η * (116 * (m + 1)) ≤ ε := (le_div_iff₀ (by positivity)).1 (min_le_right _ _)
    nlinarith
  set e := ε * K.a0 / (8 * B * d K) with he
  have e0 : 0 < e := by positivity
  refine ⟨η ^ 3 * v * (e ^ 3 / (K.a0 + e)), by positivity, fun x hx hx2 => ?_⟩
  obtain ⟨r, hr⟩ : ∃ r : ℝ, r = ‖x‖ := ⟨_, rfl⟩
  rw [← hr] at hx hx2 ⊢
  have r1 : 1 ≤ r := by linarith
  have r0 : 0 < r := by linarith
  have ηr : 0 < η * r := by positivity
  have hyb : ∀ y ∈ ball x (η * r), r / 2 ≤ ‖y‖ := fun y h => by have := far_in_ball h; nlinarith
  have low : ∀ y ∈ ball x (η * r), e ^ 3 / (r ^ 3 * (K.a0 + e)) ≤ N K.a0 ‖g y - p y‖ := by
    intro y hy
    have hy1 := hyb y hy
    have hy2 : Rm ≤ ‖y‖ := by linarith
    have hxy : ‖x - y‖ ≤ η * r := by rw [← dist_eq_norm, dist_comm]; exact (mem_ball.1 hy).le
    have c1 := H1 x (hr ▸ hx) y (hxy.trans (by rw [← hr]; gcongr))
    rw [← hr] at c1
    have c2 : ‖K.Df (p x) - K.Df (p y)‖ ≤ ε / 4 / r ^ 2 := by
      rw [hP x (by linarith), hP y hy2, ← smul_sub, norm_smul, Real.norm_of_nonneg hm]
      calc _ ≤ m * (29 * η / r ^ 2) := by gcongr; exact invcube r0 hr.symm hy1 hxy η0.le (by linarith)
        _ = 29 * η * m / r ^ 2 := by ring
        _ ≤ _ := by gcongr
    have c3 : ε / 2 / r ^ 2 ≤ ‖K.Df (g y) - K.Df (p y)‖ := by
      have t1 : K.Df (g x) - K.Df (p x) = (K.Df (g x) - K.Df (g y)) + (K.Df (g y) - K.Df (p y)) - (K.Df (p x) - K.Df (p y)) := by abel
      have t2 := norm_sub_le ((K.Df (g x) - K.Df (g y)) + (K.Df (g y) - K.Df (p y))) (K.Df (p x) - K.Df (p y))
      rw [← t1] at t2
      have t3 := norm_add_le (K.Df (g x) - K.Df (g y)) (K.Df (g y) - K.Df (p y))
      have t4 : ε / r ^ 2 = ε / 4 / r ^ 2 + ε / 4 / r ^ 2 + ε / 2 / r ^ 2 := by ring
      linarith
    have c4 : ‖g y‖ + ‖p y‖ ≤ 4 * B / r := by
      have q1 : B / ‖y‖ ≤ 2 * B / r := by
        calc _ ≤ B / (r / 2) := by gcongr
          _ = _ := by field_simp
      have q2 : 4 * B / r = 2 * B / r + 2 * B / r := by ring
      linarith [hgB y hy2, hpB y hy2]
    have c5 : e / r ≤ ‖g y - p y‖ := by
      have q1 : ε / 2 / r ^ 2 ≤ d K / K.a0 * (4 * B / r) * ‖g y - p y‖ := c3.trans ((lipDf K _ _).trans (by gcongr))
      have q2 : d K / K.a0 * (4 * B / r) * (e / r) = ε / 2 / r ^ 2 := by rw [he]; field_simp; ring
      rw [← q2] at q1
      exact le_of_mul_le_mul_left q1 (by positivity)
    refine le_trans ?_ (N_mono ha (by positivity) c5)
    unfold N
    have q3 : e / r ≤ e := div_le_self e0.le r1
    calc _ = (e / r) ^ 3 / (K.a0 + e) := by field_simp
      _ ≤ _ := by gcongr
  have hsub : ball x (η * r) ⊆ (ball (0 : Space) (r / 2))ᶜ := fun y hy => by simpa using hyb y hy
  calc _ = ∫ y in ball x (η * r), e ^ 3 / (r ^ 3 * (K.a0 + e)) := by
        rw [setIntegral_const, volb x ηr.le, smul_eq_mul, ← hvd]; field_simp
    _ ≤ ∫ y in ball x (η * r), N K.a0 ‖g y - p y‖ := setIntegral_mono_on (on_ball continuous_const _ _) hi.integrableOn measurableSet_ball low
    _ ≤ _ := setIntegral_mono_set hi.integrableOn (Eventually.of_forall fun x => N_nonneg ha (norm_nonneg _)) (LE.le.eventuallyLE hsub)

/-- finite energy bounds the integral of |q|^3/(a0+|q|) -/
lemma growth {K : SOB1.Coef} {g p : Space → Space} (hg : AEStronglyMeasurable (fun x => g x - p x) volume)
    (hi : Integrable (energy K p (fun x => g x - p x)) volume) : Integrable (fun x => N K.a0 ‖g x - p x‖) volume := by
  have ha := K.a0_pos
  have hc := K.c_pos
  have hcont : Continuous fun y : Space => ‖y‖ ^ 3 / (K.a0 + ‖y‖) :=
    (continuous_norm.pow 3).div (continuous_const.add continuous_norm) fun y => by positivity
  apply (hi.const_mul (8 * (K.a0 ^ 2 / K.c))).mono' (hcont.comp_aestronglyMeasurable hg)
  refine Eventually.of_forall fun x => ?_
  have hb := Spine4.S2b.formB_bregman_lower K (p x) (g x - p x)
  have hn := norm_nonneg (g x - p x)
  change ‖N K.a0 ‖g x - p x‖‖ ≤ _
  rw [Real.norm_of_nonneg (N_nonneg ha hn)]
  have h1 := N_two ha (by positivity : 0 ≤ ‖g x - p x‖ / 2)
  rw [show 2 * (‖g x - p x‖ / 2) = ‖g x - p x‖ by ring] at h1
  have h2 : 8 * N K.a0 (‖g x - p x‖ / 2) = 8 * (K.a0 ^ 2 / K.c) * (K.c / K.a0 ^ 2 * ((‖g x - p x‖ / 2) ^ 3 / (K.a0 + ‖g x - p x‖ / 2))) := by
    unfold N; field_simp
  exact h1.trans (h2.le.trans (mul_le_mul_of_nonneg_left hb (by positivity)))

/-- C2: far from an isolated body the flux is Newton's -/
theorem _root_.FEX6.fluxFar (hH : FEX6.FluxHolder) (hL : FEX6.LowMean) (K : SOB1.Coef) : FEX6.FluxFar K := by
  intro f g hb _ hiso hg
  obtain ⟨⟨u, hu⟩, hs, f0, p, hr, hE⟩ := hiso
  have ha := K.a0_pos
  have hd := d_pos K
  have hpi := Real.pi_pos
  have hM := FEX2.C.mass_nonneg hr
  obtain ⟨m, hmd⟩ : ∃ m : ℝ, m = (∫ y, f y) / (4 * Real.pi) := ⟨_, rfl⟩
  have hm : 0 ≤ m := by rw [hmd]; positivity
  have hi : Integrable (fun x => N K.a0 ‖g x - p x‖) volume := growth (hg.sub hr.field.cont).aestronglyMeasurable hE
  obtain ⟨R1, r1, hP⟩ := round_far hr
  rw [← hmd] at hP
  obtain ⟨R2, hR2⟩ := (hb.2.1.isCompact.isBounded).subset_ball (0 : Space)
  have hf : ∀ x, R2 ≤ ‖x‖ → f x = 0 := fun x hx => by
    by_contra hn
    have := hR2 (subset_tsupport _ hn)
    rw [mem_ball_zero_iff] at this; linarith
  have rd : ∀ (w : Space) (r Y : ℝ), 0 ≤ Y → 1 ≤ r → ‖K.Df w‖ ≤ Y / r ^ 2 → ‖w‖ ≤ (Y / d K + K.a0) / r := by
    intro w r Y hY h1 h
    apply back ha (by positivity) (norm_nonneg w) h1
    rw [normDf] at h
    rw [div_right_comm, le_div_iff₀ hd]; linarith
  have hPn : ∀ x, R1 ≤ ‖x‖ → ‖K.Df (p x)‖ ≤ m / ‖x‖ ^ 2 := fun x hx => by
    have x0 : 0 < ‖x‖ := by linarith
    rw [hP x hx, norm_smul, norm_smul, Real.norm_of_nonneg hm, Real.norm_of_nonneg (by positivity)]
    apply le_of_eq; field_simp
  have hpB := fun x (hx : R1 ≤ ‖x‖) => rd (p x) ‖x‖ m hm (r1.trans hx) (hPn x hx)
  obtain ⟨A, hA, hV⟩ := bigV hH hL K hb hu hg hs (r1.trans (le_max_left R1 R2)) (by positivity) (fun x hx => hf x ((le_max_right _ _).trans hx))
    (fun x hx => hpB x ((le_max_left _ _).trans hx)) hi
  obtain ⟨Rm, hRm⟩ : ∃ Rm : ℝ, Rm = 2 * max R1 R2 := ⟨_, rfl⟩
  have g1 : R1 ≤ Rm := by have := le_max_left R1 R2; linarith
  have g2 : R2 ≤ Rm := by have := le_max_right R1 R2; have := le_max_left R1 R2; linarith
  rw [← hRm] at hV
  set B := max (m / d K + K.a0) (A / d K + K.a0) with hBd
  have hB : 0 < B := lt_max_of_lt_left (by positivity)
  rw [Metric.tendsto_nhds]
  intro ε hε
  obtain ⟨τ, hτ, H⟩ := near_cost (p := p) hH K hb hu hg hs (r1.trans g1) hA hB hm (fun x hx => hf x (g2.trans hx)) hV
    (fun x hx => (rd (g x) ‖x‖ A hA.le ((r1.trans g1).trans hx) (hV x hx)).trans (by gcongr; exact le_max_right _ _))
    (fun x hx => (hpB x (g1.trans hx)).trans (by gcongr; exact le_max_left _ _)) (fun x hx => hP x (g1.trans hx)) hi hε
  obtain ⟨R3, r3, h3⟩ := tail hi hτ
  filter_upwards [(tendsto_norm_cocompact_atTop (E := Space)).eventually_ge_atTop (max (2 * Rm) (2 * R3))] with x hx
  have x1 : 2 * Rm ≤ ‖x‖ := (le_max_left _ _).trans hx
  have x2 : 2 * R3 ≤ ‖x‖ := (le_max_right _ _).trans hx
  have x0 : 0 < ‖x‖ := by linarith
  have e : ‖x‖ ^ 2 • K.Df (g x) - ((∫ y, f y) / (4 * Real.pi)) • (‖x‖⁻¹ • x) = ‖x‖ ^ 2 • (K.Df (g x) - K.Df (p x)) := by
    rw [hP x (by linarith), ← hmd, smul_sub, smul_smul, smul_smul, smul_smul]
    congr 2; field_simp
  rw [dist_zero_right, e, norm_smul, Real.norm_of_nonneg (by positivity)]
  by_contra hn
  push Not at hn
  have h4 := H x x1 (by rw [div_le_iff₀ (by positivity)]; linarith)
  have h5 : (∫ y in (ball (0 : Space) (‖x‖ / 2))ᶜ, N K.a0 ‖g y - p y‖) ≤ ∫ y in (ball (0 : Space) R3)ᶜ, N K.a0 ‖g y - p y‖ :=
    setIntegral_mono_set hi.integrableOn (Eventually.of_forall fun x => N_nonneg ha (norm_nonneg _))
      (LE.le.eventuallyLE (Set.compl_subset_compl.2 (ball_subset_ball (by linarith))))
  linarith
end FEX6.C

#print axioms FEX6.lowMean
#print axioms FEX6.fluxFar
