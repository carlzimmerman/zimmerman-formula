import Gap

/-! Completeness for the mixed Form B cost. A fast subsequence converges
pointwise off a null set by Markov and Borel–Cantelli. Fatou then recovers
convergence of the entire sequence in cost, even on infinite measure spaces. -/
noncomputable section
open MeasureTheory Filter Topology
namespace Astra63.Gap

variable {X : Type*} [MeasurableSpace X] {μ : Measure X}

private lemma norm_one_nonneg {f : X → ℝ} (hi : Integrable f μ) (hn : 0 ≤ᵐ[μ] f) :
    eLpNorm f 1 μ = ENNReal.ofReal (∫ x, f x ∂μ) := by
  rw [eLpNorm_one_eq_lintegral_enorm, ← ofReal_integral_norm_eq_lintegral_enorm hi]
  congr 1
  apply integral_congr_ae
  filter_upwards [hn] with x hx using Real.norm_of_nonneg hx

/-- Fatou for an eventual integral bound, in real-integral notation. -/
theorem fatou_bound {f : ℕ → X → ℝ} {g : X → ℝ} {C : ℝ}
    (hc : 0 ≤ C) (hi : ∀ n, Integrable (f n) μ)
    (hnn : ∀ n, 0 ≤ᵐ[μ] f n) (hg : 0 ≤ᵐ[μ] g)
    (hb : ∀ᶠ n in atTop, (∫ x, f n x ∂μ) ≤ C)
    (ht : ∀ᵐ x ∂μ, Tendsto (fun n => f n x) atTop (𝓝 (g x))) :
    Integrable g μ ∧ (∫ x, g x ∂μ) ≤ C := by
  have hn : eLpNorm g 1 μ ≤ ENNReal.ofReal C := by
    refine Lp.eLpNorm_le_of_ae_tendsto (f := f) ?_ (fun n => (hi n).1) ht
    filter_upwards [hb] with n h
    rw [norm_one_nonneg (hi n) (hnn n)]
    exact ENNReal.ofReal_le_ofReal h
  have ig : Integrable g μ := memLp_one_iff_integrable.mp
    ⟨aestronglyMeasurable_of_tendsto_ae atTop (fun n => (hi n).1) ht,
      hn.trans_lt ENNReal.ofReal_lt_top⟩
  rw [norm_one_nonneg ig hg, ENNReal.ofReal_le_ofReal_iff hc] at hn
  exact ⟨ig,hn⟩

lemma split_mono {a t s : ℝ} (ha : 0 < a) (ht : 0 ≤ t) (h : t ≤ s) :
    split a t ≤ split a s := by
  unfold split
  gcongr

lemma split_double (a t : ℝ) :
    split a (2*t) ≤ 8 * split a t := by
  unfold split
  rw [mul_min_of_nonneg _ _ (by norm_num : (0:ℝ) ≤ 8)]
  apply min_le_min
  · ring_nf
    exact le_rfl
  · nlinarith [sq_nonneg t]

variable {E : Type*} [NormedAddCommGroup E] (K : SOB1.Coef)

omit [MeasurableSpace X] in
lemma cost_nn (q r : X → E) (x : X) : 0 ≤ distanceCost K q r x := by
  have := K.a0_pos
  unfold distanceCost split
  exact le_min (by positivity) (by positivity)

omit [MeasurableSpace X] in
lemma cost_triangle (q r s : X → E) (x : X) :
    distanceCost K q s x ≤ 8 * (distanceCost K q r x + distanceCost K r s x) := by
  have hm := norm_sub_le_norm_sub_add_norm_sub (q x) (r x) (s x)
  rcases le_total ‖q x - r x‖ ‖r x - s x‖ with h|h
  · have h' := split_mono K.a0_pos (norm_nonneg (q x - s x))
      (show ‖q x - s x‖ ≤ 2*‖r x - s x‖ by linarith)
    exact (h'.trans (split_double K.a0 _)).trans
      (mul_le_mul_of_nonneg_left (le_add_of_nonneg_left (cost_nn K q r x)) (by norm_num))
  · have h' := split_mono K.a0_pos (norm_nonneg (q x - s x))
      (show ‖q x - s x‖ ≤ 2*‖q x - r x‖ by linarith)
    exact (h'.trans (split_double K.a0 _)).trans
      (mul_le_mul_of_nonneg_left (le_add_of_nonneg_right (cost_nn K r s x)) (by norm_num))

variable [CompleteSpace E] {u : ℕ → X → E}

private theorem fast_subsequence
    (hi : ∀ i j, Integrable (distanceCost K (u i) (u j)) μ)
    (h : ∀ ε > 0, ∃ N : ℕ, ∀ i ≥ N, ∀ j ≥ N,
      (∫ x, distanceCost K (u i) (u j) x ∂μ) < ε) :
    ∃ (q : X → E) (φ : ℕ → ℕ), StrictMono φ ∧
      ∀ᵐ x ∂μ, Tendsto (fun n => u (φ n) x) atTop (𝓝 (q x)) := by
  let b (n : ℕ) : ℝ := (1/2 : ℝ)^n
  let d (n : ℕ) := split K.a0 (b n)
  have hb (n : ℕ) : 0 < b n := by unfold b; positivity
  have hd (n : ℕ) : 0 < d n := by
    have := hb n
    have := K.a0_pos
    unfold d split
    exact lt_min (by positivity) (by positivity)
  have hs : Summable b := summable_geometric_of_lt_one (by norm_num) (by norm_num)
  choose N hN using fun n => h (b n * d n) (mul_pos (hb n) (hd n))
  let φ := Nat.rec (motive := fun _ => ℕ) (N 0) (fun n p => max (N (n+1)) (p+1))
  have hφ : StrictMono φ := strictMono_nat_of_lt_succ fun n =>
    lt_of_lt_of_le (Nat.lt_succ_self (φ n)) (le_max_right (N (n+1)) _)
  have hn (n : ℕ) : N n ≤ φ n := by
    cases n with
    | zero => exact le_rfl
    | succ n => exact le_max_left _ (φ n + 1)
  let f (n : ℕ) (x : X) := distanceCost K (u (φ n)) (u (φ (n+1))) x / d n
  let S (n : ℕ) := {x | 1 ≤ ENNReal.ofReal (f n x)}
  have hS (n : ℕ) : μ (S n) ≤ ENNReal.ofReal (b n) := by
    have hf : Integrable (f n) μ := (hi _ _).div_const _
    have hf0 : 0 ≤ᵐ[μ] f n :=
      Eventually.of_forall fun x => div_nonneg (cost_nn K _ _ x) (hd n).le
    have hm := mul_meas_ge_le_lintegral₀ hf.aemeasurable.ennreal_ofReal 1
    rw [one_mul, ← ofReal_integral_eq_lintegral_ofReal hf hf0] at hm
    apply hm.trans
    apply ENNReal.ofReal_le_ofReal
    unfold f
    rw [integral_div,div_le_iff₀ (hd n)]
    exact (hN n _ (hn n) _ ((hn n).trans (hφ.monotone (Nat.le_succ n)))).le
  refine ⟨fun x => limUnder atTop (fun n => u (φ n) x), φ, hφ, ?_⟩
  filter_upwards [ae_eventually_notMem
    (ne_top_of_le_ne_top hs.tsum_ofReal_ne_top (ENNReal.tsum_le_tsum hS))] with x hx
  have hc : CauchySeq (fun n => u (φ n) x) := by
    apply cauchySeq_of_summable_dist
    apply Summable.of_norm_bounded_eventually_nat hs
    filter_upwards [hx] with n hn'
    rw [Real.norm_of_nonneg dist_nonneg,dist_eq_norm]
    by_contra! hlt
    apply hn'
    exact ENNReal.one_le_ofReal.mpr ((one_le_div (hd n)).mpr
      (split_mono K.a0_pos (hb n).le hlt.le))
  obtain ⟨y,hy⟩ := cauchySeq_tendsto_of_complete hc
  rw [hy.limUnder_eq]
  exact hy

/-- Every mixed-cost Cauchy sequence converges in cost and admits a
strictly increasing subsequence converging almost everywhere. -/
theorem modular_limit
    (hu : ∀ i, AEStronglyMeasurable (u i) μ)
    (hi : ∀ i j, Integrable (distanceCost K (u i) (u j)) μ)
    (h : ∀ ε > 0, ∃ N : ℕ, ∀ i ≥ N, ∀ j ≥ N,
      (∫ x, distanceCost K (u i) (u j) x ∂μ) < ε) :
    ∃ (q : X → E) (φ : ℕ → ℕ), StrictMono φ ∧ AEStronglyMeasurable q μ ∧
      (∀ᵐ x ∂μ, Tendsto (fun n => u (φ n) x) atTop (𝓝 (q x))) ∧
      (∀ i, Integrable (distanceCost K (u i) q) μ) ∧
      Tendsto (fun i => ∫ x, distanceCost K (u i) q x ∂μ) atTop (𝓝 0) := by
  obtain ⟨q,φ,hφ,ht⟩ := fast_subsequence K hi h
  have hq := aestronglyMeasurable_of_tendsto_ae atTop (fun n => hu (φ n)) ht
  have hc : Continuous (fun z : E => split K.a0 ‖z‖) := by unfold split; fun_prop
  have tail (ε : ℝ) (he : 0 < ε) : ∀ᶠ i in atTop,
      Integrable (distanceCost K (u i) q) μ ∧
      (∫ x, distanceCost K (u i) q x ∂μ) ≤ ε := by
    obtain ⟨N,hN⟩ := h ε he
    filter_upwards [eventually_ge_atTop N] with i hni
    apply fatou_bound he.le (fun n => hi i (φ n))
      (fun n => Eventually.of_forall (cost_nn K _ _)) (Eventually.of_forall (cost_nn K _ _))
    · filter_upwards [hφ.tendsto_atTop.eventually (eventually_ge_atTop N)] with n hn
      exact (hN i hni _ hn).le
    · filter_upwards [ht] with x hx
      exact (hc.tendsto _).comp ((tendsto_const_nhds (x := u i x)).sub hx)
  refine ⟨q,φ,hφ,hq,ht,?_,?_⟩
  · obtain ⟨j,hj,_⟩ := (tail 1 one_pos).exists
    intro i
    have hm : AEStronglyMeasurable (distanceCost K (u i) q) μ :=
      hc.comp_aestronglyMeasurable ((hu i).sub hq)
    apply (((hi i j).add hj).const_mul 8).mono' hm
    refine Eventually.of_forall fun x => ?_
    rw [Real.norm_of_nonneg (cost_nn K _ _ x)]
    exact cost_triangle K (u i) (u j) q x
  · apply tendsto_order.2
    constructor
    · intro a ha
      exact Eventually.of_forall fun i => ha.trans_le (integral_nonneg (cost_nn K _ _))
    · intro b hb
      filter_upwards [tail (b/2) (half_pos hb)] with i hi'
      exact hi'.2.trans_lt (half_lt_self hb)

#print axioms fatou_bound
#print axioms modular_limit
end Astra63.Gap
