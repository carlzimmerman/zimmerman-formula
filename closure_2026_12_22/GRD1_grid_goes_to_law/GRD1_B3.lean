import GRD1_B2
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Topology.UniformSpace.HeineCantor

/-! GRD1, target 3, file 3: difference quotients of C^1 functions, and sampling a C^1 function that vanishes on the faces of the box. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PB
variable {n : ℕ} (B : SOB1.Box n) (m : ℕ)

theorem single_smul_one (i : Fin (n + 1)) (t : ℝ) : (Pi.single i t : SOB1.Pt n) = t • Pi.single i 1 := by
  funext j
  by_cases h : j = i
  · subst h; simp
  · simp [h]

/-- difference quotients of a C^1 function go to the partial derivative, uniformly on the closed box -/
theorem dq_unif {f : SOB1.Pt n → ℝ} (hf : ContDiff ℝ 1 f) (i : Fin (n + 1)) {ε : ℝ} (hε : 0 < ε) :
    ∃ δ > 0, ∀ x ∈ B.Qc, ∀ t : ℝ, t ≠ 0 → |t| ≤ δ →
      |(f (x + Pi.single i t) - f x) / t - ELV1.D3.pdi f i x| ≤ ε := by
  obtain ⟨R, hR⟩ := B.Qc_compact.isBounded.subset_closedBall 0
  have huc := (isCompact_closedBall (0 : SOB1.Pt n) (R + 1)).uniformContinuousOn_of_continuous
    (hf.continuous_fderiv one_ne_zero).continuousOn
  obtain ⟨δ, hδ, h⟩ := Metric.uniformContinuousOn_iff.1 huc ε hε
  refine ⟨min (δ / 2) 1, by positivity, fun x hx t ht htd => ?_⟩
  have hx0 := mem_closedBall_zero_iff.1 (hR hx)
  have ht1 : |t| ≤ 1 := htd.trans (min_le_right _ _)
  have ht2 : |t| < δ := lt_of_le_of_lt (htd.trans (min_le_left _ _)) (by linarith)
  have hns : ‖(Pi.single i t : SOB1.Pt n)‖ = |t| := by rw [Pi.norm_single, Real.norm_eq_abs]
  have hb : ∀ z ∈ Metric.closedBall x |t|, ‖fderiv ℝ f z - fderiv ℝ f x‖ ≤ ε := by
    intro z hz
    rw [Metric.mem_closedBall] at hz
    have hz0 : ‖z‖ ≤ R + 1 := by
      have := norm_le_norm_add_norm_sub' z x
      rw [dist_eq_norm] at hz
      linarith
    have := h z (mem_closedBall_zero_iff.2 hz0) x (mem_closedBall_zero_iff.2 (by linarith)) (hz.trans_lt ht2)
    rw [dist_eq_norm] at this
    exact this.le
  have hmv := (convex_closedBall x |t|).norm_image_sub_le_of_norm_fderiv_le' (𝕜 := ℝ) (f := f)
    (fun z _ => (hf.differentiable one_ne_zero) z) hb (Metric.mem_closedBall_self (abs_nonneg t))
    (y := x + Pi.single i t) (by rw [Metric.mem_closedBall, dist_eq_norm, add_sub_cancel_left, hns])
  rw [add_sub_cancel_left, hns] at hmv
  have e : fderiv ℝ f x (Pi.single i t) = t * ELV1.D3.pdi f i x := by
    rw [single_smul_one, map_smul, smul_eq_mul]; rfl
  rw [e, Real.norm_eq_abs] at hmv
  have e2 : (f (x + Pi.single i t) - f x) / t - ELV1.D3.pdi f i x
      = (f (x + Pi.single i t) - f x - t * ELV1.D3.pdi f i x) / t := by field_simp
  rw [e2, abs_div, div_le_iff₀ (abs_pos.2 ht)]
  exact hmv

theorem uc {f : SOB1.Pt n → ℝ} (hf : Continuous f) {ε : ℝ} (hε : 0 < ε) :
    ∃ δ > 0, ∀ x ∈ B.Qc, ∀ y ∈ B.Qc, (∀ i, |x i - y i| ≤ δ) → |f x - f y| ≤ ε := by
  obtain ⟨δ, hδ, h⟩ := Metric.uniformContinuousOn_iff.1
    (B.Qc_compact.uniformContinuousOn_of_continuous hf.continuousOn) ε hε
  refine ⟨δ / 2, by positivity, fun x hx y hy hxy => ?_⟩
  have hd : dist x y ≤ δ / 2 := (dist_pi_le_iff (by positivity)).2 fun i => by rw [Real.dist_eq]; exact hxy i
  have := h x hx y hy (by linarith)
  rw [Real.dist_eq] at this
  exact this.le

theorem side_small {δ : ℝ} (hδ : 0 < δ) : ∀ᶠ m : ℕ in atTop, ∀ i, side B m i ≤ δ := by
  rw [eventually_all]
  intro i
  have h := tendsto_const_div_atTop_nhds_zero_nat (B.L i)
  exact h.eventually (eventually_le_nhds hδ)

/-- the node k -/
def nd (k : Nd n) : SOB1.Pt n := fun i => (k i : ℝ) * side B m i

theorem nd_mem (hm : 0 < m) {k : Nd n} (hk : k ∈ boxCells n m) : nd B m k ∈ B.Qc := by
  intro i _
  have hs := side_pos B m hm i
  refine ⟨mul_nonneg (Nat.cast_nonneg _) hs.le, ?_⟩
  rw [← m_side B m hm i]
  exact mul_le_mul_of_nonneg_right (by exact_mod_cast ((mem_cells m).1 hk i).le) hs.le

theorem nd_add (k : Nd n) (i : Fin (n + 1)) : nd B m (k + Pi.single i 1) = nd B m k + Pi.single i (side B m i) := by
  funext j
  by_cases h : j = i
  · subst h; simp [nd]; ring
  · simp [nd, h]

theorem nd_near {k : Nd n} {x : SOB1.Pt n} (hx : x ∈ boxCell B m k) (i : Fin (n + 1)) : |nd B m k i - x i| ≤ side B m i := by
  have h := hx i trivial
  have h1 := h.1
  have h2 := h.2
  unfold nd
  rw [abs_le]
  constructor <;> linarith

open Classical in
/-- node values set to 0 on the walls and beyond -/
def cut (v : Nd n → ℝ) (k : Nd n) : ℝ := if ∃ i, k i = 0 ∨ m ≤ k i then 0 else v k

theorem cut_walls (v : Nd n → ℝ) : Walls m (cut m v) := by
  intro k hk
  unfold cut
  rw [ite_eq_left hk]

theorem cut_of_walls {v : Nd n → ℝ} (hv : Walls m v) : cut m v = v := by
  funext k
  unfold cut
  split_ifs with h
  · exact (hv k h).symm
  · rfl

theorem cut_sub (v v' : Nd n → ℝ) : cut m (v - v') = cut m v - cut m v' := by
  funext k
  unfold cut
  by_cases h : ∃ i, k i = 0 ∨ m ≤ k i <;> simp [h]

theorem vec_norm {w : SOB1.Vec n} {C : ℝ} (h : ∀ i, |w i| ≤ C) : ‖w‖ ≤ (n + 1) * C := by
  have h1 : ‖w‖ ≤ ∑ i, |w i| := by
    refine le_of_sq_le_sq ?_ (Finset.sum_nonneg fun _ _ => abs_nonneg _)
    rw [EuclideanSpace.norm_sq_eq]
    exact Finset.sum_sq_le_sq_sum_of_nonneg fun _ _ => abs_nonneg _
  refine h1.trans ((Finset.sum_le_sum fun i _ => h i).trans (le_of_eq ?_))
  simp

theorem cut_sample (hm : 0 < m) {ψ : SOB1.Pt n → ℝ} (h0 : ∀ (x : SOB1.Pt n) i, x i = 0 ∨ x i = B.L i → ψ x = 0)
    {k : Nd n} (hk : ∀ i, k i ≤ m) : cut m (fun k => ψ (nd B m k)) k = ψ (nd B m k) := by
  unfold cut
  split_ifs with h
  · obtain ⟨i, hi⟩ := h
    refine (h0 _ i ?_).symm
    rcases hi with hi | hi
    · left; simp [nd, hi]
    · right
      have : k i = m := le_antisymm (hk i) hi
      simp only [nd, this]
      exact m_side B m hm i
  · rfl

theorem sample_diff (hm : 0 < m) {ψ : SOB1.Pt n → ℝ} (h0 : ∀ (x : SOB1.Pt n) i, x i = 0 ∨ x i = B.L i → ψ x = 0)
    {k : Nd n} (hk : k ∈ boxCells n m) (i : Fin (n + 1)) :
    boxDiff B m (cut m fun k => ψ (nd B m k)) k i
      = (ψ (nd B m k + Pi.single i (side B m i)) - ψ (nd B m k)) / side B m i := by
  have hk' := (mem_cells m).1 hk
  rw [diff_apply, cut_sample B m hm h0 (fun j => (hk' j).le), cut_sample B m hm h0, nd_add]
  intro j
  by_cases h : j = i
  · subst h; simpa using hk' j
  · simpa [h] using (hk' j).le

/-- sampling a C^1 function that vanishes on the faces gives back the function and its gradient -/
theorem sample {ψ : SOB1.Pt n → ℝ} (hψ : ContDiff ℝ 1 ψ) (h0 : ∀ (x : SOB1.Pt n) i, x i = 0 ∨ x i = B.L i → ψ x = 0)
    {ε : ℝ} (hε : 0 < ε) : ∀ᶠ m : ℕ in atTop,
      ‖st B m (cut m fun k => ψ (nd B m k)) - (B.memLp_of_continuous hψ.continuous 2).toLp ψ‖ ≤ ε ∧
      ‖st B m (boxDiff B m (cut m fun k => ψ (nd B m k)))
        - (B.memLp_of_continuous (SOB1.Box.gradVec_continuous hψ) 2).toLp (SOB1.Box.gradVec ψ)‖ ≤ ε := by
  set c : ℝ := (measureUnivNNReal B.μ : ℝ) ^ (2 : ENNReal).toReal⁻¹ with hc
  have hc0 : 0 ≤ c := by positivity
  set η := ε / (2 * (n + 1) * (c + 1)) with hη
  have hη0 : 0 < η := by positivity
  have hηe : c * ((n + 1) * (2 * η)) ≤ ε := by
    have : (n + 1) * (2 * η) = ε / (c + 1) := by rw [hη]; field_simp
    rw [this, mul_div_assoc', div_le_iff₀ (by positivity)]
    nlinarith
  have hηe' : c * η ≤ ε := by
    refine le_trans (mul_le_mul_of_nonneg_left ?_ hc0) hηe
    have : (0:ℝ) ≤ n := Nat.cast_nonneg _
    nlinarith
  obtain ⟨δ₀, hδ₀, H0⟩ := uc B hψ.continuous hη0
  choose δ₁ hδ₁ H1 using fun i => dq_unif B hψ i hη0
  choose δ₂ hδ₂ H2 using fun i => uc B (SOB1.Box.pdi_continuous hψ i) hη0
  filter_upwards [side_small B hδ₀, eventually_all.2 fun i => side_small B (hδ₁ i),
    eventually_all.2 fun i => side_small B (hδ₂ i), eventually_gt_atTop 0] with m s0 s1 s2 hm
  have key : ∀ k ∈ boxCells n m, ∀ x ∈ boxCell B m k, nd B m k ∈ B.Qc ∧ x ∈ B.Qc :=
    fun k hk x hx => ⟨nd_mem B m hm hk, B.Q_sub (cell_sub B m hm hk hx)⟩
  constructor
  · refine (Lp.norm_le_of_ae_bound hη0.le ?_).trans hηe'
    filter_upwards [st_cell B m hm (cut m fun k => ψ (nd B m k)),
      (B.memLp_of_continuous hψ.continuous 2).coeFn_toLp,
      Lp.coeFn_sub (st B m (cut m fun k => ψ (nd B m k))) ((B.memLp_of_continuous hψ.continuous 2).toLp ψ)]
      with x h1 h2 h3
    obtain ⟨k, hk, hx, h1⟩ := h1
    rw [h3, Pi.sub_apply, h1, h2, cut_sample B m hm h0 (fun j => ((mem_cells m).1 hk j).le), Real.norm_eq_abs]
    exact H0 _ (key k hk x hx).1 _ (key k hk x hx).2 fun i => (nd_near B m hx i).trans (s0 i)
  · refine (Lp.norm_le_of_ae_bound (C := (n + 1) * (2 * η)) (by positivity) ?_).trans hηe
    filter_upwards [st_cell B m hm (boxDiff B m (cut m fun k => ψ (nd B m k))),
      (B.memLp_of_continuous (SOB1.Box.gradVec_continuous hψ) 2).coeFn_toLp,
      Lp.coeFn_sub (st B m (boxDiff B m (cut m fun k => ψ (nd B m k))))
        ((B.memLp_of_continuous (SOB1.Box.gradVec_continuous hψ) 2).toLp (SOB1.Box.gradVec ψ))]
      with x h1 h2 h3
    obtain ⟨k, hk, hx, h1⟩ := h1
    rw [h3, Pi.sub_apply, h1, h2]
    refine vec_norm fun i => ?_
    rw [PiLp.sub_apply, sample_diff B m hm h0 hk]
    have a1 := H1 i _ (key k hk x hx).1 (side B m i) (side_pos B m hm i).ne'
      (by rw [abs_of_pos (side_pos B m hm i)]; exact s1 i i)
    have a2 := H2 i _ (key k hk x hx).1 _ (key k hk x hx).2 fun j => (nd_near B m hx j).trans (s2 i j)
    have e : SOB1.Box.gradVec ψ x i = ELV1.D3.pdi ψ i x := rfl
    rw [e]
    have := abs_add_le ((ψ (nd B m k + Pi.single i (side B m i)) - ψ (nd B m k)) / side B m i - ELV1.D3.pdi ψ i (nd B m k))
      (ELV1.D3.pdi ψ i (nd B m k) - ELV1.D3.pdi ψ i x)
    rw [sub_add_sub_cancel] at this
    linarith

end GRD1.PB
