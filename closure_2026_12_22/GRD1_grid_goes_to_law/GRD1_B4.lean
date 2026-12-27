import GRD1_B3
import Mathlib.Analysis.Normed.Module.WeakDual
import Mathlib.Analysis.InnerProductSpace.Dual

/-! GRD1, target 3, file 4: summation by parts against a C^1 function, and weak limits of bounded lattice states along an ultrafilter. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PB
variable {n : ℕ} (B : SOB1.Box n) (m : ℕ)

/-- a bounded family in a Hilbert space has a weak limit along an ultrafilter -/
theorem weak_lim {H : Type} [NormedAddCommGroup H] [InnerProductSpace ℝ H] [CompleteSpace H] (𝒰 : Ultrafilter ℕ) (f : ℕ → H)
    {C : ℝ} (h : ∀ᶠ n in (𝒰 : Filter ℕ), ‖f n‖ ≤ C) :
    ∃ x, ∀ y, Tendsto (fun n => inner ℝ y (f n)) 𝒰 (𝓝 (inner ℝ y x)) := by
  set F : ℕ → WeakDual ℝ H := fun n => StrongDual.toWeakDual (InnerProductSpace.toDual ℝ H (f n)) with hF
  have hmem : (WeakDual.toStrongDual ⁻¹' Metric.closedBall (0 : StrongDual ℝ H) C) ∈ 𝒰.map F := by
    rw [Ultrafilter.mem_map]
    filter_upwards [h] with n hn
    show InnerProductSpace.toDual ℝ H (f n) ∈ Metric.closedBall (0 : StrongDual ℝ H) C
    rw [mem_closedBall_zero_iff, LinearIsometryEquiv.norm_map]
    exact hn
  obtain ⟨g, -, hg⟩ := (WeakDual.isCompact_closedBall (𝕜 := ℝ) (0 : StrongDual ℝ H) C).ultrafilter_le_nhds' _ hmem
  refine ⟨(InnerProductSpace.toDual ℝ H).symm (WeakDual.toStrongDual g), fun y => ?_⟩
  have h1 : Tendsto (fun n => F n y) 𝒰 (𝓝 (g y)) :=
    ((WeakDual.eval_continuous (𝕜 := ℝ) y).tendsto g).comp (show Tendsto F 𝒰 (𝓝 g) from hg)
  have e1 : ∀ n, F n y = inner ℝ y (f n) := fun n => by
    rw [real_inner_comm]; exact InnerProductSpace.toDual_apply_apply
  have e2 : g y = inner ℝ y ((InnerProductSpace.toDual ℝ H).symm (WeakDual.toStrongDual g)) := by
    rw [real_inner_comm, InnerProductSpace.toDual_symm_apply]; rfl
  simp only [e1] at h1
  rwa [e2] at h1

theorem shift_sum (i : Fin (n + 1)) {F : Nd n → ℝ} (hF : ∀ k, k i = 0 ∨ m ≤ k i → F k = 0) :
    ∑ k ∈ boxCells n m, F (k + Pi.single i 1) = ∑ k ∈ boxCells n m, F k := by
  classical
  have hinj : Function.Injective fun k : Nd n => k + Pi.single i 1 := add_left_injective _
  rw [← Finset.sum_image (f := F) (g := fun k : Nd n => k + Pi.single i 1) fun a _ b _ h => hinj h]
  have h1 := Finset.sum_subset (f := F) (Finset.subset_union_left
    (s₁ := (boxCells n m).image fun k : Nd n => k + Pi.single i 1) (s₂ := boxCells n m)) ?_
  · have h2 := Finset.sum_subset (f := F) (Finset.subset_union_right
      (s₁ := (boxCells n m).image fun k : Nd n => k + Pi.single i 1) (s₂ := boxCells n m)) ?_
    · rw [h1, h2]
    · intro k hk hk'
      rcases Finset.mem_union.1 hk with h | h
      · obtain ⟨l, hl, rfl⟩ := Finset.mem_image.1 h
        refine hF _ (Or.inr ?_)
        by_contra hc
        refine hk' ((mem_cells m).2 fun j => ?_)
        by_cases hj : j = i
        · subst hj; omega
        · simpa [hj] using (mem_cells m).1 hl j
      · exact absurd h hk'
  · intro k hk hk'
    rcases Finset.mem_union.1 hk with h | h
    · exact absurd h hk'
    · refine hF _ (Or.inl ?_)
      by_contra hc
      refine hk' (Finset.mem_image.2 ⟨k - Pi.single i 1, (mem_cells m).2 fun j => ?_, ?_⟩)
      · have := (mem_cells m).1 h j
        simp only [Pi.sub_apply]; omega
      · funext j
        by_cases hj : j = i
        · subst hj; simp; omega
        · simp [hj]

theorem cell_int_shift (hm : 0 < m) (i : Fin (n + 1)) {k : Nd n} (hk : k ∈ boxCells n m) (hi : k i ≠ 0) (χ : SOB1.Pt n → ℝ) :
    ∫ x in boxCell B m (k - Pi.single i 1), χ x ∂B.μ = ∫ x in boxCell B m k, χ (x + Pi.single i (-side B m i)) ∂B.μ := by
  have hk' : k - Pi.single i 1 ∈ boxCells n m := (mem_cells m).2 fun j => by
    have := (mem_cells m).1 hk j
    simp only [Pi.sub_apply]; omega
  unfold SOB1.Box.μ
  rw [Measure.restrict_restrict (cell_meas B m _), Measure.restrict_restrict (cell_meas B m _),
    inter_eq_self_of_subset_left (cell_sub B m hm hk), inter_eq_self_of_subset_left (cell_sub B m hm hk')]
  have h := (measurePreserving_add_right (volume : Measure (SOB1.Pt n)) (Pi.single i (-side B m i))).setIntegral_preimage_emb
    (measurableEmbedding_addRight _) χ (boxCell B m (k - Pi.single i 1))
  rw [← h]
  congr 2
  ext x
  simp only [boxCell, mem_preimage, mem_univ_pi]
  refine forall_congr' fun j => ?_
  by_cases hj : j = i
  · subst hj
    have h1 : ((k j - 1 : ℕ) : ℝ) = (k j : ℝ) - 1 := by rw [Nat.cast_sub (by omega)]; simp
    simp only [Pi.sub_apply, Pi.add_apply, Pi.single_eq_same, h1, mem_Ioo]
    constructor <;> intro h <;> constructor <;> linarith [h.1, h.2]
  · simp [hj]

/-- summation by parts -/
theorem parts (hm : 0 < m) {v : Nd n → ℝ} (hv : Walls m v) {χ : SOB1.Pt n → ℝ} (hχ : Continuous χ) (i : Fin (n + 1)) :
    ∫ x, χ x * boxStep B m (fun k => boxDiff B m v k i) x ∂B.μ
      = ∑ k ∈ boxCells n m, v k * ∫ x in boxCell B m k, -((χ (x + Pi.single i (-side B m i)) - χ x) / (-side B m i)) ∂B.μ := by
  have hs := (side_pos B m hm i).ne'
  rw [int_mul_step B m (B.integrable_of_continuous hχ)]
  set c : Nd n → ℝ := fun k => ∫ x in boxCell B m k, χ x ∂B.μ with hc
  have h1 := shift_sum m i (F := fun k => c (k - Pi.single i 1) * v k) fun k hk => by
    show c (k - Pi.single i 1) * v k = 0
    rw [hv k ⟨i, hk⟩, mul_zero]
  have e1 : ∑ k ∈ boxCells n m, (∫ x in boxCell B m k, χ x ∂B.μ) * boxDiff B m v k i
      = (∑ k ∈ boxCells n m, c k * v (k + Pi.single i 1) - ∑ k ∈ boxCells n m, c k * v k) / side B m i := by
    rw [← Finset.sum_sub_distrib, Finset.sum_div]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [diff_apply]; ring
  have e2 : ∑ k ∈ boxCells n m, c k * v (k + Pi.single i 1) = ∑ k ∈ boxCells n m, c (k - Pi.single i 1) * v k := by
    rw [← h1]
    refine Finset.sum_congr rfl fun k _ => ?_
    have e0 : k + Pi.single i 1 - Pi.single i 1 = k := by
      funext j
      simp only [Pi.sub_apply, Pi.add_apply]; omega
    show _ = c (k + Pi.single i 1 - Pi.single i 1) * v (k + Pi.single i 1)
    rw [e0]
  rw [e1, e2, ← Finset.sum_sub_distrib, Finset.sum_div]
  refine Finset.sum_congr rfl fun k hk => ?_
  by_cases hi : k i = 0
  · rw [hv k ⟨i, Or.inl hi⟩]; ring
  · have hχ' : Continuous fun x : SOB1.Pt n => χ (x + Pi.single i (-side B m i)) := by fun_prop
    have e3 : ∫ x in boxCell B m k, -((χ (x + Pi.single i (-side B m i)) - χ x) / (-side B m i)) ∂B.μ
        = (c (k - Pi.single i 1) - c k) / side B m i := by
      simp only [hc]
      rw [cell_int_shift B m hm i hk hi χ,
        ← integral_sub (B.integrable_of_continuous hχ').integrableOn (B.integrable_of_continuous hχ).integrableOn,
        ← integral_div]
      refine integral_congr_ae (Eventually.of_forall fun x => ?_)
      field_simp
    rw [e3]; ring

/-- tested with a C^1 function the lattice slopes are the weak gradient of the lattice values, up to a vanishing fraction -/
theorem parts_lim {χ : SOB1.Pt n → ℝ} (hχ : ContDiff ℝ 1 χ) (i : Fin (n + 1)) {ε : ℝ} (hε : 0 < ε) :
    ∀ᶠ m : ℕ in atTop, ∀ v, Walls m v →
      |∫ x, χ x * boxStep B m (fun k => boxDiff B m v k i) x ∂B.μ + ∫ x, ELV1.D3.pdi χ i x * boxStep B m v x ∂B.μ|
        ≤ ε * (B.μ.real univ + ‖st B m v‖ ^ 2) := by
  obtain ⟨δ, hδ, H⟩ := dq_unif B hχ i hε
  filter_upwards [side_small B hδ, eventually_gt_atTop 0] with m hs hm v hv
  have hsp := side_pos B m hm i
  have hd := SOB1.Box.pdi_continuous hχ i
  have hχ' : Continuous fun x : SOB1.Pt n => -((χ (x + Pi.single i (-side B m i)) - χ x) / (-side B m i)) := by
    have := hχ.continuous
    fun_prop
  rw [parts B m hm hv hχ.continuous, int_mul_step B m (B.integrable_of_continuous hd), ← Finset.sum_add_distrib]
  have h1 : ∀ k ∈ boxCells n m,
      |v k * ∫ x in boxCell B m k, -((χ (x + Pi.single i (-side B m i)) - χ x) / (-side B m i)) ∂B.μ
        + (∫ x in boxCell B m k, ELV1.D3.pdi χ i x ∂B.μ) * v k| ≤ (∏ i, side B m i) * (ε * (1 + v k ^ 2)) := by
    intro k hk
    have e : v k * (∫ x in boxCell B m k, -((χ (x + Pi.single i (-side B m i)) - χ x) / (-side B m i)) ∂B.μ)
        + (∫ x in boxCell B m k, ELV1.D3.pdi χ i x ∂B.μ) * v k
        = v k * ∫ x in boxCell B m k, (-((χ (x + Pi.single i (-side B m i)) - χ x) / (-side B m i)) + ELV1.D3.pdi χ i x) ∂B.μ := by
      rw [integral_add (B.integrable_of_continuous hχ').integrableOn (B.integrable_of_continuous hd).integrableOn]
      ring
    have h2 := norm_setIntegral_le_of_norm_le_const (μ := B.μ) (s := boxCell B m k) (C := ε)
      (f := fun x => -((χ (x + Pi.single i (-side B m i)) - χ x) / (-side B m i)) + ELV1.D3.pdi χ i x)
      (measure_lt_top _ _) fun x hx => by
        have := H x (B.Q_sub (cell_sub B m hm hk hx)) (-side B m i) (neg_ne_zero.2 hsp.ne')
          (by rw [abs_neg, abs_of_pos hsp]; exact hs i)
        rw [Real.norm_eq_abs, neg_add_eq_sub, abs_sub_comm]
        exact this
    rw [Real.norm_eq_abs, cell_vol B m hm hk] at h2
    have h3 : |v k| ≤ 1 + v k ^ 2 := by
      rw [← sq_abs]; nlinarith [sq_nonneg (|v k| - 1), abs_nonneg (v k)]
    rw [e, abs_mul]
    have h4 := mul_le_mul h3 h2 (abs_nonneg _) (by positivity)
    linarith
  refine (Finset.abs_sum_le_sum_abs _ _).trans ((Finset.sum_le_sum h1).trans (le_of_eq ?_))
  have h5 := int_st B m hm (fun _ : ℝ => (1 : ℝ)) v
  rw [integral_const, smul_eq_mul, mul_one] at h5
  rw [h5, st_norm_sq B m hm, ← Finset.sum_add_distrib, Finset.mul_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [Real.norm_eq_abs, sq_abs]; ring

theorem inner_evL {χ : SOB1.Pt n → ℝ} (hχ : Continuous χ) (i : Fin (n + 1)) (y : B.Y) :
    inner ℝ ((B.memLp_of_continuous (SOB1.Box.ev_continuous i hχ) 2).toLp _) y = ∫ x, χ x * (y : SOB1.Pt n → SOB1.Vec n) x i ∂B.μ := by
  rw [L2.inner_def]
  refine integral_congr_ae ?_
  filter_upwards [(B.memLp_of_continuous (SOB1.Box.ev_continuous i hχ) 2).coeFn_toLp] with x hx
  rw [hx, real_inner_comm, SOB1.Box.inner_ev, mul_comm]

/-- weak limits of bounded lattice states that vanish on the walls are pairs (U b, Grad b) -/
theorem weak_closed (𝒰 : Ultrafilter ℕ) (h𝒰 : (𝒰 : Filter ℕ) ≤ atTop) (M : ℕ → ℕ) (hM : ∀ j, j + 1 ≤ M j)
    (v : ℕ → Nd n → ℝ) (hv : ∀ j, Walls (M j) (v j)) {C : ℝ}
    (hC : ∀ᶠ j in (𝒰 : Filter ℕ), ‖st B (M j) (boxDiff B (M j) (v j))‖ ≤ C) :
    ∃ b : SOB1.Box.V n, (∀ y, Tendsto (fun j => inner ℝ y (st B (M j) (v j))) 𝒰 (𝓝 (inner ℝ y (B.U b)))) ∧
      ∀ y, Tendsto (fun j => inner ℝ y (st B (M j) (boxDiff B (M j) (v j)))) 𝒰 (𝓝 (inner ℝ y (B.Grad b))) := by
  have hMp : ∀ j, 0 < M j := fun j => by have := hM j; omega
  have hMt : Tendsto M 𝒰 atTop :=
    (tendsto_atTop_mono (fun j => (Nat.le_succ j).trans (hM j)) tendsto_id).mono_left h𝒰
  have hP : ∀ᶠ j in (𝒰 : Filter ℕ), ‖st B (M j) (v j)‖ ≤ B.L 0 * C := by
    filter_upwards [hC] with j hj
    exact (poinc B (M j) (hMp j) (walls_zero (M j) (hv j))).trans (mul_le_mul_of_nonneg_left hj (B.L_pos 0).le)
  obtain ⟨w, hw⟩ := weak_lim 𝒰 _ hP
  obtain ⟨H, hH⟩ := weak_lim 𝒰 _ hC
  obtain ⟨b, hb1, hb2⟩ := B.H1_of_chi (Lp.memLp w) (Lp.memLp H) fun i μ => by
    have hχ := B.chi_contDiff i μ
    have hd := SOB1.Box.pdi_continuous hχ i
    set χ := B.chi i μ with hχd
    have h1 := hH ((B.memLp_of_continuous (SOB1.Box.ev_continuous i hχ.continuous) 2).toLp _)
    have h2 := hw ((B.memLp_of_continuous hd 2).toLp _)
    have h3 := (h1.add h2).abs
    rw [inner_evL B hχ.continuous, B.inner_toLp_left hd] at h3
    set S := ∫ x, χ x * (H : SOB1.Pt n → SOB1.Vec n) x i ∂B.μ + ∫ x, ELV1.D3.pdi χ i x * (w : SOB1.Pt n → ℝ) x ∂B.μ with hS
    set KK := B.μ.real univ + (B.L 0 * C) ^ 2 + 1 with hKK
    have hK : 0 < KK := by positivity
    have h4 : ∀ ε > 0, |S| ≤ 0 + ε := by
      intro ε hε
      refine le_of_tendsto h3 ?_
      filter_upwards [hMt.eventually (parts_lim B hχ i (ε := ε / KK) (by positivity)), hP] with j hj hPj
      have h5 := hj (v j) (hv j)
      rw [inner_evL B hχ.continuous, B.inner_toLp_left hd]
      have e1 : ∫ x, χ x * (st B (M j) (boxDiff B (M j) (v j)) : SOB1.Pt n → SOB1.Vec n) x i ∂B.μ
          = ∫ x, χ x * boxStep B (M j) (fun k => boxDiff B (M j) (v j) k i) x ∂B.μ := by
        refine integral_congr_ae ?_
        filter_upwards [st_cell B (M j) (hMp j) (boxDiff B (M j) (v j))] with x hx
        obtain ⟨k, hk, hx, h⟩ := hx
        rw [h, step_of_mem B (M j) (hMp j) _ hk hx]
      have e2 : ∫ x, ELV1.D3.pdi χ i x * (st B (M j) (v j) : SOB1.Pt n → ℝ) x ∂B.μ
          = ∫ x, ELV1.D3.pdi χ i x * boxStep B (M j) (v j) x ∂B.μ := by
        refine integral_congr_ae ?_
        filter_upwards [st_ae B (M j) (v j)] with x hx
        rw [hx]
      rw [e1, e2, zero_add]
      refine h5.trans ?_
      have h6 : ‖st B (M j) (v j)‖ ^ 2 ≤ (B.L 0 * C) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) hPj 2
      calc ε / KK * (B.μ.real univ + ‖st B (M j) (v j)‖ ^ 2) ≤ ε / KK * KK :=
            mul_le_mul_of_nonneg_left (by linarith) (by positivity)
        _ = ε := by field_simp
    have h7 : S = 0 := abs_eq_zero.1 (le_antisymm (le_of_forall_pos_le_add h4) (abs_nonneg _))
    have e3 : ∫ x, (w : SOB1.Pt n → ℝ) x * ELV1.D3.pdi χ i x ∂B.μ = ∫ x, ELV1.D3.pdi χ i x * (w : SOB1.Pt n → ℝ) x ∂B.μ :=
      integral_congr_ae (Eventually.of_forall fun x => mul_comm _ _)
    rw [e3]
    linarith
  have hb1' : B.U b = w := Lp.ext hb1
  have hb2' : B.Grad b = H := Lp.ext hb2
  exact ⟨b, fun y => by rw [hb1']; exact hw y, fun y => by rw [hb2']; exact hH y⟩

end GRD1.PB
