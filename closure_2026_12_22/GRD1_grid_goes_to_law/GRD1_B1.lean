import GRD1_Statement
import SOB1.H1c

/-! GRD1, target 3, file 1: the cells of the cube lattice fill the box, step functions as elements of L^2, their integrals, the lattice energy as an integral. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PB

/-- nodes -/
abbrev Nd (n : ℕ) := Fin (n + 1) → ℕ

variable {n : ℕ} (B : SOB1.Box n) (m : ℕ)

theorem side_pos (hm : 0 < m) (i : Fin (n + 1)) : 0 < side B m i :=
  div_pos (B.L_pos i) (by exact_mod_cast hm)

theorem m_side (hm : 0 < m) (i : Fin (n + 1)) : (m : ℝ) * side B m i = B.L i := by
  have : (m : ℝ) ≠ 0 := by exact_mod_cast hm.ne'
  unfold side; field_simp

theorem mem_cells {k : Nd n} : k ∈ boxCells n m ↔ ∀ i, k i < m := by simp [boxCells]

theorem cell_meas (k : Nd n) : MeasurableSet (boxCell B m k) := MeasurableSet.univ_pi fun _ => measurableSet_Ioo

theorem cell_sub (hm : 0 < m) {k : Nd n} (hk : k ∈ boxCells n m) : boxCell B m k ⊆ B.Q := by
  intro x hx i _
  have h := hx i trivial
  have hs := side_pos B m hm i
  have hk' : (k i : ℝ) + 1 ≤ m := by exact_mod_cast (mem_cells m).1 hk i
  refine ⟨lt_of_le_of_lt (by positivity) h.1, h.2.trans_le ?_⟩
  rw [← m_side B m hm i]
  exact mul_le_mul_of_nonneg_right hk' hs.le

theorem cell_inj (hm : 0 < m) {k l : Nd n} {x : SOB1.Pt n} (hk : x ∈ boxCell B m k) (hl : x ∈ boxCell B m l) : k = l := by
  funext i
  have h1 := hk i trivial
  have h2 := hl i trivial
  have hs := side_pos B m hm i
  have a : (k i : ℝ) < l i + 1 := lt_of_mul_lt_mul_right (h1.1.trans h2.2) hs.le
  have b : (l i : ℝ) < k i + 1 := lt_of_mul_lt_mul_right (h2.1.trans h1.2) hs.le
  have a' : k i < l i + 1 := by exact_mod_cast a
  have b' : l i < k i + 1 := by exact_mod_cast b
  omega

theorem step_of_mem {F : Type} [AddCommMonoid F] (hm : 0 < m) (q : Nd n → F) {k : Nd n} (hk : k ∈ boxCells n m)
    {x : SOB1.Pt n} (hx : x ∈ boxCell B m k) : boxStep B m q x = q k := by
  unfold boxStep
  rw [Finset.sum_eq_single k]
  · exact indicator_of_mem hx _
  · intro l _ hl
    exact indicator_of_notMem (fun h => hl (cell_inj B m hm h hx)) _
  · intro h; exact absurd hk h

theorem ae_line (hm : 0 < m) (i : Fin (n + 1)) : ∀ᵐ t ∂((volume : Measure ℝ).restrict (Ioo 0 (B.L i))),
    ∃ j : ℕ, j < m ∧ t ∈ Ioo ((j : ℝ) * side B m i) (((j : ℝ) + 1) * side B m i) := by
  have hs := side_pos B m hm i
  have hc : (range fun j : ℕ => (j : ℝ) * side B m i).Countable := countable_range _
  rw [ae_restrict_iff' measurableSet_Ioo]
  filter_upwards [hc.ae_notMem volume] with t ht hQ
  have h0 : 0 ≤ t / side B m i := div_nonneg hQ.1.le hs.le
  have h1 := Nat.floor_le h0
  have h2 := Nat.lt_floor_add_one (t / side B m i)
  rw [le_div_iff₀ hs] at h1
  rw [div_lt_iff₀ hs] at h2
  refine ⟨_, ?_, lt_of_le_of_ne h1 (fun h => ht ⟨_, h⟩), h2⟩
  have h3 : t / side B m i < m := by rw [div_lt_iff₀ hs, m_side B m hm]; exact hQ.2
  exact (Nat.floor_lt h0).2 h3

/-- almost every point of the box lies in a cell -/
theorem ae_cells (hm : 0 < m) : ∀ᵐ x ∂B.μ, ∃ k ∈ boxCells n m, x ∈ boxCell B m k := by
  rw [B.μ_eq_pi]
  have h : ∀ i, ∀ᵐ x ∂(Measure.pi fun i => (volume : Measure ℝ).restrict (Ioo 0 (B.L i))),
      ∃ j : ℕ, j < m ∧ x i ∈ Ioo ((j : ℝ) * side B m i) (((j : ℝ) + 1) * side B m i) :=
    fun i => by
      have h1 := Measure.tendsto_eval_ae_ae (μ := fun i => (volume : Measure ℝ).restrict (Ioo 0 (B.L i))) (i := i)
      exact h1 (ae_line B m hm i)
  filter_upwards [ae_all_iff.2 h] with x hx
  choose k hk hx using hx
  exact ⟨k, (mem_cells m).2 hk, fun i _ => hx i⟩

theorem cell_vol (hm : 0 < m) {k : Nd n} (hk : k ∈ boxCells n m) : B.μ.real (boxCell B m k) = ∏ i, side B m i := by
  unfold SOB1.Box.μ
  rw [measureReal_restrict_apply (cell_meas B m k), inter_eq_self_of_subset_left (cell_sub B m hm hk)]
  unfold boxCell Measure.real
  rw [Real.volume_pi_Ioo_toReal]
  · refine Finset.prod_congr rfl fun i _ => ?_
    ring
  · intro i
    have := side_pos B m hm i
    exact mul_le_mul_of_nonneg_right (by linarith) this.le

theorem vol_pos (hm : 0 < m) : 0 < ∏ i, side B m i := Finset.prod_pos fun i _ => side_pos B m hm i

section
variable {F : Type} [NormedAddCommGroup F]

theorem step_memLp (q : Nd n → F) : MemLp (boxStep B m q) 2 B.μ := by
  unfold boxStep
  exact memLp_finsetSum _ fun k _ => memLp_indicator_const 2 (cell_meas B m k) _ (Or.inr (measure_ne_top _ _))

/-- the step function as an element of L^2 -/
def st (q : Nd n → F) : Lp F 2 B.μ := (step_memLp B m q).toLp _

theorem st_ae (q : Nd n → F) : (st B m q : SOB1.Pt n → F) =ᵐ[B.μ] boxStep B m q := MemLp.coeFn_toLp _

theorem st_cell (hm : 0 < m) (q : Nd n → F) :
    ∀ᵐ x ∂B.μ, ∃ k ∈ boxCells n m, x ∈ boxCell B m k ∧ (st B m q : SOB1.Pt n → F) x = q k := by
  filter_upwards [ae_cells B m hm, st_ae B m q] with x hx h
  obtain ⟨k, hk, hx⟩ := hx
  exact ⟨k, hk, hx, by rw [h, step_of_mem B m hm q hk hx]⟩

theorem st_add (q r : Nd n → F) : st B m (q + r) = st B m q + st B m r := by
  refine Lp.ext ?_
  filter_upwards [st_ae B m (q + r), st_ae B m q, st_ae B m r, Lp.coeFn_add (st B m q) (st B m r)] with x h1 h2 h3 h4
  rw [h4, Pi.add_apply, h1, h2, h3]
  unfold boxStep
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun k _ => ?_
  by_cases hx : x ∈ boxCell B m k <;> simp [hx]

theorem st_sub (q r : Nd n → F) : st B m (q - r) = st B m q - st B m r := by
  rw [eq_sub_iff_add_eq, ← st_add, sub_add_cancel]

theorem st_congr {q r : Nd n → F} (h : ∀ k ∈ boxCells n m, q k = r k) : st B m q = st B m r := by
  have : boxStep B m q = boxStep B m r := by
    funext x; unfold boxStep
    exact Finset.sum_congr rfl fun k hk => by rw [h k hk]
  unfold st; congr 1

end

/-- a function times a real step function -/
theorem int_mul_step {f : SOB1.Pt n → ℝ} (hf : Integrable f B.μ) (v : Nd n → ℝ) :
    ∫ x, f x * boxStep B m v x ∂B.μ = ∑ k ∈ boxCells n m, (∫ x in boxCell B m k, f x ∂B.μ) * v k := by
  have e : ∀ x, f x * boxStep B m v x = ∑ k ∈ boxCells n m, (boxCell B m k).indicator (fun x => f x * v k) x := by
    intro x; unfold boxStep
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    by_cases hx : x ∈ boxCell B m k <;> simp [hx]
  simp_rw [e]
  rw [integral_finsetSum _ fun k _ => (hf.mul_const (v k)).indicator (cell_meas B m k)]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [integral_indicator (cell_meas B m k), integral_mul_const]

theorem int_step (hm : 0 < m) (v : Nd n → ℝ) : ∫ x, boxStep B m v x ∂B.μ = ∑ k ∈ boxCells n m, (∏ i, side B m i) * v k := by
  have h := int_mul_step B m (f := fun _ => 1) (integrable_const _) v
  simp only [one_mul] at h
  rw [h]
  refine Finset.sum_congr rfl fun k hk => ?_
  rw [setIntegral_const, cell_vol B m hm hk, smul_eq_mul, mul_one]

theorem int_st {F : Type} [NormedAddCommGroup F] (hm : 0 < m) (φ : F → ℝ) (q : Nd n → F) :
    ∫ x, φ ((st B m q : SOB1.Pt n → F) x) ∂B.μ = ∑ k ∈ boxCells n m, (∏ i, side B m i) * φ (q k) := by
  rw [← int_step B m hm (fun k => φ (q k))]
  refine integral_congr_ae ?_
  filter_upwards [st_cell B m hm q] with x hx
  obtain ⟨k, hk, hx, h⟩ := hx
  rw [h, step_of_mem B m hm _ hk hx]

theorem st_norm_sq {F : Type} [NormedAddCommGroup F] [InnerProductSpace ℝ F] (hm : 0 < m) (q : Nd n → F) :
    ‖st B m q‖ ^ 2 = ∑ k ∈ boxCells n m, (∏ i, side B m i) * ‖q k‖ ^ 2 := by
  rw [← int_st B m hm (fun w => ‖w‖ ^ 2) q, ← real_inner_self_eq_norm_sq, L2.inner_def]
  simp only [real_inner_self_eq_norm_sq]

theorem inner_st (ρ : B.L2Q) (v : Nd n → ℝ) :
    inner ℝ ρ (st B m v) = ∑ k ∈ boxCells n m, (∫ x in boxCell B m k, ρ x ∂B.μ) * v k := by
  rw [← int_mul_step B m ((Lp.memLp ρ).integrable one_le_two) v, L2.inner_def]
  refine integral_congr_ae ?_
  filter_upwards [st_ae B m v] with x hx
  rw [hx, SOB1.Box.inner_real]

/-- the lattice energy is the law's energy of the step functions, exactly -/
theorem energy_eq (hm : 0 < m) (K : SOB1.Coef) (γ : Nd n → SOB1.Vec n) (ρ : B.L2Q) (v : Nd n → ℝ) :
    boxEnergy B m K γ ρ v
      = ∫ x, K.Pf ((st B m (boxDiff B m v + γ) : SOB1.Pt n → SOB1.Vec n) x) ∂B.μ + inner ℝ ρ (st B m v) := by
  rw [int_st B m hm K.Pf, inner_st]
  rfl

end GRD1.PB
