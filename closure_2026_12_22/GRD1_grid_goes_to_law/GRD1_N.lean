import GRD1_Hat
import Mathlib.Algebra.Order.BigOperators.Ring.Finset

/-! GRD1, part N: the smooth function through a lattice state is a test function, and its size and gradient are bounded by the lattice's. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PN

/-! ### convexity -/
/-- Cauchy-Schwarz with weights a i * b j of either sign -/
theorem sq_sum_le (N M : ℕ) (x : ℕ → ℕ → ℝ) (a b : ℕ → ℝ) {ca cb : ℝ} (hca : 0 ≤ ca)
    (ha : ∑ i ∈ Finset.range N, |a i| ≤ ca) (hb : ∑ j ∈ Finset.range M, |b j| ≤ cb) :
    (∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, x i j * (a i * b j)) ^ 2
      ≤ ca * cb * ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, x i j ^ 2 * (|a i| * |b j|) := by
  have h1 : (∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, x i j * (a i * b j)) ^ 2
      ≤ (∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, |a i| * |b j|)
        * ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, x i j ^ 2 * (|a i| * |b j|) := by
    simp only [← Finset.sum_product']
    refine Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul _ (fun p _ => by positivity) (fun p _ => by positivity) fun p _ => ?_
    have e1 := sq_abs (a p.1)
    have e2 := sq_abs (b p.2)
    calc (x p.1 p.2 * (a p.1 * b p.2)) ^ 2 = x p.1 p.2 ^ 2 * (a p.1 ^ 2 * b p.2 ^ 2) := by ring
      _ ≤ _ := le_of_eq (by rw [← e1, ← e2]; ring)
  refine h1.trans (mul_le_mul_of_nonneg_right ?_ (Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => by positivity))
  rw [← Finset.sum_mul_sum]
  exact mul_le_mul ha hb (Finset.sum_nonneg fun _ _ => abs_nonneg _) hca

/-! ### one row -/
theorem integral_abs_le {ν : Measure ℝ} [IsFiniteMeasure ν] {f : ℝ → ℝ} {S : Set ℝ} (hS : MeasurableSet S) {C : ℝ}
    (hC : ∀ s, |f s| ≤ C) (h0 : ∀ᵐ s ∂ν, s ∉ S → f s = 0) : ∫ s, |f s| ∂ν ≤ C * ν.real S := by
  have h : ∫ s, |f s| ∂ν ≤ ∫ s, S.indicator (fun _ => C) s ∂ν := by
    refine integral_mono_of_nonneg (Eventually.of_forall fun s => abs_nonneg _) ((integrable_const C).indicator hS) ?_
    filter_upwards [h0] with s hs
    by_cases hm : s ∈ S
    · rw [indicator_of_mem hm]; exact hC s
    · rw [indicator_of_notMem hm, hs hm, abs_zero]
  rwa [integral_indicator_const _ hS, smul_eq_mul, mul_comm] at h

variable {L : ℝ} (r : Row L)
/-- where hat i begins -/
def lo (i : ℕ) : ℝ := if i = 0 then 0 else r.c (i - 1)
theorem lo_nonneg {i : ℕ} (hi : i < r.N) : 0 ≤ lo r i := by
  unfold lo; split_ifs
  · exact le_rfl
  · exact (r.c_pos (by omega)).le
theorem lo_le {i : ℕ} (hi : i < r.N) : lo r i ≤ r.next i := by
  have h := r.c_lt_next hi
  unfold lo; split_ifs with h0
  · linarith [r.c_pos hi]
  · linarith [r.c_lt_c (show i - 1 < i by omega) hi]
theorem hat_off {i : ℕ} (hi : i < r.N) {s : ℝ} (h0 : 0 < s) (h : s ∉ Ioo (lo r i) (r.next i)) : r.hat i s = 0 := by
  by_cases h1 : r.next i ≤ s
  · exact r.hat_high hi h1
  · have h2 : s ≤ lo r i := by by_contra h3; exact h ⟨not_le.1 h3, not_le.1 h1⟩
    unfold lo at h2; split_ifs at h2 with h3
    · linarith
    · exact r.hat_low hi h3 h2
theorem gap_le {r : Row L} (hr : r.Fine (1 / 2)) {i : ℕ} (hi : i < r.N) : r.gap i ≤ 5 / 4 * r.d i := by
  rcases Nat.lt_or_ge (i + 1) r.N with h | h
  · rw [r.gap_eq h]; linarith [hr.up le_rfl h]
  · rw [r.gap_last (by omega)]; linarith [r.d_pos hi]
theorem width {r : Row L} (hr : r.Fine (1 / 2)) {i : ℕ} (hi : i < r.N) : r.next i - lo r i ≤ 4 * r.d i := by
  have h1 := gap_le hr hi
  have h2 := r.next_eq i
  have h3 := r.d_pos hi
  unfold lo; split_ifs with h0
  · subst h0; have := r.c_zero; linarith
  · obtain ⟨k, rfl⟩ := Nat.exists_eq_succ_of_ne_zero h0
    simp only [Nat.succ_eq_add_one, Nat.add_sub_cancel] at *
    have h4 := r.next_eq k
    rw [r.next_of hi, r.gap_eq hi] at h4
    linarith [hr.down le_rfl hi]
theorem next_le {r : Row L} (hr : r.Fine (1 / 2)) {i : ℕ} (hi : i < r.N) : r.next i ≤ 4 * r.c i := by
  linarith [gap_le hr hi, r.next_eq i, r.half_d_le_c hi, r.c_pos hi]

theorem abs_hat_le {i : ℕ} (hi : i < r.N) (s : ℝ) : |r.hat i s| ≤ 1 := by rw [abs_of_nonneg (r.hat_nonneg hi s)]; exact r.hat_le_one i s
theorem sum_abs_hat (s : ℝ) : ∑ i ∈ Finset.range r.N, |r.hat i s| ≤ 1 := by
  rw [Finset.sum_congr rfl fun i hi => abs_of_nonneg (r.hat_nonneg (Finset.mem_range.1 hi) s)]; exact r.hat_sum_le s
theorem sum_abs_bump (s : ℝ) : ∑ i ∈ Finset.range r.N, |r.bump i s| ≤ Cs := by
  by_cases h : ∃ i < r.N, s ∈ r.dual i
  · obtain ⟨i, hi, hs⟩ := h
    rw [Finset.sum_eq_single_of_mem i (Finset.mem_range.2 hi)]
    · exact r.bump_le i s
    · intro k hk hki
      have hk := Finset.mem_range.1 hk
      rw [r.bump_off hk fun h' => Set.disjoint_left.1 (r.dual_disj hk hi hki) h' hs, abs_zero]
  · push Not at h
    rw [Finset.sum_eq_zero fun i hi => by rw [r.bump_off (Finset.mem_range.1 hi) (h i (Finset.mem_range.1 hi)), abs_zero]]
    exact Cs_nonneg

theorem int_hat_z {r : Row L} (hr : r.Fine (1 / 2)) {i : ℕ} (hi : i < r.N) :
    ∫ s, |r.hat i s| ∂(volume.restrict (Ioo 0 L)) ≤ 4 * r.d i := by
  have h := integral_abs_le (ν := volume.restrict (Ioo 0 L)) (S := Ioo (lo r i) (r.next i)) measurableSet_Ioo (abs_hat_le r hi)
    (by filter_upwards [ae_restrict_mem measurableSet_Ioo] with s hs using hat_off r hi hs.1)
  rw [vol_real (lo_nonneg r hi) (lo_le r hi) (r.next_le_L hi)] at h
  linarith [width hr hi]
theorem int_hat_R {r : Row L} (hr : r.Fine (1 / 2)) {i : ℕ} (hi : i < r.N) : ∫ s, |r.hat i s| ∂(muR L) ≤ 16 * (r.d i * r.c i) := by
  have h := integral_abs_le (ν := muR L) (S := Ioo (lo r i) (r.next i)) measurableSet_Ioo (abs_hat_le r hi)
    (by
      have h1 : ∀ᵐ s ∂(muR L), s ∈ Ioo 0 L := (withDensity_absolutelyContinuous _ _).ae_le (ae_restrict_mem measurableSet_Ioo)
      filter_upwards [h1] with s hs using hat_off r hi hs.1)
  rw [muR_real (lo_nonneg r hi) (lo_le r hi) (r.next_le_L hi)] at h
  have h1 := lo_le r hi
  have h2 := next_le hr hi
  have h3 : (r.next i - lo r i) * (r.next i + lo r i) ≤ 4 * r.d i * (8 * r.c i) :=
    mul_le_mul (width hr hi) (by linarith) (by linarith [lo_nonneg r hi]) (by linarith [r.d_pos hi])
  nlinarith
theorem int_bump_z {i : ℕ} (hi : i < r.N) : ∫ s, |r.bump i s| ∂(volume.restrict (Ioo 0 L)) ≤ Cs * r.gap i := by
  have h := integral_abs_le (ν := volume.restrict (Ioo 0 L)) (r.meas_dual i) (r.bump_le i) (Eventually.of_forall fun s hs => r.bump_off hi hs)
  unfold Row.dual at h
  rwa [vol_real (r.c_pos hi).le (r.c_lt_next hi).le (r.next_le_L hi)] at h
theorem int_bump_R {i : ℕ} (hi : i < r.N) : ∫ s, |r.bump i s| ∂(muR L) ≤ Cs * (r.gap i * ((r.c i + r.next i) / 2)) := by
  have h := integral_abs_le (ν := muR L) (r.meas_dual i) (r.bump_le i) (Eventually.of_forall fun s hs => r.bump_off hi hs)
  unfold Row.dual at h
  rw [muR_real (r.c_pos hi).le (r.c_lt_next hi).le (r.next_le_L hi)] at h
  refine h.trans_eq ?_
  unfold Row.gap; ring

/-! ### double sums -/
/-- the mean square of a double sum of products, from the row integrals -/
theorem int_sq_le {X Z : ℝ} (N M : ℕ) (x : ℕ → ℕ → ℝ) (A B : ℕ → ℝ → ℝ) (hA : ∀ i, Continuous (A i)) (hB : ∀ j, Continuous (B j))
    {ca cb : ℝ} (hca : 0 ≤ ca) (hcb : 0 ≤ cb) (ha : ∀ s, ∑ i ∈ Finset.range N, |A i s| ≤ ca) (hb : ∀ s, ∑ j ∈ Finset.range M, |B j s| ≤ cb)
    (α β : ℕ → ℝ) (hα : ∀ i < N, ∫ s, |A i s| ∂(muR X) ≤ α i) (hβ : ∀ j < M, ∫ s, |B j s| ∂(volume.restrict (Ioo 0 Z)) ≤ β j) :
    ∫ p, (∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, x i j * (A i p.1 * B j p.2)) ^ 2 ∂mu X Z
      ≤ ca * cb * ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, x i j ^ 2 * (α i * β j) := by
  have hI : ∀ i j, Integrable (fun p : ℝ × ℝ => x i j ^ 2 * (|A i p.1| * |B j p.2|)) (mu X Z) := fun i j =>
    integrable_mu (continuous_const.mul ((((hA i).comp continuous_fst).abs).mul (((hB j).comp continuous_snd).abs)))
  have hS : Integrable (fun p : ℝ × ℝ => ca * cb * ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, x i j ^ 2 * (|A i p.1| * |B j p.2|)) (mu X Z) :=
    (integrable_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => hI i j).const_mul _
  refine (integral_mono_of_nonneg (Eventually.of_forall fun p => sq_nonneg _) hS
    (Eventually.of_forall fun p => sq_sum_le N M x (fun i => A i p.1) (fun j => B j p.2) hca (ha p.1) (hb p.2))).trans ?_
  rw [integral_const_mul]
  refine mul_le_mul_of_nonneg_left ?_ (mul_nonneg hca hcb)
  rw [integral_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => hI i j]
  refine Finset.sum_le_sum fun i hi => ?_
  rw [integral_finsetSum _ fun j _ => hI i j]
  refine Finset.sum_le_sum fun j hj => ?_
  rw [integral_const_mul]
  refine mul_le_mul_of_nonneg_left ?_ (sq_nonneg _)
  unfold mu
  rw [integral_prod_mul (fun s => |A i s|) (fun s => |B j s|)]
  have h1 := hα i (Finset.mem_range.1 hi)
  exact mul_le_mul h1 (hβ j (Finset.mem_range.1 hj)) (integral_nonneg fun _ => abs_nonneg _) ((integral_nonneg fun _ => abs_nonneg _).trans h1)

/-! ### the three bounds -/
variable {X Z : ℝ} {g : Grid X Z}
theorem smooth_sq (hg : g.Fine (1 / 2)) (v : ℕ → ℕ → ℝ) : ∫ p, g.smooth v p ^ 2 ∂mu X Z ≤ 64 * ∫ p, g.pot v p ^ 2 ∂mu X Z := by
  have h := int_sq_le (X := X) (Z := Z) g.R.N g.z.N v g.R.hat g.z.hat g.R.hat_continuous g.z.hat_continuous zero_le_one zero_le_one
    (sum_abs_hat g.R) (sum_abs_hat g.z) (fun i => 16 * (g.R.d i * g.R.c i)) (fun j => 4 * g.z.d j)
    (fun i hi => int_hat_R hg.1 hi) (fun j hj => int_hat_z hg.2 hj)
  refine h.trans_eq ?_
  rw [g.int_pot_sq, Finset.mul_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Finset.mul_sum, Finset.mul_sum]
  exact Finset.sum_congr rfl fun j _ => by rw [g.ring_eq]; ring
theorem grad_zero_sq (hg : g.Fine (1 / 2)) (v : ℕ → ℕ → ℝ) :
    ∫ p, grad (g.smooth v) p 0 ^ 2 ∂mu X Z ≤ 4 * Cs ^ 2 * ∫ p, ‖g.fieldR 0 v p‖ ^ 2 ∂mu X Z := by
  have h := int_sq_le (X := X) (Z := Z) g.R.N g.z.N (fun i j => g.R.slope (fun k => v k j) 0 i) g.R.bump g.z.hat g.R.bump_continuous
    g.z.hat_continuous Cs_nonneg zero_le_one (sum_abs_bump g.R) (sum_abs_hat g.z)
    (fun i => Cs * (g.R.gap i * ((g.R.c i + g.R.next i) / 2))) (fun j => 4 * g.z.d j)
    (fun i hi => int_bump_R g.R hi) (fun j hj => int_hat_z hg.2 hj)
  simp_rw [g.grad_smooth_zero]
  refine h.trans ?_
  rw [g.int_fieldR_sq, Finset.mul_sum, Finset.mul_sum]
  refine Finset.sum_le_sum fun i hi => ?_
  rw [Finset.mul_sum, Finset.mul_sum]
  refine Finset.sum_le_sum fun j hj => ?_
  have hi := Finset.mem_range.1 hi
  have hj := Finset.mem_range.1 hj
  have h1 : g.R.slope (fun k => v k j) 0 i ^ 2 ≤ ‖g.faceR 0 v i j‖ ^ 2 := by
    unfold Grid.faceR; rw [norm_vec_sq]; exact le_add_of_nonneg_right (sq_nonneg _)
  have h2 : 0 ≤ 4 * Cs ^ 2 * (g.R.gap i * ((g.R.c i + g.R.next i) / 2) * g.z.d j) := by
    have := g.R.gap_pos hi; have := g.R.c_pos hi; have := g.R.c_lt_next hi; have := g.z.d_pos hj
    have : 0 < g.R.next i := by linarith
    positivity
  have h3 := mul_le_mul_of_nonneg_left h1 h2
  linarith
theorem grad_one_sq (hg : g.Fine (1 / 2)) (v : ℕ → ℕ → ℝ) :
    ∫ p, grad (g.smooth v) p 1 ^ 2 ∂mu X Z ≤ 16 * Cs ^ 2 * ∫ p, ‖g.fieldz 0 v p‖ ^ 2 ∂mu X Z := by
  have h := int_sq_le (X := X) (Z := Z) g.R.N g.z.N (fun i j => g.z.slope (v i) 0 j) g.R.hat g.z.bump g.R.hat_continuous
    g.z.bump_continuous zero_le_one Cs_nonneg (sum_abs_hat g.R) (sum_abs_bump g.z)
    (fun i => 16 * (g.R.d i * g.R.c i)) (fun j => Cs * g.z.gap j)
    (fun i hi => int_hat_R hg.1 hi) (fun j hj => int_bump_z g.z hj)
  simp_rw [g.grad_smooth_one]
  refine h.trans ?_
  have hp : 0 ≤ ∑ i ∈ Finset.range g.R.N, g.ring i * g.z.c 0 * ‖g.plane v i‖ ^ 2 := Finset.sum_nonneg fun i hi =>
    mul_nonneg (mul_pos (g.ring_pos (Finset.mem_range.1 hi)) (g.z.c_pos g.z.N_pos)).le (sq_nonneg _)
  rw [g.int_fieldz_sq]
  refine le_trans ?_ (mul_le_mul_of_nonneg_left (le_add_of_nonneg_right hp) (by positivity))
  rw [Finset.mul_sum, Finset.mul_sum]
  refine Finset.sum_le_sum fun i hi => ?_
  rw [Finset.mul_sum, Finset.mul_sum]
  refine Finset.sum_le_sum fun j hj => ?_
  have hi := Finset.mem_range.1 hi
  have hj := Finset.mem_range.1 hj
  have h1 : g.z.slope (v i) 0 j ^ 2 ≤ ‖g.facez 0 v i j‖ ^ 2 := by
    unfold Grid.facez; rw [norm_vec_sq]; exact le_add_of_nonneg_left (sq_nonneg _)
  have h2 : 0 ≤ 16 * Cs ^ 2 * (g.ring i * g.z.gap j) := by
    have := g.ring_pos hi; have := g.z.gap_pos hj
    positivity
  have h3 := mul_le_mul_of_nonneg_left h1 h2
  rw [g.ring_eq] at h3 ⊢
  linarith
theorem grad_sq (hg : g.Fine (1 / 2)) (v : ℕ → ℕ → ℝ) : ∫ p, ‖grad (g.smooth v) p‖ ^ 2 ∂mu X Z
    ≤ 16 * Cs ^ 2 * ((∫ p, ‖g.fieldR 0 v p‖ ^ 2 ∂mu X Z) + ∫ p, ‖g.fieldz 0 v p‖ ^ 2 ∂mu X Z) := by
  have hc := grad_continuous (g.smooth_contDiff v)
  have hk : ∀ k : Fin 2, Integrable (fun p => grad (g.smooth v) p k ^ 2) (mu X Z) := fun k =>
    integrable_mu (((EuclideanSpace.proj (𝕜 := ℝ) k).continuous.comp hc).pow 2)
  simp_rw [norm_sq_two]
  rw [integral_add (hk 0) (hk 1)]
  simp_rw [← norm_sq_two]
  have h1 := grad_zero_sq hg v
  have h2 := grad_one_sq hg v
  have h3 : 0 ≤ Cs ^ 2 * ∫ p, ‖g.fieldR 0 v p‖ ^ 2 ∂mu X Z := mul_nonneg (sq_nonneg _) (integral_nonneg fun _ => sq_nonneg _)
  linarith
end GRD1.PN

/-- PART N -/
theorem GRD1.smoothState : GRD1.SmoothState := by
  refine ⟨64 + 16 * GRD1.Cs ^ 2, fun X Z _ _ g hg v => ⟨g.smooth_test v, ?_, ?_⟩⟩
  · refine (GRD1.PN.smooth_sq hg v).trans (mul_le_mul_of_nonneg_right ?_ (integral_nonneg fun _ => sq_nonneg _))
    linarith [sq_nonneg GRD1.Cs]
  · refine (GRD1.PN.grad_sq hg v).trans (mul_le_mul_of_nonneg_right (by linarith) (add_nonneg ?_ ?_)) <;>
      exact integral_nonneg fun _ => sq_nonneg _

#print axioms GRD1.smoothState
