import GRD1_Basic2

/-! GRD1, part P: the field on the z-faces controls the potential. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PP

theorem sum2_congr {N M : ℕ} {F G : ℕ → ℕ → ℝ} (h : ∀ i < N, ∀ j < M, F i j = G i j) :
    ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, F i j = ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, G i j :=
  Finset.sum_congr rfl fun i hi => Finset.sum_congr rfl fun j hj => h i (Finset.mem_range.1 hi) j (Finset.mem_range.1 hj)
theorem sum2_le {N M : ℕ} {F G : ℕ → ℕ → ℝ} (h : ∀ i < N, ∀ j < M, F i j ≤ G i j) :
    ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, F i j ≤ ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, G i j :=
  Finset.sum_le_sum fun i hi => Finset.sum_le_sum fun j hj => h i (Finset.mem_range.1 hi) j (Finset.mem_range.1 hj)
theorem sum2_nonneg {N M : ℕ} {F : ℕ → ℕ → ℝ} (h : ∀ i < N, ∀ j < M, 0 ≤ F i j) :
    0 ≤ ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, F i j :=
  Finset.sum_nonneg fun i hi => Finset.sum_nonneg fun j hj => h i (Finset.mem_range.1 hi) j (Finset.mem_range.1 hj)
theorem le_sum2 {N M : ℕ} {F : ℕ → ℕ → ℝ} (h : ∀ i < N, ∀ j < M, 0 ≤ F i j) {i j : ℕ} (hi : i < N) (hj : j < M) :
    F i j ≤ ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, F i j := by
  have h1 : F i j ≤ ∑ j ∈ Finset.range M, F i j :=
    Finset.single_le_sum (f := fun l => F i l) (fun l hl => h i hi l (Finset.mem_range.1 hl)) (Finset.mem_range.2 hj)
  have h2 : ∑ j ∈ Finset.range M, F i j ≤ ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, F i j :=
    Finset.single_le_sum (f := fun k => ∑ j ∈ Finset.range M, F k j)
      (fun k hk => Finset.sum_nonneg fun l hl => h k (Finset.mem_range.1 hk) l (Finset.mem_range.1 hl)) (Finset.mem_range.2 hi)
  exact h1.trans h2

/-- summing the slopes from centre j to the wall gives back the value -/
theorem tele {L : ℝ} (r : Row L) (u : ℕ → ℝ) {j : ℕ} (hj : j < r.N) :
    ∑ k ∈ Finset.Ico j r.N, r.gap k * r.slope u 0 k = - u j := by
  have h : ∀ k ∈ Finset.Ico j r.N, r.gap k * r.slope u 0 k
      = (if k + 1 < r.N then u (k + 1) else 0) - (if k < r.N then u k else 0) := by
    intro k hk
    have hk := (Finset.mem_Ico.1 hk).2
    have hne := (r.gap_pos hk).ne'
    unfold Row.slope
    rw [ite_eq_left (t := u k) hk]
    field_simp
  rw [Finset.sum_congr rfl h, Finset.sum_Ico_eq_sub _ hj.le, Finset.sum_range_sub (fun k => if k < r.N then u k else 0),
    Finset.sum_range_sub (fun k => if k < r.N then u k else 0)]
  simp only [lt_irrefl, if_false, hj, if_true]; ring
theorem row_sq {L : ℝ} (r : Row L) (u : ℕ → ℝ) {j : ℕ} (hj : j < r.N) :
    u j ^ 2 ≤ L * ∑ k ∈ Finset.range r.N, r.gap k * r.slope u 0 k ^ 2 := by
  have hg : ∀ k ∈ Finset.Ico j r.N, 0 ≤ r.gap k := fun k hk => (r.gap_pos (Finset.mem_Ico.1 hk).2).le
  have h1 : (∑ k ∈ Finset.Ico j r.N, r.gap k * r.slope u 0 k) ^ 2
      ≤ (∑ k ∈ Finset.Ico j r.N, r.gap k) * ∑ k ∈ Finset.Ico j r.N, r.gap k * r.slope u 0 k ^ 2 :=
    Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul _ hg (fun k hk => mul_nonneg (hg k hk) (sq_nonneg _)) (fun k _ => le_of_eq (by ring))
  rw [tele r u hj, r.sum_gap hj, neg_sq] at h1
  have h2 : ∑ k ∈ Finset.Ico j r.N, r.gap k * r.slope u 0 k ^ 2 ≤ ∑ k ∈ Finset.range r.N, r.gap k * r.slope u 0 k ^ 2 :=
    Finset.sum_le_sum_of_subset_of_nonneg (fun k hk => Finset.mem_range.2 (Finset.mem_Ico.1 hk).2)
      fun k hk _ => mul_nonneg (r.gap_pos (Finset.mem_range.1 hk)).le (sq_nonneg _)
  exact h1.trans (mul_le_mul (by linarith [r.c_pos hj]) h2
    (Finset.sum_nonneg fun k hk => mul_nonneg (hg k hk) (sq_nonneg _)) r.L_pos.le)

variable {X Z : ℝ} (g : Grid X Z)
/-- the inequality as a sum over cells: the z-faces alone suffice -/
theorem poinc_sum (u : ℕ → ℕ → ℝ) :
    ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.d j * u i j ^ 2
      ≤ Z ^ 2 * ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.gap j * ‖g.facez 0 u i j‖ ^ 2 := by
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun i hi => ?_
  have hr := (g.ring_pos (Finset.mem_range.1 hi)).le
  have hZ := g.z.L_pos
  set T := ∑ j ∈ Finset.range g.z.N, g.z.gap j * g.z.slope (u i) 0 j ^ 2 with hT
  have h1 : ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.d j * u i j ^ 2 ≤ ∑ j ∈ Finset.range g.z.N, g.z.d j * (g.ring i * (Z * T)) := by
    refine Finset.sum_le_sum fun j hj => ?_
    have h := mul_le_mul_of_nonneg_left (row_sq g.z (u i) (Finset.mem_range.1 hj)) (mul_nonneg hr (g.z.d_pos (Finset.mem_range.1 hj)).le)
    rw [← hT] at h; linarith
  rw [← Finset.sum_mul, g.z.sum_d] at h1
  have h2 : g.ring i * T ≤ ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.gap j * ‖g.facez 0 u i j‖ ^ 2 := by
    rw [hT, Finset.mul_sum]
    refine Finset.sum_le_sum fun j hj => ?_
    rw [mul_assoc]
    refine mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left ?_ (g.z.gap_pos (Finset.mem_range.1 hj)).le) hr
    rw [norm_sq_two]
    have : g.facez 0 u i j 1 = g.z.slope (u i) 0 j := rfl
    rw [this]; linarith [sq_nonneg (g.facez 0 u i j 0)]
  calc _ ≤ Z * (g.ring i * (Z * T)) := h1
    _ = Z ^ 2 * (g.ring i * T) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left h2 (sq_nonneg Z)
end GRD1.PP

namespace GRD1
theorem poincare : Poincare := by
  intro X Z _ _ g b v v'
  simp_rw [g.pot_sub, g.fieldz_sub_same]
  rw [g.int_pot_sq, g.int_fieldz_sq]
  refine (PP.poinc_sum g _).trans (mul_le_mul_of_nonneg_left (le_add_of_nonneg_right ?_) (sq_nonneg Z))
  exact Finset.sum_nonneg fun i hi =>
    mul_nonneg (mul_nonneg (g.ring_pos (Finset.mem_range.1 hi)).le (g.z.c_pos g.z.N_pos).le) (sq_nonneg _)
end GRD1
#print axioms GRD1.poincare
