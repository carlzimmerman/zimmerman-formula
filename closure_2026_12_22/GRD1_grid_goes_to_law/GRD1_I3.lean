import GRD1_I1b
import GRD1_I2

/-! GRD1, part I, step 3: the lattice potential, both lattice fields and the smooth function as sums over kernels. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PI
variable {X Z : ℝ} (g : Grid X Z) (v : ℕ → ℕ → ℝ)

/-- slopes across the R-faces, wall value 0 -/
def sR (i j : ℕ) : ℝ := g.R.slope (fun k => v k j) 0 i
/-- slopes across the z-faces, wall value 0 -/
def sz (i j : ℕ) : ℝ := g.z.slope (v i) 0 j

theorem ind_prod (S T : Set ℝ) (a : ℝ) (p : ℝ × ℝ) : (S ×ˢ T).indicator (fun _ => a) p = a * (ind S p.1 * ind T p.2) := by
  by_cases h1 : p.1 ∈ S
  · by_cases h2 : p.2 ∈ T
    · rw [indicator_of_mem (show p ∈ S ×ˢ T from ⟨h1, h2⟩), ind_mem h1, ind_mem h2]; ring
    · rw [indicator_of_notMem (fun h : p ∈ S ×ˢ T => h2 h.2), ind_notMem h2]; ring
  · rw [indicator_of_notMem (fun h : p ∈ S ×ˢ T => h1 h.1), ind_notMem h1]; ring
theorem step_ind (N M : ℕ) (S T : ℕ → Set ℝ) (n : ℕ → ℕ → ℝ) (p : ℝ × ℝ) :
    step N M S T n p = ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, n i j * (ind (S i) p.1 * ind (T j) p.2) := by
  unfold step; simp_rw [ind_prod]

theorem pot_dbl (p : ℝ × ℝ) : g.pot v p = dbl g.R g.z v (fun i => ind (g.R.cell i)) (fun j => ind (g.z.cell j)) p := step_ind _ _ _ _ _ p
theorem smooth_dbl (p : ℝ × ℝ) : g.smooth v p = dbl g.R g.z v g.R.hat g.z.hat p := rfl
theorem grad0_dbl (p : ℝ × ℝ) : grad (g.smooth v) p 0 = dbl g.R g.z (sR g v) g.R.bump g.z.hat p := g.grad_smooth_zero v p
theorem grad1_dbl (p : ℝ × ℝ) : grad (g.smooth v) p 1 = dbl g.R g.z (sz g v) g.R.hat g.z.bump p := g.grad_smooth_one v p
theorem fieldR_comp (k : Fin 2) (p : ℝ × ℝ) : g.fieldR 0 v p k
    = ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.faceR 0 v i j k * (ind (g.R.dual i) p.1 * ind (g.z.cell j) p.2) := by
  unfold Grid.fieldR
  rw [comp_step g.R.disj_dual g.z.disj_cell (fun w : Ve 2 => w k) rfl, step_ind]
theorem fieldz_comp (k : Fin 2) {p : ℝ × ℝ} (hp : g.z.c 0 < p.2) : g.fieldz 0 v p k
    = ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.facez 0 v i j k * (ind (g.R.cell i) p.1 * ind (g.z.dual j) p.2) := by
  unfold Grid.fieldz
  rw [step_of_notMem (N := g.R.N) (M := 1) fun i _ j _ h => absurd h.2.2 (not_lt.2 hp.le), add_zero,
    comp_step g.R.disj_cell g.z.disj_dual (fun w : Ve 2 => w k) rfl, step_ind]
theorem fieldR0_dbl (p : ℝ × ℝ) : g.fieldR 0 v p 0 = dbl g.R g.z (sR g v) (fun i => ind (g.R.dual i)) (fun j => ind (g.z.cell j)) p :=
  fieldR_comp g v 0 p
theorem fieldz1_dbl {p : ℝ × ℝ} (hp : g.z.c 0 < p.2) :
    g.fieldz 0 v p 1 = dbl g.R g.z (sz g v) (fun i => ind (g.R.cell i)) (fun j => ind (g.z.dual j)) p :=
  fieldz_comp g v 1 hp
theorem fieldR1_dbl (p : ℝ × ℝ) : g.fieldR 0 v p 1 = dbl g.R g.z (sz g v) (kface g.R) (kmid g.z) p := by
  rw [fieldR_comp]
  unfold dbl sz
  have e1 : ∀ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.z.slope (v i) 0 j * (kface g.R i p.1 * kmid g.z j p.2)
      = ∑ j ∈ Finset.range g.z.N, g.z.mid (v i) j * kface g.R i p.1 * ind (g.z.cell j) p.2 := fun i _ => by
    have h := congrArg (fun x => kface g.R i p.1 * x) (sum_mid g.z (v i) p.2)
    simp only [Finset.mul_sum] at h
    exact (Finset.sum_congr rfl fun j _ => by ring).trans (h.symm.trans (Finset.sum_congr rfl fun j _ => by ring))
  rw [Finset.sum_congr rfl e1, Finset.sum_comm, Finset.sum_comm (s := Finset.range g.R.N)]
  refine Finset.sum_congr rfl fun j _ => ?_
  have h := congrArg (fun x => x * ind (g.z.cell j) p.2) (sum_toFace g.R (fun k => g.z.mid (v k) j) p.1)
  simp only [Finset.sum_mul] at h
  refine Eq.trans (Finset.sum_congr rfl fun i _ => ?_) h
  show g.R.toFace (fun k => g.z.mid (v k) j) i * _ = _
  ring
theorem fieldz0_dbl {p : ℝ × ℝ} (hp : g.z.c 0 < p.2) : g.fieldz 0 v p 0 = dbl g.R g.z (sR g v) (kmid g.R) (kface g.z) p := by
  rw [fieldz_comp g v 0 hp]
  unfold dbl sR
  rw [Finset.sum_comm (s := Finset.range g.R.N) (f := fun i j => g.R.slope (fun k => v k j) 0 i * (kmid g.R i p.1 * kface g.z j p.2))]
  have e1 : ∀ j ∈ Finset.range g.z.N, ∑ i ∈ Finset.range g.R.N, g.R.slope (fun k => v k j) 0 i * (kmid g.R i p.1 * kface g.z j p.2)
      = ∑ i ∈ Finset.range g.R.N, g.R.mid (fun k => v k j) i * kface g.z j p.2 * ind (g.R.cell i) p.1 := fun j _ => by
    have h := congrArg (fun x => kface g.z j p.2 * x) (sum_mid g.R (fun k => v k j) p.1)
    simp only [Finset.mul_sum] at h
    exact (Finset.sum_congr rfl fun i _ => by ring).trans (h.symm.trans (Finset.sum_congr rfl fun i _ => by ring))
  rw [Finset.sum_congr rfl e1, Finset.sum_comm]
  rw [Finset.sum_comm]
  rw [Finset.sum_comm (s := Finset.range g.z.N)]
  refine Finset.sum_congr rfl fun i _ => ?_
  have h := congrArg (fun x => x * ind (g.R.cell i) p.1) (sum_toFace g.z (fun k => g.R.mid (fun l => v l k) i) p.2)
  simp only [Finset.sum_mul] at h
  refine Eq.trans (Finset.sum_congr rfl fun j _ => ?_) h
  show g.z.toFace (fun k => g.R.mid (fun l => v l k) i) j * _ = _
  ring

/-! ### sizes -/
theorem int_sR : ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.R.gap i * ((g.R.c i + g.R.next i) / 2) * g.z.d j * sR g v i j ^ 2
    ≤ ∫ p, ‖g.fieldR 0 v p‖ ^ 2 ∂mu X Z := by
  rw [g.int_fieldR_sq]
  refine Finset.sum_le_sum fun i hi => Finset.sum_le_sum fun j hj => mul_le_mul_of_nonneg_left ?_ ?_
  · rw [norm_sq_two]; exact le_add_of_nonneg_right (sq_nonneg _)
  · have hi := Finset.mem_range.1 hi
    have := g.R.gap_pos hi; have := g.R.c_pos hi; have := g.R.c_lt_next hi; have := g.z.d_pos (Finset.mem_range.1 hj)
    have : 0 < g.R.next i := by linarith
    positivity
theorem int_sz : ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.gap j * sz g v i j ^ 2
    ≤ ∫ p, ‖g.fieldz 0 v p‖ ^ 2 ∂mu X Z := by
  rw [g.int_fieldz_sq]
  refine (Finset.sum_le_sum fun i hi => Finset.sum_le_sum fun j hj => mul_le_mul_of_nonneg_left ?_ ?_).trans (le_add_of_nonneg_right ?_)
  · rw [norm_sq_two]; exact le_add_of_nonneg_left (sq_nonneg _)
  · exact mul_nonneg (g.ring_pos (Finset.mem_range.1 hi)).le (g.z.gap_pos (Finset.mem_range.1 hj)).le
  · exact Finset.sum_nonneg fun i hi =>
      mul_nonneg (mul_nonneg (g.ring_pos (Finset.mem_range.1 hi)).le (g.z.c_pos g.z.N_pos).le) (sq_nonneg _)
theorem gap_sum_le {L : ℝ} (r : Row L) : ∑ i ∈ Finset.range r.N, r.gap i ≤ L := by
  have h := r.sum_gap r.N_pos
  rw [← Finset.range_eq_Ico] at h
  rw [h]; linarith [r.c_pos r.N_pos]
end GRD1.PI
