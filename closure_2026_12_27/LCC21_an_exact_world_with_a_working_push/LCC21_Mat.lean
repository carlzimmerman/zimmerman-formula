import LCC21_Sheet
/-! ONE KIND OF MATTER in a resting sheet world: what it adds to the first change of the action when metric and potentials are changed. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3 LCC13
open LCC10 (Shape Real3)
open LCC19.Whole (TT Chg Mat Mat_cd Runs see1)

/-- the slope along a line -/
lemma line_slope {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {F : E → ℝ} {B : E} (h : DifferentiableAt ℝ F B) (δ : E) : HasDerivAt (fun s : ℝ => F (B + s • δ)) (fderiv ℝ F B δ) 0 := by
  have l0 : HasDerivAt (fun s : ℝ => B + s • δ) δ 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const δ).const_add B
  exact HasFDerivAt.comp_hasDerivAt (0 : ℝ) (by rw [zero_smul, add_zero]; exact h.hasFDerivAt) l0

/-- H(V, V) for V = (1, u) -/
noncomputable def HV (H : TT) (u : Space) : ℝ := H 0 0 + 2 * ∑ i : Fin 3, H 0 i.succ * u i + ∑ i : Fin 3, ∑ l : Fin 3, H i.succ l.succ * u i * u l
/-- what a bit of matter reads of a change; q: its root sqrt(n^2 - lengths of dx/dt squared) -/
noncomputable def mv (n y κ q M m : ℝ) (u : Space) (φ : Chg) : ℝ := -(M / (2 * q)) * HV φ.1 u + m * n * (φ.2.1.1 + φ.2.1.2.2.1) - m * (y + κ) / (2 * n) * φ.1 0 0

lemma pair_HV {H : TT} (hH : ∀ i j, H i j = H j i) (u : Space) : pair (Matrix.of H) (Fin.cons 1 fun i : Fin 3 => u i) (Fin.cons 1 fun i : Fin 3 => u i) = HV H u := by
  unfold pair HV
  rw [Fin.sum_univ_succ]
  simp only [Fin.sum_univ_succ (n := 3), Fin.cons_zero, Fin.cons_succ, Matrix.of_apply, Finset.sum_add_distrib, mul_one]
  have : ∀ i : Fin 3, H i.succ 0 * u i = H 0 i.succ * u i := fun i => by rw [hH]
  simp only [this]; ring
lemma pair_line (g H : Tab) (s : ℝ) (V : Fin 4 → ℝ) : pair (g + s • H) V V = pair g V V + s * pair H V V := by
  unfold pair
  simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul, Finset.mul_sum, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by ring

section
variable {n X Z y κ : ℝ} (hn : 0 < n) (hX : 0 < X) (hZ : 0 < Z)
include hn hX hZ
omit hn hX hZ in
lemma pair_sg (u : Space) : pair (sg n X Z) (Fin.cons 1 fun i : Fin 3 => u i) (Fin.cons 1 fun i : Fin 3 => u i) = -(n ^ 2 - (X * u 0 ^ 2 + Z * u 1 ^ 2 + Z * u 2 ^ 2)) := by
  have := pair_HV (H := fun i j => sg n X Z i j) (fun i j => by rcases eq_or_ne i j with h | h <;> [rw [h]; simp [sg_apply, h, h.symm]]) u
  refine this.trans ?_
  unfold HV; simp only [sg_apply, Fin.sum_univ_three]; simp; ring
/-- the first change of what one kind adds -/
lemma mat_slope {M m : ℝ} {u : Space} (sl : X * u 0 ^ 2 + Z * u 1 ^ 2 + Z * u 2 ^ 2 < n ^ 2) {φ : Chg} (hφ : ∀ i j, φ.1 i j = φ.1 j i) (hd : DifferentiableAt ℝ (Mat 1) ((M, m, u), ((fun a b => sg n X Z a b), y, κ))) :
    fderiv ℝ (Mat 1) ((M, m, u), ((fun a b => sg n X Z a b), y, κ)) ((0 : ℝ × ℝ × Space), see1 φ) = mv n y κ √(n ^ 2 - (X * u 0 ^ 2 + Z * u 1 ^ 2 + Z * u 2 ^ 2)) M m u φ := by
  set z0 : (ℝ × ℝ × Space) × (TT × ℝ × ℝ) := ((M, m, u), ((fun a b => sg n X Z a b), y, κ)) with hz
  set δ : (ℝ × ℝ × Space) × (TT × ℝ × ℝ) := ((0 : ℝ × ℝ × Space), see1 φ) with hδ
  have a : HasDerivAt (fun s : ℝ => Mat 1 (z0 + s • δ)) (fderiv ℝ (Mat 1) z0 δ) 0 := line_slope hd δ
  have h0 := hn.ne'
  have p : 0 < n ^ 2 - (X * u 0 ^ 2 + Z * u 1 ^ 2 + Z * u 2 ^ 2) := sub_pos.2 sl
  have form : ∀ s : ℝ, Mat 1 (z0 + s • δ) = M * √((n ^ 2 - (X * u 0 ^ 2 + Z * u 1 ^ 2 + Z * u 2 ^ 2)) + s * -(HV φ.1 u)) + m * (1 * (y + s * φ.2.1.1) + (κ + s * φ.2.1.2.2.1)) * lapse (sg n X Z + s • Matrix.of φ.1) := fun s => by
    have e : z0 + s • δ = ((M, m, u), ((fun a b => (sg n X Z + s • Matrix.of φ.1) a b), y + s * φ.2.1.1, κ + s * φ.2.1.2.2.1)) := by
      refine Prod.ext ?_ rfl
      show (M, m, u) + s • (0 : ℝ × ℝ × Space) = (M, m, u); rw [smul_zero, add_zero]
    rw [e]
    show M * √(-pair (sg n X Z + s • Matrix.of φ.1) (Fin.cons 1 fun i : Fin 3 => u i) (Fin.cons 1 fun i : Fin 3 => u i)) + _ = _
    rw [pair_line, pair_sg, pair_HV hφ]
    congr 3; ring
  have L := slapse_line hn hX hZ (H := Matrix.of φ.1)
  have b := ((((ln (n ^ 2 - (X * u 0 ^ 2 + Z * u 1 ^ 2 + Z * u 2 ^ 2)) (-(HV φ.1 u))).sqrt (by rw [zero_mul, add_zero]; exact p.ne')).const_mul M).fun_add
    ((((ln y φ.2.1.1).const_mul 1).fun_add (ln κ φ.2.1.2.2.1)).const_mul m |>.fun_mul L)).congr_of_eventuallyEq (Eventually.of_forall form)
  rw [a.unique b]
  have q0 := (Real.sqrt_pos.2 p).ne'
  simp only [zero_mul, add_zero, zero_smul, sg_lapse hn hX hZ, one_mul, Matrix.of_apply]
  unfold mv; field_simp; ring
end
end LCC21
