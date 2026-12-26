import OWH16_Statement
/-! OWH16, proofs, part 7: gravity's two parts are pairs of place and momentum (W6). Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open Matrix
namespace OWH16

/-- the slope of a determinant -/
lemma det_der {g : ℝ → Matrix (Fin 3) (Fin 3) ℝ} {g' : Matrix (Fin 3) (Fin 3) ℝ} {t : ℝ} (h : ∀ i j, HasDerivAt (fun s => g s i j) (g' i j) t) :
    HasDerivAt (fun s => (g s).det) (∑ i, ∑ j, (g t).adjugate i j * g' j i) t := by
  have e : (fun s => (g s).det) = fun s => g s 0 0 * g s 1 1 * g s 2 2 - g s 0 0 * g s 1 2 * g s 2 1 - g s 0 1 * g s 1 0 * g s 2 2 + g s 0 1 * g s 1 2 * g s 2 0 + g s 0 2 * g s 1 0 * g s 2 1 - g s 0 2 * g s 1 1 * g s 2 0 := by
    funext s; exact det_fin_three _
  rw [e]
  have d := ((((((h 0 0).mul (h 1 1)).mul (h 2 2)).sub (((h 0 0).mul (h 1 2)).mul (h 2 1))).sub (((h 0 1).mul (h 1 0)).mul (h 2 2))).add (((h 0 1).mul (h 1 2)).mul (h 2 0))).add (((h 0 2).mul (h 1 0)).mul (h 2 1)) |>.sub (((h 0 2).mul (h 1 1)).mul (h 2 0))
  refine d.congr_deriv ?_
  rw [adjugate_fin_three]
  simp [Fin.sum_univ_three]
  ring

theorem w6 : W6 := by
  intro g g' B f f' t k hs hg hf f0 d0 hB
  have fp : HasDerivAt (fun s => f s ^ 4) (4 * f t ^ 3 * f') t := by have h := hf.pow 4; exact h.congr_deriv (by norm_num)
  let h' : Matrix (Fin 3) (Fin 3) ℝ := fun i j => 4 * f t ^ 3 * f' * g t i j + f t ^ 4 * g' i j
  have h1 : ∀ i j, HasDerivAt (fun s => f s ^ 4 * g s i j) (h' i j) t := fun i j => fp.mul (hg i j)
  -- the volume
  have dt : ∀ s, (f s ^ 4 • g s).det = f s ^ 12 * (g s).det := fun s => by rw [det_smul, Fintype.card_fin]; ring
  have f12 : HasDerivAt (fun s => f s ^ 12) (12 * f t ^ 11 * f') t := by have h := hf.pow 12; exact h.congr_deriv (by norm_num)
  set T := ∑ i, ∑ j, (g t).adjugate i j * g' j i with hT
  have dd : HasDerivAt (fun s => (f s ^ 4 • g s).det) (12 * f t ^ 11 * f' * (g t).det + f t ^ 12 * T) t := by
    simp only [dt]; exact f12.mul (det_der hg)
  have p12 : 0 < (f t ^ 4 • g t).det := by rw [dt]; positivity
  have h2 := dd.sqrt p12.ne'
  refine ⟨h', _, h1, h2, ?_⟩
  set R := √((g t).det) with hR
  have R0 : 0 < R := Real.sqrt_pos.2 d0
  have RR : R ^ 2 = (g t).det := Real.sq_sqrt d0.le
  have rt : √((f t ^ 4 • g t).det) = f t ^ 6 * R := by
    rw [dt, Real.sqrt_mul (by positivity), show f t ^ 12 = (f t ^ 6) ^ 2 by ring, Real.sqrt_sq (by positivity)]
  rw [rt]
  -- the inverse
  have iv : ∀ i j, (f t ^ 4 • g t)⁻¹ i j = (f t ^ 4)⁻¹ * ((g t).det)⁻¹ * (g t).adjugate i j := fun i j => by
    have e : (f t ^ 4 • g t)⁻¹ = (f t ^ 4)⁻¹ • (g t)⁻¹ := by
      refine inv_eq_right_inv ?_
      rw [smul_mul_smul_comm, mul_inv_cancel₀ (by positivity), one_smul, mul_nonsing_inv _ (Ne.isUnit d0.ne')]
    rw [e, Matrix.smul_apply, Matrix.inv_def, Matrix.smul_apply, Ring.inverse_eq_inv', smul_eq_mul, smul_eq_mul]; ring
  -- the traces
  have t1 : ∑ i, ∑ j, (g t).adjugate i j * g t i j = 3 * (g t).det := by
    calc _ = ∑ i, ((g t).adjugate * g t) i i := Finset.sum_congr rfl fun i _ => by
          rw [Matrix.mul_apply]; exact Finset.sum_congr rfl fun j _ => by rw [(hs t).apply i j]
      _ = trace ((g t).adjugate * g t) := rfl
      _ = _ := by rw [adjugate_mul, trace_smul, trace_one, Fintype.card_fin, smul_eq_mul]; push_cast; ring
  have sy' : ∀ i j, g' i j = g' j i := fun i j => by
    have e : (fun s => g s i j) = fun s => g s j i := funext fun s => (hs s).apply j i
    have := hg i j
    rw [e] at this; exact this.unique (hg j i)
  have t2 : ∑ i, ∑ j, (g t).adjugate i j * g' i j = T := by
    rw [hT]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by rw [sy' i j]
  have e1 : ∀ i j, f t ^ 6 * R * ((f t ^ 10)⁻¹ * B i j + (f t ^ 4 • g t)⁻¹ i j * (k / 3) - (f t ^ 4 • g t)⁻¹ i j * k) * h' i j
      = R * (B i j * g' i j) + 4 * R * f' * (f t)⁻¹ * (g t i j * B i j) - 2 / 3 * k * R * ((g t).det)⁻¹ * (4 * f t ^ 5 * f' * ((g t).adjugate i j * g t i j) + f t ^ 6 * ((g t).adjugate i j * g' i j)) := fun i j => by
    rw [iv]; simp only [h']; have := d0.ne'; field_simp; ring
  simp only [e1, Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum]
  rw [hB, t1, t2, ← RR]
  field_simp
  ring

end OWH16
