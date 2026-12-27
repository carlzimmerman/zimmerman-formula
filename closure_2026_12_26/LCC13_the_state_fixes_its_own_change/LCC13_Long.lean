import LCC13_LongFlat2
import LCC13_LongForm
import LCC13_LongB
/-! G3: how far it reaches. (a) from the flat box to a curved slice, (b) from LCC13_LongB. -/
open MeasureTheory Set Filter Topology
namespace LCC13
open LCC1 LCC2 LCC3
open LCC9 (Glued cube cube_compact)
open LCC10 (Shape Real3)

variable {k : ℕ}

/-- G3 (a); that the shape fits the box is not used -/
theorem g3a (A t b q : ℝ) (S : Story k) (hA : 0 < A) (hb : 0 < b) (hq : 1 ≤ q) (hc : ∀ e, e 0 = t → ContinuousAt S.h e) (hr : ∀ e, e 0 = t → Real3 (S.h e))
    (hf : ∀ e, e 0 = t → ∀ u : Fin 3 → ℝ, b ^ 2 * ∑ i, u i ^ 2 ≤ ∑ i, ∑ j, S.h e i j * u i * u j ∧ ∑ i, ∑ j, S.h e i j * u i * u j ≤ (q * b) ^ 2 * ∑ i, u i ^ 2) :
    Long A t √(3 / 2 * q ^ 5 * (b * A) ^ 2) S := by
  intro f f1 _ mean
  have q0 : 0 < q := by linarith
  rw [Real.sq_sqrt (by positivity)]
  let H : (Fin 3 → ℝ) → Matrix (Fin 3) (Fin 3) ℝ := fun x => Matrix.of (S.h (Fin.cons t x))
  let R : (Fin 3 → ℝ) → ℝ := fun x => √(H x).det
  let g : (Fin 3 → ℝ) → ℝ := fun x => f (Fin.cons t x)
  let p : Fin 3 → (Fin 3 → ℝ) → ℝ := fun i x => D i.succ f (Fin.cons t x)
  let B : (Fin 3 → ℝ) → ℝ := fun x => ∑ i, ∑ j, (H x)⁻¹ i j * p i x * p j x
  have cH : Continuous H := by
    refine continuous_matrix fun i j => ?_
    exact Cs.cont (f := fun e => S.h e i j) fun e he => (continuousAt_pi.1 (continuousAt_pi.1 (hc e he) i)) j
  have pd : ∀ x, (H x).PosDef := fun x => hr _ rfl
  have cR : Continuous R := cH.matrix_det.sqrt
  have cg : Continuous g := Cs.cont fun e he => (f1 e he).continuousAt
  have cp : ∀ i, Continuous (p i) := fun i => Cs.cont fun e he => D_ca (f1 e he) _
  have ci : Continuous fun x => (H x)⁻¹ := by
    simp only [Matrix.inv_def, Ring.inverse_eq_inv']
    exact (cH.matrix_det.inv₀ fun x => (pd x).det_pos.ne').smul cH.matrix_adjugate
  have cB : Continuous B := continuous_finsetSum _ fun i _ => continuous_finsetSum _ fun j _ => ((ci.matrix_elem i j).mul (cp i)).mul (cp j)
  have hd : ∀ i x s, HasDerivAt (fun s => g (Function.update x i s)) (p i (Function.update x i s)) s := fun i x s => by
    have d := ((f1 (Fin.cons t (Function.update x i s)) rfl).differentiableAt (by simp))
    have d2 : HasFDerivAt g (fderiv ℝ g (Function.update x i s)) (Function.update x i s) := (d.comp (Function.update x i s) (cons_der t _).differentiableAt).hasFDerivAt
    have := d2.comp_hasDerivAt s (hasDerivAt_update x i s)
    change HasDerivAt _ (D i.succ f _) s
    rw [D_tail d i]; exact this
  obtain ⟨c, fl⟩ := LongFlat.flat hA cg cp hd
  -- the root
  have rt : ∀ x, b ^ 3 ≤ R x ∧ R x ≤ (q * b) ^ 3 := fun x => by
    have := LongForm.det_between (pd x) (sq_nonneg b) (hf (Fin.cons t x) rfl)
    exact ⟨Real.le_sqrt_of_sq_le (by nlinarith [this.1]), Real.sqrt_le_iff.2 ⟨by positivity, by nlinarith [this.2]⟩⟩
  have iv : ∀ x, ∑ i, p i x ^ 2 ≤ (q * b) ^ 2 * B x := fun x => LongForm.inv_low (pd x) (by positivity) (fun u => (hf (Fin.cons t x) rfl u).2) fun i => p i x
  have mean' : ∫ x in cube A, R x * g x = 0 := mean
  change ∫ x in cube A, R x * g x ^ 2 ≤ 3 / 2 * q ^ 5 * (b * A) ^ 2 * ∫ x in cube A, R x * B x
  -- the mean may be moved
  have s1 : ∫ x in cube A, R x * g x ^ 2 ≤ ∫ x in cube A, R x * (g x - c) ^ 2 := by
    have r2 : Continuous fun x => R x * g x ^ 2 := cR.mul (cg.pow 2)
    have r1 : Continuous fun x => R x * g x := cR.mul cg
    have e : ∫ x in cube A, R x * (g x - c) ^ 2 = 1 * (∫ x in cube A, R x * g x ^ 2) + -(2 * c) * (∫ x in cube A, R x * g x) + c ^ 2 * ∫ x in cube A, R x := by
      rw [← LongFlat.comb r2 r1 cR]; congr 1; funext x; ring
    have n : 0 ≤ ∫ x in cube A, R x := setIntegral_nonneg (cube_compact A).measurableSet fun x _ => Real.sqrt_nonneg _
    rw [e, mean', one_mul, mul_zero, add_zero]
    exact le_add_of_nonneg_right (mul_nonneg (sq_nonneg c) n)
  have s2 : ∫ x in cube A, R x * (g x - c) ^ 2 ≤ (q * b) ^ 3 * ∫ x in cube A, (g x - c) ^ 2 := by
    rw [← integral_const_mul]
    exact LongFlat.mono (cR.mul ((cg.sub continuous_const).pow 2)) (continuous_const.mul ((cg.sub continuous_const).pow 2)) fun x _ => mul_le_mul_of_nonneg_right (rt x).2 (sq_nonneg _)
  have s3 : b ^ 3 * ∫ x in cube A, ∑ i, p i x ^ 2 ≤ (q * b) ^ 2 * ∫ x in cube A, R x * B x := by
    rw [← integral_const_mul, ← integral_const_mul]
    refine LongFlat.mono (continuous_const.mul (continuous_finsetSum _ fun i _ => (cp i).pow 2)) (continuous_const.mul (cR.mul cB)) fun x _ => ?_
    have n : 0 ≤ ∑ i, p i x ^ 2 := Finset.sum_nonneg fun i _ => sq_nonneg _
    have R0 : 0 ≤ R x := Real.sqrt_nonneg _
    calc b ^ 3 * ∑ i, p i x ^ 2 ≤ R x * ∑ i, p i x ^ 2 := mul_le_mul_of_nonneg_right (rt x).1 n
      _ ≤ R x * ((q * b) ^ 2 * B x) := mul_le_mul_of_nonneg_left (iv x) R0
      _ = (q * b) ^ 2 * (R x * B x) := by ring
  set X := ∫ x in cube A, ∑ i, p i x ^ 2
  set Y := ∫ x in cube A, R x * B x
  calc _ ≤ (q * b) ^ 3 * (3 / 2 * A ^ 2 * X) := s1.trans (s2.trans (mul_le_mul_of_nonneg_left fl (by positivity)))
    _ = 3 / 2 * A ^ 2 * q ^ 3 * (b ^ 3 * X) := by ring
    _ ≤ 3 / 2 * A ^ 2 * q ^ 3 * ((q * b) ^ 2 * Y) := mul_le_mul_of_nonneg_left s3 (by positivity)
    _ = _ := by ring

/-- G3 -/
theorem g3 : G3 := ⟨fun _ A t b q S hA hb hq hc hr _ hf => g3a A t b q S hA hb hq hc hr hf, fun G H rho nu a0D0 d C lo hi h1 h2 h3 h4 h5 h6 h7 h8 h9 h10 h11 h12 h13 h14 => g3b G H rho nu a0D0 d C lo hi h1 h2 h3 h4 h5 h6 h7 h8 h9 h10 h11 h12 h13 h14⟩

end LCC13
