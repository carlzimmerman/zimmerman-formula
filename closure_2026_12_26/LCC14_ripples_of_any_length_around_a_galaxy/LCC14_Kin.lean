import LCC14_Curve
import LCC11_Glass
/-! How fast the slices bend, with the helper, to second order in the ripple's height, at one event. -/
open MeasureTheory Set Filter Topology
namespace LCC14
open LCC1 LCC2 LCC3
open LCC10

/-- what the bending reads: n, a, f, d; the size's rate and the helper's spreading; b, the slopes of f and d; the shape's ripple, its rate, the drift's slopes; the slopes of the shape's ripple -/
abbrev KJ := (ℝ × ℝ × ℝ × ℝ) × (ℝ × ℝ) × ((Fin 3 → ℝ) × (Fin 3 → ℝ) × (Fin 3 → ℝ)) × (Shape × Shape × Shape) × (Fin 3 → Shape)
/-- the size -/
def kx (q : KJ × ℝ) : ℝ := q.1.1.2.2.1 + q.2 * q.1.1.2.2.2
/-- the bending rate times N, over r -/
noncomputable def kE (q : KJ × ℝ) (i j : Fin 3) : ℝ :=
  ((4 * kx q ^ 3 * q.1.2.1.1 * sheet q.1.2.2.2.1.1 q.2 i j + kx q ^ 4 * q.1.2.2.2.1.2.1 i j)
    - (∑ l, q.1.2.2.1.1 l * (4 * kx q ^ 3 * (q.1.2.2.1.2.1 l + q.2 * q.1.2.2.1.2.2 l) * sheet q.1.2.2.2.1.1 q.2 i j + kx q ^ 4 * (q.2 * q.1.2.2.2.2 l i j)))
    - (∑ l, kx q ^ 4 * sheet q.1.2.2.2.1.1 q.2 l j * q.1.2.2.2.1.2.2 i l) - ∑ l, kx q ^ 4 * sheet q.1.2.2.2.1.1 q.2 i l * q.1.2.2.2.1.2.2 j l) / 2
/-- the part of the action that bending and helper bring, over r^2 -/
noncomputable def kin (q : KJ × ℝ) : ℝ :=
  let x := kx q; let N := (q.1.1.1 + q.2 * q.1.1.2.1) / x; let R := x ^ 6 * √(Matrix.of (sheet q.1.2.2.2.1.1 q.2)).det
  let u := fun i j => ∑ l, (x ^ 4)⁻¹ * qi (sheet q.1.2.2.2.1.1 q.2) i l * kE q l j
  R / N * (∑ i, ∑ j, u i j * u j i - (∑ i, u i i) ^ 2) + 4 * (∑ i, u i i) * q.1.2.1.2 / N - 6 * q.1.2.1.2 ^ 2 / (R * N)

lemma kx_cont : Continuous kx := by unfold kx; fun_prop
lemma kin_ca {p : KJ} (hn : p.1.1 ≠ 0) (hf : p.1.2.2.1 ≠ 0) : ContinuousAt kin (p, 0) := by
  have x0 : kx (p, 0) = p.1.2.2.1 := by simp [kx]
  have cx : ContinuousAt kx (p, 0) := kx_cont.continuousAt
  have cs : ∀ a b, ContinuousAt (fun q : KJ × ℝ => sheet q.1.2.2.2.1.1 q.2 a b) (p, 0) := fun a b => by unfold sheet; fun_prop
  have cq : ∀ a b, ContinuousAt (fun q : KJ × ℝ => qi (sheet q.1.2.2.2.1.1 q.2) a b) (p, 0) := fun a b => by
    have := ContinuousAt.comp (g := fun p : Shape × ℝ => qi (sheet p.1 p.2)) (f := fun q : KJ × ℝ => (q.1.2.2.2.1.1, q.2)) (x := (p, 0)) (qsheet_cont p.2.2.2.1.1) (by fun_prop)
    exact continuousAt_pi.1 (continuousAt_pi.1 this a) b
  have cE : ∀ a b, ContinuousAt (fun q : KJ × ℝ => kE q a b) (p, 0) := fun a b => by
    unfold kE sheet kx; fun_prop
  have cN : ContinuousAt (fun q : KJ × ℝ => (q.1.1.1 + q.2 * q.1.1.2.1) / kx q) (p, 0) := ContinuousAt.div (by fun_prop) cx (by rw [x0]; exact hf)
  have cR : ContinuousAt (fun q : KJ × ℝ => kx q ^ 6 * √(Matrix.of (sheet q.1.2.2.2.1.1 q.2)).det) (p, 0) := (cx.pow 6).mul (Real.continuous_sqrt.continuousAt.comp (ContinuousAt.comp (g := fun p : Shape × ℝ => (Matrix.of (sheet p.1 p.2)).det) (f := fun q : KJ × ℝ => (q.1.2.2.2.1.1, q.2)) (x := (p, 0)) sheet_det_cont.continuousAt (by fun_prop)))
  have cu : ∀ a b, ContinuousAt (fun q : KJ × ℝ => ∑ l, (kx q ^ 4)⁻¹ * qi (sheet q.1.2.2.2.1.1 q.2) a l * kE q l b) (p, 0) := fun a b => tendsto_finsetSum _ fun l _ => (((cx.pow 4).inv₀ (show kx (p, 0) ^ 4 ≠ 0 by rw [x0]; exact pow_ne_zero 4 hf)).mul (cq a l)).mul (cE l b)
  have ct : ContinuousAt (fun q : KJ × ℝ => ∑ a, ∑ l, (kx q ^ 4)⁻¹ * qi (sheet q.1.2.2.2.1.1 q.2) a l * kE q l a) (p, 0) := tendsto_finsetSum _ fun a _ => cu a a
  have N0 : ((p, (0 : ℝ)) : KJ × ℝ).1.1.1 + ((p, (0 : ℝ)) : KJ × ℝ).2 * ((p, (0 : ℝ)) : KJ × ℝ).1.1.2.1 = p.1.1 := by simp
  have n0 : (((p, (0 : ℝ)) : KJ × ℝ).1.1.1 + ((p, (0 : ℝ)) : KJ × ℝ).2 * ((p, (0 : ℝ)) : KJ × ℝ).1.1.2.1) / kx (p, 0) ≠ 0 := by rw [N0, x0]; exact div_ne_zero hn hf
  have r0 : kx (p, 0) ^ 6 * √(Matrix.of (sheet p.2.2.2.1.1 0)).det ≠ 0 := by rw [x0, sheet_det0, Real.sqrt_one, mul_one]; exact pow_ne_zero 6 hf
  unfold kin
  refine (((cR.div cN n0).mul ((tendsto_finsetSum _ fun a _ => tendsto_finsetSum _ fun b _ => (cu a b).mul (cu b a)).sub (ct.pow 2))).add (((continuousAt_const.mul ct).mul (by fun_prop)).div cN n0)).sub ((continuousAt_const.mul (by fun_prop)).div (cR.mul cN) (mul_ne_zero r0 n0))

/-- where the ripple's height is nothing: `moving`, matter aside, times 16 pi G -/
lemma kin_zero {p : KJ} (hn : p.1.1 ≠ 0) (hf : p.1.2.2.1 ≠ 0) (st : ∀ i j, p.2.2.2.1.2.1 i j = p.2.2.2.1.2.1 j i) (tr : ∑ i, p.2.2.2.1.2.1 i i = 0) :
    kin (p, 0) = p.1.2.2.1 ^ 7 / (4 * p.1.1) * ∑ i, ∑ j, (p.2.2.2.1.2.1 i j - p.2.2.2.1.2.2 i j - p.2.2.2.1.2.2 j i + 2 / 3 * LCC10.one i j (∑ l, p.2.2.2.1.2.2 l l)) ^ 2
      - 2 / 3 * (p.1.1 * p.1.2.2.1 ^ 5) * (p.1.2.2.1 / p.1.1 * (6 * p.2.1.1 / p.1.2.2.1 - (∑ l, p.2.2.2.1.2.2 l l) - 6 * (∑ l, p.2.2.1.1 l * p.2.2.1.2.1 l) / p.1.2.2.1 - 3 * p.2.1.2 / p.1.2.2.1 ^ 6)) ^ 2 := by
  obtain ⟨⟨n, a, f, d⟩, ⟨dt, σ⟩, ⟨b, df, dd⟩, ⟨s, s', B⟩, ds⟩ := p
  simp only at hn hf st tr ⊢
  have t : s' 2 2 = -s' 0 0 - s' 1 1 := by rw [Fin.sum_univ_three] at tr; linarith
  have e1 := st 1 0; have e2 := st 2 0; have e3 := st 2 1
  have U : ∀ i j, ∑ l, (f ^ 4)⁻¹ * (if i = l then (1 : ℝ) else 0) * kE ((((n, a, f, d), (dt, σ), (b, df, dd), (s, s', B), ds) : KJ), 0) l j
      = (s' i j - B i j - B j i + (if i = j then 1 else 0) * (4 * (dt - ∑ l, b l * df l) / f)) / 2 := fun i j => by
    simp only [kE, kx, sheet_zero]; simp only [Fin.sum_univ_three]
    fin_cases i <;> fin_cases j <;> simp <;> field_simp <;> ring
  unfold kin
  simp only [sheet_zero, qi_one, zero_mul, add_zero]
  have k0 : kx ((((n, a, f, d), (dt, σ), (b, df, dd), (s, s', B), ds) : KJ), 0) = f := by simp [kx]
  have dt1 : (Matrix.of fun i j : Fin 3 => if i = j then (1 : ℝ) else 0).det = 1 := by rw [← sheet_zero s]; exact sheet_det0 s
  simp only [k0, U, dt1, Real.sqrt_one, mul_one]
  simp only [LCC10.one, Fin.sum_univ_three, e1, e2, e3, t, Fin.isValue, reduceIte, Fin.reduceEq]
  field_simp; ring
end LCC14
