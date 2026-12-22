/-
HFL5: the wrong twins of the seven statements of HFL5.lean. Lean proves here that each twin is FALSE, by one counterexample each,
so that the words of HFL5.lean are needed as they stand. HFL5_MUTATE.lean claims the twins and must be refused.
-/
import Mathlib
open MeasureTheory intervalIntegral Finset
noncomputable section
namespace HFL5T
def signal (S2 : ℝ → ℝ) (r : ℝ) : ℝ := (-(S2 r) + 6 / r ^ 4 * ∫ x in (0:ℝ)..r, x ^ 3 * S2 x) / 4
/-- the template without its 1/4 -/
def noQuarter (S0 S0' : ℝ → ℝ) (r : ℝ) : ℝ := r * S0' r - 6 * S0 r + 24 / r ^ 4 * ∫ x in (0:ℝ)..r, x ^ 3 * S0 x

/-- 1. the template needs its 1/4: S0 = -x^4/4, r = 1, e = 1 gives -1/16 against -1/4 -/
theorem twin1 : ¬ ∀ (S0 S0' : ℝ → ℝ) (e r : ℝ), 0 < r → (∀ x, HasDerivAt S0 (S0' x) x) → Continuous S0' → signal (fun x => -(e * (x * S0' x))) r = e * noQuarter S0 S0' r := by
  intro h
  have h1 := h (fun x => -(x ^ 4 / 4)) (fun x => -x ^ 3) 1 1 one_pos (fun x => by
    have h4 : HasDerivAt (fun y : ℝ => y ^ 4) (4 * x ^ 3) x := by simpa using hasDerivAt_pow 4 x
    have h5 := (h4.div_const 4).neg
    have e : -(4 * x ^ 3 / 4) = -x ^ 3 := by ring
    rw [e] at h5; exact h5) (by fun_prop)
  have a : (∫ x in (0:ℝ)..1, x ^ 3 * -(1 * (x * -x ^ 3))) = 1 / 8 := by
    have : (fun x : ℝ => x ^ 3 * -(1 * (x * -x ^ 3))) = fun x => x ^ 7 := by ext x; ring
    rw [this, integral_pow]; norm_num
  have b : (∫ x in (0:ℝ)..1, x ^ 3 * -(x ^ 4 / 4)) = -(1 / 32) := by
    have : (fun x : ℝ => x ^ 3 * -(x ^ 4 / 4)) = fun x => (-(1 / 4)) * x ^ 7 := by ext x; ring
    rw [this, intervalIntegral.integral_const_mul, integral_pow]; norm_num
  unfold signal noQuarter at h1
  rw [a, b] at h1; norm_num at h1

/-- 2. the tail beyond an edge does not vanish: S2 = 1 up to 1, seen at 2 -/
theorem twin2 : ¬ ∀ (S2 : ℝ → ℝ) (R r : ℝ), 0 < R → R < r → (∀ x, R < x → S2 x = 0) → signal S2 r = 0 := by
  intro h
  have h1 := h (fun x => if x ≤ 1 then 1 else 0) 1 2 one_pos (by norm_num) (fun x hx => by simp [not_le.2 hx])
  have e1 : Set.EqOn (fun x : ℝ => x ^ 3 * (if x ≤ 1 then (1:ℝ) else 0)) (fun x => x ^ 3) (Set.uIcc 0 1) := by
    intro x hx; rw [Set.uIcc_of_le zero_le_one] at hx; simp [hx.2]
  have e2 : Set.EqOn (fun x : ℝ => x ^ 3 * (if x ≤ 1 then (1:ℝ) else 0)) (fun _ => (0:ℝ)) (Set.uIoc 1 2) := by
    intro x hx; rw [Set.uIoc_of_le one_le_two] at hx; simp [not_le.2 hx.1]
  have i1 : IntervalIntegrable (fun x : ℝ => x ^ 3 * (if x ≤ 1 then (1:ℝ) else 0)) volume 0 1 :=
    ((continuous_pow 3).intervalIntegrable 0 1).congr (fun x hx => (e1 (Set.uIoc_subset_uIcc hx)).symm)
  have i2 : IntervalIntegrable (fun x : ℝ => x ^ 3 * (if x ≤ 1 then (1:ℝ) else 0)) volume 1 2 :=
    (intervalIntegrable_const (c := (0:ℝ))).congr (fun x hx => (e2 hx).symm)
  have a : (∫ x in (0:ℝ)..2, x ^ 3 * (if x ≤ 1 then (1:ℝ) else 0)) = 1 / 4 := by
    rw [← integral_add_adjacent_intervals i1 i2, intervalIntegral.integral_congr e1,
      intervalIntegral.integral_congr_ae (g := fun _ => (0:ℝ)) (Filter.Eventually.of_forall fun x hx => e2 hx), integral_pow]; norm_num
  unfold signal at h1; rw [a] at h1; norm_num at h1

/-- 3. with a negative round part the fitted number exceeds e -/
theorem twin3 : ¬ ∀ T1 T2 e : ℝ, 0 ≤ e → 0 < (T1 + T2) ^ 2 → (e * T2) * (T1 + T2) / (T1 + T2) ^ 2 ≤ e := by
  intro h; have := h (-1) 2 1 (by norm_num) (by norm_num); norm_num at this
/-- 4. masses times L^2 do not scale -/
theorem twin4 : ¬ ∀ L m d : ℝ, 0 < L → 0 < d → L ^ 2 * m / (L * d) ^ 2 = L * (m / d ^ 2) := by
  intro h; have := h 2 1 1 (by norm_num) (by norm_num); norm_num at this
/-- 5. the other root is not a pull -/
theorem twin5 : ¬ ∀ a0 gN : ℝ, 0 < a0 → 0 < gN → 0 < (gN - Real.sqrt (gN ^ 2 + 4 * gN * a0)) / 2 := by
  intro h; have h1 := h 1 1 one_pos one_pos
  have h2 : (1:ℝ) ≤ Real.sqrt (1 ^ 2 + 4 * 1 * 1) := Real.one_le_sqrt.2 (by norm_num)
  revert h1 h2
  generalize Real.sqrt (1 ^ 2 + 4 * 1 * 1) = s
  intro h1 h2
  linarith
/-- 6. the pull back is not Newton's -/
theorem twin6 : ¬ ∀ a0 g : ℝ, 0 < a0 → 0 < g → 1 + a0 / g = 1 := by
  intro h; have := h 1 1 one_pos one_pos; norm_num at this
/-- 7. without the shift symmetry the two forces need not cancel: V = x -/
theorem twin7 : ¬ ∀ (V : ℝ × ℝ → ℝ) (A : ℝ × ℝ →L[ℝ] ℝ) (p : ℝ × ℝ), HasFDerivAt V A p → ∀ t : ℝ, A (t, 0) + A (0, t) = 0 := by
  intro h; have := h Prod.fst (ContinuousLinearMap.fst ℝ ℝ ℝ) 0 hasFDerivAt_fst 1; norm_num at this
end HFL5T
#print axioms HFL5T.twin1
#print axioms HFL5T.twin2
#print axioms HFL5T.twin3
#print axioms HFL5T.twin4
#print axioms HFL5T.twin5
#print axioms HFL5T.twin6
#print axioms HFL5T.twin7
