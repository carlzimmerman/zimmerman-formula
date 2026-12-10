import DRV1.Law
import Mathlib.Analysis.Real.Sqrt

/-!
# ELV2.Monotone — strict monotonicity of form B's flux (target B1)

Lane ELV2 (closure_2026_12_10/ELV2_3d_uniqueness/FROZEN_CRITERIA.md). Carl's decision (2026-12-10). Information
only; kappa = 1/2, 5.41 and L* FITTED.

Vectors of R^(n+1) are `Fin (n + 1) → ℝ`; u . v = sum_i u_i v_i (`dot`), |v| = sqrt(v . v) (`nrm`).
Form B's flux per 4 pi G (DRV1 S2a, S3): J_B(v) = mu(|v|/a0) v, mu = `DRV1.muB`, mu(x) = x/(1 + x).

* `JB_strictMono` (B1a): (J_B(u) - J_B(v)) . (u - v) > 0 for u != v, every a0 > 0.
* `JB_continuous` (B1b).
* `bad_not_strictMono` (MUTATE M1): the non-monotone flux v / (1 + |v|^2) is NOT strictly monotone
  (u = e_0/2 and v = 2 e_0 have the same flux).
* `id_strictMono`: the identity flux (Newtonian / QUMOND's linear Poisson step) is strictly monotone.
-/

open Finset

namespace ELV2

variable {n : ℕ}

/-- the dot product on R^(n+1) -/
def dot (u v : Fin (n + 1) → ℝ) : ℝ := ∑ i, u i * v i

/-- the Euclidean length -/
noncomputable def nrm (v : Fin (n + 1) → ℝ) : ℝ := Real.sqrt (dot v v)

/-- strict monotonicity of a flux map -/
def StrictMonoFlux (J : (Fin (n + 1) → ℝ) → (Fin (n + 1) → ℝ)) : Prop :=
  ∀ u v, u ≠ v → 0 < dot (J u - J v) (u - v)

/-- form B's flux per 4 pi G: J_B(v) = mu(|v|/a0) v -/
noncomputable def JB (a0 : ℝ) (v : Fin (n + 1) → ℝ) : Fin (n + 1) → ℝ := DRV1.muB (nrm v / a0) • v

theorem dot_self_nonneg (v : Fin (n + 1) → ℝ) : 0 ≤ dot v v :=
  sum_nonneg fun i _ => mul_self_nonneg (v i)

theorem nrm_nonneg (v : Fin (n + 1) → ℝ) : 0 ≤ nrm v := Real.sqrt_nonneg _

theorem nrm_sq (v : Fin (n + 1) → ℝ) : nrm v ^ 2 = dot v v := Real.sq_sqrt (dot_self_nonneg v)

theorem dot_comm (u v : Fin (n + 1) → ℝ) : dot u v = dot v u := by
  unfold dot; exact sum_congr rfl fun i _ => mul_comm _ _

/-- Cauchy-Schwarz -/
theorem dot_le (u v : Fin (n + 1) → ℝ) : dot u v ≤ nrm u * nrm v := by
  have h := Real.sum_mul_le_sqrt_mul_sqrt (univ : Finset (Fin (n + 1))) u v
  simpa [dot, nrm, sq] using h

theorem eq_zero_of_dot_self {w : Fin (n + 1) → ℝ} (h : dot w w = 0) : w = 0 := by
  have h' := (sum_eq_zero_iff_of_nonneg (fun i _ => mul_self_nonneg (w i))).1 h
  funext i
  exact mul_self_eq_zero.1 (h' i (mem_univ i))

theorem dot_sub_sub (u v : Fin (n + 1) → ℝ) :
    dot (u - v) (u - v) = dot u u - 2 * dot u v + dot v v := by
  have e : ∀ i, (u - v) i * (u - v) i = u i * u i - 2 * (u i * v i) + v i * v i := by
    intro i; simp only [Pi.sub_apply]; ring
  simp only [dot, e, sum_add_distrib, sum_sub_distrib, ← mul_sum]

theorem dot_smul_sub (p q : ℝ) (u v : Fin (n + 1) → ℝ) :
    dot (p • u - q • v) (u - v) = p * dot u u - (p + q) * dot u v + q * dot v v := by
  have e : ∀ i, (p • u - q • v) i * (u - v) i =
      p * (u i * u i) - (p + q) * (u i * v i) + q * (v i * v i) := by
    intro i
    simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
    have : v i * u i = u i * v i := mul_comm _ _
    nlinarith [this]
  simp only [dot, e, sum_add_distrib, sum_sub_distrib, ← mul_sum]

theorem dot_sub_left (u v w : Fin (n + 1) → ℝ) : dot (u - v) w = dot u w - dot v w := by
  simp only [dot, Pi.sub_apply, sub_mul, sum_sub_distrib]

theorem muB_div {a0 A : ℝ} (ha : 0 < a0) (hA : 0 ≤ A) : DRV1.muB (A / a0) = A / (a0 + A) := by
  unfold DRV1.muB
  have : a0 + A ≠ 0 := by positivity
  field_simp

/-- B1a: form B's flux is strictly monotone -/
theorem JB_strictMono {a0 : ℝ} (ha : 0 < a0) : StrictMonoFlux (n := n) (JB a0) := by
  intro u v huv
  set A := nrm u with hAdef
  set B := nrm v with hBdef
  have hA : 0 ≤ A := nrm_nonneg u
  have hB : 0 ≤ B := nrm_nonneg v
  have hAA : dot u u = A ^ 2 := (nrm_sq u).symm
  have hBB : dot v v = B ^ 2 := (nrm_sq v).symm
  have hc : dot u v ≤ A * B := dot_le u v
  have hD : dot (JB a0 u - JB a0 v) (u - v) =
      A / (a0 + A) * A ^ 2 - (A / (a0 + A) + B / (a0 + B)) * dot u v + B / (a0 + B) * B ^ 2 := by
    unfold JB
    rw [← hAdef, ← hBdef, muB_div ha hA, muB_div ha hB, dot_smul_sub, hAA, hBB]
  rw [hD]
  have hpA : 0 < a0 + A := by linarith
  have hpB : 0 < a0 + B := by linarith
  have hp : 0 ≤ A / (a0 + A) := div_nonneg hA hpA.le
  have hq : 0 ≤ B / (a0 + B) := div_nonneg hB hpB.le
  by_cases hAB : A = B
  · -- equal lengths: the difference is p |u - v|^2 with p > 0
    have hApos : 0 < A := by
      rcases hA.lt_or_eq with h | h
      · exact h
      · exfalso
        have hu : u = 0 := eq_zero_of_dot_self (by rw [hAA, ← h]; ring)
        have hv : v = 0 := eq_zero_of_dot_self (by rw [hBB, ← hAB, ← h]; ring)
        exact huv (hu.trans hv.symm)
    have hduv : 0 < dot (u - v) (u - v) := by
      rcases (dot_self_nonneg (u - v)).lt_or_eq with h | h
      · exact h
      · exact absurd (sub_eq_zero.1 (eq_zero_of_dot_self h.symm)) huv
    rw [dot_sub_sub, hAA, hBB] at hduv
    rw [← hAB] at hduv ⊢
    have hp' : 0 < A / (a0 + A) := div_pos hApos hpA
    have : A / (a0 + A) * A ^ 2 - (A / (a0 + A) + A / (a0 + A)) * dot u v + A / (a0 + A) * A ^ 2 =
        A / (a0 + A) * (A ^ 2 - 2 * dot u v + A ^ 2) := by ring
    rw [this]
    exact mul_pos hp' hduv
  · -- different lengths: the lower bound (A - B)(pA - qB) is positive
    have hlow : A / (a0 + A) * A ^ 2 - (A / (a0 + A) + B / (a0 + B)) * (A * B) + B / (a0 + B) * B ^ 2 ≤
        A / (a0 + A) * A ^ 2 - (A / (a0 + A) + B / (a0 + B)) * dot u v + B / (a0 + B) * B ^ 2 := by
      nlinarith [mul_le_mul_of_nonneg_left hc (add_nonneg hp hq)]
    have hsum : 0 < A + B := by
      rcases hA.lt_or_eq with h | h
      · linarith
      · rcases hB.lt_or_eq with h' | h'
        · linarith
        · exact absurd (h.symm.trans h') hAB
    have hne : (A - B) ^ 2 > 0 := by
      have : A - B ≠ 0 := sub_ne_zero.2 hAB
      positivity
    have hK : 0 < a0 * (A + B) + A * B := by nlinarith [mul_nonneg hA hB]
    have hid : A / (a0 + A) * A ^ 2 - (A / (a0 + A) + B / (a0 + B)) * (A * B) + B / (a0 + B) * B ^ 2 =
        (A - B) ^ 2 * (a0 * (A + B) + A * B) / ((a0 + A) * (a0 + B)) := by
      field_simp
      ring
    have hpos : 0 < (A - B) ^ 2 * (a0 * (A + B) + A * B) / ((a0 + A) * (a0 + B)) := by positivity
    linarith

theorem continuous_dot {X : Type*} [TopologicalSpace X] {f g : X → Fin (n + 1) → ℝ}
    (hf : Continuous f) (hg : Continuous g) : Continuous fun x => dot (f x) (g x) := by
  unfold dot
  exact continuous_finsetSum _ fun i _ =>
    ((continuous_apply i).comp hf).mul ((continuous_apply i).comp hg)

theorem continuous_nrm : Continuous (nrm (n := n)) :=
  Real.continuous_sqrt.comp (continuous_dot (X := Fin (n + 1) → ℝ) continuous_id continuous_id)

/-- B1b: form B's flux is continuous -/
theorem JB_continuous {a0 : ℝ} (ha : 0 < a0) : Continuous (JB (n := n) a0) := by
  have e : JB (n := n) a0 = fun v => (nrm v / (a0 + nrm v)) • v := by
    funext v; unfold JB; rw [muB_div ha (nrm_nonneg v)]
  rw [e]
  have hn : Continuous (nrm (n := n)) := continuous_nrm
  have hd : Continuous fun v : Fin (n + 1) → ℝ => a0 + nrm v := continuous_const.add hn
  exact (hn.div hd (fun v => by have := nrm_nonneg v; positivity)).smul continuous_id

/-- the identity flux is strictly monotone (Newtonian Poisson; QUMOND's linear step) -/
theorem id_strictMono : StrictMonoFlux (n := n) id := by
  intro u v huv
  rcases (dot_self_nonneg (u - v)).lt_or_eq with h | h
  · simpa using h
  · exact absurd (sub_eq_zero.1 (eq_zero_of_dot_self h.symm)) huv

/-- MUTATE M1: a non-monotone flux, J(v) = v / (1 + |v|^2) (t m(t) = t/(1 + t^2) is not monotone) -/
noncomputable def Jbad (v : Fin (n + 1) → ℝ) : Fin (n + 1) → ℝ := (1 / (1 + dot v v)) • v

/-- x e_0 -/
def e0 (x : ℝ) : Fin (n + 1) → ℝ := Pi.single 0 x

theorem dot_single (x : ℝ) : dot (e0 (n := n) x) (e0 x) = x * x := by
  unfold dot e0
  rw [sum_eq_single (0 : Fin (n + 1))]
  · simp
  · intro i _ hi; simp [hi]
  · intro h; exact absurd (mem_univ _) h

/-- MUTATE M1 (library side): the non-monotone flux is NOT strictly monotone -/
theorem bad_not_strictMono : ¬ StrictMonoFlux (n := n) Jbad := by
  intro h
  have hne : e0 (n := n) (1 / 2) ≠ e0 2 := by
    intro e
    have := congrFun e 0
    simp [e0] at this
    norm_num at this
  have h0 := h _ _ hne
  have hJ : Jbad (e0 (n := n) (1 / 2)) = Jbad (e0 2) := by
    unfold Jbad
    rw [dot_single, dot_single]
    funext i
    simp only [e0, Pi.smul_apply, smul_eq_mul, Pi.single_apply]
    split_ifs <;> norm_num
  rw [hJ, sub_self] at h0
  simp [dot] at h0

end ELV2
