/-
NWT1: logical core of the response bound. Premises are visible as hypotheses: a finite set of modes with squared frequency
O i (any sign), weight s i >= 0, the f-sum rule sum s = S, and (for the constant 2) the pointwise kernel bound that nwt1.py
section 1 checks. The principal-value integral itself is not formalised. Lean certifies that conclusions follow.
Build: cd fable_independent_2026/lean_2026 && lake env lean <path to this file>
-/
import Mathlib

namespace NWT1
open Finset

/-- no weight below W: the constant is 1 -/
theorem gap_bound {n : ℕ} (s O : Fin n → ℝ) {S W2 : ℝ} (hW : 0 < W2) (hs : ∀ i, 0 ≤ s i) (hO : ∀ i, W2 ≤ O i)
    (hS : ∑ i, s i = S) : ∑ i, s i / O i ≤ S / W2 := by
  rw [← hS, Finset.sum_div]
  exact Finset.sum_le_sum fun i _ => div_le_div_of_nonneg_left (hs i) hW (hO i)

/-- weight anywhere: a band average h whose kernel never exceeds C / W2 bounds the static response -/
theorem band_bound {n m : ℕ} (s O : Fin n → ℝ) (h w2 : Fin m → ℝ) {S W2 C eps chi0 : ℝ}
    (hs : ∀ i, 0 ≤ s i) (hh : ∀ j, 0 ≤ h j) (h1 : ∑ j, h j = 1) (hS : ∑ i, s i = S)
    (hker : ∀ i, ∑ j, h j / (O i - w2 j) ≤ C / W2)
    (hkeep : ∀ j, (1 - eps) * chi0 ≤ ∑ i, s i / (O i - w2 j)) :
    (1 - eps) * chi0 ≤ C * S / W2 := by
  have a : (1 - eps) * chi0 ≤ ∑ j, h j * ∑ i, s i / (O i - w2 j) := by
    calc (1 - eps) * chi0 = ∑ j, h j * ((1 - eps) * chi0) := by rw [← Finset.sum_mul, h1, one_mul]
      _ ≤ _ := Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_left (hkeep j) (hh j)
  have b : ∑ j, h j * ∑ i, s i / (O i - w2 j) = ∑ i, s i * ∑ j, h j / (O i - w2 j) := by
    simp_rw [Finset.mul_sum]; rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
  have c : ∑ i, s i * ∑ j, h j / (O i - w2 j) ≤ ∑ i, s i * (C / W2) :=
    Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hker i) (hs i)
  rw [← Finset.sum_mul, hS] at c
  rw [b] at a
  calc _ ≤ _ := a
    _ ≤ _ := c
    _ = _ := by ring

/-- the closed-form kernel outside the band lies between 0 and 2 -/
theorem kernel_outside {O : ℝ} (hO : 1 ≤ O) :
    0 ≤ 2 * (O - Real.sqrt (O ^ 2 - 1)) / O ∧ 2 * (O - Real.sqrt (O ^ 2 - 1)) / O ≤ 2 := by
  have h0 : 0 < O := by linarith
  have a := Real.sqrt_nonneg (O ^ 2 - 1)
  have b : Real.sqrt (O ^ 2 - 1) ≤ O := by
    rw [Real.sqrt_le_left h0.le]; linarith
  exact ⟨div_nonneg (by linarith) h0.le, by rw [div_le_iff₀ h0]; linarith⟩

/-- a growing mode (O = -g, g > 0) only lowers the response at real frequency -/
theorem growing_mode_neg {g w2 : ℝ} (hg : 0 < g) (hw : 0 ≤ w2) : 1 / (-g - w2) < 0 :=
  one_div_neg.mpr (by linarith)

/-- from the bound to a density: boost - 1 = nu1, plane wave k, S = rho k^2, W = k w -/
theorem least_density {rho nu1 k w eps G4 : ℝ} (hk : 0 < k) (hw : 0 < w) (hG : 0 < G4)
    (h : (1 - eps) * (nu1 * k ^ 2 / G4) ≤ 2 * (rho * k ^ 2) / (k * w) ^ 2) :
    (1 - eps) * nu1 * (k * w) ^ 2 / (2 * G4) ≤ rho := by
  have hW : 0 < (k * w) ^ 2 := by positivity
  have hk2 : 0 < k ^ 2 := by positivity
  rw [le_div_iff₀ hW] at h
  rw [div_le_iff₀ (by positivity)]
  have e : (1 - eps) * (nu1 * k ^ 2 / G4) * (k * w) ^ 2 = ((1 - eps) * nu1 * (k * w) ^ 2 / G4) * k ^ 2 := by ring
  rw [e] at h
  have h2 : (1 - eps) * nu1 * (k * w) ^ 2 / G4 ≤ 2 * rho := by
    refine le_of_mul_le_mul_right ?_ hk2; linarith
  rw [div_le_iff₀ hG] at h2; linarith

/-- one mode (cold gas, form B's local mode): boost - 1 = 4 pi G rho / O, the gap bound is met with equality -/
theorem one_mode {G4 rho O : ℝ} (hO : O ≠ 0) (hG : G4 ≠ 0) (hr : rho ≠ 0) : G4 * rho / (G4 * rho / O) = O := by
  field_simp

/-- LOGIC ONLY. `alt` (at rest or co-moving) is a hypothesis, not proved, and not exhaustive (partial streaming, hot media:
NWT1R correction 9). `co` stands for NOGO1's supply leg under H1, H4, H6, H7 only. With NOGO1: a carrier at rest must be dense enough, a co-moving one must be supplied. If neither holds, none carries -/
theorem combine {Carries AtRest CoMoves : Prop} {rho need demand supply : ℝ}
    (alt : Carries → AtRest ∨ CoMoves) (rest : Carries → AtRest → need ≤ rho) (co : Carries → CoMoves → demand ≤ supply)
    (thin : rho < need) (short : supply < demand) : ¬ Carries := fun c =>
  (alt c).elim (fun a => absurd (rest c a) (not_le.mpr thin)) (fun m => absurd (co c m) (not_le.mpr short))

end NWT1
#print axioms NWT1.gap_bound
#print axioms NWT1.band_bound
#print axioms NWT1.kernel_outside
#print axioms NWT1.growing_mode_neg
#print axioms NWT1.least_density
#print axioms NWT1.one_mode
#print axioms NWT1.combine
