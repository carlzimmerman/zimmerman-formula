/-
NEON09 MUTATE twin: false variants of three certified cores. This file must FAIL to compile (exit 1), one error each.
M1: the periodic telescoping sum without periodicity. M2: the Proca determinant with the wrong sign of the mass.
M3: Q2's elimination with the wrong-sign shift (+alpha^2/2). M4: the FRW K_0 claimed positive for delta > 2.
kappa = 1/2 and 5.41 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

open Finset BigOperators

theorem M1_mean_div_zero_no_period (n : ℕ) (G : ℕ → ℝ) :
    ∑ i ∈ range n, (G (i + 1) - G i) = 0 := by
  rw [Finset.sum_range_sub]
  ring

theorem M2_proca_detT_wrong_sign (A k q m : ℝ) (hA : 0 < A) (hm : m ≠ 0) :
    0 < A * (-(m ^ 2)) / (k ^ 2 + A * q ^ 2 + m ^ 2) := by
  have hm2 : 0 < m ^ 2 := by positivity
  positivity

theorem M3_q2_elim_wrong (alpha y : ℝ) :
    (1 / 2 : ℝ) * (-(alpha * y)) ^ 2 + alpha * (-(alpha * y)) * y = (alpha ^ 2 / 2) * y ^ 2 := by
  ring

theorem M4_K0_pos_beyond (delta : ℝ) (h0 : 2 < delta) : 0 < 2 * (2 - delta) / delta := by
  have : 0 < 2 * (2 - delta) := by linarith
  exact div_pos this (by linarith)
