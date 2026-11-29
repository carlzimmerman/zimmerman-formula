/-
DSW1 certificate (2026-11-22). Lane closure_2026_11_22/DSW1_dynamical_switch.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Certifies only the algebra and logic the lane's theorems use; no number.
  B1 critical bubble (NG-E ii): with E'(R) = 4 pi R^2 (w - dV) + 8 pi R S = 0, E''(R) = 8 pi R (w - dV) + 4 pi R^2 w' + 8 pi S
     equals 4 pi R^2 w' - 8 pi S, and is negative when w' < 0 and S >= 0
  B2 the held energy density rises with s: w'(s) = s/(1 - s) > 0 on 0 < s < 1
  P1 parity / memory (NG-P): if two instants have the same local state and different counts, no function of the state is the count
     (hence none is Theta(n - k) when the two counts lie on either side of k)
  L1 latent mismatch (NG-L): any single lambda misses one of two marginal costs a, b by at least |a - b| / 2
-/
import Mathlib

namespace DSW1

theorem B1_bubble (R S w dw dV : ℝ) (hR : 0 < R) (hS : 0 ≤ S)
    (heq : 4 * Real.pi * R ^ 2 * (w - dV) + 8 * Real.pi * R * S = 0) (hw : dw < 0) :
    8 * Real.pi * R * (w - dV) + 4 * Real.pi * R ^ 2 * dw + 8 * Real.pi * S = 4 * Real.pi * R ^ 2 * dw - 8 * Real.pi * S
    ∧ 8 * Real.pi * R * (w - dV) + 4 * Real.pi * R ^ 2 * dw + 8 * Real.pi * S < 0 := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have hfac : (4 * Real.pi * R) * (R * (w - dV) + 2 * S) = 0 := by linear_combination heq
  have hne : 4 * Real.pi * R ≠ 0 := by positivity
  have h2 : R * (w - dV) + 2 * S = 0 := (mul_eq_zero.mp hfac).resolve_left hne
  have key : 8 * Real.pi * R * (w - dV) = -16 * Real.pi * S := by linear_combination 8 * Real.pi * h2
  constructor
  · rw [key]; ring
  · rw [key]
    have h1 : 0 < R ^ 2 := by positivity
    nlinarith [mul_pos (mul_pos hpi h1) (neg_pos.mpr hw), mul_nonneg hpi.le hS]

theorem B2_wprime (s : ℝ) (h0 : 0 < s) (h1 : s < 1) : 0 < s / (1 - s) := by
  apply div_pos h0; linarith

theorem P1_no_function {α : Type} (st : ℝ → α) (n : ℝ → ℕ) (t0 t1 : ℝ)
    (hs : st t0 = st t1) (hn : n t0 ≠ n t1) : ¬ ∃ f : α → ℕ, ∀ t, n t = f (st t) := by
  rintro ⟨f, hf⟩
  exact hn (by rw [hf t0, hf t1, hs])

theorem P1_theta {α : Type} (st : ℝ → α) (n : ℝ → ℕ) (k : ℕ) (t0 t1 : ℝ)
    (hs : st t0 = st t1) (h0 : n t0 < k) (h1 : k ≤ n t1) :
    ¬ ∃ f : α → Bool, ∀ t, decide (k ≤ n t) = f (st t) := by
  rintro ⟨f, hf⟩
  have a := hf t0; have b := hf t1
  rw [hs] at a
  have : decide (k ≤ n t0) = decide (k ≤ n t1) := by rw [a, b]
  simp only [decide_eq_decide] at this
  omega

theorem L1_mismatch (lam a b : ℝ) : |a - b| / 2 ≤ max (|lam - a|) (|lam - b|) := by
  have h := abs_sub_le a lam b
  rw [abs_sub_comm a lam] at h
  have h1 := le_max_left (|lam - a|) (|lam - b|)
  have h2 := le_max_right (|lam - a|) (|lam - b|)
  linarith

end DSW1
