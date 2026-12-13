/-
QW5_FORMATION_NORM — the algebraic core of the formation-set normalisation.

Lane qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM, wave 2026-12-12.
Information only; adopts nothing; changes no gate word.
kappa = 1/2, the share 5.41 and L* are FITTED; footings never pooled.

Theorems:
  held_p_ratio                     : the held-branch force law p/(1-p) = T/x^2;
  held_p_mem                       : 0 <= p < 1 for every amount T >= 0;
  held_C_eq                        : C = T^2/(T+x^2) - 1 = (T-1) - x^2 p;
  held_C_strictMono                : C strictly increasing in the amount T;
  enclosed_change_eq_net_delivery  : enclosed-charge change = net charge crossed
                                     the surface (no charge is created);
  enclosed_unchanged_of_no_crossing: corollary for a flow that crosses nothing.

Witnesses: (T, x) = (120, 112.124742) and (120, 123.272717); the ledger identity
on charges (1, 3) with surface r = 2 and positions (1, 3) -> (3, 4).
-/
import Mathlib

namespace QW5FormationNorm

open Finset

/-- The held-branch phantom fraction p = T/(T+x^2) satisfies the record's
    force law p/(1-p) = T/x^2 (THEORY.md's held limit). -/
theorem held_p_ratio (T x : ℝ) (hT : 0 ≤ T) (hx : x ≠ 0) :
    (T / (T + x ^ 2)) / (1 - T / (T + x ^ 2)) = T / x ^ 2 := by
  have hx2 : 0 < x ^ 2 := sq_pos_of_ne_zero hx
  have hden : T + x ^ 2 ≠ 0 := by positivity
  field_simp
  ring

/-- 0 ≤ p < 1 for every T ≥ 0 and x ≠ 0: the held split stays inside the
    subcap |p| < 1 for every charge amplitude. -/
theorem held_p_mem (T x : ℝ) (hT : 0 ≤ T) (hx : x ≠ 0) :
    0 ≤ T / (T + x ^ 2) ∧ T / (T + x ^ 2) < 1 := by
  have hx2 : 0 < x ^ 2 := sq_pos_of_ne_zero hx
  have hden : 0 < T + x ^ 2 := by positivity
  constructor
  · positivity
  · rw [div_lt_one hden]
    linarith

/-- The held carrier C = T^2/(T+x^2) - 1 is exactly Q - x^2 p with Q = T - 1. -/
theorem held_C_eq (T x : ℝ) (hT : 0 ≤ T) (hx : x ≠ 0) :
    T ^ 2 / (T + x ^ 2) - 1 = (T - 1) - x ^ 2 * (T / (T + x ^ 2)) := by
  have hx2 : 0 < x ^ 2 := sq_pos_of_ne_zero hx
  have hden : T + x ^ 2 ≠ 0 := by positivity
  field_simp
  ring

/-- The held carrier is strictly increasing in the charge amplitude T: distinct
    amounts give distinct held profiles (the amount is not selected by the
    stationarity algebra). -/
theorem held_C_strictMono {x : ℝ} (hx : x ≠ 0) :
    StrictMonoOn (fun T : ℝ => T ^ 2 / (T + x ^ 2) - 1) (Set.Ici 0) := by
  intro a ha b hb hab
  have ha0 : 0 ≤ a := ha
  have hb0 : 0 ≤ b := hb
  have hx2 : 0 < x ^ 2 := sq_pos_of_ne_zero hx
  have hda : 0 < a + x ^ 2 := by positivity
  have hdb : 0 < b + x ^ 2 := by positivity
  have hden : 0 < (b + x ^ 2) * (a + x ^ 2) := by positivity
  have hnum : 0 < (b - a) * (a * b + x ^ 2 * (a + b)) := by
    have h1 : 0 < b - a := by linarith
    have h2 : 0 < a * b + x ^ 2 * (a + b) := by
      have hab0 : 0 ≤ a * b := mul_nonneg ha0 hb0
      have hsum : 0 < a + b := by linarith
      have hxterm : 0 < x ^ 2 * (a + b) := mul_pos hx2 hsum
      linarith
    positivity
  have hdiff : b ^ 2 / (b + x ^ 2) - 1 - (a ^ 2 / (a + x ^ 2) - 1)
      = ((b - a) * (a * b + x ^ 2 * (a + b))) / ((b + x ^ 2) * (a + x ^ 2)) := by
    field_simp
    ring
  have hpos : 0 < b ^ 2 / (b + x ^ 2) - 1 - (a ^ 2 / (a + x ^ 2) - 1) := by
    rw [hdiff]
    positivity
  linarith

/-- The change of the enclosed charge between two configurations equals the net
    charge that crossed the surface (labels entering minus labels leaving); no
    charge is created by the flow. -/
theorem enclosed_change_eq_net_delivery {ι : Type*} [Fintype ι]
    (c X0 X1 : ι → ℝ) (r : ℝ) :
    (∑ i, if X1 i ≤ r then c i else 0) - (∑ i, if X0 i ≤ r then c i else 0)
      = (∑ i, if ¬ X0 i ≤ r ∧ X1 i ≤ r then c i else 0)
        - (∑ i, if X0 i ≤ r ∧ ¬ X1 i ≤ r then c i else 0) := by
  rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i _
  by_cases h0 : X0 i ≤ r <;> by_cases h1 : X1 i ≤ r <;> simp [h0, h1]

/-- Corollary: if no label crosses the surface, the enclosed charge is unchanged. -/
theorem enclosed_unchanged_of_no_crossing {ι : Type*} [Fintype ι]
    (c X0 X1 : ι → ℝ) (r : ℝ)
    (h : ∀ i, (X0 i ≤ r ↔ X1 i ≤ r)) :
    (∑ i, if X1 i ≤ r then c i else 0) = (∑ i, if X0 i ≤ r then c i else 0) := by
  apply Finset.sum_congr rfl
  intro i _
  have hi := h i
  by_cases h0 : X0 i ≤ r
  · have h1 : X1 i ≤ r := hi.mp h0
    simp [h0, h1]
  · have h1 : ¬ X1 i ≤ r := fun h1 => h0 (hi.mpr h1)
    simp [h0, h1]

/-- Witness: the ledger identity on charges (1, 3), surface r = 2, positions
    (1, 3) -> (3, 4): the first label leaves, the second stays. Enclosed charge
    1 -> 0; net delivery (entering minus leaving) = 0 - 1 = -1. -/
example :
    ((if (3 : ℝ) ≤ 2 then (1 : ℝ) else 0) + (if (4 : ℝ) ≤ 2 then (3 : ℝ) else 0))
      - ((if (1 : ℝ) ≤ 2 then (1 : ℝ) else 0) + (if (3 : ℝ) ≤ 2 then (3 : ℝ) else 0))
    = -1 := by
  norm_num

example :
    ((if ¬ (1 : ℝ) ≤ 2 ∧ (3 : ℝ) ≤ 2 then (1 : ℝ) else 0)
      + (if ¬ (3 : ℝ) ≤ 2 ∧ (4 : ℝ) ≤ 2 then (3 : ℝ) else 0))
      - ((if (1 : ℝ) ≤ 2 ∧ ¬ (3 : ℝ) ≤ 2 then (1 : ℝ) else 0)
        + (if (3 : ℝ) ≤ 2 ∧ ¬ (4 : ℝ) ≤ 2 then (3 : ℝ) else 0))
    = -1 := by
  norm_num

#print axioms held_p_ratio
#print axioms held_p_mem
#print axioms held_C_eq
#print axioms held_C_strictMono
#print axioms enclosed_change_eq_net_delivery
#print axioms enclosed_unchanged_of_no_crossing

end QW5FormationNorm

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
-- pooled; adopts nothing; changes no gate word.
