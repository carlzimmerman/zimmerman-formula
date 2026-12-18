/-
HNC1 certificate (2026-12-18). Lane closure_2026_12_18/HNC1_halo_no_go_corrections.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Self-contained: Mathlib only, no lane file imported.
Corrections to the halo no-go record, filed forward; no earlier file is edited. LOGIC AND ARITHMETIC ONLY: no physics,
no label, no verdict. Numbers are copied from lane output files and checked against them by hnc1_check.py (C1.10).

C1  supply wall. NOGO1.lean assumes reach x >= 60 and supply S <= 59.5 (r_M and M_b). The alt supply on the record is
    59.50285020948403, above 59.5, and at x = 60 it covers the law's demand X(60) = 59.50208...
      affordable_iff          X x <= S  iff  x^2 <= S (S + 1)   (S >= 0): the exact test.
      supply_wall_61          x >= 61 and S <= 60 give S < X x: the replacement for the rounded lemma.
      tail_route_closed       the same as the negation of the tail route's requirement.
      alt_supply_above_59p5   the alt supply does not meet S <= 59.5.
      alt_affords_sixty       X 60 <= 59.50285020948403: the old pair of bounds does not close x = 60 on alt.
      old_bounds_do_not_close a radius x >= 60 exists at which the alt supply covers the demand.
      canonical_short_at_sixty the canonical supply 59.486123673272104 is below X 60.
      cells_canonical, cells_alt   every recorded turnaround cell (6 distinct radii per footing) is short of supply.
C2  Jeans wavenumber of the K(Q) dust. FLH1.lean L1c gives k_J^2 = mu^2 Q (Q + 1)/2.
      jeans_excess            k_J^2 - mu^2 = mu^2 (Q - 1)(Q + 2)/2.
      jeans_above_stiffness   Q > 1 (any positive density) gives k_J^2 > mu^2, strictly.
      jeans_equal_iff         for Q > 0, k_J^2 = mu^2 iff Q = 1: equality is the cold limit only.
C3  route C5 (the stiffness key).
      window                  NOGO1's L5 restated: nonincreasing f, stiff early, soft in galaxies force qE < qG.
      ordering_premise_needed a nonincreasing f exists with f 0 >= 8.89e6 and f 1 <= 0.77 (W1's BBN line and the
                              stricter KiDS line, per Mpc): without "early key value at least the galaxy one" the
                              conclusion of C5 fails. A logical witness only: no physical key, energy source or halo.
      four_exits_with_ordering  JCL1's J1 with C5's full premise set (H10 and the ordering O): the fourth exit is
                              (not H10) or (not H9 and not O), not (not H10).
      H10_can_be_kept         a model with H1, H3, H7 and H10 all holding in which no route applies.
-/
import Mathlib

namespace HNC1

/-- The law's enclosed charge at x r_M, in M_b (as in NOGO1.lean). -/
noncomputable def X (x : ℝ) : ℝ := (Real.sqrt (1 + 4 * x ^ 2) - 1) / 2

/-! ## C1. Supply at turnaround -/

theorem affordable_iff (x S : ℝ) (hS : 0 ≤ S) : X x ≤ S ↔ x ^ 2 ≤ S * (S + 1) := by
  unfold X
  have key : Real.sqrt (1 + 4 * x ^ 2) ≤ 2 * S + 1 ↔ x ^ 2 ≤ S * (S + 1) := by
    rw [Real.sqrt_le_iff]
    constructor
    · rintro ⟨_, h⟩
      nlinarith
    · intro h
      exact ⟨by linarith, by nlinarith⟩
  constructor
  · intro h
    exact key.mp (by linarith)
  · intro h
    have := key.mpr h
    linarith

theorem supply_wall_61 (x S : ℝ) (hx : 61 ≤ x) (hS : S ≤ 60) : S < X x := by
  unfold X
  have h2 : 2 * x < Real.sqrt (1 + 4 * x ^ 2) := by
    apply Real.lt_sqrt_of_sq_lt
    nlinarith
  linarith

theorem tail_route_closed (x S : ℝ) (hx : 61 ≤ x) (hS : S ≤ 60) : ¬ (X x ≤ S) :=
  not_le.mpr (supply_wall_61 x S hx hS)

theorem alt_supply_above_59p5 : ¬ ((59.50285020948403 : ℝ) ≤ 59.5) := by norm_num

theorem alt_affords_sixty : X 60 ≤ (59.50285020948403 : ℝ) := by
  rw [affordable_iff 60 59.50285020948403 (by norm_num)]
  norm_num

theorem old_bounds_do_not_close : ∃ x : ℝ, 60 ≤ x ∧ X x ≤ (59.50285020948403 : ℝ) :=
  ⟨60, le_refl _, alt_affords_sixty⟩

theorem canonical_short_at_sixty : (59.486123673272104 : ℝ) < X 60 := by
  by_contra hc
  have h := (affordable_iff 60 59.486123673272104 (by norm_num)).mp (not_lt.mp hc)
  norm_num at h

/-- The six distinct turnaround radii of the canonical cells (log M_b 9.4 / 10.45 / 11.5 at z 0, then at z 0.3). -/
theorem cells_canonical :
    (59.486123673272104 : ℝ) < X 232.2807905829342 ∧ (59.486123673272104 : ℝ) < X 155.24345355414064 ∧
    (59.486123673272104 : ℝ) < X 103.75601792525839 ∧ (59.486123673272104 : ℝ) < X 188.23546687459765 ∧
    (59.486123673272104 : ℝ) < X 125.8060293563325 ∧ (59.486123673272104 : ℝ) < X 84.08169451376148 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> exact supply_wall_61 _ _ (by norm_num) (by norm_num)

/-- The six distinct turnaround radii of the alt cells (same order). -/
theorem cells_alt :
    (59.50285020948403 : ℝ) < X 255.37525273322717 ∧ (59.50285020948403 : ℝ) < X 170.67849686180847 ∧
    (59.50285020948403 : ℝ) < X 114.07193523734652 ∧ (59.50285020948403 : ℝ) < X 206.9507332303236 ∧
    (59.50285020948403 : ℝ) < X 138.3142637908588 ∧ (59.50285020948403 : ℝ) < X 92.44149691759922 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> exact supply_wall_61 _ _ (by norm_num) (by norm_num)

/-! ## C2. The Jeans wavenumber -/

theorem jeans_excess (Q mu : ℝ) : mu ^ 2 * Q * (Q + 1) / 2 - mu ^ 2 = mu ^ 2 * (Q - 1) * (Q + 2) / 2 := by ring

theorem jeans_above_stiffness (Q mu : ℝ) (hQ : 1 < Q) (hmu : mu ≠ 0) : mu ^ 2 < mu ^ 2 * Q * (Q + 1) / 2 := by
  have hm : 0 < mu ^ 2 := by positivity
  have h1 : 0 < Q - 1 := by linarith
  have h2 : 0 < Q + 2 := by linarith
  have h3 : 0 < mu ^ 2 * (Q - 1) * (Q + 2) := mul_pos (mul_pos hm h1) h2
  have e := jeans_excess Q mu
  linarith

theorem jeans_equal_iff (Q mu : ℝ) (hQ : 0 < Q) (hmu : mu ≠ 0) : mu ^ 2 * Q * (Q + 1) / 2 = mu ^ 2 ↔ Q = 1 := by
  constructor
  · intro h
    have hm : 0 < mu ^ 2 := by positivity
    have h2 : 0 < Q + 2 := by linarith
    have e : mu ^ 2 * (Q + 2) * (Q - 1) = 0 := by linear_combination 2 * h
    rcases mul_eq_zero.mp e with h0 | h0
    · exact absurd h0 (ne_of_gt (mul_pos hm h2))
    · linarith
  · rintro rfl
    ring

/-! ## C3. Route C5 and the ordering of the key -/

theorem window (f : ℝ → ℝ) (hf : Antitone f) (qE qG A B : ℝ) (hAB : B < A) (hA : A ≤ f qE) (hB : f qG ≤ B) :
    qE < qG := by
  by_contra h0
  have h : qG ≤ qE := not_lt.mp h0
  have := hf h
  linarith

theorem ordering_premise_needed : ∃ f : ℝ → ℝ, Antitone f ∧ (8.89e6 : ℝ) ≤ f 0 ∧ f 1 ≤ 0.77 := by
  refine ⟨fun q => 1e7 / (1 + 2e7 * max q 0), ?_, ?_, ?_⟩
  · intro a b hab
    have h1 : max a 0 ≤ max b 0 := max_le_max hab le_rfl
    have h0 : (0 : ℝ) ≤ max a 0 := le_max_right a 0
    have h2 : (0 : ℝ) < 1 + 2e7 * max a 0 := by nlinarith
    have h3 : 1 + 2e7 * max a 0 ≤ 1 + 2e7 * max b 0 := by nlinarith
    show (1e7 : ℝ) / (1 + 2e7 * max b 0) ≤ 1e7 / (1 + 2e7 * max a 0)
    exact div_le_div_of_nonneg_left (by norm_num) h2 h3
  · have h : max (0 : ℝ) 0 = 0 := max_self 0
    show (8.89e6 : ℝ) ≤ 1e7 / (1 + 2e7 * max 0 0)
    rw [h]
    norm_num
  · have h : max (1 : ℝ) 0 = 1 := max_eq_left (by norm_num)
    show (1e7 : ℝ) / (1 + 2e7 * max 1 0) ≤ 0.77
    rw [h]
    norm_num

theorem four_exits_with_ordering (H1 H3 H4 H5 H6 H7 H8 H9 H10 H12 O : Prop) (k1 : H1) (k3 : H3) (k7 : H7)
    (noC1 : ¬ (H1 ∧ H3 ∧ H5 ∧ H12)) (noC2 : ¬ (H1 ∧ H4 ∧ H6 ∧ H7)) (noC3 : ¬ H8)
    (noC4 : ¬ (H1 ∧ H3 ∧ H9 ∧ H10)) (noC5 : ¬ (H10 ∧ O)) :
    (¬ H5 ∨ ¬ H12) ∧ (¬ H4 ∨ ¬ H6) ∧ ¬ H8 ∧ (¬ H10 ∨ (¬ H9 ∧ ¬ O)) := by
  refine ⟨?_, ?_, noC3, ?_⟩
  · by_cases h5 : H5
    · exact Or.inr (fun h12 => noC1 ⟨k1, k3, h5, h12⟩)
    · exact Or.inl h5
  · by_cases h4 : H4
    · exact Or.inr (fun h6 => noC2 ⟨k1, h4, h6, k7⟩)
    · exact Or.inl h4
  · by_cases h10 : H10
    · exact Or.inr ⟨fun h9 => noC4 ⟨k1, k3, h9, h10⟩, fun o => noC5 ⟨h10, o⟩⟩
    · exact Or.inl h10

theorem H10_can_be_kept :
    ∃ H1 H3 H4 H5 H6 H7 H8 H9 H10 H12 O : Prop,
      H1 ∧ H3 ∧ H7 ∧ H10 ∧ ¬ (H1 ∧ H3 ∧ H5 ∧ H12) ∧ ¬ (H1 ∧ H4 ∧ H6 ∧ H7) ∧ ¬ H8 ∧
        ¬ (H1 ∧ H3 ∧ H9 ∧ H10) ∧ ¬ (H10 ∧ O) :=
  ⟨True, True, False, False, True, True, False, False, True, True, False,
    trivial, trivial, trivial, trivial, fun h => h.2.2.1, fun h => h.2.1, not_false, fun h => h.2.2.1, fun h => h.2⟩

end HNC1

#print axioms HNC1.affordable_iff
#print axioms HNC1.supply_wall_61
#print axioms HNC1.alt_affords_sixty
#print axioms HNC1.canonical_short_at_sixty
#print axioms HNC1.cells_canonical
#print axioms HNC1.cells_alt
#print axioms HNC1.jeans_equal_iff
#print axioms HNC1.ordering_premise_needed
#print axioms HNC1.four_exits_with_ordering
#print axioms HNC1.H10_can_be_kept
