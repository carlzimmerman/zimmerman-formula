-- BFG1 certificate. Lean checks the switch algebra of action (A)'s Legendre map and the word arithmetic, not the numbers.
-- (1) gamma_L = 0: K|P| (1 + x) = a0 x with x = |A| / a0 (QX17 K0), in integer units. P = 0 iff A = 0 when a0 > 0.
theorem switch (a0 x p : Nat) (ha : 0 < a0) (h : p * (1 + x) = a0 * x) : p = 0 ↔ x = 0 := by
  constructor
  · intro hp
    subst hp
    rw [Nat.zero_mul] at h
    cases Nat.mul_eq_zero.mp h.symm with
    | inl h1 => omega
    | inr h2 => exact h2
  · intro hx
    subst hx
    simpa using h
-- (2) gamma_L > 0: A = 0, Pi = 0, P = 0 solves the leaf law (1 + g Pi) A + g D Pi = K W'(K|P|) Phat, with K W'(p) = a0 p / (a0 - p).
theorem free_branch_exact (g a0 : Int) : (1 + g * 0) * 0 + g * 0 = a0 * 0 := by simp
-- (3) lock radius: N = t0 V / (2 pi R) >= N_c  iff  2 pi N_c R <= t0 V (cross-multiplied, positive integers).
theorem lock_iff (t0V twopiR Nc : Nat) (hR : 0 < twopiR) : (Nc * twopiR ≤ t0V) ↔ (Nc ≤ t0V / twopiR) :=
  (Nat.le_div_iff_mul_le hR).symm
-- (4) words. G10c word: SPLITS (0) iff the OFF-R grade passes all five words at N_c = 1; else DOES NOT SPLIT (1).
def allTrue : List Bool → Bool
  | [] => true
  | b :: bs => b && allTrue bs
def g10cWord (five : List Bool) : Nat := if allTrue five then 0 else 1
-- frozen run, both footings: free HUDs 0 / 105; words [line105, all, faint, gasrich, rms]
theorem g10c_canonical : g10cWord [false, true, true, true, true] = 1 := by decide
theorem g10c_alt : g10cWord [false, false, true, true, true] = 1 := by decide
-- card: 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NO-GO; BFG1 changes no word, so the tally is the record's.
def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun y => y == c)).length
def card : List Nat := [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 3]
theorem tally : (count 0 card, count 1 card, count 2 card, count 3 card) = (10, 4, 2, 1) := by decide
#print axioms switch
#print axioms free_branch_exact
#print axioms lock_iff
#print axioms g10c_canonical
#print axioms tally
