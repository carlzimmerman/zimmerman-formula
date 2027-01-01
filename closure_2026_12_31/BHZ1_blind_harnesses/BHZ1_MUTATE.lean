/- BHZ1 MUTATE (must fail): gate13 maps NOT FALSIFIED to FAILS. BHZ1: the three outcome-to-word maps of the blind harnesses (FROZEN_CRITERIA.md sections 1-3), as finite decidable
   tables, and the known answers of the mocks at the level of words. No Mathlib needed; every theorem is by `decide`.
   kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing. -/

namespace BHZ1

/-! ## H11: G11a, cell D11a-S (PRX1 addendum A3) -/

inductive V | pass | fail | split deriving DecidableEq, Repr          -- LIP1's word for one node variant
inductive W | passes | fails | cbd | ne deriving DecidableEq, Repr       -- PASSES / FAILS / CANNOT BE DECIDED / NOT EVALUABLE
inductive LL | bothPass | lcdmOnly | formBOnly | sharedFail | cbd | ne deriving DecidableEq, Repr

/-- form B over the three variants c, m, p: PASSES only if all pass, FAILS only if all fail -/
def formB (c m p : V) : W :=
  if c = .pass ∧ m = .pass ∧ p = .pass then .passes
  else if c = .fail ∧ m = .fail ∧ p = .fail then .fails else .cbd

/-- LCDM has one reading; SPLIT reads CANNOT BE DECIDED -/
def lcdm : V → W | .pass => .passes | .fail => .fails | .split => .cbd

/-- like for like, PRX1 section 6 (c); any CANNOT BE DECIDED gives CANNOT BE DECIDED (the LCDM side of that is this lane's reading) -/
def lfl11 : W → W → LL
  | .passes, .passes => .bothPass | .passes, .fails => .lcdmOnly
  | .fails, .passes => .formBOnly | .fails, .fails => .sharedFail
  | .ne, _ => .ne | _, .ne => .ne | _, _ => .cbd

/-- a failed control or arrival check turns every word into NOT EVALUABLE -/
def gate (ok : Bool) (w : W) : W := if ok then w else .ne

theorem h11_all_pass : formB .pass .pass .pass = .passes := by decide
theorem h11_all_fail : formB .fail .fail .fail = .fails := by decide
theorem h11_one_split : formB .pass .split .pass = .cbd := by decide
theorem h11_mixed : formB .pass .fail .fail = .cbd := by decide
theorem h11_lfl_shared : lfl11 (formB .fail .fail .fail) (lcdm .fail) = .sharedFail := by decide
theorem h11_lfl_lcdm_split : lfl11 (formB .fail .fail .fail) (lcdm .split) = .cbd := by decide
theorem h11_control_fails : gate false (formB .pass .pass .pass) = .ne := by decide
/-- a split word in any one variant can never give PASSES or FAILS -/
theorem h11_split_never_decides (a b : V) : formB .split a b = .cbd ∧ formB a .split b = .cbd ∧ formB a b .split = .cbd := by
  cases a <;> cases b <;> decide

/-! ## H12: G12 (decision (b) of 21 December and the density row of 26 December) -/

inductive Vote | against | notAgainst | none deriving DecidableEq, Repr
inductive G12W | fails | passes | notDecided deriving DecidableEq, Repr

def castV (vs : List Vote) : List Vote := vs.filter (· ≠ .none)
def rowAgainst (vs : List Vote) : Bool := (castV vs).length > 0 ∧ (castV vs).all (· = .against)
def anyAgainst (vs : List Vote) : Bool := (castV vs).any (· = .against)

/-- rows: speed rows (each a list of votes), the whole-curve row, and the density row (votes against or not, never for) -/
def g12 (speed : List (List Vote)) (wc : List Vote) (dens : List Vote) : G12W :=
  if speed.any rowAgainst ∨ rowAgainst wc ∨ rowAgainst dens then .fails
  else if (castV wc).length > 0 ∧ ¬ (speed.any anyAgainst ∨ anyAgainst wc ∨ anyAgainst dens) then .passes
  else .notDecided

-- today, canonical: the density alone is against; 20 kpc splits (Monari against, Dillamore not)
theorem h12_today_canonical : g12 [[.against, .notAgainst]] [] [.against] = .fails := by decide
-- today, alt: the mass inside 50 kpc (three cuts, all against)
theorem h12_today_alt : g12 [[.against, .against, .against]] [] [.notAgainst] = .fails := by decide
theorem h12_M1_alone : g12 [] [.notAgainst] [] = .passes := by decide
theorem h12_M2_alone : g12 [] [.against] [] = .fails := by decide
theorem h12_M3_alone : g12 [] [.none] [] = .notDecided := by decide
theorem h12_M4_canonical : g12 [[.against, .notAgainst]] [.notAgainst] [.against, .notAgainst] = .notDecided := by decide
theorem h12_M5 : g12 [] [] [.notAgainst] = .notDecided := by decide
theorem h12_S1_ours : g12 [] [.none] [] = .notDecided := by decide
/-- a density can never make a pass on its own, whatever its votes -/
theorem h12_density_never_for (d : List Vote) : g12 [] [] d ≠ .passes := by
  unfold g12; simp [castV]; split <;> simp

/-! ## H13: G13a under rule 5 as written (one-sided) -/

inductive B13 | fails | notFalsified | ne deriving DecidableEq, Repr
inductive G13 | fails | notDecided | ne deriving DecidableEq, Repr
inductive L13 | passes | fails | cbd deriving DecidableEq, Repr
inductive LL13 | sharedFail | formBOnly | cbd | oneSideND | sharedND | todayCBD deriving DecidableEq, Repr

/-- form B: FAILS if either h cell is below the floor by more than 2 sigma (z1, z2 are "Z < -2" flags) -/
def formB13 (below1 below2 : Bool) : B13 := if below1 ∨ below2 then .fails else .notFalsified
def gate13 : B13 → G13 | .fails => .fails | .notFalsified => .fails | .ne => .ne
/-- LCDM: three readings (central, low, high), each "inside |Z| <= 2 in both cells" -/
def lcdm13 (a b c : Bool) : L13 := if a ∧ b ∧ c then .passes else if ¬a ∧ ¬b ∧ ¬c then .fails else .cbd
def lfl13 (haveL : Bool) (b : B13) (l : L13) : LL13 :=
  if ¬ haveL then .todayCBD else
  match b, l with
  | .fails, .fails => .sharedFail | .fails, .passes => .formBOnly | .fails, .cbd => .cbd
  | _, .cbd => .sharedND | _, _ => .oneSideND

theorem h13_floor : gate13 (formB13 false false) = .notDecided := by decide
theorem h13_below : gate13 (formB13 true true) = .fails := by decide
theorem h13_one_cell : gate13 (formB13 false true) = .fails := by decide
/-- no outcome of the one-sided reading is a pass: the gate word is FAILS or NOT DECIDED -/
theorem h13_never_pass (x y : Bool) : gate13 (formB13 x y) = .fails ∨ gate13 (formB13 x y) = .notDecided := by
  cases x <;> cases y <;> decide
theorem h13_today : lfl13 false (formB13 false false) (lcdm13 false true true) = .todayCBD := by decide
theorem h13_lfl_fb_only : lfl13 true (formB13 true false) (lcdm13 true true true) = .formBOnly := by decide
theorem h13_lfl_one_side : lfl13 true (formB13 false false) (lcdm13 false false false) = .oneSideND := by decide

end BHZ1

#print axioms BHZ1.h11_split_never_decides
#print axioms BHZ1.h12_density_never_for
#print axioms BHZ1.h13_never_pass
#print axioms BHZ1.h12_today_canonical
