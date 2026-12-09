import Mathlib

/-!
# NOGO2_MUTATE — the false twin

Two planted false statements. This file MUST fail to compile (exit 1). If it compiles, the
certificate in `NOGO2.lean` is not biting and its word is void.

  * `two_transition_MUTANT` — claims the frozen anchor pattern `1,1,0,1,0` has at most two
    transitions. It has three.
  * `ledger_all_two_MUTANT` — claims every recorded family holds exactly two of {T, M, R}.
    Five of the six hold one or zero.

Run:  cd fable_independent_2026/lean_2026 && lake env lean <abs path>/NOGO2_MUTATE.lean
Expected: exit 1, with "decide proved the proposition to be false".
-/

namespace NOGO2

def ntransM : List Bool → Nat
  | [] => 0
  | [_] => 0
  | a :: b :: t => (if a = b then 0 else 1) + ntransM (b :: t)

def patM (s : Fin 5 → Bool) : List Bool := [s 0, s 1, s 2, s 3, s 4]

def ntrM (s : Fin 5 → Bool) : Nat := ntransM (patM s)

def reqPM : Fin 5 → Bool := fun i => ![true, true, false, true, false] i

def ledgerM : List (Bool × Bool × Bool) :=
  [(true, false, true), (false, false, true), (false, false, true),
   (false, false, false), (false, false, false), (false, true, false)]

def cntM (t : Bool × Bool × Bool) : Nat :=
  (if t.1 then 1 else 0) + (if t.2.1 then 1 else 0) + (if t.2.2 then 1 else 0)

/-- MUTANT: false. The required pattern has three transitions, not two. -/
theorem two_transition_MUTANT : ntrM reqPM ≤ 2 := by decide

/-- MUTANT: false. Only one recorded family holds two of the three. -/
theorem ledger_all_two_MUTANT : ledgerM.all (fun t => cntM t = 2) = true := by decide

end NOGO2
