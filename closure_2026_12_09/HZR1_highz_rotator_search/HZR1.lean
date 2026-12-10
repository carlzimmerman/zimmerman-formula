-- HZR1 bookkeeping. Lean checks the word arithmetic, not the numbers.
-- word: 0 GATE CLEARED, 1 STILL DATA-GATED, 2 NOT EVALUABLE
def word (controlsOk : Bool) (nV2 : Nat) : Nat := if !controlsOk then 2 else if nV2 ≥ 3 then 0 else 1
-- per-candidate v2 gate results (1 pass, 0 fail), in hzr1.out order: Az9, CSWA13, ALPINE-CRISTAL, HZ10, JADES stacks, MSA-3D, MUSE-DARK II, OLAS M0717
def v2 : List Nat := [0, 0, 0, 0, 0, 0, 0, 0]
theorem n_candidates : v2.length = 8 := by decide
theorem n_pass : v2.sum = 0 := by decide
theorem w : word true v2.sum = 1 := by decide
