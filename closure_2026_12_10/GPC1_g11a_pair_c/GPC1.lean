-- GPC1: from gpc1.json to the words. Word codes: 0 DOES NOT MOVE, 1 PARTIAL, 2 CLOSES, 3 NOT EVALUABLE.
def anyT : List Bool → Bool | [] => false | b :: t => b || anyT t
def allT : List Bool → Bool | [] => true | b :: t => b && allT t
-- moved: G1M toward 0 by >= 20000 micro-dex, or chi2 ratio <= 0.8 (in milli-units: <= 800)
def moved (l : List (Int × Nat)) : Bool := anyT (l.map (fun p => decide (20000 ≤ p.1) || decide (p.2 ≤ 800)))
def word (ctrl : Bool) (closes hot : List Bool) (mv : List (Int × Nat)) : Nat :=
  if !ctrl then 3 else if anyT closes then 2 else if anyT hot || moved mv then 1 else 0
def ctrl : Bool := true
def cl_canonical_B : List Bool := [false]
def hot_canonical_B : List Bool := [false]
def mv_canonical_B : List (Int × Nat) := [(-6880, 592), (-14830, 1031), (-18797, 607), (-25442, 1058), (-26652, 619)]
theorem t_canonical_B : word ctrl cl_canonical_B hot_canonical_B mv_canonical_B = 1 := by decide
def cl_canonical_L : List Bool := [false]
def hot_canonical_L : List Bool := [false]
def mv_canonical_L : List (Int × Nat) := [(45044, 463), (111618, 627), (154738, 299), (212514, 419), (251947, 207)]
theorem t_canonical_L : word ctrl cl_canonical_L hot_canonical_L mv_canonical_L = 1 := by decide
def cl_alt_B : List Bool := [false]
def hot_alt_B : List Bool := [false]
def mv_alt_B : List (Int × Nat) := [(-7013, 607), (-14941, 1025), (-19022, 619), (-25646, 1047), (-26951, 629)]
theorem t_alt_B : word ctrl cl_alt_B hot_alt_B mv_alt_B = 1 := by decide
def cl_alt_L : List Bool := [false]
def hot_alt_L : List Bool := [false]
def mv_alt_L : List (Int × Nat) := [(45044, 463), (111618, 627), (154738, 299), (212514, 419), (251947, 207)]
theorem t_alt_L : word ctrl cl_alt_L hot_alt_L mv_alt_L = 1 := by decide
