import Mathlib.Tactic
/-! MGR1 FALSE TWIN: every statement below is wrong and must fail. The gate's word rules on the values read; chi-squared and km/s in thousandths, p in units of 1e-4. Certifies the arithmetic of the rules, not the data or the physics.
Labels: 0 excluded, 1 form B preferred, 2 predicted halo preferred, 3 level or not diagnostic. kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
set_option maxRecDepth 20000
namespace MGR1
/-- LFL1's label: both excluded below p = 0.0027, else a preference needs a gap of 9. -/
def lab (pF pL : Nat) (d : Int) : Nat := if pF < 27 ∧ pL < 27 then 0 else if d ≥ 9000 then 1 else if d ≤ -9000 then 2 else 3
/-- The label all analyses share; none if they differ (analysis dependent). -/
def common : List Nat → Option Nat
  | [] => none
  | a :: t => if t.all (· == a) then some a else none
/-- The gate's letter: no row's common label is excluded or predicted halo preferred. -/
def passes (rows : List (List Nat)) : Bool := rows.all (fun r => common r != some 0 && common r != some 2)
def canFail (l : List Int) : Bool := l.any (fun d => decide (d ≤ -9000))
/-- 0 FAILS, 1 PASSES BY THE LETTER ONLY, 2 PASSES. -/
def lane (t1 t3 : Bool) : Nat := if t1 then (if t3 then 2 else 1) else 0
def fragile (w : Nat) (l : List Nat) : Bool := l.any (· != w)

theorem t1_canonical_whole_curve_level : lab 4121 6881 (-6106) = 2 := by decide
theorem t1_canonical_word : passes [[3], [3], [3], [3, 0, 3], [3, 3, 3], [3], [3, 3, 3], [3, 2, 3]] = false := by decide
theorem t2_canonical : canFail [-1396, -721, -910, -1970] = true := by decide
theorem t3_canonical : [-4650, -4511, -4277, -4124].any (fun d => lab 1431 3554 d == 2) = true := by decide
theorem lane_canonical : lane true true = 2 ∧ fragile 2 [lane true true, lane true true, lane true true, lane true true, lane true true, lane true true, lane false true, lane true true, lane true true, lane true true, lane true true, lane true true, lane true true, lane true true] = false := by decide
theorem t1_alt_whole_curve_level : lab 7720 6881 (2025) = 2 := by decide
theorem t1_alt_word : passes [[3], [3], [3], [3, 3, 3], [3, 3, 3], [3], [3, 3, 3], [3, 3, 3]] = false := by decide
theorem t2_alt : canFail [-4250, -1945, -777, -350] = true := by decide
theorem t3_alt : [-955, -887, -772, -696].any (fun d => lab 3007 3554 d == 2) = true := by decide
theorem lane_alt : lane true true = 2 ∧ fragile 2 [lane true true, lane true true, lane true true, lane true true, lane true true, lane true true, lane false true, lane true true, lane true true, lane true true, lane true true, lane true true, lane true true, lane true true] = false := by decide
theorem a_level_curve_blocks_every_fail (l : List Nat) : common (3 :: l) = some 2 := by simp only [common]; split <;> simp
theorem no_model_follows_the_step : [9760, 11011, 12207, 9061, 10273, 11431, 11925, 13331, 14652, 11298, 12713, 14041, 10748, 12170, 13505, 10114, 11545, 12887, 10199, 10485, 10871].any (fun x => decide (x ≤ 2 * 1284)) = true := by decide
end MGR1
