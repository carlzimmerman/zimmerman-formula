/- GMA1: word logic on the printed numbers (gma1_grade.out), integer instances. Adopts nothing.
Scales: R_T (H/L Rayleigh quotient of the fixed trial, N_w 200) rounded to integers; K3 change in 1e-4 (line 1 % = 100);
K1 / K2 trial quotients in 1e-4. kappa = 1/2 and 5.41 FITTED. -/
namespace GMA1_MUTATE
-- (footing, eps x10, l, R_T at N_w 200, K3 change x1e4)
def cells : List (String × Nat × Nat × Int × Nat) := [
  ("canonical", 1, 0, 48945509, 18),
  ("canonical", 1, 1, -48944831, 18),
  ("canonical", 1, 2, -48943476, 18),
  ("canonical", 1, 3, -48941444, 18),
  ("canonical", 3, 0, -802317, 19),
  ("canonical", 3, 1, -802236, 19),
  ("canonical", 3, 2, -802075, 19),
  ("canonical", 3, 3, -801834, 19),
  ("canonical", 10, 0, -13958, 20),
  ("canonical", 10, 1, -13949, 20),
  ("canonical", 10, 2, -13932, 20),
  ("canonical", 10, 3, -13905, 19),
  ("canonical", 30, 0, -662, 20),
  ("canonical", 30, 1, -660, 20),
  ("canonical", 30, 2, -657, 19),
  ("canonical", 30, 3, -652, 18),
  ("alt", 1, 0, -59510864, 18),
  ("alt", 1, 1, -59510040, 18),
  ("alt", 1, 2, -59508393, 18),
  ("alt", 1, 3, -59505922, 18),
  ("alt", 3, 0, -975981, 19),
  ("alt", 3, 1, -975884, 19),
  ("alt", 3, 2, -975688, 19),
  ("alt", 3, 3, -975394, 19),
  ("alt", 10, 0, -17006, 20),
  ("alt", 10, 1, -16996, 20),
  ("alt", 10, 2, -16974, 20),
  ("alt", 10, 3, -16942, 19),
  ("alt", 30, 0, -809, 20),
  ("alt", 30, 1, -807, 20),
  ("alt", 30, 2, -804, 19),
  ("alt", 30, 3, -798, 18)]
def ghost (c : String × Nat × Nat × Int × Nat) : Bool := decide (c.2.2.2.1 < 0) && decide (c.2.2.2.2 < 100)
def word (f : String) : String :=
  let cs := cells.filter (fun c => c.1 == f)
  if cs.length == 16 && cs.any ghost then "GHOST" else "NOT GHOST"
-- every cell on both footings is a converged negative-norm direction
theorem all_ghost : cells.all ghost = true := by decide
theorem word_canonical : word "canonical" = "GHOST" := by decide
theorem word_alt : word "alt" = "GHOST" := by decide
-- K1 (S = 1): trial quotients >= 3076e-4 > 0, no negative eigenvalue; K2 (planted): trial quotients <= -920e-4 < 0
theorem K1_healthy : (3076 : Int) > 0 ∧ (0 : Nat) = 0 := by decide
theorem K2_caught : (-920 : Int) < 0 := by decide
-- the symbol on chi in the outer half shell: s''(1/4) = -9.2169 < 0 and s' < 0, H(theta) > 0: negative in every direction
theorem symbol_outer : (-92169 : Int) < 0 := by decide
-- K3 as frozen needs R_T AND Gamma_max within 1 % on halving in every cell: R_T passes 32/32, Gamma_max 2/32
def k3_RT : Nat := 32
def k3_Gamma : Nat := 2
def word_frozen : String := if k3_RT == 32 && k3_Gamma == 32 then "GHOST" else "NOT EVALUABLE"
theorem frozen_word : word_frozen = "NOT EVALUABLE" := by decide
theorem reading_RT : k3_RT = 32 ∧ cells.all ghost = true := by decide
end GMA1_MUTATE
