/-
GTL4_PROPOSED: conditional theorems on lines the record did NOT freeze. NEVER COUNTED AS A CERTIFICATE.
Each line below is labelled PROPOSED; the owner adopts or declines it by his own dated decision. Until then these
theorems say only "if this line were the frozen one, the quoted numbers would give this word".
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
import Mathlib

namespace GTL4_PROPOSED

inductive Mark | indep | holds | notRecomputed
  deriving DecidableEq, Repr

def soleNR (rs : List Mark) : Bool := rs.all (fun m => m == Mark.notRecomputed)

/-- PROPOSED P1 (FBR1 AMENDMENT A3, line 16, clause 1): read "every result that shuts a door" as "every door is shut by
at least one result marked INDEPENDENT or HOLDS AT P9 BY CHECK". -/
def clause1P1 (doors : List (List Mark)) : Bool := doors.all (fun rs => rs.any (fun m => m != Mark.notRecomputed))

inductive A3Word | failsAtP9Too | reopened | neither
  deriving DecidableEq, Repr

def a3P1 (doors : List (List Mark)) : A3Word :=
  if clause1P1 doors && !(doors.any soleNR) then A3Word.failsAtP9Too
  else if doors.any soleNR then A3Word.reopened else A3Word.neither

def doorsP9 : List (List Mark) := [[Mark.notRecomputed, Mark.holds], [Mark.indep, Mark.indep]]

/-- Under PROPOSED P1, G0B_AT_P9.md's doors give FAILS AT P9 TOO. -/
theorem P1_G0b_A3 : a3P1 doorsP9 = A3Word.failsAtP9Too := by decide

/-- PROPOSED P2 (FBR1 A3, the mark HOLDS AT P9 BY CHECK, which names no tolerance): the check holds when
|k_c / mu_K - 1| <= 1e-3. Canonical (38.59 against 38.6) and alt (35.10 against 35.1) both meet it. -/
theorem P2_G0b_check :
    |(/- fact g0b.r2.c.kc -/ (3859 / 10 ^ 2 : ℚ)) / (/- fact g0b.r2.c.mu -/ (386 / 10 ^ 1 : ℚ)) - 1| ≤ 1 / 1000 ∧
    |(/- fact g0b.r2.a.kc -/ (3510 / 10 ^ 2 : ℚ)) / (/- fact g0b.r2.a.mu -/ (351 / 10 ^ 1 : ℚ)) - 1| ≤ 1 / 1000 := by
  norm_num [abs_le]

end GTL4_PROPOSED

#print axioms GTL4_PROPOSED.P1_G0b_A3
#print axioms GTL4_PROPOSED.P2_G0b_check
