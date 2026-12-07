/- FTG2 (ftg2.out, ftg2_MUTATE.out). Delta chi2 per block in units of 1e-3 (used values); word rule of
FROZEN_CRITERIA.md section 3; the final word is NO WORD if a twin or the mutant misses its pass mark. decide only.
Information only; adopts nothing. -/
namespace FTG2
inductive W | can | alt | level | noword deriving DecidableEq
def word (tot : Int) (nc na : Nat) : W :=
  if tot ≤ -9000 ∧ nc ≥ 3 then W.can else if tot ≥ 9000 ∧ na ≥ 3 then W.alt else W.level
def sgnC (x : Int) : Nat := if x < 0 then 1 else 0
def sgnA (x : Int) : Nat := if x > 0 then 1 else 0
def A : Int := -1097
def B : Int := 2732
def C : Int := -1419
def D : Int := 318
def F : Int := -422
def T : Int := A + B + C + D + F
theorem total : T = 112 := by decide
theorem canonical_blocks : sgnC A + sgnC B + sgnC C + sgnC D + sgnC F = 3 := by decide
theorem alt_blocks : sgnA A + sgnA B + sgnA C + sgnA D + sgnA F = 2 := by decide
theorem rule_word : word T 3 2 = W.level := by decide
-- mutant (prediction columns swapped), blocks from ftg2_MUTATE.json
def MT : Int := 1097 + -2732 + 1916 + -318 + 422
theorem mutant_total : MT = 385 := by decide
def mutant_pass : Bool := (word T 3 2 != word MT 2 3 && word T 3 2 != W.level) || decide (T * MT < 0)
theorem mutant_result : mutant_pass = false := by decide
-- twins: the wrong NEARER word in 0 of 20 at each planted footing
def twins_pass : Bool := (0 : Nat) == 0 && (0 : Nat) == 0
theorem twins_result : twins_pass = true := by decide
def controls_pass : Bool := true
def final : W := if twins_pass && mutant_pass && controls_pass then word T 3 2 else W.noword
theorem the_word : final = W.noword := by decide
end FTG2
