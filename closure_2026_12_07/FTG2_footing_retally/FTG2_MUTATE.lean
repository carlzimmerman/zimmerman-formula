/- FTG2 MUTATE: claims the final word is W.level on the same integers (mutant pass mark ignored). Must FAIL. -/
namespace FTG2_MUTATE
inductive W | can | alt | level | noword deriving DecidableEq
def word (tot : Int) (nc na : Nat) : W :=
  if tot ≤ -9000 ∧ nc ≥ 3 then W.can else if tot ≥ 9000 ∧ na ≥ 3 then W.alt else W.level
def T : Int := -1097 + 2732 + -1419 + 318 + -422
def MT : Int := 1097 + -2732 + 1916 + -318 + 422
def mutant_pass : Bool := (word T 3 2 != word MT 2 3 && word T 3 2 != W.level) || decide (T * MT < 0)
def final : W := if mutant_pass then word T 3 2 else W.noword
theorem the_word : final = W.level := by decide
end FTG2_MUTATE
