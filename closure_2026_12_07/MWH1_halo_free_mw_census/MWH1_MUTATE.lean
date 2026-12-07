-- MWH1: corner words from printed Delta x 100 (and MWB1 exclusion flags), census and footing words. decide only.
inductive W | passes | fails | knife deriving DecidableEq, Repr
def word (excl : Bool) (d : Int) : W := if excl then W.fails else if -1000 < d && d < -800 then W.knife else if d >= -800 then W.passes else W.fails
def allSame : List W -> Bool | [] => true | (x :: xs) => xs.all (· == x)
-- MUTATE: claims corner H1 canonical PASSES
theorem mutate : word true (-2096) = W.passes := by decide
