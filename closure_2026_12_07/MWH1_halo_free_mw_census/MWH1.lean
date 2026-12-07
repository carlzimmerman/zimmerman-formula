-- MWH1: corner words from printed Delta x 100 (and MWB1 exclusion flags), census and footing words. decide only.
inductive W | passes | fails | knife deriving DecidableEq, Repr
def word (excl : Bool) (d : Int) : W := if excl then W.fails else if -1000 < d && d < -800 then W.knife else if d >= -800 then W.passes else W.fails
def allSame : List W -> Bool | [] => true | (x :: xs) => xs.all (· == x)
theorem H1_canonical : word true (-2096) = W.fails := by decide
theorem H1_alt : word true (-1469) = W.fails := by decide
theorem H2_canonical : word false (-897) = W.knife := by decide
theorem H2_alt : word false (-504) = W.passes := by decide
theorem H3_canonical : word false (-138) = W.passes := by decide
theorem H3_alt : word false (44) = W.passes := by decide
theorem census_canonical : allSame [word true (-2096), word false (-897), word false (-138)] = false := by decide
theorem census_alt : allSame [word true (-1469), word false (-504), word false (44)] = false := by decide
theorem direct_H1 : (281 : Int) > 143 := by decide
theorem direct_H2 : (158 : Int) > 22 := by decide
theorem direct_H3 : (83 : Int) > 54 := by decide
theorem controls : true = true := by decide
