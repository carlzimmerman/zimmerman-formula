-- FMX1 tally (frozen FM v5b; x 1000 dex; p x 10000; decidable). Numbers from fmx1_k2_v5b.out, fmx1_k1_v5b.out, fmx1_grade.out.
inductive Word | stands | artefact | undecided | notEvaluable deriving DecidableEq, Repr
def ctrls (k2med k2worst : Nat) (k1lOk k1lN : Nat) (absB cover : Nat) (k1vOk k1vN : Nat) (vDev : Nat) : Bool :=
  k2med <= 50 && k2worst <= 100 && 4 * k1lOk >= 3 * k1lN && absB <= 100 && 450 <= cover && cover <= 950
    && 4 * k1vOk >= 3 * k1vN && vDev <= 150
def word (n : Nat) (ctrl moved : Bool) (p10k : Nat) (mMinusB : Int) : Word :=
  if n < 5 || !ctrl || !moved then Word.notEvaluable
  else if p10k < 100 && mMinusB < -100 then Word.stands
  else if p10k >= 500 then Word.artefact else Word.undecided
def lines (n : Nat) (p10k : Nat) (mMinusB : Int) : Word := word n true true p10k mMinusB
-- v5b controls: K2 median 0.028, worst DDO 87 0.105; K1L 43/44, |B| 0.072, coverage 0.70; K1V 22/22, |(-0.611) - (-0.60)| = 0.011
theorem K2_DDO87_over_line : (105 <= 100) = false := by decide
theorem K2_median_within : (28 <= 50) = true := by decide
theorem controls_fail : ctrls 28 105 43 44 72 698 22 22 11 = false := by decide
theorem controls_would_pass_without_DDO87 : ctrls 28 32 43 44 72 698 22 22 11 = true := by decide
theorem v5a_K2_fails : (95 <= 50) = false := by decide
theorem MUTATE_a_K1L_fails : (408 <= 100) = false := by decide
theorem MUTATE_b_moves_can : (1060 - 580 > 100) = true := by decide
theorem MUTATE_b_moves_alt : (1100 - 619 > 100) = true := by decide
theorem word_canonical : word 11 false true 0 (-652) = Word.notEvaluable := by decide
theorem word_alt : word 11 false true 0 (-652) = Word.notEvaluable := by decide
theorem lines_canonical : lines 11 0 (-652) = Word.stands := by decide
theorem lines_alt : lines 11 0 (-652) = Word.stands := by decide
theorem paired_shift_toward_law : (174 > 0) = true := by decide
theorem still_below_line_can : (-580 < -100) = true := by decide
