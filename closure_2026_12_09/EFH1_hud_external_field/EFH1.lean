-- EFH1: external-field bound and grade on the HUD deficit (G10c). Values x 1000 (dex, a0 units, fractions).
inductive S0W | noBound | room deriving DecidableEq, Repr
inductive W | closes | moves | no deriving DecidableEq, Repr
-- step 0: NO (bound) iff median x_need > 3 x p95(B) AND reachable fraction at max(B) < 0.5
def s0word (xneed p95B fracAtMax : Int) : S0W := if xneed > 3 * p95B && fracAtMax < 500 then S0W.noBound else S0W.room
-- step 2: CLOSES iff HUD median >= -0.10 and G10a passes; MOVES iff shift >= +0.10 and G10a passes; else NO
def word (hud shift : Int) (g10a : Bool) : W :=
  if hud >= -100 && g10a then W.closes else if shift >= 100 && g10a then W.moves else W.no
def g10aPass (rms umed : Int) : Bool := rms <= 66 && 500 <= umed && umed <= 800
theorem step0_canonical : s0word 507 235 440 = S0W.room := by decide
theorem step0_alt : s0word 509 212 407 = S0W.room := by decide
theorem g10a_canonical_A : g10aPass 56 580 = true := by decide
theorem word_canonical_A : word (-506) (0) true = W.no := by decide
theorem g10a_canonical_B : g10aPass 55 580 = true := by decide
theorem word_canonical_B : word (-483) (23) true = W.no := by decide
theorem g10a_alt_A : g10aPass 56 520 = true := by decide
theorem word_alt_A : word (-545) (0) true = W.no := by decide
theorem g10a_alt_B : g10aPass 54 520 = true := by decide
theorem word_alt_B : word (-521) (24) true = W.no := by decide
