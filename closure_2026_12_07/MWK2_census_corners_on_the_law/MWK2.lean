/- MWK2 G12 corner words (mwk2.json, SB1 curve, band convention), Delta = chi2_halo_best - chi2_formB in units of 0.01.
   MWH1 criteria 3.1: FAILS if an MWB1 row is EXCLUDED; ON THE KNIFE EDGE if -10 < Delta < -8; PASSES if Delta >= -8;
   else FAILS. 'law' = form B's own nu = 1/2 + sqrt(1/4 + 1/y); 'mono' = CFG553's nu_mono. Written by mwk2_lean.py
   after every word from the rounded integers matched the JSON. decide only. Adopts nothing. -/
namespace MWK2

inductive W where | passes | fails | knife deriving DecidableEq, Repr

def word (excl : Bool) (d : Int) : W :=
  if excl then W.fails else if -1000 < d && d < -800 then W.knife else if d >= -800 then W.passes else W.fails

/-- the census brackets the flip when the three corners do not all agree -/
def brackets (a b c : W) : Bool := !(a = b && b = c)

theorem law_canonical_H1 : word true (-1805 : Int) = W.fails := by decide
theorem law_canonical_H2 : word false (-801 : Int) = W.knife := by decide
theorem law_canonical_H3 : word false (-166 : Int) = W.passes := by decide
theorem law_alt_H1 : word true (-1195 : Int) = W.fails := by decide
theorem law_alt_H2 : word false (-395 : Int) = W.passes := by decide
theorem law_alt_H3 : word false (41 : Int) = W.passes := by decide
theorem mono_canonical_H1 : word true (-2096 : Int) = W.fails := by decide
theorem mono_canonical_H2 : word false (-897 : Int) = W.knife := by decide
theorem mono_canonical_H3 : word false (-138 : Int) = W.passes := by decide
theorem mono_alt_H1 : word true (-1469 : Int) = W.fails := by decide
theorem mono_alt_H2 : word false (-504 : Int) = W.passes := by decide
theorem mono_alt_H3 : word false (44 : Int) = W.passes := by decide

theorem law_canonical_census_brackets : brackets (word true (-1805 : Int)) (word false (-801 : Int)) (word false (-166 : Int)) = true := by decide
theorem law_alt_census_brackets : brackets (word true (-1195 : Int)) (word false (-395 : Int)) (word false (41 : Int)) = true := by decide
theorem mono_canonical_census_brackets : brackets (word true (-2096 : Int)) (word false (-897 : Int)) (word false (-138 : Int)) = true := by decide
theorem mono_alt_census_brackets : brackets (word true (-1469 : Int)) (word false (-504 : Int)) (word false (44 : Int)) = true := by decide
-- every corner word is the same on the law as on nu_mono (HOLDS)
theorem holds_canonical_H1 : word true (-1805 : Int) = word true (-2096 : Int) := by decide
theorem holds_canonical_H2 : word false (-801 : Int) = word false (-897 : Int) := by decide
theorem holds_canonical_H3 : word false (-166 : Int) = word false (-138 : Int) := by decide
theorem holds_alt_H1 : word true (-1195 : Int) = word true (-1469 : Int) := by decide
theorem holds_alt_H2 : word false (-395 : Int) = word false (-504 : Int) := by decide
theorem holds_alt_H3 : word false (41 : Int) = word false (44 : Int) := by decide
end MWK2
