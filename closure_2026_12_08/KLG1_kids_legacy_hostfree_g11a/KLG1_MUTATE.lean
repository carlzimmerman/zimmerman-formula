/- KLG1_MUTATE: one planted-false statement (canonical 0.5-1.1 Mpc group claimed to pass); must fail.
KLG1 (KiDS-Legacy shear around the 40,667 host-free lenses HF230): the word arithmetic of klg1_grade_LEGACY.json.
Certifies the bookkeeping only (group tests, chi^2 line, coverage line, word and FRAGILE logic), not the numbers, the
physics, the data or the code.
Units: amplitudes A and their sigma in 1e-9 (json values rounded to 9 decimals); chi^2 in 1e-6.
Groups in order 0.08-0.13, 0.15-0.25, 0.28-0.45, 0.5-1.1, 1.3-2.7 Mpc.
Group test (KRR1 / HFG1): |A - 1| <= 2 sigma. chi^2 line: p >= 0.01 at 48 points <=> chi^2 <= 73.682638 (scipy
chi2.isf(0.01, 48) = 73.68263852..., floored to 1e-6).
Word (HFG1): PASSES if CENTRAL passes; else NOT DECIDED if FAVOURABLE passes; else FAILS. FRAGILE if a fragility row
gives another word. F1 rows here pass at CENTRAL, so their word is PASSES whatever their FAVOURABLE reads; F2's and the
variants' FAVOURABLE grades are not stored in the json, so their words (FAILS) are certified only on CENTRAL failing.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. decide only. Adopts nothing. -/
namespace KLG1

def one : Int := 1000000000
def chiLine : Int := 73682638
def groupPass (p : Int × Int) : Bool := decide (p.1 - one ≤ 2 * p.2 ∧ one - p.1 ≤ 2 * p.2)
def rowPass (gs : List (Int × Int)) (c2 : Int) : Bool := gs.all groupPass && decide (c2 ≤ chiLine)
-- word codes: 1 PASSES, 0 NOT DECIDED, -1 FAILS
def word (central fav : Bool) : Int := if central then 1 else if fav then 0 else -1

-- canonical
def cC  : List (Int × Int) := [(1194668174, 90767661), (1004239552, 82581532), (997238196, 82839453), (1217434456, 90394990), (988145401, 111231525)]
def cF  : List (Int × Int) := [(1114891636, 84629883), (922603067, 76005709), (893273673, 74150870), (1122522801, 83318963), (1075823566, 142112784)]
def cF1 : List (Int × Int) := [(1141120613, 90767661), (1074098627, 82581532), (978490715, 82839453), (1164556354, 90394990), (996519145, 111231525)]
def cF1r : List (Int × Int) := [(1099380974, 90767661), (1113557377, 82581532), (942441597, 82839453), (1177038730, 90394990), (1129103354, 111231525)]
def cF2 : List (Int × Int) := [(1191556890, 96897622), (1023818451, 79865353), (1025910165, 87018055), (1231231390, 86979667), (971396638, 107662311)]
-- alt
def aC  : List (Int × Int) := [(1083694240, 82333440), (957683939, 78697020), (976048395, 81115127), (1208613594, 89753736), (985876929, 110999669)]
def aF  : List (Int × Int) := [(1007884282, 76509476), (876695818, 72158032), (873055898, 72506367), (1112687177, 82620805), (1075480310, 142027738)]
def aF1 : List (Int × Int) := [(1035018046, 82333440), (1023195521, 78697020), (957684340, 81115127), (1156318858, 89753736), (994133593, 110999669)]
def aF1r : List (Int × Int) := [(996638213, 82333440), (1060640900, 78697020), (922219130, 81115127), (1168963209, 89753736), (1126671828, 110999669)]
def aF2 : List (Int × Int) := [(1080782646, 87886198), (975496322, 76011868), (1005350118, 85330882), (1222281382, 86358350), (969160843, 107433064)]

-- which groups fail at CENTRAL
theorem canonical_central_groups : cC.map groupPass = [false, true, true, true, true] := by decide  -- MUTANT: 0.5-1.1 Mpc claimed to pass
theorem alt_central_groups : aC.map groupPass = [true, true, true, false, true] := by decide
-- chi^2 passes its line at CENTRAL on both footings (63.311390 / 59.771447)
theorem central_chi2_under_line : (63311390 : Int) ≤ chiLine ∧ (59771447 : Int) ≤ chiLine := by decide
-- FAVOURABLE: every group passes, chi^2 over the line (81.788939 / 82.517362)
theorem favourable_fails :
  rowPass cF 81788939 = false ∧ rowPass aF 82517362 = false ∧ cF.all groupPass = true ∧ aF.all groupPass = true := by decide
-- primary words: FAILS on both footings
theorem primary_words :
  word (rowPass cC 63311390) (rowPass cF 81788939) = -1 ∧ word (rowPass aC 59771447) (rowPass aF 82517362) = -1 := by decide
-- fragility rows: F1 and F1 with randoms pass at CENTRAL (PASSES); F2 fails at CENTRAL (0.5-1.1 Mpc group)
theorem F1_rows_pass :
  rowPass cF1 49867180 = true ∧ rowPass cF1r 65873965 = true ∧ rowPass aF1 47178019 = true ∧ rowPass aF1r 63993711 = true := by decide
theorem F2_rows_fail_central :
  rowPass cF2 63311390 = false ∧ rowPass aF2 59771447 = false ∧
  cF2.map groupPass = [true, true, true, false, true] ∧ aF2.map groupPass = [true, true, true, false, true] := by decide
-- variants m and p at CENTRAL (amplitudes and sigma from the json's variants_CENTRAL)
def cVm : List (Int × Int) := [(1147041928, 87628660), (961615784, 79072634), (978058206, 81277401), (1209593218, 89830535), (986262131, 111030182)]
def cVp : List (Int × Int) := [(1199486544, 91121982), (1055907966, 86845722), (1019424148, 84647548), (1226268851, 91030978), (990197732, 111451992)]
def aVm : List (Int × Int) := [(1052203288, 80251362), (925636406, 76077610), (961001490, 79889548), (1202285172, 89299671), (984359633, 110836220)]
def aVp : List (Int × Int) := [(1086684084, 82551295), (994703215, 81723447), (992816473, 82481757), (1215524218, 90249139), (987475096, 111172987)]
-- variants m and p: chi^2 under the line (63.600988 / 64.113200 canonical, 61.285398 / 59.483913 alt); each fails
-- CENTRAL on a group, the 0.5-1.1 Mpc group in every case
theorem variants_fail_central :
  cVm.map groupPass = [true, true, true, false, true] ∧ cVp.map groupPass = [false, true, true, false, true] ∧
  aVm.map groupPass = [true, true, true, false, true] ∧ aVp.map groupPass = [true, true, true, false, true] ∧
  rowPass cVm 63600988 = false ∧ rowPass cVp 64113200 = false ∧ rowPass aVm 61285398 = false ∧ rowPass aVp 59483913 = false := by decide
theorem variants_chi2_under_line :
  (63600988 : Int) ≤ chiLine ∧ (64113200 : Int) ≤ chiLine ∧ (61285398 : Int) ≤ chiLine ∧ (59483913 : Int) ≤ chiLine := by decide
-- FRAGILE: an F1 word (PASSES) differs from the primary word (FAILS) on each footing
theorem fragile_marks :
  word (rowPass cF1 49867180) true ≠ word (rowPass cC 63311390) (rowPass cF 81788939) ∧
  word (rowPass aF1 47178019) true ≠ word (rowPass aC 59771447) (rowPass aF 82517362) := by decide
-- coverage: 12 zero-weight HF230 lenses against the line 2 % of 40,667 (813)
theorem coverage : (12 : Nat) ≤ 813 ∧ 2 * 40667 / 100 = 813 := by decide

end KLG1
