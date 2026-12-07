-- RKZ3: the lane's words from its integer tables (sigma x 100, written by rkz3_make_lean.py from rkz3_stage2.json).
-- Order of the graded lists: [P canonical, P alt, Pa canonical, Pa alt]; P = 66.4 +- 2.2, Pa = 67.55 +- 2.04.
-- kappa = 1/2 FITTED. Adopts nothing.
def line3 : Int := 300
def line2 : Int := 200
def dBracket : List Int := [60, 0, 122, 54]
def dRMv : List Int := [60, 0, 122, 54]
def dRMphi : List Int := [203, 144, 275, 212]
def dEF : List Int := [219, 414, 180, 390]
def dHalo : List Int := [0, 0, 0, 0]
-- information rows (I68 = 68 +- 4, KZD1 = 72.00 +- 14.10; canonical, alt each): bracket and exact field
def dBracketInfo : List Int := [73, 39, 0, 25]
def dEFInfo : List Int := [80, 188, 0, 25]

def excluded (d : Int) : Bool := decide (d ≥ line3)
def haloPreferred (dF dH : Int) : Bool := decide (dH ≤ line2) && decide (dF ≥ line3)

theorem bracket_not_excluded_P_and_Pa : dBracket.all (fun d => !excluded d) = true := by decide
theorem rmv_alone_not_excluded : dRMv.all (fun d => !excluded d) = true := by decide
theorem rmphi_alone_not_excluded : dRMphi.all (fun d => !excluded d) = true := by decide
theorem exact_field_alone_canonical_not_excluded : (excluded (dEF.getD 0 0) || excluded (dEF.getD 2 0)) = false := by decide
theorem exact_field_alone_alt_excluded : (excluded (dEF.getD 1 0) && excluded (dEF.getD 3 0)) = true := by decide
theorem exact_field_alone_alt_halo_preferred : (haloPreferred (dEF.getD 1 0) (dHalo.getD 1 0) && haloPreferred (dEF.getD 3 0) (dHalo.getD 3 0)) = true := by decide
-- no word differs between P and Pa (the lane's "DEPENDS ON THE ERROR ADOPTED" flag is not raised)
theorem words_same_P_and_Pa :
    (excluded (dBracket.getD 0 0) == excluded (dBracket.getD 2 0)) && (excluded (dBracket.getD 1 0) == excluded (dBracket.getD 3 0))
    && (excluded (dEF.getD 0 0) == excluded (dEF.getD 2 0)) && (excluded (dEF.getD 1 0) == excluded (dEF.getD 3 0)) = true := by decide
theorem information_rows_exclude_nothing : (dBracketInfo ++ dEFInfo).all (fun d => !excluded d) = true := by decide

-- PLANTED FALSE: the bracket excluded at P on the canonical footing. Must not compile.
theorem planted_bracket_excluded : excluded (dBracket.getD 0 0) = true := by decide
