/-
GFL2N: the law of galaxies and the words of GFL2, GFL2B and GFL2C, as printed in the paper.
Certifies mathematics and arithmetic only: that the law has one positive answer and that it is the formula used,
and that the words follow from the misses of the grade outputs (in thousandths of a dex) by the rules fixed beforehand.
It does not certify the runs, the physics or any measured number. It leaves aside that a known answer failed:
by the strict letter of GFL2's page the word is NOT EVALUABLE all the same. Footings are kept apart, never pooled.
Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 are FITTED.
-/
import Mathlib
namespace GFL2N

/-! ### The law g^2/(a0+g) = gN -/

/-- The law's pull, the formula both programs use. -/
noncomputable def lawPull (a0 gN : ℝ) : ℝ := (gN + Real.sqrt (gN ^ 2 + 4 * a0 * gN)) / 2

theorem law_solves {a0 gN : ℝ} (ha : 0 < a0) (hg : 0 < gN) :
    0 < lawPull a0 gN ∧ lawPull a0 gN ^ 2 / (a0 + lawPull a0 gN) = gN := by
  have hpos : 0 ≤ gN ^ 2 + 4 * a0 * gN := by positivity
  have hs := Real.sq_sqrt hpos
  have hs0 := Real.sqrt_nonneg (gN ^ 2 + 4 * a0 * gN)
  have g0 : 0 < lawPull a0 gN := by unfold lawPull; linarith
  refine ⟨g0, ?_⟩
  rw [div_eq_iff (by linarith)]
  unfold lawPull
  linear_combination (1 / 4 : ℝ) * hs

theorem law_unique {a0 gN g : ℝ} (ha : 0 < a0) (hg : 0 < gN) (h0 : 0 < g)
    (h : g ^ 2 / (a0 + g) = gN) : g = lawPull a0 gN := by
  have h1 : g ^ 2 = gN * (a0 + g) := by
    rw [div_eq_iff (by linarith)] at h; linarith
  have h2 : gN < g := by nlinarith [mul_pos hg ha]
  have h3 : gN ^ 2 + 4 * a0 * gN = (2 * g - gN) ^ 2 := by linear_combination (-4 : ℝ) * h1
  unfold lawPull
  rw [h3, Real.sqrt_sq (by linarith)]
  ring

theorem law_pulls_harder {a0 gN : ℝ} (ha : 0 < a0) (hg : 0 < gN) : gN < lawPull a0 gN := by
  obtain ⟨g0, e⟩ := law_solves ha hg
  have h1 : lawPull a0 gN ^ 2 = gN * (a0 + lawPull a0 gN) := by
    rw [div_eq_iff (by linarith)] at e; linarith
  nlinarith [mul_pos hg ha]

/-! ### The words, from misses in thousandths of a dex at the nine radii -/

/-- On the law: |d| ≤ 0.100 at every radius. -/
def onLaw (d : List Int) : Bool := d.all (fun x => x.natAbs ≤ 100)

/-- GFL2's word LUMPS SETTLE ON THE LAW WHERE ORDINARY HALOS DO NOT: two of three starts on,
the mean of the three within 0.100 at every radius, and two of three controls off. -/
def meanOn : List Int → List Int → List Int → Bool
  | a :: as, b :: bs, c :: cs => decide ((a + b + c).natAbs ≤ 300) && meanOn as bs cs
  | [], [], [] => true
  | _, _, _ => false

def one (b : Bool) : Nat := if b then 1 else 0

def settles (v1 v2 v3 c1 c2 c3 : List Int) : Bool :=
  decide (2 ≤ one (onLaw v1) + one (onLaw v2) + one (onLaw v3)) &&
  meanOn v1 v2 v3 &&
  decide (2 ≤ one (!onLaw c1) + one (!onLaw c2) + one (!onLaw c3))

/-- A row turns the first start if the vote is on and the row is off. (The rule also counts off to on; both first starts are on.) -/
def turns (vote row : List Int) : Bool := onLaw vote && !onLaw row

/-- GFL2C's known answer (e): the round start less GWP14's galaxy, 0.060 up to R/2 and 0.100 at R. -/
def roundPasses (e : List Int) : Bool :=
  decide (e.length = 9) && (e.take 8).all (fun x => x.natAbs ≤ 60) && (e.drop 8).all (fun x => x.natAbs ≤ 100)

/-- GFL2C's word THE SWITCH DID IT. -/
def switchDidIt (A : List Int) (breakA : Nat) (C2 : List Int) (breakB : Nat) : Bool :=
  onLaw A && decide (breakA < 2000) && roundPasses C2 && decide (2000 ≤ breakB)

/-! ### The numbers of the grade outputs (the paper's tables print them or the worst of them, the controls' only as a range) -/

-- canonical, first program, starts 23 30 31, and their controls
def c23 : List Int := [13, 9, 8, -3, -20, -46, -68, -83, 19]
def c30 : List Int := [13, 11, 9, 6, -5, -25, -44, -65, 13]
def c31 : List Int := [14, 11, 10, 2, -11, -25, -40, -57, 21]
def cc23 : List Int := [150, 197, 227, 266, 295, 317, 335, 355, 391]
def cc30 : List Int := [201, 227, 249, 290, 325, 348, 363, 377, 388]
def cc31 : List Int := [166, 180, 187, 207, 225, 241, 254, 275, 313]
-- alt, first program
def a23 : List Int := [15, 11, 9, 2, -1, -11, -23, -32, 42]
def a30 : List Int := [15, 13, 11, 5, -1, -11, -28, -39, 26]
def a31 : List Int := [15, 13, 6, -22, -49, -66, -72, -69, 39]
def ac23 : List Int := [125, 168, 196, 232, 259, 281, 297, 310, 350]
def ac30 : List Int := [177, 198, 218, 256, 290, 311, 325, 335, 348]
def ac31 : List Int := [141, 151, 156, 173, 189, 204, 217, 229, 271]
-- canonical, second program, starts 1008 1017 1022, and their controls
def c1008 : List Int := [13, 9, 8, 0, -25, -51, -70, -87, -34]
def c1017 : List Int := [16, 12, 10, 8, 1, -14, -31, -51, 27]
def c1022 : List Int := [15, 10, 10, 10, 6, 0, -12, -27, 67]
def cc1008 : List Int := [147, 178, 212, 261, 296, 324, 346, 375, 406]
def cc1017 : List Int := [266, 300, 321, 348, 365, 378, 390, 410, 447]
def cc1022 : List Int := [191, 214, 232, 244, 246, 249, 252, 257, 232]
-- alt, second program
def a1008 : List Int := [14, 11, 8, -7, -30, -50, -62, -68, -13]
def a1017 : List Int := [22, 18, 17, 18, 15, 6, -5, -14, 40]
def a1022 : List Int := [18, 13, 12, 12, 14, 10, 3, -3, 57]
def ac1008 : List Int := [123, 150, 180, 227, 260, 287, 309, 327, 367]
def ac1017 : List Int := [241, 271, 290, 314, 330, 341, 352, 365, 406]
def ac1022 : List Int := [166, 185, 201, 210, 211, 212, 215, 218, 200]
-- second program, start 1008: stand-in push and softening 3 kpc
def cStandin : List Int := [13, 1, -10, -28, -52, -80, -103, -131, -93]
def cSoft3 : List Int := [320, 334, 348, 364, 373, 379, 384, 386, 309]
def aSoft3 : List Int := [645, 655, 656, 653, 641, 625, 606, 585, 489]
-- GFL2C, start 1008: row A, C2 less GWP14, row D
def cA : List Int := [34, 25, 18, 10, -9, -38, -64, -92, -52]
def aA : List Int := [40, 31, 24, 18, 2, -16, -25, -31, 32]
def cC2 : List Int := [42, 21, 27, 17, 14, 24, 15, 13, -14]
def aC2 : List Int := [55, 48, 39, 43, 25, 19, 18, 19, -2]
def cD : List Int := [12, 10, 7, 1, -19, -47, -68, -87, -32]
def aD : List Int := [24, 17, 14, 11, 6, -4, -14, -23, 26]

-- the rows of table 2 that leave the first start on (grade outputs of GFL2 and GFL2B)
def c23draw : List Int := [13, 11, 9, 2, -9, -23, -35, -45, 37]
def c23half : List Int := [13, 10, 8, 5, -4, -15, -25, -37, 47]
def c23standin : List Int := [14, 10, 8, -15, -36, -49, -56, -57, 28]
def c23soft3 : List Int := [35, 27, 18, -2, -19, -30, -38, -46, 36]
def a23draw : List Int := [14, 11, 9, 1, -8, -15, -25, -32, 43]
def a23half : List Int := [14, 13, 8, -21, -43, -52, -59, -62, 25]
def a23standin : List Int := [13, 11, 6, -33, -68, -89, -95, -92, 28]
def a23soft3 : List Int := [40, 27, 11, -24, -54, -74, -86, -89, 12]
def c1008draw : List Int := [13, 9, 7, -1, -26, -53, -72, -96, -46]
def c1008half : List Int := [25, 18, 15, 6, -18, -48, -72, -93, -4]
def a1008draw : List Int := [14, 9, 7, 4, -5, -18, -33, -46, 16]
def a1008half : List Int := [15, 10, 8, 6, -7, -28, -46, -58, 8]
def a1008standin : List Int := [15, 9, 5, -19, -51, -76, -92, -98, -20]

-- with each_start_on_canonical and each_start_on_alt below, the next four say that these rows are on
theorem no_row_turns_canonical_first : [c23draw, c23half, c23standin, c23soft3].all (fun r => !turns c23 r) = true := by decide
theorem no_row_turns_alt_first : [a23draw, a23half, a23standin, a23soft3].all (fun r => !turns a23 r) = true := by decide
theorem other_rows_stay_canonical_second : [c1008draw, c1008half].all (fun r => !turns c1008 r) = true := by decide
theorem other_rows_stay_alt_second : [a1008draw, a1008half, a1008standin].all (fun r => !turns a1008 r) = true := by decide

-- every "on" of table 1 and every "off" of its caption
theorem each_start_on_canonical : [c23, c30, c31, c1008, c1017, c1022].all onLaw = true := by decide
theorem each_start_on_alt : [a23, a30, a31, a1008, a1017, a1022].all onLaw = true := by decide
theorem each_control_off_canonical : [cc23, cc30, cc31, cc1008, cc1017, cc1022].all (fun c => !onLaw c) = true := by decide
theorem each_control_off_alt : [ac23, ac30, ac31, ac1008, ac1017, ac1022].all (fun c => !onLaw c) = true := by decide

theorem settles_canonical_first : settles c23 c30 c31 cc23 cc30 cc31 = true := by decide
theorem settles_alt_first : settles a23 a30 a31 ac23 ac30 ac31 = true := by decide
theorem settles_canonical_second : settles c1008 c1017 c1022 cc1008 cc1017 cc1022 = true := by decide
theorem settles_alt_second : settles a1008 a1017 a1022 ac1008 ac1017 ac1022 = true := by decide

theorem fragile_canonical_standin : turns c1008 cStandin = true := by decide
theorem fragile_canonical_soft3 : turns c1008 cSoft3 = true := by decide
theorem fragile_alt_soft3 : turns a1008 aSoft3 = true := by decide

theorem switch_canonical : switchDidIt cA 57 cC2 14473 = true := by decide
theorem switch_alt : switchDidIt aA 58 aC2 20277 = true := by decide
theorem vote_again_on_canonical : onLaw cD = true := by decide
theorem vote_again_on_alt : onLaw aD = true := by decide

end GFL2N

#print axioms GFL2N.law_solves
#print axioms GFL2N.law_unique
#print axioms GFL2N.law_pulls_harder
#print axioms GFL2N.settles_canonical_first
#print axioms GFL2N.settles_alt_first
#print axioms GFL2N.settles_canonical_second
#print axioms GFL2N.settles_alt_second
#print axioms GFL2N.fragile_canonical_standin
#print axioms GFL2N.fragile_canonical_soft3
#print axioms GFL2N.fragile_alt_soft3
#print axioms GFL2N.switch_canonical
#print axioms GFL2N.switch_alt
#print axioms GFL2N.vote_again_on_canonical
#print axioms GFL2N.vote_again_on_alt
#print axioms GFL2N.no_row_turns_canonical_first
#print axioms GFL2N.no_row_turns_alt_first
#print axioms GFL2N.other_rows_stay_canonical_second
#print axioms GFL2N.other_rows_stay_alt_second
#print axioms GFL2N.each_start_on_canonical
#print axioms GFL2N.each_start_on_alt
#print axioms GFL2N.each_control_off_canonical
#print axioms GFL2N.each_control_off_alt
