/- VKZ2 stage 3 (VKZ2_STAGE3_CRITERIA.md): decide only. Values from vkz2s3_grade.json / _MUTATE.json.
Delta = chi2_halo - chi2_AQUAL in units of 0.1 (rounded); line 9 = 90. Readings A / B of the non-thermal term;
dispersion readings S_int and S_ext. none = DEGENERATE (NON-THERMAL PRESSURE). kappa = 1/2 FITTED. Adopts nothing. -/
namespace VKZ2S3

def resolved : List Nat := [9, 9, 10, 9, 6]
theorem gate_count : (resolved.filter (fun n => decide (n ≥ 4))).length = 5 := by decide
theorem strict_a6 : ((resolved.take 4).filter (fun n => decide (n ≥ 4))).length = 4 := by decide

inductive W | aqual | halo | degObl | nd deriving DecidableEq
def word (dmin dsph : Int) : W :=
  if dmin ≥ 90 then .aqual else if dmin ≤ -90 then .halo else if dsph ≥ 90 then .degObl else .nd
def base : W → Nat | .aqual => 0 | .halo => 1 | _ => 2
def final (a b : Int × Int) : Option W :=
  if base (word a.1 a.2) = base (word b.1 b.2) then some (word a.1 a.2) else none

theorem ngc0891_s_int_can : final (55, 135) (55, 135) = some .degObl := by decide
theorem ngc0891_s_int_alt : final (72, 153) (72, 153) = some .degObl := by decide
theorem ngc0891_s_ext_can : final (-33, -33) (-9, -7) = some .nd := by decide
theorem ngc0891_s_ext_alt : final (-40, -40) (-10, -7) = some .nd := by decide
theorem ugc04278_s_int_can : final (7, 62) (16, 71) = some .nd := by decide
theorem ugc04278_s_int_alt : final (0, 54) (14, 69) = some .nd := by decide
theorem ugc04278_s_ext_can : final (-53, -51) (-3, 0) = some .nd := by decide
theorem ugc04278_s_ext_alt : final (-64, -61) (-4, -1) = some .nd := by decide
theorem ugc08286_s_int_can : final (-60, -56) (-6, -2) = some .nd := by decide
theorem ugc08286_s_int_alt : final (-89, -84) (-12, -7) = some .nd := by decide
theorem ugc08286_s_ext_can : final (-170, -170) (-24, -24) = none := by decide
theorem ugc08286_s_ext_alt : final (-211, -211) (-32, -32) = none := by decide
theorem ugc08550_s_int_can : final (-3, 13) (0, 16) = some .nd := by decide
theorem ugc08550_s_int_alt : final (-8, 8) (-2, 14) = some .nd := by decide
theorem ugc08550_s_ext_can : final (-6, 8) (-2, 12) = some .nd := by decide
theorem ugc08550_s_ext_alt : final (-12, 2) (-4, 10) = some .nd := by decide
theorem ugc01281_s_int_can : final (-20, -5) (-5, 10) = some .nd := by decide
theorem ugc01281_s_int_alt : final (-28, -12) (-7, 8) = some .nd := by decide
theorem ugc01281_s_ext_can : final (-15, 4) (-3, 16) = some .nd := by decide
theorem ugc01281_s_ext_alt : final (-23, -4) (-5, 13) = some .nd := by decide

theorem sample_s0_can : final (212, 590) (218, 596) = some .aqual := by decide
theorem sample_s0_alt : final (223, 602) (241, 619) = some .aqual := by decide
theorem sample_s_int_can : final (-2, 160) (78, 240) = some .degObl := by decide
theorem sample_s_int_alt : final (-35, 127) (84, 246) = some .degObl := by decide
theorem sample_s_ext_can : final (-239, -236) (-13, 3) = none := by decide
theorem sample_s_ext_alt : final (-311, -309) (-28, -11) = none := by decide
-- stage-3 word: S_int and S_ext sample words differ -> DEPENDS ON THE DISPERSION CORRECTION
theorem depends_can : final (-2, 160) (78, 240) ≠ final (-239, -236) (-13, 3) := by decide
theorem depends_alt : final (-35, 127) (84, 246) ≠ final (-311, -309) (-28, -11) := by decide

theorem c4p_s_int : (12 : Nat) ≥ 8 ∧ (12 : Nat) ≥ 8 := by decide
theorem c4p_s_ext : (12 : Nat) ≥ 8 ∧ (12 : Nat) ≥ 8 := by decide
-- MUTATE (h_obs x 1.5), S_int canonical: sample Dmin_A -2 -> -490
theorem mutate_s_int : (-2 : Int) - (-490) ≥ 90 := by decide
-- MUTATE (h_obs x 1.5), S_ext canonical: sample Dmin_A -239 -> -718
theorem mutate_s_ext : (-239 : Int) - (-718) ≥ 90 := by decide

end VKZ2S3
