import Mathlib
/-! VMX1 mutation: each statement below is FALSE and must fail to elaborate (exit 1). -/
namespace VacuumMediumMutate

/-- false: the deep-MOND parallel speed² is 2, not 1 -/
theorem deep_speed_sq_wrong {s : ℝ} (hs : 0 < s) :
    1 + 2 * s^2 * ((3/4) / s) / ((3/2) * s) = 1 := by
  field_simp; ring

inductive DataWord | vacuum | medium | unsettled
inductive LaneWord | vacuumNoGo | conditionalNoGo | medium | noNoGo
  deriving DecidableEq
def laneWord : DataWord → Bool → Bool → LaneWord
  | .medium, _, _ => .medium
  | .vacuum, true, true => .vacuumNoGo
  | .unsettled, true, true => .conditionalNoGo
  | _, _, _ => .noNoGo

/-- false: the run's inputs do not give a no-go -/
theorem run_gives_nogo : laneWord .medium false false = .vacuumNoGo := by decide

/-- false: a no-go without the exclusion premise -/
theorem nogo_without_exclusion : laneWord .vacuum false true = .vacuumNoGo := by decide

end VacuumMediumMutate
