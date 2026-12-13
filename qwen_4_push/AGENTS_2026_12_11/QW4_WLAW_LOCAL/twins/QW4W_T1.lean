import QW4W_Trunc

/-!
# Twin T1 (must FAIL): the record's GLOBAL continuity hypothesis demanded for the law's potential

Lane QW4W_WLAW_LOCAL (Claude B4). Information only; adopts nothing; changes no gate word.

The record's four stationarity theorems assume `Continuous W` on the whole real line. This twin asserts that
hypothesis for the law's own potential `SRA1.Wlaw a0 K`, where it is false: `Wlaw` grows without bound as
`s -> a0` (`SRA1_Defs.lean:77-78`: meaningful for `0 <= s < a0`; the log's argument `1 - s/a0` reaches `0`).

The mutation is the hypothesis replacement undone: the only proof term available is lane QW4W's LOCAL fact
`ContinuousOn (Wlaw a0 K) (Set.Icc (-r) r)`, which does not typecheck against `Continuous (Wlaw a0 K)`.
The control file `twins/controls/QW4W_T1_control.lean` derives the true localized fact and compiles.
-/

noncomputable section
namespace QW4W

/-- Twin T1: global continuity of the law's potential, from the localized fact. Must fail to compile. -/
theorem twin_T1_global_continuous : Continuous (SRA1.Wlaw 1 1) := by
  have h := wlaw_continuousOn (a0 := 1) (K := 1) (r := 1 / 2) (by norm_num) (by norm_num) (by norm_num)
  exact h

end QW4W

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
-- pooled; adopts nothing; changes no gate word.
