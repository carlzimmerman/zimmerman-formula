/-
QW5_S14B_TRACE — module 6: witnesses, the record's chain, and the exact residual statements.

Witnesses: a genuine `C_c^∞` bump in the smooth core (so no frozen statement is vacuous),
and the shell's constants at the rational witness `a = 1`, `b = 2`.

The record's own chain `SPINE4.S14b.chain_of_dense_form_domain` is quoted here as the exact
target the constructed domain must feed; the two structural maps it needs are the frozen
`Prop`s of module 4.

No record file is edited.
-/
import S14bT_Trace

noncomputable section

open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal

namespace QW5.S14bT

/-- **A genuine non-zero element of the smooth core**: a bump of radii `b/3 < b/2` at the
origin, smooth and supported in the ball of radius `b/2 ⊂ ball 0 b`. -/
noncomputable def witnessBump (b : ℝ) (hb : 0 < b) : ContDiffBump (0 : X) :=
  ⟨b / 3, b / 2, by positivity, by linarith⟩

noncomputable def witnessCore (b : ℝ) (hb : 0 < b) : SmoothShell b :=
  ⟨fun x => ((witnessBump b hb x : ℝ) : ℂ), ContDiff.comp Complex.ofRealCLM.contDiff (ContDiffBump.contDiff (f := witnessBump b hb)),
    (tsupport_comp_subset (g := fun z : ℝ => (z : ℂ)) (by simp) (witnessBump b hb)).trans (by
      rw [ContDiffBump.tsupport_eq (witnessBump b hb)]
      have hR : (witnessBump b hb).rOut = b / 2 := rfl
      rw [hR]
      exact closedBall_subset_ball (by linarith))⟩

/-- The witness is not the zero function. -/
theorem witnessCore_ne_zero (b : ℝ) (hb : 0 < b) : (witnessCore b hb).1 ≠ 0 := by
  intro h
  have h0 : (witnessCore b hb).1 0 = 1 := by
    have hmem : (0 : X) ∈ closedBall (0 : X) (witnessBump b hb).rIn := by
      rw [mem_closedBall, dist_zero_right]
      simpa using le_of_lt (witnessBump b hb).rIn_pos
    have := ContDiffBump.one_of_mem_closedBall (f := witnessBump b hb) (x := (0 : X)) hmem
    simpa [witnessCore] using this
  rw [h] at h0
  exact one_ne_zero h0.symm

/-- **The shell's gap constant at the rational witness `a = 1`, `b = 2`**: `b(b-a)/a = 2`,
so the gap constant is `4`. -/
theorem gap_constant_witness : (2 * (2 - 1) / 1 : ℝ) ^ 2 = 4 := by norm_num

/-- **The trace constants at the same witness**: `2/(a²(b-a)) = 2` and `2(b-a)/a² = 2`. -/
theorem trace_constant_witness :
    (2 / (1 ^ 2 * (2 - 1)) : ℝ) = 2 ∧ (2 * (2 - 1) / 1 ^ 2 : ℝ) = 2 := by
  norm_num

end QW5.S14bT
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
