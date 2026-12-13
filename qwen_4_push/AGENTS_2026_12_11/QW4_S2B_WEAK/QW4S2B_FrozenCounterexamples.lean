import QW4S2B_Energy
import QW4S2B_Witness
import Mathlib.MeasureTheory.Measure.Dirac

/-!
# QW4S2B_FrozenCounterexamples — the two frozen statements that are literally false

Part of lane QW4_S2B_WEAK (row S2b, qwen_4_push wave 2026-12-11). Information only: adopts
nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

The frozen criteria T6 and T7 each list a hypothesis set that does not force the stated
conclusion. These are the witnesses; the proved theorems in `QW4S2B_Energy.lean` carry the
minimal added/corrected hypotheses and are reported as departures D1 and D2 in DEPARTURES.md.
Both counterexamples are proved here, on standard axioms only.

* T6 as frozen: no nonnegativity of the mass sequence `Mnm`. With `Mnm = -1`, `En = Mid = 0`,
  `C = 1`, `i = 0` every frozen hypothesis holds, but `Mnm` does not tend to `0`.
* T7 as frozen: the admissibility direction `Emid ≤ (E1+E2)/2` points the wrong way. The
  midpoint minimality input needed is `(E1+E2)/2 ≤ Emid`. With `q1 = 1`, `q2 = 0`,
  `C = 1`, `E1 = E2 = 0`, `Emid = -1` every frozen hypothesis holds on the Dirac measure,
  but `q1 ≠ q2` a.e.
-/

open MeasureTheory Set Filter Topology

namespace QW4.S2bWeak

/-- The frozen T6 hypothesis list does not exclude a negative mass sequence. -/
theorem frozen_T6_counterexample :
    ∃ (En : ℕ → ℝ) (Mid Mnm : ℕ → ℕ → ℝ) (C i : ℝ),
      0 < C ∧
      (∀ n m, C * Mnm n m ≤ (En n + En m) / 2 - Mid n m) ∧
      (∀ n m, i ≤ Mid n m) ∧
      Tendsto En atTop (𝓝 i) ∧
      ¬ Tendsto (fun p : ℕ × ℕ => Mnm p.1 p.2) (atTop ×ˢ atTop) (𝓝 0) := by
  refine ⟨fun _ => 0, fun _ _ => 0, fun _ _ => (-1 : ℝ), 1, 0, one_pos, ?_, ?_, ?_, ?_⟩
  · intro n m; norm_num
  · intro n m; norm_num
  · exact tendsto_const_nhds
  · intro h
    have hc : Tendsto (fun _ : ℕ × ℕ => (-1 : ℝ)) (atTop ×ˢ atTop) (𝓝 (-1)) :=
      tendsto_const_nhds
    have hz : (-1 : ℝ) = 0 := tendsto_nhds_unique hc h
    norm_num at hz

/-- The frozen T7 admissibility direction is the wrong one; the corrected theorem needs the
midpoint minimality direction `(E1+E2)/2 ≤ Emid`. -/
theorem frozen_T7_counterexample :
    ∃ (K : SOB1.Coef) (q1 q2 : Unit → ℝ) (C E1 E2 Emid : ℝ),
      0 < C ∧
      Integrable (fun x => ‖q1 x - q2 x‖ ^ 3 / (K.a0 + ‖q1 x - q2 x‖)) (Measure.dirac ()) ∧
      C * ∫ x, ‖q1 x - q2 x‖ ^ 3 / (K.a0 + ‖q1 x - q2 x‖) ∂(Measure.dirac ()) ≤
        (E1 + E2) / 2 - Emid ∧
      Emid ≤ (E1 + E2) / 2 ∧
      ¬ q1 =ᵐ[Measure.dirac ()] q2 := by
  refine ⟨K1, fun _ => 1, fun _ => 0, 1, 0, 0, -1, one_pos, ?_, ?_, ?_, ?_⟩
  · have hfun : (fun x : Unit => ‖(fun _ : Unit => (1 : ℝ)) x - (fun _ : Unit => (0 : ℝ)) x‖ ^ 3 /
        (K1.a0 + ‖(fun _ : Unit => (1 : ℝ)) x - (fun _ : Unit => (0 : ℝ)) x‖)) =
        fun _ => (1 : ℝ) ^ 3 / (1 + 1) := by
      funext x; simp [K1]
    rw [hfun]
    exact integrable_const _
  · have hfun : (fun x : Unit => ‖(fun _ : Unit => (1 : ℝ)) x - (fun _ : Unit => (0 : ℝ)) x‖ ^ 3 /
        (K1.a0 + ‖(fun _ : Unit => (1 : ℝ)) x - (fun _ : Unit => (0 : ℝ)) x‖)) =
        fun _ => (1 : ℝ) ^ 3 / (1 + 1) := by
      funext x; simp [K1]
    rw [hfun, integral_const]
    norm_num
  · norm_num
  · intro h
    have hp : MeasurableSet {x : Unit | (fun _ : Unit => (1 : ℝ)) x = (fun _ : Unit => (0 : ℝ)) x} := by
      have : {x : Unit | (fun _ : Unit => (1 : ℝ)) x = (fun _ : Unit => (0 : ℝ)) x} = ∅ := by
        ext x; simp
      rw [this]; exact MeasurableSet.empty
    have h1 : (1 : ℝ) = 0 := (ae_dirac_iff hp).1 h
    norm_num at h1

end QW4.S2bWeak

/- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
