import QW4S2B_PW
import QW4S2B_Alg
import QW4S2B_Energy

/-!
# QW4S2B_Witness — a witness for every frozen hypothesis set

Part of lane QW4_S2B_WEAK (row S2b, qwen_4_push wave 2026-12-11). Information only: adopts
nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Each theorem here exhibits concrete data satisfying the hypotheses of the corresponding frozen
criterion (T1-T8), so no frozen statement is vacuous. The measure is the Dirac measure at the
unique point of `Unit`, under which every constant is integrable; the numeric witnesses of
`qw4s2b_math.py` exercise the same statements on an interval.
-/

open MeasureTheory Set Filter Topology

namespace QW4.S2bWeak

/-- The unit coefficient witness `K = (c, a0) = (1, 1)`. -/
def K1 : SOB1.Coef := ⟨1, 1, one_pos, one_pos⟩

/-- T1 hypothesis witness: the identity is `C^1` and `0 < 1`. -/
theorem witness_pw1d :
    ContDiff ℝ 1 (fun x : ℝ => x) ∧ (0 : ℝ) < 1 :=
  ⟨contDiff_id, one_pos⟩

/-- T2 hypothesis witness: `a = 1 > 0`, `t = 1 ≥ 0`. -/
theorem witness_growth : (0 : ℝ) < 1 ∧ (0 : ℝ) ≤ 1 := ⟨one_pos, zero_le_one⟩

/-- T3 hypothesis witness on `Unit` with Dirac measure: `p = 0`, `q = 1`, `K = (1,1)`, and the
Bregman density is integrable (it is the constant `fB(1)`). -/
theorem witness_bregman_growth :
    AEStronglyMeasurable (fun _ : Unit => (0 : ℝ)) (Measure.dirac ()) ∧
      AEStronglyMeasurable (fun _ : Unit => (1 : ℝ)) (Measure.dirac ()) ∧
      Integrable (fun x => Spine4.S2b.formBBregman K1
        ((fun _ : Unit => (0 : ℝ)) x) ((fun _ : Unit => (1 : ℝ)) x)) (Measure.dirac ()) := by
  refine ⟨aestronglyMeasurable_const, aestronglyMeasurable_const, ?_⟩
  simpa only using (integrable_const (Spine4.S2b.formBBregman K1 (0 : ℝ) (1 : ℝ)) :
    Integrable (fun _ : Unit => Spine4.S2b.formBBregman K1 (0 : ℝ) (1 : ℝ)) (Measure.dirac ()))

/-- T4 hypothesis witness: `q = 1` and the mixed growth density `1/2` is integrable. -/
theorem witness_split :
    AEStronglyMeasurable (fun _ : Unit => (1 : ℝ)) (Measure.dirac ()) ∧
      Integrable (fun x => ‖(fun _ : Unit => (1 : ℝ)) x‖ ^ 3 /
        (K1.a0 + ‖(fun _ : Unit => (1 : ℝ)) x‖)) (Measure.dirac ()) := by
  refine ⟨aestronglyMeasurable_const, ?_⟩
  have h : (fun x : Unit => ‖(fun _ : Unit => (1 : ℝ)) x‖ ^ 3 /
      (K1.a0 + ‖(fun _ : Unit => (1 : ℝ)) x‖)) = fun _ => (1 : ℝ) ^ 3 / (1 + 1) := by
    funext x
    simp [K1]
  rw [h]
  exact integrable_const _

/-- T5 hypothesis witness: `p = 0`, `q = 1`, `r = 2` with the three Bregman densities
integrable (constants). -/
theorem witness_midpoint :
    AEStronglyMeasurable (fun _ : Unit => (0 : ℝ)) (Measure.dirac ()) ∧
      AEStronglyMeasurable (fun _ : Unit => (1 : ℝ)) (Measure.dirac ()) ∧
      AEStronglyMeasurable (fun _ : Unit => (2 : ℝ)) (Measure.dirac ()) ∧
      Integrable (fun x => Spine4.S2b.formBBregman K1
        ((fun _ : Unit => (0 : ℝ)) x) ((fun _ : Unit => (1 : ℝ)) x)) (Measure.dirac ()) ∧
      Integrable (fun x => Spine4.S2b.formBBregman K1
        ((fun _ : Unit => (0 : ℝ)) x) ((fun _ : Unit => (2 : ℝ)) x)) (Measure.dirac ()) ∧
      Integrable (fun x => Spine4.S2b.formBBregman K1
        ((fun _ : Unit => (0 : ℝ)) x)
        ((1 / 2 : ℝ) • ((fun _ : Unit => (1 : ℝ)) x + (fun _ : Unit => (2 : ℝ)) x)))
        (Measure.dirac ()) := by
  refine ⟨aestronglyMeasurable_const, aestronglyMeasurable_const, aestronglyMeasurable_const,
    ?_, ?_, ?_⟩
  · simpa only using (integrable_const (Spine4.S2b.formBBregman K1 (0 : ℝ) (1 : ℝ)) :
      Integrable (fun _ : Unit => Spine4.S2b.formBBregman K1 (0 : ℝ) (1 : ℝ)) (Measure.dirac ()))
  · simpa only using (integrable_const (Spine4.S2b.formBBregman K1 (0 : ℝ) (2 : ℝ)) :
      Integrable (fun _ : Unit => Spine4.S2b.formBBregman K1 (0 : ℝ) (2 : ℝ)) (Measure.dirac ()))
  · simpa only using (integrable_const (Spine4.S2b.formBBregman K1 (0 : ℝ)
      ((1 / 2 : ℝ) • ((1 : ℝ) + (2 : ℝ)))) :
      Integrable (fun _ : Unit => Spine4.S2b.formBBregman K1 (0 : ℝ)
        ((1 / 2 : ℝ) • ((1 : ℝ) + (2 : ℝ)))) (Measure.dirac ()))

/-- T6 hypothesis witness: `En = Mid = Mnm = 0`, `C = 1`, `i = 0`. -/
theorem witness_mass :
    ∃ (En : ℕ → ℝ) (Mid Mnm : ℕ → ℕ → ℝ) (C i : ℝ),
      0 < C ∧ (∀ n m, 0 ≤ Mnm n m) ∧
      (∀ n m, C * Mnm n m ≤ (En n + En m) / 2 - Mid n m) ∧
      (∀ n m, i ≤ Mid n m) ∧ Tendsto En atTop (𝓝 i) := by
  refine ⟨fun _ => 0, fun _ _ => 0, fun _ _ => 0, 1, 0, one_pos, ?_, ?_, ?_, ?_⟩
  · intro n m; simp
  · intro n m; simp
  · intro n m; simp
  · exact tendsto_const_nhds

/-- T7 hypothesis witness (corrected minimality direction): `q1 = q2 = 0`, `C = 1`,
`E1 = E2 = Emid = 0`. -/
theorem witness_unique :
    AEStronglyMeasurable (fun _ : Unit => (0 : ℝ)) (Measure.dirac ()) ∧
      AEStronglyMeasurable (fun _ : Unit => (0 : ℝ)) (Measure.dirac ()) ∧
      Integrable (fun x => ‖(fun _ : Unit => (0 : ℝ)) x - (fun _ : Unit => (0 : ℝ)) x‖ ^ 3 /
        (K1.a0 + ‖(fun _ : Unit => (0 : ℝ)) x - (fun _ : Unit => (0 : ℝ)) x‖))
        (Measure.dirac ()) ∧
      (1 : ℝ) * ∫ x, ‖(fun _ : Unit => (0 : ℝ)) x - (fun _ : Unit => (0 : ℝ)) x‖ ^ 3 /
        (K1.a0 + ‖(fun _ : Unit => (0 : ℝ)) x - (fun _ : Unit => (0 : ℝ)) x‖) ∂(Measure.dirac ())
        ≤ ((0 : ℝ) + 0) / 2 - 0 ∧
      ((0 : ℝ) + 0) / 2 ≤ (0 : ℝ) := by
  have hzero : ∀ x : Unit, ‖(fun _ : Unit => (0 : ℝ)) x - (fun _ : Unit => (0 : ℝ)) x‖ ^ 3 /
      (K1.a0 + ‖(fun _ : Unit => (0 : ℝ)) x - (fun _ : Unit => (0 : ℝ)) x‖) = 0 := by
    intro x; simp [K1]
  have hfun : (fun x : Unit => ‖(fun _ : Unit => (0 : ℝ)) x - (fun _ : Unit => (0 : ℝ)) x‖ ^ 3 /
      (K1.a0 + ‖(fun _ : Unit => (0 : ℝ)) x - (fun _ : Unit => (0 : ℝ)) x‖)) =
      fun _ => (0 : ℝ) := funext hzero
  refine ⟨aestronglyMeasurable_const, aestronglyMeasurable_const, ?_, ?_, ?_⟩
  · rw [hfun]; exact integrable_const 0
  · rw [hfun]; simp
  · simp

/-- T8 hypothesis witness: `c = a = 1 > 0`, and the profile and inverse evaluate to `1` at `1`. -/
theorem witness_radial :
    (0 : ℝ) < 1 ∧ (0 : ℝ) < 1 ∧ radFlux 1 1 1 = 1 ∧ radFluxInv 1 1 1 = 1 := by
  refine ⟨one_pos, one_pos, ?_, ?_⟩
  · norm_num [radFlux]
  · have h9 : Real.sqrt 9 = (3 : ℝ) := by
      rw [Real.sqrt_eq_iff_mul_self_eq (by norm_num : (0 : ℝ) ≤ 9) (by norm_num : (0 : ℝ) ≤ 3)]
      norm_num
    norm_num [radFluxInv, h9]

end QW4.S2bWeak

/- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
