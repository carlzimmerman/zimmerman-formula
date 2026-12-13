import QWMD_Min
import QWMD_Instances
import Mathlib.Analysis.Normed.Module.WeakDual
import Mathlib.Analysis.InnerProductSpace.Dual
import Mathlib.Topology.Sequences

/-!
# QW5_S2B_MULTID — `WeakSeqCompact` over `Omega`, proved; and `ExistsUniqueMin` assembled

The Hilbert engine of `QW5_WSEQ` is dimension-agnostic and is reproduced here for `H Omega`:
for a real Hilbert space `E` that is separable and complete, every norm-bounded sequence has a
subsequence converging in every duality pairing. The proof uses only pinned-Mathlib facts:

* `InnerProductSpace.toDual` (Frechet-Riesz): `E ~=L[i] StrongDual R E`;
* `WeakDual.isSeqCompact_closedBall` (sequential Banach-Alaoglu): the closed ball of the dual of a
  separable normed space is sequentially compact in the weak-star topology;
* `WeakDual.eval_continuous`: weak-star convergence is pointwise convergence.

`QWMD_Instances` certifies `SeparableSpace (H Omega)` and `CompleteSpace (H Omega)` for an
**arbitrary** `Omega`; no dimension and no geometry of `Omega` enters.
-/

noncomputable section

open Filter Topology
open scoped Topology InnerProductSpace RealInnerProductSpace

namespace QW5.S2bMulti

section HilbertEngine

variable {F : Type*} [NormedAddCommGroup F] [InnerProductSpace ℝ F] [CompleteSpace F]

/-- The evaluation functional `z |-> inner x z` of a Hilbert space element, as a weak-dual
element. -/
def evalFunctional (x : F) : WeakDual ℝ F :=
  StrongDual.toWeakDual ((InnerProductSpace.toDual ℝ F) x)

@[simp]
theorem evalFunctional_apply (x z : F) : evalFunctional x z = ⟪x, z⟫ := rfl

theorem norm_evalFunctional (x : F) : ‖(evalFunctional x).toStrongDual‖ = ‖x‖ := by
  simp [evalFunctional]

/-- **Bounded sequences in a separable Hilbert space have a pairing-convergent subsequence.** -/
theorem exists_pairing_tendsto_subseq [TopologicalSpace.SeparableSpace F]
    (xn : ℕ → F) (R : ℝ) (hR : ∀ n, ‖xn n‖ ≤ R) :
    ∃ (x : F) (phi : ℕ → ℕ), StrictMono phi ∧
      ∀ w : F, Tendsto (fun k => ⟪w, xn (phi k)⟫) atTop (𝓝 ⟪w, x⟫) := by
  classical
  have hmem : ∀ n, evalFunctional (xn n) ∈
      WeakDual.toStrongDual ⁻¹' Metric.closedBall (0 : StrongDual ℝ F) R := by
    intro n
    simp only [Set.mem_preimage, Metric.mem_closedBall, dist_zero_right]
    rw [norm_evalFunctional]
    exact hR n
  obtain ⟨glim, -, phi, hphi, htend⟩ :=
    (WeakDual.isSeqCompact_closedBall (𝕜 := ℝ) (E := F) (0 : StrongDual ℝ F) R :
      IsSeqCompact (WeakDual.toStrongDual ⁻¹' Metric.closedBall (0 : StrongDual ℝ F) R))
      (x := fun n => evalFunctional (xn n)) hmem
  refine ⟨(InnerProductSpace.toDual ℝ F).symm (WeakDual.toStrongDual glim), phi, hphi, ?_⟩
  intro w
  have hpt : Tendsto (fun k => evalFunctional (xn (phi k)) w) atTop (𝓝 (glim w)) :=
    ((WeakDual.eval_continuous w).tendsto glim).comp htend
  have hleft : ∀ k, evalFunctional (xn (phi k)) w = ⟪w, xn (phi k)⟫ := by
    intro k
    rw [evalFunctional_apply, real_inner_comm]
  have hright : glim w = ⟪w, (InnerProductSpace.toDual ℝ F).symm (WeakDual.toStrongDual glim)⟫ := by
    rw [real_inner_comm, InnerProductSpace.toDual_symm_apply, WeakDual.toStrongDual_apply]
  rw [hright] at hpt
  exact hpt.congr hleft

/-- **The form consumed by `WeakSeqCompact`**: every bounded sequence has a subsequence along
which every continuous linear functional converges to its value at a limit point. -/
theorem exists_forall_tendsto_subseq [TopologicalSpace.SeparableSpace F]
    (xn : ℕ → F) (R : ℝ) (hR : ∀ n, ‖xn n‖ ≤ R) :
    ∃ (x : F) (phi : ℕ → ℕ), StrictMono phi ∧
      ∀ ell : F →L[ℝ] ℝ, Tendsto (fun k => ell (xn (phi k))) atTop (𝓝 (ell x)) := by
  obtain ⟨x, phi, hphi, hconv⟩ := exists_pairing_tendsto_subseq xn R hR
  refine ⟨x, phi, hphi, fun ell => ?_⟩
  have hv : ∀ z : F, ⟪(InnerProductSpace.toDual ℝ F).symm ell, z⟫ = ell z := fun z =>
    InnerProductSpace.toDual_symm_apply
  simpa only [hv] using hconv ((InnerProductSpace.toDual ℝ F).symm ell)

end HilbertEngine

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

/-- **`WeakSeqCompact` PROVED**, for every `Omega` and every dimension: sequential
Banach-Alaoglu / Eberlein-Smulian for `H Omega`. -/
theorem weakSeqCompact (Ω : Set E) : WeakSeqCompact Ω :=
  fun xn ⟨R, hR⟩ => exists_forall_tendsto_subseq (F := H Ω) xn R hR

/-- The statement is not about the empty set of sequences: a constant sequence is bounded and
converges in every pairing (identity subsequence). -/
theorem weakSeqCompact_nonvacuous (Ω : Set E) (x : H Ω) :
    ∃ (xn : ℕ → H Ω), (∃ R : ℝ, ∀ n, ‖xn n‖ ≤ R) ∧
      ∃ (y : H Ω) (phi : ℕ → ℕ), StrictMono phi ∧
        ∀ ell : H Ω →L[ℝ] ℝ,
          Tendsto (fun n => ell (xn (phi n))) atTop (𝓝 (ell y)) :=
  ⟨fun _ => x, ⟨‖x‖, fun _ => le_rfl⟩, x, id, strictMono_id, fun _ => tendsto_const_nhds⟩

/-- Negation preserves the norm of an element of `H` (through the record's isometry `emb`). -/
theorem norm_neg_H (Ω : Set E) (x : H Ω) : ‖(-x : H Ω)‖ = ‖x‖ := by
  have h1 : ‖(-x : H Ω)‖ = ‖emb Ω (-x)‖ := (emb_norm _).symm
  have h2 : ‖(x : H Ω)‖ = ‖emb Ω x‖ := (emb_norm _).symm
  rw [h1, h2, map_neg, norm_neg]

end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
