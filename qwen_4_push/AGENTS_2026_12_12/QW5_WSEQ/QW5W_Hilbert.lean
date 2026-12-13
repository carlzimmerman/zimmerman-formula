import Mathlib.Analysis.Normed.Module.WeakDual
import Mathlib.Analysis.InnerProductSpace.Dual
import Mathlib.Topology.Sequences

/-!
# QW5_WSEQ — the Hilbert-space engine: bounded sequences have weakly convergent subsequences

For a real Hilbert space `E` that is separable and complete, every norm-bounded sequence has a
subsequence converging in every duality pairing. The proof uses only pinned-Mathlib facts:

* `InnerProductSpace.toDual` (Fréchet–Riesz): `E ≃ₗᵢ⋆[ℝ] StrongDual ℝ E`;
* `WeakDual.isSeqCompact_closedBall` (sequential Banach–Alaoglu): the closed ball of the dual of a
  separable normed space is sequentially compact in the weak-star topology;
* `WeakDual.eval_continuous`: weak-star convergence is pointwise convergence.

The Riesz equivalence turns the weak-star limit of the functionals `z ↦ ⟪z, xn n⟫` into an element
`x`, and the pointwise convergence becomes `⟪z, xn (φ k)⟫ → ⟪z, x⟫`. Since every continuous linear
functional on a Hilbert space is `z ↦ ⟪v, z⟫` for a unique `v`, this is exactly weak convergence.
-/

noncomputable section

open Filter Topology
open scoped InnerProductSpace RealInnerProductSpace

namespace QW5.Wseq

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]

/-- The evaluation functional `z ↦ ⟪x, z⟫` of a Hilbert space element, as a weak-dual element. -/
def evalFunctional (x : E) : WeakDual ℝ E :=
  StrongDual.toWeakDual ((InnerProductSpace.toDual ℝ E) x)

@[simp]
theorem evalFunctional_apply (x z : E) : evalFunctional x z = ⟪x, z⟫ := rfl

theorem norm_evalFunctional (x : E) : ‖(evalFunctional x).toStrongDual‖ = ‖x‖ := by
  simp [evalFunctional]

/-- **Bounded sequences in a separable Hilbert space have a pairing-convergent subsequence.** -/
theorem exists_pairing_tendsto_subseq [TopologicalSpace.SeparableSpace E]
    (xn : ℕ → E) (R : ℝ) (hR : ∀ n, ‖xn n‖ ≤ R) :
    ∃ (x : E) (phi : ℕ → ℕ), StrictMono phi ∧
      ∀ w : E, Tendsto (fun k => ⟪w, xn (phi k)⟫) atTop (𝓝 ⟪w, x⟫) := by
  classical
  have hmem : ∀ n, evalFunctional (xn n) ∈
      WeakDual.toStrongDual ⁻¹' Metric.closedBall (0 : StrongDual ℝ E) R := by
    intro n
    simp only [Set.mem_preimage, Metric.mem_closedBall, dist_zero_right]
    rw [norm_evalFunctional]
    exact hR n
  obtain ⟨glim, -, phi, hphi, htend⟩ :=
    (WeakDual.isSeqCompact_closedBall (𝕜 := ℝ) (E := E) (0 : StrongDual ℝ E) R :
      IsSeqCompact (WeakDual.toStrongDual ⁻¹' Metric.closedBall (0 : StrongDual ℝ E) R))
      (x := fun n => evalFunctional (xn n)) hmem
  refine ⟨(InnerProductSpace.toDual ℝ E).symm (WeakDual.toStrongDual glim), phi, hphi, ?_⟩
  intro w
  have hpt : Tendsto (fun k => evalFunctional (xn (phi k)) w) atTop (𝓝 (glim w)) :=
    ((WeakDual.eval_continuous w).tendsto glim).comp htend
  have hleft : ∀ k, evalFunctional (xn (phi k)) w = ⟪w, xn (phi k)⟫ := by
    intro k
    rw [evalFunctional_apply, real_inner_comm]
  have hright : glim w = ⟪w, (InnerProductSpace.toDual ℝ E).symm (WeakDual.toStrongDual glim)⟫ := by
    rw [real_inner_comm, InnerProductSpace.toDual_symm_apply, WeakDual.toStrongDual_apply]
  rw [hright] at hpt
  exact hpt.congr hleft

/-- **The form consumed by `WeakSeqCompact`**: every bounded sequence has a subsequence along which
every continuous linear functional converges to its value at a limit point. -/
theorem exists_forall_tendsto_subseq [TopologicalSpace.SeparableSpace E]
    (xn : ℕ → E) (R : ℝ) (hR : ∀ n, ‖xn n‖ ≤ R) :
    ∃ (x : E) (phi : ℕ → ℕ), StrictMono phi ∧
      ∀ ell : E →L[ℝ] ℝ, Tendsto (fun k => ell (xn (phi k))) atTop (𝓝 (ell x)) := by
  obtain ⟨x, phi, hphi, hconv⟩ := exists_pairing_tendsto_subseq xn R hR
  refine ⟨x, phi, hphi, fun ell => ?_⟩
  have hv : ∀ z : E, ⟪(InnerProductSpace.toDual ℝ E).symm ell, z⟫ = ell z := fun z =>
    InnerProductSpace.toDual_symm_apply
  simpa only [hv] using hconv ((InnerProductSpace.toDual ℝ E).symm ell)

end QW5.Wseq
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
