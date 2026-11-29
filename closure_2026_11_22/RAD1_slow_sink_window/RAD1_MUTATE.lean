/-
RAD1 MUTATE twin (2026-11-22). Must FAIL to compile. It claims L1 (equilibrium forever) for the cusp field
V(x) = -2 sqrt|x| with the Lipschitz hypothesis dropped. RAD1.lean L4 exhibits a solution that reaches the
equilibrium 0 in finite time, so the claim is false and the L1 proof route has no Lipschitz constant to use.
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

namespace RAD1_MUTATE

theorem cusp_equilibrium_forever (f : ℝ → ℝ)
    (hf : ∀ t, HasDerivAt f (-2 * Real.sqrt |f t|) t) (h1 : f 1 = 0) : f 0 = 0 := by
  have hc : ∀ t, HasDerivAt (fun _ : ℝ => (0 : ℝ)) (-2 * Real.sqrt |(fun _ : ℝ => (0 : ℝ)) t|) t := by
    intro t; simpa using (hasDerivAt_const t (0 : ℝ))
  have key := ODE_solution_unique_univ (v := fun _ (x : ℝ) => -2 * Real.sqrt |x|) (s := fun _ => Set.univ)
    (K := 1) (fun _ => (LipschitzWith.lipschitzOnWith (by exact?)))
    (fun t => ⟨hf t, Set.mem_univ _⟩) (fun t => ⟨hc t, Set.mem_univ _⟩) (t₀ := 1) h1
  exact congrFun key 0

end RAD1_MUTATE
