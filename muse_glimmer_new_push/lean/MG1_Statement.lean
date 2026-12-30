-- MG1 skeleton: maximality of the law g_N = g^2/(a0+g).
-- Statements only. Proofs are TODO. Do not quote as proved.
import Mathlib

namespace MG1

/-- The law's kernel: g_N = g^2/(a0+g). -/
noncomputable def lawKernel (a0 g : ℝ) : ℝ := g ^ 2 / (a0 + g)

/-- MG1.1: the law is below the pull, and above g^2/(a0+g) only if it
    exceeds the pull. (Cheap; one line of algebra.) -/
theorem law_below_pull {a0 g : ℝ} (ha0 : 0 < a0) (hg : 0 < g) :
    lawKernel a0 g < g := by sorry

/-- MG1.2 (the real one): among monotone functions h with h(g) ≤ g and
    h(g)/g → 0 at rate g/a0, the law is maximal. Statement to be made
    precise: for every such h, h(g) ≤ lawKernel a0 g for all g > 0. -/
theorem law_maximal {a0 : ℝ} (ha0 : 0 < a0) :
    ∀ h : ℝ → ℝ, Monotone h → (∀ g, 0 < g → h g ≤ g) →
      (∀ g, 0 < g → h g ≤ lawKernel a0 g) := by sorry

end MG1
