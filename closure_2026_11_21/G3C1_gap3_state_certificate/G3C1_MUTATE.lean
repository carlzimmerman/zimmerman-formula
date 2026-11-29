/-
G3C1 MUTATE twin: claims that one mass-independent gain lifts the canonical 9.0 dwarf (0.5504) to 0.794 while keeping
the 10.45 giant (1.163) at or below 1.26. It must FAIL to compile (exit 1). kappa = 1/2 FITTED; not theory closed.
-/
import Mathlib

namespace G3C1_MUTATE

theorem uniform_gain_exists : ∃ G : ℝ, 0 < G ∧ (0.794 : ℝ) ≤ G * 0.5504 ∧ G * 1.163 ≤ (1.26 : ℝ) :=
  ⟨1.45, by norm_num, by norm_num, by norm_num⟩

end G3C1_MUTATE
