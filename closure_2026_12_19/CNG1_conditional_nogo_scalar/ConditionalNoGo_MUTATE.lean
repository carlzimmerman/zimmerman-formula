import Mathlib
/-! CNG1 mutation: each statement is FALSE or unprovable and must fail to elaborate (exit 1). -/
namespace ConditionalNoGoMutate
open Filter Topology

noncomputable def c2par (μ : ℝ → ℝ) (x : ℝ) : ℝ := 1 + x * deriv μ x / μ x

/-- false: deep-MOND speed² is 2, not 1 -/
theorem deep_speed_one {x : ℝ} (hx : 0 < x) : c2par (fun t => t) x = 1 := by
  unfold c2par; simp only [deriv_id'']; field_simp

/-- unprovable: the no-go WITHOUT the premise P-AADNR -/
theorem nogo_without_premise (UVAnalytic : (ℝ → ℝ) → Prop) :
    ∀ μ : ℝ → ℝ, Tendsto μ atTop (𝓝 1) → ¬ UVAnalytic μ := by
  intro μ _ h; exact h

/-- false: the simple μ is subluminal -/
theorem simple_subluminal : (1:ℝ) + 1 / (1 + 1) < 1 := by norm_num

end ConditionalNoGoMutate
