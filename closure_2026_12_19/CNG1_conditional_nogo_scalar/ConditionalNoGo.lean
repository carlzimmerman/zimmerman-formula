import Mathlib

/-!
# CNG1 — conditional no-go for class S (Lean certificate)

Scope: **mathematics only**, zero unfinished proofs, **no `axiom` declarations**.

Certified:
* `every_mond_mu_increases`: ANY interpolating function μ with the deep limit μ(x)/x → 1
  (x → 0⁺), the Newtonian limit μ(x) → 1 (x → ∞), positivity, and differentiability on
  (0, ∞) has a point ξ > 0 with μ'(ξ) > 0 and fluctuation speed² c∥² = 1 + ξμ'(ξ)/μ(ξ) > 1.
* `chain_rule_ratio`: 2Y F''/F' = x μ'/μ when F'(Y) = μ(√Y/a0).
* `deep_speed_two`: μ = x gives c∥² = 2.
* `conditional_nogo`: from the premise **P-AADNR, taken as an explicit hypothesis**
  (superluminal somewhere ⇒ no UV completion with an analytic S-matrix), no admissible μ
  has such a completion.

NOT certified: P-AADNR itself (Adams et al. 2006, contested; see CNG1_RESULT.md), the
dispersion relation's derivation from the Lagrangian (sympy, `cng1_conditional_nogo.py`),
or anything about Lorentz-violating, medium, multi-field, Galileon or non-local realisations.
-/

namespace ConditionalNoGo

open Filter Topology Set

/-- Fluctuation speed² along the background gradient, c∥² = 1 + x μ'(x)/μ(x). -/
noncomputable def c2par (μ : ℝ → ℝ) (x : ℝ) : ℝ := 1 + x * deriv μ x / μ x

/-- The admissible class: MOND limits, μ > 0, differentiable on (0, ∞). -/
structure Admissible (μ : ℝ → ℝ) : Prop where
  pos : ∀ x, 0 < x → 0 < μ x
  diff : DifferentiableOn ℝ μ (Ioi 0)
  deep : Tendsto (fun x => μ x / x) (𝓝[>] 0) (𝓝 1)
  newton : Tendsto μ atTop (𝓝 1)

/-- C2: superluminal wherever μ increases. -/
theorem superluminal_of_increasing {μ : ℝ → ℝ} {ξ : ℝ} (hξ : 0 < ξ) (hμ : 0 < μ ξ)
    (hd : 0 < deriv μ ξ) : 1 < c2par μ ξ := by
  unfold c2par
  have : 0 < ξ * deriv μ ξ / μ ξ := by positivity
  linarith

/-- C3: every admissible μ increases somewhere, hence is superluminal somewhere. -/
theorem every_mond_mu_increases {μ : ℝ → ℝ} (h : Admissible μ) :
    ∃ ξ, 0 < ξ ∧ 0 < deriv μ ξ ∧ 1 < c2par μ ξ := by
  -- a small point x₁ with μ x₁ < 1/2
  have e1 : ∀ᶠ x in 𝓝[>] (0:ℝ), μ x / x < 2 := h.deep.eventually (gt_mem_nhds (by norm_num))
  have e2 : ∀ᶠ x in 𝓝[>] (0:ℝ), x < 1/4 :=
    nhdsWithin_le_nhds (gt_mem_nhds (by norm_num : (0:ℝ) < 1/4))
  have e3 : ∀ᶠ x in 𝓝[>] (0:ℝ), 0 < x := self_mem_nhdsWithin
  obtain ⟨x₁, h11, h12, h13⟩ := (e1.and (e2.and e3)).exists
  have hμ1 : μ x₁ < 1/2 := by
    have := (div_lt_iff₀ h13).mp h11
    linarith
  -- a large point x₂ > x₁ with μ x₂ > 1/2
  have f1 : ∀ᶠ x in atTop, (1/2 : ℝ) < μ x := h.newton.eventually (lt_mem_nhds (by norm_num))
  have f2 : ∀ᶠ x in atTop, x₁ < x := eventually_gt_atTop x₁
  obtain ⟨x₂, h21, h22⟩ := (f1.and f2).exists
  -- mean value theorem on [x₁, x₂] ⊂ (0, ∞)
  have hsub : Icc x₁ x₂ ⊆ Ioi 0 := fun y hy => lt_of_lt_of_le h13 hy.1
  obtain ⟨ξ, hξ, hder⟩ := exists_deriv_eq_slope μ h22
    ((h.diff.mono hsub).continuousOn) (h.diff.mono (Ioo_subset_Icc_self.trans hsub))
  have hξpos : 0 < ξ := lt_trans h13 hξ.1
  have hd : 0 < deriv μ ξ := by
    rw [hder]; apply div_pos <;> linarith
  exact ⟨ξ, hξpos, hd, superluminal_of_increasing hξpos (h.pos ξ hξpos) hd⟩

/-- C1 chain rule: with s = √Y > 0, F'' = μ'/(2 a0 s), x = s/a0: 2Y F''/F' = x μ'/μ. -/
theorem chain_rule_ratio {s a0 m m' : ℝ} (hs : 0 < s) (ha : 0 < a0) (hm : 0 < m) :
    2 * s^2 * (m' / (2 * a0 * s)) / m = (s / a0) * m' / m := by
  field_simp

/-- C4: the deep-MOND function μ = x gives c∥² = 2 exactly. -/
theorem deep_speed_two {x : ℝ} (hx : 0 < x) : c2par (fun t => t) x = 2 := by
  unfold c2par
  simp only [deriv_id'']
  field_simp; ring

/-- The simple μ = x/(1+x) is admissible-type positive and superluminal at every x > 0:
c∥² = 1 + 1/(1+x). -/
theorem simple_speed {x : ℝ} (hx : 0 ≤ x) : 1 < 1 + 1 / (1 + x) := by
  have : 0 < 1 / (1 + x) := by positivity
  linarith

/-- The conditional no-go.  `UVAnalytic μ` is the proposition "the class-S theory with
interpolating function μ has a UV completion whose S-matrix obeys canonical analyticity"
(local QFT or perturbative string theory, by Adams et al.'s scope).  The premise P-AADNR is
an explicit hypothesis, not an axiom. -/
theorem conditional_nogo (UVAnalytic : (ℝ → ℝ) → Prop)
    (P_AADNR : ∀ μ : ℝ → ℝ, (∃ ξ, 0 < ξ ∧ 1 < c2par μ ξ) → ¬ UVAnalytic μ) :
    ∀ μ : ℝ → ℝ, Admissible μ → ¬ UVAnalytic μ := by
  intro μ hμ
  obtain ⟨ξ, hξ, -, hc⟩ := every_mond_mu_increases hμ
  exact P_AADNR μ ⟨ξ, hξ, hc⟩

end ConditionalNoGo

#print axioms ConditionalNoGo.superluminal_of_increasing
#print axioms ConditionalNoGo.every_mond_mu_increases
#print axioms ConditionalNoGo.chain_rule_ratio
#print axioms ConditionalNoGo.deep_speed_two
#print axioms ConditionalNoGo.simple_speed
#print axioms ConditionalNoGo.conditional_nogo
