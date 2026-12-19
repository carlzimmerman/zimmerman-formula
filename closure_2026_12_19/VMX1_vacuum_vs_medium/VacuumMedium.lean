import Mathlib

/-!
# VMX1 — vacuum vs medium (Lean certificate)

Scope: **mathematics only**, zero unfinished proofs, no new axioms.  This file certifies
the algebraic and logical skeleton of VMX1.  It does NOT certify any physical premise:
that the data are as the record reports, that superluminality around a background is or
is not forbidden for causal UV completions, or that the Berezhiani–Khoury superfluid is
realised in nature.  In particular it certifies **no** statement about string theory;
`nogo_needs_all_three` shows what any such statement would have to assume.
-/

namespace VacuumMedium

open Filter Topology

/-! ## T1 — flat limit: a0 → 0 and the deep-regime radius → ∞ as ρ → 0⁺ -/

/-- a0 = κ c √(G ρ). -/
noncomputable def a0 (κ c G ρ : ℝ) : ℝ := κ * c * Real.sqrt (G * ρ)

theorem a0_tendsto_zero (κ c G : ℝ) :
    Tendsto (fun ρ => a0 κ c G ρ) (𝓝[>] 0) (𝓝 0) := by
  have h : Tendsto (fun ρ : ℝ => κ * c * Real.sqrt (G * ρ)) (𝓝 0) (𝓝 (κ * c * Real.sqrt (G * 0))) := by
    apply Tendsto.const_mul
    exact (Real.continuous_sqrt.comp (continuous_const.mul continuous_id)).tendsto 0
  simp only [mul_zero, Real.sqrt_zero] at h
  exact h.mono_left nhdsWithin_le_nhds

theorem a0_pos {κ c G ρ : ℝ} (hκ : 0 < κ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) :
    0 < a0 κ c G ρ := by
  unfold a0; have := Real.sqrt_pos.mpr (mul_pos hG hρ); positivity

/-- Square of the deep-regime radius, r_M² = G M / a0. It exceeds any bound as ρ → 0⁺. -/
theorem deep_radius_unbounded {κ c G M : ℝ} (hκ : 0 < κ) (hc : 0 < c) (hG : 0 < G)
    (hM : 0 < M) (B : ℝ) : ∃ ρ > 0, B < G * M / a0 κ c G ρ := by
  have hGM : 0 < G * M := mul_pos hG hM
  -- choose ρ with a0 small: a0 < G M / (|B| + 1)
  have hε : 0 < G * M / (|B| + 1) := div_pos hGM (by positivity)
  have ht := a0_tendsto_zero κ c G
  have hev : ∀ᶠ ρ in 𝓝[>] (0:ℝ), a0 κ c G ρ < G * M / (|B| + 1) :=
    ht.eventually (gt_mem_nhds hε)
  have hpos : ∀ᶠ ρ in 𝓝[>] (0:ℝ), 0 < ρ := self_mem_nhdsWithin
  obtain ⟨ρ, h1, h2⟩ := (hev.and hpos).exists
  refine ⟨ρ, h2, ?_⟩
  have ha := a0_pos hκ hc hG h2
  have key : |B| + 1 < G * M / a0 κ c G ρ := by
    rw [lt_div_iff₀ ha]
    rw [lt_div_iff₀ (by positivity)] at h1
    linarith
  linarith [le_abs_self B]

/-! ## T2(a) — the deep-MOND kinetic term Y^{3/2} has F'' = (3/4) Y^{-1/2}, unbounded near 0 -/

theorem F2_unbounded (B : ℝ) : ∃ s : ℝ, 0 < s ∧ s < 1 ∧ B < (3/4) / s := by
  refine ⟨min (1/2) (3 / (4 * (|B| + 1))), by positivity, ?_, ?_⟩
  · exact lt_of_le_of_lt (min_le_left _ _) (by norm_num)
  · have hs : 0 < min (1/2 : ℝ) (3 / (4 * (|B| + 1))) := by positivity
    have hle : min (1/2 : ℝ) (3 / (4 * (|B| + 1))) ≤ 3 / (4 * (|B| + 1)) := min_le_right _ _
    rw [lt_div_iff₀ hs]
    have : B * min (1/2 : ℝ) (3 / (4 * (|B| + 1))) ≤ |B| * (3 / (4 * (|B| + 1))) := by
      calc B * _ ≤ |B| * min (1/2 : ℝ) (3 / (4 * (|B| + 1))) :=
            mul_le_mul_of_nonneg_right (le_abs_self B) hs.le
        _ ≤ |B| * (3 / (4 * (|B| + 1))) := mul_le_mul_of_nonneg_left hle (abs_nonneg B)
    have h2 : |B| * (3 / (4 * (|B| + 1))) < 3/4 := by
      rw [mul_div_assoc', div_lt_iff₀ (by positivity)]; nlinarith [abs_nonneg B]
    linarith
  -- here s plays √Y, so F''(Y) = (3/4)/√Y exceeds any B for small Y > 0.

/-! ## T2(b) — fluctuation speed along the background gradient

With F'(Y) = (3/2) s and F''(Y) = (3/4)/s, s = √Y > 0, the parallel speed² is
c∥² = 1 + 2 Y F''/F' = 2: superluminal.  For the simple μ, c∥² = 1 + 1/(1+x) > 1. -/

theorem deep_speed_sq {s : ℝ} (hs : 0 < s) :
    1 + 2 * s^2 * ((3/4) / s) / ((3/2) * s) = 2 := by
  field_simp; ring

theorem simple_mu_superluminal {x : ℝ} (hx : 0 ≤ x) : 1 < 1 + 1 / (1 + x) := by
  have : 0 < 1 / (1 + x) := by positivity
  linarith

/-! ## T3 — the superfluid medium reaches any a0: a0 = α³ Λ² / M_P has a solution Λ > 0 -/

theorem medium_reaches_any_a0 {α MP a : ℝ} (hα : 0 < α) (hM : 0 < MP) (ha : 0 < a) :
    ∃ Λ > 0, α^3 * Λ^2 / MP = a := by
  refine ⟨Real.sqrt (MP * a / α^3), Real.sqrt_pos.mpr (by positivity), ?_⟩
  rw [Real.sq_sqrt (by positivity)]
  field_simp

/-! ## Verdict logic -/

inductive DataWord | vacuum | medium | unsettled
  deriving DecidableEq, Repr

inductive LaneWord | vacuumNoGo | conditionalNoGo | medium | noNoGo
  deriving DecidableEq, Repr

/-- The charter's verdict map: data word, de Sitter-valid exclusion (T2), and an
observable no medium can mimic (T3). -/
def laneWord : DataWord → Bool → Bool → LaneWord
  | .medium, _, _ => .medium
  | .vacuum, true, true => .vacuumNoGo
  | .unsettled, true, true => .conditionalNoGo
  | _, _, _ => .noNoGo

/-- Any no-go word needs BOTH theory premises; the unconditional one also needs vacuum data. -/
theorem nogo_needs_all_three (d : DataWord) (e u : Bool) :
    laneWord d e u = .vacuumNoGo → d = .vacuum ∧ e = true ∧ u = true := by
  cases d <;> cases e <;> cases u <;> simp [laneWord]

theorem conditional_needs_theory (d : DataWord) (e u : Bool) :
    laneWord d e u = .conditionalNoGo → e = true ∧ u = true := by
  cases d <;> cases e <;> cases u <;> simp [laneWord]

/-- Medium data forbid any no-go, whatever the theory says. -/
theorem medium_blocks_nogo (e u : Bool) :
    laneWord .medium e u ≠ .vacuumNoGo ∧ laneWord .medium e u ≠ .conditionalNoGo := by
  simp [laneWord]

/-- The run's inputs: DATA-MEDIUM, no exclusion, mimicable. -/
theorem vmx1_run : laneWord .medium false false = .medium := rfl

/-- Theory alone (any data except medium): no exclusion ⇒ no no-go. -/
theorem vmx1_theory_alone (d : DataWord) (u : Bool) (hd : d ≠ .medium) :
    laneWord d false u = .noNoGo := by
  cases d <;> cases u <;> simp_all [laneWord]

end VacuumMedium

#print axioms VacuumMedium.a0_tendsto_zero
#print axioms VacuumMedium.deep_radius_unbounded
#print axioms VacuumMedium.F2_unbounded
#print axioms VacuumMedium.deep_speed_sq
#print axioms VacuumMedium.simple_mu_superluminal
#print axioms VacuumMedium.medium_reaches_any_a0
#print axioms VacuumMedium.nogo_needs_all_three
#print axioms VacuumMedium.conditional_needs_theory
#print axioms VacuumMedium.medium_blocks_nogo
#print axioms VacuumMedium.vmx1_run
#print axioms VacuumMedium.vmx1_theory_alone
