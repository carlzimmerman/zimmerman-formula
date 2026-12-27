import Mathlib

/-! SPS2: a soft switch S in [0, 1] of cold dark energy between a calm state (S = 1, the galaxy law)
and a stirred state (S = 0, an ordinary cold halo). Everything below is a mathematical consequence
of the hypotheses written in each statement; nothing here says that nature works this way. -/

open Filter Topology

noncomputable section

namespace SPS2

/-- the blended pull at one radius -/
def blend (s a b : ℝ) : ℝ := s * a + (1 - s) * b

/-- the blended pull as a function of radius -/
def geff (S gL gH : ℝ → ℝ) : ℝ → ℝ := fun r => blend (S r) (gL r) (gH r)

/-! ## The statements, frozen in FROZEN_CRITERIA.md -/

/-- A1: no overshoot at the edge -/
def StmtA1 : Prop :=
  ∀ S gL gH : ℝ → ℝ, (∀ r, 0 ≤ S r ∧ S r ≤ 1) →
    ∀ r, min (gL r) (gH r) ≤ geff S gL gH r ∧ geff S gL gH r ≤ max (gL r) (gH r)

/-- A2: smoothness carries over (continuous, differentiable, ContDiff of any order n) -/
def StmtA2 : Prop :=
  ∀ S gL gH : ℝ → ℝ,
    (Continuous S → Continuous gL → Continuous gH → Continuous (geff S gL gH)) ∧
    (Differentiable ℝ S → Differentiable ℝ gL → Differentiable ℝ gH → Differentiable ℝ (geff S gL gH)) ∧
    (∀ n : WithTop ℕ∞, ContDiff ℝ n S → ContDiff ℝ n gL → ContDiff ℝ n gH → ContDiff ℝ n (geff S gL gH))

/-- A3: the slope of the blend and its bound -/
def StmtA3 : Prop :=
  ∀ (S gL gH : ℝ → ℝ) (r dS dL dH : ℝ), 0 ≤ S r → S r ≤ 1 →
    HasDerivAt S dS r → HasDerivAt gL dL r → HasDerivAt gH dH r →
    HasDerivAt (geff S gL gH) (dS * (gL r - gH r) + S r * dL + (1 - S r) * dH) r ∧
    |dS * (gL r - gH r) + S r * dL + (1 - S r) * dH| ≤ |dS| * |gL r - gH r| + max |dL| |dH|

/-- B1: the cold density splits into calm and stirred parts that add up, pointwise and in total -/
def StmtB1 : Prop :=
  (∀ s ρ : ℝ, s * ρ + (1 - s) * ρ = ρ) ∧
  (∀ s ρ : ℝ, 0 ≤ s → s ≤ 1 → 0 ≤ ρ → 0 ≤ s * ρ ∧ 0 ≤ (1 - s) * ρ) ∧
  (∀ {X : Type} [MeasurableSpace X] (μ : MeasureTheory.Measure X) (S ρ : X → ℝ),
    MeasureTheory.Integrable ρ μ → MeasureTheory.Integrable (fun x => S x * ρ x) μ →
    (∫ x, S x * ρ x ∂μ) + (∫ x, (1 - S x) * ρ x ∂μ) = ∫ x, ρ x ∂μ)

/-- B2: no double counting -/
def StmtB2 : Prop :=
  ∀ s gN eL eH : ℝ, 0 ≤ s → s ≤ 1 →
    gN + blend s eL eH ≤ gN + max eL eH ∧
    (0 < eL → 0 < eH → gN + blend s eL eH < gN + eL + eH)

/-- the law in its interpolated form, nu given as a hypothesis -/
def gLaw (nu : ℝ → ℝ) (a0 : ℝ) (gN : ℝ → ℝ) : ℝ → ℝ := fun r => nu (gN r / a0) * gN r

/-- the Newtonian pull of a cold halo -/
def gHalo (gN gdm : ℝ → ℝ) : ℝ → ℝ := fun r => gN r + gdm r

/-- C1: the two limits -/
def StmtC1 : Prop :=
  ∀ (nu : ℝ → ℝ) (a0 : ℝ) (gN gdm : ℝ → ℝ),
    geff (fun _ => 1) (gLaw nu a0 gN) (gHalo gN gdm) = gLaw nu a0 gN ∧
    geff (fun _ => 0) (gLaw nu a0 gN) (gHalo gN gdm) = gHalo gN gdm

/-- C2: never weaker than Newton -/
def StmtC2 : Prop :=
  ∀ (nu : ℝ → ℝ) (a0 : ℝ) (S gN gdm : ℝ → ℝ), (∀ y, 0 ≤ y → 1 ≤ nu y) → 0 < a0 →
    ∀ r, 0 ≤ gN r → 0 ≤ gdm r → 0 ≤ S r → S r ≤ 1 →
      gN r ≤ geff S (gLaw nu a0 gN) (gHalo gN gdm) r

/-- C3: deep in the calm zone the pull goes to the law -/
def StmtC3 : Prop :=
  ∀ {α : Type} (l : Filter α) (S gL gH : α → ℝ) (M : ℝ),
    Tendsto S l (𝓝 1) → (∀ᶠ x in l, |gH x - gL x| ≤ M) →
    Tendsto (fun x => blend (S x) (gL x) (gH x) - gL x) l (𝓝 0)

/-- D1: the potentials are equal exactly when there is no anisotropic stress -/
def StmtD1 : Prop :=
  ∀ k a G ρp σ Φ Ψ : ℝ, k ≠ 0 → a ≠ 0 → G ≠ 0 → ρp ≠ 0 →
    k ^ 2 * (Φ - Ψ) = 12 * Real.pi * G * a ^ 2 * ρp * σ → (Φ = Ψ ↔ σ = 0)

/-- D2: lensing potential over the dynamical one -/
def StmtD2 : Prop :=
  ∀ k a G ρp σ Φ Ψ : ℝ, k ≠ 0 → Ψ ≠ 0 →
    k ^ 2 * (Φ - Ψ) = 12 * Real.pi * G * a ^ 2 * ρp * σ →
    (Φ + Ψ) / (2 * Ψ) = 1 + 6 * Real.pi * G * a ^ 2 * ρp * σ / (k ^ 2 * Ψ)

/-! ## Proofs -/

lemma blend_between {s a b : ℝ} (h0 : 0 ≤ s) (h1 : s ≤ 1) :
    min a b ≤ blend s a b ∧ blend s a b ≤ max a b := by
  unfold blend
  have h2 : 0 ≤ 1 - s := by linarith
  constructor
  · have ha : min a b ≤ a := min_le_left a b
    have hb : min a b ≤ b := min_le_right a b
    nlinarith [mul_le_mul_of_nonneg_left ha h0, mul_le_mul_of_nonneg_left hb h2]
  · have ha : a ≤ max a b := le_max_left a b
    have hb : b ≤ max a b := le_max_right a b
    nlinarith [mul_le_mul_of_nonneg_left ha h0, mul_le_mul_of_nonneg_left hb h2]

theorem a1 : StmtA1 := fun S gL gH hS r => blend_between (hS r).1 (hS r).2

theorem a2 : StmtA2 := by
  intro S gL gH
  refine ⟨fun hS hL hH => ?_, fun hS hL hH => ?_, fun n hS hL hH => ?_⟩
  · unfold geff blend; fun_prop
  · unfold geff blend; fun_prop
  · unfold geff blend
    exact (hS.mul hL).add ((contDiff_const.sub hS).mul hH)

theorem a3 : StmtA3 := by
  intro S gL gH r dS dL dH h0 h1 hS hL hH
  have h2 : 0 ≤ 1 - S r := by linarith
  refine ⟨?_, ?_⟩
  · have e := (hS.mul hL).add ((hS.const_sub 1).mul hH)
    have hf : geff S gL gH = fun x => S x * gL x + (1 - S x) * gH x := rfl
    rw [hf]
    exact e.congr_deriv (by ring)
  · have hm : S r * |dL| + (1 - S r) * |dH| ≤ max |dL| |dH| := (blend_between h0 h1).2
    calc |dS * (gL r - gH r) + S r * dL + (1 - S r) * dH|
        ≤ |dS * (gL r - gH r)| + |S r * dL| + |(1 - S r) * dH| := abs_add_three _ _ _
      _ = |dS| * |gL r - gH r| + (S r * |dL| + (1 - S r) * |dH|) := by
          rw [abs_mul, abs_mul, abs_mul, abs_of_nonneg h0, abs_of_nonneg h2]; ring
      _ ≤ |dS| * |gL r - gH r| + max |dL| |dH| := by linarith

theorem b1 : StmtB1 := by
  refine ⟨fun s ρ => by ring, fun s ρ h0 h1 hρ => ⟨mul_nonneg h0 hρ, mul_nonneg (by linarith) hρ⟩, ?_⟩
  intro X _ μ S ρ hρ hSρ
  have e : (fun x => (1 - S x) * ρ x) = fun x => ρ x - S x * ρ x := by funext x; ring
  rw [e, MeasureTheory.integral_sub hρ hSρ]
  ring

theorem b2 : StmtB2 := by
  intro s gN eL eH h0 h1
  refine ⟨by linarith [(blend_between (a := eL) (b := eH) h0 h1).2], fun hL hH => ?_⟩
  unfold blend
  have hm : 0 < min eL eH := lt_min hL hH
  have h2 : 0 ≤ 1 - s := by linarith
  nlinarith [mul_le_mul_of_nonneg_left (min_le_left eL eH) h2,
    mul_le_mul_of_nonneg_left (min_le_right eL eH) h0]

theorem c1 : StmtC1 := by
  intro nu a0 gN gdm
  refine ⟨?_, ?_⟩ <;> funext r <;> simp [geff, blend]

theorem c2 : StmtC2 := by
  intro nu a0 S gN gdm hnu ha0 r hN hdm h0 h1
  have hy : 0 ≤ gN r / a0 := div_nonneg hN ha0.le
  have hL : gN r ≤ gLaw nu a0 gN r := by
    unfold gLaw; nlinarith [hnu _ hy]
  have hH : gN r ≤ gHalo gN gdm r := by unfold gHalo; linarith
  exact le_trans (le_min hL hH) (blend_between h0 h1).1

theorem c3 : StmtC3 := by
  intro α l S gL gH M hS hM
  have e : (fun x => blend (S x) (gL x) (gH x) - gL x) = fun x => (1 - S x) * (gH x - gL x) := by
    funext x; unfold blend; ring
  rw [e]
  have h1 : Tendsto (fun x => 1 - S x) l (𝓝 0) := by
    simpa using (tendsto_const_nhds (x := (1 : ℝ))).sub hS
  have hb : IsBoundedUnder (· ≤ ·) l (fun x => ‖gH x - gL x‖) :=
    ⟨M, by simpa [Real.norm_eq_abs] using hM⟩
  exact h1.zero_mul_isBoundedUnder_le hb

theorem d1 : StmtD1 := by
  intro k a G ρp σ Φ Ψ hk ha hG hρ h
  have hk2 : k ^ 2 ≠ 0 := pow_ne_zero 2 hk
  have hc : 12 * Real.pi * G * a ^ 2 * ρp ≠ 0 := by
    have := Real.pi_pos.ne'
    have := pow_ne_zero 2 ha
    positivity
  constructor
  · intro e
    rw [e, sub_self, mul_zero] at h
    rcases mul_eq_zero.mp h.symm with h' | h'
    · exact absurd h' hc
    · exact h'
  · intro e
    rw [e, mul_zero] at h
    have := (mul_eq_zero.mp h).resolve_left hk2
    linarith

theorem d2 : StmtD2 := by
  intro k a G ρp σ Φ Ψ hk hΨ h
  have hk2 : k ^ 2 ≠ 0 := pow_ne_zero 2 hk
  have hΦ : Φ = Ψ + 12 * Real.pi * G * a ^ 2 * ρp * σ / k ^ 2 := by
    field_simp; linarith
  rw [hΦ]
  field_simp
  ring

/-- the whole lane in one statement -/
theorem all : StmtA1 ∧ StmtA2 ∧ StmtA3 ∧ StmtB1 ∧ StmtB2 ∧ StmtC1 ∧ StmtC2 ∧ StmtC3 ∧ StmtD1 ∧ StmtD2 :=
  ⟨a1, a2, a3, b1, b2, c1, c2, c3, d1, d2⟩

/-! ## The six altered statements, and Lean proofs that each is false -/

def MutM1 : Prop :=
  ∀ S gL gH : ℝ → ℝ, (∀ r, 0 ≤ S r ∧ S r ≤ 2) →
    ∀ r, min (gL r) (gH r) ≤ geff S gL gH r ∧ geff S gL gH r ≤ max (gL r) (gH r)

def MutM2 : Prop :=
  ∀ k a G ρp σ Φ Ψ : ℝ, k ≠ 0 → Ψ ≠ 0 →
    k ^ 2 * (Φ - Ψ) = 12 * Real.pi * G * a ^ 2 * ρp * σ →
    (Φ + Ψ) / (2 * Ψ) = 1 - 6 * Real.pi * G * a ^ 2 * ρp * σ / (k ^ 2 * Ψ)

def MutM3 : Prop :=
  ∀ S gL gH : ℝ → ℝ, (∀ r, 0 ≤ S r ∧ S r ≤ 1) →
    ∀ r, S r * gL r + gH r ≤ max (gL r) (gH r)

def MutM4 : Prop :=
  ∀ k a G ρp σ Φ Ψ : ℝ, k ≠ 0 → a ≠ 0 → G ≠ 0 →
    k ^ 2 * (Φ - Ψ) = 12 * Real.pi * G * a ^ 2 * ρp * σ → (Φ = Ψ → σ = 0)

def MutM5 : Prop :=
  ∀ (S gL gH : ℝ → ℝ) (r dS dL dH : ℝ), 0 ≤ S r → S r ≤ 1 →
    HasDerivAt S dS r → HasDerivAt gL dL r → HasDerivAt gH dH r →
    |dS * (gL r - gH r) + S r * dL + (1 - S r) * dH| ≤ max |dL| |dH|

def MutM6 : Prop :=
  ∀ (nu : ℝ → ℝ) (a0 : ℝ) (gN gdm : ℝ → ℝ),
    geff (fun _ => 1) (gLaw nu a0 gN) (gHalo gN gdm) = gHalo gN gdm

theorem M1_false : ¬ MutM1 := by
  intro h
  have := (h (fun _ => 2) (fun _ => 1) (fun _ => 0) (fun _ => ⟨by norm_num, le_refl _⟩) 0).2
  norm_num [geff, blend] at this

theorem M2_false : ¬ MutM2 := by
  intro h
  -- k = 1, a = 1, G = 1, ρp = 1, σ = 1, Ψ = 1, Φ = 1 + 12π
  have := h 1 1 1 1 1 (1 + 12 * Real.pi) 1 one_ne_zero one_ne_zero (by ring)
  have hp := Real.pi_pos
  field_simp at this
  nlinarith

theorem M3_false : ¬ MutM3 := by
  intro h
  have := h (fun _ => 1) (fun _ => 1) (fun _ => 1) (fun _ => ⟨by norm_num, le_refl _⟩) 0
  norm_num at this

theorem M4_false : ¬ MutM4 := by
  intro h
  have := h 1 1 1 0 1 0 0 one_ne_zero one_ne_zero one_ne_zero (by ring) rfl
  norm_num at this

theorem M5_false : ¬ MutM5 := by
  intro h
  have := h (fun r => r) (fun _ => 1) (fun _ => 0) (1 / 2) 1 0 0 (by norm_num) (by norm_num)
    (hasDerivAt_id _) (hasDerivAt_const _ _) (hasDerivAt_const _ _)
  norm_num at this

theorem M6_false : ¬ MutM6 := by
  intro h
  have := congrFun (h (fun _ => 1) 1 (fun _ => 0) (fun _ => 1)) 0
  simp [geff, blend, gLaw, gHalo] at this

end SPS2

end

#print axioms SPS2.a1
#print axioms SPS2.a2
#print axioms SPS2.a3
#print axioms SPS2.b1
#print axioms SPS2.b2
#print axioms SPS2.c1
#print axioms SPS2.c2
#print axioms SPS2.c3
#print axioms SPS2.d1
#print axioms SPS2.d2
#print axioms SPS2.all
#print axioms SPS2.M1_false
#print axioms SPS2.M2_false
#print axioms SPS2.M3_false
#print axioms SPS2.M4_false
#print axioms SPS2.M5_false
#print axioms SPS2.M6_false
