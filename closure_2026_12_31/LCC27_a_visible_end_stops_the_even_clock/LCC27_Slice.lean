import LCC27_Tools

/-!
# LCC27, T1: along an even slice with a smooth centre the radius never grows faster than the length

A round slice has the metric ds^2 + R(s)^2 (round part). It is even: its bending is diag(-2k, k, k), trace zero. Einstein's constraint then
says: scalar curvature = 6 k^2 + 16 pi rho. With rho >= 0 this is >= 0, and that is all that is used of the inside.

g = R (1 - R'^2) has the slope g' = (R^2 R'/2) times the scalar curvature. Suppose R' > 1 somewhere. Go inward to the last place before it where
R' <= 1, or to the centre. There g = 0. From there on R' > 1, so g does not fall, so g >= 0 at the end, so R' <= 1 there: a contradiction.
Information only; adopts nothing; moves no gate word.
-/

open Set Filter Topology Real

namespace LCC27

noncomputable section

/-- **A round even slice along its own length s > 0, with Einstein's constraint on it** (G = c = 1).
* `R s`: the area radius; the slice has the metric ds^2 + R(s)^2 (round part). `R' s`: the slope of R.
* `k s`: the bending is diag(-2k, k, k). Its trace is zero: the slice is even.
* `ρ s`: the energy density, of any stuff, moving as it likes.
* `σ s`: the surface density of a thin shell at s, zero where there is none. A shell makes R' drop by 4 pi σ R.
* `J`: the places, countably many at most, where the density jumps or a shell sits. There R' need not have a slope.

The left side of `constraint` is the scalar curvature of the metric above. Nothing is said about the momentum. -/
structure Shape (R R' k ρ σ : ℝ → ℝ) (J : Set ℝ) : Prop where
  pos : ∀ s, 0 < s → 0 < R s
  cont : ∀ s, 0 < s → ContinuousAt R s
  slope : ∀ s, 0 < s → s ∉ J → HasDerivAt R (R' s) s
  right : ∀ s, 0 < s → Tendsto R' (𝓝[>] s) (𝓝 (R' s))
  left : ∀ s, 0 < s → Tendsto R' (𝓝[<] s) (𝓝 (R' s + 4 * π * σ s * R s))
  bent : ∀ s, 0 < s → s ∉ J → DifferentiableAt ℝ R' s
  constraint : ∀ s, 0 < s → s ∉ J →
    2 * (1 - R' s ^ 2) / R s ^ 2 - 4 * deriv R' s / R s = 6 * k s ^ 2 + 16 * π * ρ s
  breaks : J.Countable

/-- **An even slice with a smooth centre, through matter whose energy density is nowhere negative.** -/
structure EvenSlice (R R' k ρ σ : ℝ → ℝ) (J : Set ℝ) : Prop extends Shape R R' k ρ σ J where
  centre : Tendsto R (𝓝[>] 0) (𝓝 0)
  smooth : Tendsto R' (𝓝[>] 0) (𝓝 1)
  density : ∀ s, 0 < s → 0 ≤ ρ s
  shells : ∀ s, 0 < s → 0 ≤ σ s

/-- without shells R' is continuous -/
theorem Shape.slope_cont {R R' k ρ σ : ℝ → ℝ} {J : Set ℝ} (h : Shape R R' k ρ σ J) {s : ℝ} (hs : 0 < s) (h0 : σ s = 0) :
    ContinuousAt R' s := by
  have h1 := h.left s hs
  rw [h0, mul_zero, zero_mul, add_zero] at h1
  exact continuousAt_iff_continuous_left'_right'.mpr ⟨h1, h.right s hs⟩

/-- g = R (1 - R'^2) -/
def gap (R R' : ℝ → ℝ) (s : ℝ) : ℝ := R s * (1 - R' s ^ 2)

/-- **The step that carries the proof:** the slope of R (1 - R'^2) is (R^2 R'/2) times the scalar curvature, here put in by the constraint. -/
theorem gap_slope {R R' k ρ σ : ℝ → ℝ} {J : Set ℝ} (h : Shape R R' k ρ σ J) {s : ℝ} (hs : 0 < s) (hJ : s ∉ J) :
    HasDerivAt (gap R R') (R s ^ 2 * R' s / 2 * (6 * k s ^ 2 + 16 * π * ρ s)) s := by
  have hR := h.pos s hs
  have h1 := (h.slope s hs hJ).mul (((h.bent s hs hJ).hasDerivAt.pow 2).const_sub 1)
  refine h1.congr_deriv ?_
  rw [← h.constraint s hs hJ]
  simp only [Pi.pow_apply]
  field_simp
  push_cast
  ring

/-- where R' >= 1, R (1 - R'^2) does not fall -/
theorem gap_grows {R R' k ρ σ : ℝ → ℝ} {J : Set ℝ} (h : Shape R R' k ρ σ J) {a b : ℝ} (ha : 0 < a) (hab : a ≤ b)
    (density : ∀ s, 0 < s → 0 ≤ ρ s) (shells : ∀ s, 0 < s → 0 ≤ σ s) (fast : ∀ s ∈ Icc a b, 1 ≤ R' s) : gap R R' a ≤ gap R R' b := by
  refine le_of_rises hab h.breaks (fun x hx => ?_) (fun x hx => ?_) fun x hx hJ => ?_
  · have hx0 : 0 < x := ha.trans hx.1
    have h1 := fast x ⟨hx.1.le, hx.2⟩
    have h2 : 0 ≤ 4 * π * σ x * R x := by
      have := shells x hx0; have := (h.pos x hx0).le; have := pi_pos.le; positivity
    refine ⟨R x * (1 - (R' x + 4 * π * σ x * R x) ^ 2), ?_, ?_⟩
    · rw [gap]
      refine mul_le_mul_of_nonneg_left ?_ (h.pos x hx0).le
      nlinarith
    · exact ((h.cont x hx0).tendsto.mono_left nhdsWithin_le_nhds).mul (((h.left x hx0).pow 2).const_sub 1)
  · have hx0 : 0 < x := ha.trans_le hx.1
    exact ⟨gap R R' x, le_rfl, ((h.cont x hx0).tendsto.mono_left nhdsWithin_le_nhds).mul (((h.right x hx0).pow 2).const_sub 1)⟩
  · have hx0 : 0 < x := ha.trans hx.1
    refine rises_of_slope (gap_slope h hx0 hJ).hasDerivWithinAt ?_
    have h1 := fast x ⟨hx.1.le, hx.2.le⟩
    have h2 := density x hx0
    have h3 := pi_pos.le
    have h4 : 0 ≤ R' x := by linarith
    positivity

/-- **T1. R' <= 1 all along an even slice with a smooth centre.** -/
theorem slope_le_one {R R' k ρ σ : ℝ → ℝ} {J : Set ℝ} (h : EvenSlice R R' k ρ σ J) : ∀ s, 0 < s → R' s ≤ 1 := by
  intro s₁ hs₁
  by_contra hcon
  push Not at hcon
  have hneg : gap R R' s₁ < 0 := by
    have := h.pos s₁ hs₁
    rw [gap]; exact mul_neg_of_pos_of_neg this (by nlinarith)
  by_cases hE : ∃ s ∈ Ioc 0 s₁, R' s ≤ 1
  · -- the last place before s₁ where R' <= 1
    set E : Set ℝ := {s | s ∈ Ioc 0 s₁ ∧ R' s ≤ 1} with hEdef
    obtain ⟨s', hs', hs'1⟩ := hE
    have hne : E.Nonempty := ⟨s', hs', hs'1⟩
    have hb : BddAbove E := ⟨s₁, fun s hs => hs.1.2⟩
    set s₀ := sSup E with hs₀
    have h0 : 0 < s₀ := hs'.1.trans_le (le_csSup hb ⟨hs', hs'1⟩)
    have h01 : s₀ ≤ s₁ := csSup_le hne fun s hs => hs.1.2
    have hle : R' s₀ ≤ 1 := by
      by_contra h1
      push Not at h1
      have h2 : 0 ≤ 4 * π * σ s₀ * R s₀ := by
        have := h.shells s₀ h0; have := (h.pos s₀ h0).le; have := pi_pos.le; positivity
      obtain ⟨l, hl, hsub⟩ := mem_nhdsLT_iff_exists_Ioo_subset.mp
        ((h.left s₀ h0).eventually_const_lt (show 1 < R' s₀ + 4 * π * σ s₀ * R s₀ by linarith))
      obtain ⟨x, hxE, hxl⟩ := exists_lt_of_lt_csSup hne (show l < sSup E from hl)
      rcases (le_csSup hb hxE).eq_or_lt with e | h3
      · rw [e] at hxE; exact absurd hxE.2 (not_le.mpr h1)
      · exact absurd (show 1 < R' x from hsub ⟨hxl, h3⟩) (not_lt.mpr hxE.2)
    have hlt : s₀ < s₁ := lt_of_le_of_ne h01 fun e => by rw [e] at hle; exact absurd hcon (not_lt.mpr hle)
    have hafter : ∀ s ∈ Ioc s₀ s₁, 1 < R' s := fun s hs => by
      by_contra h1
      push Not at h1
      exact absurd (le_csSup hb ⟨⟨h0.trans hs.1, hs.2⟩, h1⟩) (not_le.mpr hs.1)
    have hge : 1 ≤ R' s₀ := ge_of_tendsto (h.right s₀ h0) (by
      filter_upwards [Ioc_mem_nhdsGT hlt] with s hs using (hafter s hs).le)
    have h1 := gap_grows h.toShape h0 h01 h.density h.shells fun s hs => by
      rcases hs.1.eq_or_lt with e | h2
      · rw [← e]; exact hge
      · exact (hafter s ⟨h2, hs.2⟩).le
    have h2 : gap R R' s₀ = 0 := by rw [gap, le_antisymm hle hge]; ring
    linarith
  · -- R' > 1 all the way from the centre
    push Not at hE
    have h1 : Tendsto (gap R R') (𝓝[>] 0) (𝓝 (0 * (1 - 1 ^ 2))) := h.centre.mul ((h.smooth.pow 2).const_sub 1)
    have h2 : 0 * (1 - 1 ^ 2) ≤ gap R R' s₁ := le_of_tendsto h1 (by
      filter_upwards [Ioc_mem_nhdsGT hs₁] with a ha
      exact gap_grows h.toShape ha.1 ha.2 h.density h.shells fun s hs => (hE s ⟨ha.1.trans_le hs.1, hs.2⟩).le)
    linarith

end

end LCC27

#print axioms LCC27.Shape.slope_cont
#print axioms LCC27.gap_slope
#print axioms LCC27.gap_grows
#print axioms LCC27.slope_le_one
