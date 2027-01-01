import Mathlib

/-!
# LCC24, part C: the clock's rate on a given round slice, curved and with matter

s > 0 is the length along the slice from its inner end, R(s) > 0 the area radius, V(s) >= 0 the bending squared plus the matter. The rate N
solves (R^2 N')' = R^2 V N and goes to 1 far away. R and V are any functions of these signs: no smoothness of them is asked.
The slice is given; nothing here says that a next slice exists.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology

namespace LCC24

noncomputable section

/-- (R^2 w')' = R^2 V w for s > 0 -/
structure Solves (R V w : ℝ → ℝ) : Prop where
  diff : ∀ s, 0 < s → DifferentiableAt ℝ w s
  eq : ∀ s, 0 < s → HasDerivAt (fun u => R u ^ 2 * deriv w u) (R s ^ 2 * V s * w s) s

/-- the clock's rate on the slice: it solves the equation and is 1 far away -/
structure Rate (R V N : ℝ → ℝ) : Prop extends Solves R V N where
  far : Tendsto N atTop (𝓝 1)

/-- no pull at the inner end: R^2 N' goes to zero there -/
def NoPull (R N : ℝ → ℝ) : Prop := Tendsto (fun s => R s ^ 2 * deriv N s) (𝓝[>] 0) (𝓝 0)

/-- N stays finite at the inner end -/
def BoundedNear (N : ℝ → ℝ) : Prop := ∃ B : ℝ, ∀ᶠ s in 𝓝[>] (0 : ℝ), |N s| ≤ B

theorem Solves.neg {R V w : ℝ → ℝ} (h : Solves R V w) : Solves R V (fun s => -w s) where
  diff s hs := (h.diff s hs).neg
  eq s hs := by
    have h1 := (h.eq s hs).neg
    have e : (fun u => R u ^ 2 * deriv (fun s => -w s) u) = -(fun u => R u ^ 2 * deriv w u) := by
      funext u; simp
    rw [e]
    exact h1.congr_deriv (show -(R s ^ 2 * V s * w s) = R s ^ 2 * V s * -w s by ring)

theorem Solves.sub {R V w v : ℝ → ℝ} (h : Solves R V w) (k : Solves R V v) : Solves R V (fun s => w s - v s) where
  diff s hs := (h.diff s hs).sub (k.diff s hs)
  eq s hs := by
    have h1 := (h.eq s hs).sub (k.eq s hs)
    have h2 : (fun u => R u ^ 2 * deriv (fun s => w s - v s) u) =ᶠ[𝓝 s]
        (fun u => R u ^ 2 * deriv w u) - (fun u => R u ^ 2 * deriv v u) := by
      filter_upwards [lt_mem_nhds hs] with u hu
      rw [Pi.sub_apply, deriv_fun_sub (h.diff u hu) (k.diff u hu)]; ring
    refine (h1.congr_of_eventuallyEq h2).congr_deriv ?_
    ring

theorem NoPull.neg {R w : ℝ → ℝ} (h : NoPull R w) : NoPull R (fun s => -w s) := by
  have h1 := Tendsto.neg h
  rw [neg_zero] at h1
  refine h1.congr fun s => ?_
  simp

theorem NoPull.sub {R V w v : ℝ → ℝ} (sw : Solves R V w) (sv : Solves R V v) (h : NoPull R w) (k : NoPull R v) :
    NoPull R (fun s => w s - v s) := by
  have h1 := Tendsto.sub h k
  rw [sub_zero] at h1
  refine h1.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with u hu
  rw [deriv_fun_sub (sw.diff u hu) (sv.diff u hu)]; ring

section core

variable {R V w : ℝ → ℝ}

/-- w R^2 w' never falls outward -/
theorem Solves.flux_mono (h : Solves R V w) (hV : ∀ s, 0 < s → 0 ≤ V s) :
    MonotoneOn (fun s => w s * (R s ^ 2 * deriv w s)) (Ioi 0) := by
  have hd : ∀ s, 0 < s → HasDerivAt (fun s => w s * (R s ^ 2 * deriv w s))
      (deriv w s * (R s ^ 2 * deriv w s) + w s * (R s ^ 2 * V s * w s)) s := fun s hs =>
    (h.diff s hs).hasDerivAt.mul (h.eq s hs)
  refine monotoneOn_of_deriv_nonneg (convex_Ioi 0) (fun s hs => (hd s hs).continuousAt.continuousWithinAt)
    (fun s hs => ?_) (fun s hs => ?_)
  · rw [interior_Ioi] at hs; exact (hd s hs).differentiableAt.differentiableWithinAt
  · rw [interior_Ioi] at hs
    rw [(hd s hs).deriv]
    have h1 : 0 ≤ R s ^ 2 * (deriv w s) ^ 2 := by positivity
    have h2 : 0 ≤ R s ^ 2 * (w s) ^ 2 * V s := mul_nonneg (by positivity) (hV s hs)
    nlinarith

/-- If w is above zero at s and w R^2 w' below, then w is above zero all the way in, its flux falls inward to zero, and so was not below. -/
theorem Solves.flux_nonneg_of_pos (h : Solves R V w) (hV : ∀ s, 0 < s → 0 ≤ V s) (h0 : NoPull R w) {s : ℝ} (hs : 0 < s)
    (hw : 0 < w s) : 0 ≤ w s * (R s ^ 2 * deriv w s) := by
  by_contra hneg
  push Not at hneg
  have hmono := h.flux_mono hV
  have hpos : ∀ t, 0 < t → t ≤ s → 0 < w t := fun t ht hts => by
    by_contra hcon
    push Not at hcon
    obtain ⟨c, hc, hc0⟩ := intermediate_value_Icc hts
      (fun x hx => (h.diff x (lt_of_lt_of_le ht hx.1)).continuousAt.continuousWithinAt) ⟨hcon, hw.le⟩
    have h1 := hmono (mem_Ioi.mpr (lt_of_lt_of_le ht hc.1)) (mem_Ioi.mpr hs) hc.2
    simp only [hc0, zero_mul] at h1
    linarith
  have hu : MonotoneOn (fun t => R t ^ 2 * deriv w t) (Ioc 0 s) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ioc 0 s) (fun t ht => (h.eq t ht.1).continuousAt.continuousWithinAt)
      (fun t ht => ?_) (fun t ht => ?_)
    · rw [interior_Ioc] at ht; exact (h.eq t ht.1).differentiableAt.differentiableWithinAt
    · rw [interior_Ioc] at ht
      rw [(h.eq t ht.1).deriv]
      exact mul_nonneg (mul_nonneg (sq_nonneg _) (hV t ht.1)) (hpos t ht.1 ht.2.le).le
  have hge : 0 ≤ R s ^ 2 * deriv w s := by
    refine le_of_tendsto h0 ?_
    filter_upwards [Ioc_mem_nhdsGT hs] with t ht
    exact hu ht ⟨hs, le_rfl⟩ ht.2
  exact absurd (mul_nonneg hw.le hge) (not_le.mpr hneg)

/-- **The heart of part C.** A solution without pull has w R^2 w' >= 0 everywhere. That it stays finite at the inner end is not asked. -/
theorem Solves.flux_nonneg (h : Solves R V w) (hV : ∀ s, 0 < s → 0 ≤ V s) (h0 : NoPull R w) {s : ℝ} (hs : 0 < s) :
    0 ≤ w s * (R s ^ 2 * deriv w s) := by
  rcases lt_trichotomy (w s) 0 with hw | hw | hw
  · have h1 := h.neg.flux_nonneg_of_pos hV h0.neg hs (by linarith : 0 < -w s)
    have e : deriv (fun s => -w s) s = -deriv w s := by simp
    rw [e] at h1; linarith
  · rw [hw, zero_mul]
  · exact h.flux_nonneg_of_pos hV h0 hs hw

/-- so its square never falls outward -/
theorem Solves.sq_mono (h : Solves R V w) (hR : ∀ s, 0 < s → 0 < R s) (hV : ∀ s, 0 < s → 0 ≤ V s) (h0 : NoPull R w) :
    MonotoneOn (fun s => w s ^ 2) (Ioi 0) := by
  have hd : ∀ s, 0 < s → HasDerivAt (fun s => w s ^ 2) (2 * w s * deriv w s) s := fun s hs => by
    have := (h.diff s hs).hasDerivAt.fun_pow 2
    simpa using this
  refine monotoneOn_of_deriv_nonneg (convex_Ioi 0) (fun s hs => (hd s hs).continuousAt.continuousWithinAt)
    (fun s hs => ?_) (fun s hs => ?_)
  · rw [interior_Ioi] at hs; exact (hd s hs).differentiableAt.differentiableWithinAt
  · rw [interior_Ioi] at hs
    rw [(hd s hs).deriv]
    have h1 := h.flux_nonneg hV h0 hs
    have h2 : 0 < R s ^ 2 := pow_pos (hR s hs) 2
    have h3 : w s * (R s ^ 2 * deriv w s) = R s ^ 2 * (w s * deriv w s) := by ring
    rw [h3] at h1
    have h4 := nonneg_of_mul_nonneg_right h1 h2
    linarith

end core

/-! ## C1: one rate -/

/-- **C1.** On a given round slice, curved and with matter, two rates without pull at the inner end are equal. -/
theorem one_rate {R V N₁ N₂ : ℝ → ℝ} (hR : ∀ s, 0 < s → 0 < R s) (hV : ∀ s, 0 < s → 0 ≤ V s) (h₁ : Rate R V N₁)
    (h₂ : Rate R V N₂) (p₁ : NoPull R N₁) (p₂ : NoPull R N₂) : ∀ s, 0 < s → N₁ s = N₂ s := fun s hs => by
  have sw := h₁.toSolves.sub h₂.toSolves
  have hmono := sw.sq_mono hR hV (NoPull.sub h₁.toSolves h₂.toSolves p₁ p₂)
  have hlim : Tendsto (fun s => (N₁ s - N₂ s) ^ 2) atTop (𝓝 0) := by
    have := (h₁.far.sub h₂.far).pow 2
    simpa using this
  have h1 : (N₁ s - N₂ s) ^ 2 ≤ 0 := by
    refine ge_of_tendsto hlim ?_
    filter_upwards [eventually_ge_atTop s] with t ht
    exact hmono (mem_Ioi.mpr hs) (mem_Ioi.mpr (lt_of_lt_of_le hs ht)) ht
  have h2 := pow_eq_zero_iff two_ne_zero |>.mp (le_antisymm h1 (sq_nonneg _))
  linarith

/-- C1 in the words of the brief, with the rates also bounded at the inner end -/
theorem one_rate_bounded {R V N₁ N₂ : ℝ → ℝ} (hR : ∀ s, 0 < s → 0 < R s) (hV : ∀ s, 0 < s → 0 ≤ V s) (h₁ : Rate R V N₁)
    (h₂ : Rate R V N₂) (_ : BoundedNear N₁) (_ : BoundedNear N₂) (p₁ : NoPull R N₁) (p₂ : NoPull R N₂) :
    ∀ s, 0 < s → N₁ s = N₂ s := one_rate hR hV h₁ h₂ p₁ p₂

/-- that bound need not be asked: a solution without pull stays finite at the inner end by itself -/
theorem bounded_of_noPull {R V N : ℝ → ℝ} (hR : ∀ s, 0 < s → 0 < R s) (hV : ∀ s, 0 < s → 0 ≤ V s) (h : Solves R V N)
    (p : NoPull R N) : BoundedNear N := by
  refine ⟨|N 1|, ?_⟩
  filter_upwards [Ioc_mem_nhdsGT (one_pos : (0 : ℝ) < 1)] with s hs
  exact sq_le_sq.mp (h.sq_mono hR hV p (mem_Ioi.mpr hs.1) (mem_Ioi.mpr one_pos) hs.2)

/-! ## C2: between zero and one, and never falling outward -/

/-- **C2.** The rate without pull lies between 0 and 1 and never falls outward. -/
theorem rate_range {R V N : ℝ → ℝ} (hR : ∀ s, 0 < s → 0 < R s) (hV : ∀ s, 0 < s → 0 ≤ V s) (h : Rate R V N)
    (p : NoPull R N) : (∀ s, 0 < s → 0 ≤ N s ∧ N s ≤ 1) ∧ MonotoneOn N (Ioi 0) := by
  have hmono := h.toSolves.sq_mono hR hV p
  have hnn : ∀ s, 0 < s → 0 ≤ N s := fun s hs => by
    by_contra hneg
    push Not at hneg
    obtain ⟨t, ht1, ht2⟩ := ((h.far.eventually (lt_mem_nhds (one_pos : (0 : ℝ) < 1))).and (eventually_ge_atTop s)).exists
    obtain ⟨c, hc, hc0⟩ := intermediate_value_Icc ht2
      (fun x hx => (h.diff x (lt_of_lt_of_le hs hx.1)).continuousAt.continuousWithinAt) ⟨hneg.le, ht1.le⟩
    have h1 := hmono (mem_Ioi.mpr hs) (mem_Ioi.mpr (lt_of_lt_of_le hs hc.1)) hc.1
    simp only [hc0] at h1
    nlinarith [sq_pos_of_neg hneg]
  have hm : MonotoneOn N (Ioi 0) := fun s hs t ht hst => by
    have h1 := hmono hs ht hst
    exact le_of_sq_le_sq h1 (hnn t ht)
  refine ⟨fun s hs => ⟨hnn s hs, ?_⟩, hm⟩
  refine ge_of_tendsto h.far ?_
  filter_upwards [eventually_ge_atTop s] with t ht
  exact hm (mem_Ioi.mpr hs) (mem_Ioi.mpr (lt_of_lt_of_le hs ht)) ht

/-! ## C3: without the condition at the inner end -/

/-- **C3.** In flat space (R = s, no bending, no matter) N = 1 - c/s is a rate for every number c. -/
theorem flat_rates (c : ℝ) : Rate (fun s => s) (fun _ => 0) (fun s => 1 - c / s) := by
  have hd : ∀ s : ℝ, 0 < s → HasDerivAt (fun s : ℝ => 1 - c / s) (c / s ^ 2) s := fun s hs => by
    have h1 := ((hasDerivAt_const s c).fun_div (hasDerivAt_id' s) hs.ne').const_sub 1
    refine h1.congr_deriv ?_
    ring
  refine ⟨⟨fun s hs => (hd s hs).differentiableAt, fun s hs => ?_⟩, ?_⟩
  · have h1 : (fun u : ℝ => u ^ 2 * deriv (fun s : ℝ => 1 - c / s) u) =ᶠ[𝓝 s] fun _ => c := by
      filter_upwards [lt_mem_nhds hs] with u hu
      rw [(hd u hu).deriv]; field_simp
    refine ((hasDerivAt_const s c).congr_of_eventuallyEq h1).congr_deriv ?_
    ring
  · have := (tendsto_const_nhds (x := c)).div_atTop (tendsto_id (α := ℝ))
    simpa using this.const_sub 1

/-- its pull is c, so only c = 0 has none -/
theorem flat_rates_pull (c : ℝ) : NoPull (fun s => s) (fun s => 1 - c / s) ↔ c = 0 := by
  have hd : ∀ s : ℝ, 0 < s → s ^ 2 * deriv (fun s : ℝ => 1 - c / s) s = c := fun s hs => by
    have h1 := ((hasDerivAt_const s c).fun_div (hasDerivAt_id' s) hs.ne').const_sub 1
    rw [h1.deriv]; field_simp; ring
  have h2 : Tendsto (fun s : ℝ => s ^ 2 * deriv (fun s : ℝ => 1 - c / s) s) (𝓝[>] 0) (𝓝 c) := by
    refine (tendsto_const_nhds (x := c)).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs using (hd s hs).symm
  exact ⟨fun h => tendsto_nhds_unique h2 h, fun h => by rw [h] at h2 ⊢; exact h2⟩

/-- **The hypotheses can be met with matter, and at a singular point.** In flat space with V = 2 / (s^2 (1 + s)^2), which has no bound at
s = 0, the rate N = s / (1 + s) has no pull: the clock stands still at the singular point, and one_rate says that it is the only one. -/
theorem matter_rate : Rate (fun s => s) (fun s => 2 / (s ^ 2 * (1 + s) ^ 2)) (fun s => s / (1 + s)) ∧
    NoPull (fun s => s) (fun s => s / (1 + s)) := by
  have hd : ∀ s : ℝ, 0 < s → HasDerivAt (fun s : ℝ => s / (1 + s)) (1 / (1 + s) ^ 2) s := fun s hs => by
    have h0 : (1 : ℝ) + s ≠ 0 := by linarith
    refine ((hasDerivAt_id' s).fun_div ((hasDerivAt_id' s).const_add 1) h0).congr_deriv ?_
    ring
  have hq : ∀ s : ℝ, 0 < s → s ^ 2 * deriv (fun s : ℝ => s / (1 + s)) s = (s / (1 + s)) ^ 2 := fun s hs => by
    rw [(hd s hs).deriv, div_pow, mul_one_div]
  refine ⟨⟨⟨fun s hs => (hd s hs).differentiableAt, fun s hs => ?_⟩, ?_⟩, ?_⟩
  · have h1 : (fun u : ℝ => u ^ 2 * deriv (fun s : ℝ => s / (1 + s)) u) =ᶠ[𝓝 s] fun u => (u / (1 + u)) ^ 2 := by
      filter_upwards [lt_mem_nhds hs] with u hu using hq u hu
    refine (((hd s hs).fun_pow 2).congr_of_eventuallyEq h1).congr_deriv ?_
    have h0 : (1 : ℝ) + s ≠ 0 := by linarith
    have h2 := hs.ne'
    simp only [Nat.cast_ofNat, show 2 - 1 = 1 from rfl, pow_one]
    field_simp
  · have h1 : Tendsto (fun s : ℝ => 1 + s) atTop atTop := tendsto_atTop_add_const_left _ _ tendsto_id
    have h2 := ((tendsto_const_nhds (x := (1 : ℝ))).div_atTop h1).const_sub 1
    rw [sub_zero] at h2
    refine h2.congr' ?_
    filter_upwards [Ioi_mem_atTop 0] with s hs
    have h0 : (1 : ℝ) + s ≠ 0 := by have : (0 : ℝ) < s := hs; linarith
    field_simp; ring
  · have h1 : ContinuousAt (fun s : ℝ => (s / (1 + s)) ^ 2) 0 :=
      (continuousAt_id.div (by fun_prop) (by norm_num)).pow 2
    have h2 := h1.tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi 0))
    simp only [zero_div, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow] at h2
    refine h2.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs using (hq s hs).symm

end

end LCC24

#print axioms LCC24.Solves.neg
#print axioms LCC24.Solves.sub
#print axioms LCC24.NoPull.neg
#print axioms LCC24.NoPull.sub
#print axioms LCC24.Solves.flux_mono
#print axioms LCC24.Solves.flux_nonneg_of_pos
#print axioms LCC24.Solves.flux_nonneg
#print axioms LCC24.Solves.sq_mono
#print axioms LCC24.one_rate
#print axioms LCC24.one_rate_bounded
#print axioms LCC24.bounded_of_noPull
#print axioms LCC24.rate_range
#print axioms LCC24.flat_rates
#print axioms LCC24.flat_rates_pull
#print axioms LCC24.matter_rate
