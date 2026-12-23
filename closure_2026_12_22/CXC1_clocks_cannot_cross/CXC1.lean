import Mathlib
/-! # CXC1: clocks cannot cross. What is proved (T1 to T4 of `FROZEN_CRITERIA.md`, section 2)
A flow is one velocity `v t z` per time `t` and place `z`, Lipschitz in place with constant `K`. An element of the flow is a path
with `x' = v t x` on `[0, T]` (one-sided derivatives at the two ends).
1. T1 `no_meeting_dist`, `no_meeting`, `no_meeting_forever`: in any normed space the distance of two elements stays at least its
   starting value times `exp (-K t)`; so two elements that start apart never meet.
2. T2 `order_line`, `axis_stays`, `order_axis`, `order_axis_forever`: on a line the element behind stays behind. In space
   (`R x F`, first the coordinate along the axis, then the ones across it), if the velocity on the axis has no part across it, an
   element that starts on the axis stays on it, and the order along the axis is kept. `free_cross`: two free galaxies do cross.
3. T3 `mirror_line`, `mirror_space`, `mirror_space_forever`: if the velocity across the middle plane is odd under the mirror, it is
   zero on the plane, and an element that starts on one side stays there.
4. T4 `twin`, `twin_two`, `pressure_pull`: for a density `C h^n` the continuity equation is an equation for `h` and `v` without `C`,
   and so is the push of the pressure per unit mass.
5. `T1_plus_false`, `T2_reversed_false`, `T2_continuous_false`, `T4_no_n_false`: the altered statements of `CXC1_TWINS_FALSE.lean`
   are false, not only unproved.
Not proved: that a real clock has a Lipschitz velocity (a shock or a caustic does not), that the flow of two equal halves keeps its
mirror symmetry (it is a hypothesis), that the equations of T4 have only one solution (so "move alike for ever" needs that as
well), and where the lens peaks end up. -/
open Real Set Filter Topology
open scoped NNReal
namespace CXC1

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
variable {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]

/-- The tool: a quantity whose rate is at most `K` times its size cannot shrink faster than `exp (-K t)`.
(Gronwall's inequality, run backwards in time from `t` to `0`.) -/
theorem shrink {f f' : ℝ → E} {K T : ℝ} (hf : ∀ t ∈ Icc 0 T, HasDerivWithinAt f (f' t) (Icc 0 T) t)
    (hb : ∀ t ∈ Icc 0 T, ‖f' t‖ ≤ K * ‖f t‖) {t : ℝ} (ht : t ∈ Icc 0 T) : ‖f 0‖ * exp (-(K * t)) ≤ ‖f t‖ := by
  have hmaps : MapsTo (fun s : ℝ => t - s) (Icc 0 t) (Icc 0 T) := fun s hs =>
    ⟨by linarith [hs.2], by linarith [hs.1, ht.2]⟩
  have hd : ∀ s ∈ Icc 0 t, HasDerivWithinAt (fun s => f (t - s)) (-f' (t - s)) (Icc 0 t) s := by
    intro s hs
    have h1 : HasDerivWithinAt (fun s : ℝ => t - s) (-1) (Icc 0 t) s := ((hasDerivAt_id s).const_sub t).hasDerivWithinAt
    have h2 := HasDerivWithinAt.scomp s (hf (t - s) (hmaps hs)) h1 hmaps
    rw [neg_one_smul] at h2
    exact h2
  have h := norm_le_gronwallBound_of_norm_deriv_right_le (K := K) (ε := 0) (δ := ‖f t‖)
    (fun s hs => (hd s hs).continuousWithinAt)
    (fun s hs => (hd s ⟨hs.1, hs.2.le⟩).mono_of_mem_nhdsWithin (Icc_mem_nhdsGE_of_mem hs)) (by simp)
    (fun s hs => by rw [norm_neg, add_zero]; exact hb _ (hmaps ⟨hs.1, hs.2.le⟩)) t ⟨ht.1, le_rfl⟩
  rw [gronwallBound_ε0, sub_self, sub_zero] at h
  rw [exp_neg, ← div_eq_mul_inv, div_le_iff₀ (exp_pos _)]
  exact h

/-- The tool on a line: such a quantity cannot change its sign. -/
theorem stays_negative {f f' : ℝ → ℝ} {K T : ℝ} (hf : ∀ t ∈ Icc 0 T, HasDerivWithinAt f (f' t) (Icc 0 T) t)
    (hb : ∀ t ∈ Icc 0 T, |f' t| ≤ K * |f t|) (h0 : f 0 < 0) {t : ℝ} (ht : t ∈ Icc 0 T) : f t < 0 := by
  by_contra hcon
  have hc : ContinuousOn f (Icc 0 t) := fun s hs =>
    (hf s ⟨hs.1, hs.2.trans ht.2⟩).continuousWithinAt.mono (Icc_subset_Icc_right ht.2)
  obtain ⟨s, hs, e⟩ := intermediate_value_Icc ht.1 hc ⟨h0.le, not_lt.1 hcon⟩
  have h := shrink hf hb (t := s) ⟨hs.1, hs.2.trans ht.2⟩
  rw [e, norm_zero] at h
  exact absurd h (not_le.2 (mul_pos (norm_pos_iff.2 h0.ne) (exp_pos _)))

/-! ## T1, no meeting -/

/-- T1. Two elements of one flow: their distance at time `t` is at least the starting distance times `exp (-K t)`. -/
theorem no_meeting_dist {v : ℝ → E → E} {K : ℝ≥0} {T : ℝ} {x y : ℝ → E}
    (hv : ∀ t ∈ Icc 0 T, LipschitzWith K (v t))
    (hx : ∀ t ∈ Icc 0 T, HasDerivWithinAt x (v t (x t)) (Icc 0 T) t)
    (hy : ∀ t ∈ Icc 0 T, HasDerivWithinAt y (v t (y t)) (Icc 0 T) t) :
    ∀ t ∈ Icc 0 T, dist (x 0) (y 0) * exp (-(K * t)) ≤ dist (x t) (y t) := by
  intro t ht
  have h := shrink (f := fun t => x t - y t) (fun s hs => (hx s hs).fun_sub (hy s hs))
    (fun s hs => by simpa only [dist_eq_norm] using (hv s hs).dist_le_mul (x s) (y s)) ht
  simpa only [dist_eq_norm] using h

/-- T1 in one word: two elements that start at different places are never at the same place. -/
theorem no_meeting {v : ℝ → E → E} {K : ℝ≥0} {T : ℝ} {x y : ℝ → E}
    (hv : ∀ t ∈ Icc 0 T, LipschitzWith K (v t))
    (hx : ∀ t ∈ Icc 0 T, HasDerivWithinAt x (v t (x t)) (Icc 0 T) t)
    (hy : ∀ t ∈ Icc 0 T, HasDerivWithinAt y (v t (y t)) (Icc 0 T) t) (h0 : x 0 ≠ y 0) :
    ∀ t ∈ Icc 0 T, x t ≠ y t := fun t ht =>
  dist_pos.1 ((mul_pos (dist_pos.2 h0) (exp_pos _)).trans_le (no_meeting_dist hv hx hy t ht))

/-- T1 for ever: the flow exists for all times `t >= 0`. The Lipschitz constant may be another one for every length of time `T`. -/
theorem no_meeting_forever {v : ℝ → E → E} {K : ℝ → ℝ≥0} {x y : ℝ → E}
    (hv : ∀ T, ∀ t ∈ Icc 0 T, LipschitzWith (K T) (v t))
    (hx : ∀ t, 0 ≤ t → HasDerivWithinAt x (v t (x t)) (Ici 0) t)
    (hy : ∀ t, 0 ≤ t → HasDerivWithinAt y (v t (y t)) (Ici 0) t) (h0 : x 0 ≠ y 0) :
    ∀ t, 0 ≤ t → x t ≠ y t := fun t ht =>
  no_meeting (hv t) (fun s hs => (hx s hs.1).mono Icc_subset_Ici_self) (fun s hs => (hy s hs.1).mono Icc_subset_Ici_self)
    h0 t ⟨ht, le_rfl⟩

/-! ## T2, order -/

/-- T2 on a line: the element that starts behind stays behind. -/
theorem order_line {v : ℝ → ℝ → ℝ} {K : ℝ≥0} {T : ℝ} {x y : ℝ → ℝ}
    (hv : ∀ t ∈ Icc 0 T, LipschitzWith K (v t))
    (hx : ∀ t ∈ Icc 0 T, HasDerivWithinAt x (v t (x t)) (Icc 0 T) t)
    (hy : ∀ t ∈ Icc 0 T, HasDerivWithinAt y (v t (y t)) (Icc 0 T) t) (h0 : x 0 < y 0) :
    ∀ t ∈ Icc 0 T, x t < y t := fun t ht =>
  sub_neg.1 (stays_negative (f := fun t => x t - y t) (fun s hs => (hx s hs).fun_sub (hy s hs))
    (fun s hs => by simpa only [Real.dist_eq] using (hv s hs).dist_le_mul (x s) (y s)) (sub_neg.2 h0) ht)

/-- The axis of a head-on collision is kept: if the velocity on the axis `(a, 0)` has no part across it, an element that starts on
the axis stays on it. (By symmetry the hypothesis holds for a collision that is round about its axis.) -/
theorem axis_stays {v : ℝ → ℝ × F → ℝ × F} {K : ℝ≥0} {T : ℝ} {x : ℝ → ℝ × F}
    (hv : ∀ t ∈ Icc 0 T, LipschitzWith K (v t)) (hax : ∀ t ∈ Icc 0 T, ∀ a : ℝ, (v t (a, 0)).2 = 0)
    (hx : ∀ t ∈ Icc 0 T, HasDerivWithinAt x (v t (x t)) (Icc 0 T) t) (h0 : (x 0).2 = 0) :
    ∀ t ∈ Icc 0 T, (x t).2 = 0 := by
  have hd : ∀ t ∈ Icc 0 T, HasDerivWithinAt (fun t => (x t).2) (v t (x t)).2 (Icc 0 T) t := fun t ht =>
    (hasFDerivAt_snd (𝕜 := ℝ) (p := x t)).comp_hasDerivWithinAt t (hx t ht)
  refine eq_zero_of_abs_deriv_le_mul_abs_self_of_eq_zero_right (K := K) (fun t ht => (hd t ht).continuousWithinAt)
    (fun t ht => (hd t ⟨ht.1, ht.2.le⟩).mono_of_mem_nhdsWithin (Icc_mem_nhdsGE_of_mem ht)) h0 fun t ht => ?_
  have h := (hv t ⟨ht.1, ht.2.le⟩).dist_le_mul (x t) ((x t).1, 0)
  have e : dist (x t) ((x t).1, (0 : F)) = ‖(x t).2‖ := by rw [Prod.dist_eq]; simp
  have h2 : dist (v t (x t)).2 (v t ((x t).1, 0)).2 ≤ dist (v t (x t)) (v t ((x t).1, 0)) := by
    rw [Prod.dist_eq]; exact le_max_right _ _
  rw [hax t ⟨ht.1, ht.2.le⟩, dist_zero_right] at h2
  rw [e] at h
  exact h2.trans h

/-- T2 on the axis of a head-on collision in space: two elements on the axis keep their order along it. -/
theorem order_axis {v : ℝ → ℝ × F → ℝ × F} {K : ℝ≥0} {T : ℝ} {x y : ℝ → ℝ × F}
    (hv : ∀ t ∈ Icc 0 T, LipschitzWith K (v t)) (hax : ∀ t ∈ Icc 0 T, ∀ a : ℝ, (v t (a, 0)).2 = 0)
    (hx : ∀ t ∈ Icc 0 T, HasDerivWithinAt x (v t (x t)) (Icc 0 T) t)
    (hy : ∀ t ∈ Icc 0 T, HasDerivWithinAt y (v t (y t)) (Icc 0 T) t)
    (hx0 : (x 0).2 = 0) (hy0 : (y 0).2 = 0) (h0 : (x 0).1 < (y 0).1) :
    ∀ t ∈ Icc 0 T, (x t).1 < (y t).1 := by
  have key : ∀ z : ℝ → ℝ × F, (∀ t ∈ Icc 0 T, HasDerivWithinAt z (v t (z t)) (Icc 0 T) t) → (z 0).2 = 0 →
      ∀ t ∈ Icc 0 T, HasDerivWithinAt (fun t => (z t).1) (v t ((z t).1, 0)).1 (Icc 0 T) t := by
    intro z hz hz0 t ht
    have e : z t = ((z t).1, 0) := Prod.ext rfl (axis_stays hv hax hz hz0 t ht)
    rw [← e]
    exact (hasFDerivAt_fst (𝕜 := ℝ) (p := z t)).comp_hasDerivWithinAt t (hz t ht)
  refine order_line (v := fun t a => (v t (a, 0)).1) (K := K) (fun t ht => ?_) (key x hx hx0) (key y hy hy0) h0
  refine LipschitzWith.of_dist_le_mul fun a b => ?_
  have h := (hv t ht).dist_le_mul (a, 0) (b, 0)
  have e : dist (a, (0 : F)) (b, 0) = dist a b := by rw [Prod.dist_eq]; simp
  rw [e] at h
  exact (by rw [Prod.dist_eq]; exact le_max_left _ _ : _ ≤ dist (v t (a, 0)) (v t (b, 0))).trans h

/-- T2 on the axis, for ever. -/
theorem order_axis_forever {v : ℝ → ℝ × F → ℝ × F} {K : ℝ → ℝ≥0} {x y : ℝ → ℝ × F}
    (hv : ∀ T, ∀ t ∈ Icc 0 T, LipschitzWith (K T) (v t)) (hax : ∀ t, 0 ≤ t → ∀ a : ℝ, (v t (a, 0)).2 = 0)
    (hx : ∀ t, 0 ≤ t → HasDerivWithinAt x (v t (x t)) (Ici 0) t)
    (hy : ∀ t, 0 ≤ t → HasDerivWithinAt y (v t (y t)) (Ici 0) t)
    (hx0 : (x 0).2 = 0) (hy0 : (y 0).2 = 0) (h0 : (x 0).1 < (y 0).1) :
    ∀ t, 0 ≤ t → (x t).1 < (y t).1 := fun t ht =>
  order_axis (hv t) (fun s hs => hax s hs.1) (fun s hs => (hx s hs.1).mono Icc_subset_Ici_self)
    (fun s hs => (hy s hs.1).mono Icc_subset_Ici_self) hx0 hy0 h0 t ⟨ht, le_rfl⟩

/-- The contrast: two free galaxies `a + p t` and `b + q t`, the faster one behind, meet at `t = (b - a) / (p - q) > 0`,
and after that time the order is reversed. (At the meeting there are two velocities at one place, so this is no flow.) -/
theorem free_cross {a b p q : ℝ} (hab : a < b) (hpq : q < p) :
    0 < (b - a) / (p - q) ∧ a + p * ((b - a) / (p - q)) = b + q * ((b - a) / (p - q)) ∧
      (∀ t, t < (b - a) / (p - q) → a + p * t < b + q * t) ∧ ∀ t, (b - a) / (p - q) < t → b + q * t < a + p * t := by
  have h : 0 < p - q := sub_pos.2 hpq
  refine ⟨div_pos (sub_pos.2 hab) h, ?_, fun t ht => ?_, fun t ht => ?_⟩
  · have := div_mul_cancel₀ (b - a) h.ne'
    linear_combination this
  · rw [lt_div_iff₀ h] at ht; linarith
  · rw [div_lt_iff₀ h] at ht; linarith

/-! ## T3, mirror -/

/-- T3 on a line: a velocity that is odd under `z -> -z` is zero at the middle, and an element that starts at `z < 0` stays there. -/
theorem mirror_line {v : ℝ → ℝ → ℝ} {K : ℝ≥0} {T : ℝ} {z : ℝ → ℝ}
    (hv : ∀ t ∈ Icc 0 T, LipschitzWith K (v t)) (hodd : ∀ t ∈ Icc 0 T, ∀ a, v t (-a) = -v t a)
    (hz : ∀ t ∈ Icc 0 T, HasDerivWithinAt z (v t (z t)) (Icc 0 T) t) (h0 : z 0 < 0) :
    (∀ t ∈ Icc 0 T, v t 0 = 0) ∧ ∀ t ∈ Icc 0 T, z t < 0 := by
  have hw : ∀ t ∈ Icc 0 T, v t 0 = 0 := fun t ht => by
    have := hodd t ht 0
    rw [neg_zero] at this; linarith
  refine ⟨hw, fun t ht => stays_negative (K := K) hz (fun s hs => ?_) h0 ht⟩
  simpa [Real.dist_eq, hw s hs] using (hv s hs).dist_le_mul (z s) 0

/-- T3 in space: a place is `(z, w)`, `z` across the middle plane and `w` in it. If the first part of the velocity is odd under the
mirror `(z, w) -> (-z, w)`, it is zero on the whole plane `z = 0`, and an element that starts at `z < 0` stays at `z < 0`.
The mirror symmetry also makes the second part of the velocity even; the proof does not need that. -/
theorem mirror_space {v : ℝ → ℝ × F → ℝ × F} {K : ℝ≥0} {T : ℝ} {x : ℝ → ℝ × F}
    (hv : ∀ t ∈ Icc 0 T, LipschitzWith K (v t)) (hodd : ∀ t ∈ Icc 0 T, ∀ a w, (v t (-a, w)).1 = -(v t (a, w)).1)
    (hx : ∀ t ∈ Icc 0 T, HasDerivWithinAt x (v t (x t)) (Icc 0 T) t) (h0 : (x 0).1 < 0) :
    (∀ t ∈ Icc 0 T, ∀ w, (v t (0, w)).1 = 0) ∧ ∀ t ∈ Icc 0 T, (x t).1 < 0 := by
  have hw : ∀ t ∈ Icc 0 T, ∀ w, (v t (0, w)).1 = 0 := fun t ht w => by
    have := hodd t ht 0 w
    rw [neg_zero] at this; linarith
  refine ⟨hw, fun t ht => stays_negative (f := fun t => (x t).1) (f' := fun t => (v t (x t)).1) (K := K)
    (fun s hs => (hasFDerivAt_fst (𝕜 := ℝ) (p := x s)).comp_hasDerivWithinAt s (hx s hs)) (fun s hs => ?_) h0 ht⟩
  have h := (hv s hs).dist_le_mul (x s) (0, (x s).2)
  have e : dist (x s) ((0 : ℝ), (x s).2) = |(x s).1| := by rw [Prod.dist_eq]; simp
  have h2 : dist (v s (x s)).1 (v s (0, (x s).2)).1 ≤ dist (v s (x s)) (v s (0, (x s).2)) := by
    rw [Prod.dist_eq]; exact le_max_left _ _
  rw [hw s hs, dist_zero_right, Real.norm_eq_abs] at h2
  rw [e] at h
  exact h2.trans h

/-- T3 in space, for ever. -/
theorem mirror_space_forever {v : ℝ → ℝ × F → ℝ × F} {K : ℝ → ℝ≥0} {x : ℝ → ℝ × F}
    (hv : ∀ T, ∀ t ∈ Icc 0 T, LipschitzWith (K T) (v t)) (hodd : ∀ t, 0 ≤ t → ∀ a w, (v t (-a, w)).1 = -(v t (a, w)).1)
    (hx : ∀ t, 0 ≤ t → HasDerivWithinAt x (v t (x t)) (Ici 0) t) (h0 : (x 0).1 < 0) :
    ∀ t, 0 ≤ t → (x t).1 < 0 := fun t ht =>
  (mirror_space (hv t) (fun s hs => hodd s hs.1) (fun s hs => (hx s hs.1).mono Icc_subset_Ici_self) h0).2 t ⟨ht, le_rfl⟩

/-! ## T4, twin -/

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- the rate in time of `f` at the place `x` -/
noncomputable def dt (f : ℝ → (ι → ℝ) → ℝ) (t : ℝ) (x : ι → ℝ) : ℝ := deriv (fun s => f s x) t
/-- the slope of `f` along the direction `i` at time `t` -/
noncomputable def dx (f : ℝ → (ι → ℝ) → ℝ) (i : ι) (t : ℝ) (x : ι → ℝ) : ℝ := deriv (fun s => f t (Function.update x i s)) (x i)
/-- the divergence of the velocity -/
noncomputable def dv (v : ℝ → (ι → ℝ) → ι → ℝ) (t : ℝ) (x : ι → ℝ) : ℝ := ∑ i, dx (fun s y => v s y i) i t x

/-- matter is conserved at `(t, x)`: `d_t rho + sum v_i d_i rho + rho div v = 0` -/
def Conserved (ρ : ℝ → (ι → ℝ) → ℝ) (v : ℝ → (ι → ℝ) → ι → ℝ) (t : ℝ) (x : ι → ℝ) : Prop :=
  dt ρ t x + ∑ i, v t x i * dx ρ i t x + ρ t x * dv v t x = 0
/-- the same law written for `h`: `d_t h + sum v_i d_i h + (h / n) div v = 0`; no `C` in it -/
def DepthLaw (n : ℝ) (h : ℝ → (ι → ℝ) → ℝ) (v : ℝ → (ι → ℝ) → ι → ℝ) (t : ℝ) (x : ι → ℝ) : Prop :=
  dt h t x + ∑ i, v t x i * dx h i t x + h t x / n * dv v t x = 0

/-- T4. For the density `C h^n` (`C > 0`, `n > 0`, `h > 0` at the point, `h` differentiable there in time and along every
direction) matter is conserved if and only if `h` obeys `DepthLaw`, in which `C` does not occur. -/
theorem twin {C n : ℝ} (hC : 0 < C) (hn : 0 < n) {h : ℝ → (ι → ℝ) → ℝ} (v : ℝ → (ι → ℝ) → ι → ℝ) {t : ℝ} {x : ι → ℝ}
    (hh : 0 < h t x) (ht : DifferentiableAt ℝ (fun s => h s x) t)
    (hx : ∀ i, DifferentiableAt ℝ (fun s => h t (Function.update x i s)) (x i)) :
    Conserved (fun s y => C * h s y ^ n) v t x ↔ DepthLaw n h v t x := by
  have e1 : dt (fun s y => C * h s y ^ n) t x = C * n * h t x ^ (n - 1) * dt h t x := by
    have := ((ht.hasDerivAt.rpow_const (p := n) (Or.inl hh.ne')).const_mul C).deriv
    unfold dt; rw [this]; ring
  have e2 : ∀ i, dx (fun s y => C * h s y ^ n) i t x = C * n * h t x ^ (n - 1) * dx h i t x := by
    intro i
    have h0 : h t (Function.update x i (x i)) ≠ 0 := by rw [Function.update_eq_self]; exact hh.ne'
    have := (((hx i).hasDerivAt.rpow_const (p := n) (Or.inl h0)).const_mul C).deriv
    unfold dx; rw [this, Function.update_eq_self]; ring
  have e3 : h t x ^ n = h t x ^ (n - 1) * h t x := by rw [rpow_sub_one hh.ne', div_mul_cancel₀ _ hh.ne']
  have e4 : dt (fun s y => C * h s y ^ n) t x + ∑ i, v t x i * dx (fun s y => C * h s y ^ n) i t x + C * h t x ^ n * dv v t x
      = C * n * h t x ^ (n - 1) * (dt h t x + ∑ i, v t x i * dx h i t x + h t x / n * dv v t x) := by
    have e5 : ∑ i, v t x i * dx (fun s y => C * h s y ^ n) i t x = C * n * h t x ^ (n - 1) * ∑ i, v t x i * dx h i t x := by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by rw [e2]; ring
    rw [e1, e5, e3]; field_simp
  unfold Conserved DepthLaw
  rw [e4]
  exact mul_eq_zero.trans (or_iff_right (mul_pos (mul_pos hC hn) (rpow_pos_of_pos hh _)).ne')

/-- T4, two fluids: same `n`, same `h`, same velocity, other `C` (a clock and a gas): matter is conserved in both or in neither. -/
theorem twin_two {C₁ C₂ n : ℝ} (h1 : 0 < C₁) (h2 : 0 < C₂) (hn : 0 < n) {h : ℝ → (ι → ℝ) → ℝ} (v : ℝ → (ι → ℝ) → ι → ℝ)
    {t : ℝ} {x : ι → ℝ} (hh : 0 < h t x) (ht : DifferentiableAt ℝ (fun s => h s x) t)
    (hx : ∀ i, DifferentiableAt ℝ (fun s => h t (Function.update x i s)) (x i)) :
    Conserved (fun s y => C₁ * h s y ^ n) v t x ↔ Conserved (fun s y => C₂ * h s y ^ n) v t x :=
  (twin h1 hn v hh ht hx).trans (twin h2 hn v hh ht hx).symm

omit [Fintype ι] in
/-- T4, the equation of motion: with the pressure `C h^(n+1) / (n+1)` the push per unit mass, slope of the pressure over density,
is the slope of `h`. So `C` drops out of the equation for the velocity as well. -/
theorem pressure_pull {C n : ℝ} (hC : 0 < C) (hn : 0 < n) {h : ℝ → (ι → ℝ) → ℝ} {t : ℝ} {x : ι → ℝ} (hh : 0 < h t x) (i : ι)
    (hx : DifferentiableAt ℝ (fun s => h t (Function.update x i s)) (x i)) :
    dx (fun s y => C * h s y ^ (n + 1) / (n + 1)) i t x / (C * h t x ^ n) = dx h i t x := by
  have h0 : h t (Function.update x i (x i)) ≠ 0 := by rw [Function.update_eq_self]; exact hh.ne'
  have := (((hx.hasDerivAt.rpow_const (p := n + 1) (Or.inl h0)).const_mul C).div_const (n + 1)).deriv
  have hp := (rpow_pos_of_pos hh n).ne'
  have hn1 : n + 1 ≠ 0 := by positivity
  unfold dx; rw [this, Function.update_eq_self, add_sub_cancel_right]; field_simp

/-! ## The altered statements are false -/

/-- T1 with `exp (+K t)` is false: `v = -z`, `K = 1`, `x = exp (-t)`, `y = 0`. (Here T1 itself is an equality: `exp (-K t)` is sharp.) -/
theorem T1_plus_false : ¬ ∀ (v : ℝ → ℝ → ℝ) (K : ℝ≥0) (T : ℝ) (x y : ℝ → ℝ), (∀ t ∈ Icc 0 T, LipschitzWith K (v t)) →
    (∀ t ∈ Icc 0 T, HasDerivWithinAt x (v t (x t)) (Icc 0 T) t) → (∀ t ∈ Icc 0 T, HasDerivWithinAt y (v t (y t)) (Icc 0 T) t) →
    ∀ t ∈ Icc 0 T, dist (x 0) (y 0) * exp (K * t) ≤ dist (x t) (y t) := by
  intro H
  have h := H (fun _ z => -z) 1 1 (fun t => exp (-t)) (fun _ => 0)
    (fun t _ => LipschitzWith.of_dist_le_mul fun a b => by simp [dist_neg_neg])
    (fun t _ => ((hasDerivAt_neg t).exp.congr_deriv (by ring)).hasDerivWithinAt)
    (fun t _ => by simpa using hasDerivWithinAt_const t (Icc (0 : ℝ) 1) (0 : ℝ)) 1 ⟨zero_le_one, le_rfl⟩
  simp only [Real.dist_eq, sub_zero, abs_exp, neg_zero, exp_zero, NNReal.coe_one, mul_one] at h
  norm_num at h

/-- T2 with the order reversed at the end is false: nothing moves, `x = 0`, `y = 1`. -/
theorem T2_reversed_false : ¬ ∀ (v : ℝ → ℝ → ℝ) (K : ℝ≥0) (T : ℝ) (x y : ℝ → ℝ), (∀ t ∈ Icc 0 T, LipschitzWith K (v t)) →
    (∀ t ∈ Icc 0 T, HasDerivWithinAt x (v t (x t)) (Icc 0 T) t) → (∀ t ∈ Icc 0 T, HasDerivWithinAt y (v t (y t)) (Icc 0 T) t) →
    x 0 < y 0 → ∀ t ∈ Icc 0 T, y t < x t := by
  intro H
  have h := H (fun _ _ => 0) 0 1 (fun _ => 0) (fun _ => 1) (fun t _ => LipschitzWith.const 0)
    (fun t _ => hasDerivWithinAt_const t _ _) (fun t _ => hasDerivWithinAt_const t _ _) zero_lt_one 0 ⟨le_rfl, zero_le_one⟩
  norm_num at h

/-- T2 with a velocity that is only continuous in place, not Lipschitz, is false: `v = 2 sqrt |z|`, `x = -(1 - t)^2` runs into
the element that rests at `0`, at `t = 1`. So the Lipschitz condition is needed. -/
theorem T2_continuous_false : ¬ ∀ (v : ℝ → ℝ → ℝ) (T : ℝ) (x y : ℝ → ℝ), (∀ t ∈ Icc 0 T, Continuous (v t)) →
    (∀ t ∈ Icc 0 T, HasDerivWithinAt x (v t (x t)) (Icc 0 T) t) → (∀ t ∈ Icc 0 T, HasDerivWithinAt y (v t (y t)) (Icc 0 T) t) →
    x 0 < y 0 → ∀ t ∈ Icc 0 T, x t < y t := by
  intro H
  have h := H (fun _ z => 2 * √|z|) 1 (fun t => -(1 - t) ^ 2) (fun _ => 0) (fun t _ => by fun_prop)
    (fun t ht => by
      have e : 2 * √|-(1 - t) ^ 2| = 2 * (1 - t) := by
        rw [abs_neg, abs_of_nonneg (sq_nonneg _), sqrt_sq (by linarith [ht.2])]
      have hd := ((((hasDerivAt_id t).const_sub 1).pow 2).neg).hasDerivWithinAt (s := Icc 0 1)
      simp only [e]
      exact hd.congr_deriv (by simp))
    (fun t _ => by simpa using hasDerivWithinAt_const t (Icc (0 : ℝ) 1) (0 : ℝ)) (by norm_num) 1 ⟨zero_le_one, le_rfl⟩
  norm_num at h

/-- T4 with `h` in place of `h / n` is false: one direction, `n = 2`, `h = exp (-t)`, `v = 2 x`. -/
theorem T4_no_n_false : ¬ ∀ (C n : ℝ) (h : ℝ → (Unit → ℝ) → ℝ) (v : ℝ → (Unit → ℝ) → Unit → ℝ) (t : ℝ) (x : Unit → ℝ),
    0 < C → 0 < n → 0 < h t x → DifferentiableAt ℝ (fun s => h s x) t →
    (∀ i, DifferentiableAt ℝ (fun s => h t (Function.update x i s)) (x i)) →
    (Conserved (fun s y => C * h s y ^ n) v t x ↔ dt h t x + ∑ i, v t x i * dx h i t x + h t x * dv v t x = 0) := by
  intro H
  have hd : HasDerivAt (fun s : ℝ => exp (-s)) (-1) 0 := (hasDerivAt_neg (0 : ℝ)).exp.congr_deriv (by simp)
  have hp : 0 < (fun (s : ℝ) (_ : Unit → ℝ) => exp (-s)) 0 0 := exp_pos _
  have h := H 1 2 (fun s _ => exp (-s)) (fun _ y i => 2 * y i) 0 0 one_pos two_pos hp hd.differentiableAt
    (fun _ => differentiableAt_const _)
  rw [twin one_pos two_pos _ hp hd.differentiableAt (fun _ => differentiableAt_const _)] at h
  have e1 : dt (fun (s : ℝ) (_ : Unit → ℝ) => exp (-s)) 0 0 = -1 := hd.deriv
  have e2 : dv (fun (_ : ℝ) (y : Unit → ℝ) i => 2 * y i) 0 0 = 2 := by
    have : HasDerivAt (fun s : ℝ => 2 * s) 2 0 := ((hasDerivAt_id (0 : ℝ)).const_mul 2).congr_deriv (by simp)
    simpa [dv, dx] using this.deriv
  unfold DepthLaw at h
  rw [e1, e2] at h
  norm_num at h

end CXC1

#print axioms CXC1.shrink
#print axioms CXC1.stays_negative
#print axioms CXC1.no_meeting_dist
#print axioms CXC1.no_meeting
#print axioms CXC1.no_meeting_forever
#print axioms CXC1.order_line
#print axioms CXC1.axis_stays
#print axioms CXC1.order_axis
#print axioms CXC1.order_axis_forever
#print axioms CXC1.free_cross
#print axioms CXC1.mirror_line
#print axioms CXC1.mirror_space
#print axioms CXC1.mirror_space_forever
#print axioms CXC1.twin
#print axioms CXC1.twin_two
#print axioms CXC1.pressure_pull
#print axioms CXC1.T1_plus_false
#print axioms CXC1.T2_reversed_false
#print axioms CXC1.T2_continuous_false
#print axioms CXC1.T4_no_n_false
