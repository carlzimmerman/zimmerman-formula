import Mathlib
/-! HEQ2: can a conserved charge with signs give every halo of cold dark energy a push of its own? Statements T1 to T6 of FROZEN_CRITERIA.md.
Units with 4 pi G inside the pulls. a0 is any positive number. Information only; kappa = 1/2, 5.41 and L* are FITTED. -/
namespace HEQ2
open Real

/-- T1. Two kinds with charges p, q rest at one place: the push p X and q X both balance the pull g. Then the charges are equal. -/
theorem one_kind {p q X g : ℝ} (hg : g ≠ 0) (a : p * X = g) (b : q * X = g) : p = q := by
  have hX : X ≠ 0 := by rintro rfl; exact hg (by simpa using a.symm)
  exact mul_right_cancel₀ hX (a.trans b.symm)

/-- A round halo of share f at rest: X the push field, gc the pull of its cold part, gb that of ordinary matter, g the whole pull. -/
structure Rest (a0 f gb gc X g : ℝ) : Prop where
  field : X / (1 + X / a0) = f * gc
  still : f * X = g
  whole : g = gb + gc

/-- T2. The law holds at every pull if and only if the share is one. -/
theorem law_needs_full_share {a0 f : ℝ} (ha : 0 < a0) (hf : 0 < f) :
    (∀ g gb gc X, 0 < g → Rest a0 f gb gc X g → g ^ 2 = gb * (a0 + g)) ↔ f = 1 := by
  constructor
  · intro H
    have hX : 0 < a0 / f := by positivity
    have h := H a0 (a0 - a0 / f / (1 + a0 / f / a0) / f) (a0 / f / (1 + a0 / f / a0) / f) (a0 / f) ha
      ⟨by field_simp, by field_simp, by ring⟩
    have e : a0 / f / (1 + a0 / f / a0) / f = a0 / (f * (f + 1)) := by field_simp
    rw [e] at h
    have hh : a0 / (f * (f + 1)) = a0 / 2 := by nlinarith
    have : f * (f + 1) = 2 := by
      have hp : f * (f + 1) ≠ 0 := by positivity
      field_simp at hh; linarith
    nlinarith
  · rintro rfl g gb gc X hg ⟨h1, h2, h3⟩
    have hX : X = g := by linarith
    subst hX
    have : X / (1 + X / a0) = X * a0 / (a0 + X) := by field_simp
    rw [this, one_mul] at h1
    have hp : a0 + X ≠ 0 := by positivity
    have : gb = X - X * a0 / (a0 + X) := by linarith
    rw [this]; field_simp; ring

/-- Added after freezing. For every share the push of a round body is at least f^2 times the pull of its cold part, so its own net pull is at most (1 - f^2) of it, however strong the pull. -/
theorem push_at_least {a0 f gb gc X g : ℝ} (ha : 0 < a0) (hf : 0 < f) (hg : 0 < g) (h : Rest a0 f gb gc X g) : f ^ 2 * gc ≤ f * X := by
  have hX : 0 < X := by have := h.still; by_contra c; nlinarith [mul_nonneg hf.le (neg_nonneg.2 (not_lt.1 c))]
  have q : 0 ≤ X / a0 := by positivity
  have : X / (1 + X / a0) ≤ X := div_le_self hX.le (by linarith)
  rw [h.field] at this; nlinarith [mul_le_mul_of_nonneg_left this hf.le]

/-- Added after freezing. A halo whose share is below one can rest only where the pull is at least a0 (1/f - f): it sinks out of the region where the law is seen. -/
theorem low_share_sinks {a0 f gb gc X g : ℝ} (ha : 0 < a0) (hf : 0 < f) (hg : 0 < g) (hb : 0 ≤ gb) (h : Rest a0 f gb gc X g) : a0 * (1 / f - f) ≤ g := by
  obtain ⟨h1, h2, h3⟩ := h
  have e : X = g / f := by rw [← h2]; field_simp
  have k : gc = g * a0 / (f * (f * a0 + g)) := by
    have : f * gc = g * a0 / (f * a0 + g) := by rw [← h1, e]; field_simp
    have hp : f * a0 + g ≠ 0 := by positivity
    field_simp at this ⊢; linarith
  have l : gc ≤ g := by linarith
  rw [k, div_le_iff₀ (by positivity)] at l
  have l2 : a0 ≤ f * (f * a0 + g) := by nlinarith
  have : a0 * (1 / f - f) = (a0 - f * f * a0) / f := by field_simp
  rw [this, div_le_iff₀ hf]; nlinarith

/-- Added after the review (second reader's statement). At any single pull the law already forces the share to be one. -/
theorem one_pull {a0 f gb gc X g : ℝ} (ha : 0 < a0) (hf : 0 < f) (hg : 0 < g) (h : Rest a0 f gb gc X g) : g ^ 2 = gb * (a0 + g) ↔ f = 1 := by
  obtain ⟨h1, h2, h3⟩ := h
  have e : X = g / f := by rw [← h2]; field_simp
  have k : f * gc * (f * a0 + g) = g * a0 := by rw [← h1, e]; field_simp
  have b : gb = g - gc := by linarith
  subst b
  have hp : 0 < f * a0 + g := by positivity
  constructor
  · intro L
    have L' : gc * (a0 + g) = g * a0 := by nlinarith
    have c : gc ≠ 0 := by rintro rfl; have := mul_pos hg ha; linarith
    have : gc * ((f - 1) * ((f + 1) * a0 + g)) = 0 := by nlinarith
    rcases mul_eq_zero.1 this with q | q
    · exact absurd q c
    · rcases mul_eq_zero.1 q with q | q
      · linarith
      · have : 0 < (f + 1) * a0 + g := by positivity
        linarith
  · rintro rfl; nlinarith

/-- Added after the review. Signs free to part, cold part alone: a and b the unevenness of the two signs, each pulled only by the other (twice).
    Whatever grows at rate L (in units of 4 pi G rho) has L^2 = 1 - f^2: slower than an even mix for every share that is not zero, and not at all at share one. -/
theorem loose_signs {f L a b : ℝ} (h1 : L * a = (1 - f) * b) (h2 : L * b = (1 + f) * a) (n : a ≠ 0 ∨ b ≠ 0) : L ^ 2 = 1 - f ^ 2 := by
  rcases n with n | n
  · exact mul_right_cancel₀ n (by linear_combination L * h1 + (1 - f) * h2)
  · exact mul_right_cancel₀ n (by linear_combination L * h2 + (1 + f) * h1)

/-- T3. Both signs moving together, no ordinary matter. In the matter age (H = 2/(3t), 4 pi G rho = 2/(3 t^2)) the unevenness t^p of a medium with share f solves the growth equation
    d'' + 2 H d' = 4 pi G rho (1 - f^2) d  at a time t if and only if p^2 + p/3 = (2/3)(1 - f^2). -/
theorem share_growth {t p f : ℝ} (ht : 0 < t) :
    (deriv (deriv fun s : ℝ => s ^ p) t + 2 * (2 / (3 * t)) * deriv (fun s : ℝ => s ^ p) t = 2 / (3 * t ^ 2) * (1 - f ^ 2) * t ^ p) ↔
      p ^ 2 + p / 3 = 2 / 3 * (1 - f ^ 2) := by
  have d : ∀ q : ℝ, ∀ s : ℝ, 0 < s → deriv (fun u : ℝ => u ^ q) s = q * s ^ (q - 1) := fun q s hs => (hasDerivAt_rpow_const (Or.inl hs.ne')).deriv
  have dd : deriv (deriv fun s : ℝ => s ^ p) t = p * ((p - 1) * t ^ (p - 1 - 1)) := by
    have : deriv (fun s : ℝ => s ^ p) =ᶠ[nhds t] fun s => p * s ^ (p - 1) := by
      filter_upwards [lt_mem_nhds ht] with s hs using d p s hs
    rw [this.deriv_eq, deriv_const_mul _ (hasDerivAt_rpow_const (Or.inl ht.ne')).differentiableAt, d _ _ ht]
  have e1 : t ^ (p - 1) = t ^ p / t := by rw [rpow_sub_one ht.ne']
  have e2 : t ^ (p - 1 - 1) = t ^ p / t / t := by rw [rpow_sub_one ht.ne', rpow_sub_one ht.ne']
  rw [dd, d p t ht, e1, e2]
  have hp : 0 < t ^ p := rpow_pos_of_pos ht p
  constructor
  · intro h; field_simp at h; nlinarith
  · intro h; field_simp; nlinarith

/-- T3, the use: a medium of full share does not gather. -/
theorem full_share_no_growth {p f : ℝ} (hf : 1 ≤ f ^ 2) (h : p ^ 2 + p / 3 = 2 / 3 * (1 - f ^ 2)) : p ≤ 0 := by nlinarith [sq_nonneg p]

/-- T4. The difference between the two signs swings and never grows: D'' + 2 H D' + w D = 0, w = 4 pi G rho > 0 falls as the density, w' = -3 H w, H >= 0. -/
theorem charge_mode_swings {D D1 D2 H w : ℝ → ℝ} {s : Set ℝ} (hs : Convex ℝ s) (h0 : ∀ t ∈ s, HasDerivAt D (D1 t) t) (h1 : ∀ t ∈ s, HasDerivAt D1 (D2 t) t)
    (hw : ∀ t ∈ s, HasDerivAt w (-3 * H t * w t) t) (wp : ∀ t ∈ s, 0 < w t) (Hp : ∀ t ∈ s, 0 ≤ H t)
    (eq : ∀ t ∈ s, D2 t + 2 * H t * D1 t + w t * D t = 0) : AntitoneOn (fun t => D t ^ 2 + D1 t ^ 2 / w t) s := by
  have key : ∀ t ∈ s, HasDerivAt (fun t => D t ^ 2 + D1 t ^ 2 / w t) (-(H t * D1 t ^ 2 / w t)) t := by
    intro t ht
    have h : HasDerivAt (fun t => D t ^ 2 + D1 t ^ 2 / w t) _ t := ((h0 t ht).pow 2).add (((h1 t ht).pow 2).div (hw t ht) (wp t ht).ne')
    refine h.congr_deriv ?_
    have e : D2 t = -(2 * H t * D1 t) - w t * D t := by linarith [eq t ht]
    have := (wp t ht).ne'
    simp only [Pi.pow_apply, e]; push_cast; field_simp; ring
  refine antitoneOn_of_deriv_nonpos hs (fun t ht => (key t ht).continuousAt.continuousWithinAt) (fun t ht => (key t (interior_subset ht)).differentiableAt.differentiableWithinAt) fun t ht => ?_
  rw [(key t (interior_subset ht)).deriv]
  have := div_nonneg (mul_nonneg (Hp t (interior_subset ht)) (sq_nonneg (D1 t))) (wp t (interior_subset ht)).le
  linarith

/-- T4, the use: starting at rest, the difference is never larger than it was at the start. -/
theorem difference_bounded {D D1 D2 H w : ℝ → ℝ} {a b : ℝ} (hab : a ≤ b) (h0 : ∀ t ∈ Set.Icc a b, HasDerivAt D (D1 t) t) (h1 : ∀ t ∈ Set.Icc a b, HasDerivAt D1 (D2 t) t)
    (hw : ∀ t ∈ Set.Icc a b, HasDerivAt w (-3 * H t * w t) t) (wp : ∀ t ∈ Set.Icc a b, 0 < w t) (Hp : ∀ t ∈ Set.Icc a b, 0 ≤ H t)
    (eq : ∀ t ∈ Set.Icc a b, D2 t + 2 * H t * D1 t + w t * D t = 0) (rest : D1 a = 0) : |D b| ≤ |D a| := by
  have h := charge_mode_swings (convex_Icc a b) h0 h1 hw wp Hp eq (Set.left_mem_Icc.2 hab) (Set.right_mem_Icc.2 hab) hab
  have p : 0 ≤ D1 b ^ 2 / w b := div_nonneg (sq_nonneg _) (wp b (Set.right_mem_Icc.2 hab)).le
  simp only [rest] at h
  exact sq_le_sq.1 (by simpa using (le_add_of_nonneg_right p).trans h)

/-- T5. N pieces with charges of size one in any inner space (plus and minus is the case of the real line): share one only if all are the same. -/
theorem all_alike {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {N : ℕ} (n : Fin N → E) (h1 : ∀ i, ‖n i‖ = 1) (h : ‖∑ i, n i‖ = N) (i j : Fin N) : n i = n j := by
  set S := ∑ i, n i with hS
  have le : ∀ i, inner ℝ (n i) S ≤ (N : ℝ) := fun i => (real_inner_le_norm _ _).trans (by rw [h1, h, one_mul])
  have sum : ∑ i, inner ℝ (n i) S = ∑ _i : Fin N, (N : ℝ) := by
    rw [← sum_inner, ← hS, real_inner_self_eq_norm_sq, h]; simp [sq]
  have eq := (Finset.sum_eq_sum_iff_of_le fun i _ => le i).1 sum
  have hN : (N : ℝ) ≠ 0 := by have := Fin.pos i; positivity
  have all : ∀ i, n i = (N : ℝ)⁻¹ • S := by
    intro i
    have : ‖n i - (N : ℝ)⁻¹ • S‖ ^ 2 = 0 := by
      rw [norm_sub_sq_real, inner_smul_right, eq i (Finset.mem_univ i), h1, norm_smul, h, norm_inv, Real.norm_natCast]; field_simp; norm_num
    exact sub_eq_zero.1 (norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 this))
  rw [all i, all j]

/-- T6. With a contact attraction between like charges the rate^2 of separation is c^2 k^2 - W^2 (k large = small region): what can separate does so faster when smaller. -/
theorem smaller_first {c W k k' : ℝ} (hc : c ≠ 0) (hk : 0 < k) (hkk : k < k') : c ^ 2 * k ^ 2 - W ^ 2 < c ^ 2 * k' ^ 2 - W ^ 2 := by
  have : 0 < c ^ 2 := by positivity
  nlinarith [mul_pos this (sub_pos.2 hkk), mul_pos this hk, mul_pos (mul_pos this (sub_pos.2 hkk)) hk, mul_pos (mul_pos this (sub_pos.2 hkk)) (hk.trans hkk)]
end HEQ2
#print axioms HEQ2.one_kind
#print axioms HEQ2.law_needs_full_share
#print axioms HEQ2.push_at_least
#print axioms HEQ2.low_share_sinks
#print axioms HEQ2.one_pull
#print axioms HEQ2.loose_signs
#print axioms HEQ2.share_growth
#print axioms HEQ2.full_share_no_growth
#print axioms HEQ2.charge_mode_swings
#print axioms HEQ2.difference_bounded
#print axioms HEQ2.all_alike
#print axioms HEQ2.smaller_first
