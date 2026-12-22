import Mathlib

/-!
# NWT9: an action whose law reads baryons only

Lean certifies that the conclusions follow from the premises, not the premises. `b`, `c` are the baryon and cold densities, points of any
normed space; `W b c` is the static energy left when every field is eliminated; `N` is Newton's response, `P` the law's extra response.
-/

namespace NWT9
open Real

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- **Equal fall kills the law.** If baryons and cold feel the same potential `N (b + c) + P b`, then `P` is a constant: there is no law. -/
theorem equal_fall_no_law (W : E → E → ℝ) (N : E → E →L[ℝ] ℝ) (P : E → E →L[ℝ] ℝ)
    (hW : ∀ b c, HasFDerivAt (fun q : E × E => W q.1 q.2)
      ((N (b + c) + P b).comp (ContinuousLinearMap.fst ℝ E E) + (N (b + c) + P b).comp (ContinuousLinearMap.snd ℝ E E)) (b, c)) :
    ∀ b, P b = P 0 := by
  have sum_only : ∀ b c, W b c = W 0 (b + c) := by
    intro b c
    have hd : ∀ t : ℝ, HasDerivAt (fun t : ℝ => W (t • b) (b + c - t • b)) 0 t := by
      intro t
      have h1 : HasDerivAt (fun t : ℝ => t • b) b t := by simpa using (hasDerivAt_id t).smul_const b
      have h2 : HasDerivAt (fun t : ℝ => b + c - t • b) (-b) t := by simpa using h1.const_sub (b + c)
      have h := (hW (t • b) (b + c - t • b)).comp_hasDerivAt t (h1.prodMk h2)
      have e0 : ((N (t • b + (b + c - t • b)) + P (t • b)).comp (ContinuousLinearMap.fst ℝ E E)
          + (N (t • b + (b + c - t • b)) + P (t • b)).comp (ContinuousLinearMap.snd ℝ E E)) (b, -b) = 0 := by
        simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.comp_apply, ContinuousLinearMap.coe_fst', ContinuousLinearMap.coe_snd', map_neg]
        ring
      rw [e0] at h
      exact h
    have := is_const_of_deriv_eq_zero (fun t => (hd t).differentiableAt) (fun t => (hd t).deriv) 1 0
    simpa using this
  have dc : ∀ b c, HasFDerivAt (fun y => W b y) (N (b + c) + P b) c := by
    intro b c
    have h2 : HasFDerivAt (fun y : E => (b, y)) (ContinuousLinearMap.inr ℝ E E) c := hasFDerivAt_prodMk_right b c
    have h := (hW b c).comp c h2
    have e0 : ((N (b + c) + P b).comp (ContinuousLinearMap.fst ℝ E E) + (N (b + c) + P b).comp (ContinuousLinearMap.snd ℝ E E)).comp
        (ContinuousLinearMap.inr ℝ E E) = N (b + c) + P b := by
      ext v; simp
    rw [e0] at h
    exact h
  intro b
  have h1 := dc b (-b)
  have h2 : HasFDerivAt (fun y => W 0 (b + y)) (N (0 + (b + -b)) + P 0) (-b) := by
    have h := (dc 0 (b + -b)).comp (-b) ((hasFDerivAt_id (-b)).const_add b)
    rw [ContinuousLinearMap.comp_id] at h
    exact h
  have he : (fun y => W b y) = fun y => W 0 (b + y) := by funext y; exact sum_only b y
  rw [he] at h1
  have h := h1.unique h2
  simpa using h

/-- **What the cold component must feel.** If baryons feel `N (b + c) + P b` and `N` is symmetric, the cold component feels `N b` plus
something that does not depend on the baryons: Newton's pull of the baryons and never the law's. -/
theorem cold_feels_newton (W : E → E → ℝ) (N : E →L[ℝ] E →L[ℝ] ℝ) (P : E → E →L[ℝ] ℝ) (Uc : E → E → E →L[ℝ] ℝ)
    (sym : ∀ u v, N u v = N v u)
    (hb : ∀ b c, HasFDerivAt (fun x => W x c) (N (b + c) + P b) b) (hc : ∀ b c, HasFDerivAt (fun y => W b y) (Uc b c) c) :
    ∀ b c, Uc b c - N b = Uc 0 c := by
  have key : ∀ b c c', (W b c - N b c) - (W b c' - N b c') = (W 0 c - W 0 c') := by
    intro b c c'
    have lin : ∀ y x : E, HasFDerivAt (fun x => N x y) (N y) x := by
      intro y x
      have h : HasFDerivAt (fun x => N x y) (N.flip y) x := (N.flip y).hasFDerivAt
      have e : N.flip y = N y := by ext v; simp [sym v y]
      rwa [e] at h
    have hd : ∀ x, HasFDerivAt (fun x => (W x c - N x c) - (W x c' - N x c')) (0 : E →L[ℝ] ℝ) x := by
      intro x
      have h := ((hb x c).sub (lin c x)).sub ((hb x c').sub (lin c' x))
      have e0 : N (x + c) + P x - N c - (N (x + c') + P x - N c') = 0 := by
        rw [map_add, map_add]; abel
      rw [e0] at h
      exact h
    have := is_const_of_fderiv_eq_zero (𝕜 := ℝ) (fun x => (hd x).differentiableAt) (fun x => (hd x).fderiv) b 0
    simpa using this
  intro b c
  have h1 : HasFDerivAt (fun y => W b y - N b y) (Uc b c - N b) c := (hc b c).sub (N b).hasFDerivAt
  have h2 : HasFDerivAt (fun y => W 0 y + (W b 0 - N b 0 - W 0 0)) (Uc 0 c) c := (hc 0 c).add_const _
  have he : (fun y => W b y - N b y) = fun y => W 0 y + (W b 0 - N b 0 - W 0 0) := by
    funext y; have := key b y 0; linarith
  rw [he] at h1
  exact h1.unique h2

/-- The two field equations of C2, with `lPhi, lEta, lphi` the Laplacians: the law's source is the baryons, light's source is everything. -/
theorem cancelled_source (g rb rc lPhi lPsi lEta lphi : ℝ) (h1 : lPsi = lPhi) (h2 : lPsi - lEta = g * (rb + rc)) (h3 : lPhi - lEta - lphi = g * rc) :
    lphi = g * rb ∧ lPhi = g * (rb + rc) + lEta := by constructor <;> linarith

/-- Without a cold component C2 is SHO30's action: the bracket is at its stationary point in `Deta`, `Deta = A - Dphi`. -/
theorem reduces (A p : ℝ) : 4 * A * (A - p) - 2 * (A - p) ^ 2 - 4 * (A - p) * p = 2 * (A - p) ^ 2 := by ring

/-- **No ghost.** Kinetic form with the shift eliminated: `z` the clock's mode, `sb`, `sc` the speeds, `κ = λk² - (ρb+ρc)/2 > 0`. -/
theorem no_ghost (l k rb rc z sb sc : ℝ) (hl : 0 < l) (hk : 0 < k) (hb : 0 < rb) (hc : 0 < rc) (hκ : 0 < l * k ^ 2 - (rb + rc) / 2)
    (hne : z ≠ 0 ∨ sb ≠ 0 ∨ sc ≠ 0) :
    0 < rb * sb ^ 2 / 2 + rc * sc ^ 2 / 2 - 3 * (2 + 3 * l) * z ^ 2
      + (2 * (2 + 3 * l) * k * z + (rb * sb + rc * sc)) ^ 2 / (4 * (l * k ^ 2 - (rb + rc) / 2)) := by
  set κ := l * k ^ 2 - (rb + rc) / 2 with hκd
  set J := rb * sb + rc * sc with hJ
  have hr : 0 < rb + rc := by linarith
  have cs : rb * sb ^ 2 / 2 + rc * sc ^ 2 / 2 = J ^ 2 / (2 * (rb + rc)) + rb * rc * (sb - sc) ^ 2 / (2 * (rb + rc)) := by
    rw [hJ]; field_simp; ring
  have hk2 : l * k ^ 2 = κ + (rb + rc) / 2 := by rw [hκd]; ring
  have hlk : 0 < l * k ^ 2 := by positivity
  -- complete the square in J
  have id : J ^ 2 / (2 * (rb + rc)) - 3 * (2 + 3 * l) * z ^ 2 + (2 * (2 + 3 * l) * k * z + J) ^ 2 / (4 * κ)
      = (2 * (l * k ^ 2) * J + 2 * (2 + 3 * l) * k * z * (rb + rc)) ^ 2 / (8 * (l * k ^ 2) * κ * (rb + rc)) + 2 * (2 + 3 * l) / l * z ^ 2 := by
    have e : rb + rc = 2 * (l * k ^ 2 - κ) := by linarith
    have hr' : l * k ^ 2 - κ ≠ 0 := by intro h; rw [e, h] at hr; simp at hr
    rw [e]; field_simp; ring
  have A1 : 0 ≤ (2 * (l * k ^ 2) * J + 2 * (2 + 3 * l) * k * z * (rb + rc)) ^ 2 / (8 * (l * k ^ 2) * κ * (rb + rc)) := by positivity
  have A2 : 0 ≤ 2 * (2 + 3 * l) / l * z ^ 2 := by positivity
  have A3 : 0 ≤ rb * rc * (sb - sc) ^ 2 / (2 * (rb + rc)) := by positivity
  have tot : rb * sb ^ 2 / 2 + rc * sc ^ 2 / 2 - 3 * (2 + 3 * l) * z ^ 2 + (2 * (2 + 3 * l) * k * z + J) ^ 2 / (4 * κ)
      = rb * rc * (sb - sc) ^ 2 / (2 * (rb + rc)) + ((2 * (l * k ^ 2) * J + 2 * (2 + 3 * l) * k * z * (rb + rc)) ^ 2 / (8 * (l * k ^ 2) * κ * (rb + rc)) + 2 * (2 + 3 * l) / l * z ^ 2) := by
    rw [← id, cs]; ring
  rw [tot]
  by_cases hz : z = 0
  · subst hz
    by_cases hd : sb = sc
    · subst hd
      have hs : sb ≠ 0 := by rcases hne with h | h | h <;> first | exact absurd rfl h | exact h
      have hJ0 : J ≠ 0 := by rw [hJ, ← add_mul]; exact mul_ne_zero hr.ne' hs
      have : 0 < (2 * (l * k ^ 2) * J + 2 * (2 + 3 * l) * k * 0 * (rb + rc)) ^ 2 / (8 * (l * k ^ 2) * κ * (rb + rc)) := by
        have h0 : 2 * (l * k ^ 2) * J + 2 * (2 + 3 * l) * k * 0 * (rb + rc) ≠ 0 := by
          simp only [mul_zero, zero_mul, add_zero]; exact mul_ne_zero (by positivity) hJ0
        positivity
      linarith
    · have : 0 < rb * rc * (sb - sc) ^ 2 / (2 * (rb + rc)) := by
        have := sub_ne_zero.mpr hd
        positivity
      linarith
  · have : 0 < 2 * (2 + 3 * l) / l * z ^ 2 := by positivity
    linarith

/-- **No universe as written.** The uniform part of `eta` has an equation with no solution unless the cold density vanishes. -/
theorem no_background (N a rc eta : ℝ) (hN : 0 < N) (ha : 0 < a) (h : N * a ^ 3 * rc * exp (-eta) = 0) : rc = 0 := by
  have : N * a ^ 3 ≠ 0 := by positivity
  have h' := (mul_eq_zero.mp h).resolve_right (exp_pos _).ne'
  exact (mul_eq_zero.mp h').resolve_left this

/-- With the added term the equation `9 ξ H² eta = q (1 - eta)` (first order, `q = 8πGρ_c`) has a solution between 0 and 1. -/
theorem background_repaired (xi H q : ℝ) (hx : 0 < xi) (hH : 0 < H) (hq : 0 < q) :
    ∃ eta, 9 * xi * H ^ 2 * eta = q * (1 - eta) ∧ 0 < eta ∧ eta < 1 := by
  refine ⟨q / (9 * xi * H ^ 2 + q), by field_simp; ring, by positivity, ?_⟩
  rw [div_lt_one (by positivity)]
  have : 0 < 9 * xi * H ^ 2 := by positivity
  linarith

/-- The added term with the background mixes `dK` and `deta`; the form stays positive when `ξ > 4 Ω_c² / (9 λ)`. -/
theorem repaired_form_positive (l xi H O x y : ℝ) (hl : 0 < l) (hH : 0 < H) (hx : 4 * O ^ 2 < 9 * l * xi) (h : x ≠ 0 ∨ y ≠ 0) :
    0 < l * x ^ 2 + 4 * H * O * x * y + 9 * xi * H ^ 2 * y ^ 2 := by
  have e : l * (l * x ^ 2 + 4 * H * O * x * y + 9 * xi * H ^ 2 * y ^ 2) = (l * x + 2 * H * O * y) ^ 2 + (9 * l * xi - 4 * O ^ 2) * H ^ 2 * y ^ 2 := by ring
  have hp : 0 < l * (l * x ^ 2 + 4 * H * O * x * y + 9 * xi * H ^ 2 * y ^ 2) := by
    rw [e]
    have d : 0 < 9 * l * xi - 4 * O ^ 2 := by linarith
    by_cases hy : y = 0
    · subst hy
      have hx0 : x ≠ 0 := by rcases h with h | h; exact h; exact absurd rfl h
      have : 0 < (l * x) ^ 2 := by positivity
      simpa using this
    · have : 0 < (9 * l * xi - 4 * O ^ 2) * H ^ 2 * y ^ 2 := by positivity
      have := sq_nonneg (l * x + 2 * H * O * y)
      linarith
  exact (mul_pos_iff_of_pos_left hl).mp hp

/-- The clock's own wave is stable for every `λ > 0`, `W > 0`. -/
theorem clock_wave (l w : ℝ) (hl : 0 < l) (hw : 0 < w) : 0 < l / (w * (2 + 3 * l)) := by positivity

/-! The five altered statements of `NWT9_MUTATE.lean` are false, not only unproved. -/

theorem m1_false : ¬ ∀ g rb rc lPhi lPsi lEta lphi : ℝ, lPsi = lPhi → lPsi - lEta = g * (rb + rc) → lPhi - lEta - lphi = 0 → lphi = g * rb := by
  intro h; have := h 1 1 1 2 2 0 2 rfl (by norm_num) (by norm_num); norm_num at this

theorem m2_false : ¬ ∀ A p : ℝ, 4 * A * (A - p) - 2 * (A - p) ^ 2 + 4 * (A - p) * p = 2 * (A - p) ^ 2 := by
  intro h; have := h 2 1; norm_num at this

theorem m3_false : ¬ ∃ eta : ℝ, (1 : ℝ) * 1 ^ 3 * 1 * exp (-eta) = 0 := by
  rintro ⟨eta, h⟩; have := exp_pos (-eta); simp at h

theorem m4_false : ¬ ∀ l xi H O x y : ℝ, 0 < l → 0 < H → 0 < xi → (x ≠ 0 ∨ y ≠ 0) →
    0 < l * x ^ 2 + 4 * H * O * x * y + 9 * xi * H ^ 2 * y ^ 2 := by
  intro h; have := h 1 (1 / 100) 1 1 (-1) 1 (by norm_num) (by norm_num) (by norm_num) (Or.inr one_ne_zero); norm_num at this

theorem m5_false : ¬ ∀ l w : ℝ, l < 0 → 0 < w → 0 < l / (w * (2 + 3 * l)) := by
  intro h; have := h (-1 / 3) 1 (by norm_num) (by norm_num); norm_num at this

end NWT9

#print axioms NWT9.equal_fall_no_law
#print axioms NWT9.cold_feels_newton
#print axioms NWT9.no_ghost
#print axioms NWT9.repaired_form_positive
