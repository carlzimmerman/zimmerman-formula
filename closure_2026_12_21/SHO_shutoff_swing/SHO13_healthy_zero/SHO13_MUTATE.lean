import Mathlib

/-!
# SHO13: zeros of energy that a law with a never-falling extra pull allows

Units: accelerations in a0, energies in a0^2/(8 pi G).  x = total pull, `p x` = extra pull.
`V` = J(0)/a^2, so J(x)/a^2 = V - 2 G(x).  Metric (-+++), S = (c^4/16 pi G) Int sqrt(-g)[R - 2J].
Physical premises are definitions or hypotheses with a comment.  Lean does not certify them.
-/

open Set MeasureTheory Filter Topology intervalIntegral

noncomputable section

namespace SHO13

/-- Running sum of the extra pull. -/
def G (p : ℝ → ℝ) (X : ℝ) : ℝ := ∫ x in (0:ℝ)..X, p x
/-- The function W of the action, as a function of the field: x p - G. -/
def W (p : ℝ → ℝ) (X : ℝ) : ℝ := X * p X - G p X
/-- PREMISE (health, SHO9): the extra pull never falls. -/
def Healthy (p : ℝ → ℝ) : Prop := MonotoneOn p (Ici 0)
/-- PREMISES P2, Einstein equation, definition of kappa, in the form derived in SHO1 (canonical footing). -/
def IsKappa (V kappa : ℝ) : Prop := 0 < kappa ∧ kappa ^ 2 * V = 8 * Real.pi

/-! ## 0. Sign conventions -/

/-- Lapse equation of a uniform universe, L(n) = -6 s v^2/n - 2 J n s^3 (s scale factor, v its rate):
an expanding empty universe has J > 0 and v^2/s^2 = J/3. -/
theorem desitter_sign {J s v : ℝ} (hs : 0 < s) (hv : v ≠ 0)
    (h : HasDerivAt (fun n : ℝ => -6 * s * v ^ 2 / n - 2 * J * n * s ^ 3) 0 1) :
    0 < J ∧ v ^ 2 / s ^ 2 = J / 3 := by
  have h1 : HasDerivAt (fun n : ℝ => -6 * s * v ^ 2 / n - 2 * J * n * s ^ 3)
      (6 * s * v ^ 2 - 2 * J * s ^ 3) 1 := by
    have a := ((hasDerivAt_id (1:ℝ)).inv one_ne_zero).const_mul (-6 * s * v ^ 2)
    have b := ((hasDerivAt_id (1:ℝ)).const_mul (2 * J)).mul_const (s ^ 3)
    refine ((a.sub b).congr_deriv (by simp)).congr_of_eventuallyEq
      (Eventually.of_forall fun n => by simp [div_eq_mul_inv])
  have e := h.unique h1
  have e2 : 2 * s * (3 * v ^ 2 - J * s ^ 2) = 0 := by linarith
  have e3 : 3 * v ^ 2 = J * s ^ 2 := by
    rcases mul_eq_zero.mp e2 with h | h
    · linarith
    · linarith
  have hv2 : 0 < v ^ 2 := by positivity
  refine ⟨?_, ?_⟩
  · by_contra hJ; push Not at hJ
    nlinarith [mul_nonneg (neg_nonneg.mpr hJ) (sq_nonneg s)]
  · field_simp; linarith

/-- Energy density of a uniform field.  With lapse n and fixed dn = k, the field is x = k/n and the sector
Lagrangian is n (2 G(k/n) - V).  Minus its derivative by n is V + 2W. -/
theorem lapse_variation {p : ℝ → ℝ} {V k n : ℝ} (hn : 0 < n)
    (hG : HasDerivAt (G p) (p (k / n)) (k / n)) :
    HasDerivAt (fun m : ℝ => -(m * (2 * G p (k / m) - V))) (V + 2 * W p (k / n)) n := by
  have h1 : HasDerivAt (fun m : ℝ => k / m) (-k / n ^ 2) n := by
    have := ((hasDerivAt_id n).inv hn.ne').const_mul k
    refine (this.congr_deriv ?_).congr_of_eventuallyEq
      (Eventually.of_forall fun m => by simp [div_eq_mul_inv])
    simp; ring
  have h2 := (hasDerivAt_id n).mul (((hG.comp n h1).const_mul 2).sub_const V)
  refine (h2.neg).congr_deriv ?_
  simp only [id, Function.comp, W]
  field_simp
  ring

/-- For the adopted law the W above is the action's W = -p - ln(1-p). -/
theorem adopted_W {X : ℝ} (hX : 0 ≤ X) :
    W (fun x => x / (1 + x)) X = -(X / (1 + X)) - Real.log (1 - X / (1 + X)) := by
  have hG : G (fun x => x / (1 + x)) X = X - Real.log (1 + X) := by
    have hd : ∀ x ∈ uIcc 0 X, HasDerivAt (fun x : ℝ => x - Real.log (1 + x)) (x / (1 + x)) x := by
      intro x hx
      rw [uIcc_of_le hX] at hx
      have h0 : (0:ℝ) < 1 + x := by linarith [hx.1]
      have := (hasDerivAt_id x).sub (((hasDerivAt_id x).const_add 1).log h0.ne')
      refine this.congr_deriv ?_
      simp only [id]; field_simp; ring
    have hc : ContinuousOn (fun x : ℝ => x / (1 + x)) (uIcc 0 X) := by
      rw [uIcc_of_le hX]
      exact continuousOn_id.div (by fun_prop) (fun x hx => by have := hx.1; positivity)
    unfold G
    rw [integral_eq_sub_of_hasDerivAt hd hc.intervalIntegrable]
    simp
  have h0 : (0:ℝ) < 1 + X := by linarith
  have e : 1 - X / (1 + X) = (1 + X)⁻¹ := by field_simp; ring
  rw [W, hG, e, Real.log_inv]
  field_simp; ring

/-! ## 1. Tools -/

lemma no_kappa {V : ℝ} (h : V ≤ 0) : ¬ ∃ kappa, IsKappa V kappa := by
  rintro ⟨k, hk, e⟩
  have : k ^ 2 * V ≤ 0 := mul_nonpos_of_nonneg_of_nonpos (by positivity) h
  linarith [Real.pi_pos]

lemma Healthy.int {p : ℝ → ℝ} (hp : Healthy p) {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) :
    IntervalIntegrable p volume a b := by
  apply MonotoneOn.intervalIntegrable
  exact hp.mono fun x hx => le_trans (le_min ha hb) hx.1

lemma Healthy.le_level {p : ℝ → ℝ} {A : ℝ} (hp : Healthy p) (hA : Tendsto p atTop (𝓝 A))
    {x : ℝ} (hx : 0 ≤ x) : p x ≤ A := by
  refine ge_of_tendsto hA ?_
  filter_upwards [eventually_ge_atTop x] with y hy
  exact hp hx (hx.trans hy) hy

lemma G_le {p : ℝ → ℝ} {X c : ℝ} (hX : 0 ≤ X) (hi : IntervalIntegrable p volume 0 X)
    (h : ∀ x ∈ Icc 0 X, p x ≤ c) : G p X ≤ X * c := by
  have := integral_mono_on hX hi (intervalIntegrable_const (c := c)) h
  simpa [G] using this

/-- W is never negative for a healthy law. -/
theorem W_nonneg {p : ℝ → ℝ} (hp : Healthy p) {X : ℝ} (hX : 0 ≤ X) : 0 ≤ W p X := by
  have := G_le hX (hp.int le_rfl hX) (fun x hx => hp hx.1 hX hx.2)
  unfold W; linarith

/-! ## 2. Main theorems: the sign -/

/-- **T1. Zero energy density.**  PREMISES: healthy law; the energy density V + 2W + rho vanishes at some
field X, where rho >= 0 is the density that would source the extra pull (zero in a uniform field).
Then V <= 0: no positive dark energy, no kappa.  Any shape, any X. -/
theorem energy_zero_wrong_sign {p : ℝ → ℝ} (hp : Healthy p) {V X rho : ℝ} (hX : 0 ≤ X)
    (hrho : 0 ≤ rho) (h0 : V + 2 * W p X + rho = 0) : V ≤ 0 ∧ ¬ ∃ kappa, IsKappa V kappa := by
  have : V ≤ 0 := by linarith [W_nonneg hp hX]
  exact ⟨this, no_kappa this⟩

/-- **T2. Finite part.**  PREMISES: healthy law with level A; after removing the level term 2 A x the sector's
J vanishes at strong field.  Then V <= -2 x (A - p x) for every x >= 0, so V <= 0 and there is no kappa. -/
theorem finite_part_wrong_sign {p : ℝ → ℝ} (hp : Healthy p) {A V : ℝ} (hA : Tendsto p atTop (𝓝 A))
    (h0 : Tendsto (fun X => V - 2 * G p X + 2 * A * X) atTop (𝓝 0)) :
    (∀ x, 0 ≤ x → V ≤ -2 * (x * (A - p x))) ∧ V ≤ 0 ∧ ¬ ∃ kappa, IsKappa V kappa := by
  have key : ∀ x, 0 ≤ x → V ≤ -2 * (x * (A - p x)) := by
    intro x hx
    have : V + 2 * (x * (A - p x)) ≤ 0 := by
      refine ge_of_tendsto h0 ?_
      filter_upwards [eventually_ge_atTop x] with X hXx
      have h1 : G p x ≤ x * p x := G_le hx (hp.int le_rfl hx) (fun y hy => hp hy.1 hx hy.2)
      have h2 : ∫ y in x..X, p y ≤ (X - x) * A := by
        have := integral_mono_on hXx (hp.int hx (hx.trans hXx)) (intervalIntegrable_const (c := A))
          (fun y hy => hp.le_level hA (hx.trans hy.1))
        simpa using this
      have h3 : G p X = G p x + ∫ y in x..X, p y :=
        (integral_add_adjacent_intervals (hp.int le_rfl hx) (hp.int hx (hx.trans hXx))).symm
      rw [h3]; nlinarith
    linarith
  have hV : V ≤ 0 := by simpa using key 0 le_rfl
  exact ⟨key, hV, no_kappa hV⟩

/-- T2 with a strict sign: one field with the pull below its level is enough. -/
theorem finite_part_strict {p : ℝ → ℝ} (hp : Healthy p) {A V x : ℝ} (hA : Tendsto p atTop (𝓝 A))
    (h0 : Tendsto (fun X => V - 2 * G p X + 2 * A * X) atTop (𝓝 0)) (hx : 0 < x) (hlt : p x < A) :
    V < 0 := by
  have := (finite_part_wrong_sign hp hA h0).1 x hx.le
  nlinarith [mul_pos hx (sub_pos.mpr hlt)]

/-- **T3. The two readings are one.**  For a healthy law the finite-part condition implies that the energy
density V + 2W itself, with nothing removed, vanishes at strong field. -/
theorem finite_part_is_energy_zero {p : ℝ → ℝ} (hp : Healthy p) {A V : ℝ} (hA : Tendsto p atTop (𝓝 A))
    (h0 : Tendsto (fun X => V - 2 * G p X + 2 * A * X) atTop (𝓝 0)) :
    Tendsto (fun X => V + 2 * W p X) atTop (𝓝 0) := by
  have hhalf : Tendsto (fun X : ℝ => X / 2) atTop atTop := tendsto_id.atTop_div_const (by norm_num)
  have hd := h0.sub (h0.comp hhalf)
  have hsq : Tendsto (fun X => X * (A - p X)) atTop (𝓝 0) := by
    refine squeeze_zero' ?_ ?_ (by simpa using hd)
    · filter_upwards [eventually_ge_atTop (0:ℝ)] with X hX
      exact mul_nonneg hX (sub_nonneg.mpr (hp.le_level hA hX))
    · filter_upwards [eventually_ge_atTop (0:ℝ)] with X hX
      have h2 : (0:ℝ) ≤ X / 2 := by linarith
      have hle : X / 2 ≤ X := by linarith
      have h3 : G p X = G p (X/2) + ∫ y in (X/2)..X, p y :=
        (integral_add_adjacent_intervals (hp.int le_rfl h2) (hp.int h2 hX)).symm
      have h4 : ∫ y in (X/2)..X, p y ≤ (X - X/2) * p X := by
        have := integral_mono_on hle (hp.int h2 hX) (intervalIntegrable_const (c := p X))
          (fun y hy => hp (h2.trans hy.1) hX hy.2)
        simpa using this
      rw [h3]; nlinarith
  have := h0.sub (hsq.const_mul 2)
  rw [mul_zero, sub_zero] at this
  refine this.congr fun X => ?_
  unfold W; ring

/-- **T4. What would flip the sign.**  If the finite-part condition gives V > 0, the pull lies above its own
level somewhere, so it has to fall later: the law is not healthy.  No health premise is used. -/
theorem positive_needs_falling_pull {p : ℝ → ℝ} {A V : ℝ} (hA : Tendsto p atTop (𝓝 A))
    (hi : ∀ X, 0 ≤ X → IntervalIntegrable p volume 0 X)
    (h0 : Tendsto (fun X => V - 2 * G p X + 2 * A * X) atTop (𝓝 0)) (hV : 0 < V) :
    (∃ x, 0 ≤ x ∧ A < p x) ∧ ¬ Healthy p := by
  have h1 : ∃ x, 0 ≤ x ∧ A < p x := by
    by_contra hc
    push Not at hc
    have : V ≤ 0 := by
      refine ge_of_tendsto h0 ?_
      filter_upwards [eventually_ge_atTop (0:ℝ)] with X hX
      have := G_le hX (hi X hX) (fun x hx => hc x hx.1)
      linarith
    linarith
  refine ⟨h1, fun hp => ?_⟩
  obtain ⟨x, hx, hlt⟩ := h1
  linarith [hp.le_level hA hx]

/-- **T5. Zero trace of the stress, finite part** (V = G - W at strong field, level term removed). -/
theorem trace_zero_wrong_sign {p : ℝ → ℝ} (hp : Healthy p) {A V : ℝ} (hA : Tendsto p atTop (𝓝 A))
    (h0 : Tendsto (fun X => V - (G p X - W p X) + A * X) atTop (𝓝 0)) :
    V ≤ 0 ∧ ¬ ∃ kappa, IsKappa V kappa := by
  have hV : V ≤ 0 := by
    refine ge_of_tendsto h0 ?_
    filter_upwards [eventually_ge_atTop (0:ℝ)] with X hX
    have h1 := W_nonneg hp hX
    have h2 := mul_nonneg hX (sub_nonneg.mpr (hp.le_level hA hX))
    unfold W at *; nlinarith
  exact ⟨hV, no_kappa hV⟩

/-- **T6. No uniform field is a flat-space state.**  Zero pressure across the field (V = 2G) and zero energy
density together need a vanishing pull or a vanishing field. -/
theorem flat_state_only_without_field {p : ℝ → ℝ} {V X : ℝ}
    (h1 : V = 2 * G p X) (h2 : V + 2 * W p X = 0) : X = 0 ∨ p X = 0 := by
  have : X * p X = 0 := by unfold W at h2; linarith
  exact mul_eq_zero.mp this

/-! ## 3. Changing the variable of the removed term -/

/-- For a law with mu >= 0 (p <= x) the missing area is at least A^2/2. -/
lemma missing_area {p : ℝ → ℝ} (hp : Healthy p) {A X : ℝ} (hA : Tendsto p atTop (𝓝 A))
    (hmu : ∀ x, 0 ≤ x → p x ≤ x) (hA0 : 0 ≤ A) (hX : A ≤ X) : G p X ≤ A * X - A ^ 2 / 2 := by
  have h1 : G p A ≤ A ^ 2 / 2 := by
    have := integral_mono_on hA0 (hp.int le_rfl hA0) (intervalIntegrable_id) (fun x hx => hmu x hx.1)
    simpa [G] using this
  have h2 : ∫ y in A..X, p y ≤ (X - A) * A := by
    have := integral_mono_on hX (hp.int hA0 (hA0.trans hX)) (intervalIntegrable_const (c := A))
      (fun y hy => hp.le_level hA (hA0.trans hy.1))
    simpa using this
  have h3 : G p X = G p A + ∫ y in A..X, p y :=
    (integral_add_adjacent_intervals (hp.int le_rfl hA0) (hp.int hA0 (hA0.trans hX))).symm
  rw [h3]; nlinarith

/-- **T7 (M1). Level term removed in the Newtonian pull y = x - p, integral in x.**  PREMISES: healthy,
mu >= 0, level A >= 0.  The sign is no longer fixed, but V <= A^2, so kappa^2 >= 8 pi/A^2. -/
theorem newtonian_variable_bound {p : ℝ → ℝ} (hp : Healthy p) {A V : ℝ} (hA : Tendsto p atTop (𝓝 A))
    (hmu : ∀ x, 0 ≤ x → p x ≤ x) (hA0 : 0 ≤ A)
    (h0 : Tendsto (fun X => V - 2 * G p X + 2 * A * (X - p X)) atTop (𝓝 0)) :
    V ≤ A ^ 2 ∧ ∀ kappa, IsKappa V kappa → 8 * Real.pi ≤ kappa ^ 2 * A ^ 2 := by
  have h1 := h0.add (hA.const_mul (2 * A))
  have hV : V ≤ A ^ 2 := by
    have : V + A ^ 2 ≤ 0 + 2 * A * A := by
      refine ge_of_tendsto h1 ?_
      filter_upwards [eventually_ge_atTop A] with X hX
      have := missing_area hp hA hmu hA0 hX
      nlinarith
    nlinarith
  refine ⟨hV, fun k hk => ?_⟩
  rw [← hk.2]; exact mul_le_mul_of_nonneg_left hV (by positivity)

/-- T7 in the window: kappa <= 0.71 needs a level above 7 a0. -/
theorem newtonian_variable_level {p : ℝ → ℝ} (hp : Healthy p) {A V kappa : ℝ}
    (hA : Tendsto p atTop (𝓝 A)) (hmu : ∀ x, 0 ≤ x → p x ≤ x) (hA0 : 0 ≤ A)
    (h0 : Tendsto (fun X => V - 2 * G p X + 2 * A * (X - p X)) atTop (𝓝 0))
    (hk : IsKappa V kappa) (hw : kappa ≤ 0.71) : 7 < A := by
  have h := (newtonian_variable_bound hp hA hmu hA0 h0).2 kappa hk
  have hk2 : kappa ^ 2 ≤ 0.71 ^ 2 := pow_le_pow_left₀ hk.1.le hw 2
  by_contra hc; push Not at hc
  have hA2 : A ^ 2 ≤ 7 ^ 2 := pow_le_pow_left₀ hA0 hc 2
  have : kappa ^ 2 * A ^ 2 ≤ 0.71 ^ 2 * 7 ^ 2 := mul_le_mul hk2 hA2 (by positivity) (by positivity)
  nlinarith [Real.pi_gt_d2]

/-- **T8 (M2). Energies compared at equal source**, 2 Int p dy = 2G - p^2, level term removed in y.
The wrong sign is back. -/
theorem equal_source_wrong_sign {p : ℝ → ℝ} (hp : Healthy p) {A V : ℝ} (hA : Tendsto p atTop (𝓝 A))
    (hmu : ∀ x, 0 ≤ x → p x ≤ x) (hA0 : 0 ≤ A)
    (h0 : Tendsto (fun X => V - (2 * G p X - p X ^ 2) + 2 * A * (X - p X)) atTop (𝓝 0)) :
    V ≤ 0 ∧ ¬ ∃ kappa, IsKappa V kappa := by
  have h1 := (h0.sub (hA.pow 2)).add (hA.const_mul (2 * A))
  have hV : V ≤ 0 := by
    have : V + A ^ 2 ≤ 0 - A ^ 2 + 2 * A * A := by
      refine ge_of_tendsto h1 ?_
      filter_upwards [eventually_ge_atTop A] with X hX
      have := missing_area hp hA hmu hA0 hX
      nlinarith
    nlinarith
  exact ⟨hV, no_kappa hV⟩

/-! ## 4. The adopted law: the scale inside the logarithm -/

lemma adopted_G {X : ℝ} (hX : 0 ≤ X) : G (fun x => x / (1 + x)) X = X - Real.log (1 + X) := by
  have h := adopted_W hX
  have h0 : (0:ℝ) < 1 + X := by linarith
  have e : 1 - X / (1 + X) = (1 + X)⁻¹ := by field_simp; ring
  rw [e, Real.log_inv] at h
  unfold W at h
  have e2 : X * (X / (1 + X)) + X / (1 + X) = X := by field_simp; ring
  linarith

/-- **T9. Finite part for p = x/(1+x), log scale s (in a0):** V = -2 ln s, exactly. -/
theorem adopted_log_scale {V s : ℝ} (hs : 0 < s) :
    Tendsto (fun X => V - 2 * G (fun x => x / (1 + x)) X + 2 * X - 2 * Real.log (X / s)) atTop (𝓝 0)
      ↔ V = -2 * Real.log s := by
  have hlim : Tendsto (fun X => V - 2 * G (fun x => x / (1 + x)) X + 2 * X - 2 * Real.log (X / s))
      atTop (𝓝 (V + 2 * Real.log s)) := by
    have h1 : Tendsto (fun X : ℝ => Real.log (1 + X⁻¹)) atTop (𝓝 0) := by
      have : Tendsto (fun X : ℝ => 1 + X⁻¹) atTop (𝓝 1) := by
        simpa using (tendsto_inv_atTop_zero (𝕜 := ℝ)).const_add 1
      simpa using this.log one_ne_zero
    have h2 := (h1.const_mul 2).add_const (V + 2 * Real.log s)
    simp only [mul_zero, zero_add] at h2
    refine h2.congr' ?_
    filter_upwards [eventually_gt_atTop (0:ℝ)] with X hX
    have e : 1 + X⁻¹ = (1 + X) / X := by field_simp; ring
    rw [adopted_G hX.le, e, Real.log_div (by positivity) hX.ne', Real.log_div hX.ne' hs.ne']
    ring
  constructor
  · intro h; linarith [tendsto_nhds_unique h hlim]
  · intro h; rw [h] at hlim ⊢; simpa using hlim

/-- **T10. No selection.**  Every kappa > 0 has exactly one log scale; it is below a0. -/
theorem log_scale_no_selection {kappa : ℝ} (hk : 0 < kappa) :
    ∃! s : ℝ, 0 < s ∧ IsKappa (-2 * Real.log s) kappa := by
  refine ⟨Real.exp (-(4 * Real.pi / kappa ^ 2)), ⟨Real.exp_pos _, hk, ?_⟩, ?_⟩
  · rw [Real.log_exp]; field_simp; ring
  · rintro s ⟨hs, _, e⟩
    rw [← Real.exp_log hs]; congr 1
    field_simp; linarith

/-- T10, sign: a log scale at or above a0 leaves no kappa. -/
theorem log_scale_above_a0 {s : ℝ} (hs : 1 ≤ s) : ¬ ∃ kappa, IsKappa (-2 * Real.log s) kappa :=
  no_kappa (by linarith [Real.log_nonneg hs])

/-- T10 at kappa = 1/2: the scale has to be a0 exp(-16 pi). -/
theorem log_scale_at_half {s : ℝ} (hs : 0 < s) :
    IsKappa (-2 * Real.log s) (1/2) ↔ s = Real.exp (-(16 * Real.pi)) := by
  constructor
  · rintro ⟨_, e⟩
    rw [← Real.exp_log hs]; congr 1; linarith
  · intro h
    refine ⟨by norm_num, ?_⟩
    rw [h, Real.log_exp]; ring

/-! ## 5. The premises can be met: a healthy law with a finite missing area -/

/-- p = (1 - e^(-2x))/2 is healthy, has level 1/2, and the finite-part condition gives V = -1/2. -/
theorem example_law {V : ℝ} : Healthy (fun x => (1 - Real.exp (-2 * x)) / 2) ∧
    Tendsto (fun x : ℝ => (1 - Real.exp (-2 * x)) / 2) atTop (𝓝 (1 / 2)) ∧
    (Tendsto (fun X => V - 2 * G (fun x => (1 - Real.exp (-2 * x)) / 2) X + 2 * (1/2) * X) atTop (𝓝 0)
      ↔ V = -1 / 2) := by
  have he : Tendsto (fun x : ℝ => Real.exp (-2 * x)) atTop (𝓝 0) :=
    Real.tendsto_exp_atBot.comp (tendsto_id.const_mul_atTop_of_neg (by norm_num))
  refine ⟨?_, by simpa using (he.const_sub 1).div_const 2, ?_⟩
  · intro a _ b _ hab
    have : Real.exp (-2 * b) ≤ Real.exp (-2 * a) := Real.exp_le_exp.mpr (by linarith)
    show (1 - Real.exp (-2 * a)) / 2 ≤ (1 - Real.exp (-2 * b)) / 2
    linarith
  · have hG : ∀ X, G (fun x => (1 - Real.exp (-2 * x)) / 2) X = X / 2 + (Real.exp (-2 * X) - 1) / 4 := by
      intro X
      have hd : ∀ x ∈ uIcc 0 X, HasDerivAt (fun x : ℝ => x / 2 + (Real.exp (-2 * x) - 1) / 4)
          ((1 - Real.exp (-2 * x)) / 2) x := by
        intro x _
        have h1 := (((hasDerivAt_id x).const_mul (-2)).exp.sub_const 1).div_const 4
        refine (((hasDerivAt_id x).div_const 2).add h1).congr_deriv ?_
        simp only [id]; ring
      unfold G
      rw [integral_eq_sub_of_hasDerivAt hd (Continuous.intervalIntegrable (by fun_prop) _ _)]
      simp
    have hlim : Tendsto (fun X => V - 2 * G (fun x => (1 - Real.exp (-2 * x)) / 2) X + 2 * (1/2) * X)
        atTop (𝓝 (V + 1 / 2)) := by
      have := (he.const_mul (-1/2)).add_const (V + 1/2)
      rw [mul_zero, zero_add] at this
      refine this.congr fun X => ?_
      rw [hG]; ring
    constructor
    · intro h; linarith [tendsto_nhds_unique h hlim]
    · intro h; rw [h] at hlim ⊢
      have e : (-1:ℝ) / 2 + 1 / 2 = 0 := by norm_num
      rwa [e] at hlim

/-! ## WRONG TWINS: every theorem below must fail -/

-- TWIN desitter_sign
theorem desitter_sign_MUT {J s v : ℝ} (hs : 0 < s) (hv : v ≠ 0)
    (h : HasDerivAt (fun n : ℝ => -6 * s * v ^ 2 / n - 2 * J * n * s ^ 3) 0 1) :
    0 < J ∧ v ^ 2 / s ^ 2 = J / 6 := by
  have h1 : HasDerivAt (fun n : ℝ => -6 * s * v ^ 2 / n - 2 * J * n * s ^ 3)
      (6 * s * v ^ 2 - 2 * J * s ^ 3) 1 := by
    have a := ((hasDerivAt_id (1:ℝ)).inv one_ne_zero).const_mul (-6 * s * v ^ 2)
    have b := ((hasDerivAt_id (1:ℝ)).const_mul (2 * J)).mul_const (s ^ 3)
    refine ((a.sub b).congr_deriv (by simp)).congr_of_eventuallyEq
      (Eventually.of_forall fun n => by simp [div_eq_mul_inv])
  have e := h.unique h1
  have e2 : 2 * s * (3 * v ^ 2 - J * s ^ 2) = 0 := by linarith
  have e3 : 3 * v ^ 2 = J * s ^ 2 := by
    rcases mul_eq_zero.mp e2 with h | h
    · linarith
    · linarith
  have hv2 : 0 < v ^ 2 := by positivity
  refine ⟨?_, ?_⟩
  · by_contra hJ; push Not at hJ
    nlinarith [mul_nonneg (neg_nonneg.mpr hJ) (sq_nonneg s)]
  · field_simp; linarith

-- TWIN lapse_variation
theorem lapse_variation_MUT {p : ℝ → ℝ} {V k n : ℝ} (hn : 0 < n)
    (hG : HasDerivAt (G p) (p (k / n)) (k / n)) :
    HasDerivAt (fun m : ℝ => -(m * (2 * G p (k / m) - V))) (V - 2 * W p (k / n)) n := by
  have h1 : HasDerivAt (fun m : ℝ => k / m) (-k / n ^ 2) n := by
    have := ((hasDerivAt_id n).inv hn.ne').const_mul k
    refine (this.congr_deriv ?_).congr_of_eventuallyEq
      (Eventually.of_forall fun m => by simp [div_eq_mul_inv])
    simp; ring
  have h2 := (hasDerivAt_id n).mul (((hG.comp n h1).const_mul 2).sub_const V)
  refine (h2.neg).congr_deriv ?_
  simp only [id, Function.comp, W]
  field_simp
  ring

-- TWIN adopted_W
theorem adopted_W_MUT {X : ℝ} (hX : 0 ≤ X) :
    W (fun x => x / (1 + x)) X = -(X / (1 + X)) + Real.log (1 - X / (1 + X)) := by
  have hG : G (fun x => x / (1 + x)) X = X - Real.log (1 + X) := by
    have hd : ∀ x ∈ uIcc 0 X, HasDerivAt (fun x : ℝ => x - Real.log (1 + x)) (x / (1 + x)) x := by
      intro x hx
      rw [uIcc_of_le hX] at hx
      have h0 : (0:ℝ) < 1 + x := by linarith [hx.1]
      have := (hasDerivAt_id x).sub (((hasDerivAt_id x).const_add 1).log h0.ne')
      refine this.congr_deriv ?_
      simp only [id]; field_simp; ring
    have hc : ContinuousOn (fun x : ℝ => x / (1 + x)) (uIcc 0 X) := by
      rw [uIcc_of_le hX]
      exact continuousOn_id.div (by fun_prop) (fun x hx => by have := hx.1; positivity)
    unfold G
    rw [integral_eq_sub_of_hasDerivAt hd hc.intervalIntegrable]
    simp
  have h0 : (0:ℝ) < 1 + X := by linarith
  have e : 1 - X / (1 + X) = (1 + X)⁻¹ := by field_simp; ring
  rw [W, hG, e, Real.log_inv]
  field_simp; ring

-- TWIN W_nonneg
theorem W_nonneg_MUT {p : ℝ → ℝ} (hp : Healthy p) {X : ℝ} (hX : 0 ≤ X) : W p X ≤ 0 := by
  have := G_le hX (hp.int le_rfl hX) (fun x hx => hp hx.1 hX hx.2)
  unfold W; linarith

-- TWIN energy_zero_wrong_sign
theorem energy_zero_wrong_sign_MUT {p : ℝ → ℝ} (hp : Healthy p) {V X rho : ℝ} (hX : 0 ≤ X)
    (hrho : 0 ≤ rho) (h0 : V + 2 * W p X + rho = 0) : 0 ≤ V ∧ ¬ ∃ kappa, IsKappa V kappa := by
  have : V ≤ 0 := by linarith [W_nonneg hp hX]
  exact ⟨this, no_kappa this⟩

-- TWIN finite_part_wrong_sign
theorem finite_part_wrong_sign_MUT {p : ℝ → ℝ} (hp : Healthy p) {A V : ℝ} (hA : Tendsto p atTop (𝓝 A))
    (h0 : Tendsto (fun X => V - 2 * G p X + 2 * A * X) atTop (𝓝 0)) :
    (∀ x, 0 ≤ x → V ≥ -2 * (x * (A - p x))) ∧ V ≤ 0 ∧ ¬ ∃ kappa, IsKappa V kappa := by
  have key : ∀ x, 0 ≤ x → V ≤ -2 * (x * (A - p x)) := by
    intro x hx
    have : V + 2 * (x * (A - p x)) ≤ 0 := by
      refine ge_of_tendsto h0 ?_
      filter_upwards [eventually_ge_atTop x] with X hXx
      have h1 : G p x ≤ x * p x := G_le hx (hp.int le_rfl hx) (fun y hy => hp hy.1 hx hy.2)
      have h2 : ∫ y in x..X, p y ≤ (X - x) * A := by
        have := integral_mono_on hXx (hp.int hx (hx.trans hXx)) (intervalIntegrable_const (c := A))
          (fun y hy => hp.le_level hA (hx.trans hy.1))
        simpa using this
      have h3 : G p X = G p x + ∫ y in x..X, p y :=
        (integral_add_adjacent_intervals (hp.int le_rfl hx) (hp.int hx (hx.trans hXx))).symm
      rw [h3]; nlinarith
    linarith
  have hV : V ≤ 0 := by simpa using key 0 le_rfl
  exact ⟨key, hV, no_kappa hV⟩

-- TWIN finite_part_strict
theorem finite_part_strict_MUT {p : ℝ → ℝ} (hp : Healthy p) {A V x : ℝ} (hA : Tendsto p atTop (𝓝 A))
    (h0 : Tendsto (fun X => V - 2 * G p X + 2 * A * X) atTop (𝓝 0)) (hx : 0 < x) (hlt : p x < A) :
    0 < V := by
  have := (finite_part_wrong_sign hp hA h0).1 x hx.le
  nlinarith [mul_pos hx (sub_pos.mpr hlt)]

-- TWIN finite_part_is_energy_zero
theorem finite_part_is_energy_zero_MUT {p : ℝ → ℝ} (hp : Healthy p) {A V : ℝ} (hA : Tendsto p atTop (𝓝 A))
    (h0 : Tendsto (fun X => V - 2 * G p X + 2 * A * X) atTop (𝓝 0)) :
    Tendsto (fun X => V - 2 * W p X) atTop (𝓝 0) := by
  have hhalf : Tendsto (fun X : ℝ => X / 2) atTop atTop := tendsto_id.atTop_div_const (by norm_num)
  have hd := h0.sub (h0.comp hhalf)
  have hsq : Tendsto (fun X => X * (A - p X)) atTop (𝓝 0) := by
    refine squeeze_zero' ?_ ?_ (by simpa using hd)
    · filter_upwards [eventually_ge_atTop (0:ℝ)] with X hX
      exact mul_nonneg hX (sub_nonneg.mpr (hp.le_level hA hX))
    · filter_upwards [eventually_ge_atTop (0:ℝ)] with X hX
      have h2 : (0:ℝ) ≤ X / 2 := by linarith
      have hle : X / 2 ≤ X := by linarith
      have h3 : G p X = G p (X/2) + ∫ y in (X/2)..X, p y :=
        (integral_add_adjacent_intervals (hp.int le_rfl h2) (hp.int h2 hX)).symm
      have h4 : ∫ y in (X/2)..X, p y ≤ (X - X/2) * p X := by
        have := integral_mono_on hle (hp.int h2 hX) (intervalIntegrable_const (c := p X))
          (fun y hy => hp (h2.trans hy.1) hX hy.2)
        simpa using this
      rw [h3]; nlinarith
  have := h0.sub (hsq.const_mul 2)
  rw [mul_zero, sub_zero] at this
  refine this.congr fun X => ?_
  unfold W; ring

-- TWIN positive_needs_falling_pull
theorem positive_needs_falling_pull_MUT {p : ℝ → ℝ} {A V : ℝ} (hA : Tendsto p atTop (𝓝 A))
    (hi : ∀ X, 0 ≤ X → IntervalIntegrable p volume 0 X)
    (h0 : Tendsto (fun X => V - 2 * G p X + 2 * A * X) atTop (𝓝 0)) (hV : 0 < V) :
    (∃ x, 0 ≤ x ∧ A < p x) ∧ Healthy p := by
  have h1 : ∃ x, 0 ≤ x ∧ A < p x := by
    by_contra hc
    push Not at hc
    have : V ≤ 0 := by
      refine ge_of_tendsto h0 ?_
      filter_upwards [eventually_ge_atTop (0:ℝ)] with X hX
      have := G_le hX (hi X hX) (fun x hx => hc x hx.1)
      linarith
    linarith
  refine ⟨h1, fun hp => ?_⟩
  obtain ⟨x, hx, hlt⟩ := h1
  linarith [hp.le_level hA hx]

-- TWIN trace_zero_wrong_sign
theorem trace_zero_wrong_sign_MUT {p : ℝ → ℝ} (hp : Healthy p) {A V : ℝ} (hA : Tendsto p atTop (𝓝 A))
    (h0 : Tendsto (fun X => V - (G p X - W p X) + A * X) atTop (𝓝 0)) :
    0 ≤ V ∧ ¬ ∃ kappa, IsKappa V kappa := by
  have hV : V ≤ 0 := by
    refine ge_of_tendsto h0 ?_
    filter_upwards [eventually_ge_atTop (0:ℝ)] with X hX
    have h1 := W_nonneg hp hX
    have h2 := mul_nonneg hX (sub_nonneg.mpr (hp.le_level hA hX))
    unfold W at *; nlinarith
  exact ⟨hV, no_kappa hV⟩

-- TWIN flat_state_only_without_field
theorem flat_state_only_without_field_MUT {p : ℝ → ℝ} {V X : ℝ}
    (h1 : V = 2 * G p X) (h2 : V + 2 * W p X = 0) : X = 0 ∧ p X = 0 := by
  have : X * p X = 0 := by unfold W at h2; linarith
  exact mul_eq_zero.mp this

-- TWIN missing_area
lemma missing_area_MUT {p : ℝ → ℝ} (hp : Healthy p) {A X : ℝ} (hA : Tendsto p atTop (𝓝 A))
    (hmu : ∀ x, 0 ≤ x → p x ≤ x) (hA0 : 0 ≤ A) (hX : A ≤ X) : G p X ≤ A * X - A ^ 2 := by
  have h1 : G p A ≤ A ^ 2 / 2 := by
    have := integral_mono_on hA0 (hp.int le_rfl hA0) (intervalIntegrable_id) (fun x hx => hmu x hx.1)
    simpa [G] using this
  have h2 : ∫ y in A..X, p y ≤ (X - A) * A := by
    have := integral_mono_on hX (hp.int hA0 (hA0.trans hX)) (intervalIntegrable_const (c := A))
      (fun y hy => hp.le_level hA (hA0.trans hy.1))
    simpa using this
  have h3 : G p X = G p A + ∫ y in A..X, p y :=
    (integral_add_adjacent_intervals (hp.int le_rfl hA0) (hp.int hA0 (hA0.trans hX))).symm
  rw [h3]; nlinarith

-- TWIN newtonian_variable_bound
theorem newtonian_variable_bound_MUT {p : ℝ → ℝ} (hp : Healthy p) {A V : ℝ} (hA : Tendsto p atTop (𝓝 A))
    (hmu : ∀ x, 0 ≤ x → p x ≤ x) (hA0 : 0 ≤ A)
    (h0 : Tendsto (fun X => V - 2 * G p X + 2 * A * (X - p X)) atTop (𝓝 0)) :
    V ≤ 0 ∧ ∀ kappa, IsKappa V kappa → 8 * Real.pi ≤ kappa ^ 2 * A ^ 2 := by
  have h1 := h0.add (hA.const_mul (2 * A))
  have hV : V ≤ A ^ 2 := by
    have : V + A ^ 2 ≤ 0 + 2 * A * A := by
      refine ge_of_tendsto h1 ?_
      filter_upwards [eventually_ge_atTop A] with X hX
      have := missing_area hp hA hmu hA0 hX
      nlinarith
    nlinarith
  refine ⟨hV, fun k hk => ?_⟩
  rw [← hk.2]; exact mul_le_mul_of_nonneg_left hV (by positivity)

-- TWIN newtonian_variable_level
theorem newtonian_variable_level_MUT {p : ℝ → ℝ} (hp : Healthy p) {A V kappa : ℝ}
    (hA : Tendsto p atTop (𝓝 A)) (hmu : ∀ x, 0 ≤ x → p x ≤ x) (hA0 : 0 ≤ A)
    (h0 : Tendsto (fun X => V - 2 * G p X + 2 * A * (X - p X)) atTop (𝓝 0))
    (hk : IsKappa V kappa) (hw : kappa ≤ 0.71) : 8 < A := by
  have h := (newtonian_variable_bound hp hA hmu hA0 h0).2 kappa hk
  have hk2 : kappa ^ 2 ≤ 0.71 ^ 2 := pow_le_pow_left₀ hk.1.le hw 2
  by_contra hc; push Not at hc
  have hA2 : A ^ 2 ≤ 7 ^ 2 := pow_le_pow_left₀ hA0 hc 2
  have : kappa ^ 2 * A ^ 2 ≤ 0.71 ^ 2 * 7 ^ 2 := mul_le_mul hk2 hA2 (by positivity) (by positivity)
  nlinarith [Real.pi_gt_d2]

-- TWIN equal_source_wrong_sign
theorem equal_source_wrong_sign_MUT {p : ℝ → ℝ} (hp : Healthy p) {A V : ℝ} (hA : Tendsto p atTop (𝓝 A))
    (hmu : ∀ x, 0 ≤ x → p x ≤ x) (hA0 : 0 ≤ A)
    (h0 : Tendsto (fun X => V - (2 * G p X - p X ^ 2) + 2 * A * (X - p X)) atTop (𝓝 0)) :
    0 ≤ V ∧ ¬ ∃ kappa, IsKappa V kappa := by
  have h1 := (h0.sub (hA.pow 2)).add (hA.const_mul (2 * A))
  have hV : V ≤ 0 := by
    have : V + A ^ 2 ≤ 0 - A ^ 2 + 2 * A * A := by
      refine ge_of_tendsto h1 ?_
      filter_upwards [eventually_ge_atTop A] with X hX
      have := missing_area hp hA hmu hA0 hX
      nlinarith
    nlinarith
  exact ⟨hV, no_kappa hV⟩

-- TWIN adopted_log_scale
theorem adopted_log_scale_MUT {V s : ℝ} (hs : 0 < s) :
    Tendsto (fun X => V - 2 * G (fun x => x / (1 + x)) X + 2 * X - 2 * Real.log (X / s)) atTop (𝓝 0)
      ↔ V = 2 * Real.log s := by
  have hlim : Tendsto (fun X => V - 2 * G (fun x => x / (1 + x)) X + 2 * X - 2 * Real.log (X / s))
      atTop (𝓝 (V + 2 * Real.log s)) := by
    have h1 : Tendsto (fun X : ℝ => Real.log (1 + X⁻¹)) atTop (𝓝 0) := by
      have : Tendsto (fun X : ℝ => 1 + X⁻¹) atTop (𝓝 1) := by
        simpa using (tendsto_inv_atTop_zero (𝕜 := ℝ)).const_add 1
      simpa using this.log one_ne_zero
    have h2 := (h1.const_mul 2).add_const (V + 2 * Real.log s)
    simp only [mul_zero, zero_add] at h2
    refine h2.congr' ?_
    filter_upwards [eventually_gt_atTop (0:ℝ)] with X hX
    have e : 1 + X⁻¹ = (1 + X) / X := by field_simp; ring
    rw [adopted_G hX.le, e, Real.log_div (by positivity) hX.ne', Real.log_div hX.ne' hs.ne']
    ring
  constructor
  · intro h; linarith [tendsto_nhds_unique h hlim]
  · intro h; rw [h] at hlim ⊢; simpa using hlim

-- TWIN log_scale_no_selection
theorem log_scale_no_selection_MUT {kappa : ℝ} (hk : 0 < kappa) :
    ∃! s : ℝ, 0 < s ∧ IsKappa (2 * Real.log s) kappa := by
  refine ⟨Real.exp (-(4 * Real.pi / kappa ^ 2)), ⟨Real.exp_pos _, hk, ?_⟩, ?_⟩
  · rw [Real.log_exp]; field_simp; ring
  · rintro s ⟨hs, _, e⟩
    rw [← Real.exp_log hs]; congr 1
    field_simp; linarith

-- TWIN log_scale_above_a0
theorem log_scale_above_a0_MUT {s : ℝ} (hs : s ≤ 1) : ¬ ∃ kappa, IsKappa (-2 * Real.log s) kappa :=
  no_kappa (by linarith [Real.log_nonneg hs])

-- TWIN log_scale_at_half
theorem log_scale_at_half_MUT {s : ℝ} (hs : 0 < s) :
    IsKappa (-2 * Real.log s) (1/2) ↔ s = Real.exp (-(8 * Real.pi)) := by
  constructor
  · rintro ⟨_, e⟩
    rw [← Real.exp_log hs]; congr 1; linarith
  · intro h
    refine ⟨by norm_num, ?_⟩
    rw [h, Real.log_exp]; ring

-- TWIN example_law
theorem example_law_MUT {V : ℝ} : Healthy (fun x => (1 - Real.exp (-2 * x)) / 2) ∧
    Tendsto (fun x : ℝ => (1 - Real.exp (-2 * x)) / 2) atTop (𝓝 (1 / 2)) ∧
    (Tendsto (fun X => V - 2 * G (fun x => (1 - Real.exp (-2 * x)) / 2) X + 2 * (1/2) * X) atTop (𝓝 0)
      ↔ V = 1 / 2) := by
  have he : Tendsto (fun x : ℝ => Real.exp (-2 * x)) atTop (𝓝 0) :=
    Real.tendsto_exp_atBot.comp (tendsto_id.const_mul_atTop_of_neg (by norm_num))
  refine ⟨?_, by simpa using (he.const_sub 1).div_const 2, ?_⟩
  · intro a _ b _ hab
    have : Real.exp (-2 * b) ≤ Real.exp (-2 * a) := Real.exp_le_exp.mpr (by linarith)
    show (1 - Real.exp (-2 * a)) / 2 ≤ (1 - Real.exp (-2 * b)) / 2
    linarith
  · have hG : ∀ X, G (fun x => (1 - Real.exp (-2 * x)) / 2) X = X / 2 + (Real.exp (-2 * X) - 1) / 4 := by
      intro X
      have hd : ∀ x ∈ uIcc 0 X, HasDerivAt (fun x : ℝ => x / 2 + (Real.exp (-2 * x) - 1) / 4)
          ((1 - Real.exp (-2 * x)) / 2) x := by
        intro x _
        have h1 := (((hasDerivAt_id x).const_mul (-2)).exp.sub_const 1).div_const 4
        refine (((hasDerivAt_id x).div_const 2).add h1).congr_deriv ?_
        simp only [id]; ring
      unfold G
      rw [integral_eq_sub_of_hasDerivAt hd (Continuous.intervalIntegrable (by fun_prop) _ _)]
      simp
    have hlim : Tendsto (fun X => V - 2 * G (fun x => (1 - Real.exp (-2 * x)) / 2) X + 2 * (1/2) * X)
        atTop (𝓝 (V + 1 / 2)) := by
      have := (he.const_mul (-1/2)).add_const (V + 1/2)
      rw [mul_zero, zero_add] at this
      refine this.congr fun X => ?_
      rw [hG]; ring
    constructor
    · intro h; linarith [tendsto_nhds_unique h hlim]
    · intro h; rw [h] at hlim ⊢
      have e : (-1:ℝ) / 2 + 1 / 2 = 0 := by norm_num
      rwa [e] at hlim

end SHO13
