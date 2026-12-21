import Mathlib

/-!
# SHO35: media that lose pull

x = total pull, y = Newtonian pull, p = extra pull.  Physical premises are hypotheses or definitions, named PREMISE.
They are NOT proved here.  `ThinLayer`, `layer_step`, `layers_bound`, `thin_layers_unit` are copied from SHO22.lean.
-/

open Filter Topology

noncomputable section

namespace SHO35

/-- The adopted law, extra pull in units of a0. -/
def simple (x : ℝ) : ℝ := x / (1 + x)

/-! ## A. Many thin layers (SHO22) -/

/-- PREMISE B: one thin layer.  For a weak pull it takes away x^2 at leading order; nothing else about it is fixed. -/
def ThinLayer (q : ℝ → ℝ) : Prop := ∃ K δ : ℝ, 0 ≤ K ∧ 0 < δ ∧ ∀ x, 0 < x → x < δ → |q x - x + x ^ 2| ≤ K * x ^ 3

lemma layer_step {q : ℝ → ℝ} (hq : ThinLayer q) : ∃ C δ : ℝ, 0 ≤ C ∧ 0 < δ ∧
    ∀ x, 0 < x → x < δ → 0 < q x ∧ q x ≤ x ∧ |1 / q x - 1 / x - 1| ≤ C * x := by
  obtain ⟨K, δ, hK, hδ, h⟩ := hq
  refine ⟨2 * (1 + 2 * K), min δ (1 / (2 * (1 + K))), by positivity, by positivity, ?_⟩
  intro x hx hxd
  have hx1 := h x hx (lt_of_lt_of_le hxd (min_le_left _ _))
  have hx2 : x * (2 * (1 + K)) < 1 := (lt_div_iff₀ (by positivity)).mp (lt_of_lt_of_le hxd (min_le_right _ _))
  obtain ⟨l, u⟩ := abs_le.mp hx1
  have hKx : 0 ≤ K * x := by positivity
  have hxle : x ≤ 1 := by nlinarith
  have hx3 : K * x ^ 3 ≤ K * x * x := by
    have : K * x ^ 3 = K * x * x * x := by ring
    rw [this]; exact mul_le_of_le_one_right (by positivity) hxle
  have hlow : x / 2 ≤ q x := by nlinarith
  have hqpos : 0 < q x := by linarith
  have hup : q x ≤ x := by
    have : K * x ^ 3 ≤ x ^ 2 := by
      have : K * x ^ 3 = K * x * x ^ 2 := by ring
      rw [this]; exact mul_le_of_le_one_left (by positivity) (by nlinarith)
    linarith
  refine ⟨hqpos, hup, ?_⟩
  have e : 1 / q x - 1 / x - 1 = (x ^ 3 - (q x - x + x ^ 2) * (1 + x)) / (x * q x) := by
    field_simp; ring
  rw [e, abs_div, abs_of_pos (mul_pos hx hqpos), div_le_iff₀ (mul_pos hx hqpos)]
  have h3 : 0 < x ^ 3 := by positivity
  have b1 : |x ^ 3 - (q x - x + x ^ 2) * (1 + x)| ≤ x ^ 3 * (1 + 2 * K) := by
    calc |x ^ 3 - (q x - x + x ^ 2) * (1 + x)| ≤ |x ^ 3| + |(q x - x + x ^ 2) * (1 + x)| := abs_sub _ _
      _ = x ^ 3 + |q x - x + x ^ 2| * (1 + x) := by
          rw [abs_mul, abs_of_pos h3, abs_of_pos (by linarith : (0:ℝ) < 1 + x)]
      _ ≤ x ^ 3 + (K * x ^ 3) * 2 := by
          have := mul_le_mul hx1 (by linarith : 1 + x ≤ 2) (by linarith) (by positivity : 0 ≤ K * x ^ 3)
          linarith
      _ = x ^ 3 * (1 + 2 * K) := by ring
  have b2 : x ^ 3 * (1 + 2 * K) ≤ 2 * (1 + 2 * K) * x * (x * q x) := by
    have : 0 ≤ (1 + 2 * K) * x ^ 2 * (2 * q x - x) := by
      apply mul_nonneg (by positivity); linarith
    nlinarith
  exact b1.trans b2

lemma layers_bound {q : ℝ → ℝ} {C δ : ℝ} (hC : 0 ≤ C)
    (h : ∀ x, 0 < x → x < δ → 0 < q x ∧ q x ≤ x ∧ |1 / q x - 1 / x - 1| ≤ C * x)
    {z : ℝ} (hz : 0 < z) (hzd : z < δ) (k : ℕ) :
    0 < q^[k] z ∧ q^[k] z ≤ z ∧ |1 / q^[k] z - 1 / z - k| ≤ k * (C * z) := by
  induction k with
  | zero => simp [hz]
  | succ k ih =>
    obtain ⟨i1, i2, i3⟩ := ih
    obtain ⟨s1, s2, s3⟩ := h _ i1 (lt_of_le_of_lt i2 hzd)
    rw [Function.iterate_succ_apply']
    refine ⟨s1, s2.trans i2, ?_⟩
    have m : C * q^[k] z ≤ C * z := mul_le_mul_of_nonneg_left i2 hC
    push_cast
    rw [abs_le] at i3 s3 ⊢
    constructor <;> linarith [i3.1, i3.2, s3.1, s3.2]

/-- Copied from SHO22.lean.  Many thin layers, whatever the law of one layer, give the adopted law. -/
theorem thin_layers_unit {q : ℝ → ℝ} (hq : ThinLayer q) {x : ℝ} (hx : 0 < x) :
    Tendsto (fun n : ℕ => (n : ℝ) * q^[n] (x / n)) atTop (𝓝 (simple x)) := by
  obtain ⟨C, δ, hC, hδ, h⟩ := layer_step hq
  have hz : Tendsto (fun n : ℕ => x / (n : ℝ)) atTop (𝓝 0) := tendsto_const_div_atTop_nhds_zero_nat x
  have hinv : Tendsto (fun n : ℕ => 1 / ((n : ℝ) * q^[n] (x / n))) atTop (𝓝 (1 / x + 1)) := by
    rw [tendsto_iff_dist_tendsto_zero]
    have hb : Tendsto (fun n : ℕ => C * (x / (n : ℝ))) atTop (𝓝 0) := by simpa using hz.const_mul C
    refine squeeze_zero' (Eventually.of_forall fun n => dist_nonneg) ?_ hb
    filter_upwards [hz.eventually (gt_mem_nhds hδ), eventually_gt_atTop 0] with n hn hn0
    have hn' : (0:ℝ) < n := by exact_mod_cast hn0
    obtain ⟨b1, _, b3⟩ := layers_bound hC h (div_pos hx hn') hn n
    rw [Real.dist_eq]
    have e : 1 / ((n : ℝ) * q^[n] (x / n)) - (1 / x + 1) = (1 / q^[n] (x / n) - 1 / (x / n) - n) / n := by
      field_simp; ring
    rw [e, abs_div, abs_of_pos hn', div_le_iff₀ hn']
    linarith
  have hne : 1 / x + 1 ≠ 0 := by positivity
  have := hinv.inv₀ hne
  have e2 : (1 / x + 1)⁻¹ = simple x := by unfold simple; field_simp
  rw [e2] at this
  simpa using this

/-! ## Media -/

/-- M2.  PREMISE: opposite flux lines vanish only in pairs, at any common rate f.  The net flux does not change. -/
theorem net_flux_conserved {a b f : ℝ → ℝ} (ha : ∀ t, HasDerivAt a (-f t) t) (hb : ∀ t, HasDerivAt b (-f t) t)
    (t : ℝ) : a t - b t = a 0 - b 0 := by
  have h : ∀ s, HasDerivAt (fun s => a s - b s) 0 s := fun s =>
    HasDerivAt.congr_deriv (f := fun s => a s - b s) ((ha s).sub (hb s)) (by ring)
  exact is_const_of_deriv_eq_zero (fun s => (h s).differentiableAt) (fun s => (h s).deriv) t 0

/-- WRONG COPY, must fail. -/
theorem net_flux_conserved_MUT {a b f : ℝ → ℝ} (ha : ∀ t, HasDerivAt a (-f t) t) (hb : ∀ t, HasDerivAt b (-f t) t)
    (t : ℝ) : a t - b t = a 0 + b 0 := by
  have h : ∀ s, HasDerivAt (fun s => a s - b s) 0 s := fun s =>
    HasDerivAt.congr_deriv (f := fun s => a s - b s) ((ha s).sub (hb s)) (by ring)
  exact is_const_of_deriv_eq_zero (fun s => (h s).differentiableAt) (fun s => (h s).deriv) t 0

/-- M7.  PREMISES: carriers are made at rate r y and destroyed at rate d p x, x = y + p, steady state.
The law follows, with the single scale r/d. -/
theorem balance_forces_law {r d x y p : ℝ} (hr : 0 < r) (hd : 0 < d) (hx : 0 < x)
    (htot : x = y + p) (hsteady : r * y = d * p * x) : p = (r / d) * x / (r / d + x) := by
  have hy : y = x - p := by linarith
  rw [hy] at hsteady
  have h1 : r / d + x ≠ 0 := by positivity
  rw [eq_div_iff h1]
  field_simp
  linarith

/-- WRONG COPY, must fail. -/
theorem balance_forces_law_MUT {r d x y p : ℝ} (hr : 0 < r) (hd : 0 < d) (hx : 0 < x)
    (htot : x = y + p) (hsteady : r * y = d * p * x) : p = (r / d) * x / (r / d + 2 * x) := by
  have hy : y = x - p := by linarith
  rw [hy] at hsteady
  have h1 : r / d + x ≠ 0 := by positivity
  rw [eq_div_iff h1]
  field_simp
  linarith

/-- M3.  PREMISE: the loss energy F is unchanged when lengths in D dimensions are stretched, F (s x) = s^D F x.
Then the loss F' is quadratic exactly in three dimensions. -/
theorem scale_free_loss_quadratic_iff {F : ℝ → ℝ} {D : ℕ} (hD : 1 ≤ D) (hF1 : F 1 ≠ 0)
    (hF : ∀ s x, 0 < s → 0 < x → F (s * x) = s ^ D * F x) :
    (∃ c, c ≠ 0 ∧ ∀ x, 0 < x → HasDerivAt F (c * x ^ 2) x) ↔ D = 3 := by
  have hpow : ∀ x, 0 < x → F x = F 1 * x ^ D := fun x hx => by
    have := hF x 1 hx one_pos; rw [mul_one] at this; rw [this]; ring
  have hder : ∀ x, 0 < x → HasDerivAt F (F 1 * (D * x ^ (D - 1))) x := fun x hx =>
    ((hasDerivAt_pow D x).const_mul (F 1)).congr_of_eventuallyEq
      (by filter_upwards [lt_mem_nhds hx] with z hz using hpow z hz)
  constructor
  · rintro ⟨c, _, h⟩
    have e1 := (h 1 one_pos).unique (hder 1 one_pos)
    have e2 := (h 2 two_pos).unique (hder 2 two_pos)
    have hDr : (D : ℝ) ≠ 0 := by positivity
    simp only [one_pow, mul_one] at e1
    rw [e1] at e2
    have e3 : (2 : ℝ) ^ 2 = 2 ^ (D - 1) := by
      have h0 : F 1 * (D : ℝ) ≠ 0 := mul_ne_zero hF1 hDr
      apply mul_left_cancel₀ h0; linarith
    have e4 : 2 = D - 1 := by
      have : (2 : ℕ) ^ 2 = 2 ^ (D - 1) := by exact_mod_cast e3
      exact Nat.pow_right_injective le_rfl this
    omega
  · rintro rfl
    refine ⟨F 1 * 3, by positivity, fun x hx => ?_⟩
    have := hder x hx
    norm_num at this
    convert this using 1; ring

/-- WRONG COPY, must fail. -/
theorem scale_free_loss_quadratic_iff_MUT {F : ℝ → ℝ} {D : ℕ} (hD : 1 ≤ D) (hF1 : F 1 ≠ 0)
    (hF : ∀ s x, 0 < s → 0 < x → F (s * x) = s ^ D * F x) :
    (∃ c, c ≠ 0 ∧ ∀ x, 0 < x → HasDerivAt F (c * x ^ 2) x) ↔ D = 4 := by
  have hpow : ∀ x, 0 < x → F x = F 1 * x ^ D := fun x hx => by
    have := hF x 1 hx one_pos; rw [mul_one] at this; rw [this]; ring
  have hder : ∀ x, 0 < x → HasDerivAt F (F 1 * (D * x ^ (D - 1))) x := fun x hx =>
    ((hasDerivAt_pow D x).const_mul (F 1)).congr_of_eventuallyEq
      (by filter_upwards [lt_mem_nhds hx] with z hz using hpow z hz)
  constructor
  · rintro ⟨c, _, h⟩
    have e1 := (h 1 one_pos).unique (hder 1 one_pos)
    have e2 := (h 2 two_pos).unique (hder 2 two_pos)
    have hDr : (D : ℝ) ≠ 0 := by positivity
    simp only [one_pow, mul_one] at e1
    rw [e1] at e2
    have e3 : (2 : ℝ) ^ 2 = 2 ^ (D - 1) := by
      have h0 : F 1 * (D : ℝ) ≠ 0 := mul_ne_zero hF1 hDr
      apply mul_left_cancel₀ h0; linarith
    have e4 : 2 = D - 1 := by
      have : (2 : ℕ) ^ 2 = 2 ^ (D - 1) := by exact_mod_cast e3
      exact Nat.pow_right_injective le_rfl this
    omega
  · rintro rfl
    refine ⟨F 1 * 3, by positivity, fun x hx => ?_⟩
    have := hder x hx
    norm_num at this
    convert this using 1; ring

/-- M3b, MAIN THEOREM.  PREMISES: (1) the pull passes through n equal layers and what comes out is the extra pull;
(2) one layer takes away F' (x), up to a rest of third order; (3) F is scale-free in three dimensions; many layers.
No square, no level and no a0 is put in.  The law follows, with the one scale A = 1 / (3 F 1). -/
theorem symmetric_layers_force_law {F F' q : ℝ → ℝ} (hF1 : 0 < F 1)
    (hF : ∀ s x, 0 < s → 0 < x → F (s * x) = s ^ 3 * F x) (hF' : ∀ x, 0 < x → HasDerivAt F (F' x) x)
    {K δ : ℝ} (hK : 0 ≤ K) (hδ : 0 < δ) (hq : ∀ x, 0 < x → x < δ → |q x - (x - F' x)| ≤ K * x ^ 3)
    {A : ℝ} (hA : A = 1 / (3 * F 1)) {x : ℝ} (hx : 0 < x) :
    Tendsto (fun n : ℕ => (n : ℝ) * q^[n] (x / n)) atTop (𝓝 (A * x / (A + x))) := by
  have hAp : 0 < A := by rw [hA]; positivity
  have hloss : ∀ z, 0 < z → F' z = z ^ 2 / A := fun z hz => by
    have h1 : HasDerivAt F (F 1 * (3 * z ^ 2)) z := by
      have := ((hasDerivAt_pow 3 z).const_mul (F 1)).congr_of_eventuallyEq (f₁ := F)
        (by filter_upwards [lt_mem_nhds hz] with w hw
            have := hF w 1 hw one_pos; rw [mul_one] at this; rw [this]; ring)
      simpa using this
    rw [(hF' z hz).unique h1, hA]; field_simp
  set Q : ℝ → ℝ := fun z => q (A * z) / A with hQ
  have hthin : ThinLayer Q := by
    refine ⟨K * A ^ 2, δ / A, by positivity, by positivity, fun z hz hzd => ?_⟩
    have hz' : A * z < δ := by rw [lt_div_iff₀ hAp] at hzd; linarith
    have h := hq (A * z) (by positivity) hz'
    rw [hloss _ (by positivity)] at h
    have e : Q z - z + z ^ 2 = (q (A * z) - (A * z - (A * z) ^ 2 / A)) / A := by
      simp only [hQ]; field_simp; ring
    rw [e, abs_div, abs_of_pos hAp, div_le_iff₀ hAp]
    calc _ ≤ K * (A * z) ^ 3 := h
      _ = K * A ^ 2 * z ^ 3 * A := by ring
  have hiter : ∀ (n : ℕ) (z : ℝ), A * Q^[n] z = q^[n] (A * z) := by
    intro n
    induction n with
    | zero => intro z; rfl
    | succ n ih =>
      intro z
      rw [Function.iterate_succ_apply, Function.iterate_succ_apply, ih]
      congr 1; simp only [hQ]; field_simp
  have key := (thin_layers_unit hthin (div_pos hx hAp)).const_mul A
  have e1 : A * simple (x / A) = A * x / (A + x) := by unfold simple; field_simp
  rw [e1] at key
  refine key.congr fun n => ?_
  have e2 : A * (x / A / n) = x / n := by field_simp
  calc A * ((n : ℝ) * Q^[n] (x / A / n)) = n * (A * Q^[n] (x / A / n)) := by ring
    _ = _ := by rw [hiter, e2]

/-- WRONG COPY, must fail. -/
theorem symmetric_layers_force_law_MUT {F F' q : ℝ → ℝ} (hF1 : 0 < F 1)
    (hF : ∀ s x, 0 < s → 0 < x → F (s * x) = s ^ 3 * F x) (hF' : ∀ x, 0 < x → HasDerivAt F (F' x) x)
    {K δ : ℝ} (hK : 0 ≤ K) (hδ : 0 < δ) (hq : ∀ x, 0 < x → x < δ → |q x - (x - F' x)| ≤ K * x ^ 3)
    {A : ℝ} (hA : A = 1 / (3 * F 1)) {x : ℝ} (hx : 0 < x) :
    Tendsto (fun n : ℕ => (n : ℝ) * q^[n] (x / n)) atTop (𝓝 (2 * A * x / (A + x))) := by
  have hAp : 0 < A := by rw [hA]; positivity
  have hloss : ∀ z, 0 < z → F' z = z ^ 2 / A := fun z hz => by
    have h1 : HasDerivAt F (F 1 * (3 * z ^ 2)) z := by
      have := ((hasDerivAt_pow 3 z).const_mul (F 1)).congr_of_eventuallyEq (f₁ := F)
        (by filter_upwards [lt_mem_nhds hz] with w hw
            have := hF w 1 hw one_pos; rw [mul_one] at this; rw [this]; ring)
      simpa using this
    rw [(hF' z hz).unique h1, hA]; field_simp
  set Q : ℝ → ℝ := fun z => q (A * z) / A with hQ
  have hthin : ThinLayer Q := by
    refine ⟨K * A ^ 2, δ / A, by positivity, by positivity, fun z hz hzd => ?_⟩
    have hz' : A * z < δ := by rw [lt_div_iff₀ hAp] at hzd; linarith
    have h := hq (A * z) (by positivity) hz'
    rw [hloss _ (by positivity)] at h
    have e : Q z - z + z ^ 2 = (q (A * z) - (A * z - (A * z) ^ 2 / A)) / A := by
      simp only [hQ]; field_simp; ring
    rw [e, abs_div, abs_of_pos hAp, div_le_iff₀ hAp]
    calc _ ≤ K * (A * z) ^ 3 := h
      _ = K * A ^ 2 * z ^ 3 * A := by ring
  have hiter : ∀ (n : ℕ) (z : ℝ), A * Q^[n] z = q^[n] (A * z) := by
    intro n
    induction n with
    | zero => intro z; rfl
    | succ n ih =>
      intro z
      rw [Function.iterate_succ_apply, Function.iterate_succ_apply, ih]
      congr 1; simp only [hQ]; field_simp
  have key := (thin_layers_unit hthin (div_pos hx hAp)).const_mul A
  have e1 : A * simple (x / A) = A * x / (A + x) := by unfold simple; field_simp
  rw [e1] at key
  refine key.congr fun n => ?_
  have e2 : A * (x / A / n) = x / n := by field_simp
  calc A * ((n : ℝ) * Q^[n] (x / A / n)) = n * (A * Q^[n] (x / A / n)) := by ring
    _ = _ := by rw [hiter, e2]

/-! ## B. A stack of layers with one joint energy -/

/-- PREMISES of M9.  n equal layers, joint energy E = Sum e (p (k-1)) (p k) + t (p n), p 0 = g, and the chain
p k = q^[k] g is a stationary point for every g > 0:
`inner`: stationary in p k for 1 <= k < n;  `last`: stationary in p n;
`field`: the extra pull -dE/dg, which only the first layer touches, is the output p n. -/
structure Stack (e : ℝ → ℝ → ℝ) (t q : ℝ → ℝ) (n : ℕ) : Prop where
  pos : ∀ z, 0 < z → 0 < q z
  inner : ∀ g, 0 < g → ∀ k, 1 ≤ k → k < n →
    HasDerivAt (fun z => e (q^[k - 1] g) z + e z (q^[k + 1] g)) 0 (q^[k] g)
  last : ∀ g, 0 < g → HasDerivAt (fun z => e (q^[n - 1] g) z + t z) 0 (q^[n] g)
  field : ∀ g, 0 < g → HasDerivAt (fun z => e z (q g)) (-(q^[n] g)) g

lemma iter_pos {q : ℝ → ℝ} (h : ∀ z, 0 < z → 0 < q z) (n : ℕ) {g : ℝ} (hg : 0 < g) : 0 < q^[n] g := by
  induction n with
  | zero => exact hg
  | succ n ih => rw [Function.iterate_succ_apply']; exact h _ ih

/-- The slope of a layer's energy in its output. -/
lemma output_slope {e : ℝ → ℝ → ℝ} {t q : ℝ → ℝ} {n : ℕ} (S : Stack e t q n) (hn : 2 ≤ n) {a : ℝ} (ha : 0 < a) :
    HasDerivAt (fun z => e a z) (q^[n] (q a)) (q a) := by
  have h1 := S.inner a ha 1 le_rfl (by omega)
  have h2 := S.field (q a) (S.pos a ha)
  simp only [Nat.sub_self, Function.iterate_zero, id, Function.iterate_one, Nat.reduceAdd] at h1
  have e2 : q^[2] a = q (q a) := rfl
  rw [e2] at h1
  have h3 : HasDerivAt (fun z => (e a z + e z (q (q a))) - e z (q (q a))) (0 - -(q^[n] (q a))) (q a) := h1.sub h2
  simpa only [add_sub_cancel_right, zero_sub, neg_neg] using h3

/-- M9a, NO-GO.  Without an end term no stack of two or more equal layers returns its output as the extra pull. -/
theorem no_stack_without_end_term {e : ℝ → ℝ → ℝ} {q : ℝ → ℝ} {n : ℕ} (hn : 2 ≤ n) :
    ¬ Stack e (fun _ => 0) q n := by
  intro S
  have hg := iter_pos S.pos (n - 1) one_pos
  have h1 := output_slope S hn hg
  have h2 := S.last 1 one_pos
  have e1 : q (q^[n - 1] 1) = q^[n] 1 := by
    rw [← Function.iterate_succ_apply' q (n - 1) 1]; congr 1; omega
  rw [e1] at h1
  simp only [add_zero] at h2
  have := h1.unique h2
  exact (iter_pos S.pos n (iter_pos S.pos n one_pos)).ne' this

/-- WRONG COPY, must fail. -/
theorem no_stack_without_end_term_MUT {e : ℝ → ℝ → ℝ} {q : ℝ → ℝ} {n : ℕ} (hn : 1 ≤ n) :
    ¬ Stack e (fun _ => 0) q n := by
  intro S
  have hg := iter_pos S.pos (n - 1) one_pos
  have h1 := output_slope S hn hg
  have h2 := S.last 1 one_pos
  have e1 : q (q^[n - 1] 1) = q^[n] 1 := by
    rw [← Function.iterate_succ_apply' q (n - 1) 1]; congr 1; omega
  rw [e1] at h1
  simp only [add_zero] at h2
  have := h1.unique h2
  exact (iter_pos S.pos n (iter_pos S.pos n one_pos)).ne' this

/-- M9b.  With an end term, the energy of every single layer is U (out) - U (in) up to a constant, where U' = q^[n]
is the law of the WHOLE stack: each layer must already contain the answer. -/
theorem layer_energy_is_the_answer {e : ℝ → ℝ → ℝ} {t q U : ℝ → ℝ} {n : ℕ} (hn : 2 ≤ n) (S : Stack e t q n)
    (hjoint : ∀ a, 0 < a → DifferentiableAt ℝ (fun z : ℝ × ℝ => e z.1 z.2) (a, q a))
    (hqd : ∀ a, 0 < a → DifferentiableAt ℝ q a) (hU : ∀ a, 0 < a → HasDerivAt U (q^[n] a) a) :
    ∃ c, ∀ a, 0 < a → e a (q a) = (U (q a) - U a) + c := by
  have hd : ∀ a, 0 < a → HasDerivAt (fun a => e a (q a) - (U (q a) - U a)) 0 a := by
    intro a ha
    obtain ⟨L, hL⟩ := hjoint a ha
    have hq := (hqd a ha).hasDerivAt
    have l1 : L (1, 0) = -(q^[n] a) := by
      have := hL.comp_hasDerivAt a ((hasDerivAt_id a).prodMk (hasDerivAt_const a (q a)))
      exact this.unique (S.field a ha)
    have l2 : L (0, 1) = q^[n] (q a) := by
      have := hL.comp_hasDerivAt (q a) ((hasDerivAt_const (q a) a).prodMk (hasDerivAt_id (q a)))
      exact this.unique (output_slope S hn ha)
    have h1 := hL.comp_hasDerivAt a ((hasDerivAt_id a).prodMk hq)
    have l3 : L (1, deriv q a) = -(q^[n] a) + deriv q a * q^[n] (q a) := by
      have : ((1 : ℝ), deriv q a) = (1, 0) + deriv q a • ((0 : ℝ), (1 : ℝ)) := by simp
      rw [this, map_add, map_smul, l1, l2, smul_eq_mul]
    rw [l3] at h1
    have h2 := ((hU (q a) (S.pos a ha)).comp a hq).sub (hU a ha)
    have h3 := h1.sub h2
    exact HasDerivAt.congr_deriv (f := fun a => e a (q a) - (U (q a) - U a)) h3 (by ring)
  refine ⟨e 1 (q 1) - (U (q 1) - U 1), fun a ha => ?_⟩
  have := (convex_Ioi (0:ℝ)).is_const_of_fderivWithin_eq_zero (𝕜 := ℝ) (f := fun a => e a (q a) - (U (q a) - U a))
    (fun z hz => (hd z hz).differentiableAt.differentiableWithinAt)
    (fun z hz => by
      rw [fderivWithin_of_isOpen isOpen_Ioi hz]
      ext; simpa using (hd z hz).deriv) (Set.mem_Ioi.mpr ha) (Set.mem_Ioi.mpr one_pos)
  linarith

/-- WRONG COPY, must fail. -/
theorem layer_energy_is_the_answer_MUT {e : ℝ → ℝ → ℝ} {t q U : ℝ → ℝ} {n : ℕ} (hn : 2 ≤ n) (S : Stack e t q n)
    (hjoint : ∀ a, 0 < a → DifferentiableAt ℝ (fun z : ℝ × ℝ => e z.1 z.2) (a, q a))
    (hqd : ∀ a, 0 < a → DifferentiableAt ℝ q a) (hU : ∀ a, 0 < a → HasDerivAt U (q^[n] a) a) :
    ∃ c, ∀ a, 0 < a → e a (q a) = (U a - U (q a)) + c := by
  have hd : ∀ a, 0 < a → HasDerivAt (fun a => e a (q a) - (U (q a) - U a)) 0 a := by
    intro a ha
    obtain ⟨L, hL⟩ := hjoint a ha
    have hq := (hqd a ha).hasDerivAt
    have l1 : L (1, 0) = -(q^[n] a) := by
      have := hL.comp_hasDerivAt a ((hasDerivAt_id a).prodMk (hasDerivAt_const a (q a)))
      exact this.unique (S.field a ha)
    have l2 : L (0, 1) = q^[n] (q a) := by
      have := hL.comp_hasDerivAt (q a) ((hasDerivAt_const (q a) a).prodMk (hasDerivAt_id (q a)))
      exact this.unique (output_slope S hn ha)
    have h1 := hL.comp_hasDerivAt a ((hasDerivAt_id a).prodMk hq)
    have l3 : L (1, deriv q a) = -(q^[n] a) + deriv q a * q^[n] (q a) := by
      have : ((1 : ℝ), deriv q a) = (1, 0) + deriv q a • ((0 : ℝ), (1 : ℝ)) := by simp
      rw [this, map_add, map_smul, l1, l2, smul_eq_mul]
    rw [l3] at h1
    have h2 := ((hU (q a) (S.pos a ha)).comp a hq).sub (hU a ha)
    have h3 := h1.sub h2
    exact HasDerivAt.congr_deriv (f := fun a => e a (q a) - (U (q a) - U a)) h3 (by ring)
  refine ⟨e 1 (q 1) - (U (q 1) - U 1), fun a ha => ?_⟩
  have := (convex_Ioi (0:ℝ)).is_const_of_fderivWithin_eq_zero (𝕜 := ℝ) (f := fun a => e a (q a) - (U (q a) - U a))
    (fun z hz => (hd z hz).differentiableAt.differentiableWithinAt)
    (fun z hz => by
      rw [fderivWithin_of_isOpen isOpen_Ioi hz]
      ext; simpa using (hd z hz).deriv) (Set.mem_Ioi.mpr ha) (Set.mem_Ioi.mpr one_pos)
  linarith

/-- The class of `layer_energy_is_the_answer` is not empty: put U in every layer and take it out at the end. -/
theorem stack_with_end_term_exists {q U : ℝ → ℝ} {n : ℕ} (hn : 1 ≤ n) (hq : ∀ z, 0 < z → 0 < q z)
    (hqd : ∀ a, 0 < a → DifferentiableAt ℝ q a) (hU : ∀ a, 0 < a → HasDerivAt U (q^[n] a) a) :
    Stack (fun a b => U b - U a + (b - q a) ^ 2) (fun b => -U b) q n := by
  have hout : ∀ a, 0 < a → HasDerivAt (fun z => U z - U a + (z - q a) ^ 2) (q^[n] (q a)) (q a) := fun a ha => by
    have h := ((hU _ (hq a ha)).sub_const (U a)).add (((hasDerivAt_id (q a)).sub_const (q a)).pow 2)
    exact HasDerivAt.congr_deriv (f := fun z => U z - U a + (z - q a) ^ 2) h (by simp)
  have hin : ∀ a, 0 < a → HasDerivAt (fun z => U (q a) - U z + (q a - q z) ^ 2) (-(q^[n] a)) a := fun a ha => by
    have h := ((hU a ha).const_sub (U (q a))).add (((hqd a ha).hasDerivAt.const_sub (q a)).pow 2)
    exact HasDerivAt.congr_deriv (f := fun z => U (q a) - U z + (q a - q z) ^ 2) h (by simp)
  have hs : ∀ k g, 1 ≤ k → q^[k] g = q (q^[k - 1] g) := fun k g hk => by
    rw [← Function.iterate_succ_apply' q (k - 1) g]; congr 1; omega
  refine ⟨hq, fun g hg k h1 _ => ?_, fun g hg => ?_, fun g hg => hin g hg⟩
  · have a1 := hout _ (iter_pos hq (k - 1) hg)
    have a2 := hin _ (iter_pos hq k hg)
    rw [Function.iterate_succ_apply' q k g, hs k g h1]
    rw [hs k g h1] at a2
    have h := a1.add a2
    rw [add_neg_cancel] at h
    exact h
  · have a1 := hout _ (iter_pos hq (n - 1) hg)
    have a2 := (hU _ (iter_pos hq n hg)).neg
    rw [hs n g hn] at a2 ⊢
    have h := a1.add a2
    rw [add_neg_cancel] at h
    exact h

/-- WRONG COPY, must fail. -/
theorem stack_with_end_term_exists_MUT {q U : ℝ → ℝ} {n : ℕ} (hn : 1 ≤ n) (hq : ∀ z, 0 < z → 0 < q z)
    (hqd : ∀ a, 0 < a → DifferentiableAt ℝ q a) (hU : ∀ a, 0 < a → HasDerivAt U (q^[n] a) a) :
    Stack (fun a b => U b - U a + (b - q a) ^ 2) (fun b => U b) q n := by
  have hout : ∀ a, 0 < a → HasDerivAt (fun z => U z - U a + (z - q a) ^ 2) (q^[n] (q a)) (q a) := fun a ha => by
    have h := ((hU _ (hq a ha)).sub_const (U a)).add (((hasDerivAt_id (q a)).sub_const (q a)).pow 2)
    exact HasDerivAt.congr_deriv (f := fun z => U z - U a + (z - q a) ^ 2) h (by simp)
  have hin : ∀ a, 0 < a → HasDerivAt (fun z => U (q a) - U z + (q a - q z) ^ 2) (-(q^[n] a)) a := fun a ha => by
    have h := ((hU a ha).const_sub (U (q a))).add (((hqd a ha).hasDerivAt.const_sub (q a)).pow 2)
    exact HasDerivAt.congr_deriv (f := fun z => U (q a) - U z + (q a - q z) ^ 2) h (by simp)
  have hs : ∀ k g, 1 ≤ k → q^[k] g = q (q^[k - 1] g) := fun k g hk => by
    rw [← Function.iterate_succ_apply' q (k - 1) g]; congr 1; omega
  refine ⟨hq, fun g hg k h1 _ => ?_, fun g hg => ?_, fun g hg => hin g hg⟩
  · have a1 := hout _ (iter_pos hq (k - 1) hg)
    have a2 := hin _ (iter_pos hq k hg)
    rw [Function.iterate_succ_apply' q k g, hs k g h1]
    rw [hs k g h1] at a2
    have h := a1.add a2
    rw [add_neg_cancel] at h
    exact h
  · have a1 := hout _ (iter_pos hq (n - 1) hg)
    have a2 := (hU _ (iter_pos hq n hg)).neg
    rw [hs n g hn] at a2 ⊢
    have h := a1.add a2
    rw [add_neg_cancel] at h
    exact h

/-- For one layer there is an energy, the adopted (P, W) form: so the obstruction is the layering, not the law. -/
theorem one_layer_exists : Stack (fun a b => -a * b - b - Real.log (1 - b)) (fun _ => 0) simple 1 := by
  have hpos : ∀ z : ℝ, 0 < z → 0 < simple z := fun z hz => by unfold simple; positivity
  refine ⟨hpos, fun g _ k h1 h2 => by omega, fun g hg => ?_, fun g hg => ?_⟩
  · have h1 : 1 - simple g = 1 / (1 + g) := by unfold simple; field_simp; ring
    have h0 : 1 - simple g ≠ 0 := by rw [h1]; positivity
    have hd := (((hasDerivAt_id (simple g)).const_mul (-g)).sub (hasDerivAt_id (simple g))).sub
      (((hasDerivAt_id (simple g)).const_sub 1).log h0)
    refine HasDerivAt.congr_deriv (f := fun z => (-g * z - z - Real.log (1 - z)) + 0) (hd.add_const (0:ℝ)) ?_
    simp only [id]
    rw [h1]; field_simp; ring
  · have hd := ((((hasDerivAt_id g).neg.mul_const (simple g)).sub_const (simple g)).sub_const
      (Real.log (1 - simple g)))
    exact HasDerivAt.congr_deriv (f := fun z => -z * simple g - simple g - Real.log (1 - simple g)) hd (by
      simp only [Function.iterate_one]; ring)

/-- WRONG COPY, must fail. -/
theorem one_layer_exists_MUT : Stack (fun a b => -2 * a * b - b - Real.log (1 - b)) (fun _ => 0) simple 1 := by
  have hpos : ∀ z : ℝ, 0 < z → 0 < simple z := fun z hz => by unfold simple; positivity
  refine ⟨hpos, fun g _ k h1 h2 => by omega, fun g hg => ?_, fun g hg => ?_⟩
  · have h1 : 1 - simple g = 1 / (1 + g) := by unfold simple; field_simp; ring
    have h0 : 1 - simple g ≠ 0 := by rw [h1]; positivity
    have hd := (((hasDerivAt_id (simple g)).const_mul (-g)).sub (hasDerivAt_id (simple g))).sub
      (((hasDerivAt_id (simple g)).const_sub 1).log h0)
    refine HasDerivAt.congr_deriv (f := fun z => (-g * z - z - Real.log (1 - z)) + 0) (hd.add_const (0:ℝ)) ?_
    simp only [id]
    rw [h1]; field_simp; ring
  · have hd := ((((hasDerivAt_id g).neg.mul_const (simple g)).sub_const (simple g)).sub_const
      (Real.log (1 - simple g)))
    exact HasDerivAt.congr_deriv (f := fun z => -z * simple g - simple g - Real.log (1 - simple g)) hd (by
      simp only [Function.iterate_one]; ring)

/-! ## C. A spread of depths -/

/-- M1b.  Carriers with different depths tau (weights w, mean depth 1): the pull is above the adopted law at every
field, strictly as soon as one depth differs from 1. -/
theorem spread_raises_pull {ι : Type*} {s : Finset ι} {w τ : ι → ℝ} (hw : ∀ i ∈ s, 0 ≤ w i) (hτ : ∀ i ∈ s, 0 ≤ τ i)
    (h1 : ∑ i ∈ s, w i = 1) (hm : ∑ i ∈ s, w i * τ i = 1) {j : ι} (hj : j ∈ s) (hwj : 0 < w j) (hτj : τ j ≠ 1)
    {x : ℝ} (hx : 0 < x) : simple x < ∑ i ∈ s, w i * (x / (1 + τ i * x)) := by
  have hx1 : 0 < 1 + x := by linarith
  have id1 : ∀ i ∈ s, x / (1 + τ i * x) - (x / (1 + x) - x ^ 2 * (τ i - 1) / (1 + x) ^ 2)
      = x ^ 3 * (τ i - 1) ^ 2 / ((1 + x) ^ 2 * (1 + τ i * x)) := by
    intro i hi
    have h0 : 1 + τ i * x ≠ 0 := by have := mul_nonneg (hτ i hi) hx.le; positivity
    rw [div_sub_div _ _ hx1.ne' (by positivity), div_sub_div _ _ h0 (by positivity), div_eq_div_iff (by positivity) (by positivity)]
    ring
  have hsum : ∑ i ∈ s, w i * (x / (1 + x) - x ^ 2 * (τ i - 1) / (1 + x) ^ 2) = simple x := by
    have : ∀ i ∈ s, w i * (x / (1 + x) - x ^ 2 * (τ i - 1) / (1 + x) ^ 2)
        = w i * (x / (1 + x) + x ^ 2 / (1 + x) ^ 2) - w i * τ i * (x ^ 2 / (1 + x) ^ 2) := fun i _ => by ring
    rw [Finset.sum_congr rfl this, Finset.sum_sub_distrib, ← Finset.sum_mul, ← Finset.sum_mul, h1, hm]
    unfold simple; ring
  rw [← hsum]
  apply Finset.sum_lt_sum
  · intro i hi
    apply mul_le_mul_of_nonneg_left _ (hw i hi)
    have : 0 < 1 + τ i * x := by have := mul_nonneg (hτ i hi) hx.le; linarith
    have h := id1 i hi
    have h2 : 0 ≤ x ^ 3 * (τ i - 1) ^ 2 / ((1 + x) ^ 2 * (1 + τ i * x)) := by positivity
    linarith
  · refine ⟨j, hj, mul_lt_mul_of_pos_left ?_ hwj⟩
    have : 0 < 1 + τ j * x := by have := mul_nonneg (hτ j hj) hx.le; linarith
    have h := id1 j hj
    have h3 : 0 < (τ j - 1) ^ 2 := by have := sub_ne_zero.mpr hτj; positivity
    have h2 : 0 < x ^ 3 * (τ j - 1) ^ 2 / ((1 + x) ^ 2 * (1 + τ j * x)) := by positivity
    linarith

/-- WRONG COPY, must fail. -/
theorem spread_raises_pull_MUT {ι : Type*} {s : Finset ι} {w τ : ι → ℝ} (hw : ∀ i ∈ s, 0 ≤ w i) (hτ : ∀ i ∈ s, 0 ≤ τ i)
    (h1 : ∑ i ∈ s, w i = 1) (hm : ∑ i ∈ s, w i * τ i = 1) {j : ι} (hj : j ∈ s) (hwj : 0 < w j) (hτj : τ j ≠ 1)
    {x : ℝ} (hx : 0 < x) : ∑ i ∈ s, w i * (x / (1 + τ i * x)) < simple x := by
  have hx1 : 0 < 1 + x := by linarith
  have id1 : ∀ i ∈ s, x / (1 + τ i * x) - (x / (1 + x) - x ^ 2 * (τ i - 1) / (1 + x) ^ 2)
      = x ^ 3 * (τ i - 1) ^ 2 / ((1 + x) ^ 2 * (1 + τ i * x)) := by
    intro i hi
    have h0 : 1 + τ i * x ≠ 0 := by have := mul_nonneg (hτ i hi) hx.le; positivity
    rw [div_sub_div _ _ hx1.ne' (by positivity), div_sub_div _ _ h0 (by positivity), div_eq_div_iff (by positivity) (by positivity)]
    ring
  have hsum : ∑ i ∈ s, w i * (x / (1 + x) - x ^ 2 * (τ i - 1) / (1 + x) ^ 2) = simple x := by
    have : ∀ i ∈ s, w i * (x / (1 + x) - x ^ 2 * (τ i - 1) / (1 + x) ^ 2)
        = w i * (x / (1 + x) + x ^ 2 / (1 + x) ^ 2) - w i * τ i * (x ^ 2 / (1 + x) ^ 2) := fun i _ => by ring
    rw [Finset.sum_congr rfl this, Finset.sum_sub_distrib, ← Finset.sum_mul, ← Finset.sum_mul, h1, hm]
    unfold simple; ring
  rw [← hsum]
  apply Finset.sum_lt_sum
  · intro i hi
    apply mul_le_mul_of_nonneg_left _ (hw i hi)
    have : 0 < 1 + τ i * x := by have := mul_nonneg (hτ i hi) hx.le; linarith
    have h := id1 i hi
    have h2 : 0 ≤ x ^ 3 * (τ i - 1) ^ 2 / ((1 + x) ^ 2 * (1 + τ i * x)) := by positivity
    linarith
  · refine ⟨j, hj, mul_lt_mul_of_pos_left ?_ hwj⟩
    have : 0 < 1 + τ j * x := by have := mul_nonneg (hτ j hj) hx.le; linarith
    have h := id1 j hj
    have h3 : 0 < (τ j - 1) ^ 2 := by have := sub_ne_zero.mpr hτj; positivity
    have h2 : 0 < x ^ 3 * (τ j - 1) ^ 2 / ((1 + x) ^ 2 * (1 + τ j * x)) := by positivity
    linarith

end SHO35

