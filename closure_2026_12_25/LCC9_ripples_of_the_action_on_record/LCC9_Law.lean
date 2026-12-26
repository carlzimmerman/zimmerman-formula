import LCC9_Statement
import LCC1_Tools
/-! The push's rule: flux of a slope, how strongly the flux is held, how the energy bends. F1 is false. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC9
open LCC1

section
variable (c : Par)

lemma fpg : 0 < 4 * Real.pi * c.G := by have := c.hG; have := Real.pi_pos; positivity
/-- G, a0, D0, eps and 4 pi G at once -/
lemma pars : 0 < c.G ∧ 0 < c.a0 ∧ 0 < c.D0 ∧ 0 < c.eps ∧ 0 < Real.pi := ⟨c.hG, c.ha, c.h0, c.he, Real.pi_pos⟩
lemma door_pos : 0 < door c := by obtain ⟨_, _, _, _, _⟩ := pars c; unfold door; positivity
lemma k_door : c.k * door c = c.D0 := by obtain ⟨_, _, _, _, _⟩ := pars c; unfold Par.k door; field_simp
lemma k_carry (s : ℝ) : c.k * carry c s = flux c.D0 c.eps (s / c.a0) := by obtain ⟨_, _, _, _, _⟩ := pars c; unfold Par.k carry; field_simp

lemma flux_zero : flux c.D0 c.eps 0 = c.D0 := by simp [flux, c.h0.le]
lemma flux_lip {x y : ℝ} (hx : 0 ≤ x) (h : x ≤ y) : flux c.D0 c.eps y ≤ flux c.D0 c.eps x + (1 + c.eps) * (y - x) := by
  have e : y / (1 + y) ≤ x / (1 + x) + (y - x) := by
    have h1 : 0 < 1 + x := by linarith
    have h2 : 0 < 1 + y := by linarith
    rw [div_add' _ _ _ h1.ne', div_le_div_iff₀ h2 h1]
    nlinarith [mul_nonneg (sub_nonneg.2 h) hx, mul_nonneg (mul_nonneg (sub_nonneg.2 h) hx) (hx.trans h), mul_nonneg (sub_nonneg.2 h) (hx.trans h)]
  have m : max c.D0 (y / (1 + y)) ≤ max c.D0 (x / (1 + x)) + (y - x) :=
    max_le (by linarith [le_max_left c.D0 (x / (1 + x))]) (by linarith [le_max_right c.D0 (x / (1 + x))])
  unfold flux; linarith

lemma carry_gt {s : ℝ} (hs : 0 < s) : door c < carry c s := by
  refine lt_of_mul_lt_mul_left (a := c.k) ?_ c.k_pos.le
  rw [k_door, k_carry]
  have h : 0 < c.eps * (s / c.a0) := mul_pos c.he (div_pos hs c.ha)
  unfold flux; linarith [le_max_left c.D0 (s / c.a0 / (1 + s / c.a0))]
lemma carry_pos {s : ℝ} (hs : 0 < s) : 0 < carry c s := (door_pos c).trans (carry_gt c hs)

lemma slope_carry {s : ℝ} (hs : 0 < s) : c.slope (carry c s) = s := by
  have E : 0 < s / c.a0 := div_pos hs c.ha
  have h := push_unique c.he (c.spec (carry c s)) ⟨E.le, fun z => absurd z E.ne', fun _ => k_carry c s⟩
  exact (div_left_inj' c.ha.ne').1 h

/-- above the door the push rises at least so fast -/
lemma steep {p q : ℝ} (hp : door c ≤ p) (h : p ≤ q) : 4 * Real.pi * c.G / (1 + c.eps) * (q - p) ≤ c.slope q - c.slope p := by
  obtain ⟨hG, ha, _, he, hpi⟩ := pars c
  have kp : flux c.D0 c.eps (c.slope p / c.a0) ≤ c.k * p := by
    obtain ⟨a, _, d⟩ := c.spec p
    rcases a.eq_or_lt with z | z
    · rw [← z, flux_zero, ← k_door]; exact mul_le_mul_of_nonneg_left hp c.k_pos.le
    · exact (d z).ge
  have kq : c.k * q ≤ flux c.D0 c.eps (c.slope q / c.a0) := by
    obtain ⟨a, b, d⟩ := c.spec q
    rcases a.eq_or_lt with z | z
    · rw [← z, flux_zero]; exact b z.symm
    · exact (d z).le
  have m : c.slope p / c.a0 ≤ c.slope q / c.a0 := div_le_div_of_nonneg_right (c.slope_mono h) ha.le
  have l := flux_lip c (c.spec p).1 m
  have k1 : c.k * (q - p) ≤ (1 + c.eps) * (c.slope q / c.a0 - c.slope p / c.a0) := by linarith
  have e1 : 4 * Real.pi * c.G / (1 + c.eps) * (q - p) = c.a0 / (1 + c.eps) * (c.k * (q - p)) := by unfold Par.k; field_simp
  have e2 : c.slope q - c.slope p = c.a0 / (1 + c.eps) * ((1 + c.eps) * (c.slope q / c.a0 - c.slope p / c.a0)) := by field_simp
  rw [e1, e2]; exact mul_le_mul_of_nonneg_left k1 (by positivity)

lemma slope_door : c.slope (door c) = 0 := c.slope_low (k_door c).le
lemma slope_under {p : ℝ} (h : p ≤ door c) : c.slope p = 0 := c.slope_low (by rw [← k_door]; exact mul_le_mul_of_nonneg_left h c.k_pos.le)
lemma W_under {p : ℝ} (h : p ≤ door c) : c.W p = c.W (door c) := by
  have a := c.W_tangent (r := door c) (s := p); have b := c.W_tangent (r := p) (s := door c)
  rw [slope_door, zero_mul] at a; rw [slope_under c h, zero_mul] at b; linarith
lemma W_flat {p : ℝ} (h : p ≤ door c) : c.W p = 0 := by rw [W_under c h, ← W_under c (door_pos c).le, c.W_zero]
lemma W_nonneg (p : ℝ) : 0 ≤ c.W p := by
  have := c.W_tangent (r := 0) (s := p); rw [c.slope_zero, zero_mul, c.W_zero] at this; linarith
lemma W_mono {p q : ℝ} (h : p ≤ q) : c.W p ≤ c.W q := by
  have := c.W_tangent (r := p) (s := q); nlinarith [c.slope_nonneg p]

/-- the energy above its tangent, both fluxes above the door -/
lemma bowl {p q : ℝ} (hp : door c ≤ p) (hq : door c ≤ q) : 4 * Real.pi * c.G / (1 + c.eps) / 2 * (q - p) ^ 2 ≤ c.W q - c.W p - c.slope p * (q - p) := by
  set m := 4 * Real.pi * c.G / (1 + c.eps) with hm
  let h : ℝ → ℝ := fun x => c.W x - c.slope p * x - m / 2 * (x - p) ^ 2
  have dh : ∀ x, HasDerivAt h (c.slope x - c.slope p - m * (x - p)) x := fun x => by
    have a := ((c.W_deriv x).fun_sub ((hasDerivAt_id x).const_mul (c.slope p))).fun_sub ((((hasDerivAt_id x).sub_const p).fun_pow 2).const_mul (m / 2))
    refine a.congr_deriv ?_; simp; ring
  have ch : Continuous h := continuous_iff_continuousAt.2 fun x => (dh x).continuousAt
  have key : h p ≤ h q := by
    rcases le_total p q with l | l
    · refine monotoneOn_of_deriv_nonneg (convex_Icc p q) ch.continuousOn (fun x _ => (dh x).differentiableAt.differentiableWithinAt) (fun x hx => ?_) (left_mem_Icc.2 l) (right_mem_Icc.2 l) l
      rw [interior_Icc] at hx; rw [(dh x).deriv]; linarith [steep c hp hx.1.le]
    · refine antitoneOn_of_deriv_nonpos (convex_Icc q p) ch.continuousOn (fun x _ => (dh x).differentiableAt.differentiableWithinAt) (fun x hx => ?_) (left_mem_Icc.2 l) (right_mem_Icc.2 l) l
      rw [interior_Icc] at hx; rw [(dh x).deriv]
      have := steep c (hq.trans hx.1.le) hx.2.le; rw [← hm] at this; linarith
  simp only [h] at key; nlinarith [key]

lemma inner_w' (P Q : Space) : ⟪c.w P, Q⟫ = c.slope ‖P‖ / ‖P‖ * ⟪P, Q⟫ := by unfold Par.w; rw [real_inner_smul_left]

/-- THE LOWER BOUND: a flux other than the calm one costs at least so much more -/
lemma W_hold {P0 : Space} (h : door c ≤ ‖P0‖) (P : Space) : hold c ‖P0‖ / 2 * ‖P - P0‖ ^ 2 ≤ c.W ‖P‖ - c.W ‖P0‖ - ⟪c.w P0, P - P0⟫ := by
  obtain ⟨hG, ha, _, he, hpi⟩ := pars c
  have d0 := door_pos c
  have p0 : 0 < ‖P0‖ := d0.trans_le h
  have m0 : 0 < 4 * Real.pi * c.G / (1 + c.eps) := by positivity
  have st := steep c le_rfl h; rw [slope_door, sub_zero] at st
  have cs := real_inner_le_norm P0 P
  have n1 : ‖P - P0‖ ^ 2 = ‖P‖ ^ 2 - 2 * ⟪P0, P⟫ + ‖P0‖ ^ 2 := by rw [norm_sub_sq_real, real_inner_comm]
  have bw : door c ≤ ‖P‖ → _ := fun k => bowl c h k
  have bd := bowl c h le_rfl
  have wl : ‖P‖ ≤ door c → c.W ‖P‖ = c.W (door c) := fun k => W_under c k
  rw [n1, inner_w', inner_sub_right, real_inner_self_eq_norm_sq, hold]
  generalize ‖P0‖ = p at *; generalize ⟪P0, P⟫ = i at *; generalize c.slope p = σ at *
  have q0 := norm_nonneg P
  generalize ‖P‖ = q at *; generalize door c = d at *; generalize 4 * Real.pi * c.G / (1 + c.eps) = m at *
  have r0 : 0 ≤ (p - d) / p := div_nonneg (by linarith) p0.le
  have r1 : (p - d) / p ≤ 1 := by rw [div_le_one p0]; linarith
  have e1 : σ / p * (i - p ^ 2) = σ * (q - p) - σ / p * (p * q - i) := by field_simp; ring
  have e2 : m * ((p - d) / p) / 2 * (q ^ 2 - 2 * i + p ^ 2) = m / 2 * ((p - d) / p) * (q - p) ^ 2 + m * (p - d) / p * (p * q - i) := by field_simp; ring
  have e3 : m * (p - d) / p * (p * q - i) ≤ σ / p * (p * q - i) := mul_le_mul_of_nonneg_right (div_le_div_of_nonneg_right st p0.le) (by linarith)
  have main : m / 2 * ((p - d) / p) * (q - p) ^ 2 ≤ c.W q - c.W p - σ * (q - p) := by
    rcases le_total d q with k | k
    · refine le_trans ?_ (bw k)
      have := mul_le_mul_of_nonneg_left r1 (by positivity : 0 ≤ m / 2 * (q - p) ^ 2); linarith
    · rw [wl k]
      have a : m / 2 * ((p - d) / p) * (q - p) ^ 2 ≤ m / 2 * (d - p) ^ 2 + m * (p - d) * (d - q) := by
        have e : m / 2 * ((p - d) / p) * (q - p) ^ 2 = (m / 2 * (p - d)) * ((q - p) ^ 2 / p) := by field_simp
        have e' : (q - p) ^ 2 / p ≤ (p - d) + 2 * (d - q) := by rw [div_le_iff₀ p0]; nlinarith [mul_nonneg q0 (sub_nonneg.2 k), mul_nonneg d0.le (sub_nonneg.2 h)]
        rw [e]; have := mul_le_mul_of_nonneg_left e' (mul_nonneg (half_pos m0).le (sub_nonneg.2 h)); nlinarith
      have b := mul_le_mul_of_nonneg_right st (sub_nonneg.2 k)
      nlinarith
  rw [e1, e2]; linarith

/-- the same for every flux, nothing asked -/
lemma W_hold' (P0 P : Space) : max 0 (hold c ‖P0‖) / 2 * ‖P - P0‖ ^ 2 ≤ c.W ‖P‖ - c.W ‖P0‖ - ⟪c.w P0, P - P0⟫ := by
  rcases le_total (door c) ‖P0‖ with h | h
  · rcases le_total 0 (hold c ‖P0‖) with k | k
    · rw [max_eq_right k]; exact W_hold c h P
    · rw [max_eq_left k, zero_div, zero_mul]; linarith [c.W_below P0 P]
  · have : hold c ‖P0‖ ≤ 0 := by
      obtain ⟨_, _, _, _, _⟩ := pars c
      exact mul_nonpos_of_nonneg_of_nonpos (by positivity) (div_nonpos_of_nonpos_of_nonneg (by linarith) (norm_nonneg _))
    rw [max_eq_left this, zero_div, zero_mul]; linarith [c.W_below P0 P]

/-! ### the even push -/
section
variable {b : Space} (hb : b ≠ 0)
include hb
lemma nb : 0 < ‖b‖ := norm_pos_iff.2 hb
lemma dir_norm : ‖dir b‖ = 1 := by unfold dir; rw [norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ (nb hb).ne']
lemma dir_smul : ‖b‖ • dir b = b := by unfold dir; rw [smul_smul, mul_inv_cancel₀ (nb hb).ne', one_smul]
lemma dir_self : ⟪dir b, dir b⟫ = 1 := by rw [real_inner_self_eq_norm_sq, dir_norm hb, one_pow]
lemma inner_b (v : Space) : ⟪b, v⟫ = ‖b‖ * ⟪v, dir b⟫ := by conv_lhs => rw [← dir_smul hb, real_inner_smul_left, real_inner_comm]
lemma calm_dir : calm c b = carry c ‖b‖ • dir b := by unfold calm dir; rw [smul_smul, div_eq_mul_inv]
lemma norm_calm : ‖calm c b‖ = carry c ‖b‖ := by rw [calm_dir c hb, norm_smul, dir_norm hb, mul_one, Real.norm_of_nonneg (carry_pos c (nb hb)).le]
lemma w_calm : c.w (calm c b) = b := by
  unfold Par.w; rw [norm_calm c hb, slope_carry c (nb hb), calm_dir c hb, smul_smul, div_mul_cancel₀ _ (carry_pos c (nb hb)).ne', dir_smul hb]
lemma hold_pos : 0 < hold c ‖calm c b‖ := by
  obtain ⟨_, _, _, _, _⟩ := pars c
  rw [norm_calm c hb]
  exact mul_pos (by positivity) (div_pos (by linarith [carry_gt c (nb hb)]) (carry_pos c (nb hb)))
end

lemma bend_nonneg (s : ℝ) : 0 ≤ (if c.edge < s then (c.a0 / (c.a0 + s)) ^ 2 else 0) := by split_ifs <;> positivity
lemma stiff_pos (s : ℝ) : 0 < stiff c s := div_pos (fpg c) (by linarith [bend_nonneg c s, c.he])

lemma ratio {s : ℝ} (hs : 0 < s) : s / carry c s ≤ stiff c s := by
  obtain ⟨_, ha, _, he, _⟩ := pars c
  have g0 := bend_nonneg c s
  have f0 : 0 < flux c.D0 c.eps (s / c.a0) := by rw [← k_carry]; exact mul_pos c.k_pos (carry_pos c hs)
  have e : s / carry c s = 4 * Real.pi * c.G / (flux c.D0 c.eps (s / c.a0) / (s / c.a0)) := by unfold carry; field_simp
  rw [e, stiff]
  refine div_le_div_of_nonneg_left (fpg c).le (by linarith) ?_
  rw [le_div_iff₀ (div_pos hs ha), add_mul, flux]
  refine add_le_add ?_ le_rfl
  split_ifs
  · refine le_trans ?_ (le_max_right _ _)
    have e2 : c.a0 / (c.a0 + s) = 1 / (1 + s / c.a0) := by field_simp
    rw [e2]; set E := s / c.a0
    have E0 : 0 < E := div_pos hs ha
    rw [div_pow, one_pow, div_mul_eq_mul_div, one_mul]
    exact div_le_div_of_nonneg_left E0.le (by linarith) (by nlinarith)
  · rw [zero_mul]; exact c.h0.le.trans (le_max_left _ _)

lemma carry_deriv (h1 : c.D0 < 1) {s : ℝ} (hs : 0 < s) (hne : s ≠ c.edge) : HasDerivAt (carry c) (stiff c s)⁻¹ s := by
  obtain ⟨hG, ha, h0, he, hpi⟩ := pars c
  have d1 : 0 < 1 - c.D0 := by linarith
  have as : 0 < c.a0 + s := by linarith
  have turn : ∀ x, 0 < x → (c.D0 < x / c.a0 / (1 + x / c.a0) ↔ c.edge < x) := fun x hx => by
    have : x / c.a0 / (1 + x / c.a0) = x / (c.a0 + x) := by field_simp
    rw [this, Par.edge, lt_div_iff₀ (by linarith), div_lt_iff₀ d1]; constructor <;> intro h <;> nlinarith
  have inv : (stiff c s)⁻¹ = c.a0 / (4 * Real.pi * c.G) * (((if c.edge < s then (c.a0 / (c.a0 + s)) ^ 2 else 0) + c.eps) * (1 / c.a0)) := by
    have : (if c.edge < s then (c.a0 / (c.a0 + s)) ^ 2 else 0) + c.eps ≠ 0 := by linarith [bend_nonneg c s, he] |> fun h : 0 < _ => h.ne'
    unfold stiff; rw [inv_div]; field_simp
  rw [inv]
  unfold carry
  refine HasDerivAt.const_mul _ ?_
  have line : HasDerivAt (fun x : ℝ => x / c.a0) (1 / c.a0) s := (hasDerivAt_id s).div_const _
  rcases lt_or_gt_of_ne hne with l | l
  · have g : ∀ᶠ x in 𝓝 s, flux c.D0 c.eps (x / c.a0) = c.D0 + c.eps * (x / c.a0) := by
      filter_upwards [Iio_mem_nhds l, Ioi_mem_nhds hs] with x hx h0x
      unfold flux; rw [max_eq_left (not_lt.1 fun k => lt_asymm hx ((turn x h0x).1 k))]
    have d := ((line.const_mul c.eps).const_add c.D0).congr_of_eventuallyEq g
    rw [ite_eq_right (not_lt.2 l.le), zero_add]; exact d
  · have g : ∀ᶠ x in 𝓝 s, flux c.D0 c.eps (x / c.a0) = 1 - c.a0 / (c.a0 + x) + c.eps * (x / c.a0) := by
      filter_upwards [Ioi_mem_nhds l, Ioi_mem_nhds hs] with x hx h0x
      have h0x : 0 < x := h0x
      unfold flux; rw [max_eq_right ((turn x h0x).2 hx).le]
      have : c.a0 + x ≠ 0 := by positivity
      congr 1; field_simp; ring
    have i : HasDerivAt (fun x : ℝ => c.a0 / (c.a0 + x)) (-(c.a0 / (c.a0 + s) ^ 2)) s := by
      have := ((hasDerivAt_id s).const_add c.a0).fun_inv as.ne'
      have := this.const_mul c.a0
      simp only [← div_eq_mul_inv, id] at this
      exact this.congr_deriv (by ring)
    have d := ((i.const_sub 1).fun_add (line.const_mul c.eps)).congr_of_eventuallyEq g
    rw [ite_eq_left l]; exact d.congr_deriv (by field_simp)

/-- how the slope of the push's potential rises with the flux -/
lemma slope_deriv (h1 : c.D0 < 1) {s : ℝ} (hs : 0 < s) (hne : s ≠ c.edge) : HasDerivAt c.slope (stiff c s) (carry c s) := by
  have back : ∀ᶠ p in 𝓝 (carry c s), carry c (c.slope p) = p := by
    filter_upwards [Ioi_mem_nhds (carry_gt c hs)] with p hp
    have hp : door c < p := hp
    have s0 : 0 < c.slope p := by
      have := steep c le_rfl hp.le; rw [slope_door, sub_zero] at this
      obtain ⟨_, _, _, _, _⟩ := pars c
      exact lt_of_lt_of_le (mul_pos (by positivity) (sub_pos.2 hp)) this
    have := (c.spec p).2.2 (div_pos s0 c.ha)
    rw [← k_carry] at this; exact (mul_left_cancel₀ c.k_pos.ne' this).symm
  have := HasDerivAt.of_local_left_inverse (f := carry c) (g := c.slope) (a := carry c s) c.slope_cont.continuousAt (by rw [slope_carry c hs]; exact carry_deriv c h1 hs hne)
    (inv_ne_zero (stiff_pos c s).ne') back
  rwa [inv_inv] at this
end

/-- numbers for the examples: G = a0 = 1, D0 = 1/2, eps = 1/10; the push sets in at the pull 1 -/
noncomputable def ex : Par := ⟨1, 1, 1 / 2, 1 / 10, by norm_num, by norm_num, by norm_num, by norm_num⟩

theorem f1 : ¬ F1 := fun h => by
  let b : Space := EuclideanSpace.single 0 (1 / 10)
  have nb' : ‖b‖ = 1 / 10 := by simp [b]
  have b0 : b ≠ 0 := norm_pos_iff.1 (by rw [nb']; norm_num)
  have k := h ex b 0 b0
  have wc := W_nonneg ex ‖calm ex b‖
  rw [zero_sub, norm_neg, norm_zero, ex.W_zero, inner_neg_right, inner_b b0, calm_dir ex b0, real_inner_smul_left, dir_self b0, norm_smul, dir_norm b0, mul_one, mul_one, Real.norm_of_nonneg (carry_pos ex (nb b0)).le, nb'] at k
  rw [norm_calm ex b0, nb'] at wc
  have cv : carry ex (1 / 10) = 51 / 100 / (4 * Real.pi) := by
    have : max (1 / 2 : ℝ) (1 / 10 / (1 + 1 / 10)) = 1 / 2 := max_eq_left (by norm_num)
    simp only [carry, flux, ex, div_one, mul_one, this]; ring
  have pi := Real.pi_pos
  have c0 : 0 < carry ex (1 / 10) := carry_pos ex (by norm_num)
  have k2 : 4 * Real.pi * ex.G / (1 + ex.eps) / 2 * carry ex (1 / 10) * carry ex (1 / 10) ≤ 1 / 10 * carry ex (1 / 10) := by nlinarith
  have k3 := le_of_mul_le_mul_right k2 c0
  rw [cv] at k3
  have : 4 * Real.pi * ex.G / (1 + ex.eps) / 2 * (51 / 100 / (4 * Real.pi)) = 51 / 220 := by simp only [ex]; field_simp; norm_num
  rw [this] at k3; norm_num at k3

end LCC9
