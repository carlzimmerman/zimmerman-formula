/-
OCLN_Cluster: what gravity asks of the speeds in a star cluster (paper OCLN, sections 1 to 3).
Certifies the algebra and the integrals, not the physics, no measurement and no verdict. Inputs taken as given: round clusters, mass laid out like the stars, steady (virial) motion in the form
sigma^2 = (1/3) * mean over the stars of g r, and the law g^2/(a0+g) = gN taken from a cluster's own pull alone.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED.
-/
import Mathlib
open Real MeasureTheory Set Filter Topology
namespace OCLN
noncomputable section

/-! ### The Plummer ball -/
def w (a r : ℝ) : ℝ := √(a ^ 2 + r ^ 2)
/-- stars per volume at distance r from the middle, all stars together = 1 -/
def ball (a r : ℝ) : ℝ := 3 * a ^ 2 / (4 * π * w a r ^ 5)
/-- share of the stars nearer to the middle than r, in space -/
def inside (a r : ℝ) : ℝ := (r / w a r) ^ 3
/-- stars in a thin shell at r, per unit of r -/
def shell (a r : ℝ) : ℝ := 4 * π * r ^ 2 * ball a r

theorem w_pos {a : ℝ} (ha : 0 < a) (r : ℝ) : 0 < w a r := by unfold w; positivity
theorem w_sq (a r : ℝ) : w a r ^ 2 = a ^ 2 + r ^ 2 := by unfold w; exact Real.sq_sqrt (by positivity)

theorem w_deriv {a : ℝ} (ha : 0 < a) (r : ℝ) : HasDerivAt (w a) (r / w a r) r := by
  have h : HasDerivAt (fun r : ℝ => a ^ 2 + r ^ 2) (2 * r) r := by
    simpa using ((hasDerivAt_id r).pow 2).const_add (a ^ 2)
  have := h.sqrt (by positivity)
  refine this.congr_deriv ?_
  have := w_pos ha r
  unfold w at *
  field_simp

theorem u_deriv {a : ℝ} (ha : 0 < a) (r : ℝ) : HasDerivAt (fun r => r / w a r) (a ^ 2 / w a r ^ 3) r := by
  have hw := w_pos ha r
  have := (hasDerivAt_id r).div (w_deriv ha r) hw.ne'
  refine this.congr_deriv ?_
  have h2 := w_sq a r
  simp only [id]
  field_simp
  linear_combination h2

theorem w_top {a : ℝ} (ha : 0 < a) : Tendsto (w a) atTop atTop := by
  refine tendsto_atTop_mono (fun r => ?_) tendsto_id
  have h2 := w_sq a r
  have := w_pos ha r
  simp only [id]
  nlinarith [sq_nonneg a, sq_nonneg (w a r - r)]

theorem inv_top {a : ℝ} (ha : 0 < a) : Tendsto (fun r => a / w a r) atTop (𝓝 0) :=
  (tendsto_const_nhds (x := a)).div_atTop (w_top ha)

theorem u_top {a : ℝ} (ha : 0 < a) : Tendsto (fun r => r / w a r) atTop (𝓝 1) := by
  have h : Tendsto (fun r => √(1 - (a / w a r) ^ 2)) atTop (𝓝 1) := by
    have := ((inv_top ha).pow 2).const_sub 1
    simpa using this.sqrt
  refine h.congr' ?_
  filter_upwards [eventually_ge_atTop 0] with r hr
  have hw := w_pos ha r
  have h2 := w_sq a r
  have : 1 - (a / w a r) ^ 2 = (r / w a r) ^ 2 := by field_simp; linear_combination h2
  rw [this, Real.sqrt_sq (by positivity)]

/-- the shell count is the slope of the inner share: the two belong to the same ball -/
theorem shell_is_slope {a : ℝ} (ha : 0 < a) (r : ℝ) : HasDerivAt (inside a) (shell a r) r := by
  have hw := w_pos ha r
  refine ((u_deriv ha r).pow 3).congr_deriv ?_
  unfold shell ball
  have := Real.pi_pos
  push_cast
  field_simp

theorem inside_top {a : ℝ} (ha : 0 < a) : Tendsto (inside a) atTop (𝓝 1) := by
  have h := (u_top ha).pow 3
  rw [one_pow] at h
  exact h

/-- looking through the ball: stars per area at distance R from the middle on the sky -/
theorem sky {a : ℝ} (ha : 0 < a) (R : ℝ) : ∫ z : ℝ, ball a √(R ^ 2 + z ^ 2) = a ^ 2 / (π * (a ^ 2 + R ^ 2) ^ 2) := by
  set b := √(a ^ 2 + R ^ 2) with hb
  have hb0 : 0 < b := by positivity
  have hb2 : b ^ 2 = a ^ 2 + R ^ 2 := Real.sq_sqrt (by positivity)
  have hw : ∀ z, w a √(R ^ 2 + z ^ 2) = w b z := by
    intro z; unfold w; rw [Real.sq_sqrt (by positivity), hb2]; ring_nf
  have h0 : ∀ z, ball a √(R ^ 2 + z ^ 2) = (fun z => 3 * a ^ 2 / (4 * π) * (1 / w b z ^ 5)) |z| := by
    intro z
    have : w b |z| = w b z := by unfold w; rw [sq_abs]
    simp only [ball, hw, this]
    have := w_pos hb0 z
    field_simp
  simp_rw [h0]
  rw [integral_comp_abs (f := fun z => 3 * a ^ 2 / (4 * π) * (1 / w b z ^ 5)), integral_const_mul]
  have key : ∫ z in Ioi (0 : ℝ), 1 / w b z ^ 5 = 2 / (3 * b ^ 4) - 0 := by
    have hd : ∀ z ∈ Ici (0 : ℝ), HasDerivAt (fun z => (z / w b z - (z / w b z) ^ 3 / 3) / b ^ 4) (1 / w b z ^ 5) z := by
      intro z _
      have hw := w_pos hb0 z
      have h2 := w_sq b z
      refine (((u_deriv hb0 z).sub (((u_deriv hb0 z).pow 3).div_const 3)).div_const (b ^ 4)).congr_deriv ?_
      have hz : z ^ 2 = w b z ^ 2 - b ^ 2 := by linarith
      push_cast
      field_simp
      rw [hz]; ring
    have hl : Tendsto (fun z => (z / w b z - (z / w b z) ^ 3 / 3) / b ^ 4) atTop (𝓝 (2 / (3 * b ^ 4))) := by
      have := ((u_top hb0).sub (((u_top hb0).pow 3).div_const 3)).div_const (b ^ 4)
      convert this using 2
      field_simp; norm_num
    rw [integral_Ioi_of_hasDerivAt_of_nonneg' hd (fun z _ => by have := w_pos hb0 z; positivity) hl]
    simp
  rw [key]
  have : (a ^ 2 + R ^ 2) ^ 2 = b ^ 4 := by rw [← hb2]; ring
  rw [this]
  have := Real.pi_pos
  field_simp
  ring

/-- share of the stars within R on the sky; half of them lie within R exactly when R is the ball's own length a -/
theorem sky_share {a : ℝ} (ha : 0 < a) (R : ℝ) : ∫ s in (0 : ℝ)..R, 2 * π * s * (a ^ 2 / (π * (a ^ 2 + s ^ 2) ^ 2)) = R ^ 2 / (a ^ 2 + R ^ 2) := by
  have hd : ∀ s ∈ uIcc 0 R, HasDerivAt (fun s => s ^ 2 / (a ^ 2 + s ^ 2)) (2 * π * s * (a ^ 2 / (π * (a ^ 2 + s ^ 2) ^ 2))) s := by
    intro s _
    have h1 : HasDerivAt (fun s : ℝ => s ^ 2) (2 * s) s := by simpa using hasDerivAt_pow 2 s
    refine (h1.div (h1.const_add (a ^ 2)) (by positivity)).congr_deriv ?_
    have := Real.pi_pos
    have h3 : a ^ 2 + s ^ 2 ≠ 0 := by positivity
    field_simp
    ring
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd]
  · simp
  · apply Continuous.intervalIntegrable
    have : ∀ s : ℝ, π * (a ^ 2 + s ^ 2) ^ 2 ≠ 0 := fun s => by have := Real.pi_pos; positivity
    fun_prop (disch := assumption)

theorem half_on_the_sky {a R : ℝ} (ha : 0 < a) (hR : 0 < R) : R ^ 2 / (a ^ 2 + R ^ 2) = 1 / 2 ↔ R = a := by
  rw [div_eq_div_iff (by positivity) (by norm_num)]
  constructor
  · intro h; nlinarith [sq_nonneg (R - a), mul_pos ha hR]
  · rintro rfl; ring

/-! ### Any round layout of the stars, mass laid out like the stars -/
/-- m r = share of the stars inside r, n r = its slope -/
structure Layout (m n : ℝ → ℝ) : Prop where
  meas_m : Measurable m
  meas_n : Measurable n
  start : m 0 = 0
  cont : ContinuousWithinAt m (Ici 0) 0
  pos : ∀ r, 0 < r → 0 < m r
  rise : ∀ r, 0 < r → 0 ≤ n r
  slope : ∀ r, 0 < r → HasDerivAt m (n r) r
  all : Tendsto m atTop (𝓝 1)

/-- Newton's pull of the stars inside r; `GM` is Newton's constant times the cluster's mass -/
def gN (GM : ℝ) (m : ℝ → ℝ) (r : ℝ) : ℝ := GM * m r / r ^ 2
/-- square of the spread of one part of the speed: a third of the mean of g r over the stars -/
def widthSq (n g : ℝ → ℝ) : ℝ := (1 / 3) * ∫ r in Ioi (0 : ℝ), n r * (g r * r)

theorem ball_layout {a : ℝ} (ha : 0 < a) : Layout (inside a) (shell a) where
  meas_m := by unfold inside w; fun_prop
  meas_n := by unfold shell ball w; fun_prop
  start := by simp [inside]
  cont := (shell_is_slope ha 0).continuousAt.continuousWithinAt
  pos := fun r hr => by have := w_pos ha r; unfold inside; positivity
  rise := fun r hr => by have := w_pos ha r; have := Real.pi_pos; unfold shell ball; positivity
  slope := fun r _ => shell_is_slope ha r
  all := inside_top ha

theorem newton_J {a : ℝ} (ha : 0 < a) :
    IntegrableOn (fun r => r ^ 4 / (a ^ 2 + r ^ 2) ^ 4) (Ioi (0 : ℝ)) ∧ ∫ r in Ioi (0 : ℝ), r ^ 4 / (a ^ 2 + r ^ 2) ^ 4 = π / (32 * a ^ 3) := by
  set F : ℝ → ℝ := fun r => (arctan (r / a) / 16 + (3 * r ^ 5 * a - 8 * r ^ 3 * a ^ 3 - 3 * r * a ^ 5) / (48 * (a ^ 2 + r ^ 2) ^ 3)) / a ^ 3 with hF
  have hd : ∀ r ∈ Ici (0 : ℝ), HasDerivAt F (r ^ 4 / (a ^ 2 + r ^ 2) ^ 4) r := by
    intro r _
    have hp : ∀ k : ℕ, HasDerivAt (fun r : ℝ => r ^ k) (k * r ^ (k - 1)) r := fun k => hasDerivAt_pow k r
    have h1 := ((hasDerivAt_id r).div_const a).arctan.div_const 16
    have h2 : HasDerivAt (fun r : ℝ => 3 * r ^ 5 * a - 8 * r ^ 3 * a ^ 3 - 3 * r * a ^ 5) (15 * r ^ 4 * a - 24 * r ^ 2 * a ^ 3 - 3 * a ^ 5) r :=
      ((((hp 5).const_mul 3).mul_const a).sub (((hp 3).const_mul 8).mul_const (a ^ 3))).sub (((hasDerivAt_id r).const_mul 3).mul_const (a ^ 5)) |>.congr_deriv (by push_cast; ring)
    have h3 : HasDerivAt (fun r : ℝ => 48 * (a ^ 2 + r ^ 2) ^ 3) (288 * r * (a ^ 2 + r ^ 2) ^ 2) r :=
      ((((hp 2).const_add (a ^ 2)).pow 3).const_mul 48).congr_deriv (by push_cast; ring)
    have hne : a ^ 2 + r ^ 2 ≠ 0 := by positivity
    have h4 := (h1.add (h2.div h3 (by positivity))).div_const (a ^ 3)
    refine h4.congr_deriv ?_
    have hne2 : 1 + (r / a) ^ 2 ≠ 0 := by positivity
    simp only [id]
    field_simp
    ring
  have hl : Tendsto F atTop (𝓝 (π / (32 * a ^ 3))) := by
    have ha' : Tendsto (fun r => arctan (r / a)) atTop (𝓝 (π / 2)) :=
      (tendsto_nhds_of_tendsto_nhdsWithin tendsto_arctan_atTop).comp (tendsto_id.atTop_div_const ha)
    have hu := u_top ha
    have hc := inv_top ha
    have h := ((ha'.div_const 16).add (((((hu.pow 5).mul hc).const_mul 3).sub (((hu.pow 3).mul (hc.pow 3)).const_mul 8)).sub ((hu.mul (hc.pow 5)).const_mul 3) |>.div_const 48)).div_const (a ^ 3)
    have hv : (π / 2 / 16 + (3 * (1 ^ 5 * 0) - 8 * (1 ^ 3 * 0 ^ 3) - 3 * (1 * 0 ^ 5)) / 48) / a ^ 3 = π / (32 * a ^ 3) := by
      field_simp; ring
    rw [hv] at h
    refine h.congr (fun r => ?_)
    have hw := w_pos ha r
    have h6 : (a ^ 2 + r ^ 2) ^ 3 = w a r ^ 6 := by rw [← w_sq a r]; ring
    simp only [hF, h6]
    field_simp
  have hn : ∀ r ∈ Ioi (0 : ℝ), 0 ≤ r ^ 4 / (a ^ 2 + r ^ 2) ^ 4 := fun r _ => by positivity
  refine ⟨integrableOn_Ioi_deriv_of_nonneg' hd hn hl, ?_⟩
  rw [integral_Ioi_of_hasDerivAt_of_nonneg' hd hn hl]
  simp [hF]

theorem ball_newton_integrand {a : ℝ} (ha : 0 < a) (GM : ℝ) :
    EqOn (fun r => shell a r * (gN GM (inside a) r * r)) (fun r => 3 * a ^ 2 * GM * (r ^ 4 / (a ^ 2 + r ^ 2) ^ 4)) (Ioi 0) := by
  intro r hr
  have hr' : (0 : ℝ) < r := hr
  have hw := w_pos ha r
  have h8 : (a ^ 2 + r ^ 2) ^ 4 = w a r ^ 8 := by rw [← w_sq a r]; ring
  have := Real.pi_pos
  simp only [shell, ball, gN, inside, h8]
  field_simp

theorem ball_newton_finite {a : ℝ} (ha : 0 < a) (GM : ℝ) : IntegrableOn (fun r => shell a r * (gN GM (inside a) r * r)) (Ioi 0) :=
  IntegrableOn.congr_fun (Integrable.const_mul (newton_J ha).1 (3 * a ^ 2 * GM)) (ball_newton_integrand ha GM).symm measurableSet_Ioi

/-- **Newton:** sigma^2 = pi G M / (32 a), a = the radius that holds half of the stars on the sky -/
theorem newton_width {a : ℝ} (ha : 0 < a) (GM : ℝ) : widthSq (shell a) (gN GM (inside a)) = π * GM / (32 * a) := by
  unfold widthSq
  rw [setIntegral_congr_fun measurableSet_Ioi (ball_newton_integrand ha GM), integral_const_mul, (newton_J ha).2]
  field_simp

/-- the number the programs were checked against: 200 suns, 3 pc, G = 4.30091e-3 pc (km/s)^2 per sun: 0.1678 km/s -/
theorem newton_number : (0.16775 : ℝ) ^ 2 < π * (4.30091e-3 * 200) / (32 * 3) ∧ π * (4.30091e-3 * 200) / (32 * 3) < 0.16785 ^ 2 := by
  have h1 := Real.pi_gt_d6
  have h2 := Real.pi_lt_d6
  constructor <;> nlinarith

/-! ### The law, and the report's relation -/
/-- the law: the positive g with g^2/(a0+g) = x, x = Newton's pull -/
def law (a0 x : ℝ) : ℝ := (x + √(x ^ 2 + 4 * a0 * x)) / 2
/-- the relation of galaxies in the report's form -/
def rar (a0 x : ℝ) : ℝ := x / (1 - exp (-√(x / a0)))

theorem law_solves {a0 x g : ℝ} (ha : 0 < a0) (hx : 0 < x) (hg : 0 < g) : g ^ 2 / (a0 + g) = x ↔ g = law a0 x := by
  have hs : √(x ^ 2 + 4 * a0 * x) ^ 2 = x ^ 2 + 4 * a0 * x := Real.sq_sqrt (by positivity)
  have hs0 : 0 < √(x ^ 2 + 4 * a0 * x) := by positivity
  rw [div_eq_iff (by positivity)]
  unfold law
  constructor
  · intro h
    have : (2 * g - x) ^ 2 = √(x ^ 2 + 4 * a0 * x) ^ 2 := by rw [hs]; linear_combination 4 * h
    have hp : 0 < 2 * g - x := by
      by_contra hn
      push Not at hn
      nlinarith [mul_pos ha hx, mul_pos hg hx]
    have := (pow_left_inj₀ hp.le hs0.le two_ne_zero).1 this
    linarith
  · intro h
    rw [h]; nlinarith

/-- at any pull the law lies between sqrt(a0 x) and sqrt(a0 x) + x -/
theorem law_between {a0 x : ℝ} (ha : 0 < a0) (hx : 0 < x) : √(a0 * x) ≤ law a0 x ∧ law a0 x ≤ √(a0 * x) + x := by
  have hs : √(x ^ 2 + 4 * a0 * x) ^ 2 = x ^ 2 + 4 * a0 * x := Real.sq_sqrt (by positivity)
  have hq : √(a0 * x) ^ 2 = a0 * x := Real.sq_sqrt (by positivity)
  have hs0 : 0 < √(x ^ 2 + 4 * a0 * x) := by positivity
  have hq0 : 0 < √(a0 * x) := by positivity
  unfold law
  constructor
  · have : 2 * √(a0 * x) ≤ √(x ^ 2 + 4 * a0 * x) := by
      apply Real.le_sqrt_of_sq_le; nlinarith [sq_nonneg x]
    linarith
  · have : √(x ^ 2 + 4 * a0 * x) ≤ 2 * √(a0 * x) + x := by
      rw [Real.sqrt_le_left (by positivity)]; nlinarith [mul_pos hq0 hx]
    linarith

/-- and so does the report's relation -/
theorem rar_between {a0 x : ℝ} (ha : 0 < a0) (hx : 0 < x) : √(a0 * x) ≤ rar a0 x ∧ rar a0 x ≤ √(a0 * x) + x := by
  set t := √(x / a0) with ht
  have ht0 : 0 < t := by positivity
  have ht2 : t ^ 2 = x / a0 := Real.sq_sqrt (by positivity)
  have hx' : x = a0 * t ^ 2 := by rw [ht2]; field_simp
  have hq : √(a0 * x) = a0 * t := by
    rw [hx', show a0 * (a0 * t ^ 2) = (a0 * t) ^ 2 by ring, Real.sqrt_sq (by positivity)]
  have he1 : 1 - t ≤ exp (-t) := by have := Real.add_one_le_exp (-t); linarith
  have he2 : exp (-t) * (1 + t) ≤ 1 := by
    have h1 := Real.add_one_le_exp t
    have h2 : exp (-t) * exp t = 1 := by rw [← Real.exp_add]; simp
    nlinarith [Real.exp_pos (-t)]
  have hd : 0 < 1 - exp (-t) := by have : exp (-t) < 1 := by rw [Real.exp_lt_one_iff]; linarith
                                   linarith
  have hr : rar a0 x = a0 * t ^ 2 / (1 - exp (-t)) := by unfold rar; rw [← ht, ← hx']
  rw [hr, hq, hx']
  constructor
  · rw [le_div_iff₀ hd]; nlinarith [mul_pos ha ht0]
  · rw [div_le_iff₀ hd]; nlinarith [mul_pos ha ht0]

/-- **at weak pull the two curves are the same:** both over sqrt(a0 x) go to 1 -/
theorem weak_pull {a0 : ℝ} (ha : 0 < a0) (f : ℝ → ℝ) (hf : ∀ x, 0 < x → √(a0 * x) ≤ f x ∧ f x ≤ √(a0 * x) + x) :
    Tendsto (fun x => f x / √(a0 * x)) (𝓝[>] 0) (𝓝 1) := by
  have h1 : Tendsto (fun x : ℝ => 1 + √(x / a0)) (𝓝[>] 0) (𝓝 1) := by
    have : ContinuousAt (fun x : ℝ => 1 + √(x / a0)) 0 := by fun_prop
    have := this.tendsto
    simp only [zero_div, Real.sqrt_zero, add_zero] at this
    exact this.mono_left nhdsWithin_le_nhds
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds h1 ?_ ?_
  · filter_upwards [self_mem_nhdsWithin] with x hx
    have hx' : (0 : ℝ) < x := hx
    rw [le_div_iff₀ (by positivity)]; linarith [(hf x hx').1]
  · filter_upwards [self_mem_nhdsWithin] with x hx
    have hx' : (0 : ℝ) < x := hx
    have hq : √(x / a0) * √(a0 * x) = x := by
      rw [← Real.sqrt_mul (by positivity), show x / a0 * (a0 * x) = x ^ 2 by field_simp, Real.sqrt_sq hx'.le]
    rw [div_le_iff₀ (by positivity)]; nlinarith [(hf x hx').2]

/-! ### The spread of speeds under the relation -/
theorem deep_integrand {m n : ℝ → ℝ} (L : Layout m n) {GM a0 : ℝ} (hG : 0 < GM) (h0 : 0 < a0) :
    EqOn (fun r => n r * (√(a0 * gN GM m r) * r)) (fun r => √(GM * a0) * (√(m r) * n r)) (Ioi 0) := by
  intro r hr
  have hr' : (0 : ℝ) < r := hr
  have hm := L.pos r hr'
  have : √(a0 * gN GM m r) * r = √(GM * a0) * √(m r) := by
    have e : ∀ X : ℝ, √X * r = √(X * r ^ 2) := by
      intro X; rw [mul_comm X, Real.sqrt_mul (sq_nonneg r), Real.sqrt_sq hr'.le, mul_comm]
    rw [e, ← Real.sqrt_mul (by positivity)]
    congr 1; unfold gN; field_simp
  simp only [this]; ring

theorem deep_J {m n : ℝ → ℝ} (L : Layout m n) : IntegrableOn (fun r => √(m r) * n r) (Ioi 0) ∧ ∫ r in Ioi (0 : ℝ), √(m r) * n r = 2 / 3 := by
  have hd : ∀ r ∈ Ioi (0 : ℝ), HasDerivAt (fun r => 2 / 3 * (m r * √(m r))) (√(m r) * n r) r := by
    intro r hr
    have hm := L.pos r hr
    have h := L.slope r hr
    refine ((h.mul (h.sqrt hm.ne')).const_mul (2 / 3)).congr_deriv ?_
    have hs : √(m r) ^ 2 = m r := Real.sq_sqrt hm.le
    have hs0 : 0 < √(m r) := Real.sqrt_pos.2 hm
    field_simp
    rw [hs]; ring
  have hc : ContinuousWithinAt (fun r => 2 / 3 * (m r * √(m r))) (Ici 0) 0 := (L.cont.mul L.cont.sqrt).const_mul _ 
  have hl : Tendsto (fun r => 2 / 3 * (m r * √(m r))) atTop (𝓝 (2 / 3)) := by
    simpa using (L.all.mul L.all.sqrt).const_mul (2 / 3)
  have hn : ∀ r ∈ Ioi (0 : ℝ), 0 ≤ √(m r) * n r := fun r hr => mul_nonneg (Real.sqrt_nonneg _) (L.rise r hr)
  refine ⟨integrableOn_Ioi_deriv_of_nonneg hc hd hn hl, ?_⟩
  rw [integral_Ioi_of_hasDerivAt_of_nonneg hc hd hn hl, L.start]; simp

/-- **deep in the relation, for ANY round layout:** sigma^2 = (2/9) sqrt(G M a0); size and layout drop out -/
theorem deep_width {m n : ℝ → ℝ} (L : Layout m n) {GM a0 : ℝ} (hG : 0 < GM) (h0 : 0 < a0) :
    widthSq n (fun r => √(a0 * gN GM m r)) = 2 / 9 * √(GM * a0) := by
  unfold widthSq
  rw [setIntegral_congr_fun measurableSet_Ioi (deep_integrand L hG h0), integral_const_mul, (deep_J L).2]; ring

/-- **the relation's speed has a floor that knows only the mass:** for any round layout and any curve between sqrt(a0 x) and sqrt(a0 x) + x,
(2/9) sqrt(G M a0) <= sigma^2 <= (2/9) sqrt(G M a0) + Newton's sigma^2 -/
theorem width_between {m n : ℝ → ℝ} (L : Layout m n) {GM a0 : ℝ} (hG : 0 < GM) (h0 : 0 < a0) (hN : IntegrableOn (fun r => n r * (gN GM m r * r)) (Ioi 0))
    {f : ℝ → ℝ} (mf : Measurable f) (hf : ∀ x, 0 < x → √(a0 * x) ≤ f x ∧ f x ≤ √(a0 * x) + x) :
    2 / 9 * √(GM * a0) ≤ widthSq n (fun r => f (gN GM m r)) ∧ widthSq n (fun r => f (gN GM m r)) ≤ 2 / 9 * √(GM * a0) + widthSq n (gN GM m) := by
  have hD : IntegrableOn (fun r => n r * (√(a0 * gN GM m r) * r)) (Ioi 0) :=
    IntegrableOn.congr_fun (Integrable.const_mul (deep_J L).1 √(GM * a0)) (deep_integrand L hG h0).symm measurableSet_Ioi
  have hx : ∀ r ∈ Ioi (0 : ℝ), 0 < gN GM m r := fun r hr => by
    have := L.pos r hr; have hr' : (0 : ℝ) < r := hr; unfold gN; positivity
  have lo : ∀ r ∈ Ioi (0 : ℝ), n r * (√(a0 * gN GM m r) * r) ≤ n r * (f (gN GM m r) * r) := fun r hr =>
    mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right (hf _ (hx r hr)).1 (le_of_lt hr)) (L.rise r hr)
  have hi : ∀ r ∈ Ioi (0 : ℝ), n r * (f (gN GM m r) * r) ≤ n r * (√(a0 * gN GM m r) * r) + n r * (gN GM m r * r) := fun r hr => by
    have := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right (hf _ (hx r hr)).2 (le_of_lt hr)) (L.rise r hr)
    linarith
  have mm := L.meas_m
  have mn := L.meas_n
  have mg : Measurable (gN GM m) := by unfold gN; fun_prop
  have hF : IntegrableOn (fun r => n r * (f (gN GM m r) * r)) (Ioi 0) := by
    refine (hD.add hN).mono' (by have := mf.comp mg; exact (mn.mul (this.mul measurable_id)).aestronglyMeasurable) ?_
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with r hr
    have h1 : 0 ≤ n r * (√(a0 * gN GM m r) * r) := mul_nonneg (L.rise r hr) (mul_nonneg (Real.sqrt_nonneg _) (le_of_lt hr))
    rw [Real.norm_of_nonneg (h1.trans (lo r hr))]
    exact hi r hr
  have e1 := setIntegral_mono_on hD hF measurableSet_Ioi lo
  have e2 := setIntegral_mono_on hF (hD.add hN) measurableSet_Ioi hi
  have e3 : ∫ r in Ioi (0 : ℝ), (n r * (√(a0 * gN GM m r) * r) + n r * (gN GM m r * r)) = (∫ r in Ioi (0 : ℝ), n r * (√(a0 * gN GM m r) * r)) + ∫ r in Ioi (0 : ℝ), n r * (gN GM m r * r) := integral_add hD hN
  have d := deep_width L hG h0
  simp only [Pi.add_apply] at e2
  rw [e3] at e2
  unfold widthSq at d ⊢
  constructor <;> linarith

theorem law_measurable (a0 : ℝ) : Measurable (law a0) := by unfold law; fun_prop
theorem rar_measurable (a0 : ℝ) : Measurable (rar a0) := by unfold rar; fun_prop

/-- **the paper's own layout:** the law's sigma^2 and the report's relation's sigma^2 both lie between (2/9) sqrt(G M a0) and that plus pi G M / (32 a) -/
theorem ball_width {a GM a0 : ℝ} (ha : 0 < a) (hG : 0 < GM) (h0 : 0 < a0) :
    (2 / 9 * √(GM * a0) ≤ widthSq (shell a) (fun r => law a0 (gN GM (inside a) r)) ∧ widthSq (shell a) (fun r => law a0 (gN GM (inside a) r)) ≤ 2 / 9 * √(GM * a0) + π * GM / (32 * a)) ∧
    (2 / 9 * √(GM * a0) ≤ widthSq (shell a) (fun r => rar a0 (gN GM (inside a) r)) ∧ widthSq (shell a) (fun r => rar a0 (gN GM (inside a) r)) ≤ 2 / 9 * √(GM * a0) + π * GM / (32 * a)) := by
  rw [← newton_width ha GM]
  exact ⟨width_between (ball_layout ha) hG h0 (ball_newton_finite ha GM) (law_measurable a0) (fun x hx => law_between h0 hx),
    width_between (ball_layout ha) hG h0 (ball_newton_finite ha GM) (rar_measurable a0) (fun x hx => rar_between h0 hx)⟩

end
end OCLN
