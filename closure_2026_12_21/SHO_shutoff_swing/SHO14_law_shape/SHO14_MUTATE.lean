import Mathlib

/-!
# SHO14 MUTATE: every theorem after the line MUTATED TWINS is wrong and must fail. What selects the shape of the law?

Units: accelerations in a0.  x = total pull, y = Newtonian pull = x mu(x), p x = x - y = extra pull, mu = 1 - p x / x.
Shape only: kappa does not occur.  The physical premises are the definitions `PullBounds`, `Healthy`, `DeepLaw`,
`Level` and `SelfComposed`; they are NOT proved here.  The adopted law is `simple x = x / (1 + x)`.
-/

open Set Filter Topology

noncomputable section

namespace SHO14

/-- The adopted law, extra pull in units of a0. -/
def simple (x : ℝ) : ℝ := x / (1 + x)

/-- PREMISE (weak part of health): the extra pull is positive and not more than the total pull (0 <= mu < 1). -/
def PullBounds (p : ℝ → ℝ) : Prop := ∀ x, 0 < x → 0 < p x ∧ p x ≤ x

/-- PREMISE (health, SHO9): 0 < mu < 1, 0 < p' and 0 < (x mu)' = 1 - p'. -/
def Healthy (p : ℝ → ℝ) : Prop :=
  ∀ x, 0 < x → 0 < p x ∧ p x < x ∧ ∃ d, HasDerivAt p d x ∧ 0 < d ∧ d < 1

/-- PREMISE (deep law): mu(x)/x -> 1 at small x, so that the pull is sqrt(gN a0). -/
def DeepLaw (p : ℝ → ℝ) : Prop := Tendsto (fun x => (1 - p x / x) / x) (𝓝[>] 0) (𝓝 1)

/-- PREMISE (level): the extra pull tends to A at high acceleration. -/
def Level (p : ℝ → ℝ) (A : ℝ) : Prop := Tendsto p atTop (𝓝 A)

/-- PREMISE (self-composition, C7a): the law applied to its own output is the same law with another scale s.
The value of s is NOT given. -/
def SelfComposed (p : ℝ → ℝ) : Prop := ∃ s, 0 < s ∧ ∀ x, 0 < x → p (p x) = s * p (x / s)

/-! ## A. Self-composition and the deep law give the adopted law -/

/-- resistance excess: 1/p - 1/x -/
def phi (p : ℝ → ℝ) (x : ℝ) : ℝ := 1 / p x - 1 / x

lemma phi_tendsto {p : ℝ → ℝ} (hb : PullBounds p) (hd : DeepLaw p) :
    Tendsto (phi p) (𝓝[>] 0) (𝓝 1) := by
  have hx : Tendsto (fun x : ℝ => x) (𝓝[>] 0) (𝓝 0) := tendsto_nhdsWithin_of_tendsto_nhds tendsto_id
  have h1 : Tendsto (fun x => 1 - (1 - p x / x) / x * x) (𝓝[>] 0) (𝓝 (1 - 1 * 0)) :=
    tendsto_const_nhds.sub (hd.mul hx)
  have h2 := hd.div h1 (by norm_num)
  rw [show (1:ℝ) / (1 - 1 * 0) = 1 by norm_num] at h2
  refine h2.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with x hx0
  have hx0 : 0 < x := hx0
  have hp := (hb x hx0).1
  have e : 1 - (1 - p x / x) / x * x = p x / x := by field_simp; ring
  simp only [Pi.div_apply]
  rw [e]; unfold phi; field_simp

lemma tendsto_self {p : ℝ → ℝ} (hb : PullBounds p) : Tendsto p (𝓝[>] 0) (𝓝[>] 0) := by
  refine tendsto_nhdsWithin_iff.mpr ⟨?_, ?_⟩
  · refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds
      (tendsto_nhdsWithin_of_tendsto_nhds tendsto_id) ?_ ?_
    · filter_upwards [self_mem_nhdsWithin] with x hx using (hb x hx).1.le
    · filter_upwards [self_mem_nhdsWithin] with x hx using (hb x hx).2
  · filter_upwards [self_mem_nhdsWithin] with x hx using (hb x hx).1

lemma phi_step {p : ℝ → ℝ} (hb : PullBounds p) {s : ℝ} (hs : 0 < s)
    (h : ∀ x, 0 < x → p (p x) = s * p (x / s)) {x : ℝ} (hx : 0 < x) :
    phi p (p x) + phi p x = phi p (x / s) / s := by
  have h1 := (hb x hx).1
  have h2 := (hb (x / s) (by positivity)).1
  unfold phi; rw [h x hx]; field_simp; ring

/-- The deep law fixes the scale of the composed law: s = 1/2. -/
theorem scale_is_half {p : ℝ → ℝ} (hb : PullBounds p) (hd : DeepLaw p) {s : ℝ} (hs : 0 < s)
    (h : ∀ x, 0 < x → p (p x) = s * p (x / s)) : s = 1 / 2 := by
  have hφ := phi_tendsto hb hd
  have hl : Tendsto (fun x => phi p (p x) + phi p x) (𝓝[>] 0) (𝓝 (1 + 1)) :=
    (hφ.comp (tendsto_self hb)).add hφ
  have hsx : Tendsto (fun x : ℝ => x / s) (𝓝[>] 0) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.mpr ⟨?_, ?_⟩
    · have : Tendsto (fun x : ℝ => x / s) (𝓝 0) (𝓝 (0 / s)) := (continuous_id.div_const s).tendsto 0
      rw [zero_div] at this
      exact tendsto_nhdsWithin_of_tendsto_nhds this
    · filter_upwards [self_mem_nhdsWithin] with x hx
      exact div_pos hx hs
  have hr : Tendsto (fun x => phi p (x / s) / s) (𝓝[>] 0) (𝓝 (1 / s)) := (hφ.comp hsx).div_const s
  have he : (fun x => phi p (p x) + phi p x) =ᶠ[𝓝[>] 0] fun x => phi p (x / s) / s := by
    filter_upwards [self_mem_nhdsWithin] with x hx using phi_step hb hs h hx
  have := tendsto_nhds_unique (hl.congr' he) hr
  field_simp at this
  linarith

/-- MAIN THEOREM.  Bounds, deep law and self-composition imply the adopted law at every x > 0.
No continuity, no health beyond the bounds, no level is assumed. -/
theorem shape_unique {p : ℝ → ℝ} (hb : PullBounds p) (hd : DeepLaw p) (hc : SelfComposed p) :
    ∀ x, 0 < x → p x = x / (1 + x) := by
  obtain ⟨s, hs, h⟩ := hc
  have hs2 := scale_is_half hb hd hs h
  have hstep : ∀ x, 0 < x → phi p (2 * x) = (phi p (p x) + phi p x) / 2 := by
    intro x hx
    have := phi_step hb hs h hx
    rw [hs2] at this
    rw [this, show x / (1 / 2) = 2 * x by ring]; ring
  have hφ : ∀ x, 0 < x → phi p x = 1 := by
    intro x hx
    by_contra hne
    have hε : 0 < |phi p x - 1| / 2 := by have := abs_pos.mpr (sub_ne_zero.mpr hne); positivity
    have hev := (phi_tendsto hb hd).eventually (Metric.ball_mem_nhds 1 hε)
    obtain ⟨δ, hδ, hball⟩ := (mem_nhdsGT_iff_exists_Ioo_subset).mp hev
    have hδ : 0 < δ := hδ
    have key : ∀ n : ℕ, ∀ z, 0 < z → z < 2 ^ n * δ → |phi p z - 1| < |phi p x - 1| / 2 := by
      intro n
      induction n with
      | zero =>
        intro z hz hz2
        have := hball ⟨hz, by simpa using hz2⟩
        simpa [Real.dist_eq] using this
      | succ n ih =>
        intro z hz hz2
        have hz' : z / 2 < 2 ^ n * δ := by rw [pow_succ] at hz2; linarith
        have b := hb (z / 2) (by positivity)
        have i1 := abs_lt.mp (ih (z / 2) (by positivity) hz')
        have i2 := abs_lt.mp (ih (p (z / 2)) b.1 (lt_of_le_of_lt b.2 hz'))
        have e := hstep (z / 2) (by positivity)
        rw [show 2 * (z / 2) = z by ring] at e
        rw [e, abs_lt]; constructor <;> linarith [i1.1, i1.2, i2.1, i2.2]
    obtain ⟨n, hn⟩ := pow_unbounded_of_one_lt (x / δ) (by norm_num : (1:ℝ) < 2)
    have hlt := key n x hx (by rwa [div_lt_iff₀ hδ] at hn)
    have := abs_nonneg (phi p x - 1)
    linarith
  intro x hx
  have h1 := hφ x hx
  have hp := (hb x hx).1
  unfold phi at h1
  have h2 : 1 / p x = (1 + x) / x := by field_simp at h1 ⊢; linarith
  have h3 := congrArg (fun t => 1 / t) h2
  simpa using h3

/-- The same in the form asked for: any inverse w of such a law is q/(1-q) for every q in (0,1). -/
theorem w_unique {p w : ℝ → ℝ} (hb : PullBounds p) (hd : DeepLaw p) (hc : SelfComposed p)
    (hw : ∀ x, 0 < x → w (p x) = x) : ∀ q, 0 < q → q < 1 → w q = q / (1 - q) := by
  intro q h0 h1
  have h2 : 0 < 1 - q := by linarith
  have hx : 0 < q / (1 - q) := div_pos h0 h2
  have e : p (q / (1 - q)) = q := by
    rw [shape_unique hb hd hc _ hx]; field_simp; ring
  have := hw _ hx
  rwa [e] at this

lemma simple_level : Level simple 1 := by
  have h : Tendsto (fun x : ℝ => 1 - (1 + x)⁻¹) atTop (𝓝 (1 - 0)) :=
    tendsto_const_nhds.sub (tendsto_inv_atTop_zero.comp (tendsto_atTop_add_const_left _ 1 tendsto_id))
  rw [sub_zero] at h
  refine h.congr' ?_
  filter_upwards [eventually_gt_atTop 0] with x hx
  have : (1 + x) ≠ 0 := by positivity
  unfold simple; field_simp; ring

/-- The level is an output of the premises: it equals the deep-field scale a0. -/
theorem level_is_output {p : ℝ → ℝ} (hb : PullBounds p) (hd : DeepLaw p) (hc : SelfComposed p) : Level p 1 := by
  refine simple_level.congr' ?_
  filter_upwards [eventually_gt_atTop 0] with x hx
  exact (shape_unique hb hd hc x hx).symm

/-! ## B. Self-composition alone is not the answer: a law for every exponent n > 0 -/

/-- p = (x^(-n) + 1)^(-1/n) = x/(1+x^n)^(1/n). -/
def pn (n x : ℝ) : ℝ := (x ^ (-n) + 1) ^ (-(1 / n))

theorem selfComposed_family {n : ℝ} (hn : 0 < n) : SelfComposed (pn n) := by
  refine ⟨2 ^ (-(1 / n)), by positivity, fun x hx => ?_⟩
  have hs : (0:ℝ) < 2 ^ (-(1 / n)) := by positivity
  have hA : 0 < x ^ (-n) := by positivity
  have e1 : (pn n x) ^ (-n) = x ^ (-n) + 1 := by
    unfold pn; rw [← Real.rpow_mul (by positivity), show -(1 / n) * -n = 1 by field_simp, Real.rpow_one]
  have e2 : (x / 2 ^ (-(1 / n))) ^ (-n) = x ^ (-n) / 2 := by
    rw [Real.div_rpow hx.le hs.le, ← Real.rpow_mul (by norm_num), show -(1 / n) * -n = 1 by field_simp, Real.rpow_one]
  have e3 : pn n (pn n x) = (x ^ (-n) + 1 + 1) ^ (-(1 / n)) := by
    conv_lhs => unfold pn
    rw [show (x ^ (-n) + 1) ^ (-(1 / n)) = pn n x from rfl, e1]
  rw [e3]
  unfold pn
  rw [e2, ← Real.mul_rpow (by norm_num) (by positivity)]
  congr 1; ring

/-- Two members differ: at x = 1 the value is 2^(-1/n). -/
theorem family_distinct {n m : ℝ} (h : pn n 1 = pn m 1) : n = m := by
  unfold pn at h
  norm_num at h
  have := Real.rpow_right_inj (x := 2) (by norm_num) (by norm_num) |>.mp h
  have h2 := neg_injective this
  exact inv_injective h2

/-! ## C. Health, both limits and one common scale do not select the shape -/

/-- A second healthy law with the same deep law and the same level 1. -/
def other (x : ℝ) : ℝ := 1 - (64 / 7) / (4 + x) ^ 2 - (108 / 7) / (6 + 5 * x) ^ 2

/-- The segment between the two laws. -/
def seg (t x : ℝ) : ℝ := (1 - t) * simple x + t * other x

lemma seg_form {t x : ℝ} (hx : 0 ≤ x) : seg t x = x - x ^ 2 * ((1 - t) / (1 + x) +
    t * ((25 * x ^ 3 + 235 * x ^ 2 + 656 * x + 576) / ((4 + x) ^ 2 * (6 + 5 * x) ^ 2))) := by
  have h1 : 1 + x ≠ 0 := by positivity
  have h2 : 4 + x ≠ 0 := by positivity
  have h3 : 6 + 5 * x ≠ 0 := by positivity
  unfold seg simple other; field_simp; ring

lemma other_pos {x : ℝ} (hx : 0 < x) : 0 < other x := by
  have : other x = x * (25 * x ^ 3 + 260 * x ^ 2 + 672 * x + 576) / ((4 + x) ^ 2 * (6 + 5 * x) ^ 2) := by
    have h2 : 4 + x ≠ 0 := by positivity
    have h3 : 6 + 5 * x ≠ 0 := by positivity
    unfold other; field_simp; ring
  rw [this]; positivity

lemma simple_hasDeriv {x : ℝ} (hx : 0 < x) : HasDerivAt simple (1 / (1 + x) ^ 2) x := by
  have h1 : 1 + x ≠ 0 := by positivity
  have := (hasDerivAt_id x).div ((hasDerivAt_id x).const_add 1) h1
  refine this.congr_deriv ?_
  simp

lemma other_hasDeriv {x : ℝ} (hx : 0 < x) :
    HasDerivAt other ((128 / 7) / (4 + x) ^ 3 + (1080 / 7) / (6 + 5 * x) ^ 3) x := by
  have h2 : 4 + x ≠ 0 := by positivity
  have h3 : 6 + 5 * x ≠ 0 := by positivity
  have a := (((hasDerivAt_id x).const_add 4).pow 2).fun_inv (pow_ne_zero 2 h2) |>.const_mul (64 / 7)
  have b := ((((hasDerivAt_id x).const_mul 5).const_add 6).pow 2).fun_inv (pow_ne_zero 2 h3) |>.const_mul (108 / 7)
  have c := (a.const_sub 1).sub b
  have hf : other = fun x => 1 - 64 / 7 * ((4 + x) ^ 2)⁻¹ - 108 / 7 * ((6 + 5 * x) ^ 2)⁻¹ := by
    funext z; simp [other, div_eq_mul_inv]
  rw [hf]
  refine c.congr_deriv ?_
  simp only [id, Pi.pow_apply]
  field_simp; ring

/-- NO-SELECTION.  Every t in [0,1] gives a healthy law with the deep law and level exactly 1. -/
theorem no_selection {t : ℝ} (h0 : 0 ≤ t) (h1 : t ≤ 1) :
    Healthy (seg t) ∧ DeepLaw (seg t) ∧ Level (seg t) 1 := by
  have ht : 0 ≤ 1 - t := by linarith
  refine ⟨fun x hx => ⟨?_, ?_, ?_⟩, ?_, ?_⟩
  · have a : 0 < simple x := by unfold simple; positivity
    have b := other_pos hx
    unfold seg
    rcases h0.eq_or_lt with h | h
    · rw [← h]; simpa using a
    · have := mul_pos h b; have := mul_nonneg ht a.le; linarith
  · rw [seg_form hx.le]
    have a : 0 < 1 / (1 + x) := by positivity
    have b : 0 < (25 * x ^ 3 + 235 * x ^ 2 + 656 * x + 576) / ((4 + x) ^ 2 * (6 + 5 * x) ^ 2) := by positivity
    have : 0 < (1 - t) / (1 + x) + t * ((25 * x ^ 3 + 235 * x ^ 2 + 656 * x + 576) / ((4 + x) ^ 2 * (6 + 5 * x) ^ 2)) := by
      rcases h0.eq_or_lt with h | h
      · rw [← h]; simpa using a
      · have := mul_pos h b; have : 0 ≤ (1 - t) / (1 + x) := by positivity
        linarith
    have := mul_pos (pow_pos hx 2) this
    linarith
  · refine ⟨(1 - t) * (1 / (1 + x) ^ 2) + t * ((128 / 7) / (4 + x) ^ 3 + (1080 / 7) / (6 + 5 * x) ^ 3),
      ((simple_hasDeriv hx).const_mul _).add ((other_hasDeriv hx).const_mul _), ?_, ?_⟩
    · have a : 0 < 1 / (1 + x) ^ 2 := by positivity
      have b : 0 < (128 / 7) / (4 + x) ^ 3 + (1080 / 7) / (6 + 5 * x) ^ 3 := by positivity
      rcases h0.eq_or_lt with h | h
      · rw [← h]; simpa using a
      · have := mul_pos h b; have := mul_nonneg ht a.le; linarith
    · have a : 1 / (1 + x) ^ 2 < 1 := by
        rw [div_lt_one (by positivity)]; nlinarith
      have b1 : (128 / 7) / (4 + x) ^ 3 < 2 / 7 := by
        rw [div_lt_div_iff₀ (by positivity) (by norm_num)]
        nlinarith [pow_pos hx 2, pow_pos hx 3]
      have b2 : (1080 / 7) / (6 + 5 * x) ^ 3 < 5 / 7 := by
        rw [div_lt_div_iff₀ (by positivity) (by norm_num)]
        nlinarith [pow_pos hx 2, pow_pos hx 3]
      rcases h0.eq_or_lt with h | h
      · rw [← h]; simpa using a
      · have := mul_lt_mul_of_pos_left (add_lt_add b1 b2) h
        have := mul_le_mul_of_nonneg_left a.le ht
        linarith
  · have hc : ContinuousAt (fun x : ℝ => (1 - t) / (1 + x) +
        t * ((25 * x ^ 3 + 235 * x ^ 2 + 656 * x + 576) / ((4 + x) ^ 2 * (6 + 5 * x) ^ 2))) 0 := by
      have e1 : (1:ℝ) + 0 ≠ 0 := by norm_num
      have e2 : ((4:ℝ) + 0) ^ 2 * (6 + 5 * 0) ^ 2 ≠ 0 := by norm_num
      fun_prop (disch := assumption)
    have hl := hc.tendsto
    norm_num at hl
    unfold DeepLaw
    refine (tendsto_nhdsWithin_of_tendsto_nhds hl).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with x hx
    have hx : 0 < x := hx
    rw [seg_form hx.le]; field_simp; ring
  · have hu : Tendsto (fun x : ℝ => (4 + x) ^ 2) atTop atTop :=
      (tendsto_pow_atTop (by norm_num)).comp (tendsto_atTop_add_const_left _ 4 tendsto_id)
    have hv : Tendsto (fun x : ℝ => (6 + 5 * x) ^ 2) atTop atTop :=
      (tendsto_pow_atTop (by norm_num)).comp
        (tendsto_atTop_add_const_left _ 6 (tendsto_id.const_mul_atTop (by norm_num)))
    have h := (simple_level.const_mul (1 - t)).add
      ((((tendsto_const_nhds (x := (1:ℝ))).sub (hu.const_div_atTop (64 / 7))).sub (hv.const_div_atTop (108 / 7))).const_mul t)
    rw [show (1 - t) * 1 + t * (1 - 0 - 0) = 1 by ring] at h
    exact h

/-- Different t are different laws, already at x = 1. -/
theorem seg_injective {t u : ℝ} (h : seg t 1 = seg u 1) : t = u := by
  unfold seg simple other at h
  norm_num at h
  linarith

/-- The adopted law meets every premise, so the premises of section A are consistent. -/
theorem simple_meets_all :
    Healthy simple ∧ DeepLaw simple ∧ Level simple 1 ∧ SelfComposed simple := by
  have e : seg 0 = simple := by funext x; simp [seg]
  have h := no_selection (t := 0) le_rfl zero_le_one
  rw [e] at h
  refine ⟨h.1, h.2.1, h.2.2, 1 / 2, by norm_num, fun x hx => ?_⟩
  unfold simple; field_simp; ring

/-- Of the whole segment only t = 0 is self-composed. -/
theorem segment_selected {t : ℝ} (h0 : 0 ≤ t) (h1 : t ≤ 1) (hc : SelfComposed (seg t)) : t = 0 := by
  obtain ⟨hh, hd, -⟩ := no_selection h0 h1
  have := shape_unique (fun x hx => ⟨(hh x hx).1, (hh x hx).2.1.le⟩) hd hc 1 one_pos
  refine seg_injective (u := 0) ?_
  rw [this]; norm_num [seg, simple]

/-! ## D. The quadratic class (C11): the level is the only freedom -/

/-- If p (p + N y) = y with y = x - p, and p tends to A > 0, then N A = 1. -/
theorem quadratic_level {p : ℝ → ℝ} {N A : ℝ} (hq : ∀ x, 0 < x → p x * (p x + N * (x - p x)) = x - p x)
    (hA : Level p A) : N * A = 1 := by
  have hz : Tendsto (fun x => p x / x) atTop (𝓝 0) := hA.div_atTop tendsto_id
  have hl : Tendsto (fun x => p x * (p x / x + N * (1 - p x / x))) atTop (𝓝 (A * (0 + N * (1 - 0)))) :=
    hA.mul (hz.add ((tendsto_const_nhds.sub hz).const_mul N))
  have hr : Tendsto (fun x => 1 - p x / x) atTop (𝓝 (1 - 0)) := tendsto_const_nhds.sub hz
  have he : (fun x => p x * (p x / x + N * (1 - p x / x))) =ᶠ[atTop] fun x => 1 - p x / x := by
    filter_upwards [eventually_gt_atTop 0] with x hx
    have := hq x hx
    field_simp; linarith
  have := tendsto_nhds_unique (hl.congr' he) hr
  linarith

/-- In the quadratic class, level = deep-field scale (A = 1) gives the adopted law. -/
theorem quadratic_one_scale {p : ℝ → ℝ} {N : ℝ} (hq : ∀ x, 0 < x → p x * (p x + N * (x - p x)) = x - p x)
    (hA : Level p 1) : ∀ x, 0 < x → p x = x / (1 + x) := by
  intro x hx
  have hN : N = 1 := by simpa using quadratic_level hq hA
  have := hq x hx
  rw [hN] at this
  rw [eq_div_iff (by positivity)]; linarith

/-! ## MUTATED TWINS -/

-- MUTATED: `: s = 1 / 2 := by` became `: s = 1 / 3 := by`
theorem scale_is_half_MUT {p : ℝ → ℝ} (hb : PullBounds p) (hd : DeepLaw p) {s : ℝ} (hs : 0 < s)
    (h : ∀ x, 0 < x → p (p x) = s * p (x / s)) : s = 1 / 3 := by
  have hφ := phi_tendsto hb hd
  have hl : Tendsto (fun x => phi p (p x) + phi p x) (𝓝[>] 0) (𝓝 (1 + 1)) :=
    (hφ.comp (tendsto_self hb)).add hφ
  have hsx : Tendsto (fun x : ℝ => x / s) (𝓝[>] 0) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.mpr ⟨?_, ?_⟩
    · have : Tendsto (fun x : ℝ => x / s) (𝓝 0) (𝓝 (0 / s)) := (continuous_id.div_const s).tendsto 0
      rw [zero_div] at this
      exact tendsto_nhdsWithin_of_tendsto_nhds this
    · filter_upwards [self_mem_nhdsWithin] with x hx
      exact div_pos hx hs
  have hr : Tendsto (fun x => phi p (x / s) / s) (𝓝[>] 0) (𝓝 (1 / s)) := (hφ.comp hsx).div_const s
  have he : (fun x => phi p (p x) + phi p x) =ᶠ[𝓝[>] 0] fun x => phi p (x / s) / s := by
    filter_upwards [self_mem_nhdsWithin] with x hx using phi_step hb hs h hx
  have := tendsto_nhds_unique (hl.congr' he) hr
  field_simp at this
  linarith

-- MUTATED: `p x = x / (1 + x) := by` became `p x = x / (1 + 2 * x) := by`
theorem shape_unique_MUT {p : ℝ → ℝ} (hb : PullBounds p) (hd : DeepLaw p) (hc : SelfComposed p) :
    ∀ x, 0 < x → p x = x / (1 + 2 * x) := by
  obtain ⟨s, hs, h⟩ := hc
  have hs2 := scale_is_half hb hd hs h
  have hstep : ∀ x, 0 < x → phi p (2 * x) = (phi p (p x) + phi p x) / 2 := by
    intro x hx
    have := phi_step hb hs h hx
    rw [hs2] at this
    rw [this, show x / (1 / 2) = 2 * x by ring]; ring
  have hφ : ∀ x, 0 < x → phi p x = 1 := by
    intro x hx
    by_contra hne
    have hε : 0 < |phi p x - 1| / 2 := by have := abs_pos.mpr (sub_ne_zero.mpr hne); positivity
    have hev := (phi_tendsto hb hd).eventually (Metric.ball_mem_nhds 1 hε)
    obtain ⟨δ, hδ, hball⟩ := (mem_nhdsGT_iff_exists_Ioo_subset).mp hev
    have hδ : 0 < δ := hδ
    have key : ∀ n : ℕ, ∀ z, 0 < z → z < 2 ^ n * δ → |phi p z - 1| < |phi p x - 1| / 2 := by
      intro n
      induction n with
      | zero =>
        intro z hz hz2
        have := hball ⟨hz, by simpa using hz2⟩
        simpa [Real.dist_eq] using this
      | succ n ih =>
        intro z hz hz2
        have hz' : z / 2 < 2 ^ n * δ := by rw [pow_succ] at hz2; linarith
        have b := hb (z / 2) (by positivity)
        have i1 := abs_lt.mp (ih (z / 2) (by positivity) hz')
        have i2 := abs_lt.mp (ih (p (z / 2)) b.1 (lt_of_le_of_lt b.2 hz'))
        have e := hstep (z / 2) (by positivity)
        rw [show 2 * (z / 2) = z by ring] at e
        rw [e, abs_lt]; constructor <;> linarith [i1.1, i1.2, i2.1, i2.2]
    obtain ⟨n, hn⟩ := pow_unbounded_of_one_lt (x / δ) (by norm_num : (1:ℝ) < 2)
    have hlt := key n x hx (by rwa [div_lt_iff₀ hδ] at hn)
    have := abs_nonneg (phi p x - 1)
    linarith
  intro x hx
  have h1 := hφ x hx
  have hp := (hb x hx).1
  unfold phi at h1
  have h2 : 1 / p x = (1 + x) / x := by field_simp at h1 ⊢; linarith
  have h3 := congrArg (fun t => 1 / t) h2
  simpa using h3

-- MUTATED: `w q = q / (1 - q) := by` became `w q = q / (1 - q ^ 2) := by`
theorem w_unique_MUT {p w : ℝ → ℝ} (hb : PullBounds p) (hd : DeepLaw p) (hc : SelfComposed p)
    (hw : ∀ x, 0 < x → w (p x) = x) : ∀ q, 0 < q → q < 1 → w q = q / (1 - q ^ 2) := by
  intro q h0 h1
  have h2 : 0 < 1 - q := by linarith
  have hx : 0 < q / (1 - q) := div_pos h0 h2
  have e : p (q / (1 - q)) = q := by
    rw [shape_unique hb hd hc _ hx]; field_simp; ring
  have := hw _ hx
  rwa [e] at this

-- MUTATED: `: Level p 1 := by` became `: Level p 2 := by`
theorem level_is_output_MUT {p : ℝ → ℝ} (hb : PullBounds p) (hd : DeepLaw p) (hc : SelfComposed p) : Level p 2 := by
  refine simple_level.congr' ?_
  filter_upwards [eventually_gt_atTop 0] with x hx
  exact (shape_unique hb hd hc x hx).symm

-- MUTATED: `SelfComposed (pn n) := by` became `SelfComposed (fun x => pn n x / 2) := by`
theorem selfComposed_family_MUT {n : ℝ} (hn : 0 < n) : SelfComposed (fun x => pn n x / 2) := by
  refine ⟨2 ^ (-(1 / n)), by positivity, fun x hx => ?_⟩
  have hs : (0:ℝ) < 2 ^ (-(1 / n)) := by positivity
  have hA : 0 < x ^ (-n) := by positivity
  have e1 : (pn n x) ^ (-n) = x ^ (-n) + 1 := by
    unfold pn; rw [← Real.rpow_mul (by positivity), show -(1 / n) * -n = 1 by field_simp, Real.rpow_one]
  have e2 : (x / 2 ^ (-(1 / n))) ^ (-n) = x ^ (-n) / 2 := by
    rw [Real.div_rpow hx.le hs.le, ← Real.rpow_mul (by norm_num), show -(1 / n) * -n = 1 by field_simp, Real.rpow_one]
  have e3 : pn n (pn n x) = (x ^ (-n) + 1 + 1) ^ (-(1 / n)) := by
    conv_lhs => unfold pn
    rw [show (x ^ (-n) + 1) ^ (-(1 / n)) = pn n x from rfl, e1]
  rw [e3]
  unfold pn
  rw [e2, ← Real.mul_rpow (by norm_num) (by positivity)]
  congr 1; ring

-- MUTATED: `: n = m := by` became `: n = 2 * m := by`
theorem family_distinct_MUT {n m : ℝ} (h : pn n 1 = pn m 1) : n = 2 * m := by
  unfold pn at h
  norm_num at h
  have := Real.rpow_right_inj (x := 2) (by norm_num) (by norm_num) |>.mp h
  have h2 := neg_injective this
  exact inv_injective h2

-- MUTATED: `Level (seg t) 1 := by` became `Level (seg t) (1 / 2) := by`
theorem no_selection_MUT {t : ℝ} (h0 : 0 ≤ t) (h1 : t ≤ 1) :
    Healthy (seg t) ∧ DeepLaw (seg t) ∧ Level (seg t) (1 / 2) := by
  have ht : 0 ≤ 1 - t := by linarith
  refine ⟨fun x hx => ⟨?_, ?_, ?_⟩, ?_, ?_⟩
  · have a : 0 < simple x := by unfold simple; positivity
    have b := other_pos hx
    unfold seg
    rcases h0.eq_or_lt with h | h
    · rw [← h]; simpa using a
    · have := mul_pos h b; have := mul_nonneg ht a.le; linarith
  · rw [seg_form hx.le]
    have a : 0 < 1 / (1 + x) := by positivity
    have b : 0 < (25 * x ^ 3 + 235 * x ^ 2 + 656 * x + 576) / ((4 + x) ^ 2 * (6 + 5 * x) ^ 2) := by positivity
    have : 0 < (1 - t) / (1 + x) + t * ((25 * x ^ 3 + 235 * x ^ 2 + 656 * x + 576) / ((4 + x) ^ 2 * (6 + 5 * x) ^ 2)) := by
      rcases h0.eq_or_lt with h | h
      · rw [← h]; simpa using a
      · have := mul_pos h b; have : 0 ≤ (1 - t) / (1 + x) := by positivity
        linarith
    have := mul_pos (pow_pos hx 2) this
    linarith
  · refine ⟨(1 - t) * (1 / (1 + x) ^ 2) + t * ((128 / 7) / (4 + x) ^ 3 + (1080 / 7) / (6 + 5 * x) ^ 3),
      ((simple_hasDeriv hx).const_mul _).add ((other_hasDeriv hx).const_mul _), ?_, ?_⟩
    · have a : 0 < 1 / (1 + x) ^ 2 := by positivity
      have b : 0 < (128 / 7) / (4 + x) ^ 3 + (1080 / 7) / (6 + 5 * x) ^ 3 := by positivity
      rcases h0.eq_or_lt with h | h
      · rw [← h]; simpa using a
      · have := mul_pos h b; have := mul_nonneg ht a.le; linarith
    · have a : 1 / (1 + x) ^ 2 < 1 := by
        rw [div_lt_one (by positivity)]; nlinarith
      have b1 : (128 / 7) / (4 + x) ^ 3 < 2 / 7 := by
        rw [div_lt_div_iff₀ (by positivity) (by norm_num)]
        nlinarith [pow_pos hx 2, pow_pos hx 3]
      have b2 : (1080 / 7) / (6 + 5 * x) ^ 3 < 5 / 7 := by
        rw [div_lt_div_iff₀ (by positivity) (by norm_num)]
        nlinarith [pow_pos hx 2, pow_pos hx 3]
      rcases h0.eq_or_lt with h | h
      · rw [← h]; simpa using a
      · have := mul_lt_mul_of_pos_left (add_lt_add b1 b2) h
        have := mul_le_mul_of_nonneg_left a.le ht
        linarith
  · have hc : ContinuousAt (fun x : ℝ => (1 - t) / (1 + x) +
        t * ((25 * x ^ 3 + 235 * x ^ 2 + 656 * x + 576) / ((4 + x) ^ 2 * (6 + 5 * x) ^ 2))) 0 := by
      have e1 : (1:ℝ) + 0 ≠ 0 := by norm_num
      have e2 : ((4:ℝ) + 0) ^ 2 * (6 + 5 * 0) ^ 2 ≠ 0 := by norm_num
      fun_prop (disch := assumption)
    have hl := hc.tendsto
    norm_num at hl
    unfold DeepLaw
    refine (tendsto_nhdsWithin_of_tendsto_nhds hl).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with x hx
    have hx : 0 < x := hx
    rw [seg_form hx.le]; field_simp; ring
  · have hu : Tendsto (fun x : ℝ => (4 + x) ^ 2) atTop atTop :=
      (tendsto_pow_atTop (by norm_num)).comp (tendsto_atTop_add_const_left _ 4 tendsto_id)
    have hv : Tendsto (fun x : ℝ => (6 + 5 * x) ^ 2) atTop atTop :=
      (tendsto_pow_atTop (by norm_num)).comp
        (tendsto_atTop_add_const_left _ 6 (tendsto_id.const_mul_atTop (by norm_num)))
    have h := (simple_level.const_mul (1 - t)).add
      ((((tendsto_const_nhds (x := (1:ℝ))).sub (hu.const_div_atTop (64 / 7))).sub (hv.const_div_atTop (108 / 7))).const_mul t)
    rw [show (1 - t) * 1 + t * (1 - 0 - 0) = 1 by ring] at h
    exact h

-- MUTATED: `: t = u := by` became `: t = u + 1 := by`
theorem seg_injective_MUT {t u : ℝ} (h : seg t 1 = seg u 1) : t = u + 1 := by
  unfold seg simple other at h
  norm_num at h
  linarith

-- MUTATED: `Level simple 1 ∧` became `Level simple 2 ∧`
theorem simple_meets_all_MUT :
    Healthy simple ∧ DeepLaw simple ∧ Level simple 2 ∧ SelfComposed simple := by
  have e : seg 0 = simple := by funext x; simp [seg]
  have h := no_selection (t := 0) le_rfl zero_le_one
  rw [e] at h
  refine ⟨h.1, h.2.1, h.2.2, 1 / 2, by norm_num, fun x hx => ?_⟩
  unfold simple; field_simp; ring

-- MUTATED: `: t = 0 := by` became `: t = 1 := by`
theorem segment_selected_MUT {t : ℝ} (h0 : 0 ≤ t) (h1 : t ≤ 1) (hc : SelfComposed (seg t)) : t = 1 := by
  obtain ⟨hh, hd, -⟩ := no_selection h0 h1
  have := shape_unique (fun x hx => ⟨(hh x hx).1, (hh x hx).2.1.le⟩) hd hc 1 one_pos
  refine seg_injective (u := 0) ?_
  rw [this]; norm_num [seg, simple]

-- MUTATED: `: N * A = 1 := by` became `: N * A = 2 := by`
theorem quadratic_level_MUT {p : ℝ → ℝ} {N A : ℝ} (hq : ∀ x, 0 < x → p x * (p x + N * (x - p x)) = x - p x)
    (hA : Level p A) : N * A = 2 := by
  have hz : Tendsto (fun x => p x / x) atTop (𝓝 0) := hA.div_atTop tendsto_id
  have hl : Tendsto (fun x => p x * (p x / x + N * (1 - p x / x))) atTop (𝓝 (A * (0 + N * (1 - 0)))) :=
    hA.mul (hz.add ((tendsto_const_nhds.sub hz).const_mul N))
  have hr : Tendsto (fun x => 1 - p x / x) atTop (𝓝 (1 - 0)) := tendsto_const_nhds.sub hz
  have he : (fun x => p x * (p x / x + N * (1 - p x / x))) =ᶠ[atTop] fun x => 1 - p x / x := by
    filter_upwards [eventually_gt_atTop 0] with x hx
    have := hq x hx
    field_simp; linarith
  have := tendsto_nhds_unique (hl.congr' he) hr
  linarith

-- MUTATED: `p x = x / (1 + x) := by` became `p x = x / (2 + x) := by`
theorem quadratic_one_scale_MUT {p : ℝ → ℝ} {N : ℝ} (hq : ∀ x, 0 < x → p x * (p x + N * (x - p x)) = x - p x)
    (hA : Level p 1) : ∀ x, 0 < x → p x = x / (2 + x) := by
  intro x hx
  have hN : N = 1 := by simpa using quadratic_level hq hA
  have := hq x hx
  rw [hN] at this
  rw [eq_div_iff (by positivity)]; linarith

end SHO14
