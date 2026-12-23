import Mathlib

/-!
# FALSE TWIN of SYN26.lean: every theorem below has one thing in its statement made false, the lemmas and proofs are left alone.
Every theorem must fail to compile. What follows is the text of the true file.

# SYN26, part 1: the statements S1 to S6 of the frozen page

`a` is a0. `D` is the flux of one clock (the pull of its own charge), `e = D / (1 - D/a)` its push, `s = D/a`, `y` the ordinary pull over a0.
`w s = -s - log (1 - s)` is the push's energy density in units a0^2/(4 pi G); in the same units the self-pull energy density is `s^2/2`.
Lean certifies that the conclusions follow from the premises, not that nature uses the equations.
The theorems do not use one another, only the lemmas, so that each one of the false twin is tested on its own.
-/

namespace SYN26False

open Real Filter Topology MeasureTheory

/-- the push's energy density as a function of its flux `s` -/
noncomputable def w (s : ℝ) : ℝ := -s - log (1 - s)

/-! ## lemmas -/

lemma w_zero : w 0 = 0 := by simp [w]

lemma w_deriv {s : ℝ} (h : s < 1) : HasDerivAt w (s / (1 - s)) s := by
  have h1 : 1 - s ≠ 0 := by linarith
  have p : HasDerivAt (fun x : ℝ => 1 - x) (-1) s := by simpa using (hasDerivAt_id s).const_sub 1
  refine ((hasDerivAt_id s).neg.sub (p.log h1)).congr_deriv ?_
  field_simp
  ring

lemma w_convex : StrictConvexOn ℝ (Set.Ico 0 1) w := by
  refine StrictMonoOn.strictConvexOn_of_deriv (convex_Ico 0 1)
    (fun x hx => (w_deriv hx.2).continuousAt.continuousWithinAt) ?_
  rw [interior_Ico]
  intro x hx y hy hxy
  rw [(w_deriv hx.2).deriv, (w_deriv hy.2).deriv,
    div_lt_div_iff₀ (by linarith [hx.2]) (by linarith [hy.2])]
  linarith

lemma w_gt {s : ℝ} (h0 : 0 < s) (h1 : s < 1) : s ^ 2 / 2 < w s := by
  have d : ∀ x : ℝ, x < 1 → HasDerivAt (fun s => w s - s ^ 2 / 2) (x / (1 - x) - x) x := by
    intro x hx
    have p : HasDerivAt (fun s : ℝ => s ^ 2 / 2) x x := by
      refine ((hasDerivAt_pow 2 x).div_const 2).congr_deriv ?_
      norm_num
    exact (w_deriv hx).sub p
  have m : StrictMonoOn (fun s => w s - s ^ 2 / 2) (Set.Ico 0 1) := by
    refine strictMonoOn_of_deriv_pos (convex_Ico 0 1)
      (fun x hx => (d x hx.2).continuousAt.continuousWithinAt) ?_
    intro x hx
    rw [interior_Ico] at hx
    have h2 : 0 < 1 - x := by linarith [hx.2]
    rw [(d x hx.2).deriv, sub_pos, lt_div_iff₀ h2]
    nlinarith [hx.1]
  have := m (Set.left_mem_Ico.2 one_pos) ⟨h0.le, h1⟩ h0
  simp only [w_zero] at this
  linarith

lemma w_ge {s : ℝ} (h0 : 0 ≤ s) (h1 : s < 1) : s ^ 2 / 2 ≤ w s := by
  rcases h0.eq_or_lt with h | h
  · rw [← h, w_zero]; norm_num
  · exact (w_gt h h1).le

/-- clocks at rest at one place: from the balance, how far `n s` is from `n - 1` -/
lemma rest_form {n y s : ℝ} (h1 : s < 1) (h : s / (1 - s) = y + n * s) :
    s * (n * s - (n - 1)) = y * (1 - s) := by
  have h2 : 1 - s ≠ 0 := by linarith
  rw [div_eq_iff h2] at h
  linear_combination h

lemma rest_low {n y s : ℝ} (hy : 0 < y) (h0 : 0 < s) (h1 : s < 1)
    (h : s / (1 - s) = y + n * s) : n - 1 < n * s := by
  have k := rest_form h1 h
  have : 0 < s * (n * s - (n - 1)) := by rw [k]; exact mul_pos hy (by linarith)
  linarith [(mul_pos_iff_of_pos_left h0).1 this]

lemma rest_high {n y s : ℝ} (hn : 2 ≤ n) (hy : 0 < y) (h0 : 0 < s) (h1 : s < 1)
    (h : s / (1 - s) = y + n * s) : n * s < (n - 1) + y := by
  have k := rest_form h1 h
  have l := rest_low hy h0 h1 h
  have hs : 1 - s < s := by nlinarith
  by_contra c
  push Not at c
  have : s * y ≤ s * (n * s - (n - 1)) := mul_le_mul_of_nonneg_left (by linarith) h0.le
  nlinarith

/-! ## S1 -/

theorem S1_push_at_least_pull_FALSE {a D : ℝ} (ha : 0 < a) (h0 : 0 ≤ D) (h1 : D < a) :
    D / (1 - D / a) < D := by
  have h2 : D / a < 1 := (div_lt_one ha).2 h1
  have h3 : 0 ≤ D / a := by positivity
  rw [le_div_iff₀ (by linarith)]
  nlinarith

theorem S1_strict_FALSE {a D : ℝ} (ha : 0 < a) (h0 : 0 < D) (h1 : D < a) :
    D / (1 - D / a) < D := by
  have h2 : D / a < 1 := (div_lt_one ha).2 h1
  have h3 : 0 < D / a := by positivity
  rw [lt_div_iff₀ (by linarith)]
  nlinarith

theorem S1_net_pull_FALSE {a gb D : ℝ} (ha : 0 < a) (h0 : 0 ≤ D) (h1 : D < a) :
    gb < gb + D - D / (1 - D / a) := by
  have h2 : D / a < 1 := (div_lt_one ha).2 h1
  have h3 : 0 ≤ D / a := by positivity
  have : D ≤ D / (1 - D / a) := by
    rw [le_div_iff₀ (by linarith)]
    nlinarith
  linarith

/-! ## S2 -/

theorem S2_flux_law_FALSE {G flux Q : ℝ} (hG : 0 < G) (hgauss : flux = 4 * π * G * Q) (h : flux = 0) :
    Q = 1 := by
  have : 4 * π * G ≠ 0 := by positivity
  exact (mul_eq_zero.1 (hgauss.symm.trans h)).resolve_left this

theorem S2_round_FALSE {G R : ℝ} {F ρ : ℝ → ℝ} (hG : 0 < G) (hR : 0 < R)
    (hF : ContinuousOn F (Set.Icc 0 R)) (hρ : ContinuousOn ρ (Set.Icc 0 R))
    (hpos : ∀ r ∈ Set.Icc 0 R, 0 ≤ ρ r)
    (heq : ∀ r ∈ Set.Ioo 0 R, HasDerivAt (fun x => x ^ 2 * F x) (4 * π * G * ρ r * r ^ 2) r)
    (hend : F 0 = 0) : ∀ r ∈ Set.Icc 0 R, ρ r = 0 := by
  have mono : MonotoneOn (fun x => x ^ 2 * F x) (Set.Icc 0 R) := by
    refine monotoneOn_of_deriv_nonneg (convex_Icc 0 R) (by fun_prop) ?_ ?_
    · intro x hx
      rw [interior_Icc] at hx
      exact (heq x hx).differentiableAt.differentiableWithinAt
    · intro x hx
      rw [interior_Icc] at hx
      rw [(heq x hx).deriv]
      have := hpos x (Set.Ioo_subset_Icc_self hx)
      have := pi_pos
      positivity
  have flat : ∀ x ∈ Set.Icc 0 R, x ^ 2 * F x = 0 := by
    intro x hx
    have l := mono (Set.left_mem_Icc.2 hR.le) hx hx.1
    have u := mono hx (Set.right_mem_Icc.2 hR.le) hx.2
    simp only [hend] at u
    norm_num at l u
    linarith
  have inside : Set.EqOn ρ 0 (Set.Ioo 0 R) := by
    intro x hx
    have e : (fun x => x ^ 2 * F x) =ᶠ[𝓝 x] fun _ => 0 := by
      filter_upwards [Ioo_mem_nhds hx.1 hx.2] with z hz using flat z (Set.Ioo_subset_Icc_self hz)
    have z := (heq x hx).unique ((hasDerivAt_const x (0 : ℝ)).congr_of_eventuallyEq e)
    have p : 4 * π * G ≠ 0 := by positivity
    have q : x ^ 2 ≠ 0 := pow_ne_zero 2 hx.1.ne'
    exact (mul_eq_zero.1 ((mul_eq_zero.1 z).resolve_right q)).resolve_left p
  have all := inside.of_subset_closure hρ continuousOn_const Set.Ioo_subset_Icc_self
    (by rw [closure_Ioo hR.ne])
  exact fun r hr => all hr

/-! ## S3 -/

theorem S3_rest_exists_FALSE {n : ℕ} {y : ℝ} (hy : 0 < y) :
    ∃ s : ℝ, 0 < s ∧ 1 < s ∧ s / (1 - s) = y + n * s := by
  have c : ContinuousOn (fun s : ℝ => (1 - s) * (y + n * s) - s) (Set.Icc 0 1) := by fun_prop
  obtain ⟨s, hs, h⟩ := intermediate_value_Ioo' zero_le_one c
    (show (0 : ℝ) ∈ Set.Ioo _ _ by constructor <;> norm_num [hy])
  refine ⟨s, hs.1, hs.2, ?_⟩
  have h2 : 1 - s ≠ 0 := by linarith [hs.2]
  rw [div_eq_iff h2]
  simp only at h
  linarith

theorem S3_share_FALSE {n : ℕ} {y s : ℝ} (hn : 2 ≤ n) (hy : 0 < y) (h0 : 0 < s) (h1 : s < 1)
    (h : s / (1 - s) = y + n * s) : s < 1 - 1 / (n : ℝ) := by
  have hn' : (0 : ℝ) < n := by positivity
  have := rest_low hy h0 h1 h
  rw [show 1 - 1 / (n : ℝ) = (n - 1) / n by field_simp, div_lt_iff₀ hn']
  linarith

theorem S3_extra_pull_FALSE {n : ℕ} {a y s : ℝ} (ha : 0 < a) (hy : 0 < y) (h0 : 0 < s)
    (h1 : s < 1) (h : s / (1 - s) = y + n * s) : n * s * a < (n - 1) * a := by
  exact mul_lt_mul_of_pos_right (rest_low hy h0 h1 h) ha

theorem S3_extra_pull_limit_FALSE {n : ℕ} {s : ℝ → ℝ} (hn : 2 ≤ n)
    (h : ∀ y, 0 < y → 0 < s y ∧ s y < 1 ∧ s y / (1 - s y) = y + n * s y) :
    Tendsto (fun y => n * s y) (𝓝[>] 0) (𝓝 0) := by
  have hn' : (2 : ℝ) ≤ n := by exact_mod_cast hn
  have u : Tendsto (fun y : ℝ => (n - 1 : ℝ) + y) (𝓝[>] 0) (𝓝 (n - 1)) := by
    have : Tendsto (fun y : ℝ => (n - 1 : ℝ) + y) (𝓝 0) (𝓝 (n - 1 + 0)) := by
      exact (by fun_prop : Continuous fun y : ℝ => (n - 1 : ℝ) + y).tendsto 0
    rw [add_zero] at this
    exact this.mono_left nhdsWithin_le_nhds
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' tendsto_const_nhds u ?_ ?_
  · filter_upwards [self_mem_nhdsWithin] with y hy
    obtain ⟨a, b, c⟩ := h y hy
    exact (rest_low hy a b c).le
  · filter_upwards [self_mem_nhdsWithin] with y hy
    obtain ⟨a, b, c⟩ := h y hy
    exact (rest_high hn' hy a b c).le

theorem S3_never_the_law_FALSE {n : ℕ} {y s g : ℝ} (hn : 2 ≤ n) (hy : 0 < y) (h0 : 0 < s) (h1 : s < 1)
    (h : s / (1 - s) = y + n * s) (hg : g = y + n * s) : g ^ 2 / (1 + g) = y := by
  have hn' : (2 : ℝ) ≤ n := by exact_mod_cast hn
  have l := rest_low hy h0 h1 h
  have g1 : y + 1 < g := by linarith
  intro c
  rw [div_eq_iff (by linarith)] at c
  nlinarith

theorem S3_one_clock_law_FALSE {y s g : ℝ} (h1 : s < 1) (h : s / (1 - s) = y + s) (hg : g = y + s) :
    g ^ 2 / (1 + g) = y + s := by
  have h2 : 1 - s ≠ 0 := by linarith
  have e : y = s / (1 - s) - s := by linarith
  have f : 1 + g = 1 / (1 - s) := by rw [hg, ← h]; field_simp; ring
  rw [f, hg, ← h, e]
  field_simp
  ring

theorem S3_foreign_charge_FALSE {y sa sb g : ℝ} (h1 : sa < 1) (h : sa / (1 - sa) = y + sb + sa)
    (hg : g = y + sb + sa) : g ^ 2 / (1 + g) = y := by
  have h2 : 1 - sa ≠ 0 := by linarith
  have e : y + sb = sa / (1 - sa) - sa := by linarith
  have f : 1 + g = 1 / (1 - sa) := by rw [hg, ← h]; field_simp; ring
  rw [f, hg, ← h, e]
  field_simp
  ring

theorem S3_equal_shares_FALSE {ι : Type*} [Fintype ι] {y : ℝ} {s : ι → ℝ} (h1 : ∀ i, s i < 1)
    (h : ∀ i, s i / (1 - s i) = y + ∑ j, s j) : ∀ i j, s i = s j + y := by
  intro i j
  have e := (h i).trans (h j).symm
  rw [div_eq_div_iff (by linarith [h1 i]) (by linarith [h1 j])] at e
  linarith

/-! ## S4 -/

theorem S4_joining_costs_FALSE {x y : ℝ} (hx : 0 < x) (hy : 0 < y) (h : x + y < 1) :
    w (x + y) < w x + w y := by
  have a : 0 < 1 - x := by linarith
  have b : 0 < 1 - y := by linarith
  have k : log (1 - (x + y)) < log ((1 - x) * (1 - y)) :=
    log_lt_log (by linarith) (by nlinarith [mul_pos hx hy])
  rw [log_mul a.ne' b.ne'] at k
  unfold w
  linarith

theorem S4_splitting_to_zero_FALSE (D : ℝ) :
    Tendsto (fun n : ℕ => (n : ℝ) * w (D / n)) atTop (𝓝 1) := by
  have k := (Real.tendsto_mul_log_one_add_div_atTop (-D)).comp tendsto_natCast_atTop_atTop
  have k' := (k.const_add D).neg
  rw [add_neg_cancel, neg_zero] at k'
  refine k'.congr' ?_
  filter_upwards [eventually_gt_atTop 0] with n hn
  have : (n : ℝ) ≠ 0 := by positivity
  simp only [Function.comp, w]
  rw [neg_div, ← sub_eq_add_neg]
  field_simp
  ring

theorem S4_splitting_pays_FALSE {D : ℝ} (h0 : 0 < D) (h1 : D < 1) {n m : ℕ} (hn : 1 ≤ n) (hnm : n < m) :
    n * w (D / n) < (m : ℝ) * w (D / m) := by
  have n0 : (1 : ℝ) ≤ n := by exact_mod_cast hn
  have nm : (n : ℝ) < m := by exact_mod_cast hnm
  have np : (0 : ℝ) < n := by linarith
  have mp : (0 : ℝ) < m := by linarith
  have p : 0 < D / n := by positivity
  have q : D / n < 1 := by rw [div_lt_one np]; linarith
  have a0 : (0 : ℝ) < n / m := by positivity
  have b0 : (0 : ℝ) < 1 - n / m := by rw [sub_pos, div_lt_one mp]; exact nm
  have k := w_convex.2 (Set.mem_Ico.2 ⟨p.le, q⟩) (Set.mem_Ico.2 ⟨le_rfl, one_pos⟩) p.ne' a0 b0 (by ring)
  simp only [smul_eq_mul, mul_zero, add_zero, w_zero] at k
  rw [show (n : ℝ) / m * (D / n) = D / m by field_simp] at k
  calc (m : ℝ) * w (D / m) < m * (n / m * w (D / n)) := mul_lt_mul_of_pos_left k mp
    _ = n * w (D / n) := by field_simp

/-- any shape, cut into `k` pieces of space: `z i` is the charge in piece `i`, `U` the energy.
Smoothness and the sign of the second partial derivatives are asked only on the box from 0 to `x + y`. -/
theorem S4_any_shape_FALSE {k : ℕ} {U : (Fin k → ℝ) → ℝ} {x y : Fin k → ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hU : ∀ z ∈ Set.Icc 0 (x + y), ContDiffAt ℝ 2 U z)
    (hpp : ∀ z ∈ Set.Icc 0 (x + y), ∀ i j,
      0 ≤ fderiv ℝ (fderiv ℝ U) z (Pi.single i 1) (Pi.single j 1))
    (h0 : U 0 = 0) : U (x + y) ≤ U x + U y := by
  have box : ∀ s ∈ Set.Icc (0 : ℝ) 1, ∀ t ∈ Set.Icc (0 : ℝ) 1, s • x + t • y ∈ Set.Icc 0 (x + y) := by
    intro s hs t ht
    constructor <;> intro i
    · have := hx i; have := hy i; have := hs.1; have := ht.1
      simp only [Pi.zero_apply, Pi.add_apply, Pi.smul_apply, smul_eq_mul] at *
      positivity
    · have a := mul_le_mul_of_nonneg_right hs.2 (hx i)
      have b := mul_le_mul_of_nonneg_right ht.2 (hy i)
      simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul] at *
      linarith
  have cross : ∀ z ∈ Set.Icc 0 (x + y), 0 ≤ fderiv ℝ (fderiv ℝ U) z x y := by
    intro z hz
    have ex : x = ∑ i, x i • (Pi.single i 1 : Fin k → ℝ) := pi_eq_sum_univ' x
    have ey : y = ∑ i, y i • (Pi.single i 1 : Fin k → ℝ) := pi_eq_sum_univ' y
    rw [ex, ey]
    simp only [map_sum, map_smul, _root_.sum_apply, _root_.smul_apply, smul_eq_mul]
    exact Finset.sum_nonneg fun i _ => mul_nonneg (hy i)
      (Finset.sum_nonneg fun j _ => mul_nonneg (hx j) (hpp z hz _ _))
  have dU : ∀ z ∈ Set.Icc 0 (x + y), HasFDerivAt U (fderiv ℝ U z) z := fun z hz =>
    ((hU z hz).differentiableAt (by norm_num)).hasFDerivAt
  have ddU : ∀ z ∈ Set.Icc 0 (x + y), HasFDerivAt (fderiv ℝ U) (fderiv ℝ (fderiv ℝ U) z) z := fun z hz =>
    (((hU z hz).fderiv_right (m := 1) (by norm_num)).differentiableAt (by norm_num)).hasFDerivAt
  -- the slope along `y` grows when `x` is added
  have slope : ∀ t ∈ Set.Icc (0 : ℝ) 1, fderiv ℝ U (t • y) y ≤ fderiv ℝ U (x + t • y) y := by
    intro t ht
    have d : ∀ s ∈ Set.Icc (0 : ℝ) 1, HasDerivAt (fun s : ℝ => fderiv ℝ U (s • x + t • y) y)
        (fderiv ℝ (fderiv ℝ U) (s • x + t • y) x y) s := by
      intro s hs
      have l : HasDerivAt (fun s : ℝ => s • x + t • y) x s := by
        simpa using ((hasDerivAt_id s).smul_const x).add_const (t • y)
      have c := (ddU _ (box s hs t ht)).comp_hasDerivAt s l
      simpa using c.clm_apply (hasDerivAt_const s y)
    have m : MonotoneOn (fun s : ℝ => fderiv ℝ U (s • x + t • y) y) (Set.Icc 0 1) := by
      refine monotoneOn_of_deriv_nonneg (convex_Icc 0 1)
        (fun s hs => (d s hs).continuousAt.continuousWithinAt) ?_ ?_
      · intro s hs
        exact (d s (interior_subset hs)).differentiableAt.differentiableWithinAt
      · intro s hs
        rw [(d s (interior_subset hs)).deriv]
        exact cross _ (box s (interior_subset hs) t ht)
    simpa using m (Set.left_mem_Icc.2 zero_le_one) (Set.right_mem_Icc.2 zero_le_one) zero_le_one
  have d : ∀ t ∈ Set.Icc (0 : ℝ) 1, HasDerivAt (fun t : ℝ => U (x + t • y) - U (t • y))
      (fderiv ℝ U (x + t • y) y - fderiv ℝ U (t • y) y) t := by
    intro t ht
    have l : HasDerivAt (fun t : ℝ => t • y) y t := by
      simpa using (hasDerivAt_id t).smul_const y
    have b1 : x + t • y ∈ Set.Icc 0 (x + y) := by simpa using box 1 (by simp) t ht
    have b0 : t • y ∈ Set.Icc 0 (x + y) := by simpa using box 0 (by simp) t ht
    exact ((dU _ b1).comp_hasDerivAt t (l.const_add x)).sub ((dU _ b0).comp_hasDerivAt t l)
  have m : MonotoneOn (fun t : ℝ => U (x + t • y) - U (t • y)) (Set.Icc 0 1) := by
    refine monotoneOn_of_deriv_nonneg (convex_Icc 0 1)
      (fun t ht => (d t ht).continuousAt.continuousWithinAt) ?_ ?_
    · intro t ht
      exact (d t (interior_subset ht)).differentiableAt.differentiableWithinAt
    · intro t ht
      rw [(d t (interior_subset ht)).deriv]
      exact sub_nonneg.2 (slope t (interior_subset ht))
  have := m (Set.left_mem_Icc.2 zero_le_one) (Set.right_mem_Icc.2 zero_le_one) zero_le_one
  simp only [zero_smul, one_smul, add_zero, h0, sub_zero] at this
  linarith

/-! ## S5 -/

theorem S5_push_over_self_pull_FALSE {s : ℝ} (h0 : 0 < s) (h1 : s < 1) : w s < s ^ 2 / 2 := by
  exact w_gt h0 h1

/-- `A = |W|` the self-pull energy, `U` the push energy, both summed over space; `T` the heat -/
theorem S5_heat_cannot_pay_FALSE {α : Type*} [MeasurableSpace α] {μ : Measure α} {s : α → ℝ} {T U A : ℝ}
    (hs : ∀ p, 0 ≤ s p ∧ s p < 1) (iA : Integrable (fun p => s p ^ 2 / 2) μ)
    (iU : Integrable (fun p => w (s p)) μ) (hA : A = ∫ p, s p ^ 2 / 2 ∂μ) (hU : U = ∫ p, w (s p) ∂μ)
    (hpos : 0 < A) (hvirial : T = A / 2) : U < T := by
  have : A ≤ U := by
    rw [hA, hU]
    exact integral_mono iA iU fun p => w_ge (hs p).1 (hs p).2
  linarith

/-- the same with ordinary matter in the halo: its pull adds `B` to the virial sum -/
theorem S5_with_ordinary_matter_FALSE {T U A B : ℝ} (hAU : A ≤ U) (hB : B < A) (hvirial : T = (A + B) / 2) :
    U < T := by
  linarith

/-! ## S6 -/

theorem S6_gain_below_cost_FALSE {G Mb Q r rta gain cost : ℝ} (hG : 0 < G) (hM : 0 < Mb) (hQ : 0 < Q)
    (hr : 0 < r) (ht : 0 < rta) (hgain : gain = G * (Mb + Q) * (1 / r - 1 / rta))
    (hcost : G * Q / r ≤ cost) (h : rta < (1 + Q / Mb) * r) : cost < gain := by
  refine lt_of_lt_of_le ?_ hcost
  have h' : rta * Mb < (Mb + Q) * r := by
    have := mul_lt_mul_of_pos_right h hM
    rwa [show (1 + Q / Mb) * r * Mb = (Mb + Q) * r by field_simp] at this
  have e : G * Q / r - gain = G * ((Mb + Q) * r - rta * Mb) / (r * rta) := by
    rw [hgain]; field_simp; ring
  have : 0 < G * ((Mb + Q) * r - rta * Mb) / (r * rta) :=
    div_pos (mul_pos hG (by linarith)) (by positivity)
  linarith

theorem S6_line_is_sharp_FALSE {G Mb Q r rta : ℝ} (hG : 0 < G) (hM : 0 < Mb)
    (hr : 0 < r) (ht : 0 < rta) :
    G * (Mb + Q) * (1 / r - 1 / rta) < G * Q / r ↔ (1 + Q / Mb) * r < rta := by
  have e : G * Q / r - G * (Mb + Q) * (1 / r - 1 / rta)
      = G * Mb / (r * rta) * ((1 + Q / Mb) * r - rta) := by
    field_simp; ring
  have p : 0 < G * Mb / (r * rta) := by positivity
  rw [← sub_pos, e, mul_pos_iff_of_pos_left p, sub_pos]

end SYN26False

#print axioms SYN26False.S1_push_at_least_pull_FALSE
#print axioms SYN26False.S1_strict_FALSE
#print axioms SYN26False.S1_net_pull_FALSE
#print axioms SYN26False.S2_flux_law_FALSE
#print axioms SYN26False.S2_round_FALSE
#print axioms SYN26False.S3_rest_exists_FALSE
#print axioms SYN26False.S3_share_FALSE
#print axioms SYN26False.S3_extra_pull_FALSE
#print axioms SYN26False.S3_extra_pull_limit_FALSE
#print axioms SYN26False.S3_never_the_law_FALSE
#print axioms SYN26False.S3_one_clock_law_FALSE
#print axioms SYN26False.S3_foreign_charge_FALSE
#print axioms SYN26False.S3_equal_shares_FALSE
#print axioms SYN26False.S4_joining_costs_FALSE
#print axioms SYN26False.S4_splitting_to_zero_FALSE
#print axioms SYN26False.S4_splitting_pays_FALSE
#print axioms SYN26False.S4_any_shape_FALSE
#print axioms SYN26False.S5_push_over_self_pull_FALSE
#print axioms SYN26False.S5_heat_cannot_pay_FALSE
#print axioms SYN26False.S5_with_ordinary_matter_FALSE
#print axioms SYN26False.S6_gain_below_cost_FALSE
#print axioms SYN26False.S6_line_is_sharp_FALSE
