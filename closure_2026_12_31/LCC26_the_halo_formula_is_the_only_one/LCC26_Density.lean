import LCC26_NoDemandToSpare

/-!
# LCC26, part 5b: a test that also reads the density at the place

`a_fourth_number_breaks_it` shows that on single even balls a test that reads the density as a fourth number
can meet all demands and not be the rule. Here the door is shut again: if (A) is asked of halos made of TWO
even balls, one inside the other, such a test is the rule too. A larger class in (A) pays for a test that
may read more.

Lean checks mathematics, not nature. LCC26; information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC26
noncomputable section
open Set Filter Topology
open scoped NNReal Gradient

/-- Two round bodies about the same middle: again round. -/
theorem Round.add {w f w' f' : ℝ → ℝ} (h : Round w f) (h' : Round w' f') :
    Round (fun r => w r + w' r) (fun r => f r + f' r) where
  slope r := (h.slope r).add (h'.slope r)
  even r := by simp only [h.even, h'.even]
  lip := by
    obtain ⟨K, hK⟩ := h.lip
    obtain ⟨K', hK'⟩ := h'.lip
    exact ⟨K + K', hK.add hK'⟩
  bdd := by
    obtain ⟨B, hB⟩ := h.bdd
    obtain ⟨B', hB'⟩ := h'.bdd
    exact ⟨B + B', fun r => (abs_add_le _ _).trans (add_le_add (hB r) (hB' r))⟩

/-- `density` is the source of the even ball's pull: `(r² f)' = 4 π G ρ r²`, inside and outside. -/
theorem density_is_the_source {μ R r : ℝ} (hr : 0 < r) (hrR : r ≠ R) :
    HasDerivAt (fun y => y ^ 2 * ballF μ R y) ((if r ≤ R then 3 * μ / R ^ 3 else 0) * r ^ 2) r := by
  rcases lt_or_gt_of_ne hrR with h | h
  · rw [ite_eq_left h.le]
    have h1 : HasDerivAt (fun y : ℝ => μ / R ^ 3 * y ^ 3) (3 * μ / R ^ 3 * r ^ 2) r := by
      refine ((hasDerivAt_pow 3 r).const_mul (μ / R ^ 3)).congr_deriv ?_
      norm_num; ring
    refine h1.congr_of_eventuallyEq ?_
    filter_upwards [Ioo_mem_nhds hr h] with y hy
    rw [ballF_in (by rw [abs_of_pos hy.1]; exact hy.2.le)]; ring
  · rw [ite_eq_right (not_le.mpr h), zero_mul]
    refine (hasDerivAt_const r μ).congr_of_eventuallyEq ?_
    filter_upwards [lt_mem_nhds hr, lt_mem_nhds h] with y hy hy'
    rw [ballF_out hy hy'.le]; field_simp

/-- A test that reads four numbers at the place: speed, depth, pull, and the density (as `4 π G ρ`). -/
abbrev TestWithDensity := ℝ → ℝ → ℝ → ℝ → Prop

/-- What it says of a bit at `x` with velocity `v` in a halo of two even balls, `μ, R` inside `μ', R'`. -/
def TestWithDensity.says (T : TestWithDensity) (μ R μ' R' : ℝ) (x v : Space) : Prop :=
  T ‖v‖ (evenBall μ R x + evenBall μ' R' x) ‖∇ (fun y => evenBall μ R y + evenBall μ' R' y) x‖
    (density μ R x + density μ' R' x)

/-- Demand (A) for such tests: halos of two even balls, one inside the other (the outer one may be nil);
bits that fall straight through the middle. -/
def SameWithDensity (T : TestWithDensity) : Prop :=
  ∀ μ R μ' R' : ℝ, 0 < μ → 0 < R → 0 ≤ μ' → R ≤ R' → ∀ x v : ℝ → Space,
    Motion (fun y => evenBall μ R y + evenBall μ' R' y) x v → (∃ n : Space, ∀ t, ∃ a : ℝ, x t = a • n) →
    ∀ t t' : ℝ, T.says μ R μ' R' (x t) (v t) ↔ T.says μ R μ' R' (x t') (v t')

/-- The density on a line through the middle. -/
private def lineD (μ R r : ℝ) : ℝ := if r ≤ R then 3 * μ / R ^ 3 else 0

/-- The link, for a test that reads the density too. -/
private lemma link_with_density {T : TestWithDensity} (hA : SameWithDensity T) {μ R μ' R' r s : ℝ}
    (hμ : 0 < μ) (hR : 0 < R) (hμ' : 0 ≤ μ') (hRR : R ≤ R') (hr : 0 < r) (hs : 0 ≤ s) :
    T s (ballW μ R r + ballW μ' R' r) (ballF μ R r + ballF μ' R' r) (lineD μ R r + lineD μ' R' r) ↔
    T (√(s ^ 2 + 2 * (ballW μ R r + ballW μ' R' r - (ballW μ R 0 + ballW μ' R' 0))))
      (ballW μ R 0 + ballW μ' R' 0) 0 (3 * μ / R ^ 3 + 3 * μ' / R' ^ 3) := by
  have hR' : 0 < R' := hR.trans_le hRR
  have h := (ball_halo hμ hR).toRound.add (ball_round hμ' hR')
  have hpull : ∀ y, 0 < y → 0 < ballF μ R y + ballF μ' R' y := by
    intro y hy
    have h1 := (ball_halo hμ hR).pulls y hy
    have h2 : 0 ≤ ballF μ' R' y := by
      unfold ballF
      have : 0 < max |y| R' := lt_max_of_lt_right hR'
      positivity
    linarith
  obtain ⟨n, x, v, t, hn, hm, hline, h0, h1, ht, hv⟩ := h.fall_to_middle (E := Space) hr hs
    (fun y hy _ => hpull y hy)
  have key := hA μ R μ' R' hμ hR hμ' hRR x v hm ⟨n, hline⟩ 0 t
  have hx0 : ‖x 0‖ = r := by rw [h0, norm_smul, hn, mul_one, Real.norm_eq_abs, abs_of_pos hr]
  have hv0 : ‖v 0‖ = s := by rw [h1, norm_smul, hn, mul_one, norm_neg, Real.norm_eq_abs, abs_of_nonneg hs]
  have hxt : ‖x t‖ = 0 := by rw [ht, norm_zero]
  have hg : ∀ y : Space, ‖∇ (fun y => evenBall μ R y + evenBall μ' R' y) y‖ =
      |ballF μ R ‖y‖ + ballF μ' R' ‖y‖| := fun y => h.norm_pull y
  have hW : ∀ y : Space, evenBall μ R y + evenBall μ' R' y = ballW μ R ‖y‖ + ballW μ' R' ‖y‖ := fun _ => rfl
  unfold TestWithDensity.says at key
  rw [hg, hg, hW, hW, hx0, hv0, hxt, hv, abs_of_pos (hpull r hr), (ball_halo hμ hR).pull_middle,
    (ball_round hμ' hR').pull_middle, add_zero, abs_zero] at key
  have d0 : density μ R (x 0) + density μ' R' (x 0) = lineD μ R r + lineD μ' R' r := by
    unfold density lineD; rw [hx0]
  have dt : density μ R (x t) + density μ' R' (x t) = 3 * μ / R ^ 3 + 3 * μ' / R' ^ 3 := by
    unfold density; rw [hxt, ite_eq_left hR.le, ite_eq_left hR'.le]
  rw [d0, dt] at key
  exact key

/-- A halo of two even balls with a given middle (depth `c`, density `d0`) and, at some place `r`, the given
depth `W`, pull `g` and density `d`. -/
private def Fits (c d0 W g d : ℝ) : Prop := ∃ μ R μ' R' r : ℝ, 0 < μ ∧ 0 < R ∧ 0 ≤ μ' ∧ R ≤ R' ∧ 0 < r ∧
  ballW μ R r + ballW μ' R' r = W ∧ ballF μ R r + ballF μ' R' r = g ∧ lineD μ R r + lineD μ' R' r = d ∧
  ballW μ R 0 + ballW μ' R' 0 = c ∧ 3 * μ / R ^ 3 + 3 * μ' / R' ^ 3 = d0

private lemma ballW_middle {μ R : ℝ} (hR : 0 < R) : ballW μ R 0 = -(3 / 2) * (μ / R) := by
  rw [ballW_in (by rw [abs_zero]; exact hR.le)]; field_simp; ring

/-- Outside all matter: one ball of half the distance and a small dense one in it. -/
private lemma fits_outside {c W g : ℝ} (hW : W < 0) (hg : 0 < g) (hc : c < 3 * W) :
    ∃ D, ∀ d0, D ≤ d0 → Fits c d0 W g 0 := by
  obtain ⟨r, hr⟩ : ∃ r, r = -W / g := ⟨_, rfl⟩
  have hr0 : 0 < r := by rw [hr]; exact div_pos (by linarith) hg
  have hWr : W = -(g * r) := by rw [hr]; field_simp
  obtain ⟨m, hm⟩ : ∃ m, m = g * r ^ 2 := ⟨_, rfl⟩
  have hm0 : 0 < m := by rw [hm]; positivity
  obtain ⟨k, hk⟩ : ∃ k, k = 2 * c / (3 * W) := ⟨_, rfl⟩
  have hk2 : 2 < k := by rw [hk, lt_div_iff_of_neg (by linarith)]; linarith
  have hck : c = 3 / 2 * W * k := by
    have := hW.ne
    rw [hk]; field_simp
  refine ⟨3 * m / r ^ 3 * (8 + (k - 2) * ((k + 1) ^ 2 + 3)), fun d0 hd0 => ?_⟩
  obtain ⟨q, hq⟩ : ∃ q, q = (d0 * r ^ 3 / (3 * m) - 8) / (k - 2) := ⟨_, rfl⟩
  have hq1 : (k + 1) ^ 2 + 3 ≤ q := by
    rw [hq, le_div_iff₀ (by linarith)]
    have : 3 * m / r ^ 3 * (8 + (k - 2) * ((k + 1) ^ 2 + 3)) * (r ^ 3 / (3 * m)) ≤ d0 * (r ^ 3 / (3 * m)) :=
      mul_le_mul_of_nonneg_right hd0 (by positivity)
    have e : 3 * m / r ^ 3 * (8 + (k - 2) * ((k + 1) ^ 2 + 3)) * (r ^ 3 / (3 * m)) =
        8 + (k - 2) * ((k + 1) ^ 2 + 3) := by field_simp
    rw [e] at this
    have e2 : d0 * r ^ 3 / (3 * m) = d0 * (r ^ 3 / (3 * m)) := by ring
    rw [e2]; linarith
  obtain ⟨p, hp⟩ : ∃ p, p = √(q - 3) - 1 := ⟨_, rfl⟩
  have hs : √(q - 3) ^ 2 = q - 3 := Real.sq_sqrt (by nlinarith [sq_nonneg (k + 1)])
  have hpk : k ≤ p := by
    have : k + 1 ≤ √(q - 3) := Real.le_sqrt_of_sq_le (by linarith)
    rw [hp]; linarith
  have hpq : p ^ 2 + 2 * p + 4 = q := by rw [hp]; linear_combination hs
  have hp2 : 0 < p - 2 := by linarith
  have hp0 : 0 < p := by linarith
  obtain ⟨y, hy⟩ : ∃ y, y = (k - 2) / (p - 2) := ⟨_, rfl⟩
  have hy0 : 0 < y := by rw [hy]; exact div_pos (by linarith) hp2
  have hy1 : y ≤ 1 := by rw [hy]; exact (div_le_one hp2).mpr (by linarith)
  have hyp : y * (p - 2) = k - 2 := by rw [hy]; field_simp
  have hRr : r / p < r := by rw [div_lt_iff₀ hp0]; nlinarith
  have hmid : d0 = 3 * m / r ^ 3 * (y * p ^ 3 + 8 * (1 - y)) := by
    have h1 : d0 * r ^ 3 / (3 * m) = 8 + q * (k - 2) := by
      rw [hq, div_mul_cancel₀ _ (by linarith : k - 2 ≠ 0)]; ring
    have h2 : y * p ^ 3 + 8 * (1 - y) = 8 + q * (k - 2) := by
      rw [← hpq]; linear_combination (p ^ 2 + 2 * p + 4) * hyp
    rw [h2, ← h1]; field_simp
  refine ⟨y * m, r / p, (1 - y) * m, r / 2, r, by positivity, by positivity,
    mul_nonneg (by linarith) hm0.le, ?_, hr0, ?_, ?_, ?_, ?_, ?_⟩
  · exact div_le_div_of_nonneg_left hr0.le two_pos (by linarith)
  · rw [ballW_out (by positivity) (by rw [abs_of_pos hr0]; exact hRr.le),
      ballW_out (by positivity) (by rw [abs_of_pos hr0]; linarith), abs_of_pos hr0, hWr, hm]
    field_simp; ring
  · rw [ballF_out hr0 hRr.le, ballF_out hr0 (by linarith), hm]
    field_simp; ring
  · unfold lineD
    rw [ite_eq_right (not_le.mpr hRr), ite_eq_right (by linarith), add_zero]
  · rw [ballW_middle (by positivity), ballW_middle (by positivity), hck, hWr, hm]
    have h1 : y * p + 2 * (1 - y) = k := by linear_combination hyp
    have e1 : y * (g * r ^ 2) / (r / p) = g * r * (y * p) := by field_simp
    have e2 : (1 - y) * (g * r ^ 2) / (r / 2) = g * r * (2 * (1 - y)) := by field_simp
    rw [e1, e2]
    linear_combination (-(3 / 2) * (g * r)) * h1
  · rw [hmid]
    have e1 : 3 * (y * m) / (r / p) ^ 3 = 3 * m / r ^ 3 * (y * p ^ 3) := by field_simp
    have e2 : 3 * ((1 - y) * m) / (r / 2) ^ 3 = 3 * m / r ^ 3 * (8 * (1 - y)) := by field_simp; norm_num
    rw [e1, e2]; ring

/-- Inside matter of density `d`: an even ball that reaches farther out, and a small dense one in it. -/
private lemma fits_inside {c W g d : ℝ} (hW : W < 0) (hg : 0 < g) (hd : 0 < d) (hc : c < 3 * W) :
    ∃ D, ∀ d0, D ≤ d0 → Fits c d0 W g d := by
  set r1 := min (-W / g) (g / d) with hr1
  have hr10 : 0 < r1 := lt_min (div_pos (by linarith) hg) (div_pos hg hd)
  -- for every place r up to r1: what the dense ball has to be
  set a : ℝ → ℝ := fun r => W - c + g * r - d * r ^ 2 / 2 with ha
  set b : ℝ → ℝ := fun r => (g - d * r / 3) * r ^ 2 with hb
  have facts : ∀ r, 0 < r → r ≤ r1 → g * r ≤ -W ∧ d * r ≤ g ∧ -(2 * W) < a r ∧ 0 < b r := by
    intro r h0 h1
    have h2 : g * r ≤ -W := by
      have := (le_div_iff₀ hg).mp (h1.trans (min_le_left _ _)); linarith
    have h3 : d * r ≤ g := by
      have := (le_div_iff₀ hd).mp (h1.trans (min_le_right _ _)); linarith
    refine ⟨h2, h3, ?_, ?_⟩
    · show -(2 * W) < W - c + g * r - d * r ^ 2 / 2
      nlinarith
    · show 0 < (g - d * r / 3) * r ^ 2
      have : 0 < g - d * r / 3 := by linarith
      positivity
  set F : ℝ → ℝ := fun r => 8 / 9 * a r ^ 3 / b r ^ 2 with hF
  refine ⟨d + F r1, fun d0 hd0 => ?_⟩
  -- near the middle F is as large as one likes
  obtain ⟨ε, hε0, hε1, hεF⟩ : ∃ ε, 0 < ε ∧ ε ≤ r1 ∧ d0 - d ≤ F ε := by
    set k := 8 / 9 * (-(2 * W)) ^ 3 / (g ^ 2 * (|d0 - d| + 1)) with hk
    have hW2 : 0 < -(2 * W) := by linarith
    have hk0 : 0 < k := by positivity
    have hε0 : 0 < min r1 (min 1 k) := lt_min hr10 (lt_min one_pos hk0)
    refine ⟨min r1 (min 1 k), hε0, min_le_left _ _, ?_⟩
    set ε := min r1 (min 1 k)
    have h1 : ε ≤ 1 := (min_le_right _ _).trans (min_le_left _ _)
    have h2 : ε ≤ k := (min_le_right _ _).trans (min_le_right _ _)
    obtain ⟨f1, f2, f3, f4⟩ := facts ε hε0 (min_le_left _ _)
    have h3 : b ε ^ 2 ≤ g ^ 2 * ε := by
      have h4 : b ε ≤ g * ε ^ 2 := by
        show (g - d * ε / 3) * ε ^ 2 ≤ g * ε ^ 2
        have : 0 ≤ d * ε / 3 := by positivity
        exact mul_le_mul_of_nonneg_right (by linarith) (sq_nonneg _)
      have h5 : ε ^ 4 ≤ ε := by
        calc ε ^ 4 = ε * ε ^ 3 := by ring
          _ ≤ ε * 1 := mul_le_mul_of_nonneg_left (pow_le_one₀ hε0.le h1) hε0.le
          _ = ε := mul_one _
      calc b ε ^ 2 ≤ (g * ε ^ 2) ^ 2 := pow_le_pow_left₀ f4.le h4 2
        _ = g ^ 2 * ε ^ 4 := by ring
        _ ≤ g ^ 2 * ε := mul_le_mul_of_nonneg_left h5 (sq_nonneg _)
    have h6 : g ^ 2 * ε * (|d0 - d| + 1) ≤ 8 / 9 * (-(2 * W)) ^ 3 := by
      have := mul_le_mul_of_nonneg_left h2 (show 0 ≤ g ^ 2 * (|d0 - d| + 1) by positivity)
      have e : g ^ 2 * (|d0 - d| + 1) * k = 8 / 9 * (-(2 * W)) ^ 3 := by rw [hk]; field_simp
      rw [e] at this
      linarith
    have h7 : (-(2 * W)) ^ 3 ≤ a ε ^ 3 := pow_le_pow_left₀ hW2.le f3.le 3
    show d0 - d ≤ 8 / 9 * a ε ^ 3 / b ε ^ 2
    rw [le_div_iff₀ (by positivity)]
    have h8 : d0 - d ≤ |d0 - d| + 1 := (le_abs_self _).trans (by linarith)
    have h9 : 0 < |d0 - d| + 1 := by positivity
    calc (d0 - d) * b ε ^ 2 ≤ (|d0 - d| + 1) * b ε ^ 2 := mul_le_mul_of_nonneg_right h8 (sq_nonneg _)
      _ ≤ (|d0 - d| + 1) * (g ^ 2 * ε) := mul_le_mul_of_nonneg_left h3 h9.le
      _ = g ^ 2 * ε * (|d0 - d| + 1) := by ring
      _ ≤ 8 / 9 * (-(2 * W)) ^ 3 := h6
      _ ≤ 8 / 9 * a ε ^ 3 := by linarith
  have hcont : ContinuousOn F (Icc ε r1) := by
    have c1 : Continuous a := by rw [ha]; fun_prop
    have c2 : Continuous b := by rw [hb]; fun_prop
    refine ((continuous_const.mul (c1.pow 3)).continuousOn).div (c2.pow 2).continuousOn fun r hr => ?_
    exact (pow_pos (facts r (hε0.trans_le hr.1) hr.2).2.2.2 2).ne'
  obtain ⟨r, hr, hFr⟩ := intermediate_value_Icc' hε1 hcont (show d0 - d ∈ Icc (F r1) (F ε) from
    ⟨by linarith, hεF⟩)
  have hr0 : 0 < r := hε0.trans_le hr.1
  obtain ⟨f1, f2, f3, f4⟩ := facts r hr0 hr.2
  have ha0 : 0 < a r := by linarith
  -- the outer ball
  set N := 2 / d * (-W - g * r + d * r ^ 2 / 2) with hN
  have hNr : r ^ 2 ≤ N := by
    have e : N = r ^ 2 + 2 / d * (-W - g * r) := by rw [hN]; field_simp; ring
    rw [e]
    have : 0 ≤ 2 / d * (-W - g * r) := mul_nonneg (by positivity) (by linarith)
    linarith
  have hN0 : 0 < N := (by positivity : 0 < r ^ 2).trans_le hNr
  have hS : √N ^ 2 = N := Real.sq_sqrt hN0.le
  have hS0 : 0 < √N := Real.sqrt_pos.mpr hN0
  have hrS : r ≤ √N := Real.le_sqrt_of_sq_le hNr
  -- the inner ball
  have hRr : 3 / 2 * (b r / a r) < r := by
    rw [← mul_div_assoc, div_lt_iff₀ ha0]
    have h1 : b r ≤ g * r * r := by
      show (g - d * r / 3) * r ^ 2 ≤ g * r * r
      nlinarith [mul_pos hd (pow_pos hr0 3)]
    nlinarith
  have hR0 : 0 < 3 / 2 * (b r / a r) := by positivity
  have hdN : d * N = 2 * (-W - g * r + d * r ^ 2 / 2) := by rw [hN]; field_simp
  refine ⟨b r, 3 / 2 * (b r / a r), d * √N ^ 3 / 3, √N, r, f4, hR0, by positivity, hRr.le.trans hrS, hr0,
    ?_, ?_, ?_, ?_, ?_⟩
  · rw [ballW_out hR0 (by rw [abs_of_pos hr0]; exact hRr.le), ballW_in (by rw [abs_of_pos hr0]; exact hrS),
      abs_of_pos hr0]
    have e1 : -(d * √N ^ 3 / 3 / (2 * √N)) * (3 - (r / √N) ^ 2) = -(d * √N ^ 2) / 2 + d * r ^ 2 / 6 := by
      field_simp; ring
    have e2 : -b r / r = -(g - d * r / 3) * r := by
      show -((g - d * r / 3) * r ^ 2) / r = _
      field_simp
    rw [e1, e2, hS, hdN]; ring
  · rw [ballF_out hr0 hRr.le, ballF_in (by rw [abs_of_pos hr0]; exact hrS)]
    have e1 : b r / r ^ 2 = g - d * r / 3 := by
      show (g - d * r / 3) * r ^ 2 / r ^ 2 = _
      field_simp
    rw [e1]; field_simp; ring
  · unfold lineD
    rw [ite_eq_right (not_le.mpr hRr), ite_eq_left hrS]
    field_simp; ring
  · rw [ballW_middle hR0, ballW_middle hS0]
    have e1 : -(3 / 2) * (b r / (3 / 2 * (b r / a r))) = -a r := by field_simp
    have e2 : -(3 / 2) * (d * √N ^ 3 / 3 / √N) = -(d * √N ^ 2) / 2 := by field_simp
    rw [e1, e2, hS, hdN]
    show -(W - c + g * r - d * r ^ 2 / 2) + _ = c
    ring
  · have e1 : 3 * b r / (3 / 2 * (b r / a r)) ^ 3 = F r := by
      show _ = 8 / 9 * a r ^ 3 / b r ^ 2
      field_simp; norm_num
    have e2 : 3 * (d * √N ^ 3 / 3) / √N ^ 3 = d := by field_simp
    rw [e1, e2, hFr]; ring

/-- The density does not help: on halos of two even balls demand (A) leaves the energy alone. -/
theorem density_does_not_help {T : TestWithDensity} (hA : SameWithDensity T) {s W g d s' W' g' d' : ℝ}
    (hs : 0 ≤ s) (hW : W < 0) (hg : 0 < g) (hd : 0 ≤ d) (hs' : 0 ≤ s') (hW' : W' < 0) (hg' : 0 < g')
    (hd' : 0 ≤ d') (he : s ^ 2 / 2 + W = s' ^ 2 / 2 + W') : T s W g d ↔ T s' W' g' d' := by
  have fits : ∀ {c W g d : ℝ}, W < 0 → 0 < g → 0 ≤ d → c < 3 * W → ∃ D, ∀ d0, D ≤ d0 → Fits c d0 W g d := by
    intro c W g d hW hg hd hc
    rcases hd.eq_or_lt with h0 | h0
    · subst h0; exact fits_outside hW hg hc
    · exact fits_inside hW hg h0 hc
  -- one middle for both, deep and dense enough
  set c := 3 * min W W' - 1 with hc
  have hc1 : c < 3 * W := by have := min_le_left W W'; linarith
  have hc2 : c < 3 * W' := by have := min_le_right W W'; linarith
  obtain ⟨D, hD⟩ := fits hW hg hd hc1
  obtain ⟨D', hD'⟩ := fits hW' hg' hd' hc2
  have tie : ∀ {s W g d : ℝ}, 0 ≤ s → Fits c (max D D') W g d →
      (T s W g d ↔ T (√(s ^ 2 + 2 * (W - c))) c 0 (max D D')) := by
    rintro s W g d hs ⟨μ, R, μ', R', r, h1, h2, h3, h4, h5, e1, e2, e3, e4, e5⟩
    have := link_with_density hA (s := s) h1 h2 h3 h4 h5 hs
    rwa [e1, e2, e3, e4, e5] at this
  rw [tie hs (hD _ (le_max_left _ _)), tie hs' (hD' _ (le_max_right _ _))]
  have : s ^ 2 + 2 * (W - c) = s' ^ 2 + 2 * (W' - c) := by linarith
  rw [this]

/-- **T1 for a test that also reads the density.** (A) on halos of two even balls, one inside the other, for
straight falls; (B) no new number: lengths go with `l²`, so densities with `1/l²`; (C) as before. Then the
test is the rule, whatever the density. -/
theorem one_rule_with_density {T : TestWithDensity} (hA : SameWithDensity T)
    (hB : ∀ l s W g d : ℝ, 0 < l → 0 ≤ s → 0 ≤ g → 0 ≤ d →
      (T (l * s) (l ^ 2 * W) g (d / l ^ 2) ↔ T s W g d))
    (hC1 : ∃ g d, 0 < g ∧ 0 ≤ d ∧ T 0 (-1) g d)
    (hC2 : ∃ s, 0 < s ∧ ∀ ε, 0 < ε → ∃ W g d, -ε < W ∧ W < 0 ∧ 0 < g ∧ 0 ≤ d ∧ ¬ T s W g d)
    {s W g d : ℝ} (hs : 0 ≤ s) (hW : W < 0) (hg : 0 < g) (hd : 0 ≤ d) (he : s ^ 2 / 2 + W ≠ 0) :
    T s W g d ↔ s ^ 2 / 2 + W < 0 := by
  have h0 : T s W g d ↔ T s W g 0 := density_does_not_help hA hs hW hg hd hs hW hg le_rfl rfl
  rw [h0]
  refine sign_of_energy (A := Iio 0) (T := fun s W g => T s W g 0)
    (fun a b c d e f h => density_does_not_help hA a b c le_rfl d e f le_rfl h) ?_ ?_ ?_ hs hW hg he
  · rintro l _ hl ⟨s, W, g, h1, h2, h3, rfl, h4⟩
    have h2' : W < 0 := h2
    refine ⟨l * s, l ^ 2 * W, g, by positivity, mul_neg_of_pos_of_neg (by positivity) h2', h3, by ring, ?_⟩
    have := (hB l s W g 0 hl h1 (le_of_lt h3) le_rfl).mpr h4
    rwa [zero_div] at this
  · obtain ⟨g1, d1, h1, h2, h3⟩ := hC1
    exact ⟨0, -1, g1, le_rfl, by norm_num, h1, by norm_num,
      (density_does_not_help hA le_rfl (by norm_num) h1 h2 le_rfl (by norm_num) h1 le_rfl rfl).mp h3⟩
  · obtain ⟨s2, hs2, H⟩ := hC2
    obtain ⟨W2, g2, d2, a1, a2, a3, a4, a5⟩ := H (s2 ^ 2 / 2) (by positivity)
    exact ⟨s2, W2, g2, hs2.le, a2, a3, by linarith, fun hT => a5
      ((density_does_not_help hA hs2.le a2 a3 le_rfl hs2.le a2 a3 a4 rfl).mp hT)⟩

/-- The rule, as a test that could read the density and does not. -/
def ruleBlind : TestWithDensity := fun s W _ _ => s ^ 2 / 2 + W < 0

/-- It meets these demands. -/
theorem demands_with_density_can_be_met : SameWithDensity ruleBlind ∧
    (∀ l s W g d : ℝ, 0 < l → 0 ≤ s → 0 ≤ g → 0 ≤ d →
      (ruleBlind (l * s) (l ^ 2 * W) g (d / l ^ 2) ↔ ruleBlind s W g d)) ∧
    (∃ g d, 0 < g ∧ 0 ≤ d ∧ ruleBlind 0 (-1) g d) ∧
    (∃ s, 0 < s ∧ ∀ ε, 0 < ε → ∃ W g d, -ε < W ∧ W < 0 ∧ 0 < g ∧ 0 ≤ d ∧ ¬ ruleBlind s W g d) := by
  refine ⟨?_, ?_, ⟨1, 0, one_pos, le_rfl, by unfold ruleBlind; norm_num⟩, ?_⟩
  · intro μ R μ' R' hμ hR hμ' hRR x v hm _ t t'
    have h := (ball_halo hμ hR).toRound.add (ball_round hμ' (hR.trans_le hRR))
    have : ‖v t‖ ^ 2 / 2 + (evenBall μ R (x t) + evenBall μ' R' (x t)) =
      ‖v t'‖ ^ 2 / 2 + (evenBall μ R (x t') + evenBall μ' R' (x t')) := hm.energy h.differentiable t t'
    show ‖v t‖ ^ 2 / 2 + (evenBall μ R (x t) + evenBall μ' R' (x t)) < 0 ↔
      ‖v t'‖ ^ 2 / 2 + (evenBall μ R (x t') + evenBall μ' R' (x t')) < 0
    rw [this]
  · intro l s W g d hl _ _ _
    show (l * s) ^ 2 / 2 + l ^ 2 * W < 0 ↔ s ^ 2 / 2 + W < 0
    rw [show (l * s) ^ 2 / 2 + l ^ 2 * W = l ^ 2 * (s ^ 2 / 2 + W) by ring]
    exact scale_neg hl
  · obtain ⟨s, hs, H⟩ := rule_meets_C2 (G := univ) fun ε hε => ⟨ε / 2, mem_univ _, by linarith, by linarith⟩
    refine ⟨s, hs, fun ε hε => ?_⟩
    obtain ⟨W, g, a1, a2, a3, _, _, a5⟩ := H ε hε
    exact ⟨W, g, 0, a1, a2, a3, le_rfl, a5⟩

end
end LCC26
