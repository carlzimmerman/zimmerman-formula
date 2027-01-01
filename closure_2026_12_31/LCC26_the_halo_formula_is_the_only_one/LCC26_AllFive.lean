import LCC26_Density
import LCC26_Direction

/-!
# LCC26, part 5d: a test that reads five numbers at the place

Speed, depth, pull, the direction of the motion against the pull, and the density, all at once. Single even
balls with their outside and fields with three curvatures about a middle are enough in (A): the test is the
rule. So within these five numbers nothing at the place can help a test to be another one.

Lean checks mathematics, not nature. LCC26; information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC26
noncomputable section
open Set
open scoped Gradient

/-- A steady field about a middle of depth `c`, with the curvatures `k1, k2, k3` along three directions at
right angles: `c + (k1 x1² + k2 x2² + k3 x3²)/2`. Its density is even, `4 π G ρ = k1 + k2 + k3`
(`curved_density`). Such is the field inside an even ellipsoid of charge, alone or in the tide of others. -/
def curved (c k1 k2 k3 : ℝ) (n1 n2 n3 x : Space) : ℝ :=
  c + (k1 * inner ℝ n1 x ^ 2 + k2 * inner ℝ n2 x ^ 2 + k3 * inner ℝ n3 x ^ 2) / 2

theorem curved_hasGradientAt (c k1 k2 k3 : ℝ) (n1 n2 n3 x : Space) :
    HasGradientAt (curved c k1 k2 k3 n1 n2 n3)
      ((k1 * inner ℝ n1 x) • n1 + (k2 * inner ℝ n2 x) • n2 + (k3 * inner ℝ n3 x) • n3) x := by
  rw [hasGradientAt_iff_hasFDerivAt]
  have h : ∀ (k : ℝ) (n : Space), HasFDerivAt (fun y : Space => k * inner ℝ n y ^ 2)
      (k • ((2 * inner ℝ n x) • innerSL ℝ n)) x := by
    intro k n
    have h2 : HasFDerivAt (fun y : Space => inner ℝ n y) (innerSL ℝ n) x := (innerSL ℝ n).hasFDerivAt
    refine ((h2.pow 2).const_mul k).congr_fderiv ?_
    ext y
    simp only [smul_apply, smul_eq_mul, innerSL_apply_apply, nsmul_eq_mul, Nat.cast_ofNat]
    ring
  have h3 := ((((h k1 n1).add (h k2 n2)).add (h k3 n3)).mul_const (1 / 2)).const_add c
  refine (h3.congr_of_eventuallyEq (Filter.Eventually.of_forall fun y => ?_)).congr_fderiv ?_
  · simp only [curved, Pi.add_apply]; ring
  · ext y
    simp only [smul_apply, add_apply, smul_eq_mul, innerSL_apply_apply, InnerProductSpace.toDual_apply_apply,
      inner_add_left, real_inner_smul_left]
    ring

/-- The density of such a field: along the three directions the pull grows by `k1`, `k2`, `k3` for each length,
so its divergence, `4 π G ρ`, is their sum, at every place. -/
theorem curved_density (c k1 k2 k3 : ℝ) {n1 n2 n3 : Space} (h1 : ‖n1‖ = 1) (h2 : ‖n2‖ = 1) (h3 : ‖n3‖ = 1)
    (h12 : inner ℝ n1 n2 = (0 : ℝ)) (h13 : inner ℝ n1 n3 = (0 : ℝ)) (h23 : inner ℝ n2 n3 = (0 : ℝ)) (x : Space)
    (l : ℝ) :
    inner ℝ n1 (∇ (curved c k1 k2 k3 n1 n2 n3) (x + l • n1) - ∇ (curved c k1 k2 k3 n1 n2 n3) x) +
      inner ℝ n2 (∇ (curved c k1 k2 k3 n1 n2 n3) (x + l • n2) - ∇ (curved c k1 k2 k3 n1 n2 n3) x) +
      inner ℝ n3 (∇ (curved c k1 k2 k3 n1 n2 n3) (x + l • n3) - ∇ (curved c k1 k2 k3 n1 n2 n3) x) =
      (k1 + k2 + k3) * l := by
  have h21 : inner ℝ n2 n1 = (0 : ℝ) := by rw [real_inner_comm]; exact h12
  have h31 : inner ℝ n3 n1 = (0 : ℝ) := by rw [real_inner_comm]; exact h13
  have h32 : inner ℝ n3 n2 = (0 : ℝ) := by rw [real_inner_comm]; exact h23
  have g : ∀ y, ∇ (curved c k1 k2 k3 n1 n2 n3) y = _ := fun y => (curved_hasGradientAt c k1 k2 k3 n1 n2 n3 y).gradient
  simp only [g, inner_sub_right, inner_add_right, real_inner_smul_right, real_inner_self_eq_norm_sq, h1, h2, h3, h12,
    h13, h23, h21, h31, h32]
  ring

/-- A test that reads five numbers at the place: speed, depth, pull, `q = v · grad W`, and the density. -/
abbrev TestOfFive := ℝ → ℝ → ℝ → ℝ → ℝ → Prop

/-- What it says of a bit at `x` with velocity `v` in the potential `W`, if the density there is `d`. -/
def TestOfFive.says (T : TestOfFive) (W : Space → ℝ) (d : ℝ) (x v : Space) : Prop :=
  T ‖v‖ (W x) ‖∇ W x‖ (inner ℝ v (∇ W x)) d

/-- Demand (A) for such tests: on all even balls with their outside, and on all fields with three curvatures
and a density that is not negative; all orbits. -/
structure SameForFive (T : TestOfFive) : Prop where
  balls : ∀ μ R : ℝ, 0 < μ → 0 < R → ∀ x v : ℝ → Space, Motion (evenBall μ R) x v → ∀ t t' : ℝ,
    T.says (evenBall μ R) (density μ R (x t)) (x t) (v t) ↔
      T.says (evenBall μ R) (density μ R (x t')) (x t') (v t')
  fields : ∀ c k1 k2 k3 : ℝ, 0 ≤ k1 + k2 + k3 → ∀ n1 n2 n3 : Space, ‖n1‖ = 1 → ‖n2‖ = 1 → ‖n3‖ = 1 →
    inner ℝ n1 n2 = 0 → inner ℝ n1 n3 = 0 → inner ℝ n2 n3 = 0 →
    ∀ x v : ℝ → Space, Motion (curved c k1 k2 k3 n1 n2 n3) x v → ∀ t t' : ℝ,
      T.says (curved c k1 k2 k3 n1 n2 n3) (k1 + k2 + k3) (x t) (v t) ↔
        T.says (curved c k1 k2 k3 n1 n2 n3) (k1 + k2 + k3) (x t') (v t')

/-- An orbit through the middle that stays in the plane of the first two directions. -/
theorem curved_orbit {c a b k3 : ℝ} (ha : 0 < a) (hb : 0 < b) {n1 n2 n3 : Space} (h1 : ‖n1‖ = 1) (h2 : ‖n2‖ = 1)
    (h12 : inner ℝ n1 n2 = 0) (h13 : inner ℝ n1 n3 = 0) (h23 : inner ℝ n2 n3 = 0) (p r : ℝ) :
    Motion (curved c (a ^ 2) (b ^ 2) k3 n1 n2 n3)
      (fun t => (p / a * Real.sin (a * t)) • n1 + (r / b * Real.sin (b * t)) • n2)
      (fun t => (p * Real.cos (a * t)) • n1 + (r * Real.cos (b * t)) • n2) := by
  have h := well_orbit (c := c) ha hb h1 h12 p r
  refine ⟨h.vel, fun t => (h.acc t).congr_deriv ?_⟩
  rw [(well_hasGradientAt _ _ _ _ _).gradient, (curved_hasGradientAt _ _ _ _ _ _ _ _).gradient]
  have h21 : inner ℝ n2 n1 = (0 : ℝ) := by rw [real_inner_comm]; exact h12
  have h31 : inner ℝ n3 n1 = (0 : ℝ) := by rw [real_inner_comm]; exact h13
  have h32 : inner ℝ n3 n2 = (0 : ℝ) := by rw [real_inner_comm]; exact h23
  simp only [inner_add_right, real_inner_smul_right, real_inner_self_eq_norm_sq, h1, h2, h12, h21, h31, h32]
  module

/-- Every state with a pull and a density lies on an orbit through the middle of such a field, of any greater
depth `c` and the same density. -/
private lemma link_in_field {T : TestOfFive} (hA : SameForFive T) {s W g q d c : ℝ} (hs : 0 ≤ s)
    (hg : 0 < g) (hq : |q| ≤ s * g) (hd : 0 ≤ d) (hc : c < W) :
    T s W g q d ↔ T (√(s ^ 2 + 2 * (W - c))) c 0 0 d := by
  obtain ⟨n, n', n'', hn, hn', hn'', hnn, h13, h23⟩ := three_directions
  have h21 : inner ℝ n' n = (0 : ℝ) := by rw [real_inner_comm]; exact hnn
  have h31 : inner ℝ n'' n = (0 : ℝ) := by rw [real_inner_comm]; exact h13
  obtain ⟨a, b, p, r, t, ha, hb, e1, e2, e3, e4, e5, e6, e7⟩ := swing hg hq hc
  obtain ⟨k3, hk3⟩ : ∃ k3, a ^ 2 + b ^ 2 + k3 = d := ⟨d - a ^ 2 - b ^ 2, by ring⟩
  have key := hA.fields c (a ^ 2) (b ^ 2) k3 (by rw [hk3]; exact hd) n n' n'' hn hn' hn'' hnn h13 h23 _ _
    (curved_orbit ha hb hn hn' hnn h13 h23 p r) t 0
  rw [hk3] at key
  simp only [e1, e2, mul_zero, zero_smul, add_zero, Real.sin_zero, Real.cos_zero, mul_one] at key
  generalize p / a * Real.sin (a * t) = X at key e3 e4
  generalize p * Real.cos (a * t) = k at key e5 e6
  unfold TestOfFive.says at key
  have hnX : inner ℝ n (X • n) = X := by rw [real_inner_smul_right, real_inner_self_eq_norm_sq, hn]; ring
  have hnX' : inner ℝ n' (X • n) = (0 : ℝ) := by rw [real_inner_smul_right, h21, mul_zero]
  have hnX'' : inner ℝ n'' (X • n) = (0 : ℝ) := by rw [real_inner_smul_right, h31, mul_zero]
  have g1 : (a ^ 2 * inner ℝ n (X • n)) • n + (b ^ 2 * inner ℝ n' (X • n)) • n' +
      (k3 * inner ℝ n'' (X • n)) • n'' = g • n := by
    rw [hnX, hnX', hnX'', e3, mul_zero, mul_zero, zero_smul, zero_smul, add_zero, add_zero]
  have w1 : curved c (a ^ 2) (b ^ 2) k3 n n' n'' (X • n) = W := by
    unfold curved
    rw [hnX, hnX', hnX'']
    linear_combination (1 / 2) * e4
  have w0 : curved c (a ^ 2) (b ^ 2) k3 n n' n'' 0 = c := by unfold curved; simp
  have g0 : (a ^ 2 * inner ℝ n (0 : Space)) • n + (b ^ 2 * inner ℝ n' (0 : Space)) • n' +
      (k3 * inner ℝ n'' (0 : Space)) • n'' = 0 := by simp
  have s1 : ‖k • n + (r * -1) • n'‖ = s := by
    have : ‖k • n + (r * -1) • n'‖ ^ 2 = s ^ 2 := by
      rw [length_of_two hn hn' hnn]; linear_combination e6
    exact (pow_left_inj₀ (norm_nonneg _) hs two_ne_zero).mp this
  have s0 : ‖p • n + r • n'‖ = √(s ^ 2 + 2 * (W - c)) := by
    rw [← Real.sqrt_sq (norm_nonneg (p • n + r • n')), length_of_two hn hn' hnn, e7]
  have q1 : inner ℝ (k • n + (r * -1) • n') (g • n) = q := by
    rw [real_inner_smul_right, inner_add_left, real_inner_smul_left, real_inner_smul_left,
      real_inner_self_eq_norm_sq, hn, h21]
    linear_combination e5
  rw [(curved_hasGradientAt _ _ _ _ _ _ _ _).gradient, (curved_hasGradientAt _ _ _ _ _ _ _ _).gradient, g1, g0, w1,
    w0, s1, s0, q1, norm_smul, hn, Real.norm_eq_abs, mul_one, abs_of_pos hg, norm_zero, inner_zero_right] at key
  exact key

/-- In an even ball a straight fall ties every place, inside or outside, to the middle. -/
private lemma link_in_ball {T : TestOfFive} (hA : SameForFive T) {μ R r s : ℝ} (hμ : 0 < μ) (hR : 0 < R)
    (hr : 0 < r) (hs : 0 ≤ s) :
    T s (ballW μ R r) (ballF μ R r) (-(s * ballF μ R r)) (if r ≤ R then 3 * μ / R ^ 3 else 0) ↔
      T (√(s ^ 2 + 2 * (ballW μ R r - ballW μ R 0))) (ballW μ R 0) 0 0 (3 * μ / R ^ 3) := by
  have h := ball_halo hμ hR
  obtain ⟨n, x, v, t, hn, hm, _, h0, h1, ht, hv⟩ := h.toRound.fall_to_middle (E := Space) hr hs
    (fun y hy _ => h.pulls y hy)
  have key := hA.balls μ R hμ hR x v hm 0 t
  have g0 : ∇ (evenBall μ R) (r • n) = ballF μ R r • n := h.toRound.pull_on_line hn r
  have g1 : ∇ (evenBall μ R) 0 = 0 := by
    have := h.toRound.norm_pull (0 : Space)
    rw [norm_zero, h.pull_middle, abs_zero] at this
    exact norm_eq_zero.mp this
  have w0 : evenBall μ R (r • n) = ballW μ R r := h.toRound.pot_on_line hn r
  have w1 : evenBall μ R 0 = ballW μ R 0 := by unfold evenBall pot; rw [norm_zero]
  have nr : ‖r • n‖ = r := by rw [norm_smul, hn, mul_one, Real.norm_eq_abs, abs_of_pos hr]
  have ns : ‖(-s) • n‖ = s := by
    rw [norm_smul, hn, mul_one, norm_neg, Real.norm_eq_abs, abs_of_nonneg hs]
  have nf : ‖ballF μ R r • n‖ = ballF μ R r := by
    rw [norm_smul, hn, mul_one, Real.norm_eq_abs, abs_of_pos (h.pulls r hr)]
  have q0 : inner ℝ ((-s) • n) (ballF μ R r • n) = -(s * ballF μ R r) := by
    rw [real_inner_smul_left, real_inner_smul_right, real_inner_self_eq_norm_sq, hn]; ring
  unfold TestOfFive.says density at key
  rw [h0, h1, ht, g0, g1, w0, w1, hv, nr, ns, nf, q0, norm_zero, inner_zero_right, ite_eq_left hR.le] at key
  exact key

/-- With five numbers too, demand (A) leaves the energy alone. -/
theorem five_leave_the_energy {T : TestOfFive} (hA : SameForFive T) {s W g q d s' W' g' q' d' : ℝ}
    (hs : 0 ≤ s) (hg : 0 < g) (hq : |q| ≤ s * g) (hd : 0 ≤ d) (hs' : 0 ≤ s') (hg' : 0 < g')
    (hq' : |q'| ≤ s' * g') (hd' : 0 ≤ d') (he : s ^ 2 / 2 + W = s' ^ 2 / 2 + W') :
    T s W g q d ↔ T s' W' g' q' d' := by
  -- at one density
  have same : ∀ {s W g q s' W' g' q' d : ℝ}, 0 ≤ s → 0 < g → |q| ≤ s * g → 0 ≤ s' → 0 < g' → |q'| ≤ s' * g' →
      0 ≤ d → s ^ 2 / 2 + W = s' ^ 2 / 2 + W' → (T s W g q d ↔ T s' W' g' q' d) := by
    intro s W g q s' W' g' q' d hs hg hq hs' hg' hq' hd he
    obtain ⟨c, h1, h2⟩ : ∃ c, c < W ∧ c < W' :=
      ⟨min W W' - 1, by linarith [min_le_left W W'], by linarith [min_le_right W W']⟩
    rw [link_in_field hA hs hg hq hd h1, link_in_field hA hs' hg' hq' hd h2]
    have : s ^ 2 + 2 * (W - c) = s' ^ 2 + 2 * (W' - c) := by linarith
    rw [this]
  -- from any density to none: a fall from outside into a ball that is large enough
  have empty : ∀ {s W g q d : ℝ}, 0 ≤ s → 0 < g → |q| ≤ s * g → 0 ≤ d → (T s W g q d ↔ T s W g q 0) := by
    intro s W g q d hs hg hq hd
    rcases hd.eq_or_lt with h0 | h0
    · rw [← h0]
    obtain ⟨e, he⟩ : ∃ e, e = s ^ 2 / 2 + W := ⟨_, rfl⟩
    obtain ⟨M, hM⟩ : ∃ M, M = |e| + 1 := ⟨_, rfl⟩
    have hM0 : 0 < M := by rw [hM]; positivity
    have heM : -M < e := by have := neg_abs_le e; linarith
    obtain ⟨R, hR, hR2⟩ : ∃ R, 0 < R ∧ R ^ 2 = 3 * M / d :=
      ⟨√(3 * M / d), Real.sqrt_pos.mpr (by positivity), Real.sq_sqrt (by positivity)⟩
    have hμ : 0 < M * R := by positivity
    have hdens : 3 * (M * R) / R ^ 3 = d := by
      have : 3 * (M * R) / R ^ 3 = 3 * M / R ^ 2 := by field_simp
      rw [this, hR2]; field_simp
    have hW0 : ballW (M * R) R 0 = -(3 / 2) * M := by
      rw [ballW_in (by rw [abs_zero]; exact hR.le)]; field_simp; ring
    have hW1 : ballW (M * R) R (R / 2) = -(11 / 8) * M := by
      rw [ballW_in (by rw [abs_of_pos (by positivity)]; linarith)]; field_simp; ring
    have hN : 0 < |e| + 1 / 2 := by positivity
    have hr2 : R < R * M / (|e| + 1 / 2) := by
      rw [lt_div_iff₀ hN]; exact mul_lt_mul_of_pos_left (by rw [hM]; linarith) hR
    have hr20 : 0 < R * M / (|e| + 1 / 2) := by positivity
    have hW2 : ballW (M * R) R (R * M / (|e| + 1 / 2)) = -(|e| + 1 / 2) := by
      rw [ballW_out hR (by rw [abs_of_pos hr20]; exact hr2.le), abs_of_pos hr20]; field_simp
    have h := ball_halo hμ hR
    have p1 : 0 ≤ 2 * (e + 11 / 8 * M) := by linarith
    have p2 : 0 ≤ 2 * (e + (|e| + 1 / 2)) := by have := neg_abs_le e; linarith
    have l1 := link_in_ball hA hμ hR (r := R / 2) (by positivity) (Real.sqrt_nonneg (2 * (e + 11 / 8 * M)))
    have l2 := link_in_ball hA hμ hR hr20 (Real.sqrt_nonneg (2 * (e + (|e| + 1 / 2))))
    rw [ite_eq_left (by linarith), hdens, hW0, hW1, Real.sq_sqrt p1] at l1
    rw [ite_eq_right (not_le.mpr hr2), hdens, hW0, hW2, Real.sq_sqrt p2] at l2
    have e1 : 2 * (e + 11 / 8 * M) + 2 * (-(11 / 8) * M - -(3 / 2) * M) = 2 * (e + 3 / 2 * M) := by ring
    have e2 : 2 * (e + (|e| + 1 / 2)) + 2 * (-(|e| + 1 / 2) - -(3 / 2) * M) = 2 * (e + 3 / 2 * M) := by ring
    rw [e1] at l1
    rw [e2] at l2
    have along : ∀ {s f : ℝ}, 0 ≤ s → 0 < f → |(-(s * f))| ≤ s * f := fun h1 h2 => by
      rw [abs_neg, abs_of_nonneg (by positivity)]
    have f1 := h.pulls (R / 2) (by positivity)
    have f2 := h.pulls _ hr20
    have t1 := same (W' := -(11 / 8) * M) hs hg hq (Real.sqrt_nonneg (2 * (e + 11 / 8 * M))) f1
      (along (Real.sqrt_nonneg _) f1) hd (by rw [Real.sq_sqrt p1, ← he]; ring)
    have t2 := same (W' := -(|e| + 1 / 2)) hs hg hq (Real.sqrt_nonneg (2 * (e + (|e| + 1 / 2)))) f2
      (along (Real.sqrt_nonneg _) f2) le_rfl (by rw [Real.sq_sqrt p2, ← he]; ring)
    rw [t1, l1, ← l2, ← t2]
  rw [empty hs hg hq hd, empty hs' hg' hq' hd']
  exact same hs hg hq hs' hg' hq' le_rfl he

/-- **T1 for a test that reads five numbers at the place:** speed, depth, pull, direction of the motion against
the pull, density. (A) on all even balls with their outside and on all fields with three curvatures; (B) no new
number: a speed goes with `l`, so does `q`, a density with `1/l²`; (C) as it was given, where something pulls.
Then the test is the rule, for every depth of either sign, every density and every direction. -/
theorem one_rule_for_five {T : TestOfFive} (hA : SameForFive T)
    (hB : ∀ l s W g q d : ℝ, 0 < l → 0 ≤ s → 0 ≤ g → |q| ≤ s * g → 0 ≤ d →
      (T (l * s) (l ^ 2 * W) g (l * q) (d / l ^ 2) ↔ T s W g q d))
    (hC1 : ∃ g d, 0 < g ∧ 0 ≤ d ∧ T 0 (-1) g 0 d)
    (hC2 : ∃ g q d, 0 < g ∧ |q| ≤ g ∧ 0 ≤ d ∧ ¬ T 1 0 g q d) {s W g q d : ℝ} (hs : 0 ≤ s) (hg : 0 < g)
    (hq : |q| ≤ s * g) (hd : 0 ≤ d) (he : s ^ 2 / 2 + W ≠ 0) : T s W g q d ↔ s ^ 2 / 2 + W < 0 := by
  have nil : ∀ {s g : ℝ}, 0 ≤ s → 0 < g → |(0 : ℝ)| ≤ s * g := fun hs hg => by rw [abs_zero]; positivity
  rw [five_leave_the_energy hA hs hg hq hd hs hg (nil hs hg) le_rfl rfl]
  refine sign_of_energy (A := univ) (T := fun s W g => T s W g 0 0)
    (fun a _ b c _ d h => five_leave_the_energy hA a b (nil a b) le_rfl c d (nil c d) le_rfl h) ?_ ?_ ?_ hs
    (mem_univ _) hg he
  · rintro l _ hl ⟨s, W, g, h1, _, h3, rfl, h4⟩
    refine ⟨l * s, l ^ 2 * W, g, by positivity, mem_univ _, h3, by ring, ?_⟩
    have := (hB l s W g 0 0 hl h1 h3.le (nil h1 h3) le_rfl).mpr h4
    rwa [mul_zero, zero_div] at this
  · obtain ⟨g1, d1, h1, h2, h3⟩ := hC1
    exact ⟨0, -1, g1, le_rfl, mem_univ _, h1, by norm_num,
      (five_leave_the_energy hA le_rfl h1 (nil le_rfl h1) h2 le_rfl h1 (nil le_rfl h1) le_rfl rfl).mp h3⟩
  · obtain ⟨g2, q2, d2, h1, h2, h3, h4⟩ := hC2
    exact ⟨1, 0, g2, zero_le_one, mem_univ _, h1, by norm_num, fun hT => h4
      ((five_leave_the_energy hA zero_le_one h1 (by rwa [one_mul]) h3 zero_le_one h1 (nil zero_le_one h1) le_rfl
        rfl).mpr hT)⟩

/-- The rule, as a test that could read all five and looks at two. -/
def ruleOfFive : TestOfFive := fun s W _ _ _ => s ^ 2 / 2 + W < 0

/-- It meets these demands. -/
theorem demands_for_five_can_be_met : SameForFive ruleOfFive ∧
    (∀ l s W g q d : ℝ, 0 < l → 0 ≤ s → 0 ≤ g → |q| ≤ s * g → 0 ≤ d →
      (ruleOfFive (l * s) (l ^ 2 * W) g (l * q) (d / l ^ 2) ↔ ruleOfFive s W g q d)) ∧
    (∃ g d, 0 < g ∧ 0 ≤ d ∧ ruleOfFive 0 (-1) g 0 d) ∧
    (∃ g q d, 0 < g ∧ |q| ≤ g ∧ 0 ≤ d ∧ ¬ ruleOfFive 1 0 g q d) := by
  refine ⟨⟨?_, ?_⟩, ?_, ⟨1, 0, one_pos, le_rfl, by unfold ruleOfFive; norm_num⟩,
    ⟨1, 0, 0, one_pos, by norm_num, le_rfl, by unfold ruleOfFive; norm_num⟩⟩
  · intro μ R hμ hR x v hm t t'
    have : ‖v t‖ ^ 2 / 2 + evenBall μ R (x t) = ‖v t'‖ ^ 2 / 2 + evenBall μ R (x t') :=
      hm.energy (ball_round hμ.le hR).differentiable t t'
    unfold TestOfFive.says ruleOfFive
    rw [this]
  · intro c k1 k2 k3 _ n1 n2 n3 _ _ _ _ _ _ x v hm t t'
    have := hm.energy (fun y => (curved_hasGradientAt c k1 k2 k3 n1 n2 n3 y).differentiableAt) t t'
    unfold TestOfFive.says ruleOfFive
    rw [this]
  · intro l s W g q d hl _ _ _ _
    unfold ruleOfFive
    rw [show (l * s) ^ 2 / 2 + l ^ 2 * W = l ^ 2 * (s ^ 2 / 2 + W) by ring]
    exact scale_neg hl

end
end LCC26
