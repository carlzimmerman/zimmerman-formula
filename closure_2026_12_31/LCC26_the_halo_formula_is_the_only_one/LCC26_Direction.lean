import LCC26_NoDemandToSpare

/-!
# LCC26, part 5c: a test that also reads which way the bit moves

The number that is read is `q = v · grad W`, the rate of work at the place. In round halos another test then
meets all demands, for all orbits: "bound, and moving along the line of the pull". So T1 speaks of tests that
do not ask for the direction, or (A) has to be asked of potentials that are not round. Wells squashed along
one axis are enough; the potential inside an even spheroid of charge is such a well.

Lean checks mathematics, not nature. LCC26; information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC26
noncomputable section
open Set
open scoped Gradient

/-! ## 1. Round halos leave a door open -/

/-- In a round potential the square of the spin of an orbit, `|x|² |v|² - (x · v)²`, never changes. -/
theorem Round.spin_kept {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]
    {w f : ℝ → ℝ} (h : Round w f) {x v : ℝ → E} (hm : Motion (pot w) x v) (t t' : ℝ) :
    ‖x t‖ ^ 2 * ‖v t‖ ^ 2 - inner ℝ (x t) (v t) ^ 2 =
      ‖x t'‖ ^ 2 * ‖v t'‖ ^ 2 - inner ℝ (x t') (v t') ^ 2 := by
  have key : ∀ τ, HasDerivAt (fun τ => ‖x τ‖ ^ 2 * ‖v τ‖ ^ 2 - inner ℝ (x τ) (v τ) ^ 2) 0 τ := by
    intro τ
    have h1 := (hm.vel τ).norm_sq
    have h2 := (hm.acc τ).norm_sq
    have h3 := (hm.vel τ).inner ℝ (hm.acc τ)
    refine ((h1.mul h2).sub (h3.pow 2)).congr_deriv ?_
    rw [(h.hasGradientAt (x τ)).gradient]
    simp only [inner_neg_right, real_inner_smul_right, real_inner_self_eq_norm_sq, real_inner_comm (x τ) (v τ)]
    ring
  exact is_const_of_deriv_eq_zero (fun τ => (key τ).differentiableAt) (fun τ => (key τ).deriv) t t'

/-- A test that reads four numbers at the place: speed, depth, pull, and `q = v · grad W`. -/
abbrev TestWithDirection := ℝ → ℝ → ℝ → ℝ → Prop

/-- What it says of a bit at `x` with velocity `v` in the potential `W`. -/
def TestWithDirection.says (T : TestWithDirection) (W : Space → ℝ) (x v : Space) : Prop :=
  T ‖v‖ (W x) ‖∇ W x‖ (inner ℝ v (∇ W x))

/-- "Bound, and moving along the line of the pull." -/
def fallsStraight : TestWithDirection := fun s W g q => s ^ 2 / 2 + W < 0 ∧ q ^ 2 = s ^ 2 * g ^ 2

/-- **The direction breaks it in round halos.** "Bound, and moving along the line of the pull" meets (A) in
every round halo and for all orbits, has no new number in it, holds a bit at rest, lets fly every bit that is
not bound, and is not the rule: it does not hold a bound bit that moves across the pull. -/
theorem the_direction_breaks_it :
    (∀ w f, Halo w f → ∀ x v : ℝ → Space, Motion (pot w) x v → ∀ t t',
      (fallsStraight.says (pot w) (x t) (v t) ↔ fallsStraight.says (pot w) (x t') (v t'))) ∧
    (∀ l s W g q, 0 < l → (fallsStraight (l * s) (l ^ 2 * W) g (l * q) ↔ fallsStraight s W g q)) ∧
    (∀ g, fallsStraight 0 (-1) g 0) ∧ (∀ s W g q, 0 ≤ s ^ 2 / 2 + W → ¬ fallsStraight s W g q) ∧
    rule 1 (-1) 1 ∧ ¬ fallsStraight 1 (-1) 1 0 := by
  refine ⟨?_, ?_, fun g => ?_, fun s W g q he h => absurd h.1 (not_lt.mpr he), ?_, ?_⟩
  · intro w f h x v hm t t'
    -- "along the line of the pull" says that the spin is nil
    have read : ∀ y z : Space, inner ℝ z (∇ (pot w) y) ^ 2 = ‖z‖ ^ 2 * ‖∇ (pot w) y‖ ^ 2 ↔
        ‖y‖ ^ 2 * ‖z‖ ^ 2 - inner ℝ y z ^ 2 = 0 := by
      intro y z
      rw [(h.toRound.hasGradientAt y).gradient, real_inner_smul_right, norm_smul, Real.norm_eq_abs, mul_pow,
        mul_pow, sq_abs, real_inner_comm]
      rcases eq_or_ne y 0 with rfl | hy
      · simp
      · have h1 : 0 < ‖y‖ := norm_pos_iff.mpr hy
        have h2 : 0 < (f ‖y‖ / ‖y‖) ^ 2 := pow_pos (div_pos (h.pulls _ h1) h1) 2
        constructor
        · intro h3
          have : (f ‖y‖ / ‖y‖) ^ 2 * (‖y‖ ^ 2 * ‖z‖ ^ 2 - inner ℝ y z ^ 2) = 0 := by linear_combination -h3
          exact (mul_eq_zero.mp this).resolve_left h2.ne'
        · intro h3
          linear_combination (-(f ‖y‖ / ‖y‖) ^ 2) * h3
    unfold TestWithDirection.says fallsStraight
    rw [read, read, hm.energy h.differentiable t t', h.toRound.spin_kept hm t t']
  · intro l s W g q hl
    unfold fallsStraight
    have h2 : 0 < l ^ 2 := by positivity
    rw [show (l * s) ^ 2 / 2 + l ^ 2 * W = l ^ 2 * (s ^ 2 / 2 + W) by ring, scale_neg hl,
      show (l * q) ^ 2 = l ^ 2 * q ^ 2 by ring, show (l * s) ^ 2 * g ^ 2 = l ^ 2 * (s ^ 2 * g ^ 2) by ring,
      mul_right_inj' h2.ne']
  · unfold fallsStraight; norm_num
  · unfold rule; norm_num
  · unfold fallsStraight; norm_num

/-! ## 2. Squashed wells shut it -/

/-- A well squashed along the axis `n`: `c + (a² z² + b² ρ²)/2`, `z` along the axis and `ρ` across it. -/
def well (c a b : ℝ) (n x : Space) : ℝ := c + (b ^ 2 * ‖x‖ ^ 2 + (a ^ 2 - b ^ 2) * inner ℝ n x ^ 2) / 2

theorem well_hasGradientAt (c a b : ℝ) (n x : Space) :
    HasGradientAt (well c a b n) (b ^ 2 • x + ((a ^ 2 - b ^ 2) * inner ℝ n x) • n) x := by
  rw [hasGradientAt_iff_hasFDerivAt]
  have h1 := (hasStrictFDerivAt_norm_sq x).hasFDerivAt
  have h2 : HasFDerivAt (fun y : Space => inner ℝ n y) (innerSL ℝ n) x := (innerSL ℝ n).hasFDerivAt
  have h3 := (((h1.const_mul (b ^ 2)).add ((h2.pow 2).const_mul (a ^ 2 - b ^ 2))).mul_const (1 / 2)).const_add c
  refine (h3.congr_of_eventuallyEq (Filter.Eventually.of_forall fun y => ?_)).congr_fderiv ?_
  · simp only [well, Pi.add_apply]; ring
  ext y
  simp only [smul_apply, add_apply, smul_eq_mul, innerSL_apply_apply, InnerProductSpace.toDual_apply_apply,
    inner_add_left, real_inner_smul_left, nsmul_eq_mul, Nat.cast_ofNat]
  ring

/-- An orbit through the middle of a squashed well, written out. -/
theorem well_orbit {c a b : ℝ} (ha : 0 < a) (hb : 0 < b) {n n' : Space} (hn : ‖n‖ = 1)
    (hnn : inner ℝ n n' = 0) (p r : ℝ) :
    Motion (well c a b n) (fun t => (p / a * Real.sin (a * t)) • n + (r / b * Real.sin (b * t)) • n')
      (fun t => (p * Real.cos (a * t)) • n + (r * Real.cos (b * t)) • n') := by
  have sine : ∀ {a : ℝ}, 0 < a → ∀ p t : ℝ,
      HasDerivAt (fun t => p / a * Real.sin (a * t)) (p * Real.cos (a * t)) t := by
    intro a ha p t
    refine ((((hasDerivAt_id t).const_mul a).sin).const_mul (p / a)).congr_deriv ?_
    simp only [id, mul_one]; field_simp
  have cosine : ∀ a p t : ℝ, HasDerivAt (fun t => p * Real.cos (a * t)) (-(a * p * Real.sin (a * t))) t := by
    intro a p t
    refine ((((hasDerivAt_id t).const_mul a).cos).const_mul p).congr_deriv ?_
    simp only [id, mul_one]; ring
  refine ⟨fun t => ((sine ha p t).smul_const n).add ((sine hb r t).smul_const n'), fun t => ?_⟩
  refine (((cosine a p t).smul_const n).add ((cosine b r t).smul_const n')).congr_deriv ?_
  rw [(well_hasGradientAt _ _ _ _ _).gradient, inner_add_right, real_inner_smul_right, real_inner_smul_right,
    real_inner_self_eq_norm_sq, hn, hnn]
  have e1 : a * p * Real.sin (a * t) = a ^ 2 * (p / a * Real.sin (a * t)) := by field_simp
  have e2 : b * r * Real.sin (b * t) = b ^ 2 * (r / b * Real.sin (b * t)) := by field_simp
  rw [e1, e2]
  module

/-- Demand (A) for such tests, on squashed wells of every depth. -/
def SameInWells (T : TestWithDirection) : Prop := ∀ c a b : ℝ, 0 < a → 0 < b → ∀ n : Space, ‖n‖ = 1 →
  ∀ x v : ℝ → Space, Motion (well c a b n) x v → ∀ t t' : ℝ,
    T.says (well c a b n) (x t) (v t) ↔ T.says (well c a b n) (x t') (v t')

/-- The numbers of a swing. A bit passes the middle, at the depth `c`, with the speeds `p` along an axis and `r`
across it; the frequencies are `a` and `b`. At the time `t` it is on the axis again, and there its speed is `s`,
its depth `W`, the pull `g` and the rate of work `q`. Such numbers exist for every state with a pull. -/
theorem swing {s W g q c : ℝ} (hg : 0 < g) (hq : |q| ≤ s * g) (hc : c < W) :
    ∃ a b p r t : ℝ, 0 < a ∧ 0 < b ∧ Real.sin (b * t) = 0 ∧ Real.cos (b * t) = -1 ∧
      a ^ 2 * (p / a * Real.sin (a * t)) = g ∧ a ^ 2 * (p / a * Real.sin (a * t)) ^ 2 = 2 * (W - c) ∧
      p * Real.cos (a * t) * g = q ∧ (p * Real.cos (a * t)) ^ 2 + r ^ 2 = s ^ 2 ∧
      p ^ 2 + r ^ 2 = s ^ 2 + 2 * (W - c) := by
  -- speed along the pull, `k`, and across it, `r`; `m` is what is lost on the way up from the middle
  obtain ⟨k, hk⟩ : ∃ k, k = q / g := ⟨_, rfl⟩
  have hkg : k * g = q := by rw [hk]; field_simp
  have hks : k ^ 2 ≤ s ^ 2 := by
    rw [← sq_abs k, hk, abs_div, abs_of_pos hg]
    exact pow_le_pow_left₀ (by positivity) ((div_le_iff₀ hg).mpr hq) 2
  obtain ⟨m, hm0, hm2⟩ : ∃ m, 0 < m ∧ m ^ 2 = 2 * (W - c) :=
    ⟨√(2 * (W - c)), Real.sqrt_pos.mpr (by linarith), Real.sq_sqrt (by linarith)⟩
  obtain ⟨r, hr2⟩ : ∃ r, r ^ 2 = s ^ 2 - k ^ 2 := ⟨√(s ^ 2 - k ^ 2), Real.sq_sqrt (by linarith)⟩
  have hm20 : 0 < m ^ 2 := by positivity
  obtain ⟨p, hp0, hp2⟩ : ∃ p, 0 < p ∧ p ^ 2 = m ^ 2 + k ^ 2 :=
    ⟨√(m ^ 2 + k ^ 2), Real.sqrt_pos.mpr (by positivity), Real.sq_sqrt (by positivity)⟩
  -- the angle of the swing along the axis
  have hkp : |k| < p := abs_lt_of_sq_lt_sq (by linarith) hp0.le
  obtain ⟨φ, hφ0, hcos, hsin⟩ : ∃ φ, 0 < φ ∧ Real.cos φ = k / p ∧ Real.sin φ = m / p := by
    have h1 : k / p < 1 := (div_lt_one hp0).mpr (lt_of_abs_lt hkp)
    have h2 : -1 ≤ k / p := by rw [le_div_iff₀ hp0]; linarith [neg_lt_of_abs_lt hkp]
    refine ⟨Real.arccos (k / p), Real.arccos_pos.mpr h1, Real.cos_arccos h2 h1.le, ?_⟩
    rw [Real.sin_arccos]
    have : 1 - (k / p) ^ 2 = (m / p) ^ 2 := by
      field_simp; linear_combination hp2
    rw [this, Real.sqrt_sq (by positivity)]
  have ha : 0 < g / m := by positivity
  have ht : 0 < φ / (g / m) := by positivity
  have a1 : g / m * (φ / (g / m)) = φ := by field_simp
  have a2 : Real.pi / (φ / (g / m)) * (φ / (g / m)) = Real.pi := div_mul_cancel₀ _ ht.ne'
  have a3 : p / (g / m) * (m / p) = m ^ 2 / g := by field_simp
  have a4 : p * (k / p) = k := by field_simp
  refine ⟨g / m, Real.pi / (φ / (g / m)), p, r, φ / (g / m), ha, div_pos Real.pi_pos ht, ?_⟩
  rw [a1, a2, hcos, hsin, a3, a4]
  refine ⟨Real.sin_pi, Real.cos_pi, by field_simp, ?_, hkg, by linear_combination hr2, by linear_combination hp2 + hr2 + hm2⟩
  have : (g / m) ^ 2 * (m ^ 2 / g) ^ 2 = m ^ 2 := by field_simp
  rw [this, hm2]

/-- Three directions at right angles. -/
theorem three_directions : ∃ n1 n2 n3 : Space, ‖n1‖ = 1 ∧ ‖n2‖ = 1 ∧ ‖n3‖ = 1 ∧ inner ℝ n1 n2 = (0 : ℝ) ∧
    inner ℝ n1 n3 = (0 : ℝ) ∧ inner ℝ n2 n3 = (0 : ℝ) := by
  have h := (EuclideanSpace.basisFun (Fin 3) ℝ).orthonormal
  exact ⟨_, _, _, h.1 0, h.1 1, h.1 2, h.2 (by decide), h.2 (by decide), h.2 (by decide)⟩

/-- Pythagoras. -/
theorem length_of_two {n n' : Space} (hn : ‖n‖ = 1) (hn' : ‖n'‖ = 1) (hnn : inner ℝ n n' = (0 : ℝ)) (α β : ℝ) :
    ‖α • n + β • n'‖ ^ 2 = α ^ 2 + β ^ 2 := by
  rw [norm_add_sq_real, norm_smul, norm_smul, hn, hn', real_inner_smul_left, real_inner_smul_right, hnn,
    Real.norm_eq_abs, Real.norm_eq_abs, mul_one, mul_one, sq_abs, sq_abs]
  ring

/-- Every state with a pull, whichever way the bit moves, lies on an orbit through the middle of a squashed
well of any greater depth `c`. At the middle nothing pulls and there is no direction to read. -/
private lemma link_in_well {T : TestWithDirection} (hA : SameInWells T) {s W g q c : ℝ} (hs : 0 ≤ s)
    (hg : 0 < g) (hq : |q| ≤ s * g) (hc : c < W) :
    T s W g q ↔ T (√(s ^ 2 + 2 * (W - c))) c 0 0 := by
  obtain ⟨n, n', _, hn, hn', _, hnn, _, _⟩ := three_directions
  obtain ⟨a, b, p, r, t, ha, hb, e1, e2, e3, e4, e5, e6, e7⟩ := swing hg hq hc
  have key := hA c a b ha hb n hn _ _ (well_orbit ha hb hn hnn p r) t 0
  simp only [e1, e2, mul_zero, zero_smul, add_zero, Real.sin_zero, Real.cos_zero, mul_one] at key
  generalize p / a * Real.sin (a * t) = X at key e3 e4
  generalize p * Real.cos (a * t) = k at key e5 e6
  unfold TestWithDirection.says at key
  have g1 : b ^ 2 • (X • n) + ((a ^ 2 - b ^ 2) * inner ℝ n (X • n)) • n = g • n := by
    rw [real_inner_smul_right, real_inner_self_eq_norm_sq, hn, smul_smul, ← add_smul]
    congr 1; linear_combination e3
  have w1 : well c a b n (X • n) = W := by
    unfold well
    rw [real_inner_smul_right, real_inner_self_eq_norm_sq, hn, norm_smul, hn, Real.norm_eq_abs, mul_one, sq_abs]
    linear_combination (1 / 2) * e4
  have w0 : well c a b n 0 = c := by unfold well; simp
  have g0 : b ^ 2 • (0 : Space) + ((a ^ 2 - b ^ 2) * inner ℝ n (0 : Space)) • n = 0 := by simp
  have s1 : ‖k • n + (r * -1) • n'‖ = s := by
    have : ‖k • n + (r * -1) • n'‖ ^ 2 = s ^ 2 := by
      rw [length_of_two hn hn' hnn]; linear_combination e6
    exact (pow_left_inj₀ (norm_nonneg _) hs two_ne_zero).mp this
  have s0 : ‖p • n + r • n'‖ = √(s ^ 2 + 2 * (W - c)) := by
    rw [← Real.sqrt_sq (norm_nonneg (p • n + r • n')), length_of_two hn hn' hnn, e7]
  have q1 : inner ℝ (k • n + (r * -1) • n') (g • n) = q := by
    rw [real_inner_smul_right, inner_add_left, real_inner_smul_left, real_inner_smul_left,
      real_inner_self_eq_norm_sq, hn, real_inner_comm, hnn]
    linear_combination e5
  rw [(well_hasGradientAt _ _ _ _ _).gradient, (well_hasGradientAt _ _ _ _ _).gradient, g1, g0, w1, w0, s1, s0,
    q1, norm_smul, hn, Real.norm_eq_abs, mul_one, abs_of_pos hg, norm_zero, inner_zero_right] at key
  exact key

/-- The direction does not help: on squashed wells demand (A) leaves the energy alone. -/
theorem direction_does_not_help {T : TestWithDirection} (hA : SameInWells T) {s W g q s' W' g' q' : ℝ}
    (hs : 0 ≤ s) (hg : 0 < g) (hq : |q| ≤ s * g) (hs' : 0 ≤ s') (hg' : 0 < g') (hq' : |q'| ≤ s' * g')
    (he : s ^ 2 / 2 + W = s' ^ 2 / 2 + W') : T s W g q ↔ T s' W' g' q' := by
  obtain ⟨c, h1, h2⟩ : ∃ c, c < W ∧ c < W' :=
    ⟨min W W' - 1, by linarith [min_le_left W W'], by linarith [min_le_right W W']⟩
  rw [link_in_well hA hs hg hq h1, link_in_well hA hs' hg' hq' h2]
  have : s ^ 2 + 2 * (W - c) = s' ^ 2 + 2 * (W' - c) := by linarith
  rw [this]

/-- **T1 for a test that also reads the direction of the motion.** (A) on squashed wells, for all orbits;
(B) no new number (a speed goes with `l`, so does `q`); (C) as it was given, where something pulls. Then the
test is the rule, whichever way the bit moves and whatever the sign of `W`. -/
theorem one_rule_with_direction {T : TestWithDirection} (hA : SameInWells T)
    (hB : ∀ l s W g q : ℝ, 0 < l → 0 ≤ s → 0 ≤ g → |q| ≤ s * g →
      (T (l * s) (l ^ 2 * W) g (l * q) ↔ T s W g q))
    (hC1 : ∃ g, 0 < g ∧ T 0 (-1) g 0) (hC2 : ∃ g q, 0 < g ∧ |q| ≤ g ∧ ¬ T 1 0 g q)
    {s W g q : ℝ} (hs : 0 ≤ s) (hg : 0 < g) (hq : |q| ≤ s * g) (he : s ^ 2 / 2 + W ≠ 0) :
    T s W g q ↔ s ^ 2 / 2 + W < 0 := by
  have nil : ∀ {s g : ℝ}, 0 ≤ s → 0 < g → |(0 : ℝ)| ≤ s * g := fun hs hg => by rw [abs_zero]; positivity
  rw [direction_does_not_help hA hs hg hq hs hg (nil hs hg) rfl]
  refine sign_of_energy (A := univ) (T := fun s W g => T s W g 0)
    (fun a _ b c _ d h => direction_does_not_help hA a b (nil a b) c d (nil c d) h) ?_ ?_ ?_ hs (mem_univ _) hg he
  · rintro l _ hl ⟨s, W, g, h1, _, h3, rfl, h4⟩
    refine ⟨l * s, l ^ 2 * W, g, by positivity, mem_univ _, h3, by ring, ?_⟩
    have := (hB l s W g 0 hl h1 h3.le (nil h1 h3)).mpr h4
    rwa [mul_zero] at this
  · obtain ⟨g1, h1, h2⟩ := hC1
    exact ⟨0, -1, g1, le_rfl, mem_univ _, h1, by norm_num, h2⟩
  · obtain ⟨g2, q2, h1, h2, h3⟩ := hC2
    exact ⟨1, 0, g2, zero_le_one, mem_univ _, h1, by norm_num, fun hT => h3
      ((direction_does_not_help hA zero_le_one h1 (by rwa [one_mul]) zero_le_one h1 (nil zero_le_one h1)
        rfl).mpr hT)⟩

/-- The rule, as a test that could read the direction and does not. -/
def ruleAnyWay : TestWithDirection := fun s W _ _ => s ^ 2 / 2 + W < 0

/-- It meets these demands. -/
theorem demands_with_direction_can_be_met : SameInWells ruleAnyWay ∧
    (∀ l s W g q : ℝ, 0 < l → 0 ≤ s → 0 ≤ g → |q| ≤ s * g →
      (ruleAnyWay (l * s) (l ^ 2 * W) g (l * q) ↔ ruleAnyWay s W g q)) ∧
    (∃ g, 0 < g ∧ ruleAnyWay 0 (-1) g 0) ∧ (∃ g q, 0 < g ∧ |q| ≤ g ∧ ¬ ruleAnyWay 1 0 g q) := by
  refine ⟨?_, ?_, ⟨1, one_pos, by unfold ruleAnyWay; norm_num⟩,
    ⟨1, 0, one_pos, by norm_num, by unfold ruleAnyWay; norm_num⟩⟩
  · intro c a b _ _ n _ x v hm t t'
    have := hm.energy (fun y => (well_hasGradientAt c a b n y).differentiableAt) t t'
    unfold TestWithDirection.says ruleAnyWay
    rw [this]
  · intro l s W g q hl _ _ _
    unfold ruleAnyWay
    rw [show (l * s) ^ 2 / 2 + l ^ 2 * W = l ^ 2 * (s ^ 2 / 2 + W) by ring]
    exact scale_neg hl

end
end LCC26
