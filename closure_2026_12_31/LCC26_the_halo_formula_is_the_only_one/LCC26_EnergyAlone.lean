import LCC26_OneHalo

/-!
# LCC26, part 4: what demand (A) leaves over, and halos with a push

(a) On all even balls demand (A) says exactly: the test is a yes or no on the energy.
(b) With enough halos, (B) is needed only for the test that (A) leaves over.
(c) The same with the push of the halo in: then `W` can have any sign, as for a calm bit.

Lean checks mathematics, not nature. LCC26; information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC26
noncomputable section
open Set Filter Topology
open scoped NNReal Gradient

/-! ## 1. From links to energies, from energies to the sign -/

/-- Every bit where something pulls is tied to the bit of the same energy at a middle of depth `c`, for
every `c` in `D` below it. `A`: the depths that are spoken of. -/
def Linked (A D : Set ℝ) (T : Test) : Prop :=
  ∀ c ∈ D, ∀ s W g, 0 ≤ s → W ∈ A → c < W → 0 < g → (T s W g ↔ T (√(s ^ 2 + 2 * (W - c))) c 0)

/-- Then bits with the same energy get the same answer, whatever speed, depth and pull. The third bit,
faster than both, sits at the middle of a halo that is deep enough. -/
theorem Linked.energy_alone {A D : Set ℝ} {T : Test} (h : Linked A D T) (hD : ∀ d : ℝ, ∃ c ∈ D, c < d)
    {s W g s' W' g' : ℝ} (hs : 0 ≤ s) (hW : W ∈ A) (hg : 0 < g) (hs' : 0 ≤ s') (hW' : W' ∈ A)
    (hg' : 0 < g') (he : s ^ 2 / 2 + W = s' ^ 2 / 2 + W') : T s W g ↔ T s' W' g' := by
  obtain ⟨c, hc, hc'⟩ := hD (min W W')
  rw [h c hc s W g hs hW (hc'.trans_le (min_le_left _ _)) hg,
    h c hc s' W' g' hs' hW' (hc'.trans_le (min_le_right _ _)) hg']
  have : s ^ 2 + 2 * (W - c) = s' ^ 2 + 2 * (W' - c) := by linarith
  rw [this]

/-- A bit that moves through a middle (nothing pulls there) is tied to one where something pulls. -/
theorem Linked.middle {A D : Set ℝ} {T : Test} (h : Linked A D T) {s W : ℝ} (hW : W ∈ D) (hs : 0 < s)
    (hA : ∃ W' ∈ A, W < W' ∧ W' ≤ s ^ 2 / 2 + W) :
    ∃ s' W' g', 0 ≤ s' ∧ W' ∈ A ∧ 0 < g' ∧ s' ^ 2 / 2 + W' = s ^ 2 / 2 + W ∧
      (T s W 0 ↔ T s' W' g') := by
  obtain ⟨W', hW', h1, h2⟩ := hA
  have h3 : 0 ≤ s ^ 2 - 2 * (W' - W) := by linarith
  refine ⟨√(s ^ 2 - 2 * (W' - W)), W', 1, Real.sqrt_nonneg _, hW', one_pos, ?_, ?_⟩
  · rw [Real.sq_sqrt h3]; ring
  · rw [h W hW _ W' 1 (Real.sqrt_nonneg _) hW' h1 one_pos, Real.sq_sqrt h3]
    have : s ^ 2 - 2 * (W' - W) + 2 * (W' - W) = s ^ 2 := by ring
    rw [this, Real.sqrt_sq hs.le]

/-- **The test that (A) leaves over:** a yes or no on energies. -/
def leftOver (A : Set ℝ) (T : Test) (e : ℝ) : Prop :=
  ∃ s W g, 0 ≤ s ∧ W ∈ A ∧ 0 < g ∧ s ^ 2 / 2 + W = e ∧ T s W g

/-- **Demand (B), asked only of what (A) leaves over:** no energy is a special number. -/
def NoSpecialEnergy (A : Set ℝ) (T : Test) : Prop :=
  ∀ l e : ℝ, 0 < l → leftOver A T e → leftOver A T (l ^ 2 * e)

/-- It is less than (B). -/
theorem NoNewNumber.left {T : Test} (h : NoNewNumber T) {A : Set ℝ} (hA : ∀ l W, 0 < l → W ∈ A → l ^ 2 * W ∈ A) :
    NoSpecialEnergy A T := by
  rintro l _ hl ⟨s, W, g, hs, hW, hg, rfl, hT⟩
  exact ⟨l * s, l ^ 2 * W, g, by positivity, hA l W hl hW, hg, by ring, (h l s W g hl hs hg.le).mpr hT⟩

/-- From energies to their sign. -/
theorem sign_of_energy {A : Set ℝ} {T : Test}
    (hE : ∀ {s W g s' W' g' : ℝ}, 0 ≤ s → W ∈ A → 0 < g → 0 ≤ s' → W' ∈ A → 0 < g' →
      s ^ 2 / 2 + W = s' ^ 2 / 2 + W' → (T s W g ↔ T s' W' g')) (hB : NoSpecialEnergy A T)
    (hC1 : ∃ s W g, 0 ≤ s ∧ W ∈ A ∧ 0 < g ∧ s ^ 2 / 2 + W < 0 ∧ T s W g)
    (hC2 : ∃ s W g, 0 ≤ s ∧ W ∈ A ∧ 0 < g ∧ 0 < s ^ 2 / 2 + W ∧ ¬ T s W g)
    {s W g : ℝ} (hs : 0 ≤ s) (hW : W ∈ A) (hg : 0 < g) (he : s ^ 2 / 2 + W ≠ 0) :
    T s W g ↔ s ^ 2 / 2 + W < 0 := by
  have back : ∀ {s W g : ℝ}, 0 ≤ s → W ∈ A → 0 < g → leftOver A T (s ^ 2 / 2 + W) → T s W g := by
    rintro s W g hs hW hg ⟨s1, W1, g1, h1, h2, h3, h4, h5⟩
    exact (hE h1 h2 h3 hs hW hg h4).mp h5
  constructor
  · intro hT
    by_contra hc
    have hpos : 0 < s ^ 2 / 2 + W := lt_of_le_of_ne (not_lt.mp hc) (Ne.symm he)
    obtain ⟨s2, W2, g2, a1, a2, a3, a4, a5⟩ := hC2
    refine a5 (back a1 a2 a3 ?_)
    have hq : 0 < (s2 ^ 2 / 2 + W2) / (s ^ 2 / 2 + W) := div_pos a4 hpos
    have := hB _ _ (Real.sqrt_pos.mpr hq) ⟨s, W, g, hs, hW, hg, rfl, hT⟩
    rw [Real.sq_sqrt hq.le] at this
    rwa [div_mul_cancel₀ _ hpos.ne'] at this
  · intro hneg
    obtain ⟨s1, W1, g1, a1, a2, a3, a4, a5⟩ := hC1
    refine back hs hW hg ?_
    have hq : 0 < (s ^ 2 / 2 + W) / (s1 ^ 2 / 2 + W1) := div_pos_of_neg_of_neg hneg a4
    have := hB _ _ (Real.sqrt_pos.mpr hq) ⟨s1, W1, g1, a1, a2, a3, rfl, a5⟩
    rw [Real.sq_sqrt hq.le] at this
    rwa [div_mul_cancel₀ _ a4.ne] at this

/-! ## 2. One shape, a few depths, every size -/

/-- A halo drawn deeper by `V` and wider by `R` is a halo. -/
theorem Halo.scale {w f : ℝ → ℝ} (h : Halo w f) {V R : ℝ} (hV : 0 < V) (hR : 0 < R) :
    Halo (fun r => V * w (r / R)) (fun r => V / R * f (r / R)) where
  slope r := by
    have h1 := ((h.slope (r / R)).comp r ((hasDerivAt_id' r).div_const R)).const_mul V
    exact h1.congr_deriv (by ring)
  even r := by rw [neg_div, h.even]
  lip := by
    obtain ⟨K, hK⟩ := h.lip
    refine ⟨⟨V / R * K / R, by positivity⟩, LipschitzWith.of_dist_le_mul fun x y => ?_⟩
    have h1 := hK.dist_le_mul (x / R) (y / R)
    rw [Real.dist_eq, Real.dist_eq] at h1 ⊢
    show |V / R * f (x / R) - V / R * f (y / R)| ≤ V / R * K / R * |x - y|
    rw [← mul_sub, abs_mul, abs_of_pos (div_pos hV hR)]
    rw [← sub_div, abs_div, abs_of_pos hR] at h1
    calc V / R * |f (x / R) - f (y / R)| ≤ V / R * (K * (|x - y| / R)) := by gcongr
      _ = V / R * K / R * |x - y| := by ring
  bdd := by
    obtain ⟨B, hB⟩ := h.bdd
    refine ⟨V / R * B, fun r => ?_⟩
    rw [abs_mul, abs_of_pos (div_pos hV hR)]
    exact mul_le_mul_of_nonneg_left (hB _) (div_pos hV hR).le
  pulls r hr := mul_pos (div_pos hV hR) (h.pulls _ (div_pos hr hR))
  far := by
    have := (h.far.comp (tendsto_id.atTop_div_const hR)).const_mul V
    simpa using this
  far_pull := by
    have := (h.far_pull.comp (tendsto_id.atTop_div_const hR)).const_mul (V / R)
    simpa using this

/-- All halos of one shape whose middle has a depth in `D`; every size. -/
def ofShape (w : ℝ → ℝ) (D : Set ℝ) : Set (Space → ℝ) :=
  {W | ∃ V R : ℝ, 0 < V ∧ 0 < R ∧ V * w 0 ∈ D ∧ W = pot (fun r => V * w (r / R))}

/-- In such a class every bit with `W < 0` is tied to every deeper middle that occurs. -/
theorem Halo.linked {w f : ℝ → ℝ} (h : Halo w f) {D : Set ℝ} {T : Test}
    (hA : SameAlongFalls (ofShape w D) T) : Linked (Iio 0) (D ∩ Iio 0) T := by
  rintro c ⟨hc, hc0⟩ s W g hs hW hcW hg
  have hW0 : W < 0 := hW
  have hc0' : c < 0 := hc0
  have hw0 : w 0 < 0 := h.neg le_rfl
  set V := c / w 0 with hV
  have hV0 : 0 < V := div_pos_of_neg_of_neg hc0' hw0
  have hVw : V * w 0 = c := div_mul_cancel₀ _ hw0.ne
  obtain ⟨y, hy, hy'⟩ := h.place (u := W / V)
    (by rw [le_div_iff₀ hV0]; linarith) (div_neg_of_neg_of_pos hW0 hV0)
  have hy0 : 0 < y := by
    refine lt_of_le_of_ne hy ?_
    rintro rfl
    have : w 0 * V = W := by rw [hy']; field_simp
    linarith
  have hfy := h.pulls y hy0
  set R := V * f y / g with hR
  have hR0 : 0 < R := by positivity
  have h1 := (h.scale hV0 hR0).link (E := Space) (T := T) (r := R * y) (s := s)
    (hA.mono (singleton_subset_iff.mpr ⟨V, R, hV0, hR0, by rw [hVw]; exact hc, rfl⟩))
    (by positivity) hs (fun z hz _ => (h.scale hV0 hR0).pulls z hz)
  have e1 : R * y / R = y := by field_simp
  have e2 : V * w (R * y / R) = W := by rw [e1, hy']; field_simp
  have e3 : V / R * f (R * y / R) = g := by rw [e1, hR]; field_simp
  have e4 : V * w (0 / R) = c := by rw [zero_div, hVw]
  simp only [e2, e3, e4] at h1
  exact h1

/-- **T1 with (B) asked only of what (A) leaves over.** Class: one shape of halo, whatever it is, in every
size, with middles of some depths that go down without end (a single sequence of depths will do). -/
theorem one_rule_weak_B {w f : ℝ → ℝ} (h : Halo w f) {D : Set ℝ} (hD : ∀ d : ℝ, ∃ c ∈ D, c < d)
    {T : Test} (hA : SameAlongFalls (ofShape w D) T) (hB : NoSpecialEnergy (Iio 0) T)
    (hC1 : HoldsAtRest univ T) (hC2 : LetsFly univ T) {s W g : ℝ} (hs : 0 ≤ s) (hW : W < 0)
    (hg : 0 < g) (he : s ^ 2 / 2 + W ≠ 0) : T s W g ↔ s ^ 2 / 2 + W < 0 := by
  have hL := h.linked hA
  have hD' : ∀ d : ℝ, ∃ c ∈ D ∩ Iio 0, c < d := by
    intro d
    obtain ⟨c, hc, hc'⟩ := hD (min d 0)
    exact ⟨c, ⟨hc, hc'.trans_le (min_le_right _ _)⟩, hc'.trans_le (min_le_left _ _)⟩
  refine sign_of_energy (A := Iio 0) (fun a b c d e f g => hL.energy_alone hD' a b c d e f g) hB ?_ ?_ hs hW
    hg he
  · obtain ⟨g1, _, h1, h2⟩ := hC1
    exact ⟨0, -1, g1, le_rfl, by norm_num, h1, by norm_num, h2⟩
  · obtain ⟨s2, hs2, H⟩ := hC2
    obtain ⟨W2, g2, a1, a2, a3, _, _, a5⟩ := H (s2 ^ 2 / 2) (by positivity)
    exact ⟨s2, W2, g2, hs2.le, a2, a3, by linarith, a5⟩

/-! ## 3. Even balls: demand (A) says "energy", no more and no less -/

/-- An even ball is the ball of radius 1 drawn larger. -/
theorem ballW_scale {μ R : ℝ} (hR : 0 < R) : ballW μ R = fun r => μ / R * ballW 1 1 (r / R) := by
  funext r
  unfold ballW
  have h1 : |r / R| ≤ 1 ↔ |r| ≤ R := by rw [abs_div, abs_of_pos hR, div_le_one hR]
  simp only [h1]
  split_ifs with h
  · field_simp
  · have : |r| ≠ 0 := (hR.trans (not_le.mp h)).ne'
    rw [abs_div, abs_of_pos hR]
    field_simp

theorem ofShape_ball_subset (D : Set ℝ) : ofShape (ballW 1 1) D ⊆ allBalls := by
  rintro _ ⟨V, R, hV, hR, _, rfl⟩
  refine ⟨V * R, R, by positivity, hR, ?_⟩
  rw [evenBall, ballW_scale hR]
  have : V * R / R = V := by field_simp
  rw [this]

/-- **T1, real round halos, with (B) asked only of what (A) leaves over.** -/
theorem one_rule_even_balls_weak_B {T : Test} (hA : SameAlongOrbits allBalls T)
    (hB : NoSpecialEnergy (Iio 0) T) (hC1 : HoldsAtRest univ T) (hC2 : LetsFly univ T)
    {s W g : ℝ} (hs : 0 ≤ s) (hW : W < 0) (hg : 0 < g) (he : s ^ 2 / 2 + W ≠ 0) :
    T s W g ↔ s ^ 2 / 2 + W < 0 :=
  one_rule_weak_B (ball_halo one_pos one_pos) (D := univ) (fun d => ⟨d - 1, mem_univ _, by linarith⟩)
    (hA.falls.mono (ofShape_ball_subset _)) hB hC1 hC2 hs hW hg he

/-- **What demand (A) says, exactly.** On all even balls with their outside, a test gives every bit the
same answer all along its orbit if and only if it is a yes or no on the energy `s^2/2 + W` alone. Only
for the bit at rest where nothing pulls it stays free. -/
theorem orbits_leave_the_energy (T : Test) : SameAlongOrbits allBalls T ↔
    ∃ τ : ℝ → Prop, ∀ s W g, 0 ≤ s → W < 0 → 0 ≤ g → (0 < s ∨ 0 < g) →
      (T s W g ↔ τ (s ^ 2 / 2 + W)) := by
  constructor
  · intro hA
    have hL := (ball_halo one_pos one_pos).linked (D := univ) (hA.falls.mono (ofShape_ball_subset _))
    have hD : ∀ d : ℝ, ∃ c ∈ (univ ∩ Iio 0 : Set ℝ), c < d := fun d =>
      ⟨min d 0 - 1, ⟨mem_univ _, by
        have := min_le_right d 0; show min d 0 - 1 < 0; linarith⟩, by linarith [min_le_left d 0]⟩
    have pos : ∀ s W g, 0 ≤ s → W < 0 → 0 < g → (T s W g ↔ leftOver (Iio 0) T (s ^ 2 / 2 + W)) := by
      intro s W g hs hW hg
      constructor
      · intro hT; exact ⟨s, W, g, hs, hW, hg, rfl, hT⟩
      · rintro ⟨s1, W1, g1, h1, h2, h3, h4, h5⟩
        exact (hL.energy_alone hD h1 h2 h3 hs hW hg h4).mp h5
    refine ⟨leftOver (Iio 0) T, fun s W g hs hW hg hlive => ?_⟩
    rcases hg.eq_or_lt with h0 | h0
    · subst h0
      have hs' : 0 < s := by rcases hlive with h2 | h2 <;> [exact h2; exact absurd h2 (lt_irrefl _)]
      have hs2 : 0 < s ^ 2 / 2 := by positivity
      obtain ⟨s1, W1, g1, h1, h2, h3, h4, h5⟩ := hL.middle (s := s) (W := W) ⟨mem_univ _, hW⟩ hs'
        ⟨W + min (s ^ 2 / 2) (-W / 2), by
          have := min_le_right (s ^ 2 / 2) (-W / 2); show W + _ < 0; linarith, by
          have : 0 < min (s ^ 2 / 2) (-W / 2) := lt_min hs2 (by linarith)
          linarith, by linarith [min_le_left (s ^ 2 / 2) (-W / 2)]⟩
      rw [h5, pos s1 W1 g1 h1 h2 h3, h4]
    · exact pos s W g hs hW h0
  · rintro ⟨τ, hτ⟩ _ ⟨μ, R, hμ, hR, rfl⟩ x v hm
    have h := ball_halo hμ hR
    have hen := hm.energy h.differentiable
    -- at rest where nothing pulls means: at rest at the middle, and that is for ever
    have dead : ∀ t, ‖v t‖ = 0 → ‖∇ (evenBall μ R) (x t)‖ = 0 → ∀ t', x t' = 0 ∧ v t' = 0 := by
      intro t h1 h2 t'
      have h3 : ‖x t‖ = 0 := by
        by_contra hc
        have h4 : 0 < ‖x t‖ := lt_of_le_of_ne (norm_nonneg _) (Ne.symm hc)
        have h5 := h.pulls _ h4
        rw [evenBall, h.norm_pull, abs_of_pos h5] at h2
        exact h5.ne' h2
      have h6 := hen t t'
      rw [h1, pot, h3, pot] at h6
      have h7 : ‖x t'‖ = 0 := by
        by_contra hc
        have h8 := h.middle_lt (lt_of_le_of_ne (norm_nonneg (x t')) (Ne.symm hc))
        have := sq_nonneg ‖v t'‖
        linarith
      rw [h7] at h6
      have h9 : ‖v t'‖ = 0 := by
        have : ‖v t'‖ ^ 2 = 0 := by linarith
        exact pow_eq_zero_iff two_ne_zero |>.mp this
      exact ⟨norm_eq_zero.mp h7, norm_eq_zero.mp h9⟩
    intro t t'
    by_cases hd : ∃ t0, ‖v t0‖ = 0 ∧ ‖∇ (evenBall μ R) (x t0)‖ = 0
    · obtain ⟨t0, h1, h2⟩ := hd
      have a := dead t0 h1 h2 t
      have b := dead t0 h1 h2 t'
      unfold Test.says
      rw [a.1, a.2, b.1, b.2]
    · push Not at hd
      have live : ∀ t, 0 < ‖v t‖ ∨ 0 < ‖∇ (evenBall μ R) (x t)‖ := by
        intro t
        rcases (norm_nonneg (v t)).eq_or_lt with h1 | h1
        · exact Or.inr (lt_of_le_of_ne (norm_nonneg _) (Ne.symm (hd t h1.symm)))
        · exact Or.inl h1
      unfold Test.says
      rw [hτ _ _ _ (norm_nonneg _) (evenBall_neg hμ hR _) (norm_nonneg _) (live t),
        hτ _ _ _ (norm_nonneg _) (evenBall_neg hμ hR _) (norm_nonneg _) (live t')]
      have := hen t t'
      show τ (‖v t‖ ^ 2 / 2 + pot (ballW μ R) (x t)) ↔ τ (‖v t'‖ ^ 2 / 2 + pot (ballW μ R) (x t'))
      rw [this]

/-! ## 4. Halos with a push: depths of any sign -/

/-- Halos with their own gravity and their own push, each that of an even ball about the same middle, of
any strength and size. `-evenBall μ R` is the climb `P` out of the gravity, `-evenBall μ' R'` the height
`H` of the push, and a calm bit has `W = -P + H`. -/
def pushedBalls : Set (Space → ℝ) :=
  {W | ∃ μ R μ' R' : ℝ, 0 < μ ∧ 0 < R ∧ 0 ≤ μ' ∧ 0 < R' ∧
    W = fun x => evenBall μ R x - evenBall μ' R' x}

/-- Around the middle of a halo with a push every well occurs: any depth `c` of the middle, above or
below the far outside, any steepness `k`, as far out as one likes. -/
theorem pushed_well (c : ℝ) {k r0 : ℝ} (hk : 0 < k) (hr : 0 < r0) : ∃ μ R μ' R' : ℝ,
    0 < μ ∧ 0 < R ∧ 0 ≤ μ' ∧ 0 < R' ∧ r0 ≤ R ∧ ∀ y, |y| ≤ R →
      ballW μ R y - ballW μ' R' y = c + k * y ^ 2 / 2 ∧ ballF μ R y - ballF μ' R' y = k * y := by
  set N := r0 ^ 2 + |c| / k with hN
  have hN0 : 0 < N := by positivity
  have hNk : |c| ≤ k * N := by
    have : k * N = k * r0 ^ 2 + |c| := by rw [hN]; field_simp
    rw [this]
    have : 0 < k * r0 ^ 2 := by positivity
    linarith
  have hc := abs_le.mp hNk
  -- densities of the two balls
  set a := 2 * k + 2 * c / (3 * N) with ha
  set b := k + 2 * c / (3 * N) with hb
  have hfrac : -k < 2 * c / (3 * N) := by
    rw [lt_div_iff₀ (by positivity)]
    nlinarith
  have ha0 : 0 < a := by linarith
  have hb0 : 0 ≤ b := by linarith
  have hab : a - b = k := by rw [ha, hb]; ring
  have hmid : -(3 / 2) * (a * N - b * (2 * N)) = c := by
    rw [ha, hb]; field_simp; ring
  have hR : 0 < √N := Real.sqrt_pos.mpr hN0
  have hR' : 0 < √(2 * N) := Real.sqrt_pos.mpr (by positivity)
  have hR2 : √N ^ 2 = N := Real.sq_sqrt hN0.le
  have hR2' : √(2 * N) ^ 2 = 2 * N := Real.sq_sqrt (by positivity)
  have hRR : √N ≤ √(2 * N) := Real.sqrt_le_sqrt (by linarith)
  refine ⟨a * √N ^ 3, √N, b * √(2 * N) ^ 3, √(2 * N), by positivity, hR, by positivity, hR', ?_, ?_⟩
  · refine Real.le_sqrt_of_sq_le ?_
    have : 0 ≤ |c| / k := by positivity
    linarith
  · intro y hy
    rw [ballW_in hy, ballW_in (hy.trans hRR), ballF_in hy, ballF_in (hy.trans hRR)]
    constructor
    · have e1 : -(a * √N ^ 3 / (2 * √N)) * (3 - (y / √N) ^ 2) = -(3 / 2) * (a * √N ^ 2) + a * y ^ 2 / 2 := by
        field_simp; ring
      have e2 : -(b * √(2 * N) ^ 3 / (2 * √(2 * N))) * (3 - (y / √(2 * N)) ^ 2) =
          -(3 / 2) * (b * √(2 * N) ^ 2) + b * y ^ 2 / 2 := by
        field_simp; ring
      rw [e1, e2, hR2, hR2']
      linear_combination hmid + y ^ 2 / 2 * hab
    · have e1 : a * √N ^ 3 / √N ^ 3 = a := by field_simp
      have e2 : b * √(2 * N) ^ 3 / √(2 * N) ^ 3 = b := by field_simp
      rw [e1, e2]
      linear_combination y * hab

/-- In the class of halos with a push every bit, whatever its depth, is tied to every deeper middle. -/
theorem pushed_linked {T : Test} (hA : SameAlongFalls pushedBalls T) : Linked univ univ T := by
  rintro c - s W g hs - hcW hg
  have hWc : 0 < W - c := by linarith
  set k := g ^ 2 / (2 * (W - c)) with hk
  have hk0 : 0 < k := by positivity
  set r := 2 * (W - c) / g with hr
  have hr0 : 0 < r := by positivity
  obtain ⟨μ, R, μ', R', h1, h2, h3, h4, h5, h6⟩ := pushed_well c hk0 hr0
  have hround := (ball_round h1.le h2).sub (ball_round h3 h4)
  have h7 := hround.link (E := Space) (T := T) (r := r) (s := s)
    (hA.mono (singleton_subset_iff.mpr ⟨μ, R, μ', R', h1, h2, h3, h4, rfl⟩)) hr0 hs
    (fun y hy hyr => by
      have : |y| ≤ R := by rw [abs_of_pos hy]; exact hyr.trans h5
      show 0 < ballF μ R y - ballF μ' R' y
      rw [(h6 y this).2]; positivity)
  have hrR : |r| ≤ R := by rwa [abs_of_pos hr0]
  have h0R : |(0 : ℝ)| ≤ R := by rw [abs_zero]; exact h2.le
  have e1 : c + k * r ^ 2 / 2 = W := by rw [hk, hr]; field_simp; ring
  have e2 : k * r = g := by rw [hk, hr]; field_simp
  simp only [(h6 r hrR).1, (h6 r hrR).2, (h6 0 h0R).1, e1, e2] at h7
  have e3 : c + k * 0 ^ 2 / 2 = c := by ring
  rw [e3] at h7
  exact h7

/-- **T1 in the form it was given, repaired, for bits that feel the push.** Class: halos with their own
gravity and their own push. `W` may have any sign. (B) is asked only of what (A) leaves over. (C) is asked
as given, but for the bit at rest where something pulls. Left out are `s^2/2 + W = 0` and the bit at rest
where nothing pulls. -/
theorem one_rule_with_push {T : Test} (hA : SameAlongFalls pushedBalls T)
    (hB : NoSpecialEnergy univ T) (hC1 : ∃ g, 0 < g ∧ T 0 (-1) g) (hC2 : ∃ g, 0 ≤ g ∧ ¬ T 1 0 g)
    {s W g : ℝ} (hs : 0 ≤ s) (hg : 0 ≤ g) (hlive : 0 < s ∨ 0 < g) (he : s ^ 2 / 2 + W ≠ 0) :
    T s W g ↔ s ^ 2 / 2 + W < 0 := by
  have hL := pushed_linked hA
  have hD : ∀ d : ℝ, ∃ c ∈ (univ : Set ℝ), c < d := fun d => ⟨d - 1, mem_univ _, by linarith⟩
  have up : ∀ s W : ℝ, 0 < s → ∃ W' ∈ (univ : Set ℝ), W < W' ∧ W' ≤ s ^ 2 / 2 + W := fun s W hs =>
    ⟨s ^ 2 / 2 + W, mem_univ _, by have : 0 < s ^ 2 / 2 := by positivity
                                   linarith, le_rfl⟩
  have c1 : ∃ s W g, 0 ≤ s ∧ W ∈ (univ : Set ℝ) ∧ 0 < g ∧ s ^ 2 / 2 + W < 0 ∧ T s W g := by
    obtain ⟨g1, h1, h2⟩ := hC1
    exact ⟨0, -1, g1, le_rfl, mem_univ _, h1, by norm_num, h2⟩
  have c2 : ∃ s W g, 0 ≤ s ∧ W ∈ (univ : Set ℝ) ∧ 0 < g ∧ 0 < s ^ 2 / 2 + W ∧ ¬ T s W g := by
    obtain ⟨g2, h1, h2⟩ := hC2
    rcases h1.eq_or_lt with h0 | h0
    · subst h0
      obtain ⟨s1, W1, g1, a1, a2, a3, a4, a5⟩ := hL.middle (mem_univ 0) one_pos (up 1 0 one_pos)
      exact ⟨s1, W1, g1, a1, a2, a3, by rw [a4]; norm_num, fun hc => h2 (a5.mpr hc)⟩
    · exact ⟨1, 0, g2, zero_le_one, mem_univ _, h0, by norm_num, h2⟩
  have main : ∀ {s W g : ℝ}, 0 ≤ s → 0 < g → s ^ 2 / 2 + W ≠ 0 → (T s W g ↔ s ^ 2 / 2 + W < 0) :=
    fun hs hg he => sign_of_energy (A := univ)
      (fun a b c d e f g => hL.energy_alone hD a b c d e f g) hB c1 c2 hs (mem_univ _) hg he
  rcases hg.eq_or_lt with h0 | h0
  · subst h0
    have hs' : 0 < s := by rcases hlive with h2 | h2 <;> [exact h2; exact absurd h2 (lt_irrefl _)]
    obtain ⟨s1, W1, g1, a1, a2, a3, a4, a5⟩ := hL.middle (mem_univ W) hs' (up s W hs')
    rw [a5, main a1 a3 (by rw [a4]; exact he), a4]
  · exact main hs h0 he

/-- The rule meets these demands too. -/
theorem demands_with_push_can_be_met : SameAlongOrbits pushedBalls rule ∧ NoSpecialEnergy univ rule ∧
    (∃ g, 0 < g ∧ rule 0 (-1) g) ∧ ∃ g, 0 ≤ g ∧ ¬ rule 1 0 g := by
  refine ⟨rule_meets_A ?_, rule_meets_B.left fun _ _ _ _ => mem_univ _, ⟨1, one_pos, ?_⟩, 1, zero_le_one, ?_⟩
  · rintro _ ⟨μ, R, μ', R', h1, h2, h3, h4, rfl⟩
    exact ((ball_round h1.le h2).sub (ball_round h3 h4)).differentiable
  · unfold rule; norm_num
  · unfold rule; norm_num

end
end LCC26
