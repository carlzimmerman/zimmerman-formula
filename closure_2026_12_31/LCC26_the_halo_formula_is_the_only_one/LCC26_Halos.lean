import LCC26_Motion

/-!
# LCC26, part 2: round halos in space, falls through their middle, and the even ball

Lean checks mathematics, not nature. LCC26; information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC26
noncomputable section
open Set Filter Topology
open scoped NNReal Gradient

/-! ## 1. Round potentials -/

/-- A round steady potential, seen along a line through its middle: `w r` is the potential at the
distance `|r|`, `f r` its slope. The slope is bounded and Lipschitz, so that motions exist. Nothing is
said about signs: gravity, push or both. -/
structure Round (w f : ℝ → ℝ) : Prop where
  slope : ∀ r, HasDerivAt w (f r) r
  even : ∀ r, w (-r) = w r
  lip : ∃ K : ℝ≥0, LipschitzWith K f
  bdd : ∃ B : ℝ, ∀ r, |f r| ≤ B

/-- A halo: a round potential that pulls inward at every place but the middle, and that dies away
far out, the pull too. The shape is free. -/
structure Halo (w f : ℝ → ℝ) : Prop extends Round w f where
  pulls : ∀ r, 0 < r → 0 < f r
  far : Tendsto w atTop (𝓝 0)
  far_pull : Tendsto f atTop (𝓝 0)

theorem Round.odd {w f : ℝ → ℝ} (h : Round w f) (r : ℝ) : f (-r) = -f r := by
  have h1 : HasDerivAt (fun y => w (-y)) (f (-r) * -1) r := (h.slope (-r)).comp r (hasDerivAt_neg r)
  have h2 : (fun y => w (-y)) = w := funext h.even
  rw [h2] at h1
  have := h1.unique (h.slope r)
  linarith

theorem Round.pull_middle {w f : ℝ → ℝ} (h : Round w f) : f 0 = 0 := by
  have := h.odd 0
  rw [neg_zero] at this
  linarith

theorem Round.cont {w f : ℝ → ℝ} (h : Round w f) : Continuous w :=
  continuous_iff_continuousAt.mpr fun r => (h.slope r).continuousAt

theorem Round.cont_pull {w f : ℝ → ℝ} (h : Round w f) : Continuous f := by
  obtain ⟨K, hK⟩ := h.lip; exact hK.continuous

/-- Gravity of one and push of another round body about the same middle: again round. -/
theorem Round.sub {w f w' f' : ℝ → ℝ} (h : Round w f) (h' : Round w' f') :
    Round (fun r => w r - w' r) (fun r => f r - f' r) where
  slope r := (h.slope r).sub (h'.slope r)
  even r := by simp only [h.even, h'.even]
  lip := by
    obtain ⟨K, hK⟩ := h.lip
    obtain ⟨K', hK'⟩ := h'.lip
    exact ⟨K + K', hK.sub hK'⟩
  bdd := by
    obtain ⟨B, hB⟩ := h.bdd
    obtain ⟨B', hB'⟩ := h'.bdd
    exact ⟨B + B', fun r => (abs_sub _ _).trans (add_le_add (hB r) (hB' r))⟩

section space
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]

/-- The potential in space that goes with the profile `w`. -/
def pot (w : ℝ → ℝ) (x : E) : ℝ := w ‖x‖

/-- The pull in space: `f` at the distance, along the line to the middle. At the middle: nil. -/
theorem Round.hasGradientAt {w f : ℝ → ℝ} (h : Round w f) (x : E) :
    HasGradientAt (pot w) ((f ‖x‖ / ‖x‖) • x) x := by
  rcases eq_or_ne x 0 with rfl | hx
  · have h0 : HasDerivAt w 0 ‖(0 : E)‖ := by
      rw [norm_zero]
      simpa only [h.pull_middle] using h.slope 0
    rw [smul_zero, hasGradientAt_iff_isLittleO_nhds_zero]
    have h1 := (hasDerivAt_iff_isLittleO_nhds_zero.mp h0)
    have h2 : Tendsto (fun y : E => ‖y‖) (𝓝 0) (𝓝 0) := tendsto_norm_zero
    have h3 := h1.comp_tendsto h2
    simp only [norm_zero, zero_add, smul_zero, sub_zero, Function.comp_def] at h3
    simp only [pot, zero_add, norm_zero, inner_zero_left, sub_zero]
    exact h3.of_norm_right
  · have hn : ‖x‖ ≠ 0 := norm_ne_zero_iff.mpr hx
    have h1 : HasFDerivAt (fun y : E => ‖y‖) ((1 / ‖x‖) • innerSL ℝ x) x := by
      have h2 := (hasStrictFDerivAt_norm_sq x).hasFDerivAt
      have h3 := (Real.hasDerivAt_sqrt (show ‖x‖ ^ 2 ≠ 0 by positivity)).comp_hasFDerivAt x h2
      have h4 : (Real.sqrt ∘ fun y : E => ‖y‖ ^ 2) = fun y : E => ‖y‖ := by
        funext y; simp [Real.sqrt_sq (norm_nonneg y)]
      rw [h4, Real.sqrt_sq (norm_nonneg x)] at h3
      refine h3.congr_fderiv ?_
      ext y
      simp only [smul_apply, smul_eq_mul, nsmul_eq_mul, Nat.cast_ofNat]
      field_simp
    rw [hasGradientAt_iff_hasFDerivAt]
    refine ((h.slope ‖x‖).comp_hasFDerivAt x h1).congr_fderiv ?_
    ext y
    simp only [smul_apply, smul_eq_mul, innerSL_apply_apply,
      InnerProductSpace.toDual_apply_apply, real_inner_smul_left]
    ring

theorem Round.differentiable {w f : ℝ → ℝ} (h : Round w f) : Differentiable ℝ (pot (E := E) w) :=
  fun x => (h.hasGradientAt x).differentiableAt

/-- The size of the pull in space. -/
theorem Round.norm_pull {w f : ℝ → ℝ} (h : Round w f) (x : E) : ‖∇ (pot w) x‖ = |f ‖x‖| := by
  rw [(h.hasGradientAt x).gradient, norm_smul, Real.norm_eq_abs, abs_div, abs_norm]
  rcases eq_or_ne x 0 with rfl | hx
  · simp [h.pull_middle]
  · have : ‖x‖ ≠ 0 := norm_ne_zero_iff.mpr hx
    field_simp

/-- On the line through the middle along `n`, the pull is `f` at the signed place. -/
theorem Round.pull_on_line {w f : ℝ → ℝ} (h : Round w f) {n : E} (hn : ‖n‖ = 1) (r : ℝ) :
    ∇ (pot w) (r • n) = f r • n := by
  rw [(h.hasGradientAt (r • n)).gradient, norm_smul, hn, mul_one, Real.norm_eq_abs, smul_smul]
  congr 1
  rcases lt_trichotomy r 0 with hr | rfl | hr
  · rw [abs_of_neg hr, h.odd]
    have : r ≠ 0 := hr.ne
    field_simp
  · simp [h.pull_middle]
  · rw [abs_of_pos hr]
    have : r ≠ 0 := hr.ne'
    field_simp

omit [CompleteSpace E] in
theorem Round.pot_on_line {w f : ℝ → ℝ} (h : Round w f) {n : E} (hn : ‖n‖ = 1) (r : ℝ) :
    pot w (r • n) = w r := by
  rw [pot, norm_smul, hn, mul_one, Real.norm_eq_abs]
  rcases abs_cases r with ⟨h1, _⟩ | ⟨h1, _⟩ <;> rw [h1]
  exact h.even r

/-- A fall on a line is a motion in space. -/
theorem Round.motion_of_fall {w f : ℝ → ℝ} (h : Round w f) {n : E} (hn : ‖n‖ = 1) {ξ η : ℝ → ℝ}
    (hξ : ∀ t, HasDerivAt ξ (η t) t) (hη : ∀ t, HasDerivAt η (-f (ξ t)) t) :
    Motion (pot w) (fun t => ξ t • n) (fun t => η t • n) where
  vel t := (hξ t).smul_const n
  acc t := by
    rw [h.pull_on_line hn, ← neg_smul]
    exact (hη t).smul_const n

/-- What a test says of a bit that falls on a line. -/
theorem Round.says_on_line {w f : ℝ → ℝ} (h : Round w f) {n : E} (hn : ‖n‖ = 1) (T : Test)
    (r s : ℝ) : T.says (pot w) (r • n) (s • n) ↔ T |s| (w r) |f r| := by
  unfold Test.says
  rw [h.pot_on_line hn, h.pull_on_line hn, norm_smul, norm_smul, hn, mul_one, mul_one,
    Real.norm_eq_abs, Real.norm_eq_abs]

/-- **A fall to the middle.** From every place at a distance `r`, with every inward speed `s`, also from
rest, there is a motion on a straight line that comes to the middle, if the pull is inward from the middle
up to `r`; and there its speed is the one that the energy gives. -/
theorem Round.fall_to_middle [Nontrivial E] {w f : ℝ → ℝ} (h : Round w f) {r s : ℝ} (hr : 0 < r)
    (hs : 0 ≤ s) (hf : ∀ y, 0 < y → y ≤ r → 0 < f y) : ∃ (n : E) (x v : ℝ → E) (t : ℝ), ‖n‖ = 1 ∧
      Motion (pot w) x v ∧ (∀ t, ∃ a : ℝ, x t = a • n) ∧ x 0 = r • n ∧ v 0 = (-s) • n ∧ x t = 0 ∧
      ‖v t‖ = √(s ^ 2 + 2 * (w r - w 0)) := by
  obtain ⟨n, hn⟩ := exists_norm_eq E zero_le_one
  obtain ⟨K, hK⟩ := h.lip
  obtain ⟨B, hB⟩ := h.bdd
  obtain ⟨ξ, η, h0, h1, hξ, hη⟩ := exists_fall (fun y => -f y) (K := K)
    (show LipschitzWith K (fun y => -f y) from hK.neg) (B := B) (by simpa using hB) r (-s)
  obtain ⟨t, ht⟩ := reaches_middle hr hξ hη h0 (by rw [h1]; linarith) hf
  have hm := h.motion_of_fall hn hξ hη
  have hen := hm.energy h.differentiable 0 t
  simp only [h.pot_on_line hn, norm_smul, hn, mul_one, Real.norm_eq_abs, sq_abs, h0, h1, ht] at hen
  refine ⟨n, _, _, t, hn, hm, fun t => ⟨ξ t, rfl⟩, by rw [h0], by rw [h1], by rw [ht, zero_smul], ?_⟩
  rw [norm_smul, hn, mul_one, Real.norm_eq_abs, ← Real.sqrt_sq_eq_abs]
  congr 1
  linarith

/-- **The link.** Demand (A), put to the straight falls in ONE round potential, ties every bit at a
place `r`, with any speed `s`, to the bit at the middle with the same energy, as long as the pull is
inward from the middle up to `r`. The bit is sent inward; it does come to the middle. -/
theorem Round.link [Nontrivial E] {w f : ℝ → ℝ} (h : Round w f) {T : Test}
    (hA : SameAlongFalls {pot (E := E) w} T) {r s : ℝ} (hr : 0 < r) (hs : 0 ≤ s)
    (hf : ∀ y, 0 < y → y ≤ r → 0 < f y) :
    T s (w r) (f r) ↔ T (√(s ^ 2 + 2 * (w r - w 0))) (w 0) 0 := by
  obtain ⟨n, x, v, t, hn, hm, hline, h0, h1, ht, hv⟩ := h.fall_to_middle (E := E) hr hs hf
  have h2 := hA (pot w) rfl _ _ hm ⟨n, hline⟩ 0 t
  rw [h0, h1, h.says_on_line hn, abs_neg, abs_of_nonneg hs, abs_of_pos (hf r hr le_rfl)] at h2
  have h3 : ‖∇ (pot (E := E) w) 0‖ = 0 := by rw [h.norm_pull, norm_zero, h.pull_middle, abs_zero]
  rw [h2]
  unfold Test.says
  rw [ht, hv, h3, pot, norm_zero]

end space

/-! ## 2. The even ball of charge with its outside -/

/-- Potential of an even ball of charge along a line through its middle, nil far away.
`μ` is G times its mass, `R` its radius. -/
def ballW (μ R r : ℝ) : ℝ := if |r| ≤ R then -(μ / (2 * R)) * (3 - (r / R) ^ 2) else -μ / |r|

/-- Its pull: it grows evenly up to the surface and falls with the square of the distance outside. -/
def ballF (μ R r : ℝ) : ℝ := μ * r / max |r| R ^ 3

/-- The pull is that of the charge inside the distance `r` (Newton's theorem on round bodies): of an
even ball the share `(r/R)^3`, and outside all of it. -/
theorem ballF_is_charge_inside {μ R r : ℝ} (hR : 0 < R) (hr : 0 < r) :
    ballF μ R r = μ * min 1 ((r / R) ^ 3) / r ^ 2 := by
  unfold ballF
  rw [abs_of_pos hr]
  rcases le_total r R with h | h
  · have h1 : (r / R) ^ 3 ≤ 1 := pow_le_one₀ (by positivity) ((div_le_one hR).mpr h)
    rw [max_eq_right h, min_eq_right h1]
    field_simp
  · have h1 : 1 ≤ (r / R) ^ 3 := one_le_pow₀ ((one_le_div hR).mpr h)
    rw [max_eq_left h, min_eq_left h1]
    field_simp

theorem ballW_in {μ R r : ℝ} (h : |r| ≤ R) : ballW μ R r = -(μ / (2 * R)) * (3 - (r / R) ^ 2) :=
  ite_eq_left h

theorem ballW_out {μ R r : ℝ} (hR : 0 < R) (h : R ≤ |r|) : ballW μ R r = -μ / |r| := by
  rcases h.eq_or_lt with h' | h'
  · rw [ballW_in h'.ge, ← h']
    have h1 : r ^ 2 = R ^ 2 := by rw [← sq_abs, h']
    rw [div_pow, h1]
    field_simp
    norm_num
  · exact ite_eq_right (not_le.mpr h')

theorem ballF_in {μ R r : ℝ} (h : |r| ≤ R) : ballF μ R r = μ / R ^ 3 * r := by
  unfold ballF; rw [max_eq_right h]; ring

theorem ballF_out {μ R r : ℝ} (hr : 0 < r) (h : R ≤ r) : ballF μ R r = μ / r ^ 2 := by
  unfold ballF; rw [abs_of_pos hr, max_eq_left h]; field_simp

/-- The profile as a function of `r^2`. -/
private def prof (μ R q : ℝ) : ℝ := if q ≤ R ^ 2 then -(μ / (2 * R)) * (3 - q / R ^ 2) else -μ / √q

private lemma prof_deriv {μ R q : ℝ} (hR : 0 < R) :
    HasDerivAt (prof μ R) (μ / (2 * max (√q) R ^ 3)) q := by
  have hin : ∀ q ≤ R ^ 2, HasDerivWithinAt (prof μ R) (μ / (2 * R ^ 3)) (Iic (R ^ 2)) q := by
    intro q hq
    have h1 : HasDerivAt (fun y : ℝ => -(μ / (2 * R)) * (3 - y / R ^ 2)) (μ / (2 * R ^ 3)) q := by
      have := (((hasDerivAt_id' q).div_const (R ^ 2)).const_sub 3).const_mul (-(μ / (2 * R)))
      refine this.congr_deriv ?_
      field_simp
    exact h1.hasDerivWithinAt.congr (fun y hy => ite_eq_left hy) (ite_eq_left hq)
  have hout : ∀ q, R ^ 2 ≤ q → HasDerivWithinAt (prof μ R) (μ / (2 * √q ^ 3)) (Ici (R ^ 2)) q := by
    intro q hq
    have hq0 : 0 < q := lt_of_lt_of_le (by positivity) hq
    have hs : √q ≠ 0 := (Real.sqrt_pos.mpr hq0).ne'
    have h1 : HasDerivAt (fun y : ℝ => -μ / √y) (μ / (2 * √q ^ 3)) q := by
      have := (hasDerivAt_const q (-μ)).div (Real.hasDerivAt_sqrt hq0.ne') hs
      refine this.congr_deriv ?_
      field_simp
      ring
    have h2 : ∀ y ∈ Ici (R ^ 2), prof μ R y = -μ / √y := by
      intro y hy
      rcases (mem_Ici.mp hy).eq_or_lt with h | h
      · unfold prof
        rw [ite_eq_left h.ge, ← h, Real.sqrt_sq hR.le]
        field_simp
        norm_num
      · exact ite_eq_right (not_le.mpr h)
    exact h1.hasDerivWithinAt.congr h2 (h2 q hq)
  rcases lt_trichotomy q (R ^ 2) with h | h | h
  · have h1 : √q ≤ R := by rw [Real.sqrt_le_left hR.le]; exact h.le
    rw [max_eq_right h1]
    exact (hin q h.le).hasDerivAt (Iic_mem_nhds h)
  · have h1 : √q = R := by rw [h, Real.sqrt_sq hR.le]
    have h2 := hin q h.le
    have h3 := hout q h.ge
    rw [h1] at h3 ⊢
    rw [max_self]
    have h4 := h2.union h3
    rw [Iic_union_Ici] at h4
    exact h4.hasDerivAt univ_mem
  · have h1 : R ≤ √q := Real.le_sqrt_of_sq_le h.le
    rw [max_eq_left h1]
    exact (hout q h.le).hasDerivAt (Ici_mem_nhds h)

private lemma ballW_eq_prof {μ R : ℝ} (hR : 0 < R) : ballW μ R = fun r => prof μ R (r ^ 2) := by
  funext r
  unfold ballW prof
  have h1 : |r| ≤ R ↔ r ^ 2 ≤ R ^ 2 := by
    rw [← sq_abs r]
    exact (pow_le_pow_iff_left₀ (abs_nonneg r) hR.le two_ne_zero).symm
  simp only [h1, div_pow, Real.sqrt_sq_eq_abs]

private lemma ball_slope {μ R : ℝ} (hR : 0 < R) (r : ℝ) : HasDerivAt (ballW μ R) (ballF μ R r) r := by
  rw [ballW_eq_prof hR]
  have h1 := HasDerivAt.comp (h := fun y : ℝ => y ^ 2) r (prof_deriv (μ := μ) (q := r ^ 2) hR)
    (hasDerivAt_pow 2 r)
  refine h1.congr_deriv ?_
  rw [Real.sqrt_sq_eq_abs]
  unfold ballF
  have : max |r| R ≠ 0 := (lt_max_of_lt_right hR).ne'
  field_simp
  norm_num

private lemma ball_lip {μ R : ℝ} (hμ : 0 ≤ μ) (hR : 0 < R) :
    LipschitzWith ⟨4 * μ / R ^ 3, by positivity⟩ (ballF μ R) := by
  refine LipschitzWith.of_dist_le_mul fun x y => ?_
  rw [Real.dist_eq, Real.dist_eq]
  show |μ * x / max |x| R ^ 3 - μ * y / max |y| R ^ 3| ≤ 4 * μ / R ^ 3 * |x - y|
  set m := max |x| R with hm
  set k := max |y| R with hk
  have hmR : R ≤ m := le_max_right _ _
  have hkR : R ≤ k := le_max_right _ _
  have hm0 : 0 < m := hR.trans_le hmR
  have hk0 : 0 < k := hR.trans_le hkR
  have hyk : |y| ≤ k := le_max_left _ _
  have hmk : |k - m| ≤ |x - y| := by
    have h1 := abs_max_sub_max_le_abs |y| |x| R
    have h2 := abs_abs_sub_abs_le_abs_sub y x
    rw [abs_sub_comm y x] at h2
    exact h1.trans h2
  have e1 : μ * x / m ^ 3 - μ * y / k ^ 3 =
      μ * ((x - y) / m ^ 3) + μ * ((k - m) * (y / k) * (1 / m ^ 3 * (1 + m / k + (m / k) ^ 2) )) := by
    field_simp
    ring
  -- the longest term is split into three, each at most `1 / R^3`
  have e2 : μ * ((k - m) * (y / k) * (1 / m ^ 3 * (1 + m / k + (m / k) ^ 2))) =
      μ * ((k - m) * (y / k) * (1 / m ^ 3 + 1 / (m ^ 2 * k) + 1 / (m * k ^ 2))) := by
    field_simp
  have b1 : 1 / m ^ 3 ≤ 1 / R ^ 3 := by gcongr
  have b2 : 1 / (m ^ 2 * k) ≤ 1 / R ^ 3 := by
    rw [show R ^ 3 = R ^ 2 * R by ring]; gcongr
  have b3 : 1 / (m * k ^ 2) ≤ 1 / R ^ 3 := by
    rw [show R ^ 3 = R * R ^ 2 by ring]; gcongr
  have b4 : |y / k| ≤ 1 := by rw [abs_div, abs_of_pos hk0]; exact (div_le_one hk0).mpr hyk
  have c1 : |μ * ((x - y) / m ^ 3)| ≤ μ / R ^ 3 * |x - y| := by
    rw [abs_mul, abs_div, abs_of_nonneg hμ, abs_of_pos (pow_pos hm0 3)]
    have : μ * (|x - y| / m ^ 3) = μ * |x - y| * (1 / m ^ 3) := by ring
    rw [this, show μ / R ^ 3 * |x - y| = μ * |x - y| * (1 / R ^ 3) by ring]
    exact mul_le_mul_of_nonneg_left b1 (by positivity)
  have c2 : |μ * ((k - m) * (y / k) * (1 / m ^ 3 + 1 / (m ^ 2 * k) + 1 / (m * k ^ 2)))| ≤
      3 * μ / R ^ 3 * |x - y| := by
    have hpos : 0 ≤ 1 / m ^ 3 + 1 / (m ^ 2 * k) + 1 / (m * k ^ 2) := by positivity
    rw [abs_mul, abs_mul, abs_mul, abs_of_nonneg hμ, abs_of_nonneg hpos]
    have h1 : |k - m| * |y / k| ≤ |x - y| * 1 := mul_le_mul hmk b4 (abs_nonneg _) (abs_nonneg _)
    have h2 : 1 / m ^ 3 + 1 / (m ^ 2 * k) + 1 / (m * k ^ 2) ≤ 3 * (1 / R ^ 3) := by linarith
    have h3 := mul_le_mul h1 h2 hpos (by positivity)
    calc μ * (|k - m| * |y / k| * (1 / m ^ 3 + 1 / (m ^ 2 * k) + 1 / (m * k ^ 2)))
        ≤ μ * (|x - y| * 1 * (3 * (1 / R ^ 3))) := mul_le_mul_of_nonneg_left h3 hμ
      _ = 3 * μ / R ^ 3 * |x - y| := by ring
  rw [e1, e2]
  calc _ ≤ _ := abs_add_le _ _
    _ ≤ μ / R ^ 3 * |x - y| + 3 * μ / R ^ 3 * |x - y| := add_le_add c1 c2
    _ = 4 * μ / R ^ 3 * |x - y| := by ring

private lemma ball_bdd {μ R : ℝ} (hμ : 0 ≤ μ) (hR : 0 < R) (r : ℝ) : |ballF μ R r| ≤ μ / R ^ 2 := by
  unfold ballF
  set m := max |r| R with hm
  have hmR : R ≤ m := le_max_right _ _
  have hm0 : 0 < m := hR.trans_le hmR
  have hrm : |r| ≤ m := le_max_left _ _
  rw [abs_div, abs_mul, abs_of_nonneg hμ, abs_of_pos (pow_pos hm0 3)]
  calc μ * |r| / m ^ 3 ≤ μ * m / m ^ 3 := by gcongr
    _ = μ / m ^ 2 := by field_simp
    _ ≤ μ / R ^ 2 := by gcongr

/-- The even ball is a round potential (also with `μ = 0`). -/
theorem ball_round {μ R : ℝ} (hμ : 0 ≤ μ) (hR : 0 < R) : Round (ballW μ R) (ballF μ R) where
  slope := ball_slope hR
  even r := by unfold ballW; rw [abs_neg, neg_div, neg_sq]
  lip := ⟨_, ball_lip hμ hR⟩
  bdd := ⟨_, ball_bdd hμ hR⟩

/-- **The even ball of charge with its outside is a halo:** it pulls inward everywhere but at the
middle and dies away far out. -/
theorem ball_halo {μ R : ℝ} (hμ : 0 < μ) (hR : 0 < R) : Halo (ballW μ R) (ballF μ R) where
  toRound := ball_round hμ.le hR
  pulls r hr := by
    unfold ballF
    have : 0 < max |r| R := lt_max_of_lt_right hR
    positivity
  far := by
    have h1 : Tendsto (fun r : ℝ => -μ / r) atTop (𝓝 0) := tendsto_const_nhds.div_atTop tendsto_id
    refine h1.congr' ?_
    filter_upwards [eventually_ge_atTop R, eventually_gt_atTop 0] with r hr hr0
    rw [ballW_out hR (by rwa [abs_of_pos hr0]), abs_of_pos hr0]
  far_pull := by
    have h1 : Tendsto (fun r : ℝ => μ / r ^ 2) atTop (𝓝 0) :=
      tendsto_const_nhds.div_atTop (tendsto_pow_atTop two_ne_zero)
    refine h1.congr' ?_
    filter_upwards [eventually_ge_atTop R, eventually_gt_atTop 0] with r hr hr0
    rw [ballF_out hr0 hr]

/-- Space. -/
abbrev Space := EuclideanSpace ℝ (Fin 3)

/-- The even ball of charge with its outside, in space: `μ` is G times its mass, `R` its radius. -/
def evenBall (μ R : ℝ) : Space → ℝ := pot (ballW μ R)

/-- All even balls with their outside, of any mass and size. -/
def allBalls : Set (Space → ℝ) := {W | ∃ μ R : ℝ, 0 < μ ∧ 0 < R ∧ W = evenBall μ R}

theorem evenBall_in {μ R : ℝ} {x : Space} (h : ‖x‖ ≤ R) :
    evenBall μ R x = -(μ / (2 * R)) * (3 - (‖x‖ / R) ^ 2) := ballW_in (by rwa [abs_norm])

theorem evenBall_out {μ R : ℝ} (hR : 0 < R) {x : Space} (h : R ≤ ‖x‖) :
    evenBall μ R x = -μ / ‖x‖ := by
  have := ballW_out (μ := μ) (r := ‖x‖) hR (by rwa [abs_norm])
  rwa [abs_norm] at this

theorem evenBall_neg {μ R : ℝ} (hμ : 0 < μ) (hR : 0 < R) (x : Space) : evenBall μ R x < 0 := by
  rcases le_total ‖x‖ R with h | h
  · rw [evenBall_in h]
    have h1 : (‖x‖ / R) ^ 2 ≤ 1 := pow_le_one₀ (by positivity) ((div_le_one hR).mpr h)
    have h2 : 0 < μ / (2 * R) := by positivity
    nlinarith
  · rw [evenBall_out hR h, neg_div]
    have : 0 < ‖x‖ := hR.trans_le h
    exact neg_neg_of_pos (by positivity)

end
end LCC26
