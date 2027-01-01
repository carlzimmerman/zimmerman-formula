import LCC29_Ways

/-!
# LCC29, part 2: round pieces and bodies, their pull and their potential

Lean checks mathematics, not nature. Information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC29
noncomputable section
open Set Filter Topology MeasureTheory
open scoped NNReal Gradient

/-- Space, three dimensions. -/
abbrev Space := EuclideanSpace ℝ (Fin 3)

/-- The slope of the distance from `c`, away from `c`. -/
theorem norm_slope {x c : Space} (hx : x ≠ c) :
    HasFDerivAt (fun y : Space => ‖y - c‖) ((1 / ‖x - c‖) • innerSL ℝ (x - c)) x := by
  have hn : 0 < ‖x - c‖ := norm_pos_iff.2 (sub_ne_zero.2 hx)
  have h2 : HasFDerivAt (fun y : Space => ‖y - c‖ ^ 2) (2 • innerSL ℝ (x - c)) x := by
    exact (hasStrictFDerivAt_norm_sq (x - c)).hasFDerivAt.comp x ((hasFDerivAt_id x).sub_const c)
  have h3 := (Real.hasDerivAt_sqrt (show ‖x - c‖ ^ 2 ≠ 0 by positivity)).comp_hasFDerivAt x h2
  have h4 : (Real.sqrt ∘ fun y : Space => ‖y - c‖ ^ 2) = fun y : Space => ‖y - c‖ := by
    funext y; simp [Real.sqrt_sq (norm_nonneg (y - c))]
  rw [h4, Real.sqrt_sq (norm_nonneg (x - c))] at h3
  refine h3.congr_fderiv ?_
  ext y
  simp only [smul_apply, smul_eq_mul, nsmul_eq_mul, Nat.cast_ofNat]
  field_simp

/-- **A round piece**, stars or calm charge. `c`: its middle. `M r`: the mass inside `r ≥ 0`. `R`: its
edge. `D`: a bound on its density (times `4 π / 3`). Masses are not negative: `M` does not fall. -/
structure Piece where
  c : Space
  M : ℝ → ℝ
  R : ℝ
  D : ℝ
  edge_pos : 0 < R
  nil : M 0 = 0
  mono : ∀ ⦃r s : ℝ⦄, 0 ≤ r → r ≤ s → M r ≤ M s
  dens : ∀ ⦃r s : ℝ⦄, 0 ≤ r → r ≤ s → M s - M r ≤ D * (s ^ 3 - r ^ 3)
  edge : ∀ ⦃r : ℝ⦄, R ≤ r → M r = M R

namespace Piece
variable (p : Piece)

/-- All of its mass. -/
def mass : ℝ := p.M p.R

/-- **The pull of a piece**: `G M(r) / r²` toward its middle, nil in the middle. -/
def pull (G : ℝ) (x : Space) : Space := -(G * (p.M ‖x - p.c‖ / ‖x - p.c‖ ^ 3)) • (x - p.c)

/-- The potential of a piece, nil at infinity: see `pot_outside`. -/
def pot (G : ℝ) (x : Space) : ℝ := -(G * p.mass / p.R) + ∫ u in p.R..‖x - p.c‖, G * (p.M u / u ^ 2)

theorem M_nonneg {r : ℝ} (hr : 0 ≤ r) : 0 ≤ p.M r := by
  have := p.mono (le_refl 0) hr; rwa [p.nil] at this

theorem mass_nonneg : 0 ≤ p.mass := p.M_nonneg p.edge_pos.le

theorem M_le_mass {r : ℝ} (hr : 0 ≤ r) : p.M r ≤ p.mass := by
  rcases le_total r p.R with h | h
  · exact p.mono hr h
  · exact (p.edge h).le

theorem M_le {r : ℝ} (hr : 0 ≤ r) : p.M r ≤ p.D * r ^ 3 := by
  have := p.dens (le_refl 0) hr
  rw [p.nil] at this
  linarith [this, show p.D * (r ^ 3 - 0 ^ 3) = p.D * r ^ 3 by ring]

theorem D_nonneg : 0 ≤ p.D := by
  have h1 := p.M_le (r := 1) zero_le_one
  have h2 := p.M_nonneg (r := 1) zero_le_one
  linarith

/-- The mean density inside `r` does not change faster than this. -/
theorem shape_bound {r s : ℝ} (hr : 0 ≤ r) (hrs : r ≤ s) (hs : 0 < s) :
    |p.M s / s ^ 3 - p.M r / r ^ 3| * r ≤ 3 * p.D * (s - r) := by
  have hD := p.D_nonneg
  rcases hr.eq_or_lt with rfl | hr0
  · rw [mul_zero]; have : 0 ≤ s - 0 := by linarith
    positivity
  have h1 := p.mono hr hrs
  have h2 := p.dens hr hrs
  have h3 := p.M_le hr
  have h4 := p.M_nonneg hr
  have hc : r ^ 3 ≤ s ^ 3 := pow_le_pow_left₀ hr hrs 3
  set X := p.D * (s ^ 3 - r ^ 3) / s ^ 3 with hX
  have e : p.M s / s ^ 3 - p.M r / r ^ 3
      = (p.M s - p.M r) / s ^ 3 - p.M r / r ^ 3 * ((s ^ 3 - r ^ 3) / s ^ 3) := by
    field_simp; ring
  have a1 : 0 ≤ (p.M s - p.M r) / s ^ 3 := div_nonneg (by linarith) (by positivity)
  have a2 : (p.M s - p.M r) / s ^ 3 ≤ X := div_le_div_of_nonneg_right h2 (by positivity)
  have q0 : 0 ≤ (s ^ 3 - r ^ 3) / s ^ 3 := div_nonneg (by linarith) (by positivity)
  have b1 : 0 ≤ p.M r / r ^ 3 * ((s ^ 3 - r ^ 3) / s ^ 3) := mul_nonneg (by positivity) q0
  have b2 : p.M r / r ^ 3 * ((s ^ 3 - r ^ 3) / s ^ 3) ≤ X := by
    have : p.M r / r ^ 3 ≤ p.D := by rw [div_le_iff₀ (by positivity)]; exact h3
    calc p.M r / r ^ 3 * ((s ^ 3 - r ^ 3) / s ^ 3) ≤ p.D * ((s ^ 3 - r ^ 3) / s ^ 3) :=
          mul_le_mul_of_nonneg_right this q0
      _ = X := by rw [hX]; ring
  have h5 : |p.M s / s ^ 3 - p.M r / r ^ 3| ≤ X := by
    rw [e, abs_le]; constructor <;> linarith
  have h6 : X * r ≤ 3 * p.D * (s - r) := by
    rw [hX, div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
    have h7 : (s ^ 2 + s * r + r ^ 2) * r ≤ 3 * s ^ 3 := by
      have i1 : r ^ 2 ≤ s ^ 2 := pow_le_pow_left₀ hr hrs 2
      have i2 : s * r ≤ s ^ 2 := by nlinarith
      have i3 : s ^ 2 + s * r + r ^ 2 ≤ 3 * s ^ 2 := by linarith
      calc (s ^ 2 + s * r + r ^ 2) * r ≤ (3 * s ^ 2) * s :=
            mul_le_mul i3 hrs hr (by positivity)
        _ = 3 * s ^ 3 := by ring
    have h8 : 0 ≤ p.D * (s - r) := mul_nonneg hD (by linarith)
    calc p.D * (s ^ 3 - r ^ 3) * r = (p.D * (s - r)) * ((s ^ 2 + s * r + r ^ 2) * r) := by ring
      _ ≤ (p.D * (s - r)) * (3 * s ^ 3) := mul_le_mul_of_nonneg_left h7 h8
      _ = 3 * p.D * (s - r) * s ^ 3 := by ring
  exact (mul_le_mul_of_nonneg_right h5 hr).trans h6

private lemma pull_lip_aux {G : ℝ} (hG : 0 ≤ G) {x y : Space} (h : ‖x - p.c‖ ≤ ‖y - p.c‖) :
    ‖p.pull G x - p.pull G y‖ ≤ 4 * G * p.D * ‖x - y‖ := by
  have hD := p.D_nonneg
  set u := x - p.c with hu
  set v := y - p.c with hv
  have huv : x - y = u - v := by rw [hu, hv]; abel
  rcases (norm_nonneg v).eq_or_lt with h0 | h0
  · have hv0 : v = 0 := norm_eq_zero.1 h0.symm
    have hu0 : u = 0 := norm_eq_zero.1 (le_antisymm (by rw [h0]; exact h) (norm_nonneg _))
    have : p.pull G x - p.pull G y = 0 := by
      unfold pull; rw [← hu, ← hv, hu0, hv0]; simp
    rw [this, norm_zero]; positivity
  have e : p.pull G x - p.pull G y = (G * (p.M ‖v‖ / ‖v‖ ^ 3)) • (v - u)
      + (G * (p.M ‖v‖ / ‖v‖ ^ 3 - p.M ‖u‖ / ‖u‖ ^ 3)) • u := by
    unfold pull; rw [← hu, ← hv]; module
  have hk : p.M ‖v‖ / ‖v‖ ^ 3 ≤ p.D := by
    rw [div_le_iff₀ (by positivity)]; exact p.M_le h0.le
  have hk0 : 0 ≤ p.M ‖v‖ / ‖v‖ ^ 3 := div_nonneg (p.M_nonneg h0.le) (by positivity)
  have h1 := p.shape_bound (norm_nonneg u) h h0
  have h2 : ‖v‖ - ‖u‖ ≤ ‖v - u‖ := norm_sub_norm_le v u
  have h3 : ‖v - u‖ = ‖x - y‖ := by rw [huv, norm_sub_rev]
  rw [e]
  refine (norm_add_le _ _).trans ?_
  rw [norm_smul, norm_smul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg (mul_nonneg hG hk0),
    abs_mul, abs_of_nonneg hG, h3]
  have h4 : G * (p.M ‖v‖ / ‖v‖ ^ 3) * ‖x - y‖ ≤ G * p.D * ‖x - y‖ :=
    mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hk hG) (norm_nonneg _)
  have h5 : G * |p.M ‖v‖ / ‖v‖ ^ 3 - p.M ‖u‖ / ‖u‖ ^ 3| * ‖u‖ ≤ G * (3 * p.D * ‖x - y‖) := by
    rw [mul_assoc]
    refine mul_le_mul_of_nonneg_left (h1.trans ?_) hG
    rw [h3] at h2
    exact mul_le_mul_of_nonneg_left h2 (by positivity)
  linarith [h4, h5, show 4 * G * p.D * ‖x - y‖ = G * p.D * ‖x - y‖ + G * (3 * p.D * ‖x - y‖) by ring]

theorem pull_lip {G : ℝ} (hG : 0 ≤ G) (x y : Space) :
    ‖p.pull G x - p.pull G y‖ ≤ 4 * G * p.D * ‖x - y‖ := by
  rcases le_total ‖x - p.c‖ ‖y - p.c‖ with h | h
  · exact p.pull_lip_aux hG h
  · have := p.pull_lip_aux hG h
    rwa [norm_sub_rev, norm_sub_rev y x] at this

/-- The size of the pull. -/
theorem norm_pull {G : ℝ} (hG : 0 ≤ G) (x : Space) :
    ‖p.pull G x‖ = G * (p.M ‖x - p.c‖ / ‖x - p.c‖ ^ 2) := by
  unfold pull
  have h0 := p.M_nonneg (norm_nonneg (x - p.c))
  rw [norm_smul, norm_neg, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
  rcases (norm_nonneg (x - p.c)).eq_or_lt with h | h
  · rw [← h]; simp
  · field_simp

theorem norm_pull_le {G : ℝ} (hG : 0 ≤ G) (x : Space) : ‖p.pull G x‖ ≤ G * (p.D * p.R) := by
  have hD := p.D_nonneg
  have hR := p.edge_pos
  rw [p.norm_pull hG]
  refine mul_le_mul_of_nonneg_left ?_ hG
  rcases (norm_nonneg (x - p.c)).eq_or_lt with h | h
  · rw [← h]; simp; positivity
  set r := ‖x - p.c‖ with hr
  rw [div_le_iff₀ (by positivity)]
  rcases le_total r p.R with h1 | h1
  · calc p.M r ≤ p.D * r ^ 3 := p.M_le h.le
      _ = p.D * r * r ^ 2 := by ring
      _ ≤ p.D * p.R * r ^ 2 := by gcongr
  · calc p.M r = p.M p.R := p.edge h1
      _ ≤ p.D * p.R ^ 3 := p.M_le hR.le
      _ = p.D * p.R * p.R ^ 2 := by ring
      _ ≤ p.D * p.R * r ^ 2 := by gcongr

theorem pull_tame {G : ℝ} (hG : 0 ≤ G) : Tame (p.pull G) := by
  have hD := p.D_nonneg
  refine ⟨⟨⟨4 * G * p.D, by positivity⟩, LipschitzWith.of_dist_le_mul fun x y => ?_⟩,
    ⟨_, p.norm_pull_le hG⟩⟩
  rw [dist_eq_norm, dist_eq_norm]; exact p.pull_lip hG x y

/-- The part of the pull along the line to the middle. -/
theorem pull_inner_self {G : ℝ} (x : Space) :
    inner ℝ (p.pull G x) (x - p.c) = -(G * (p.M ‖x - p.c‖ / ‖x - p.c‖)) := by
  unfold pull
  rw [real_inner_smul_left, real_inner_self_eq_norm_sq]
  rcases (norm_nonneg (x - p.c)).eq_or_lt with h | h
  · rw [← h]; simp
  · field_simp

/-- Outside its edge a piece pulls as if all its mass sat in the middle. -/
theorem pull_outside {G : ℝ} {x : Space} (h : p.R ≤ ‖x - p.c‖) :
    p.pull G x = -(G * (p.mass / ‖x - p.c‖ ^ 3)) • (x - p.c) := by
  unfold pull mass; rw [p.edge h]

/-! ### The potential -/

private lemma h_cont (G : ℝ) : ContinuousOn (fun u : ℝ => G * (p.M u / u ^ 2)) (Ici 0) := by
  have hD := p.D_nonneg
  have hM : ContinuousOn p.M (Ici 0) := by
    intro r hr
    have hr' : (0 : ℝ) ≤ r := hr
    rw [ContinuousWithinAt, tendsto_iff_dist_tendsto_zero]
    have h0 : Tendsto (fun s : ℝ => p.D * |s ^ 3 - r ^ 3|) (𝓝[Ici 0] r) (𝓝 0) := by
      have hc : Continuous (fun s : ℝ => p.D * |s ^ 3 - r ^ 3|) := by fun_prop
      have := (hc.tendsto r).mono_left (nhdsWithin_le_nhds (s := Ici (0 : ℝ)))
      simpa using this
    refine squeeze_zero' (Eventually.of_forall fun _ => dist_nonneg) ?_ h0
    filter_upwards [self_mem_nhdsWithin] with s hs
    have hs' : (0 : ℝ) ≤ s := hs
    rw [Real.dist_eq]
    rcases le_total r s with h | h
    · have h1 := p.mono hr' h
      have h2 := p.dens hr' h
      have h3 : r ^ 3 ≤ s ^ 3 := pow_le_pow_left₀ hr' h 3
      rw [abs_of_nonneg (by linarith), abs_of_nonneg (by linarith)]; exact h2
    · have h1 := p.mono hs' h
      have h2 := p.dens hs' h
      have h3 : s ^ 3 ≤ r ^ 3 := pow_le_pow_left₀ hs' h 3
      rw [abs_of_nonpos (by linarith), abs_of_nonpos (by linarith)]
      linarith [show p.D * (r ^ 3 - s ^ 3) = p.D * -(s ^ 3 - r ^ 3) by ring]
  intro r hr
  have hr' : (0 : ℝ) ≤ r := hr
  rcases hr'.eq_or_lt with rfl | h
  · rw [ContinuousWithinAt, tendsto_iff_dist_tendsto_zero]
    have h0 : Tendsto (fun s : ℝ => |G| * (p.D * |s|)) (𝓝[Ici 0] 0) (𝓝 0) := by
      have hc : Continuous (fun s : ℝ => |G| * (p.D * |s|)) := by fun_prop
      have := (hc.tendsto 0).mono_left (nhdsWithin_le_nhds (s := Ici (0 : ℝ)))
      simpa using this
    refine squeeze_zero' (Eventually.of_forall fun _ => dist_nonneg) ?_ h0
    filter_upwards [self_mem_nhdsWithin] with s hs
    have hs' : (0 : ℝ) ≤ s := hs
    rw [Real.dist_eq]
    simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, div_zero, mul_zero, sub_zero]
    rw [abs_mul]
    refine mul_le_mul_of_nonneg_left ?_ (abs_nonneg G)
    rcases hs'.eq_or_lt with rfl | hs0
    · simp
    · rw [abs_of_nonneg (div_nonneg (p.M_nonneg hs') (by positivity)), abs_of_pos hs0,
        div_le_iff₀ (by positivity)]
      calc p.M s ≤ p.D * s ^ 3 := p.M_le hs'
        _ = p.D * s * s ^ 2 := by ring
  · exact continuousWithinAt_const.mul ((hM r hr).div (by fun_prop) (by positivity))

private lemma h_int (G : ℝ) {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) :
    IntervalIntegrable (fun u : ℝ => G * (p.M u / u ^ 2)) volume a b := by
  refine ((p.h_cont G).mono ?_).intervalIntegrable
  intro u hu
  exact (le_min ha hb).trans hu.1

/-- **Outside its edge the potential is `-G m / r`**, whatever the piece looks like inside. -/
theorem pot_outside {G : ℝ} {x : Space} (h : p.R ≤ ‖x - p.c‖) :
    p.pot G x = -(G * p.mass / ‖x - p.c‖) := by
  have hR := p.edge_pos
  set r := ‖x - p.c‖ with hr
  have hr0 : 0 < r := hR.trans_le h
  have h1 : ∫ u in p.R..r, G * (p.M u / u ^ 2) = ∫ u in p.R..r, G * p.mass * (1 / u ^ 2) := by
    refine intervalIntegral.integral_congr fun u hu => ?_
    rw [uIcc_of_le h] at hu
    simp only [p.edge hu.1, mass]; ring
  have h2 : ∫ u in p.R..r, G * p.mass * (1 / u ^ 2) = -(G * p.mass / r) - -(G * p.mass / p.R) := by
    have hd : ∀ u ∈ uIcc p.R r, HasDerivAt (fun u : ℝ => -(G * p.mass / u)) (G * p.mass * (1 / u ^ 2)) u := by
      intro u hu
      rw [uIcc_of_le h] at hu
      have hu0 : u ≠ 0 := (hR.trans_le hu.1).ne'
      have := ((hasDerivAt_inv hu0).const_mul (-(G * p.mass)))
      refine (this.congr_deriv ?_).congr_of_eventuallyEq (Eventually.of_forall fun v => ?_)
      · field_simp
      · simp only [div_eq_mul_inv]; ring
    refine intervalIntegral.integral_eq_sub_of_hasDerivAt hd ?_
    refine ContinuousOn.intervalIntegrable ?_
    rw [uIcc_of_le h]
    intro u hu
    have hu0 : u ^ 2 ≠ 0 := by have := hR.trans_le hu.1; positivity
    exact (continuousAt_const.mul
      (continuousAt_const.div (continuous_pow 2).continuousAt hu0)).continuousWithinAt
  unfold pot
  rw [← hr, h1, h2]; ring

/-- The difference of the potential between two places is the climb along the pull. -/
private lemma pot_sub (G : ℝ) (x y : Space) :
    p.pot G x - p.pot G y = ∫ u in ‖y - p.c‖..‖x - p.c‖, G * (p.M u / u ^ 2) := by
  unfold pot
  have h1 := intervalIntegral.integral_interval_sub_left
    (p.h_int G p.edge_pos.le (norm_nonneg (x - p.c))) (p.h_int G p.edge_pos.le (norm_nonneg (y - p.c)))
  rw [← h1]; ring

/-- **The pull is the downward slope of the potential**, at every place. -/
theorem pot_slope {G : ℝ} (hG : 0 ≤ G) (x : Space) : HasGradientAt (p.pot G) (-(p.pull G x)) x := by
  have hD := p.D_nonneg
  rcases eq_or_ne x p.c with rfl | hx
  · have h0 : -(p.pull G p.c) = 0 := by unfold pull; simp
    rw [h0, hasGradientAt_iff_hasFDerivAt, map_zero]
    have hO : (fun x => p.pot G x - p.pot G p.c) =O[𝓝 p.c] fun x => ‖x - p.c‖ ^ 2 := by
      refine Asymptotics.IsBigO.of_bound (G * p.D) (Eventually.of_forall fun x => ?_)
      rw [p.pot_sub, sub_self, norm_zero, norm_pow, norm_norm]
      have h1 := intervalIntegral.norm_integral_le_of_norm_le_const
        (f := fun u : ℝ => G * (p.M u / u ^ 2)) (a := 0) (b := ‖x - p.c‖) (C := G * (p.D * ‖x - p.c‖))
        (fun u hu => by
          rw [uIoc_of_le (norm_nonneg _)] at hu
          have hu0 := hu.1
          rw [Real.norm_eq_abs, abs_of_nonneg
            (mul_nonneg hG (div_nonneg (p.M_nonneg hu0.le) (by positivity)))]
          refine mul_le_mul_of_nonneg_left ?_ hG
          rw [div_le_iff₀ (by positivity)]
          calc p.M u ≤ p.D * u ^ 3 := p.M_le hu0.le
            _ = p.D * u * u ^ 2 := by ring
            _ ≤ p.D * ‖x - p.c‖ * u ^ 2 := by have := hu.2; gcongr)
      rw [sub_zero, abs_of_nonneg (norm_nonneg _)] at h1
      calc _ ≤ _ := h1
        _ = G * p.D * ‖x - p.c‖ ^ 2 := by ring
    have h1 := hO.hasFDerivAt (𝕜 := ℝ) (by norm_num)
    have h2 := h1.add_const (p.pot G p.c)
    simpa using h2
  · have hn : 0 < ‖x - p.c‖ := norm_pos_iff.2 (sub_ne_zero.2 hx)
    have hn' : ‖x - p.c‖ ≠ 0 := hn.ne'
    have hΦ : HasDerivAt (fun r : ℝ => -(G * p.mass / p.R) + ∫ u in p.R..r, G * (p.M u / u ^ 2))
        (G * (p.M ‖x - p.c‖ / ‖x - p.c‖ ^ 2)) ‖x - p.c‖ := by
      refine (intervalIntegral.integral_hasDerivAt_right (p.h_int G p.edge_pos.le hn.le) ?_ ?_).const_add _
      · exact ((p.h_cont G).mono Ioi_subset_Ici_self).stronglyMeasurableAtFilter isOpen_Ioi _ hn
      · exact (p.h_cont G).continuousAt (Ici_mem_nhds hn)
    rw [hasGradientAt_iff_hasFDerivAt]
    refine (hΦ.comp_hasFDerivAt x (norm_slope hx)).congr_fderiv ?_
    ext y
    unfold pull
    simp only [smul_apply, smul_eq_mul, innerSL_apply_apply, neg_smul, neg_neg,
      InnerProductSpace.toDual_apply_apply, real_inner_smul_left]
    field_simp

end Piece

/-! ## Lists of pieces, and bodies -/

/-- The pull of a list of pieces: the sum. -/
def pullOf (G : ℝ) (L : List Piece) (x : Space) : Space := (L.map fun p => p.pull G x).sum

/-- The potential of a list of pieces: the sum. -/
def potOf (G : ℝ) (L : List Piece) (x : Space) : ℝ := (L.map fun p => p.pot G x).sum

/-- The mass of a list of pieces. -/
def massOf (L : List Piece) : ℝ := (L.map Piece.mass).sum

@[simp] theorem pullOf_nil (G : ℝ) (x : Space) : pullOf G [] x = 0 := rfl
@[simp] theorem pullOf_cons (G : ℝ) (p : Piece) (L : List Piece) (x : Space) :
    pullOf G (p :: L) x = p.pull G x + pullOf G L x := by simp [pullOf]
@[simp] theorem potOf_nil (G : ℝ) (x : Space) : potOf G [] x = 0 := rfl
@[simp] theorem potOf_cons (G : ℝ) (p : Piece) (L : List Piece) (x : Space) :
    potOf G (p :: L) x = p.pot G x + potOf G L x := by simp [potOf]
@[simp] theorem massOf_nil : massOf [] = 0 := rfl
@[simp] theorem massOf_cons (p : Piece) (L : List Piece) : massOf (p :: L) = p.mass + massOf L := by
  simp [massOf]

theorem pullOf_append (G : ℝ) (L L' : List Piece) (x : Space) :
    pullOf G (L ++ L') x = pullOf G L x + pullOf G L' x := by simp [pullOf]

theorem massOf_append (L L' : List Piece) : massOf (L ++ L') = massOf L + massOf L' := by simp [massOf]

theorem massOf_nonneg (L : List Piece) : 0 ≤ massOf L := by
  induction L with
  | nil => simp
  | cons p L ih => rw [massOf_cons]; exact add_nonneg p.mass_nonneg ih

theorem pullOf_tame {G : ℝ} (hG : 0 ≤ G) (L : List Piece) : Tame (pullOf G L) := by
  induction L with
  | nil => exact Tame.zero
  | cons p L ih =>
    have := (p.pull_tame hG).add ih
    have e : pullOf G (p :: L) = fun x => p.pull G x + pullOf G L x := funext fun x => pullOf_cons G p L x
    rw [e]; exact this

theorem potOf_slope {G : ℝ} (hG : 0 ≤ G) (L : List Piece) (x : Space) :
    HasGradientAt (potOf G L) (-(pullOf G L x)) x := by
  induction L with
  | nil =>
    have e : potOf G [] = fun _ => (0 : ℝ) := funext fun x => potOf_nil G x
    rw [e, pullOf_nil, neg_zero, hasGradientAt_iff_hasFDerivAt, map_zero]
    exact hasFDerivAt_const _ _
  | cons p L ih =>
    have e : potOf G (p :: L) = fun x => p.pot G x + potOf G L x := funext fun x => potOf_cons G p L x
    rw [e, pullOf_cons, neg_add, hasGradientAt_iff_hasFDerivAt, map_add]
    exact (p.pot_slope hG x).hasFDerivAt.add ih.hasFDerivAt

/-- **A body**: its stars and its calm charge, each a finite list of round pieces. -/
structure Body where
  stars : List Piece
  calm : List Piece

/-- **The pull of the whole body**, its stars and its calm charge. -/
def Body.pull (b : Body) (G : ℝ) (x : Space) : Space := pullOf G b.stars x + pullOf G b.calm x

/-- The potential of the whole body. -/
def Body.pot (b : Body) (G : ℝ) (x : Space) : ℝ := potOf G b.stars x + potOf G b.calm x

theorem Body.tame (b : Body) {G : ℝ} (hG : 0 ≤ G) : Tame (b.pull G) :=
  (pullOf_tame hG b.stars).add (pullOf_tame hG b.calm)

/-- The pull of a body is the downward slope of its potential. -/
theorem Body.pot_slope (b : Body) {G : ℝ} (hG : 0 ≤ G) (x : Space) :
    HasGradientAt (b.pot G) (-(b.pull G x)) x := by
  unfold Body.pull
  rw [neg_add, hasGradientAt_iff_hasFDerivAt, map_add]
  exact (potOf_slope hG b.stars x).hasFDerivAt.add (potOf_slope hG b.calm x).hasFDerivAt

/-! ## An even ball -/

/-- **An even ball**: middle `c`, mass `m`, edge `R`, the same density everywhere inside. -/
def evenBall (c : Space) (m R : ℝ) (hm : 0 ≤ m) (hR : 0 < R) : Piece where
  c := c
  M r := m * (min r R / R) ^ 3
  R := R
  D := m / R ^ 3
  edge_pos := hR
  nil := by rw [min_eq_left hR.le]; simp
  mono r s hr hrs := by
    have h0 : 0 ≤ min r R := le_min hr hR.le
    have h1 : min r R ≤ min s R := min_le_min_right R hrs
    gcongr
  dens r s hr hrs := by
    have h0 : 0 ≤ min r R := le_min hr hR.le
    have h1 : min s R ^ 3 - min r R ^ 3 ≤ s ^ 3 - r ^ 3 := by
      rcases le_total s R with h | h
      · rw [min_eq_left h, min_eq_left (hrs.trans h)]
      · rw [min_eq_right h]
        rcases le_total r R with h2 | h2
        · rw [min_eq_left h2]; have := pow_le_pow_left₀ hR.le h 3; linarith
        · rw [min_eq_right h2]; have := pow_le_pow_left₀ hr hrs 3; linarith
    calc m * (min s R / R) ^ 3 - m * (min r R / R) ^ 3
        = m / R ^ 3 * (min s R ^ 3 - min r R ^ 3) := by rw [div_pow, div_pow]; ring
      _ ≤ m / R ^ 3 * (s ^ 3 - r ^ 3) := mul_le_mul_of_nonneg_left h1 (by positivity)
  edge r hr := by rw [min_eq_right hr, min_self]

@[simp] theorem evenBall_mass (c : Space) (m R : ℝ) (hm : 0 ≤ m) (hR : 0 < R) :
    (evenBall c m R hm hR).mass = m := by
  show m * (min R R / R) ^ 3 = m
  rw [min_self, div_self hR.ne', one_pow, mul_one]

end
end LCC29
