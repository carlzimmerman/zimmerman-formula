import Mathlib

/-!
# SHO27: cold component and dark energy as two phases of one medium

Units: x = g/a0, energies in a0^2/(8 pi G).  The dark energy is V = 8 pi/kappa^2 (premises P2, Einstein equation, definition
of kappa, as in SHO1).  A phase is given by its pressure as a function of the clock rate m and the field x.
Lean certifies that conclusions follow from premises.  It does not certify the premises.
-/

open Set MeasureTheory intervalIntegral

noncomputable section
namespace SHO27

/-- Twice the integral of the adopted extra pull p = x/(1+x). -/
def G2 (x : ℝ) : ℝ := 2 * (x - Real.log (1 + x))

/-- Dark energy in units a0^2/(8 pi G) for a given kappa (definition of kappa). -/
def Vof (k : ℝ) : ℝ := 8 * Real.pi / k ^ 2

lemma Vof_pos {k : ℝ} (hk : 0 < k) : 0 < Vof k := by unfold Vof; positivity

lemma G2_zero : G2 0 = 0 := by simp [G2]

lemma G2_hasDeriv {x : ℝ} (hx : -1 < x) : HasDerivAt G2 (2 * (x / (1 + x))) x := by
  have h1 : (1 + x) ≠ 0 := by linarith
  have h : HasDerivAt (fun y : ℝ => 1 + y) 1 x := (hasDerivAt_id x).const_add 1
  have h2 := ((hasDerivAt_id x).sub (h.log h1)).const_mul 2
  have e : 2 * (x / (1 + x)) = 2 * (1 - 1 / (1 + x)) := by
    have : x / (1 + x) = 1 - 1 / (1 + x) := by rw [eq_sub_iff_add_eq, ← add_div, add_comm x 1, div_self h1]
    rw [this]
  rw [e]; exact h2

lemma G2_cont : ContinuousOn G2 (Ici 0) := fun x hx =>
  (G2_hasDeriv (by have : (0:ℝ) ≤ x := hx; linarith)).continuousAt.continuousWithinAt

lemma G2_strictMono : StrictMonoOn G2 (Ici 0) := by
  apply strictMonoOn_of_deriv_pos (convex_Ici 0) G2_cont
  intro x hx
  rw [interior_Ici] at hx
  have hx0 : (0:ℝ) < x := hx
  rw [(G2_hasDeriv (by linarith)).deriv]; positivity

/-- Growth: G2 x >= x - 2 for x >= 0 (from ln(1+x) <= (1+x)/2 + 1/2). -/
lemma G2_lower {x : ℝ} (hx : 0 ≤ x) : x - 2 ≤ G2 x := by
  have h := Real.log_le_sub_one_of_pos (show (0:ℝ) < (1 + x) / 2 by linarith)
  rw [Real.log_div (by linarith) (by norm_num)] at h
  have h2 : Real.log 2 < 1 := by have := Real.log_two_lt_d9; linarith
  unfold G2; linarith

/-! ## 1. Equal pressure between the vacuum phase and a pressureless phase -/

/-- At zero field the law phase has pressure -V < 0.  A cold phase with pressure >= 0 is never in balance with it. -/
theorem no_balance_at_zero_field {k D : ℝ} (hk : 0 < k) (hD : 0 ≤ D) : G2 0 - Vof k < D := by
  rw [G2_zero]; have := Vof_pos hk; linarith

/-- Balance with a pressureless phase (P = 0) exists for EVERY kappa, at exactly one field X. -/
theorem balance_every_kappa {k : ℝ} (hk : 0 < k) : ∃! X : ℝ, 0 < X ∧ G2 X - Vof k = 0 := by
  have hV := Vof_pos hk
  have hc : ContinuousOn G2 (Icc 0 (Vof k + 2)) := G2_cont.mono Icc_subset_Ici_self
  have hmem : Vof k ∈ Icc (G2 0) (G2 (Vof k + 2)) := by
    refine ⟨by rw [G2_zero]; exact hV.le, ?_⟩
    have := G2_lower (show (0:ℝ) ≤ Vof k + 2 by linarith); linarith
  obtain ⟨X, hX, hXV⟩ := intermediate_value_Icc (by linarith) hc hmem
  have hX0 : 0 < X := by
    rcases hX.1.lt_or_eq with h | h
    · exact h
    · rw [← h, G2_zero] at hXV; linarith
  refine ⟨X, ⟨hX0, by linarith⟩, ?_⟩
  rintro Z ⟨hZ, hZV⟩
  exact G2_strictMono.injOn (show (0:ℝ) ≤ Z from hZ.le) (show (0:ℝ) ≤ X from hX0.le) (by linarith)

/-- Direction: the law phase has the larger pressure exactly ABOVE the wall. -/
theorem law_wins_above {k X x : ℝ} (hX : 0 < X) (hx : 0 ≤ x) (hb : G2 X - Vof k = 0) :
    0 < G2 x - Vof k ↔ X < x := by
  have h := G2_strictMono.lt_iff_lt (show X ∈ Ici (0:ℝ) from hX.le) (show x ∈ Ici (0:ℝ) from hx)
  rw [← h]; constructor <;> intro h' <;> linarith

/-! ## 2. Dense drops inside the vacuum -/

/-- Two phases at the same rate m with energy = m n - P and the same pressure -V.  For any volume fraction f the mixture has
energy V + m * (mean charge) and pressure -V: a constant plus dust, with no trace of the split. -/
theorem mixture_is_constant_plus_dust (m V n1 n2 f : ℝ) :
    f * (m * n1 - (-V)) + (1 - f) * (m * n2 - (-V)) = V + m * (f * n1 + (1 - f) * n2) := by ring

/-- A constant common to both phases is invisible to the coexistence condition. -/
theorem common_constant_drops_out (P1 P2 : ℝ → ℝ) (V V' m : ℝ) :
    (P1 m - V = P2 m - V) ↔ (P1 m - V' = P2 m - V') := by constructor <;> intro h <;> linarith

/-- An exchange that keeps cold/dark fixed at r > 0 contradicts dust dilution s^3 (s = 1+z) with a constant dark energy. -/
theorem fixed_ratio_is_not_dust {rho0 L r : ℝ} (hL : 0 < L) (hr : 0 < r)
    (h : ∀ s : ℝ, 1 ≤ s → rho0 * s ^ 3 = r * L) : False := by
  have h1 := h 1 le_rfl
  have h2 := h 2 (by norm_num)
  have : 0 < r * L := mul_pos hr hL
  norm_num at h1 h2; linarith

/-! ## 3. A stable medium whose rate is shifted by the SQUARED field cannot carry the law -/

/-- PREMISES: P is the pressure of a stable medium (dn/dm >= 0, so P is convex); the field enters as m + b x^2, either sign of b;
the static sector is G + const, where G' = p and the boost fraction p(x)/x strictly falls between two fields x1 < x2
(true for every law with sqrt(gN a0) at low field and Newton at high field).  These contradict each other. -/
theorem stable_medium_no_law (P G p : ℝ → ℝ) (m b c : ℝ) (hP : ConvexOn ℝ univ P)
    (hlaw : ∀ x > 0, P (m + b * x ^ 2) = 2 * G x + c) (hG : ∀ x > 0, HasDerivAt G (p x) x)
    {x1 x2 : ℝ} (h1 : 0 < x1) (h12 : x1 < x2) (hfall : p x2 / x2 < p x1 / x1) : False := by
  -- h(Y) = P(m + b Y) is convex on Y > 0 and has derivative p(sqrt Y)/sqrt Y
  have hconv : ConvexOn ℝ (Ioi (0:ℝ)) (fun Y => P (m + b * Y)) := by
    refine ⟨convex_Ioi 0, ?_⟩
    intro u _ v _ s t hs ht hst
    have := hP.2 (mem_univ (m + b * u)) (mem_univ (m + b * v)) hs ht hst
    simp only [smul_eq_mul] at this ⊢
    have e : m + b * (s * u + t * v) = s * (m + b * u) + t * (m + b * v) := by
      linear_combination (-m) * hst
    rw [e]; exact this
  have hder : ∀ x > 0, HasDerivAt (fun Y => P (m + b * Y)) (p x / x) (x ^ 2) := by
    intro x hx
    have hs : HasDerivAt Real.sqrt (1 / (2 * √(x ^ 2))) (x ^ 2) := Real.hasDerivAt_sqrt (by positivity)
    rw [Real.sqrt_sq hx.le] at hs
    have hg : HasDerivAt G (p x) (√(x ^ 2)) := by rw [Real.sqrt_sq hx.le]; exact hG x hx
    have hc := ((hg.comp (x ^ 2) hs).const_mul 2).add_const c
    have he : (fun Y => P (m + b * Y)) =ᶠ[nhds (x ^ 2)] fun Y => 2 * (G ∘ Real.sqrt) Y + c := by
      filter_upwards [lt_mem_nhds (show (0:ℝ) < x ^ 2 by positivity)] with Y hY
      have := hlaw (√Y) (Real.sqrt_pos.2 hY)
      rw [Real.sq_sqrt hY.le] at this
      simpa using this
    have := hc.congr_of_eventuallyEq he
    have e : p x / x = 2 * (p x * (1 / (2 * x))) := by
      have := hx.ne'
      rw [mul_one_div, mul_div_assoc', mul_div_mul_left _ _ (two_ne_zero)]
    rw [e]; exact this
  have hx2 : 0 < x2 := h1.trans h12
  have hlt : x1 ^ 2 < x2 ^ 2 := by nlinarith
  have a1 := hconv.le_slope_of_hasDerivAt (show x1 ^ 2 ∈ Ioi (0:ℝ) by simp; positivity)
    (show x2 ^ 2 ∈ Ioi (0:ℝ) by simp; positivity) hlt (hder x1 h1)
  have a2 := hconv.slope_le_of_hasDerivAt (show x1 ^ 2 ∈ Ioi (0:ℝ) by simp; positivity)
    (show x2 ^ 2 ∈ Ioi (0:ℝ) by simp; positivity) hlt (hder x2 hx2)
  linarith

/-- The premise of the last theorem holds for the adopted law at any two fields. -/
theorem adopted_boost_falls {x1 x2 : ℝ} (h1 : 0 < x1) (h12 : x1 < x2) :
    (x2 / (1 + x2)) / x2 < (x1 / (1 + x1)) / x1 := by
  have h2 : 0 < x2 := h1.trans h12
  have e1 : (x1 / (1 + x1)) / x1 = 1 / (1 + x1) := by field_simp
  have e2 : (x2 / (1 + x2)) / x2 = 1 / (1 + x2) := by field_simp
  rw [e1, e2]; exact one_div_lt_one_div_of_lt (by linarith) (by linarith)

/-! ## 4. One equation of state for the cold term and the law: kappa and the share are both free -/

/-- The medium of candidate B6: P(d) = -V + 2[d - ln(1+d)], d = rate excess + size of the field (units of a0). -/
def Pone (V d : ℝ) : ℝ := G2 d - V

/-- MAIN RESULT.  For every kappa > 0 and every mean charge density n in [0, 2) the one medium: (1) has the dark energy of that
kappa as minus its pressure at rest; (2) gives the adopted pull at rest rate; (3) has a density that rises with the rate; (4) has a
rate at which its density at zero field is n.  So its premises tie neither kappa nor the cold share, nor one to the other. -/
theorem one_medium_two_free_numbers {k n : ℝ} (hk : 0 < k) (hn : 0 ≤ n) (hn2 : n < 2) :
    ∃ V : ℝ, k ^ 2 = 8 * Real.pi / V ∧ Pone V 0 = -V ∧
      (∀ x ≥ 0, HasDerivAt (Pone V) (2 * (x / (1 + x))) x) ∧
      StrictMonoOn (fun d => 2 * (d / (1 + d))) (Ici (0:ℝ)) ∧
      ∃ d ≥ 0, HasDerivAt (Pone V) n d := by
  have hd : ∀ x ≥ 0, HasDerivAt (Pone (Vof k)) (2 * (x / (1 + x))) x := fun x hx =>
    (G2_hasDeriv (by linarith [show (0:ℝ) ≤ x from hx])).sub_const _
  refine ⟨Vof k, ?_, ?_, hd, ?_, n / (2 - n), ?_, ?_⟩
  · unfold Vof; have := Real.pi_pos; field_simp
  · simp [Pone, G2_zero]
  · intro a ha b hb hab
    have ha' : (0:ℝ) ≤ a := ha
    have hb' : (0:ℝ) ≤ b := hb
    have : a / (1 + a) < b / (1 + b) := by
      rw [div_lt_div_iff₀ (by linarith) (by linarith)]; nlinarith
    show 2 * (a / (1 + a)) < 2 * (b / (1 + b)); linarith
  · exact div_nonneg hn (by linarith)
  · have h2 : (2 - n) ≠ 0 := by linarith
    have hq : 0 ≤ n / (2 - n) := div_nonneg hn (by linarith)
    have h := hd _ hq
    have e : 2 * (n / (2 - n) / (1 + n / (2 - n))) = n := by
      have : 1 + n / (2 - n) = 2 / (2 - n) := by field_simp; ring
      rw [this]; field_simp
    rwa [e] at h

/-- With a cold density already present (offset c) the total response mu = 1 - p(x+c)/x is positive exactly when x^2 > c (1 - x). -/
theorem cold_density_limits_law {x c : ℝ} (hx : 0 < x) (hc : 0 ≤ c) :
    0 < 1 - ((x + c) / (1 + (x + c))) / x ↔ c * (1 - x) < x ^ 2 := by
  have h : 0 < 1 + (x + c) := by linarith
  have e : 1 - ((x + c) / (1 + (x + c))) / x = (x ^ 2 - c * (1 - x)) / (x * (1 + (x + c))) := by
    field_simp; ring
  rw [e, div_pos_iff_of_pos_right (by positivity)]
  constructor <;> intro h' <;> linarith

/-! ## 5. A dense phase further up the same rising branch gives the wrong sign -/

/-- PREMISES: the pull p never falls up to x; the dense phase has fixed density w >= p(x) and its pressure line 2 w x passes through
zero at zero field; equal pressure at x.  Then V <= 0: no kappa. -/
theorem dense_phase_wrong_sign (p : ℝ → ℝ) (V w x : ℝ) (hx : 0 ≤ x) (hp : MonotoneOn p (Icc 0 x)) (hw : p x ≤ w)
    (hbal : 2 * (∫ s in (0:ℝ)..x, p s) - V = 2 * w * x) : V ≤ 0 := by
  have hint : IntervalIntegrable p volume 0 x := by
    apply MonotoneOn.intervalIntegrable; rwa [uIcc_of_le hx]
  have h : (∫ s in (0:ℝ)..x, p s) ≤ ∫ _ in (0:ℝ)..x, w := by
    apply integral_mono_on hx hint intervalIntegrable_const
    intro s hs
    exact (hp hs (right_mem_Icc.2 hx) hs.2).trans hw
  rw [intervalIntegral.integral_const, smul_eq_mul, sub_zero] at h
  nlinarith

/-! ## 6. The three relations between kappa and the share R miss -/

lemma sq_of_balance {k X : ℝ} (hk : 0 < k) (hb : G2 X - Vof k = 0) : G2 X * k ^ 2 = 8 * Real.pi := by
  have h : G2 X = 8 * Real.pi / k ^ 2 := by unfold Vof at hb; linarith
  rw [h]; field_simp

/-- Wall where the share is used up, X = 1/R.  For any R >= 5 kappa is above 25. -/
theorem relation_supply_end {k R : ℝ} (hk : 0 < k) (hR : 5 ≤ R) (hb : G2 (1 / R) - Vof k = 0) : 25 < k := by
  have hs := sq_of_balance hk hb
  have hR0 : 0 < R := by linarith
  set X := 1 / R with hX
  have hX0 : 0 < X := by positivity
  have hX5 : X ≤ 1 / 5 := one_div_le_one_div_of_le (by norm_num) hR
  -- ln(1+X) >= X - X^2/2, from the derivative
  have hG : G2 X ≤ X ^ 2 := by
    have hm : MonotoneOn (fun y => y ^ 2 - G2 y) (Ici (0:ℝ)) := by
      apply monotoneOn_of_deriv_nonneg (convex_Ici 0)
      · exact (continuous_pow 2).continuousOn.sub G2_cont
      · intro y hy; rw [interior_Ici] at hy
        have hy0 : (0:ℝ) < y := hy
        exact ((hasDerivAt_pow 2 y).sub (G2_hasDeriv (by linarith))).differentiableAt.differentiableWithinAt
      · intro y hy; rw [interior_Ici] at hy
        have hy0 : (0:ℝ) < y := hy
        have hd := (hasDerivAt_pow 2 y).sub (G2_hasDeriv (show -1 < y by linarith))
        have : deriv (fun y => y ^ 2 - G2 y) y = 2 * y - 2 * (y / (1 + y)) := by
          have h' := hd.deriv
          simp only [Nat.cast_ofNat, Nat.add_one_sub_one, pow_one] at h'
          exact h'
        rw [this]
        have : y / (1 + y) ≤ y := div_le_self hy0.le (by linarith)
        linarith
    have := hm (show (0:ℝ) ∈ Ici (0:ℝ) from le_refl (0:ℝ)) (show X ∈ Ici (0:ℝ) from hX0.le) hX0.le
    simp only [G2_zero] at this; linarith
  have hpi := Real.pi_gt_d2
  by_contra hcon
  push Not at hcon
  have h1 : k ^ 2 ≤ 625 := by nlinarith
  have h2 : X ^ 2 ≤ 1 / 25 := by nlinarith
  have h3 : G2 X * k ^ 2 ≤ 1 / 25 * 625 := by
    apply mul_le_mul (hG.trans h2) h1 (by positivity) (by norm_num)
  linarith

/-- Share read as a filling, X = R.  For R between 5 and 6 kappa is above 1.5. -/
theorem relation_filling {k R : ℝ} (hk : 0 < k) (h5 : 5 ≤ R) (h6 : R ≤ 6) (hb : G2 R - Vof k = 0) : 1.5 < k := by
  have hs := sq_of_balance hk hb
  have hl : Real.log 4 ≤ Real.log (1 + R) := Real.log_le_log (by norm_num) (by linarith)
  have h4 : Real.log 4 = 2 * Real.log 2 := by
    rw [show (4:ℝ) = 2 ^ 2 by norm_num, Real.log_pow]; norm_num
  have hl2 := Real.log_two_gt_d9
  have hG : G2 R ≤ 9.3 := by unfold G2; linarith
  have hpi := Real.pi_gt_d2
  by_contra hcon
  push Not at hcon
  have h1 : k ^ 2 ≤ 2.25 := by nlinarith
  have : G2 R * k ^ 2 ≤ 9.3 * 2.25 := mul_le_mul hG h1 (by positivity) (by norm_num)
  linarith

/-- Mean cold density equal to the medium's unit: kappa^2 = 8 pi q with q = cold/dark energy today.  For q >= 0.3 kappa is above 2.7. -/
theorem relation_mean_density {k q : ℝ} (hk : 0 < k) (hq : 0.3 ≤ q) (hb : Vof k * q = 1) : 2.7 < k := by
  have h : k ^ 2 = 8 * Real.pi * q := by unfold Vof at hb; field_simp at hb; linarith
  have hpi := Real.pi_gt_d2
  by_contra hcon
  push Not at hcon
  nlinarith

/-! ## Wrong twins: the true statements above are kept; each altered copy must fail on its own -/

theorem no_balance_at_zero_field_BAD {k D : ℝ} (hk : 0 < k) (hD : 0 ≤ D) : D < G2 0 - Vof k := by
  rw [G2_zero]; have := Vof_pos hk; linarith

theorem balance_every_kappa_BAD {k : ℝ} (hk : 0 < k) : ∃! X : ℝ, 0 < X ∧ G2 X + Vof k = 0 := by
  have hV := Vof_pos hk
  have hc : ContinuousOn G2 (Icc 0 (Vof k + 2)) := G2_cont.mono Icc_subset_Ici_self
  have hmem : Vof k ∈ Icc (G2 0) (G2 (Vof k + 2)) := by
    refine ⟨by rw [G2_zero]; exact hV.le, ?_⟩
    have := G2_lower (show (0:ℝ) ≤ Vof k + 2 by linarith); linarith
  obtain ⟨X, hX, hXV⟩ := intermediate_value_Icc (by linarith) hc hmem
  have hX0 : 0 < X := by
    rcases hX.1.lt_or_eq with h | h
    · exact h
    · rw [← h, G2_zero] at hXV; linarith
  refine ⟨X, ⟨hX0, by linarith⟩, ?_⟩
  rintro Z ⟨hZ, hZV⟩
  exact G2_strictMono.injOn (show (0:ℝ) ≤ Z from hZ.le) (show (0:ℝ) ≤ X from hX0.le) (by linarith)

theorem law_wins_above_BAD {k X x : ℝ} (hX : 0 < X) (hx : 0 ≤ x) (hb : G2 X - Vof k = 0) :
    0 < G2 x - Vof k ↔ x < X := by
  have h := G2_strictMono.lt_iff_lt (show X ∈ Ici (0:ℝ) from hX.le) (show x ∈ Ici (0:ℝ) from hx)
  rw [← h]; constructor <;> intro h' <;> linarith

theorem mixture_is_constant_plus_dust_BAD (m V n1 n2 f : ℝ) :
    f * (m * n1 - (-V)) + (1 - f) * (m * n2 - (-V)) = V + m * (f * n1 + (1 + f) * n2) := by ring

theorem common_constant_drops_out_BAD (P1 P2 : ℝ → ℝ) (V V' m : ℝ) :
    (P1 m - V = P2 m - V) ↔ (P1 m - V' = P2 m + V') := by constructor <;> intro h <;> linarith

theorem fixed_ratio_is_not_dust_BAD {rho0 L r : ℝ} (hL : 0 < L) (hr : 0 < r)
    (h : ∀ s : ℝ, 1 ≤ s → rho0 * s ^ 0 = r * L) : False := by
  have h1 := h 1 le_rfl
  have h2 := h 2 (by norm_num)
  have : 0 < r * L := mul_pos hr hL
  norm_num at h1 h2; linarith

theorem stable_medium_no_law_BAD (P G p : ℝ → ℝ) (m b c : ℝ) (hP : ConvexOn ℝ univ P)
    (hlaw : ∀ x > 0, P (m + b * x ^ 2) = 2 * G x + c) (hG : ∀ x > 0, HasDerivAt G (p x) x)
    {x1 x2 : ℝ} (h1 : 0 < x1) (h12 : x1 < x2) (hfall : p x1 / x1 < p x2 / x2) : False := by
  -- h(Y) = P(m + b Y) is convex on Y > 0 and has derivative p(sqrt Y)/sqrt Y
  have hconv : ConvexOn ℝ (Ioi (0:ℝ)) (fun Y => P (m + b * Y)) := by
    refine ⟨convex_Ioi 0, ?_⟩
    intro u _ v _ s t hs ht hst
    have := hP.2 (mem_univ (m + b * u)) (mem_univ (m + b * v)) hs ht hst
    simp only [smul_eq_mul] at this ⊢
    have e : m + b * (s * u + t * v) = s * (m + b * u) + t * (m + b * v) := by
      linear_combination (-m) * hst
    rw [e]; exact this
  have hder : ∀ x > 0, HasDerivAt (fun Y => P (m + b * Y)) (p x / x) (x ^ 2) := by
    intro x hx
    have hs : HasDerivAt Real.sqrt (1 / (2 * √(x ^ 2))) (x ^ 2) := Real.hasDerivAt_sqrt (by positivity)
    rw [Real.sqrt_sq hx.le] at hs
    have hg : HasDerivAt G (p x) (√(x ^ 2)) := by rw [Real.sqrt_sq hx.le]; exact hG x hx
    have hc := ((hg.comp (x ^ 2) hs).const_mul 2).add_const c
    have he : (fun Y => P (m + b * Y)) =ᶠ[nhds (x ^ 2)] fun Y => 2 * (G ∘ Real.sqrt) Y + c := by
      filter_upwards [lt_mem_nhds (show (0:ℝ) < x ^ 2 by positivity)] with Y hY
      have := hlaw (√Y) (Real.sqrt_pos.2 hY)
      rw [Real.sq_sqrt hY.le] at this
      simpa using this
    have := hc.congr_of_eventuallyEq he
    have e : p x / x = 2 * (p x * (1 / (2 * x))) := by
      have := hx.ne'
      rw [mul_one_div, mul_div_assoc', mul_div_mul_left _ _ (two_ne_zero)]
    rw [e]; exact this
  have hx2 : 0 < x2 := h1.trans h12
  have hlt : x1 ^ 2 < x2 ^ 2 := by nlinarith
  have a1 := hconv.le_slope_of_hasDerivAt (show x1 ^ 2 ∈ Ioi (0:ℝ) by simp; positivity)
    (show x2 ^ 2 ∈ Ioi (0:ℝ) by simp; positivity) hlt (hder x1 h1)
  have a2 := hconv.slope_le_of_hasDerivAt (show x1 ^ 2 ∈ Ioi (0:ℝ) by simp; positivity)
    (show x2 ^ 2 ∈ Ioi (0:ℝ) by simp; positivity) hlt (hder x2 hx2)
  linarith

theorem adopted_boost_falls_BAD {x1 x2 : ℝ} (h1 : 0 < x1) (h12 : x1 < x2) :
    (x1 / (1 + x1)) / x1 < (x2 / (1 + x2)) / x2 := by
  have h2 : 0 < x2 := h1.trans h12
  have e1 : (x1 / (1 + x1)) / x1 = 1 / (1 + x1) := by field_simp
  have e2 : (x2 / (1 + x2)) / x2 = 1 / (1 + x2) := by field_simp
  rw [e1, e2]; exact one_div_lt_one_div_of_lt (by linarith) (by linarith)

theorem one_medium_two_free_numbers_BAD {k n : ℝ} (hk : 0 < k) (hn : 0 ≤ n) (hn2 : n < 2) :
    ∃ V : ℝ, k ^ 2 = 4 * Real.pi / V ∧ Pone V 0 = -V ∧
      (∀ x ≥ 0, HasDerivAt (Pone V) (2 * (x / (1 + x))) x) ∧
      StrictMonoOn (fun d => 2 * (d / (1 + d))) (Ici (0:ℝ)) ∧
      ∃ d ≥ 0, HasDerivAt (Pone V) n d := by
  have hd : ∀ x ≥ 0, HasDerivAt (Pone (Vof k)) (2 * (x / (1 + x))) x := fun x hx =>
    (G2_hasDeriv (by linarith [show (0:ℝ) ≤ x from hx])).sub_const _
  refine ⟨Vof k, ?_, ?_, hd, ?_, n / (2 - n), ?_, ?_⟩
  · unfold Vof; have := Real.pi_pos; field_simp
  · simp [Pone, G2_zero]
  · intro a ha b hb hab
    have ha' : (0:ℝ) ≤ a := ha
    have hb' : (0:ℝ) ≤ b := hb
    have : a / (1 + a) < b / (1 + b) := by
      rw [div_lt_div_iff₀ (by linarith) (by linarith)]; nlinarith
    show 2 * (a / (1 + a)) < 2 * (b / (1 + b)); linarith
  · exact div_nonneg hn (by linarith)
  · have h2 : (2 - n) ≠ 0 := by linarith
    have hq : 0 ≤ n / (2 - n) := div_nonneg hn (by linarith)
    have h := hd _ hq
    have e : 2 * (n / (2 - n) / (1 + n / (2 - n))) = n := by
      have : 1 + n / (2 - n) = 2 / (2 - n) := by field_simp; ring
      rw [this]; field_simp
    rwa [e] at h

theorem cold_density_limits_law_BAD {x c : ℝ} (hx : 0 < x) (hc : 0 ≤ c) :
    0 < 1 - ((x + c) / (1 + (x + c))) / x ↔ c * (1 + x) < x ^ 2 := by
  have h : 0 < 1 + (x + c) := by linarith
  have e : 1 - ((x + c) / (1 + (x + c))) / x = (x ^ 2 - c * (1 - x)) / (x * (1 + (x + c))) := by
    field_simp; ring
  rw [e, div_pos_iff_of_pos_right (by positivity)]
  constructor <;> intro h' <;> linarith

theorem dense_phase_wrong_sign_BAD (p : ℝ → ℝ) (V w x : ℝ) (hx : 0 ≤ x) (hp : MonotoneOn p (Icc 0 x)) (hw : p x ≤ w)
    (hbal : 2 * (∫ s in (0:ℝ)..x, p s) - V = 2 * w * x) : 0 < V := by
  have hint : IntervalIntegrable p volume 0 x := by
    apply MonotoneOn.intervalIntegrable; rwa [uIcc_of_le hx]
  have h : (∫ s in (0:ℝ)..x, p s) ≤ ∫ _ in (0:ℝ)..x, w := by
    apply integral_mono_on hx hint intervalIntegrable_const
    intro s hs
    exact (hp hs (right_mem_Icc.2 hx) hs.2).trans hw
  rw [intervalIntegral.integral_const, smul_eq_mul, sub_zero] at h
  nlinarith

theorem relation_supply_end_BAD {k R : ℝ} (hk : 0 < k) (hR : 5 ≤ R) (hb : G2 (1 / R) - Vof k = 0) : k < 25 := by
  have hs := sq_of_balance hk hb
  have hR0 : 0 < R := by linarith
  set X := 1 / R with hX
  have hX0 : 0 < X := by positivity
  have hX5 : X ≤ 1 / 5 := one_div_le_one_div_of_le (by norm_num) hR
  -- ln(1+X) >= X - X^2/2, from the derivative
  have hG : G2 X ≤ X ^ 2 := by
    have hm : MonotoneOn (fun y => y ^ 2 - G2 y) (Ici (0:ℝ)) := by
      apply monotoneOn_of_deriv_nonneg (convex_Ici 0)
      · exact (continuous_pow 2).continuousOn.sub G2_cont
      · intro y hy; rw [interior_Ici] at hy
        have hy0 : (0:ℝ) < y := hy
        exact ((hasDerivAt_pow 2 y).sub (G2_hasDeriv (by linarith))).differentiableAt.differentiableWithinAt
      · intro y hy; rw [interior_Ici] at hy
        have hy0 : (0:ℝ) < y := hy
        have hd := (hasDerivAt_pow 2 y).sub (G2_hasDeriv (show -1 < y by linarith))
        have : deriv (fun y => y ^ 2 - G2 y) y = 2 * y - 2 * (y / (1 + y)) := by
          have h' := hd.deriv
          simp only [Nat.cast_ofNat, Nat.add_one_sub_one, pow_one] at h'
          exact h'
        rw [this]
        have : y / (1 + y) ≤ y := div_le_self hy0.le (by linarith)
        linarith
    have := hm (show (0:ℝ) ∈ Ici (0:ℝ) from le_refl (0:ℝ)) (show X ∈ Ici (0:ℝ) from hX0.le) hX0.le
    simp only [G2_zero] at this; linarith
  have hpi := Real.pi_gt_d2
  by_contra hcon
  push Not at hcon
  have h1 : k ^ 2 ≤ 625 := by nlinarith
  have h2 : X ^ 2 ≤ 1 / 25 := by nlinarith
  have h3 : G2 X * k ^ 2 ≤ 1 / 25 * 625 := by
    apply mul_le_mul (hG.trans h2) h1 (by positivity) (by norm_num)
  linarith

theorem relation_filling_BAD {k R : ℝ} (hk : 0 < k) (h5 : 5 ≤ R) (h6 : R ≤ 6) (hb : G2 R - Vof k = 0) : k < 1.5 := by
  have hs := sq_of_balance hk hb
  have hl : Real.log 4 ≤ Real.log (1 + R) := Real.log_le_log (by norm_num) (by linarith)
  have h4 : Real.log 4 = 2 * Real.log 2 := by
    rw [show (4:ℝ) = 2 ^ 2 by norm_num, Real.log_pow]; norm_num
  have hl2 := Real.log_two_gt_d9
  have hG : G2 R ≤ 9.3 := by unfold G2; linarith
  have hpi := Real.pi_gt_d2
  by_contra hcon
  push Not at hcon
  have h1 : k ^ 2 ≤ 2.25 := by nlinarith
  have : G2 R * k ^ 2 ≤ 9.3 * 2.25 := mul_le_mul hG h1 (by positivity) (by norm_num)
  linarith

theorem relation_mean_density_BAD {k q : ℝ} (hk : 0 < k) (hq : 0.3 ≤ q) (hb : Vof k * q = 1) : k < 2.7 := by
  have h : k ^ 2 = 8 * Real.pi * q := by unfold Vof at hb; field_simp at hb; linarith
  have hpi := Real.pi_gt_d2
  by_contra hcon
  push Not at hcon
  nlinarith

end SHO27
