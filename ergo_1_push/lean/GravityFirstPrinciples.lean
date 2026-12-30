import Mathlib

/-!
# A conditional first-principles certificate for the calm-pull theory of gravity

This file machine-checks the ALGEBRAIC AND VARIATIONAL CONSEQUENCES of four named
principles. It does not prove that nature obeys them, does not fit data, and does not
certify a covariant field theory. The physical boundary is stated here and in
`FIRST_PRINCIPLES.md`; the empirical boundary is stated in `FALSIFIERS.md`.

* P1 (calm variational family): for a non-negative calm pull `x`, the static free
  energy is `x^3/3 + b*g_N*x^2/2 - a0*g_N*x`, with `a0 > 0`, `b > 0`, `g_N >= 0`.
  Its Euler-Lagrange equation is `x^2 + b*g_N*x = a0*g_N`.
* P2 (one-scale ceiling): the non-negative calm pull is bounded by `a0` and comes
  arbitrarily close to it. No numerical value of `b` is hard-coded, but `b` is
  explicit through P1's root. THEOREM: P2 holds exactly when `b = 1`. Every member
  has natural ceiling `a0/b`, so this is a normalization of the ansatz, not an
  empirical selection.
* P3 (total pull): the observed inward pull is `g = g_N + g_c`.
* P4 (vacuum length): a length `r_s` obeys `r_s^(-2) = G*rho/c^2` and
  `a0 = c^2/(2*r_s)`. It is equivalent to the already-fitted `kappa = 1/2` on the
  stated footing, not an independent numerical prediction or a theorem of GR.

The Lean theorems below derive, rather than assume, the static law
`g_N = g^2/(a0+g)`, its exact BTFR, the free-boundary data, the distinction from
the a0-line, and the vacuum-length corollaries. A non-vacuity witness is included
for each premise group. False twins live in `GravityMUTATE.lean` and must fail.

Allowed foundations are Lean/Mathlib's standard ones only; the build rejects any
extra axiom or hole. No gate word is changed and no physical claim is adopted.
-/

namespace ErgoGravity

open Filter Topology

/-- P1: the one-parameter static calm free-energy family. -/
noncomputable def calmFreeEnergy (a0 b gN x : ℝ) : ℝ :=
  x ^ 3 / 3 + b * gN * x ^ 2 / 2 - a0 * gN * x

/-- The non-negative stationary point of P1. -/
noncomputable def calmRoot (a0 b gN : ℝ) : ℝ :=
  (Real.sqrt (b ^ 2 * gN ^ 2 + 4 * a0 * gN) - b * gN) / 2

/-- The Euler-Lagrange equation of P1. -/
def CalmBalance (a0 b gN gc : ℝ) : Prop :=
  gc ^ 2 + b * gN * gc = a0 * gN

/-- P2: `a0` is a strict ceiling approached arbitrarily closely by the calm pull.
No galaxy law or target value of `b` occurs in this definition. -/
def CalmCeiling (a0 b : ℝ) : Prop :=
  (∀ gN : ℝ, 0 ≤ gN → calmRoot a0 b gN < a0) ∧
  (∀ ε : ℝ, 0 < ε → ∃ gN : ℝ, 0 ≤ gN ∧ a0 - ε < calmRoot a0 b gN)

/-- The a0-line is retained only as a rival to be excluded, never as the law. -/
def A0Line (a0 gN g : ℝ) : Prop := g ^ 2 = gN ^ 2 + a0 * gN

/-- P4: the vacuum-length law. -/
def VacuumLengthLaw (c G rho rs a0 : ℝ) : Prop :=
  0 < c ∧ 0 < G ∧ 0 < rho ∧ 0 < rs ∧
  a0 = c ^ 2 / (2 * rs) ∧ 1 / rs ^ 2 = G * rho / c ^ 2

/-- Dimensionless acceleration coefficient on the chosen footing. -/
noncomputable def kappaOf (c G rho a0 : ℝ) : ℝ :=
  a0 / (c * Real.sqrt (G * rho))

/-- The framework's positive `Z = 2*sqrt(8*pi/3)`. -/
noncomputable def zimmermanZ : ℝ := 2 * Real.sqrt (8 * Real.pi / 3)

/-- Kottler/Schwarzschild-de Sitter lapse, used only for a negative control. -/
noncomputable def kottlerLapse (G M c Λ r : ℝ) : ℝ :=
  1 - 2 * G * M / (c ^ 2 * r) - Λ * r ^ 2 / 3

/-! ## 1. The variational family and its unique non-negative minimizer -/

/-- P1's Euler-Lagrange expression is the derivative of its free energy. -/
theorem freeEnergy_hasDerivAt (a0 b gN x : ℝ) :
    HasDerivAt (fun y : ℝ => calmFreeEnergy a0 b gN y)
      (x ^ 2 + b * gN * x - a0 * gN) x := by
  unfold calmFreeEnergy
  have h1 := ((hasDerivAt_id x).pow 3).div_const 3
  have h2 := ((hasDerivAt_id x).pow 2).const_mul (b * gN / 2)
  have h3 := (hasDerivAt_id x).const_mul (a0 * gN)
  convert (h1.add h2).sub h3 using 1 <;> try rfl
  all_goals simp only [id_eq]
  all_goals first | (funext y; dsimp; ring) | ring

/-- The derivative vanishes exactly on the balance surface. -/
theorem stationary_iff_balance (a0 b gN x : ℝ) :
    deriv (fun y : ℝ => calmFreeEnergy a0 b gN y) x = 0 ↔
      CalmBalance a0 b gN x := by
  rw [(freeEnergy_hasDerivAt a0 b gN x).deriv]
  exact sub_eq_zero

/-- Exact free-energy gap about any stationary point. -/
theorem freeEnergy_gap (a0 b gN c x : ℝ)
    (hstat : CalmBalance a0 b gN c) :
    6 * (calmFreeEnergy a0 b gN x - calmFreeEnergy a0 b gN c) =
      (x - c) ^ 2 * (2 * x + 4 * c + 3 * b * gN) := by
  unfold calmFreeEnergy
  unfold CalmBalance at hstat
  rw [← hstat]
  ring

/-- The non-negative stationary point is the unique global minimizer on `x >= 0`. -/
theorem stationary_unique_minimizer {a0 b gN gc : ℝ}
    (ha0 : 0 < a0) (hb : 0 < b) (hgN : 0 ≤ gN)
    (hgc : 0 ≤ gc) (hstat : CalmBalance a0 b gN gc) :
    (∀ x : ℝ, 0 ≤ x → calmFreeEnergy a0 b gN gc ≤ calmFreeEnergy a0 b gN x) ∧
    (∀ x : ℝ, 0 ≤ x → CalmBalance a0 b gN x → x = gc) := by
  constructor
  · intro x hx
    have hgap := freeEnergy_gap a0 b gN gc x hstat
    have hfac : 0 ≤ (x - gc) ^ 2 * (2 * x + 4 * gc + 3 * b * gN) := by
      have hnonneg : 0 ≤ 2 * x + 4 * gc + 3 * b * gN := by
        have : 0 ≤ b * gN := mul_nonneg hb.le hgN
        nlinarith [sq_nonneg (x - gc)]
      positivity
    nlinarith
  · intro x hx hxstat
    unfold CalmBalance at hstat hxstat
    have hfactor : (x - gc) * (x + gc + b * gN) = 0 := by
      nlinarith
    rcases mul_eq_zero.mp hfactor with h | h
    · linarith
    · have hbg : 0 ≤ b * gN := mul_nonneg hb.le hgN
      have hx0 : x = 0 := by nlinarith
      have hgc0 : gc = 0 := by nlinarith
      linarith

/-! ## 2. The explicit calm root and its two-sided bounds -/

theorem calmRoot_zero (a0 b : ℝ) : calmRoot a0 b 0 = 0 := by
  unfold calmRoot
  norm_num

theorem calmRoot_nonneg {a0 b gN : ℝ}
    (ha0 : 0 < a0) (hb : 0 < b) (hgN : 0 ≤ gN) :
    0 ≤ calmRoot a0 b gN := by
  unfold calmRoot
  have hsq : (b * gN) ^ 2 ≤ b ^ 2 * gN ^ 2 + 4 * a0 * gN := by
    have : 0 ≤ a0 * gN := mul_nonneg ha0.le hgN
    nlinarith
  have h := Real.sqrt_le_sqrt hsq
  rw [Real.sqrt_sq (mul_nonneg hb.le hgN)] at h
  linarith

theorem calmRoot_pos {a0 b gN : ℝ}
    (ha0 : 0 < a0) (hb : 0 < b) (hgN : 0 < gN) :
    0 < calmRoot a0 b gN := by
  unfold calmRoot
  have hsq : (b * gN) ^ 2 < b ^ 2 * gN ^ 2 + 4 * a0 * gN := by
    have : 0 < a0 * gN := mul_pos ha0 hgN
    nlinarith
  have h := Real.sqrt_lt_sqrt (sq_nonneg (b * gN)) hsq
  rw [Real.sqrt_sq (mul_nonneg hb.le hgN.le)] at h
  linarith

theorem calmRoot_balance {a0 b gN : ℝ}
    (ha0 : 0 < a0) (hb : 0 < b) (hgN : 0 ≤ gN) :
    CalmBalance a0 b gN (calmRoot a0 b gN) := by
  unfold CalmBalance calmRoot
  have hrad : 0 ≤ b ^ 2 * gN ^ 2 + 4 * a0 * gN := by
    have h1 : 0 ≤ b ^ 2 * gN ^ 2 := by positivity
    have h2 : 0 ≤ a0 * gN := mul_nonneg ha0.le hgN
    nlinarith
  have hsq := Real.sq_sqrt hrad
  nlinarith

/-- Every non-negative stationary point is the displayed root. -/
theorem eq_calmRoot_of_balance {a0 b gN gc : ℝ}
    (ha0 : 0 < a0) (hb : 0 < b) (hgN : 0 ≤ gN)
    (hgc : 0 ≤ gc) (hstat : CalmBalance a0 b gN gc) :
    gc = calmRoot a0 b gN := by
  unfold CalmBalance at hstat
  unfold calmRoot
  have hquad : (2 * gc + b * gN) ^ 2 = b ^ 2 * gN ^ 2 + 4 * a0 * gN := by
    nlinarith
  have hnonneg : 0 ≤ 2 * gc + b * gN := by
    have : 0 ≤ b * gN := mul_nonneg hb.le hgN
    linarith
  have hsqrt : Real.sqrt (b ^ 2 * gN ^ 2 + 4 * a0 * gN) = 2 * gc + b * gN := by
    rw [← hquad, Real.sqrt_sq hnonneg]
  linarith

/-- For `g_N > 0`, the calm root is strictly below its asymptotic ceiling `a0/b`. -/
theorem calmRoot_lt_inv_mul {a0 b gN : ℝ}
    (ha0 : 0 < a0) (hb : 0 < b) (hgN : 0 < gN) :
    calmRoot a0 b gN < a0 / b := by
  have hgc : 0 ≤ calmRoot a0 b gN := calmRoot_nonneg ha0 hb hgN.le
  have hbal := calmRoot_balance ha0 hb hgN.le
  unfold CalmBalance at hbal
  have hgcpos : 0 < calmRoot a0 b gN := by
    by_contra hn
    have hz : calmRoot a0 b gN = 0 := le_antisymm (le_of_not_gt hn) hgc
    rw [hz] at hbal
    have haz : a0 * gN = 0 := by nlinarith
    exact (mul_ne_zero ha0.ne' hgN.ne') haz
  have hprod : b * gN * calmRoot a0 b gN < a0 * gN := by
    nlinarith [sq_pos_of_pos hgcpos]
  have hbgc : b * calmRoot a0 b gN < a0 := by
    by_contra hn
    have hge : a0 ≤ b * calmRoot a0 b gN := le_of_not_gt hn
    have hmul : a0 * gN ≤ b * calmRoot a0 b gN * gN :=
      mul_le_mul_of_nonneg_right hge hgN.le
    nlinarith
  exact (lt_div_iff₀ hb).2 (by nlinarith)

/-- A lower bound that approaches `a0/b` as `g_N` grows. -/
theorem inv_mul_lower_bound {a0 b gN : ℝ}
    (ha0 : 0 < a0) (hb : 0 < b) (hgN : 0 < gN) :
    a0 * b * gN / (a0 + b ^ 2 * gN) < calmRoot a0 b gN := by
  have hgc : 0 < calmRoot a0 b gN := calmRoot_pos ha0 hb hgN
  have hbal := calmRoot_balance ha0 hb hgN.le
  unfold CalmBalance at hbal
  have hupper : b * calmRoot a0 b gN < a0 := by
    have h := (lt_div_iff₀ hb).mp (calmRoot_lt_inv_mul ha0 hb hgN)
    nlinarith
  have hden : 0 < a0 + b ^ 2 * gN := by positivity
  apply (div_lt_iff₀ hden).2
  have hkey : 0 < calmRoot a0 b gN * (a0 - b * calmRoot a0 b gN) :=
    mul_pos hgc (sub_pos.mpr hupper)
  have hid : calmRoot a0 b gN * (a0 + b ^ 2 * gN) - a0 * b * gN =
      calmRoot a0 b gN * (a0 - b * calmRoot a0 b gN) := by
    have hz : a0 * gN - (calmRoot a0 b gN ^ 2 +
        b * gN * calmRoot a0 b gN) = 0 := by linarith
    calc
      calmRoot a0 b gN * (a0 + b ^ 2 * gN) - a0 * b * gN =
          calmRoot a0 b gN * (a0 - b * calmRoot a0 b gN) -
            b * (a0 * gN - (calmRoot a0 b gN ^ 2 +
              b * gN * calmRoot a0 b gN)) := by ring
      _ = calmRoot a0 b gN * (a0 - b * calmRoot a0 b gN) := by rw [hz]; ring
  nlinarith

/-! ## 3. The one-scale ceiling selects `b = 1` (and nothing else does) -/

/-- SELECTION: the one-scale ceiling is equivalent to `b = 1`. -/
theorem ceiling_iff_b_eq_one {a0 b : ℝ} (ha0 : 0 < a0) (hb : 0 < b) :
    CalmCeiling a0 b ↔ b = 1 := by
  constructor
  · intro hceil
    rcases hceil with ⟨hupper, happroach⟩
    by_contra hne
    rcases lt_or_gt_of_ne hne with hblt | hbgt
    · have hden : 0 < b * (1 - b) := mul_pos hb (sub_pos.mpr hblt)
      let gN : ℝ := 2 * a0 / (b * (1 - b))
      have hgN : 0 < gN := by
        dsimp [gN]
        positivity
      have hlow := inv_mul_lower_bound ha0 hb hgN
      have hfrac : a0 < a0 * b * gN / (a0 + b ^ 2 * gN) := by
        have hden2 : 0 < a0 + b ^ 2 * gN := by positivity
        apply (lt_div_iff₀ hden2).2
        dsimp [gN]
        have hb1 : (1 : ℝ) - b ≠ 0 := by linarith
        field_simp [ha0.ne', hb.ne', hb1]
        nlinarith
      have hup := hupper gN hgN.le
      linarith
    · have hbpos : 0 < b := hb
      have heps : 0 < a0 - a0 / b := by
        have : a0 / b < a0 := (div_lt_iff₀ hbpos).2 (by nlinarith)
        linarith
      rcases happroach (a0 - a0 / b) heps with ⟨gN, hgN, hnear⟩
      have hval : a0 - (a0 - a0 / b) = a0 / b := by ring
      rw [hval] at hnear
      by_cases hg0 : gN = 0
      · rw [hg0, calmRoot_zero] at hnear
        have : 0 < a0 / b := div_pos ha0 hbpos
        linarith
      · have hgpos : 0 < gN := lt_of_le_of_ne hgN (Ne.symm hg0)
        have hup := calmRoot_lt_inv_mul ha0 hbpos hgpos
        linarith
  · intro hb1
    subst b
    constructor
    · intro gN hgN
      by_cases hg0 : gN = 0
      · rw [hg0, calmRoot_zero]
        exact ha0
      · have hgpos : 0 < gN := lt_of_le_of_ne hgN (Ne.symm hg0)
        have h := calmRoot_lt_inv_mul ha0 (by norm_num : (0 : ℝ) < 1) hgpos
        simpa using h
    · intro ε hε
      let gN : ℝ := a0 ^ 2 / ε
      have hgN : 0 < gN := by
        dsimp [gN]
        positivity
      refine ⟨gN, hgN.le, ?_⟩
      have hlow := inv_mul_lower_bound ha0 (by norm_num : (0 : ℝ) < 1) hgN
      have hfrac : a0 - ε < a0 * 1 * gN / (a0 + 1 ^ 2 * gN) := by
        have hden : 0 < a0 + gN := by positivity
        have hid : a0 - a0 * gN / (a0 + gN) = a0 ^ 2 / (a0 + gN) := by
          field_simp [hden.ne']
          <;> ring
        have hlt : a0 ^ 2 / (a0 + gN) < ε := by
          apply (div_lt_iff₀ hden).2
          dsimp [gN]
          have ha0' : a0 ≠ 0 := ha0.ne'
          have heps' : ε ≠ 0 := hε.ne'
          field_simp [ha0', heps']
          <;> nlinarith
        have heq : a0 * 1 * gN / (a0 + 1 ^ 2 * gN) = a0 * gN / (a0 + gN) := by ring
        rw [heq]
        linarith
      exact lt_trans hfrac hlow

/-- INDEPENDENCE: every `b > 0` supplies a non-negative stationary free-energy
minimizer; the ceiling is the extra condition that removes `b != 1`. -/
theorem family_without_ceiling {a0 b gN : ℝ}
    (ha0 : 0 < a0) (hb : 0 < b) (hgN : 0 ≤ gN) :
    0 ≤ calmRoot a0 b gN ∧
      CalmBalance a0 b gN (calmRoot a0 b gN) ∧
      (b ≠ 1 → ¬ CalmCeiling a0 b) := by
  refine ⟨calmRoot_nonneg ha0 hb hgN, calmRoot_balance ha0 hb hgN, ?_⟩
  intro hb1 hceil
  exact hb1 ((ceiling_iff_b_eq_one ha0 hb).mp hceil)

/-- EXISTENCE + UNIQUENESS: every member of P1 has one non-negative global
minimizer, namely `calmRoot`. The ceiling is not needed for this statement. -/
theorem exists_unique_calm_minimizer {a0 b gN : ℝ}
    (ha0 : 0 < a0) (hb : 0 < b) (hgN : 0 ≤ gN) :
    ∃ gc : ℝ, 0 ≤ gc ∧ CalmBalance a0 b gN gc ∧
      (∀ x : ℝ, 0 ≤ x → calmFreeEnergy a0 b gN gc ≤ calmFreeEnergy a0 b gN x) ∧
      (∀ x : ℝ, 0 ≤ x → CalmBalance a0 b gN x → x = gc) := by
  have hgc : 0 ≤ calmRoot a0 b gN := calmRoot_nonneg ha0 hb hgN
  have hbal : CalmBalance a0 b gN (calmRoot a0 b gN) :=
    calmRoot_balance ha0 hb hgN
  exact ⟨calmRoot a0 b gN, hgc, hbal,
    stationary_unique_minimizer ha0 hb hgN hgc hbal⟩

/-- Any non-negative global minimizer of the calm free energy is the explicit root.
This is uniqueness among all global minimizers, not only among stationary points. -/
theorem global_minimizer_eq_calmRoot {a0 b gN x : ℝ}
    (ha0 : 0 < a0) (hb : 0 < b) (hgN : 0 ≤ gN) (hx : 0 ≤ x)
    (hmin : ∀ z : ℝ, 0 ≤ z →
      calmFreeEnergy a0 b gN x ≤ calmFreeEnergy a0 b gN z) :
    x = calmRoot a0 b gN := by
  have hc : 0 ≤ calmRoot a0 b gN := calmRoot_nonneg ha0 hb hgN
  have hbal : CalmBalance a0 b gN (calmRoot a0 b gN) :=
    calmRoot_balance ha0 hb hgN
  have hcmin : ∀ z : ℝ, 0 ≤ z →
      calmFreeEnergy a0 b gN (calmRoot a0 b gN) ≤ calmFreeEnergy a0 b gN z :=
    (stationary_unique_minimizer ha0 hb hgN hc hbal).1
  have heq : calmFreeEnergy a0 b gN x = calmFreeEnergy a0 b gN (calmRoot a0 b gN) :=
    le_antisymm (hmin _ hc) (hcmin x hx)
  have hgap := freeEnergy_gap a0 b gN (calmRoot a0 b gN) x hbal
  rw [heq, sub_self, mul_zero] at hgap
  have hprod : (x - calmRoot a0 b gN) ^ 2 *
      (2 * x + 4 * calmRoot a0 b gN + 3 * b * gN) = 0 := hgap.symm
  have hbg : 0 ≤ b * gN := mul_nonneg hb.le hgN
  have hfac : 0 ≤ 2 * x + 4 * calmRoot a0 b gN + 3 * b * gN := by
    nlinarith
  rcases mul_eq_zero.mp hprod with hsq | hzero
  · have hxc : x - calmRoot a0 b gN = 0 := by
      nlinarith [sq_nonneg (x - calmRoot a0 b gN)]
    linarith
  · have hx0 : x = 0 := by nlinarith
    have hc0 : calmRoot a0 b gN = 0 := by nlinarith
    rw [hx0, hc0]

/-- Existence and uniqueness of the non-negative global minimizer, with the full
strong conclusion: every other non-negative global minimizer is equal to it. -/
theorem exists_unique_global_minimizer {a0 b gN : ℝ}
    (ha0 : 0 < a0) (hb : 0 < b) (hgN : 0 ≤ gN) :
    ∃ gc : ℝ, 0 ≤ gc ∧
      (∀ x : ℝ, 0 ≤ x → calmFreeEnergy a0 b gN gc ≤ calmFreeEnergy a0 b gN x) ∧
      (∀ y : ℝ, 0 ≤ y →
        (∀ x : ℝ, 0 ≤ x → calmFreeEnergy a0 b gN y ≤ calmFreeEnergy a0 b gN x) →
        y = gc) := by
  have hc : 0 ≤ calmRoot a0 b gN := calmRoot_nonneg ha0 hb hgN
  have hbal : CalmBalance a0 b gN (calmRoot a0 b gN) :=
    calmRoot_balance ha0 hb hgN
  refine ⟨calmRoot a0 b gN, hc,
    (stationary_unique_minimizer ha0 hb hgN hc hbal).1, ?_⟩
  intro y hy hymin
  exact global_minimizer_eq_calmRoot ha0 hb hgN hy hymin

/-! ## 4. The static law, exact BTFR, and the exclusion of the a0-line -/

/-- P3: total pull. -/
def totalPull (gN gc : ℝ) : ℝ := gN + gc

/-- MAIN STATIC THEOREM: P1 + P2 + P3 force the record's form-B law. -/
theorem formB_of_balance {a0 gN gc : ℝ}
    (ha0 : 0 < a0) (hgN : 0 ≤ gN) (hgc : 0 ≤ gc)
    (hbal : CalmBalance a0 1 gN gc) :
    gN = totalPull gN gc ^ 2 / (a0 + totalPull gN gc) := by
  unfold totalPull
  have hden : a0 + (gN + gc) ≠ 0 := by nlinarith
  apply (eq_div_iff hden).2
  unfold CalmBalance at hbal
  nlinarith

theorem formB_cross_multiplied {a0 gN gc : ℝ}
    (ha0 : 0 < a0) (hgN : 0 ≤ gN) (hgc : 0 ≤ gc)
    (hbal : CalmBalance a0 1 gN gc) :
    totalPull gN gc ^ 2 = gN * (a0 + totalPull gN gc) := by
  have h := formB_of_balance ha0 hgN hgc hbal
  unfold totalPull at h ⊢
  have hden : a0 + (gN + gc) ≠ 0 := by nlinarith
  apply (eq_div_iff hden).mp at h
  nlinarith

/-- Exact bounds behind the Newtonian and deep-MOND readings. -/
theorem calm_exact_bounds {a0 gN gc : ℝ}
    (ha0 : 0 < a0) (hgN : 0 < gN) (hgc : 0 ≤ gc)
    (hbal : CalmBalance a0 1 gN gc) :
    gc < a0 ∧ gc ^ 2 < a0 * gN ∧
      gN ≤ totalPull gN gc ∧ totalPull gN gc < gN + a0 := by
  have hgcpos : 0 < gc := by
    by_contra hn
    have hz : gc = 0 := le_antisymm (le_of_not_gt hn) hgc
    unfold CalmBalance at hbal
    rw [hz] at hbal
    nlinarith [mul_pos ha0 hgN]
  have hroot : gc = calmRoot a0 1 gN :=
    eq_calmRoot_of_balance ha0 (by norm_num : (0 : ℝ) < 1) hgN.le hgc hbal
  have hlt : gc < a0 := by
    have h := calmRoot_lt_inv_mul ha0 (by norm_num : (0 : ℝ) < 1) hgN
    rw [← hroot] at h
    simpa using h
  have hsquare : gc ^ 2 < a0 * gN := by
    unfold CalmBalance at hbal
    nlinarith [mul_pos hgN hgcpos]
  exact ⟨hlt, hsquare, by unfold totalPull; linarith,
    by unfold totalPull; linarith⟩

/-- Exact BTFR: no weak-field approximation is used. -/
theorem exact_btfr {a0 gN gc G M r v : ℝ}
    (ha0 : 0 < a0) (hgN : 0 ≤ gN) (hgc : 0 ≤ gc)
    (hr : 0 < r) (hbal : CalmBalance a0 1 gN gc)
    (hnewton : gN = G * M / r ^ 2)
    (horbit : v ^ 2 = r * totalPull gN gc) :
    v ^ 4 = G * M * (a0 + totalPull gN gc) := by
  have hcross := formB_cross_multiplied ha0 hgN hgc hbal
  have hr2 : r ^ 2 ≠ 0 := by positivity
  have hgm : r ^ 2 * gN = G * M := by
    rw [hnewton]
    field_simp [hr2]
  have hv4 : v ^ 4 = r ^ 2 * totalPull gN gc ^ 2 := by
    have h := congrArg (fun y : ℝ => y ^ 2) horbit
    nlinarith
  rw [hcross] at hv4
  calc
    v ^ 4 = r ^ 2 * (gN * (a0 + totalPull gN gc)) := hv4
    _ = (r ^ 2 * gN) * (a0 + totalPull gN gc) := by ring
    _ = G * M * (a0 + totalPull gN gc) := by rw [hgm]

/-- The exact BTFR correction factor is `1 + g/a0`, not `1 + g_N/a0`. -/
theorem exact_btfr_correction {a0 gN gc G M r v : ℝ}
    (ha0 : 0 < a0) (hgN : 0 ≤ gN) (hgc : 0 ≤ gc)
    (hr : 0 < r) (hbal : CalmBalance a0 1 gN gc)
    (hnewton : gN = G * M / r ^ 2)
    (horbit : v ^ 2 = r * totalPull gN gc) :
    v ^ 4 = G * M * a0 * (1 + totalPull gN gc / a0) := by
  have h := exact_btfr ha0 hgN hgc hr hbal hnewton horbit
  have hrewrite : G * M * (a0 + totalPull gN gc) =
      G * M * a0 * (1 + totalPull gN gc / a0) := by
    field_simp [ha0.ne']
    <;> ring
  rw [← hrewrite]
  exact h

/-- The rival a0-line's exact BTFR correction is instead `1 + g_N/a0`.
This makes the distinction observable without a weak-field expansion. -/
theorem a0line_btfr_correction {a0 gN g G M r v : ℝ}
    (ha0 : 0 < a0) (hgN : 0 < gN) (hr : 0 < r)
    (hline : A0Line a0 gN g)
    (hnewton : gN = G * M / r ^ 2)
    (horbit : v ^ 2 = r * g) :
    v ^ 4 = G * M * a0 * (1 + gN / a0) := by
  have hr2 : r ^ 2 ≠ 0 := by positivity
  have hgm : r ^ 2 * gN = G * M := by
    rw [hnewton]
    field_simp [hr2]
  have hv4 : v ^ 4 = r ^ 2 * g ^ 2 := by
    have h := congrArg (fun y : ℝ => y ^ 2) horbit
    nlinarith
  unfold A0Line at hline
  rw [hline] at hv4
  have hfactor : r ^ 2 * (gN ^ 2 + a0 * gN) = G * M * (gN + a0) := by
    calc
      r ^ 2 * (gN ^ 2 + a0 * gN) = (r ^ 2 * gN) * gN + a0 * (r ^ 2 * gN) := by ring
      _ = G * M * (gN + a0) := by rw [hgm]; ring
  rw [hfactor] at hv4
  have hrewrite : G * M * (gN + a0) = G * M * a0 * (1 + gN / a0) := by
    field_simp [ha0.ne']
    <;> ring
  rw [← hrewrite]
  exact hv4

/-- RIVAL EXCLUSION: a positive-baryon solution cannot satisfy both form B and
the a0-line. The two kernels are not the same equation in different notation. -/
theorem formB_not_a0line {a0 gN gc : ℝ}
    (ha0 : 0 < a0) (hgN : 0 < gN) (hgc : 0 ≤ gc)
    (hbal : CalmBalance a0 1 gN gc) :
    ¬ A0Line a0 gN (totalPull gN gc) := by
  intro hline
  have hcross := formB_cross_multiplied ha0 hgN.le hgc hbal
  unfold A0Line at hline
  unfold totalPull at hcross hline
  have hz : gN * gc = 0 := by nlinarith
  have hgc0 : gc = 0 := by
    rcases mul_eq_zero.mp hz with h | h
    · exact (hgN.ne' h).elim
    · exact h
  unfold CalmBalance at hbal
  rw [hgc0] at hbal
  nlinarith

/-! ## 5. The exact free-boundary data and its shell-mass ratio -/

/-- At `g_c = D0*a0`, the ordinary pull and total pull at the edge are exact. -/
theorem edge_pulls {a0 gN gc D0 : ℝ}
    (ha0 : 0 < a0) (hD0 : 0 < D0) (hD01 : D0 < 1)
    (hgc : gc = D0 * a0) (hbal : CalmBalance a0 1 gN gc) :
    gN = a0 * D0 ^ 2 / (1 - D0) ∧
      totalPull gN gc = a0 * D0 / (1 - D0) := by
  have hden : (1 : ℝ) - D0 ≠ 0 := by linarith
  have hgn : gN = a0 * D0 ^ 2 / (1 - D0) := by
    apply (eq_div_iff hden).2
    unfold CalmBalance at hbal
    rw [hgc] at hbal
    have ha0' : a0 ≠ 0 := ha0.ne'
    apply (mul_left_cancel₀ ha0')
    nlinarith
  constructor
  · exact hgn
  · unfold totalPull
    rw [hgn, hgc]
    field_simp [hden]
    <;> ring

/-- The spherical shell and baryon masses have the ratio of their pulls. -/
theorem shell_baryon_ratio {G re Mb Ms gN gc : ℝ}
    (hG : 0 < G) (hre : 0 < re) (hgN : 0 < gN)
    (hMb : Mb = re ^ 2 * gN / G) (hMs : Ms = re ^ 2 * gc / G) :
    Ms / Mb = gc / gN := by
  have hre2 : re ^ 2 ≠ 0 := by positivity
  have hG' : G ≠ 0 := hG.ne'
  have hgN' : gN ≠ 0 := hgN.ne'
  rw [hMb, hMs]
  field_simp [hre2, hG', hgN']
  <;> ring

/-- At the free boundary the shell-to-baryon ratio is `(1-D0)/D0`. -/
theorem edge_shell_ratio {a0 gN gc D0 : ℝ}
    (ha0 : 0 < a0) (hgN : 0 < gN) (hD0 : 0 < D0) (hD01 : D0 < 1)
    (hgc : gc = D0 * a0) (hbal : CalmBalance a0 1 gN gc) :
    gc / gN = (1 - D0) / D0 := by
  have hgn := (edge_pulls ha0 hD0 hD01 hgc hbal).1
  have hden : (1 : ℝ) - D0 ≠ 0 := by linarith
  have hD0' : D0 ≠ 0 := hD0.ne'
  rw [hgn, hgc]
  field_simp [hden, hD0', ha0.ne']
  <;> ring

/-- The free-boundary radius follows from the edge pull and the explicit spherical
mass bookkeeping hypothesis `Mb = re^2*gN/G`; that bookkeeping is a named
premise, not a hidden consequence of GR. -/
theorem edge_radius_sq {a0 G Mb re D0 : ℝ}
    (ha0 : 0 < a0) (hG : 0 < G) (hD0 : 0 < D0) (hD01 : D0 < 1)
    (hMb : Mb = re ^ 2 * (a0 * D0 ^ 2 / (1 - D0)) / G) :
    re ^ 2 = G * Mb / a0 * (1 - D0) / D0 ^ 2 := by
  have hden : (1 : ℝ) - D0 ≠ 0 := by linarith
  rw [hMb]
  field_simp [ha0.ne', hG.ne', hD0.ne', hden]
  <;> ring

/-! ## 6. One integrated static theorem and its non-vacuity witness -/

/-- The static chain in one implication. Every physical input is an explicit
hypothesis; the conclusion is derived mathematics, not a fit. -/
theorem certified_static_chain {a0 b gN gc G M r v D0 : ℝ}
    (ha0 : 0 < a0) (hb : 0 < b) (hceil : CalmCeiling a0 b)
    (hgN : 0 ≤ gN) (hgc : 0 ≤ gc) (hbal : CalmBalance a0 b gN gc)
    (hr : 0 < r) (hnewton : gN = G * M / r ^ 2)
    (horbit : v ^ 2 = r * totalPull gN gc)
    (hD0 : 0 < D0) (hD01 : D0 < 1) (hedge : gc = D0 * a0) :
    b = 1 ∧
    gN = totalPull gN gc ^ 2 / (a0 + totalPull gN gc) ∧
    v ^ 4 = G * M * a0 * (1 + totalPull gN gc / a0) ∧
    gN = a0 * D0 ^ 2 / (1 - D0) ∧
    totalPull gN gc = a0 * D0 / (1 - D0) := by
  have hb1 : b = 1 := (ceiling_iff_b_eq_one ha0 hb).mp hceil
  subst b
  have hlaw := formB_of_balance ha0 hgN hgc hbal
  have hbtfr := exact_btfr_correction ha0 hgN hgc hr hbal hnewton horbit
  have hedges := edge_pulls ha0 hD0 hD01 hedge hbal
  exact ⟨rfl, hlaw, hbtfr, hedges.1, hedges.2⟩

/-- The static premise group is satisfiable, so the master implication is not
vacuous. The witness is `a0=2, b=1, g_N=g_c=G=M=r=1, v=sqrt(2), D0=1/2`. -/
theorem static_premises_nonvacuous :
    ∃ a0 b gN gc G M r v D0 : ℝ,
      0 < a0 ∧ 0 < b ∧ CalmCeiling a0 b ∧ 0 ≤ gN ∧ 0 ≤ gc ∧
      CalmBalance a0 b gN gc ∧ 0 < r ∧ gN = G * M / r ^ 2 ∧
      v ^ 2 = r * totalPull gN gc ∧ 0 < D0 ∧ D0 < 1 ∧ gc = D0 * a0 := by
  have hceil : CalmCeiling (2 : ℝ) 1 :=
    (ceiling_iff_b_eq_one (by norm_num : (0 : ℝ) < 2)
      (by norm_num : (0 : ℝ) < 1)).mpr rfl
  have htwo : (Real.sqrt 2) ^ 2 = (2 : ℝ) := Real.sq_sqrt (by norm_num)
  refine ⟨2, 1, 1, 1, 1, 1, 1, Real.sqrt 2, 1 / 2,
    by norm_num, by norm_num, hceil, by norm_num, by norm_num,
    by norm_num [CalmBalance], by norm_num, by norm_num,
    by norm_num [totalPull, htwo], by norm_num, by norm_num, by norm_num⟩

/-- The edge and spherical-bookkeeping premises are jointly satisfiable. -/
theorem edge_premises_nonvacuous :
    ∃ a0 G Mb Ms re D0 gN gc : ℝ,
      0 < a0 ∧ 0 < G ∧ 0 < Mb ∧ 0 < Ms ∧ 0 < re ∧ 0 < gN ∧
      0 < D0 ∧ D0 < 1 ∧
      gN = a0 * D0 ^ 2 / (1 - D0) ∧ gc = D0 * a0 ∧
      Mb = re ^ 2 * gN / G ∧ Ms = re ^ 2 * gc / G := by
  refine ⟨2, 1, 1, 1, 1, 1 / 2, 1, 1,
    by norm_num, by norm_num, by norm_num, by norm_num, by norm_num, by norm_num,
    by norm_num, by norm_num, by norm_num, by norm_num, by norm_num, by norm_num⟩

/-! ## 7. The independent vacuum-length law and its corollaries -/

theorem zimmermanZ_pos : 0 < zimmermanZ := by
  unfold zimmermanZ
  positivity

theorem zimmermanZ_sq : zimmermanZ ^ 2 = 32 * Real.pi / 3 := by
  unfold zimmermanZ
  rw [mul_pow, Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 8 * Real.pi / 3)]
  ring

/-- P4 is equivalent to `kappa = 1/2`; it is not silently inserted in the
definition of `kappaOf`. -/
theorem kappa_half_of_vacuumLengthLaw {c G rho rs a0 : ℝ}
    (h : VacuumLengthLaw c G rho rs a0) :
    kappaOf c G rho a0 = 1 / 2 := by
  rcases h with ⟨hc, hG, hrho, hrs, ha0, hcurv⟩
  have hSpos : 0 < Real.sqrt (G * rho) := Real.sqrt_pos.2 (mul_pos hG hrho)
  have hS2 : (Real.sqrt (G * rho)) ^ 2 = G * rho :=
    Real.sq_sqrt (mul_nonneg hG.le hrho.le)
  have hrs2 : rs ^ 2 ≠ 0 := by positivity
  have hc2 : c ^ 2 ≠ 0 := by positivity
  have hcurv' : G * rho * rs ^ 2 = c ^ 2 := by
    field_simp [hrs2, hc2] at hcurv
    nlinarith
  have hsq : (Real.sqrt (G * rho) * rs) ^ 2 = c ^ 2 := by
    rw [mul_pow, hS2]
    nlinarith
  have hprodpos : 0 < Real.sqrt (G * rho) * rs := mul_pos hSpos hrs
  have hprod : Real.sqrt (G * rho) * rs = c := by
    have hz : (Real.sqrt (G * rho) * rs - c) *
        (Real.sqrt (G * rho) * rs + c) = 0 := by nlinarith
    rcases mul_eq_zero.mp hz with hz1 | hz2
    · linarith
    · have : 0 < Real.sqrt (G * rho) * rs + c := add_pos hprodpos hc
      linarith
  unfold kappaOf
  have hcs : c * Real.sqrt (G * rho) ≠ 0 :=
    mul_ne_zero hc.ne' hSpos.ne'
  apply (div_eq_iff hcs).2
  rw [ha0]
  have hrs' : rs ≠ 0 := hrs.ne'
  field_simp [hrs']
  nlinarith [hprod]

/-- CONVERSE: on positive footings, `kappa = 1/2` reconstructs the vacuum
length `r_s = c/sqrt(G*rho)`. Thus P4 and the value `kappa = 1/2` carry exactly
the same information; neither is an independent numerical coincidence. -/
theorem vacuumLengthLaw_of_kappa_half {c G rho a0 : ℝ}
    (hc : 0 < c) (hG : 0 < G) (hrho : 0 < rho)
    (hkappa : kappaOf c G rho a0 = 1 / 2) :
    ∃ rs : ℝ, VacuumLengthLaw c G rho rs a0 := by
  have hSpos : 0 < Real.sqrt (G * rho) := Real.sqrt_pos.2 (mul_pos hG hrho)
  have hS2 : (Real.sqrt (G * rho)) ^ 2 = G * rho :=
    Real.sq_sqrt (mul_nonneg hG.le hrho.le)
  have hcs : c * Real.sqrt (G * rho) ≠ 0 := mul_ne_zero hc.ne' hSpos.ne'
  have hkappa' : a0 = c * Real.sqrt (G * rho) / 2 := by
    have h := (div_eq_iff hcs).mp hkappa
    linarith
  let rs : ℝ := c / Real.sqrt (G * rho)
  have hrs : 0 < rs := div_pos hc hSpos
  refine ⟨rs, hc, hG, hrho, hrs, ?_, ?_⟩
  · rw [hkappa']
    dsimp [rs]
    field_simp [hc.ne', hSpos.ne']
    <;> ring
  · dsimp [rs]
    field_simp [hc.ne', hSpos.ne']
    <;> nlinarith [hS2]

/-- Friedmann + P4 gives the framework's `a0 = c*H/Z`. -/
theorem a0_eq_cH_div_Z {c G rho a0 H : ℝ}
    (hc : 0 < c) (hG : 0 < G) (hrho : 0 < rho) (hH : 0 < H)
    (ha0 : 0 < a0)
    (hfried : H ^ 2 = 8 * Real.pi * G * rho / 3)
    (hkappa : kappaOf c G rho a0 = 1 / 2) :
    a0 = c * H / zimmermanZ := by
  have hSpos : 0 < Real.sqrt (G * rho) := Real.sqrt_pos.2 (mul_pos hG hrho)
  have hS2 : (Real.sqrt (G * rho)) ^ 2 = G * rho :=
    Real.sq_sqrt (mul_nonneg hG.le hrho.le)
  have hcs : c * Real.sqrt (G * rho) ≠ 0 := mul_ne_zero hc.ne' hSpos.ne'
  have hkappa' : a0 = c * Real.sqrt (G * rho) / 2 := by
    have h := (div_eq_iff hcs).mp hkappa
    linarith
  have ha0sq : a0 ^ 2 = c ^ 2 * (G * rho) / 4 := by
    rw [hkappa']
    calc
      (c * Real.sqrt (G * rho) / 2) ^ 2 =
          c ^ 2 * (Real.sqrt (G * rho)) ^ 2 / 4 := by ring
      _ = c ^ 2 * (G * rho) / 4 := by rw [hS2]
  have hright : (c * H / zimmermanZ) ^ 2 = c ^ 2 * (G * rho) / 4 := by
    calc
      (c * H / zimmermanZ) ^ 2 = c ^ 2 * H ^ 2 / zimmermanZ ^ 2 := by ring
      _ = c ^ 2 * (8 * Real.pi * G * rho / 3) / (32 * Real.pi / 3) := by
        rw [hfried, zimmermanZ_sq]
      _ = c ^ 2 * (G * rho) / 4 := by
        field_simp [Real.pi_pos.ne']
        <;> ring
  have hsq : a0 ^ 2 = (c * H / zimmermanZ) ^ 2 := ha0sq.trans hright.symm
  have hzpos : 0 < c * H / zimmermanZ := div_pos (mul_pos hc hH) zimmermanZ_pos
  have hz : (a0 - c * H / zimmermanZ) * (a0 + c * H / zimmermanZ) = 0 := by
    nlinarith
  rcases mul_eq_zero.mp hz with hz1 | hz2
  · linarith
  · have : 0 < a0 + c * H / zimmermanZ := add_pos ha0 hzpos
    linarith

/-- NEGATIVE CONTROL: the P4 radius is not an actual Schwarzschild-de Sitter
horizon of any non-negative mass; the lapse there is strictly negative. -/
theorem no_sds_horizon_at_vacuum_length {G M c Λ rho rs : ℝ}
    (hG : 0 < G) (hM : 0 ≤ M) (hc : 0 < c) (hrs : 0 < rs)
    (hcurv : 1 / rs ^ 2 = G * rho / c ^ 2)
    (hΛ : Λ = 8 * Real.pi * G * rho / c ^ 2) :
    kottlerLapse G M c Λ rs < 0 := by
  have hrs2 : rs ^ 2 ≠ 0 := by positivity
  have hc2 : c ^ 2 ≠ 0 := by positivity
  have hcurv' : G * rho * rs ^ 2 = c ^ 2 := by
    field_simp [hrs2, hc2] at hcurv
    nlinarith
  have hΛrs : Λ * rs ^ 2 = 8 * Real.pi := by
    calc
      Λ * rs ^ 2 = (8 * Real.pi * G * rho / c ^ 2) * rs ^ 2 := by rw [hΛ]
      _ = 8 * Real.pi * (G * rho * rs ^ 2) / c ^ 2 := by ring
      _ = 8 * Real.pi * c ^ 2 / c ^ 2 := by rw [hcurv']
      _ = 8 * Real.pi := by field_simp [hc.ne']
  have hmass : 0 ≤ 2 * G * M / (c ^ 2 * rs) := by positivity
  unfold kottlerLapse
  nlinarith [Real.pi_gt_three]

/-- The vacuum premise group is satisfiable. -/
theorem vacuum_premises_nonvacuous :
    ∃ c G rho rs a0 H Λ : ℝ,
      VacuumLengthLaw c G rho rs a0 ∧
      H ^ 2 = 8 * Real.pi * G * rho / 3 ∧
      Λ = 8 * Real.pi * G * rho / c ^ 2 := by
  refine ⟨1, 1, 1, 1, 1 / 2, Real.sqrt (8 * Real.pi / 3), 8 * Real.pi, ?_, ?_, ?_⟩
  · norm_num [VacuumLengthLaw]
  · rw [Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 8 * Real.pi / 3)]
    norm_num
  · norm_num

/-- One vacuum implication, including both the positive corollary and the
SdS negative control. -/
theorem certified_vacuum_chain {c G rho rs a0 H Λ M : ℝ}
    (h : VacuumLengthLaw c G rho rs a0)
    (hH : 0 < H) (hfried : H ^ 2 = 8 * Real.pi * G * rho / 3)
    (hΛ : Λ = 8 * Real.pi * G * rho / c ^ 2) (hM : 0 ≤ M) :
    kappaOf c G rho a0 = 1 / 2 ∧
      a0 = c * H / zimmermanZ ∧
      kottlerLapse G M c Λ rs < 0 := by
  rcases h with ⟨hc, hG, hrho, hrs, ha0def, hcurv⟩
  have hk := kappa_half_of_vacuumLengthLaw
    (show VacuumLengthLaw c G rho rs a0 from
      ⟨hc, hG, hrho, hrs, ha0def, hcurv⟩)
  have ha0pos : 0 < a0 := by
    rw [ha0def]
    positivity
  have hHlink := a0_eq_cH_div_Z hc hG hrho hH ha0pos hfried hk
  have hno := no_sds_horizon_at_vacuum_length hG hM hc hrs hcurv hΛ
  exact ⟨hk, hHlink, hno⟩

/-- One combined implication with a shared `a0`, `G`, and mass parameter. This is
still a conditional theorem: every physical input remains an explicit hypothesis. -/
theorem certified_static_vacuum_chain
    {a0 b gN gc G M r v D0 c rho rs H Λ : ℝ}
    (ha0 : 0 < a0) (hb : 0 < b) (hceil : CalmCeiling a0 b)
    (hgN : 0 ≤ gN) (hgc : 0 ≤ gc) (hbal : CalmBalance a0 b gN gc)
    (hr : 0 < r) (hnewton : gN = G * M / r ^ 2)
    (horbit : v ^ 2 = r * totalPull gN gc)
    (hD0 : 0 < D0) (hD01 : D0 < 1) (hedge : gc = D0 * a0)
    (hvac : VacuumLengthLaw c G rho rs a0) (hH : 0 < H)
    (hfried : H ^ 2 = 8 * Real.pi * G * rho / 3)
    (hΛ : Λ = 8 * Real.pi * G * rho / c ^ 2) (hM : 0 ≤ M) :
    (b = 1 ∧
      gN = totalPull gN gc ^ 2 / (a0 + totalPull gN gc) ∧
      v ^ 4 = G * M * a0 * (1 + totalPull gN gc / a0) ∧
      gN = a0 * D0 ^ 2 / (1 - D0) ∧
      totalPull gN gc = a0 * D0 / (1 - D0)) ∧
    (kappaOf c G rho a0 = 1 / 2 ∧
      a0 = c * H / zimmermanZ ∧
      kottlerLapse G M c Λ rs < 0) :=
  ⟨certified_static_chain ha0 hb hceil hgN hgc hbal hr hnewton horbit
      hD0 hD01 hedge,
    certified_vacuum_chain hvac hH hfried hΛ hM⟩

end ErgoGravity

#print axioms ErgoGravity.freeEnergy_hasDerivAt
#print axioms ErgoGravity.stationary_iff_balance
#print axioms ErgoGravity.freeEnergy_gap
#print axioms ErgoGravity.stationary_unique_minimizer
#print axioms ErgoGravity.calmRoot_zero
#print axioms ErgoGravity.calmRoot_nonneg
#print axioms ErgoGravity.calmRoot_pos
#print axioms ErgoGravity.calmRoot_balance
#print axioms ErgoGravity.eq_calmRoot_of_balance
#print axioms ErgoGravity.calmRoot_lt_inv_mul
#print axioms ErgoGravity.inv_mul_lower_bound
#print axioms ErgoGravity.ceiling_iff_b_eq_one
#print axioms ErgoGravity.family_without_ceiling
#print axioms ErgoGravity.exists_unique_calm_minimizer
#print axioms ErgoGravity.global_minimizer_eq_calmRoot
#print axioms ErgoGravity.exists_unique_global_minimizer
#print axioms ErgoGravity.formB_of_balance
#print axioms ErgoGravity.formB_cross_multiplied
#print axioms ErgoGravity.calm_exact_bounds
#print axioms ErgoGravity.exact_btfr
#print axioms ErgoGravity.exact_btfr_correction
#print axioms ErgoGravity.a0line_btfr_correction
#print axioms ErgoGravity.formB_not_a0line
#print axioms ErgoGravity.edge_pulls
#print axioms ErgoGravity.shell_baryon_ratio
#print axioms ErgoGravity.edge_shell_ratio
#print axioms ErgoGravity.edge_radius_sq
#print axioms ErgoGravity.certified_static_chain
#print axioms ErgoGravity.static_premises_nonvacuous
#print axioms ErgoGravity.edge_premises_nonvacuous
#print axioms ErgoGravity.zimmermanZ_pos
#print axioms ErgoGravity.zimmermanZ_sq
#print axioms ErgoGravity.kappa_half_of_vacuumLengthLaw
#print axioms ErgoGravity.vacuumLengthLaw_of_kappa_half
#print axioms ErgoGravity.a0_eq_cH_div_Z
#print axioms ErgoGravity.no_sds_horizon_at_vacuum_length
#print axioms ErgoGravity.vacuum_premises_nonvacuous
#print axioms ErgoGravity.certified_vacuum_chain
#print axioms ErgoGravity.certified_static_vacuum_chain