import DJN1_A1
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.SpecialFunctions.Sqrt

/-!
# CTS1 — a clock-time stiffness m(theta) on the action's own linear dynamics

Lane CTS1, criteria `FROZEN_CRITERIA.md` section 2 (L1-L4). Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
The cold component is cold dark energy.

Object: DJN1 A1's Lagrangian `DJN1A1.Lm K m W` (stiffness m evaluated at the clock's phase theta at the event),
its Euler-Lagrange expressions `DJN1.ELrho`, `DJN1.ELP`, and its theorems `EL_rho_m`, `EL_P_m`, `lock_m`,
`eom_linear`, all reused unchanged. Nothing here is defined as its target; `lamRoot` is the larger root formula of
the 2x2 growth matrix, written out, and the theorems about it are proved from that formula.

* L1 `helmholtz_m`: S_xx - m(theta) S = K N for any nowhere-zero m(theta), linear response W'(P) = K P,
  EL_P near the event along x and EL_rho at the event (generalises `DJN1A1.helmholtz`, constant m = mu^2).
* L2 `carriers`: rho = -(m(theta)/K) S and P_x = S_xx / K (K != 0); `clock_force_linear` restates
  `DJN1A1.eom_linear`.
* L3 `mode_solves`, `shares`, `single_fluid_sign`, `split_sign`: one Fourier mode, the cold share
  c = m/(k^2+m) and the law's share k^2/(k^2+m).
* L4 `growth_root`, `growth_eigen`: the larger root lam of lam^2 - (f_b + c f_c) lam - f_b f_c (1 - c) = 0 obeys
  f_b <= lam <= 1, lam = 1 iff c = 1, and (f_c, lam - f_b) is an eigenvector of [[f_b, f_c], [f_b, c f_c]].
-/

open Filter Topology

namespace CTS1

open DJN1 DJN1A1
open FPC1A6 (dt dx hX)

noncomputable section

/-! ## L1, L2: the general Helmholtz relation and the two carriers -/

section L12

variable {m m1 W W1 : ℝ → ℝ} (hm : ∀ r, m r ≠ 0) (hm1 : ∀ r, HasDerivAt m (m1 r) r)
  (hW : ∀ p, HasDerivAt W (W1 p) p)
include hm hm1 hW

/-- linear response and EL_P near the event along x: S_xx = K P_x -/
theorem Sxx_linear (K : ℝ) (hlin : ∀ p, W1 p = K * p) {f : Fld} (h : SmF f) (t x : ℝ)
    (hP : ∀ᶠ y in 𝓝 x, ELP (Lm K m W) f t y = 0) :
    dx (dx (S f)) t x = K * dx f.P t x := by
  have hev : (fun y => dx (S f) t y) =ᶠ[𝓝 x] (fun y => K * f.P t y) :=
    hP.mono fun y hy => by rw [EL_P_m hm hm1 hW K h, hlin] at hy; linarith
  show deriv (fun y => dx (S f) t y) x = _
  rw [hev.deriv_eq]; exact ((hX h.P t x).const_mul K).deriv

/-- **L1 (general Helmholtz)**: for any nowhere-zero stiffness m(theta), linear response W'(P) = K P, EL_P near the
    event along x and EL_rho at the event: S_xx - m(theta) S = K N -/
theorem helmholtz_m (K : ℝ) (hlin : ∀ p, W1 p = K * p) {f : Fld} (h : SmF f) (t x : ℝ)
    (hP : ∀ᶠ y in 𝓝 x, ELP (Lm K m W) f t y = 0) (hr : ELrho (Lm K m W) f t x = 0) :
    dx (dx (S f)) t x - m (f.theta t x) * S f t x = K * N f t x := by
  rw [Sxx_linear hm hm1 hW K hlin h t x hP]
  rw [EL_rho_m hm hm1 hW] at hr
  have e : K * f.rho t x / m (f.theta t x) = -S f t x := by linarith
  rw [div_eq_iff (hm _)] at e
  simp only [N]
  linear_combination -e

/-- **L2 (carriers)**: with the same hypotheses and K != 0, rho = -(m(theta)/K) S and P_x = S_xx / K -/
theorem carriers (K : ℝ) (hK : K ≠ 0) (hlin : ∀ p, W1 p = K * p) {f : Fld} (h : SmF f) (t x : ℝ)
    (hP : ∀ᶠ y in 𝓝 x, ELP (Lm K m W) f t y = 0) (hr : ELrho (Lm K m W) f t x = 0) :
    f.rho t x = -(m (f.theta t x) / K) * S f t x ∧ dx f.P t x = dx (dx (S f)) t x / K := by
  refine ⟨lock_m hm hm1 hW K hK f t x hr, ?_⟩
  rw [Sxx_linear hm hm1 hW K hlin h t x hP]
  field_simp

end L12

/-- **L2 (force law, restated)**: DJN1 A1's `eom_linear`, applied, not re-proved:
    d_x(v_t + v v_x) = -K (rho_b + rho) -/
theorem clock_force_linear {m m1 W W1 W2 : ℝ → ℝ} (hm : ∀ r, m r ≠ 0) (hm1 : ∀ r, HasDerivAt m (m1 r) r)
    (hW : ∀ p, HasDerivAt W (W1 p) p) (hW1 : ∀ p, HasDerivAt W1 (W2 p) p)
    (K : ℝ) (hK : K ≠ 0) (hlin : ∀ p, W1 p = K * p) {f : Fld} (h : SmF f) (t x : ℝ)
    (hP : ∀ᶠ y in 𝓝 x, ELP (Lm K m W) f t y = 0) (hPhi : ELPhi (Lm K m W) f t x = 0) :
    dx (fun t x => dt (vel f) t x + vel f t x * dx (vel f) t x) t x = -K * (f.rhob t x + f.rho t x) :=
  eom_linear hm hm1 hW hW1 K hK hlin h t x hP hPhi

/-! ## L3: one mode, the cold share and the sign statement -/

/-- derivative of A cos(k y) -/
theorem hasDerivAt_Acos (A k y : ℝ) :
    HasDerivAt (fun y => A * Real.cos (k * y)) (-(A * k) * Real.sin (k * y)) y := by
  have := ((Real.hasDerivAt_cos (k * y)).comp y ((hasDerivAt_id y).const_mul k)).const_mul A
  refine this.congr_deriv ?_
  ring

/-- derivative of B sin(k y) -/
theorem hasDerivAt_Bsin (B k y : ℝ) :
    HasDerivAt (fun y => B * Real.sin (k * y)) (B * k * Real.cos (k * y)) y := by
  have := ((Real.hasDerivAt_sin (k * y)).comp y ((hasDerivAt_id y).const_mul k)).const_mul B
  refine this.congr_deriv ?_
  ring

/-- **L3 (mode)**: for constants m > 0, k, n, K the fields N = n cos(k x), S = -(K n / (k^2 + m)) cos(k x) solve
    S_xx - m S = K N -/
theorem mode_solves (K m k n : ℝ) (hm : 0 < m) (x : ℝ) :
    deriv (deriv (fun y => -(K * n / (k ^ 2 + m)) * Real.cos (k * y))) x
      - m * (-(K * n / (k ^ 2 + m)) * Real.cos (k * x)) = K * (n * Real.cos (k * x)) := by
  set A := -(K * n / (k ^ 2 + m)) with hA
  have d1 : deriv (fun y => A * Real.cos (k * y)) = fun y => -(A * k) * Real.sin (k * y) :=
    funext fun y => (hasDerivAt_Acos A k y).deriv
  have d2 : deriv (fun y => -(A * k) * Real.sin (k * y)) x = -(A * k) * k * Real.cos (k * x) :=
    (hasDerivAt_Bsin (-(A * k)) k x).deriv
  rw [d1, d2, hA]
  have hpos : k ^ 2 + m ≠ 0 := by positivity
  field_simp
  ring

/-- **L3 (shares)**: c = m/(k^2+m) and s = k^2/(k^2+m) with m > 0: c + s = 1, 0 < c, c <= 1, c = 1 iff k = 0 -/
theorem shares (m k : ℝ) (hm : 0 < m) :
    m / (k ^ 2 + m) + k ^ 2 / (k ^ 2 + m) = 1 ∧ 0 < m / (k ^ 2 + m) ∧ m / (k ^ 2 + m) ≤ 1
      ∧ (m / (k ^ 2 + m) = 1 ↔ k = 0) := by
  have hp : 0 < k ^ 2 + m := by positivity
  refine ⟨?_, by positivity, ?_, ?_⟩
  · rw [← add_div, add_comm m, div_self hp.ne']
  · rw [div_le_one hp]; nlinarith [sq_nonneg k]
  · rw [div_eq_one_iff_eq hp.ne']
    constructor
    · intro e; exact pow_eq_zero_iff two_ne_zero |>.1 (by linarith)
    · intro e; rw [e]; ring

/-- **L3 (sign, single fluid)**: m > 0 and k^2 > m: the single-fluid factor 1 - k^2/m is negative -/
theorem single_fluid_sign (m k : ℝ) (hm : 0 < m) (hk : m < k ^ 2) : 1 - k ^ 2 / m < 0 := by
  have : 1 < k ^ 2 / m := (one_lt_div hm).2 hk
  linarith

/-- **L3 (sign, split)**: m > 0: the cold share m/(k^2+m) is positive for every k -/
theorem split_sign (m k : ℝ) (hm : 0 < m) : 0 < m / (k ^ 2 + m) := by positivity

/-! ## L4: growth never stops -/

/-- the larger root of lam^2 - (f_b + c f_c) lam - f_b f_c (1 - c) = 0, written out -/
def lamRoot (fb fc c : ℝ) : ℝ :=
  ((fb + c * fc) + Real.sqrt ((fb + c * fc) ^ 2 + 4 * fb * fc * (1 - c))) / 2

section L4

variable {fb fc c : ℝ} (hb : 0 < fb) (hc : 0 < fc) (hsum : fb + fc = 1) (c0 : 0 ≤ c) (c1 : c ≤ 1)
include hb hc hsum c0 c1

omit hsum c0 in
theorem disc_nonneg : 0 ≤ (fb + c * fc) ^ 2 + 4 * fb * fc * (1 - c) := by
  have : 0 ≤ fb * fc * (1 - c) := mul_nonneg (mul_nonneg hb.le hc.le) (by linarith)
  nlinarith [sq_nonneg (fb + c * fc)]

omit hsum c0 in
/-- the root equation -/
theorem lamRoot_eq :
    lamRoot fb fc c ^ 2 - (fb + c * fc) * lamRoot fb fc c - fb * fc * (1 - c) = 0 := by
  have hs := Real.sq_sqrt (disc_nonneg hb hc c1)
  simp only [lamRoot]
  linear_combination (1 / 4 : ℝ) * hs

/-- **L4 (growth never stops)**: for f_b, f_c > 0, f_b + f_c = 1, 0 <= c <= 1 the root lam of
    lam^2 - (f_b + c f_c) lam - f_b f_c (1 - c) = 0 satisfies f_b <= lam <= 1, and lam = 1 iff c = 1 -/
theorem growth_root :
    lamRoot fb fc c ^ 2 - (fb + c * fc) * lamRoot fb fc c - fb * fc * (1 - c) = 0
      ∧ fb ≤ lamRoot fb fc c ∧ lamRoot fb fc c ≤ 1 ∧ (lamRoot fb fc c = 1 ↔ c = 1) := by
  have hq := lamRoot_eq hb hc c1
  refine ⟨hq, ?_, ?_, ?_⟩
  · -- sqrt D >= |f_b - c f_c| since D - (f_b - c f_c)^2 = 4 f_b f_c
    have hle : (fb - c * fc) ^ 2 ≤ (fb + c * fc) ^ 2 + 4 * fb * fc * (1 - c) := by
      nlinarith [mul_pos hb hc]
    have h1 := Real.sqrt_le_sqrt hle
    rw [Real.sqrt_sq_eq_abs] at h1
    have h2 := le_abs_self (fb - c * fc)
    simp only [lamRoot]
    linarith
  · -- sqrt D <= 2 - (f_b + c f_c) since (2 - B)^2 - D = 4 f_c^2 (1 - c)
    have hfb : fb = 1 - fc := by linarith
    have hnn : 0 ≤ 2 - (fb + c * fc) := by nlinarith
    have hle : (fb + c * fc) ^ 2 + 4 * fb * fc * (1 - c) ≤ (2 - (fb + c * fc)) ^ 2 := by
      rw [hfb]; nlinarith [mul_nonneg (sq_nonneg fc) (sub_nonneg.2 c1)]
    have h1 := Real.sqrt_le_sqrt hle
    rw [Real.sqrt_sq hnn] at h1
    simp only [lamRoot]
    linarith
  · constructor
    · intro e
      rw [e] at hq
      have hfb : fb = 1 - fc := by linarith
      have h0 : fc ^ 2 * (1 - c) = 0 := by rw [hfb] at hq; linear_combination hq
      rcases mul_eq_zero.1 h0 with h3 | h3
      · exact absurd (pow_eq_zero_iff two_ne_zero |>.1 h3) hc.ne'
      · linarith
    · intro e
      subst e
      have hD : (fb + 1 * fc) ^ 2 + 4 * fb * fc * (1 - 1) = 1 := by
        rw [show fb + 1 * fc = 1 by linarith]; ring
      simp only [lamRoot]
      rw [hD, Real.sqrt_one]
      linarith

omit hsum c0 in
/-- **L4 (eigenvector)**: (f_c, lam - f_b) satisfies both rows of [[f_b, f_c], [f_b, c f_c]] with eigenvalue lam -/
theorem growth_eigen :
    fb * fc + fc * (lamRoot fb fc c - fb) = lamRoot fb fc c * fc
      ∧ fb * fc + c * fc * (lamRoot fb fc c - fb) = lamRoot fb fc c * (lamRoot fb fc c - fb) := by
  have hq := lamRoot_eq hb hc c1
  exact ⟨by ring, by linear_combination (-1 : ℝ) * hq⟩

end L4

end

end CTS1

/-! ## Axioms of every declaration -/

#print axioms CTS1.Sxx_linear
#print axioms CTS1.helmholtz_m
#print axioms CTS1.carriers
#print axioms CTS1.clock_force_linear
#print axioms CTS1.hasDerivAt_Acos
#print axioms CTS1.hasDerivAt_Bsin
#print axioms CTS1.mode_solves
#print axioms CTS1.shares
#print axioms CTS1.single_fluid_sign
#print axioms CTS1.split_sign
#print axioms CTS1.lamRoot
#print axioms CTS1.disc_nonneg
#print axioms CTS1.lamRoot_eq
#print axioms CTS1.growth_root
#print axioms CTS1.growth_eigen
