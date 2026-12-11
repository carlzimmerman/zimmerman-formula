import Mathlib

/-!
# BHS1.Reduced — addendum A4: the reduced field equations of the stealth hole, proved from the 1-D Lagrangian

Static spherical ansatz of action (A) (BHS1, A3): metric -e^{2A} dt^2 + e^{2B} dr^2 + r^2 dOmega^2, clock
tau = t + h(r) with H = h', P = p(r) e (unit radial, orthogonal to n). The reduced Lagrangian (jets a = A, a1 = A', ...):

  ell = L1/(4K) - r^2 e^{a+b} Lam/(2K) + r^2 e^{a+b} [mu^2 (Q - 1)^2/(2K) + p sig - W p - gam F(Pi)]

with L1 = 2 (2 r b1 + e^{2b} - 1) e^{a-b} (`eh_total_derivative`: r^2 e^{a+b} R = L1 + dX/dr, X = -2 r^2 e^{a-b} a1).
`EL_A`, `EL_B`, `EL_H`, `EL_p` are the Euler-Lagrange expressions of a first-order Lagrangian, built from `deriv`.
`stealth_reduced_EL`: all four vanish on Schwarzschild-de Sitter with the Painleve clock (P = 0) for every gam, Lam,
M, mu, K > 0 and every W, F with W 0 = 0, W' 0 = 0, F 0 = 0, F' 0 = 0, at every r with r > 0, f r > 0, f r < 1.
`stealth_solves_A`: the same under the one named premise `PalaisStaticSpherical` (restriction of the covariant action
to the ansatz + symmetric criticality + dropping the total derivative), which Lean cannot state covariantly.
-/

namespace BHS1.A4

open Real

noncomputable section

/-- Q = |d tau| on the ansatz (q = 1). -/
def Qf (a b h : ℝ) : ℝ := Real.sqrt (Real.exp (-2 * a) - h ^ 2 * Real.exp (-2 * b))
/-- signed orthonormal radial clock acceleration (sympy, BHS1 / A3; q = 1). -/
def sig (a a1 b b1 h h1 : ℝ) : ℝ :=
  Real.sqrt ((Real.exp (2 * b) - h ^ 2 * Real.exp (2 * a)) * Real.exp (-2 * a - 2 * b)) *
    (Real.exp (2 * b) * a1 - h ^ 2 * Real.exp (2 * a) * b1 + h * Real.exp (2 * a) * h1) * Real.exp (a + b) /
    (Real.exp (2 * b) - h ^ 2 * Real.exp (2 * a)) ^ 2
/-- e^r of the unit radial vector orthogonal to n, and its r-derivative as a jet. -/
def er (a b h : ℝ) : ℝ := 1 / Real.sqrt (Real.exp (2 * b) - Real.exp (2 * a) * h ^ 2)
def er1 (a a1 b b1 h h1 : ℝ) : ℝ :=
  -(Real.exp (2 * b) * b1 - Real.exp (2 * a) * a1 * h ^ 2 - Real.exp (2 * a) * h * h1) /
    Real.sqrt (Real.exp (2 * b) - Real.exp (2 * a) * h ^ 2) ^ 3
/-- Pi = D.P = (r^2 e^{a+b} p e^r)'/(r^2 e^{a+b}) - p sig, as a jet. -/
def Pij (r a a1 b b1 h h1 p p1 : ℝ) : ℝ :=
  p1 * er a b h + p * (er a b h * (2 / r + a1 + b1) + er1 a a1 b b1 h h1) - p * sig a a1 b b1 h h1
/-- first-order Einstein-Hilbert density. -/
def L1 (r a b b1 : ℝ) : ℝ := 2 * (2 * r * b1 + Real.exp (2 * b) - 1) * Real.exp (a - b)

/-- The reduced Lagrangian of action (A). -/
def ell (K Lam mu gam : ℝ) (W F : ℝ → ℝ) (r a a1 b b1 h h1 p p1 : ℝ) : ℝ :=
  L1 r a b b1 / (4 * K) - r ^ 2 * Real.exp (a + b) * Lam / (2 * K) +
    r ^ 2 * Real.exp (a + b) * (mu ^ 2 * (Qf a b h - 1) ^ 2 / (2 * K) + p * sig a a1 b b1 h h1 - W p -
      gam * F (Pij r a a1 b b1 h h1 p p1))

section EL
variable (K Lam mu gam : ℝ) (W F : ℝ → ℝ) (A B H P : ℝ → ℝ)

/-- jets of the fields at r -/
def jA (r : ℝ) := A r
def EL_A (r : ℝ) : ℝ :=
  deriv (fun s => ell K Lam mu gam W F r s (deriv A r) (B r) (deriv B r) (H r) (deriv H r) (P r) (deriv P r)) (A r) -
  deriv (fun x => deriv (fun s => ell K Lam mu gam W F x (A x) s (B x) (deriv B x) (H x) (deriv H x) (P x)
    (deriv P x)) (deriv A x)) r
def EL_B (r : ℝ) : ℝ :=
  deriv (fun s => ell K Lam mu gam W F r (A r) (deriv A r) s (deriv B r) (H r) (deriv H r) (P r) (deriv P r)) (B r) -
  deriv (fun x => deriv (fun s => ell K Lam mu gam W F x (A x) (deriv A x) (B x) s (H x) (deriv H x) (P x)
    (deriv P x)) (deriv B x)) r
def EL_H (r : ℝ) : ℝ :=
  deriv (fun s => ell K Lam mu gam W F r (A r) (deriv A r) (B r) (deriv B r) s (deriv H r) (P r) (deriv P r)) (H r) -
  deriv (fun x => deriv (fun s => ell K Lam mu gam W F x (A x) (deriv A x) (B x) (deriv B x) (H x) s (P x)
    (deriv P x)) (deriv H x)) r
def EL_p (r : ℝ) : ℝ :=
  deriv (fun s => ell K Lam mu gam W F r (A r) (deriv A r) (B r) (deriv B r) (H r) (deriv H r) s (deriv P r)) (P r) -
  deriv (fun x => deriv (fun s => ell K Lam mu gam W F x (A x) (deriv A x) (B x) (deriv B x) (H x) (deriv H x)
    (P x) s) (deriv P x)) r
end EL

/-! ## The total derivative that removes R's second derivatives -/

/-- R for the static spherical metric (sympy, BHS1), as a jet. -/
def Rj (r a a1 a2 b b1 : ℝ) : ℝ :=
  2 * (-r ^ 2 * a1 ^ 2 + r ^ 2 * a1 * b1 - r ^ 2 * a2 - 2 * r * a1 + 2 * r * b1 + Real.exp (2 * b) - 1) *
    Real.exp (-2 * b) / r ^ 2

theorem eh_total_derivative (r a a1 a2 b b1 : ℝ) (hr : r ≠ 0) :
    r ^ 2 * Real.exp (a + b) * Rj r a a1 a2 b b1 =
      L1 r a b b1 + (-4 * r * Real.exp (a - b) * a1 - 2 * r ^ 2 * Real.exp (a - b) * (a1 - b1) * a1
        - 2 * r ^ 2 * Real.exp (a - b) * a2) := by
  have e1 : Real.exp (a + b) * Real.exp (-2 * b) = Real.exp (a - b) := by rw [← Real.exp_add]; ring_nf
  have key : r ^ 2 * Real.exp (a + b) * Rj r a a1 a2 b b1 =
      2 * (-r ^ 2 * a1 ^ 2 + r ^ 2 * a1 * b1 - r ^ 2 * a2 - 2 * r * a1 + 2 * r * b1 + Real.exp (2 * b) - 1) *
        (Real.exp (a + b) * Real.exp (-2 * b)) := by
    unfold Rj; field_simp
  rw [key, e1]; unfold L1; ring

/-! ## The background -/

section Background
variable (M Lam : ℝ)

def f (r : ℝ) : ℝ := 1 - 2 * M / r - Lam * r ^ 2 / 3
def fp (r : ℝ) : ℝ := 2 * M / r ^ 2 - 2 * Lam * r / 3

theorem f_hasDeriv (r : ℝ) (hr : r ≠ 0) : HasDerivAt (f M Lam) (fp M Lam r) r := by
  have h1 : HasDerivAt (fun x : ℝ => 2 * M / x) (-(2 * M) / r ^ 2) r := by
    have := (hasDerivAt_inv hr).const_mul (2 * M)
    simpa [div_eq_mul_inv, mul_comm, mul_left_comm, mul_assoc, neg_div] using this
  have h2 : HasDerivAt (fun x : ℝ => Lam * x ^ 2 / 3) (Lam * (2 * r) / 3) r := by
    have := ((hasDerivAt_pow 2 r).const_mul Lam).div_const 3
    simpa using this
  have := ((hasDerivAt_const r (1:ℝ)).sub h1).sub h2
  unfold fp
  exact this.congr_deriv (by ring)

/-- BHS1's Hamiltonian identity r f' + f - 1 + Lam r^2 = 0. -/
theorem hamiltonian_A4 (r : ℝ) (hr : r ≠ 0) : r * fp M Lam r + f M Lam r - 1 + Lam * r ^ 2 = 0 := by
  unfold f fp; field_simp; ring

/-- Painleve clock sign s (s^2 = 1): H0 = s sqrt(1 - f)/f. -/
def A0 (r : ℝ) : ℝ := Real.log (f M Lam r) / 2
def B0 (r : ℝ) : ℝ := -Real.log (f M Lam r) / 2
def H0 (s r : ℝ) : ℝ := s * Real.sqrt (1 - f M Lam r) / f M Lam r
def A1 (r : ℝ) : ℝ := fp M Lam r / (2 * f M Lam r)
def B1 (r : ℝ) : ℝ := -fp M Lam r / (2 * f M Lam r)
def H1 (s r : ℝ) : ℝ := s * (-fp M Lam r / (2 * Real.sqrt (1 - f M Lam r) * f M Lam r)
  - Real.sqrt (1 - f M Lam r) * fp M Lam r / f M Lam r ^ 2)

def Dom (r : ℝ) : Prop := 0 < r ∧ 0 < f M Lam r ∧ f M Lam r < 1

theorem A0_hasDeriv (r : ℝ) (h : Dom M Lam r) : HasDerivAt (A0 M Lam) (A1 M Lam r) r := by
  have := ((f_hasDeriv M Lam r h.1.ne').log h.2.1.ne').div_const 2
  unfold A1
  exact this.congr_deriv (by ring)

theorem B0_hasDeriv (r : ℝ) (h : Dom M Lam r) : HasDerivAt (B0 M Lam) (B1 M Lam r) r := by
  have := (((f_hasDeriv M Lam r h.1.ne').log h.2.1.ne').neg).div_const 2
  unfold B1
  exact this.congr_deriv (by ring)

theorem H0_hasDeriv (s r : ℝ) (h : Dom M Lam r) : HasDerivAt (H0 M Lam s) (H1 M Lam s r) r := by
  have hf := f_hasDeriv M Lam r h.1.ne'
  have hpos : 0 < 1 - f M Lam r := by linarith [h.2.2]
  have hS := ((hasDerivAt_const r (1:ℝ)).sub hf).sqrt hpos.ne'
  have := (hS.const_mul s).div hf h.2.1.ne'
  have hs : 0 < Real.sqrt (1 - f M Lam r) := Real.sqrt_pos.mpr hpos
  refine this.congr_deriv ?_
  unfold H1
  simp only [Pi.sub_apply]
  field_simp
  ring

theorem Dom_eventually (r : ℝ) (h : Dom M Lam r) : ∀ᶠ x in nhds r, Dom M Lam x := by
  have hc : ContinuousAt (f M Lam) r := (f_hasDeriv M Lam r h.1.ne').continuousAt
  have e1 : ∀ᶠ x in nhds r, 0 < x := lt_mem_nhds h.1
  have e2 : ∀ᶠ x in nhds r, 0 < f M Lam x := hc.eventually (lt_mem_nhds h.2.1)
  have e3 : ∀ᶠ x in nhds r, f M Lam x < 1 := hc.eventually (gt_mem_nhds h.2.2)
  filter_upwards [e1, e2, e3] with x h1 h2 h3 using ⟨h1, h2, h3⟩

/-- background values -/
theorem exp_ab (r : ℝ) (h : Dom M Lam r) : Real.exp (A0 M Lam r + B0 M Lam r) = 1 := by
  unfold A0 B0; ring_nf; simp
theorem exp_amb (r : ℝ) (h : Dom M Lam r) : Real.exp (A0 M Lam r - B0 M Lam r) = f M Lam r := by
  unfold A0 B0; ring_nf; exact Real.exp_log h.2.1
theorem exp_2b (r : ℝ) (h : Dom M Lam r) : Real.exp (2 * B0 M Lam r) = (f M Lam r)⁻¹ := by
  unfold B0; ring_nf; rw [Real.exp_neg, Real.exp_log h.2.1]
theorem exp_2a (r : ℝ) (h : Dom M Lam r) : Real.exp (2 * A0 M Lam r) = f M Lam r := by
  unfold A0; ring_nf; exact Real.exp_log h.2.1
theorem exp_m2a (r : ℝ) (h : Dom M Lam r) : Real.exp (-2 * A0 M Lam r) = (f M Lam r)⁻¹ := by
  unfold A0; ring_nf; rw [Real.exp_neg, Real.exp_log h.2.1]
theorem exp_m2b (r : ℝ) (h : Dom M Lam r) : Real.exp (-2 * B0 M Lam r) = f M Lam r := by
  unfold B0; ring_nf; exact Real.exp_log h.2.1

theorem H0_sq (s r : ℝ) (hs : s ^ 2 = 1) (h : Dom M Lam r) :
    H0 M Lam s r ^ 2 = (1 - f M Lam r) / f M Lam r ^ 2 := by
  have hpos : 0 ≤ 1 - f M Lam r := by linarith [h.2.2]
  unfold H0; rw [div_pow, mul_pow, hs, Real.sq_sqrt hpos, one_mul]

/-- Q = 1 on the background. -/
theorem Q_bg (s r : ℝ) (hs : s ^ 2 = 1) (h : Dom M Lam r) : Qf (A0 M Lam r) (B0 M Lam r) (H0 M Lam s r) = 1 := by
  unfold Qf
  rw [exp_m2a M Lam r h, exp_m2b M Lam r h, H0_sq M Lam s r hs h]
  have hf := h.2.1
  have : (f M Lam r)⁻¹ - (1 - f M Lam r) / f M Lam r ^ 2 * f M Lam r = 1 := by field_simp; ring
  rw [this, Real.sqrt_one]

/-- the clock's acceleration vanishes on the background. -/
theorem sig_bg (s r : ℝ) (hs : s ^ 2 = 1) (h : Dom M Lam r) :
    sig (A0 M Lam r) (A1 M Lam r) (B0 M Lam r) (B1 M Lam r) (H0 M Lam s r) (H1 M Lam s r) = 0 := by
  have hpos : 0 < 1 - f M Lam r := by linarith [h.2.2]
  have hS : 0 < Real.sqrt (1 - f M Lam r) := Real.sqrt_pos.mpr hpos
  have hS2 : Real.sqrt (1 - f M Lam r) ^ 2 = 1 - f M Lam r := Real.sq_sqrt hpos.le
  have hf := h.2.1
  have hN : Real.exp (2 * B0 M Lam r) * A1 M Lam r - H0 M Lam s r ^ 2 * Real.exp (2 * A0 M Lam r) * B1 M Lam r
      + H0 M Lam s r * Real.exp (2 * A0 M Lam r) * H1 M Lam s r = 0 := by
    rw [exp_2b M Lam r h, exp_2a M Lam r h]
    unfold H0 H1 A1 B1
    field_simp
    simp only [hs, hS2]
    ring
  unfold sig
  rw [hN]; simp
end Background

/-! ## Slot lemmas: the clock sector has zero derivative in every slot on the background -/

theorem deriv_sq_at_one (c Q : ℝ → ℝ) (x c' Q' : ℝ) (hc : HasDerivAt c c' x) (hQ : HasDerivAt Q Q' x)
    (h1 : Q x = 1) : HasDerivAt (fun s => c s * (Q s - 1) ^ 2) 0 x := by
  have := hc.mul ((hQ.sub_const 1).pow 2)
  refine this.congr_deriv ?_
  simp [h1]

/-! ## The Lagrangian with P = 0, and its slot derivatives -/

/-- ell at p = p1 = 0 (GR + Lambda + the clock's mu_K term). -/
def ell0 (K Lam mu r a b b1 h : ℝ) : ℝ :=
  L1 r a b b1 / (4 * K) - r ^ 2 * Real.exp (a + b) * Lam / (2 * K) +
    (r ^ 2 * Real.exp (a + b) * mu ^ 2 / (2 * K)) * (Qf a b h - 1) ^ 2

theorem ell_p0 (K Lam mu gam : ℝ) (W F : ℝ → ℝ) (hW : W 0 = 0) (hF : F 0 = 0) (r a a1 b b1 h h1 : ℝ) :
    ell K Lam mu gam W F r a a1 b b1 h h1 0 0 = ell0 K Lam mu r a b b1 h := by
  unfold ell ell0 Pij
  simp only [zero_mul, mul_zero, add_zero, sub_zero, hW, hF]
  ring

theorem Qf_inner_one {a b h : ℝ} (hQ : Qf a b h = 1) :
    Real.exp (-2 * a) - h ^ 2 * Real.exp (-2 * b) = 1 := by
  unfold Qf at hQ; exact Real.sqrt_eq_one.1 hQ

theorem Qf_da {a b h : ℝ} (hQ : Qf a b h = 1) : DifferentiableAt ℝ (fun s => Qf s b h) a := by
  have hne : Real.exp (-2 * a) - h ^ 2 * Real.exp (-2 * b) ≠ 0 := by rw [Qf_inner_one hQ]; norm_num
  have hd : DifferentiableAt ℝ (fun s : ℝ => Real.exp (-2 * s) - h ^ 2 * Real.exp (-2 * b)) a := by fun_prop
  exact hd.sqrt hne
theorem Qf_db {a b h : ℝ} (hQ : Qf a b h = 1) : DifferentiableAt ℝ (fun s => Qf a s h) b := by
  have hne : Real.exp (-2 * a) - h ^ 2 * Real.exp (-2 * b) ≠ 0 := by rw [Qf_inner_one hQ]; norm_num
  have hd : DifferentiableAt ℝ (fun s : ℝ => Real.exp (-2 * a) - h ^ 2 * Real.exp (-2 * s)) b := by fun_prop
  exact hd.sqrt hne
theorem Qf_dh {a b h : ℝ} (hQ : Qf a b h = 1) : DifferentiableAt ℝ (fun s => Qf a b s) h := by
  have hne : Real.exp (-2 * a) - h ^ 2 * Real.exp (-2 * b) ≠ 0 := by rw [Qf_inner_one hQ]; norm_num
  have hd : DifferentiableAt ℝ (fun s : ℝ => Real.exp (-2 * a) - s ^ 2 * Real.exp (-2 * b)) h := by fun_prop
  exact hd.sqrt hne

/-- slot A (genuine derivative of the explicit Lagrangian). -/
theorem ell0_da (K Lam mu r a b b1 h : ℝ) (hQ : Qf a b h = 1) :
    HasDerivAt (fun s => ell0 K Lam mu r s b b1 h)
      (L1 r a b b1 / (4 * K) - r ^ 2 * Real.exp (a + b) * Lam / (2 * K)) a := by
  have hE : HasDerivAt (fun s : ℝ => Real.exp (s + b)) (Real.exp (a + b)) a := by
    simpa using ((hasDerivAt_id a).add_const b).exp
  have hEm : HasDerivAt (fun s : ℝ => Real.exp (s - b)) (Real.exp (a - b)) a := by
    simpa using ((hasDerivAt_id a).sub_const b).exp
  have hL : HasDerivAt (fun s => L1 r s b b1) (L1 r a b b1) a := by
    unfold L1; exact hEm.const_mul _
  have h2 := ((hE.const_mul (r ^ 2)).mul_const Lam).div_const (2 * K)
  have h3 := deriv_sq_at_one (fun s => r ^ 2 * Real.exp (s + b) * mu ^ 2 / (2 * K)) (fun s => Qf s b h) a _ _
    (((hE.const_mul (r ^ 2)).mul_const (mu ^ 2)).div_const (2 * K)) (Qf_da hQ).hasDerivAt hQ
  have := ((hL.div_const (4 * K)).sub h2).add h3
  refine this.congr_deriv ?_
  ring

/-- slot B. -/
def dB (K Lam r a b b1 : ℝ) : ℝ :=
  (4 * Real.exp (2 * b) * Real.exp (a - b) - 2 * (2 * r * b1 + Real.exp (2 * b) - 1) * Real.exp (a - b)) / (4 * K)
    - r ^ 2 * Real.exp (a + b) * Lam / (2 * K)

theorem ell0_db (K Lam mu r a b b1 h : ℝ) (hQ : Qf a b h = 1) :
    HasDerivAt (fun s => ell0 K Lam mu r a s b1 h) (dB K Lam r a b b1) b := by
  have hE : HasDerivAt (fun s : ℝ => Real.exp (a + s)) (Real.exp (a + b)) b := by
    simpa using ((hasDerivAt_id b).const_add a).exp
  have hEm : HasDerivAt (fun s : ℝ => Real.exp (a - s)) (-Real.exp (a - b)) b := by
    simpa using ((hasDerivAt_id b).const_sub a).exp
  have hE2 : HasDerivAt (fun s : ℝ => Real.exp (2 * s)) (2 * Real.exp (2 * b)) b := by
    have := ((hasDerivAt_id b).const_mul 2).exp
    simpa [mul_comm] using this
  have hL : HasDerivAt (fun s => L1 r a s b1)
      (2 * (2 * Real.exp (2 * b)) * Real.exp (a - b) + 2 * (2 * r * b1 + Real.exp (2 * b) - 1) *
        (-Real.exp (a - b))) b := by
    unfold L1
    have := ((((hE2.const_add (2 * r * b1)).sub_const 1).const_mul 2).mul hEm)
    exact this.congr_deriv (by ring)
  have h2 := ((hE.const_mul (r ^ 2)).mul_const Lam).div_const (2 * K)
  have h3 := deriv_sq_at_one (fun s => r ^ 2 * Real.exp (a + s) * mu ^ 2 / (2 * K)) (fun s => Qf a s h) b _ _
    (((hE.const_mul (r ^ 2)).mul_const (mu ^ 2)).div_const (2 * K)) (Qf_db hQ).hasDerivAt hQ
  have := ((hL.div_const (4 * K)).sub h2).add h3
  refine this.congr_deriv ?_
  unfold dB; ring

/-- slot B' (every argument). -/
theorem ell0_db1 (K Lam mu r a b b1 h : ℝ) :
    HasDerivAt (fun s => ell0 K Lam mu r a b s h) (r * Real.exp (a - b) / K) b1 := by
  have hL : HasDerivAt (fun s => L1 r a b s) (2 * (2 * r) * Real.exp (a - b)) b1 := by
    unfold L1
    have := ((((hasDerivAt_id b1).const_mul (2 * r)).add_const (Real.exp (2 * b) - 1)).const_mul 2).mul_const
      (Real.exp (a - b))
    refine (this.congr_deriv (by simp)).congr_of_eventuallyEq ?_
    filter_upwards with x; simp; ring
  have := ((hL.div_const (4 * K)).sub (hasDerivAt_const b1 (r ^ 2 * Real.exp (a + b) * Lam / (2 * K)))).add
    (hasDerivAt_const b1 ((r ^ 2 * Real.exp (a + b) * mu ^ 2 / (2 * K)) * (Qf a b h - 1) ^ 2))
  refine this.congr_deriv ?_
  by_cases hK : K = 0
  · simp [hK]
  · field_simp; ring

/-- slot H. -/
theorem ell0_dh (K Lam mu r a b b1 h : ℝ) (hQ : Qf a b h = 1) :
    HasDerivAt (fun s => ell0 K Lam mu r a b b1 s) 0 h := by
  have h3 := deriv_sq_at_one (fun _ => r ^ 2 * Real.exp (a + b) * mu ^ 2 / (2 * K)) (fun s => Qf a b s) h _ _
    (hasDerivAt_const h _) (Qf_dh hQ).hasDerivAt hQ
  have := ((hasDerivAt_const h (L1 r a b b1 / (4 * K))).sub
    (hasDerivAt_const h (r ^ 2 * Real.exp (a + b) * Lam / (2 * K)))).add h3
  exact this.congr_deriv (by ring)

/-- slot p at p = p1 = 0: the derivative is r^2 e^{a+b} sig (W'(0) = F'(0) = 0). -/
theorem ell_dp (K Lam mu gam : ℝ) (W F : ℝ → ℝ) (hW1 : HasDerivAt W 0 0) (hF1 : HasDerivAt F 0 0)
    (r a a1 b b1 h h1 : ℝ) :
    HasDerivAt (fun s => ell K Lam mu gam W F r a a1 b b1 h h1 s 0)
      (r ^ 2 * Real.exp (a + b) * sig a a1 b b1 h h1) 0 := by
  set c := er a b h * (2 / r + a1 + b1) + er1 a a1 b b1 h h1 - sig a a1 b b1 h h1
  set E := r ^ 2 * Real.exp (a + b)
  set C0 := L1 r a b b1 / (4 * K) - E * Lam / (2 * K) + E * (mu ^ 2 * (Qf a b h - 1) ^ 2 / (2 * K))
  have hfun : (fun s => ell K Lam mu gam W F r a a1 b b1 h h1 s 0) =
      fun s => C0 + E * (s * sig a a1 b b1 h h1 - W s - gam * F (s * c)) := by
    funext s
    have hP : Pij r a a1 b b1 h h1 s 0 = s * c := by simp only [Pij, c]; ring
    unfold ell; rw [hP]; simp only [C0, E]; ring
  rw [hfun]
  have hF1' : HasDerivAt F 0 ((fun x => x * c) 0) := by simpa using hF1
  have hcomp := hF1'.comp (0 : ℝ) (hasDerivAt_mul_const c)
  have := (hasDerivAt_const (0 : ℝ) C0).add
    ((((hasDerivAt_mul_const (sig a a1 b b1 h h1)).sub hW1).sub (hcomp.const_mul gam)).const_mul E)
  refine this.congr_deriv ?_
  ring

/-- slot p' at p = p1 = 0: zero (F'(0) = 0). -/
theorem ell_dp1 (K Lam mu gam : ℝ) (W F : ℝ → ℝ) (hF1 : HasDerivAt F 0 0) (r a a1 b b1 h h1 : ℝ) :
    HasDerivAt (fun s => ell K Lam mu gam W F r a a1 b b1 h h1 0 s) 0 0 := by
  set e := er a b h
  set E := r ^ 2 * Real.exp (a + b)
  set C0 := L1 r a b b1 / (4 * K) - E * Lam / (2 * K) + E * (mu ^ 2 * (Qf a b h - 1) ^ 2 / (2 * K) - W 0)
  have hfun : (fun s => ell K Lam mu gam W F r a a1 b b1 h h1 0 s) = fun s => C0 - E * gam * F (s * e) := by
    funext s
    have hP : Pij r a a1 b b1 h h1 0 s = s * e := by simp only [Pij, e]; ring
    unfold ell; rw [hP]; simp only [C0, E]; ring
  rw [hfun]
  have hF1' : HasDerivAt F 0 ((fun x => x * e) 0) := by simpa using hF1
  have hcomp := hF1'.comp (0 : ℝ) (hasDerivAt_mul_const e)
  have := (hasDerivAt_const (0 : ℝ) C0).sub (hcomp.const_mul (E * gam))
  refine this.congr_deriv ?_
  ring

/-! ## The four reduced field equations on the stealth hole -/

section Main
variable (K Lam M mu gam s : ℝ) (W F : ℝ → ℝ)

/-- the background clock-vector field P = 0. -/
def P0 : ℝ → ℝ := fun _ => 0

theorem deriv_P0 : deriv P0 = fun _ => 0 := by funext x; exact deriv_const x 0

theorem EL_A_stealth (hK : K ≠ 0) (hs : s ^ 2 = 1) (hW0 : W 0 = 0) (hF0 : F 0 = 0) (r : ℝ) (hr : Dom M Lam r) :
    EL_A K Lam mu gam W F (A0 M Lam) (B0 M Lam) (H0 M Lam s) P0 r = 0 := by
  unfold EL_A
  simp only [deriv_P0, P0, ell_p0 K Lam mu gam W F hW0 hF0, deriv_const, sub_zero]
  rw [(ell0_da K Lam mu r _ _ _ _ (Q_bg M Lam s r hs hr)).deriv, (B0_hasDeriv M Lam r hr).deriv]
  rw [show Real.exp (A0 M Lam r + B0 M Lam r) = 1 from exp_ab M Lam r hr]
  unfold L1
  rw [show Real.exp (A0 M Lam r - B0 M Lam r) = f M Lam r from exp_amb M Lam r hr,
    exp_2b M Lam r hr]
  have hh := hamiltonian_A4 M Lam r hr.1.ne'
  have hf := hr.2.1.ne'
  unfold B1
  have : 2 * (2 * r * (-fp M Lam r / (2 * f M Lam r)) + (f M Lam r)⁻¹ - 1) * f M Lam r / (4 * K) -
      r ^ 2 * 1 * Lam / (2 * K) = -(r * fp M Lam r + f M Lam r - 1 + Lam * r ^ 2) / (2 * K) := by
    field_simp; ring
  rw [this, hh]; simp

theorem EL_B_stealth (hK : K ≠ 0) (hs : s ^ 2 = 1) (hW0 : W 0 = 0) (hF0 : F 0 = 0) (r : ℝ) (hr : Dom M Lam r) :
    EL_B K Lam mu gam W F (A0 M Lam) (B0 M Lam) (H0 M Lam s) P0 r = 0 := by
  unfold EL_B
  simp only [deriv_P0, P0, ell_p0 K Lam mu gam W F hW0 hF0, fun x a b b1 h => (ell0_db1 K Lam mu x a b b1 h).deriv]
  rw [(ell0_db K Lam mu r _ _ _ _ (Q_bg M Lam s r hs hr)).deriv, (B0_hasDeriv M Lam r hr).deriv]
  -- the outer derivative: x e^{A-B}/K = x f(x)/K near r
  have hev : (fun x => x * Real.exp (A0 M Lam x - B0 M Lam x) / K) =ᶠ[nhds r] fun x => x * f M Lam x / K := by
    filter_upwards [Dom_eventually M Lam r hr] with x hx
    rw [exp_amb M Lam x hx]
  have hd : HasDerivAt (fun x => x * f M Lam x / K) ((f M Lam r + r * fp M Lam r) / K) r := by
    have := ((hasDerivAt_id r).mul (f_hasDeriv M Lam r hr.1.ne')).div_const K
    exact this.congr_deriv (by simp)
  rw [hev.deriv_eq, hd.deriv]
  unfold dB B1
  rw [show Real.exp (A0 M Lam r + B0 M Lam r) = 1 from exp_ab M Lam r hr,
    show Real.exp (A0 M Lam r - B0 M Lam r) = f M Lam r from exp_amb M Lam r hr, exp_2b M Lam r hr]
  have hh := hamiltonian_A4 M Lam r hr.1.ne'
  have hf := hr.2.1.ne'
  have : (4 * (f M Lam r)⁻¹ * f M Lam r - 2 * (2 * r * (-fp M Lam r / (2 * f M Lam r)) + (f M Lam r)⁻¹ - 1) *
      f M Lam r) / (4 * K) - r ^ 2 * 1 * Lam / (2 * K) - (f M Lam r + r * fp M Lam r) / K =
      -(r * fp M Lam r + f M Lam r - 1 + Lam * r ^ 2) / (2 * K) := by
    field_simp; ring
  rw [this, hh]; simp

theorem EL_H_stealth (hs : s ^ 2 = 1) (hW0 : W 0 = 0) (hF0 : F 0 = 0) (r : ℝ) (hr : Dom M Lam r) :
    EL_H K Lam mu gam W F (A0 M Lam) (B0 M Lam) (H0 M Lam s) P0 r = 0 := by
  unfold EL_H
  simp only [deriv_P0, P0, ell_p0 K Lam mu gam W F hW0 hF0, deriv_const, sub_zero]
  exact (ell0_dh K Lam mu r _ _ _ _ (Q_bg M Lam s r hs hr)).deriv

theorem EL_p_stealth (hs : s ^ 2 = 1) (hW1 : HasDerivAt W 0 0) (hF1 : HasDerivAt F 0 0) (r : ℝ)
    (hr : Dom M Lam r) :
    EL_p K Lam mu gam W F (A0 M Lam) (B0 M Lam) (H0 M Lam s) P0 r = 0 := by
  unfold EL_p
  simp only [deriv_P0, P0, fun x a a1 b b1 h h1 => (ell_dp1 K Lam mu gam W F hF1 x a a1 b b1 h h1).deriv,
    deriv_const, sub_zero]
  rw [(ell_dp K Lam mu gam W F hW1 hF1 r _ _ _ _ _ _).deriv, (A0_hasDeriv M Lam r hr).deriv,
    (B0_hasDeriv M Lam r hr).deriv, (H0_hasDeriv M Lam s r hr).deriv, sig_bg M Lam s r hs hr, mul_zero]

/-- **S18 reduction (from the 1-D Lagrangian onward).** All four reduced Euler-Lagrange equations of action (A),
gamma_L F(Pi) kept, hold on Schwarzschild-de Sitter with the Painleve clock and P = 0, for every gamma_L
(any sign, so every L*), Lambda, M, mu_K, K != 0, and every W, F with W 0 = 0, W' 0 = 0, F 0 = 0, F' 0 = 0. -/
theorem stealth_reduced_EL (hK : K ≠ 0) (hs : s ^ 2 = 1) (hW0 : W 0 = 0) (hW1 : HasDerivAt W 0 0)
    (hF0 : F 0 = 0) (hF1 : HasDerivAt F 0 0) (r : ℝ) (hr : Dom M Lam r) :
    EL_A K Lam mu gam W F (A0 M Lam) (B0 M Lam) (H0 M Lam s) P0 r = 0 ∧
    EL_B K Lam mu gam W F (A0 M Lam) (B0 M Lam) (H0 M Lam s) P0 r = 0 ∧
    EL_H K Lam mu gam W F (A0 M Lam) (B0 M Lam) (H0 M Lam s) P0 r = 0 ∧
    EL_p K Lam mu gam W F (A0 M Lam) (B0 M Lam) (H0 M Lam s) P0 r = 0 :=
  ⟨EL_A_stealth K Lam M mu gam s W F hK hs hW0 hF0 r hr, EL_B_stealth K Lam M mu gam s W F hK hs hW0 hF0 r hr,
    EL_H_stealth K Lam M mu gam s W F hs hW0 hF0 r hr, EL_p_stealth K Lam M mu gam s W F hs hW1 hF1 r hr⟩

/-- **The one named premise (route R2).** Restricting action (A) to the static spherical ansatz (metric A, B; clock
t + h(r); P = p(r) times the unit radial vector orthogonal to n), integrating the angles and t, and dropping the
total derivative of `eh_total_derivative`, gives the 1-D Lagrangian `ell`; by Palais' principle of symmetric
criticality (compact SO(3) times static time translations), a configuration of that form solves the covariant field
equations of (A) iff the four reduced Euler-Lagrange expressions vanish. Lean cannot state the covariant side
(Mathlib has no pseudo-Riemannian curvature), so it enters as an explicit hypothesis about an abstract predicate. -/
def PalaisStaticSpherical (SolvesA : (ℝ → ℝ) → (ℝ → ℝ) → (ℝ → ℝ) → (ℝ → ℝ) → ℝ → Prop) : Prop :=
  ∀ (A B H P : ℝ → ℝ) (r : ℝ),
    (EL_A K Lam mu gam W F A B H P r = 0 ∧ EL_B K Lam mu gam W F A B H P r = 0 ∧
      EL_H K Lam mu gam W F A B H P r = 0 ∧ EL_p K Lam mu gam W F A B H P r = 0) → SolvesA A B H P r

theorem stealth_solves_A (SolvesA : (ℝ → ℝ) → (ℝ → ℝ) → (ℝ → ℝ) → (ℝ → ℝ) → ℝ → Prop)
    (palais : PalaisStaticSpherical K Lam mu gam W F SolvesA)
    (hK : K ≠ 0) (hs : s ^ 2 = 1) (hW0 : W 0 = 0) (hW1 : HasDerivAt W 0 0)
    (hF0 : F 0 = 0) (hF1 : HasDerivAt F 0 0) (r : ℝ) (hr : Dom M Lam r) :
    SolvesA (A0 M Lam) (B0 M Lam) (H0 M Lam s) P0 r :=
  palais _ _ _ _ r (stealth_reduced_EL K Lam M mu gam s W F hK hs hW0 hW1 hF0 hF1 r hr)

end Main

end
end BHS1.A4
