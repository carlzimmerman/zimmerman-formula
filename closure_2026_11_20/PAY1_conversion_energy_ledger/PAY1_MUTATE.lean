/-
PAY1 algebra and calculus certificate (2026-11-20). Lane closure_2026_11_20/PAY1_conversion_energy_ledger.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

Certifies the algebra and calculus the lane's ledger rests on, not physics, and no number, label or root of the
lane except the bound T12 states and the sign change T17 states. It does not certify that a conversion occurs, nor the integrals themselves:
the quadratures are the scripts'. Units as in the lane: accelerations in a0 where a statement has no a0 in it.

CONTENTS (18 theorems, one definition Dvir, and one private helper lemma: sq_lt_imp)
  T1  the support and the law: gh / (1 - gh / a0) = s + gh  iff  gh^2 = s (a0 - gh)
  T2  then the total field s + gh solves the law with source s: g^2 = s (a0 + g)
  T3  the net self term of held charge: - gh + gh / (1 - gh / a0) = gh^2 / (a0 - gh)
  T4  u = W - g^2 / (2 K) has derivative g^2 / (K (a0 - g)): the energy whose force is T3
  T5  the integrand of U_rep is positive: w^2 / 2 < - w - log(1 - w) for 0 < w < 1
  T6  X^2 + X = x^2, and X^2 / x^2 = 1 - 2 / (1 + sqrt(1 + 4 x^2))
  T7  d/dx arsinh(2 x) = 2 / sqrt(1 + 4 x^2): the antiderivative behind E_bh = - arsinh(2 x_t)
  T8  d/dx [ x - arsinh(2 x) + 2 x / (1 + sqrt(1 + 4 x^2)) ] = 1 - 2 / (1 + sqrt(1 + 4 x^2)): behind E_hhN
  T9  at the junction x_t^2 = Xs (1 + Xs): the bracket of T8 plus the outer tail Xs^2 / x_t is 2 x_t - arsinh(2 x_t)
  T10 d/dx Xs [ (log(x - a) - log(x + a)) / (2 a) + 1 / x ] = Xs^2 / (x^2 (x^2 - Xs)), a^2 = Xs: behind mu_H
  T11 ledger algebra: E_H - E_F = E_W + (E_bh + E_hhN) / 2, and if U_rep >= 0 it is at least (E_bh - E_hhN) / 2
  T12 at Xs = 59.5, given U_rep >= 0 and the closed forms: the difference exceeds 25.8
  T13 the vacuum inside the junction at kappa = 1/2: rho_DE c^2 (4 pi / 3) (x r_M)^3 = (16 pi / 3) x^3 G Mb^2 / r_M,
      and W / (rho_DE c^2) = [ - w - log(1 - w) ] / (16 pi)
  T14 the support's energy in closed form (the blind twin's): d/dX of
      (2/3) X sqrt X arsinh(1 / sqrt X) + (1/3) [ sqrt(X (1 + X)) - arsinh(sqrt X) ] is sqrt X arsinh(1 / sqrt X)
  T15 arsinh(2 sqrt(X (1 + X))) = 2 arsinh(sqrt X): the frozen closed forms of E_bh and E_hhN in the twin's variables
  T16 Dvir X, the closed form of the primary difference, is T14's closed form plus (E_bh + E_hhN) / 2
  T17 Dvir 2 < 0 < Dvir 3: the same-profile comparison changes sign between 2 and 3 M_b
(T6 is two theorems, T6_halo_quadratic and T6_halo_sq_over_sq.)
-/
import Mathlib

open Real

namespace PAY1

private theorem sq_lt_imp {s t : ℝ} (ht : 0 ≤ t) (h : s ^ 2 < t ^ 2) : s < t := by
  by_contra hlt
  have hlt' : t ≤ s := not_lt.mp hlt
  nlinarith [mul_nonneg (sub_nonneg.mpr hlt') (by linarith : (0:ℝ) ≤ s + t)]

/-- The law's halo function, as in FBC1. -/
noncomputable def halo (x : ℝ) : ℝ := (sqrt (1 + 4 * x ^ 2) - 1) / 2

/-- T1. The support law A = gh / (1 - gh / a0), set equal to the total field s + gh (s is the field of everything
that is not held), is the law's equation for the held field. -/
theorem T1_support_iff_law (a0 s gh : ℝ) (ha : 0 < a0) (hg : gh < a0) :
    gh / (1 - gh / a0) = s + gh ↔ gh ^ 2 = s * (a0 - gh) := by
  have hd : (0:ℝ) < a0 - gh := sub_pos.mpr hg
  have e : 1 - gh / a0 = (a0 - gh) / a0 := by
    field_simp
  rw [e, div_div_eq_mul_div, div_eq_iff hd.ne']
  constructor <;> intro h <;> nlinarith [h]

/-- T2. With T1's relation the total field g = s + gh obeys g^2 = s (a0 + g): the law with s as its source. -/
theorem T2_total_field_is_law (a0 s gh : ℝ) (h : gh ^ 2 = s * (a0 - gh)) :
    (s + gh) ^ 2 = s * (a0 + (s + gh)) := by
  linear_combination h

/-- T3. The held charge's own Newtonian pull and its support leave an outward term of second order. -/
theorem T3_net_self_term (a0 gh : ℝ) (ha : 0 < a0) (hg : gh < a0) :
    -gh + gh / (1 - gh / a0) = gh ^ 2 / (a0 - gh) := by
  have hd : (0:ℝ) < a0 - gh := sub_pos.mpr hg
  have e : 1 - gh / a0 = (a0 - gh) / a0 := by
    field_simp
  rw [e, div_div_eq_mul_div, eq_div_iff hd.ne']
  have h2 : gh * a0 / (a0 - gh) * (a0 - gh) = gh * a0 := div_mul_cancel₀ _ hd.ne'
  linear_combination h2

/-- T4. The energy density that replaces the Newtonian one for held charge, u(g) = W(g) - g^2 / (2 K) with
W(g) = (a0^2 / K) [ - g / a0 - log(1 - g / a0) ], has derivative g^2 / (K (a0 - g)). -/
theorem T4_u_deriv (a0 K g : ℝ) (ha : 0 < a0) (hK : K ≠ 0) (hg : g < a0) :
    HasDerivAt (fun p : ℝ => a0 ^ 2 / K * (-(p / a0) - log (1 - p / a0)) - p ^ 2 / (2 * K))
      (g ^ 2 / (K * (a0 - g))) g := by
  have hga : g / a0 < 1 := by
    rw [div_lt_one ha]
    exact hg
  have hne : 1 - g / a0 ≠ 0 := (by linarith : (0:ℝ) < 1 - g / a0).ne'
  have hne' : a0 - g ≠ 0 := (sub_pos.mpr hg).ne'
  have h1 : HasDerivAt (fun q : ℝ => q / a0) (1 / a0) g := (hasDerivAt_id' g).div_const a0
  have h2 : HasDerivAt (fun q : ℝ => 1 - q / a0) (0 - 1 / a0) g :=
    (hasDerivAt_const g (1:ℝ)).fun_sub h1
  have h3 := h2.log hne
  have h4 : HasDerivAt (fun q : ℝ => -(q / a0) - log (1 - q / a0))
      (-(1 / a0) - (0 - 1 / a0) / (1 - g / a0)) g := h1.fun_neg.fun_sub h3
  have h5 := h4.const_mul (a0 ^ 2 / K)
  have h6 : HasDerivAt (fun q : ℝ => q ^ 2 / (2 * K)) (2 * g / (2 * K)) g := by
    have h := (hasDerivAt_pow 2 g).div_const (2 * K)
    refine h.congr_deriv ?_
    rw [show (2 - 1 : ℕ) = 1 from rfl]
    push_cast
    ring
  refine (h5.fun_sub h6).congr_deriv ?_
  field_simp
  ring

/-- T5. For 0 < w < 1 the support's energy density exceeds the Newtonian one it replaces:
w^2 / 2 < - w - log(1 - w). So U_rep is positive for any held charge. -/
theorem T5_integrand_positive (w : ℝ) (h0 : 0 < w) (h1 : w < 1) :
    w ^ 2 / 2 < -w - log (1 - w) := by
  have habs : |w| < 1 := by
    rw [abs_lt]
    constructor <;> linarith
  have hs := Real.hasSum_pow_div_log_of_abs_lt_one habs
  have hle : ∑ i ∈ Finset.range 3, w ^ (i + 1) / ((i : ℝ) + 1) ≤ -log (1 - w) := by
    refine sum_le_hasSum (Finset.range 3) (fun i _ => ?_) hs
    positivity
  have e : ∑ i ∈ Finset.range 3, w ^ (i + 1) / ((i : ℝ) + 1) = w + w ^ 2 / 2 + w ^ 3 / 3 := by
    simp [Finset.sum_range_succ]
    ring
  rw [e] at hle
  have h3 : 0 < w ^ 3 / 3 := by positivity
  linarith

/-- T6a. X^2 + X = x^2. -/
theorem T6_halo_quadratic (x : ℝ) : halo x ^ 2 + halo x = x ^ 2 := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  unfold halo
  linear_combination (1 / 4) * hs

/-- T6b. X^2 / x^2 = 1 - 2 / (1 + sqrt(1 + 4 x^2)). -/
theorem T6_halo_sq_over_sq (x : ℝ) (hx : x ≠ 0) :
    halo x ^ 2 / x ^ 2 = 1 - 2 / (1 + sqrt (1 + 4 * x ^ 2)) := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  have hs0 : 0 ≤ sqrt (1 + 4 * x ^ 2) := sqrt_nonneg _
  have hd : (1 + sqrt (1 + 4 * x ^ 2)) ≠ 0 := (by linarith : (0:ℝ) < 1 + sqrt (1 + 4 * x ^ 2)).ne'
  have hx2 : x ^ 2 ≠ 0 := pow_ne_zero 2 hx
  have hq := T6_halo_quadratic x
  have hX : halo x * (1 + sqrt (1 + 4 * x ^ 2)) = 2 * x ^ 2 := by
    unfold halo
    linear_combination (1 / 2) * hs
  have e1 : halo x ^ 2 = x ^ 2 - halo x := by linarith
  have e2 : halo x / x ^ 2 = 2 / (1 + sqrt (1 + 4 * x ^ 2)) := by
    rw [div_eq_div_iff hx2 hd]
    exact hX
  rw [e1, sub_div, div_self hx2, e2]

/-- T7. d/dx arsinh(2 x) = 2 / sqrt(1 + 4 x^2). With X'(x) / x = 2 / sqrt(1 + 4 x^2) this is E_bh = - arsinh(2 x_t). -/
theorem T7_arsinh_deriv (x : ℝ) :
    HasDerivAt (fun y : ℝ => arsinh (2 * y)) (2 / sqrt (1 + 4 * x ^ 2)) x := by
  have h1 : HasDerivAt (fun y : ℝ => 2 * y) 2 x := by
    simpa using (hasDerivAt_id' x).const_mul (2:ℝ)
  have h2 := (Real.hasDerivAt_arsinh (2 * x)).comp x h1
  have e : (sqrt (1 + (2 * x) ^ 2))⁻¹ * 2 = 2 / sqrt (1 + 4 * x ^ 2) := by
    rw [show (2 * x) ^ 2 = 4 * x ^ 2 by ring]
    ring
  rw [← e]
  exact h2

/-- T8. d/dx [ x - arsinh(2 x) + 2 x / (1 + sqrt(1 + 4 x^2)) ] = 1 - 2 / (1 + sqrt(1 + 4 x^2)), which is
X^2 / x^2 by T6b: the antiderivative of the inner part of the Newtonian self-energy. -/
theorem T8_self_energy_antiderivative (x : ℝ) :
    HasDerivAt (fun y : ℝ => y - arsinh (2 * y) + 2 * y / (1 + sqrt (1 + 4 * y ^ 2)))
      (1 - 2 / (1 + sqrt (1 + 4 * x ^ 2))) x := by
  have hpos : (0:ℝ) < 1 + 4 * x ^ 2 := by positivity
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt hpos.le
  have hsp : 0 < sqrt (1 + 4 * x ^ 2) := sqrt_pos.mpr hpos
  have hd : (1 + sqrt (1 + 4 * x ^ 2)) ≠ 0 := (by linarith : (0:ℝ) < 1 + sqrt (1 + 4 * x ^ 2)).ne'
  have hin : HasDerivAt (fun y : ℝ => 1 + 4 * y ^ 2) (8 * x) x := by
    have h := ((hasDerivAt_pow 2 x).const_mul 4).const_add 1
    refine h.congr_deriv ?_
    rw [show (2 - 1 : ℕ) = 1 from rfl]
    push_cast
    ring
  have hsq := hin.sqrt hpos.ne'
  have hden : HasDerivAt (fun y : ℝ => 1 + sqrt (1 + 4 * y ^ 2)) (8 * x / (2 * sqrt (1 + 4 * x ^ 2))) x :=
    hsq.const_add 1
  have hnum : HasDerivAt (fun y : ℝ => 2 * y) 2 x := by
    simpa using (hasDerivAt_id' x).const_mul (2:ℝ)
  have hq : HasDerivAt (fun y : ℝ => 2 * y / (1 + sqrt (1 + 4 * y ^ 2)))
      ((2 * (1 + sqrt (1 + 4 * x ^ 2)) - 2 * x * (8 * x / (2 * sqrt (1 + 4 * x ^ 2))))
        / (1 + sqrt (1 + 4 * x ^ 2)) ^ 2) x := hnum.div hden hd
  have hall := ((hasDerivAt_id' x).fun_sub (T7_arsinh_deriv x)).fun_add hq
  refine hall.congr_deriv ?_
  field_simp
  linear_combination 2 * hs

/-- T9. At the junction, x_t^2 = Xs (1 + Xs): the bracket of T8 at x_t plus the outer tail Xs^2 / x_t equals
2 x_t - arsinh(2 x_t). Hence |E_hhN| = x_t - arsinh(2 x_t) / 2. -/
theorem T9_junction_closed_form (Xs xt : ℝ) (hX : 0 < Xs) (hxt : 0 < xt) (h : xt ^ 2 = Xs * (1 + Xs)) :
    xt - arsinh (2 * xt) + 2 * xt / (1 + sqrt (1 + 4 * xt ^ 2)) + Xs ^ 2 / xt = 2 * xt - arsinh (2 * xt) := by
  have e : 1 + 4 * xt ^ 2 = (2 * Xs + 1) ^ 2 := by rw [h]; ring
  have hs : sqrt (1 + 4 * xt ^ 2) = 2 * Xs + 1 := by
    rw [e, sqrt_sq (by linarith)]
  rw [hs]
  have h1 : (1 + (2 * Xs + 1)) ≠ 0 := by positivity
  field_simp
  nlinarith [h]

/-- T10. d/dx Xs [ (log(x - a) - log(x + a)) / (2 a) + 1 / x ] = Xs^2 / (x^2 (x^2 - Xs)) for x > a > 0, a^2 = Xs.
The right side is the outward term of T3 for a charge Xs seen from x; its integral from x_t out is the closed
form of the last unit's energy. -/
theorem T10_repulsion_antiderivative (Xs a x : ℝ) (ha : 0 < a) (hXs : a ^ 2 = Xs) (hx : a < x) :
    HasDerivAt (fun y : ℝ => Xs * ((log (y - a) - log (y + a)) / (2 * a) + 1 / y))
      (Xs ^ 2 / (x ^ 2 * (x ^ 2 - Xs))) x := by
  have hx0 : 0 < x := lt_trans ha hx
  have hm : x - a ≠ 0 := (sub_pos.mpr hx).ne'
  have hp : x + a ≠ 0 := (by linarith : (0:ℝ) < x + a).ne'
  have hxx : x ^ 2 - Xs ≠ 0 := by
    rw [← hXs]
    have : (0:ℝ) < x ^ 2 - a ^ 2 := by nlinarith [mul_pos (sub_pos.mpr hx) (by linarith : (0:ℝ) < x + a)]
    exact this.ne'
  have h1 : HasDerivAt (fun y : ℝ => log (y - a)) (1 / (x - a)) x :=
    ((hasDerivAt_id' x).sub_const a).log hm
  have h2 : HasDerivAt (fun y : ℝ => log (y + a)) (1 / (x + a)) x :=
    ((hasDerivAt_id' x).add_const a).log hp
  have h3 : HasDerivAt (fun y : ℝ => (log (y - a) - log (y + a)) / (2 * a))
      ((1 / (x - a) - 1 / (x + a)) / (2 * a)) x := (h1.fun_sub h2).div_const (2 * a)
  have h4 : HasDerivAt (fun y : ℝ => 1 / y) (-(1 / x ^ 2)) x := by
    have h := hasDerivAt_inv hx0.ne'
    simpa [one_div] using h
  have h5 := (h3.fun_add h4).const_mul Xs
  refine h5.congr_deriv ?_
  subst hXs
  have hxa : x ^ 2 - a ^ 2 ≠ 0 := hxx
  field_simp
  ring

/-- T11. Ledger algebra. The held state against the same profile as virialised ordinary matter:
E_H - E_F = E_W + (E_bh + E_hhN) / 2; and if U_rep = E_W + E_hhN >= 0 the difference is at least
(E_bh - E_hhN) / 2, half of (the Newtonian self-energy's size minus the baryon well's). -/
theorem T11_ledger (Ebh EhhN EW : ℝ) :
    (Ebh + EhhN + EW) - (Ebh + EhhN) / 2 = EW + (Ebh + EhhN) / 2 ∧
      (0 ≤ EW + EhhN → (Ebh - EhhN) / 2 ≤ (Ebh + EhhN + EW) - (Ebh + EhhN) / 2) := by
  constructor
  · ring
  · intro h
    linarith

/-- T12. At Xs = 59.5 with the closed forms E_bh = - arsinh(2 x_t), E_hhN = - (x_t - arsinh(2 x_t) / 2) and
U_rep >= 0, the difference of T11 exceeds 25.8 (in units M_b v_f^2). Arithmetic on the closed forms. -/
theorem T12_bound_at_59_5 (xt EW : ℝ) (hxt : 0 < xt) (h : xt ^ 2 = 59.5 * (1 + 59.5))
    (hU : 0 ≤ EW + -(xt - arsinh (2 * xt) / 2)) :
    25.8 < (-arsinh (2 * xt) + -(xt - arsinh (2 * xt) / 2) + EW)
      - (-arsinh (2 * xt) + -(xt - arsinh (2 * xt) / 2)) / 2 := by
  have hlo : (59.99:ℝ) < xt := by
    apply sq_lt_imp hxt.le
    rw [h]
    norm_num
  have hhi : xt < 60 := by
    apply sq_lt_imp (by norm_num)
    rw [h]
    norm_num
  have e : 1 + (2 * xt) ^ 2 = (2 * 59.5 + 1) ^ 2 := by
    have : (2 * xt) ^ 2 = 4 * xt ^ 2 := by ring
    rw [this, h]
    norm_num
  have hs : sqrt (1 + (2 * xt) ^ 2) = 2 * 59.5 + 1 := by
    rw [e, sqrt_sq (by norm_num)]
  have harg : 2 * xt + sqrt (1 + (2 * xt) ^ 2) < 240 := by
    rw [hs]
    linarith
  have hargpos : 0 < 2 * xt + sqrt (1 + (2 * xt) ^ 2) := by
    rw [hs]
    linarith
  have hexp : (240:ℝ) < exp 5.5 := by
    apply sq_lt_imp (exp_pos _).le
    have h1 : exp 5.5 ^ 2 = exp 1 ^ 11 := by
      rw [← Real.exp_nat_mul, ← Real.exp_nat_mul]
      norm_num
    rw [h1]
    have h2 : (2.7182818283:ℝ) ^ 11 < exp 1 ^ 11 :=
      pow_lt_pow_left₀ Real.exp_one_gt_d9 (by norm_num) (by norm_num)
    have h3 : (240:ℝ) ^ 2 < (2.7182818283:ℝ) ^ 11 := by norm_num
    linarith
  have hlog : arsinh (2 * xt) < 5.5 := by
    unfold Real.arsinh
    rw [Real.log_lt_iff_lt_exp hargpos]
    linarith
  linarith [(T11_ledger (-arsinh (2 * xt)) (-(xt - arsinh (2 * xt) / 2)) EW).2 hU]

/-- T13. At kappa = 1/2 the action's relation gives rho_DE c^2 = 4 a0^2 / G. With a0 r_M^2 = G Mb, the dark energy
inside the radius x r_M is (16 pi / 3) x^3 G Mb^2 / r_M; and with K = 4 pi G the support's energy density
(a0^2 / K) wt is wt / (16 pi) of rho_DE c^2. -/
theorem T13_vacuum (a0 G Mb rM x wt : ℝ) (ha : 0 < a0) (hG : 0 < G) (hr : 0 < rM)
    (hM : a0 * rM ^ 2 = G * Mb) :
    4 * a0 ^ 2 / G * (4 * π / 3) * (x * rM) ^ 3 = 16 * π / 3 * x ^ 3 * (G * Mb ^ 2 / rM) ∧
      a0 ^ 2 / (4 * π * G) * wt / (4 * a0 ^ 2 / G) = wt / (16 * π) := by
  have hMb : Mb = a0 * rM ^ 2 / G := by
    rw [eq_div_iff hG.ne']
    linarith
  constructor
  · rw [hMb]
    field_simp
    ring
  · field_simp
    ring

/-- The closed form of the primary difference, section 2's D_vir = E_W + (E_bh + E_hhN) / 2 at held charge X:
(2/3) X sqrt X arsinh(1 / sqrt X) - (1/6) sqrt(X (1 + X)) - (5/6) arsinh(sqrt X). T14 to T16 tie it to the pieces. -/
noncomputable def Dvir (X : ℝ) : ℝ :=
  2 / 3 * (X * sqrt X * arsinh (1 / sqrt X)) - 1 / 6 * sqrt (X * (1 + X)) - 5 / 6 * arsinh (sqrt X)

/-- T14. The support's energy in closed form, S(X) = (2/3) X sqrt X arsinh(1 / sqrt X)
+ (1/3) [ sqrt(X (1 + X)) - arsinh(sqrt X) ], has derivative sqrt X arsinh(1 / sqrt X): the support energy of the
last unit of held charge at its equilibrium radius (T10's logarithm at x_t, written as an inverse hyperbolic
sine). The closed form is the blind twin's. -/
theorem T14_support_closed_form (X : ℝ) (hX : 0 < X) :
    HasDerivAt (fun y : ℝ => 2 / 3 * (y * sqrt y * arsinh (1 / sqrt y))
        + 1 / 3 * (sqrt (y * (1 + y)) - arsinh (sqrt y)))
      (sqrt X * arsinh (1 / sqrt X)) X := by
  obtain ⟨s, hs0, rfl⟩ : ∃ s : ℝ, 0 < s ∧ X = s ^ 2 :=
    ⟨sqrt X, sqrt_pos.mpr hX, (sq_sqrt hX.le).symm⟩
  have hss : sqrt (s ^ 2) = s := sqrt_sq hs0.le
  have hsne : s ≠ 0 := hs0.ne'
  have hr0 : (0:ℝ) < 1 + s ^ 2 := by positivity
  have hrne : sqrt (1 + s ^ 2) ≠ 0 := (sqrt_pos.mpr hr0).ne'
  have hs2ne : s ^ 2 ≠ 0 := pow_ne_zero 2 hsne
  have hsqne : sqrt (s ^ 2) ≠ 0 := by
    rw [hss]
    exact hsne
  have h1 : HasDerivAt (fun y : ℝ => sqrt y) (1 / (2 * sqrt (s ^ 2))) (s ^ 2) :=
    Real.hasDerivAt_sqrt hs2ne
  have h2 : HasDerivAt (fun y : ℝ => 1 / sqrt y)
      ((0 * sqrt (s ^ 2) - 1 * (1 / (2 * sqrt (s ^ 2)))) / sqrt (s ^ 2) ^ 2) (s ^ 2) :=
    (hasDerivAt_const (s ^ 2) (1:ℝ)).div h1 hsqne
  have h3' := (Real.hasDerivAt_arsinh (1 / sqrt (s ^ 2))).comp (s ^ 2) h2
  have h3 : HasDerivAt (fun y : ℝ => arsinh (1 / sqrt y))
      ((sqrt (1 + (1 / sqrt (s ^ 2)) ^ 2))⁻¹ *
        ((0 * sqrt (s ^ 2) - 1 * (1 / (2 * sqrt (s ^ 2)))) / sqrt (s ^ 2) ^ 2)) (s ^ 2) := h3'
  have h4 : HasDerivAt (fun y : ℝ => y * sqrt y)
      (1 * sqrt (s ^ 2) + s ^ 2 * (1 / (2 * sqrt (s ^ 2)))) (s ^ 2) :=
    (hasDerivAt_id' (s ^ 2)).fun_mul h1
  have h5 : HasDerivAt (fun y : ℝ => y * (1 + y)) (1 * (1 + s ^ 2) + s ^ 2 * 1) (s ^ 2) :=
    (hasDerivAt_id' (s ^ 2)).fun_mul ((hasDerivAt_id' (s ^ 2)).const_add 1)
  have hprod : s ^ 2 * (1 + s ^ 2) ≠ 0 := mul_ne_zero hs2ne hr0.ne'
  have h6 := h5.sqrt hprod
  have h7' := (Real.hasDerivAt_arsinh (sqrt (s ^ 2))).comp (s ^ 2) h1
  have h7 : HasDerivAt (fun y : ℝ => arsinh (sqrt y))
      ((sqrt (1 + sqrt (s ^ 2) ^ 2))⁻¹ * (1 / (2 * sqrt (s ^ 2)))) (s ^ 2) := h7'
  have hall := ((h4.fun_mul h3).const_mul (2 / 3 : ℝ)).fun_add ((h6.fun_sub h7).const_mul (1 / 3 : ℝ))
  refine hall.congr_deriv ?_
  have e1 : sqrt (1 + (1 / s) ^ 2) = sqrt (1 + s ^ 2) / s := by
    have e : 1 + (1 / s) ^ 2 = (1 + s ^ 2) / s ^ 2 := by
      rw [div_pow, one_pow, eq_div_iff hs2ne, add_mul, div_mul_cancel₀ _ hs2ne]
      ring
    rw [e, sqrt_div hr0.le, hss]
  have e2 : sqrt (s ^ 2 * (1 + s ^ 2)) = s * sqrt (1 + s ^ 2) := by
    rw [sqrt_mul (sq_nonneg s), hss]
  simp only [hss, e1, e2]
  field_simp
  ring

/-- T15. arsinh(2 sqrt(X (1 + X))) = 2 arsinh(sqrt X). With x_t = sqrt(X (1 + X)) the frozen closed forms
E_bh = - arsinh(2 x_t) and E_hhN = - (x_t - arsinh(2 x_t) / 2) are - 2 arsinh(sqrt X) and - (x_t - arsinh(sqrt X)). -/
theorem T15_double_angle (X : ℝ) (hX : 0 < X) :
    arsinh (2 * sqrt (X * (1 + X))) = 2 * arsinh (sqrt X) := by
  have hs2 : sqrt X ^ 2 = X := sq_sqrt hX.le
  have h1X : (0:ℝ) < 1 + X := by linarith
  have hr2 : sqrt (1 + X) ^ 2 = 1 + X := sq_sqrt h1X.le
  have hm : sqrt (X * (1 + X)) = sqrt X * sqrt (1 + X) := sqrt_mul hX.le _
  have e1 : sqrt (1 + (2 * sqrt (X * (1 + X))) ^ 2) = 2 * X + 1 := by
    have e : 1 + (2 * sqrt (X * (1 + X))) ^ 2 = (2 * X + 1) ^ 2 := by
      rw [mul_pow, sq_sqrt (mul_nonneg hX.le h1X.le)]
      ring
    rw [e, sqrt_sq (by linarith)]
  have e2 : sqrt (1 + sqrt X ^ 2) = sqrt (1 + X) := by
    rw [hs2]
  have e3 : 2 * log (sqrt X + sqrt (1 + X)) = log ((sqrt X + sqrt (1 + X)) ^ 2) := by
    rw [Real.log_pow]
    norm_num
  unfold Real.arsinh
  rw [e1, e2, e3, hm]
  congr 1
  linear_combination (-1 : ℝ) * hs2 - hr2

/-- T16. The definition Dvir is section 2's difference built from the pieces: with x_t = sqrt(X (1 + X)),
Dvir X = S(X) + (E_bh + E_hhN) / 2, S the support's closed form of T14 and E_bh, E_hhN the frozen closed forms. -/
theorem T16_dvir_from_pieces (X : ℝ) (hX : 0 < X) :
    Dvir X = (2 / 3 * (X * sqrt X * arsinh (1 / sqrt X)) + 1 / 3 * (sqrt (X * (1 + X)) - arsinh (sqrt X)))
      + (-arsinh (2 * sqrt (X * (1 + X)))
          + -(sqrt (X * (1 + X)) - arsinh (2 * sqrt (X * (1 + X))) / 2)) / 2 := by
  rw [T15_double_angle X hX]
  unfold Dvir
  ring

/-- T17. The closed form changes sign between 2 and 3: Dvir 2 < 0 < Dvir 3. The same-profile comparison releases
at Xs = 2 and absorbs at Xs = 3; the root 2.3668 is the scripts'. Uses 1.4142 < sqrt 2 < 1.4143,
1.732 < sqrt 3 < 1.7321 and 2.7182818283 < e < 2.7182818286. -/
theorem T17_sign_change : Dvir 2 < 0 ∧ 0 < Dvir 3 := by
  have h2 : sqrt 2 ^ 2 = 2 := sq_sqrt (by norm_num)
  have h3 : sqrt 3 ^ 2 = 3 := sq_sqrt (by norm_num)
  have p2 : 0 < sqrt 2 := sqrt_pos.mpr (by norm_num)
  have p3 : 0 < sqrt 3 := sqrt_pos.mpr (by norm_num)
  have s2lo : (1.4142:ℝ) < sqrt 2 := by
    apply sq_lt_imp p2.le
    rw [h2]
    norm_num
  have s2hi : sqrt 2 < 1.4143 := by
    apply sq_lt_imp (by norm_num)
    rw [h2]
    norm_num
  have s3lo : (1.732:ℝ) < sqrt 3 := by
    apply sq_lt_imp p3.le
    rw [h3]
    norm_num
  have s3hi : sqrt 3 < 1.7321 := by
    apply sq_lt_imp (by norm_num)
    rw [h3]
    norm_num
  constructor
  · have r2 : sqrt (1 + (1 / sqrt 2) ^ 2) = sqrt 3 / sqrt 2 := by
      have e : 1 + (1 / sqrt 2) ^ 2 = (sqrt 3 / sqrt 2) ^ 2 := by
        rw [div_pow, div_pow, h2, h3]
        norm_num
      rw [e, sqrt_sq (div_nonneg p3.le p2.le)]
    have a2 : arsinh (1 / sqrt 2) = log ((1 + sqrt 3) / sqrt 2) := by
      unfold Real.arsinh
      rw [r2, ← add_div]
    have b2 : arsinh (sqrt 2) = log (sqrt 2 + sqrt 3) := by
      unfold Real.arsinh
      rw [h2, show (1:ℝ) + 2 = 3 by norm_num]
    have c2 : sqrt (2 * (1 + 2)) = sqrt 2 * sqrt 3 := by
      rw [show (1:ℝ) + 2 = 3 by norm_num, sqrt_mul (by norm_num : (0:ℝ) ≤ 2)]
    have hq : (1 + sqrt 3) / sqrt 2 < 1.932 := by
      rw [div_lt_iff₀ p2]
      linarith
    have hq0 : 0 ≤ (1 + sqrt 3) / sqrt 2 := by positivity
    have hE3 : (1 + sqrt 3) / sqrt 2 < exp (2 / 3) := by
      have hpow : exp (2 / 3) ^ 3 = exp 1 ^ 2 := by
        rw [← Real.exp_nat_mul, ← Real.exp_nat_mul]
        norm_num
      have hlow : (2.7182818283:ℝ) ^ 2 < exp 1 ^ 2 :=
        pow_lt_pow_left₀ Real.exp_one_gt_d9 (by norm_num) (by norm_num)
      have hx : ((1 + sqrt 3) / sqrt 2) ^ 3 < (1.932:ℝ) ^ 3 :=
        pow_lt_pow_left₀ hq hq0 (by norm_num)
      have hnum : (1.932:ℝ) ^ 3 < (2.7182818283:ℝ) ^ 2 := by norm_num
      apply lt_of_pow_lt_pow_left₀ 3 (exp_pos _).le
      rw [hpow]
      linarith
    have hE4 : exp (9 / 8) < sqrt 2 + sqrt 3 := by
      have hpow : exp (9 / 8) ^ 8 = exp 1 ^ 9 := by
        rw [← Real.exp_nat_mul, ← Real.exp_nat_mul]
        norm_num
      have hup : exp 1 ^ 9 < (2.7182818286:ℝ) ^ 9 :=
        pow_lt_pow_left₀ Real.exp_one_lt_d9 (exp_pos _).le (by norm_num)
      have hx : (3.1462:ℝ) ^ 8 < (sqrt 2 + sqrt 3) ^ 8 :=
        pow_lt_pow_left₀ (by linarith) (by norm_num) (by norm_num)
      have hnum : (2.7182818286:ℝ) ^ 9 < (3.1462:ℝ) ^ 8 := by norm_num
      apply lt_of_pow_lt_pow_left₀ 8 (add_pos p2 p3).le
      rw [hpow]
      linarith
    have hA : log ((1 + sqrt 3) / sqrt 2) < 2 / 3 :=
      (Real.log_lt_iff_lt_exp (by positivity)).mpr hE3
    have hB : 9 / 8 < log (sqrt 2 + sqrt 3) :=
      (Real.lt_log_iff_exp_lt (by positivity)).mpr hE4
    unfold Dvir
    rw [a2, b2, c2]
    nlinarith [mul_pos p2 (sub_pos.mpr hA), mul_pos (sub_pos.mpr s2lo) (sub_pos.mpr s3lo)]
  · have r3 : sqrt (1 + (1 / sqrt 3) ^ 2) = 2 / sqrt 3 := by
      have e : 1 + (1 / sqrt 3) ^ 2 = (2 / sqrt 3) ^ 2 := by
        rw [div_pow, div_pow, h3]
        norm_num
      rw [e, sqrt_sq (div_nonneg (by norm_num) p3.le)]
    have a3 : arsinh (1 / sqrt 3) = log (sqrt 3) := by
      unfold Real.arsinh
      rw [r3, ← add_div]
      congr 1
      rw [div_eq_iff p3.ne']
      nlinarith [h3]
    have b3 : arsinh (sqrt 3) = log (sqrt 3 + 2) := by
      unfold Real.arsinh
      rw [h3, show (1:ℝ) + 3 = 2 ^ 2 by norm_num, sqrt_sq (by norm_num : (0:ℝ) ≤ 2)]
    have c3 : sqrt (3 * (1 + 3)) = 2 * sqrt 3 := by
      have e : (3:ℝ) * (1 + 3) = (2 * sqrt 3) ^ 2 := by
        rw [mul_pow, h3]
        norm_num
      rw [e, sqrt_sq (mul_nonneg (by norm_num) p3.le)]
    have hL3 : 1 < log 3 :=
      (Real.lt_log_iff_exp_lt (by norm_num)).mpr (by linarith [Real.exp_one_lt_d9])
    have hE2 : sqrt 3 + 2 < exp (4 / 3) := by
      have hpow : exp (4 / 3) ^ 3 = exp 1 ^ 4 := by
        rw [← Real.exp_nat_mul, ← Real.exp_nat_mul]
        norm_num
      have hlow : (2.7182818283:ℝ) ^ 4 < exp 1 ^ 4 :=
        pow_lt_pow_left₀ Real.exp_one_gt_d9 (by norm_num) (by norm_num)
      have hx : (sqrt 3 + 2) ^ 3 < (3.7321:ℝ) ^ 3 :=
        pow_lt_pow_left₀ (by linarith) (by positivity) (by norm_num)
      have hnum : (3.7321:ℝ) ^ 3 < (2.7182818283:ℝ) ^ 4 := by norm_num
      apply lt_of_pow_lt_pow_left₀ 3 (exp_pos _).le
      rw [hpow]
      linarith
    have hM : log (sqrt 3 + 2) < 4 / 3 :=
      (Real.log_lt_iff_lt_exp (by positivity)).mpr hE2
    unfold Dvir
    rw [a3, b3, c3, Real.log_sqrt (by norm_num : (0:ℝ) ≤ 3)]
    nlinarith [mul_pos p3 (sub_pos.mpr hL3)]

/-! ## MUTANTS. Each must fail. The text above this line is PAY1.lean, unchanged. -/

/-- MUTANT of sq_lt_imp: `) : s < t` becomes `) : t < s`. Same proof. Must fail. -/
theorem M_sq_lt_imp {s t : ℝ} (ht : 0 ≤ t) (h : s ^ 2 < t ^ 2) : t < s := by
  by_contra hlt
  have hlt' : t ≤ s := not_lt.mp hlt
  nlinarith [mul_nonneg (sub_nonneg.mpr hlt') (by linarith : (0:ℝ) ≤ s + t)]

/-- MUTANT of T1_support_iff_law: `gh ^ 2 = s * (a0 - gh)` becomes `gh ^ 2 = s * (a0 + gh)`. Same proof. Must fail. -/
theorem M_T1_support_iff_law (a0 s gh : ℝ) (ha : 0 < a0) (hg : gh < a0) :
    gh / (1 - gh / a0) = s + gh ↔ gh ^ 2 = s * (a0 + gh) := by
  have hd : (0:ℝ) < a0 - gh := sub_pos.mpr hg
  have e : 1 - gh / a0 = (a0 - gh) / a0 := by
    field_simp
  rw [e, div_div_eq_mul_div, div_eq_iff hd.ne']
  constructor <;> intro h <;> nlinarith [h]

/-- MUTANT of T2_total_field_is_law: `s * (a0 + (s + gh))` becomes `s * (a0 - (s + gh))`. Same proof. Must fail. -/
theorem M_T2_total_field_is_law (a0 s gh : ℝ) (h : gh ^ 2 = s * (a0 - gh)) :
    (s + gh) ^ 2 = s * (a0 - (s + gh)) := by
  linear_combination h

/-- MUTANT of T3_net_self_term: `= gh ^ 2 / (a0 - gh)` becomes `= gh ^ 2 / (a0 + gh)`. Same proof. Must fail. -/
theorem M_T3_net_self_term (a0 gh : ℝ) (ha : 0 < a0) (hg : gh < a0) :
    -gh + gh / (1 - gh / a0) = gh ^ 2 / (a0 + gh) := by
  have hd : (0:ℝ) < a0 - gh := sub_pos.mpr hg
  have e : 1 - gh / a0 = (a0 - gh) / a0 := by
    field_simp
  rw [e, div_div_eq_mul_div, eq_div_iff hd.ne']
  have h2 : gh * a0 / (a0 - gh) * (a0 - gh) = gh * a0 := div_mul_cancel₀ _ hd.ne'
  linear_combination h2

/-- MUTANT of T4_u_deriv: `(g ^ 2 / (K * (a0 - g))) g` becomes `(g ^ 2 / (K * (a0 + g))) g`. Same proof. Must fail. -/
theorem M_T4_u_deriv (a0 K g : ℝ) (ha : 0 < a0) (hK : K ≠ 0) (hg : g < a0) :
    HasDerivAt (fun p : ℝ => a0 ^ 2 / K * (-(p / a0) - log (1 - p / a0)) - p ^ 2 / (2 * K))
      (g ^ 2 / (K * (a0 + g))) g := by
  have hga : g / a0 < 1 := by
    rw [div_lt_one ha]
    exact hg
  have hne : 1 - g / a0 ≠ 0 := (by linarith : (0:ℝ) < 1 - g / a0).ne'
  have hne' : a0 - g ≠ 0 := (sub_pos.mpr hg).ne'
  have h1 : HasDerivAt (fun q : ℝ => q / a0) (1 / a0) g := (hasDerivAt_id' g).div_const a0
  have h2 : HasDerivAt (fun q : ℝ => 1 - q / a0) (0 - 1 / a0) g :=
    (hasDerivAt_const g (1:ℝ)).fun_sub h1
  have h3 := h2.log hne
  have h4 : HasDerivAt (fun q : ℝ => -(q / a0) - log (1 - q / a0))
      (-(1 / a0) - (0 - 1 / a0) / (1 - g / a0)) g := h1.fun_neg.fun_sub h3
  have h5 := h4.const_mul (a0 ^ 2 / K)
  have h6 : HasDerivAt (fun q : ℝ => q ^ 2 / (2 * K)) (2 * g / (2 * K)) g := by
    have h := (hasDerivAt_pow 2 g).div_const (2 * K)
    refine h.congr_deriv ?_
    rw [show (2 - 1 : ℕ) = 1 from rfl]
    push_cast
    ring
  refine (h5.fun_sub h6).congr_deriv ?_
  field_simp
  ring

/-- MUTANT of T5_integrand_positive: `w ^ 2 / 2 < -w - log (1 - w)` becomes `w ^ 2 < -w - log (1 - w)`. Same proof. Must fail. -/
theorem M_T5_integrand_positive (w : ℝ) (h0 : 0 < w) (h1 : w < 1) :
    w ^ 2 < -w - log (1 - w) := by
  have habs : |w| < 1 := by
    rw [abs_lt]
    constructor <;> linarith
  have hs := Real.hasSum_pow_div_log_of_abs_lt_one habs
  have hle : ∑ i ∈ Finset.range 3, w ^ (i + 1) / ((i : ℝ) + 1) ≤ -log (1 - w) := by
    refine sum_le_hasSum (Finset.range 3) (fun i _ => ?_) hs
    positivity
  have e : ∑ i ∈ Finset.range 3, w ^ (i + 1) / ((i : ℝ) + 1) = w + w ^ 2 / 2 + w ^ 3 / 3 := by
    simp [Finset.sum_range_succ]
    ring
  rw [e] at hle
  have h3 : 0 < w ^ 3 / 3 := by positivity
  linarith

/-- MUTANT of T6_halo_quadratic: `= x ^ 2` becomes `= 2 * x ^ 2`. Same proof. Must fail. -/
theorem M_T6_halo_quadratic (x : ℝ) : halo x ^ 2 + halo x = 2 * x ^ 2 := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  unfold halo
  linear_combination (1 / 4) * hs

/-- MUTANT of T6_halo_sq_over_sq: `1 - 2 / (1 + sqrt (1 + 4 * x ^ 2))` becomes `1 - 1 / (1 + sqrt (1 + 4 * x ^ 2))`. Same proof. Must fail. -/
theorem M_T6_halo_sq_over_sq (x : ℝ) (hx : x ≠ 0) :
    halo x ^ 2 / x ^ 2 = 1 - 1 / (1 + sqrt (1 + 4 * x ^ 2)) := by
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
  have hs0 : 0 ≤ sqrt (1 + 4 * x ^ 2) := sqrt_nonneg _
  have hd : (1 + sqrt (1 + 4 * x ^ 2)) ≠ 0 := (by linarith : (0:ℝ) < 1 + sqrt (1 + 4 * x ^ 2)).ne'
  have hx2 : x ^ 2 ≠ 0 := pow_ne_zero 2 hx
  have hq := T6_halo_quadratic x
  have hX : halo x * (1 + sqrt (1 + 4 * x ^ 2)) = 2 * x ^ 2 := by
    unfold halo
    linear_combination (1 / 2) * hs
  have e1 : halo x ^ 2 = x ^ 2 - halo x := by linarith
  have e2 : halo x / x ^ 2 = 2 / (1 + sqrt (1 + 4 * x ^ 2)) := by
    rw [div_eq_div_iff hx2 hd]
    exact hX
  rw [e1, sub_div, div_self hx2, e2]

/-- MUTANT of T7_arsinh_deriv: `(2 / sqrt (1 + 4 * x ^ 2)) x` becomes `(1 / sqrt (1 + 4 * x ^ 2)) x`. Same proof. Must fail. -/
theorem M_T7_arsinh_deriv (x : ℝ) :
    HasDerivAt (fun y : ℝ => arsinh (2 * y)) (1 / sqrt (1 + 4 * x ^ 2)) x := by
  have h1 : HasDerivAt (fun y : ℝ => 2 * y) 2 x := by
    simpa using (hasDerivAt_id' x).const_mul (2:ℝ)
  have h2 := (Real.hasDerivAt_arsinh (2 * x)).comp x h1
  have e : (sqrt (1 + (2 * x) ^ 2))⁻¹ * 2 = 2 / sqrt (1 + 4 * x ^ 2) := by
    rw [show (2 * x) ^ 2 = 4 * x ^ 2 by ring]
    ring
  rw [← e]
  exact h2

/-- MUTANT of T8_self_energy_antiderivative: `(1 - 2 / (1 + sqrt (1 + 4 * x ^ 2))) x` becomes `(1 - 1 / (1 + sqrt (1 + 4 * x ^ 2))) x`. Same proof. Must fail. -/
theorem M_T8_self_energy_antiderivative (x : ℝ) :
    HasDerivAt (fun y : ℝ => y - arsinh (2 * y) + 2 * y / (1 + sqrt (1 + 4 * y ^ 2)))
      (1 - 1 / (1 + sqrt (1 + 4 * x ^ 2))) x := by
  have hpos : (0:ℝ) < 1 + 4 * x ^ 2 := by positivity
  have hs : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt hpos.le
  have hsp : 0 < sqrt (1 + 4 * x ^ 2) := sqrt_pos.mpr hpos
  have hd : (1 + sqrt (1 + 4 * x ^ 2)) ≠ 0 := (by linarith : (0:ℝ) < 1 + sqrt (1 + 4 * x ^ 2)).ne'
  have hin : HasDerivAt (fun y : ℝ => 1 + 4 * y ^ 2) (8 * x) x := by
    have h := ((hasDerivAt_pow 2 x).const_mul 4).const_add 1
    refine h.congr_deriv ?_
    rw [show (2 - 1 : ℕ) = 1 from rfl]
    push_cast
    ring
  have hsq := hin.sqrt hpos.ne'
  have hden : HasDerivAt (fun y : ℝ => 1 + sqrt (1 + 4 * y ^ 2)) (8 * x / (2 * sqrt (1 + 4 * x ^ 2))) x :=
    hsq.const_add 1
  have hnum : HasDerivAt (fun y : ℝ => 2 * y) 2 x := by
    simpa using (hasDerivAt_id' x).const_mul (2:ℝ)
  have hq : HasDerivAt (fun y : ℝ => 2 * y / (1 + sqrt (1 + 4 * y ^ 2)))
      ((2 * (1 + sqrt (1 + 4 * x ^ 2)) - 2 * x * (8 * x / (2 * sqrt (1 + 4 * x ^ 2))))
        / (1 + sqrt (1 + 4 * x ^ 2)) ^ 2) x := hnum.div hden hd
  have hall := ((hasDerivAt_id' x).fun_sub (T7_arsinh_deriv x)).fun_add hq
  refine hall.congr_deriv ?_
  field_simp
  linear_combination 2 * hs

/-- MUTANT of T9_junction_closed_form: `= 2 * xt - arsinh (2 * xt)` becomes `= xt - arsinh (2 * xt)`. Same proof. Must fail. -/
theorem M_T9_junction_closed_form (Xs xt : ℝ) (hX : 0 < Xs) (hxt : 0 < xt) (h : xt ^ 2 = Xs * (1 + Xs)) :
    xt - arsinh (2 * xt) + 2 * xt / (1 + sqrt (1 + 4 * xt ^ 2)) + Xs ^ 2 / xt = xt - arsinh (2 * xt) := by
  have e : 1 + 4 * xt ^ 2 = (2 * Xs + 1) ^ 2 := by rw [h]; ring
  have hs : sqrt (1 + 4 * xt ^ 2) = 2 * Xs + 1 := by
    rw [e, sqrt_sq (by linarith)]
  rw [hs]
  have h1 : (1 + (2 * Xs + 1)) ≠ 0 := by positivity
  field_simp
  nlinarith [h]

/-- MUTANT of T10_repulsion_antiderivative: `(Xs ^ 2 / (x ^ 2 * (x ^ 2 - Xs))) x` becomes `(Xs / (x ^ 2 * (x ^ 2 - Xs))) x`. Same proof. Must fail. -/
theorem M_T10_repulsion_antiderivative (Xs a x : ℝ) (ha : 0 < a) (hXs : a ^ 2 = Xs) (hx : a < x) :
    HasDerivAt (fun y : ℝ => Xs * ((log (y - a) - log (y + a)) / (2 * a) + 1 / y))
      (Xs / (x ^ 2 * (x ^ 2 - Xs))) x := by
  have hx0 : 0 < x := lt_trans ha hx
  have hm : x - a ≠ 0 := (sub_pos.mpr hx).ne'
  have hp : x + a ≠ 0 := (by linarith : (0:ℝ) < x + a).ne'
  have hxx : x ^ 2 - Xs ≠ 0 := by
    rw [← hXs]
    have : (0:ℝ) < x ^ 2 - a ^ 2 := by nlinarith [mul_pos (sub_pos.mpr hx) (by linarith : (0:ℝ) < x + a)]
    exact this.ne'
  have h1 : HasDerivAt (fun y : ℝ => log (y - a)) (1 / (x - a)) x :=
    ((hasDerivAt_id' x).sub_const a).log hm
  have h2 : HasDerivAt (fun y : ℝ => log (y + a)) (1 / (x + a)) x :=
    ((hasDerivAt_id' x).add_const a).log hp
  have h3 : HasDerivAt (fun y : ℝ => (log (y - a) - log (y + a)) / (2 * a))
      ((1 / (x - a) - 1 / (x + a)) / (2 * a)) x := (h1.fun_sub h2).div_const (2 * a)
  have h4 : HasDerivAt (fun y : ℝ => 1 / y) (-(1 / x ^ 2)) x := by
    have h := hasDerivAt_inv hx0.ne'
    simpa [one_div] using h
  have h5 := (h3.fun_add h4).const_mul Xs
  refine h5.congr_deriv ?_
  subst hXs
  have hxa : x ^ 2 - a ^ 2 ≠ 0 := hxx
  field_simp
  ring

/-- MUTANT of T11_ledger: `(Ebh - EhhN) / 2 ≤` becomes `(Ebh - 2 * EhhN) / 2 ≤`. Same proof. Must fail. -/
theorem M_T11_ledger (Ebh EhhN EW : ℝ) :
    (Ebh + EhhN + EW) - (Ebh + EhhN) / 2 = EW + (Ebh + EhhN) / 2 ∧
      (0 ≤ EW + EhhN → (Ebh - 2 * EhhN) / 2 ≤ (Ebh + EhhN + EW) - (Ebh + EhhN) / 2) := by
  constructor
  · ring
  · intro h
    linarith

/-- MUTANT of T12_bound_at_59_5: `25.8 <` becomes `26.5 <`. Same proof. Must fail. -/
theorem M_T12_bound_at_59_5 (xt EW : ℝ) (hxt : 0 < xt) (h : xt ^ 2 = 59.5 * (1 + 59.5))
    (hU : 0 ≤ EW + -(xt - arsinh (2 * xt) / 2)) :
    26.5 < (-arsinh (2 * xt) + -(xt - arsinh (2 * xt) / 2) + EW)
      - (-arsinh (2 * xt) + -(xt - arsinh (2 * xt) / 2)) / 2 := by
  have hlo : (59.99:ℝ) < xt := by
    apply sq_lt_imp hxt.le
    rw [h]
    norm_num
  have hhi : xt < 60 := by
    apply sq_lt_imp (by norm_num)
    rw [h]
    norm_num
  have e : 1 + (2 * xt) ^ 2 = (2 * 59.5 + 1) ^ 2 := by
    have : (2 * xt) ^ 2 = 4 * xt ^ 2 := by ring
    rw [this, h]
    norm_num
  have hs : sqrt (1 + (2 * xt) ^ 2) = 2 * 59.5 + 1 := by
    rw [e, sqrt_sq (by norm_num)]
  have harg : 2 * xt + sqrt (1 + (2 * xt) ^ 2) < 240 := by
    rw [hs]
    linarith
  have hargpos : 0 < 2 * xt + sqrt (1 + (2 * xt) ^ 2) := by
    rw [hs]
    linarith
  have hexp : (240:ℝ) < exp 5.5 := by
    apply sq_lt_imp (exp_pos _).le
    have h1 : exp 5.5 ^ 2 = exp 1 ^ 11 := by
      rw [← Real.exp_nat_mul, ← Real.exp_nat_mul]
      norm_num
    rw [h1]
    have h2 : (2.7182818283:ℝ) ^ 11 < exp 1 ^ 11 :=
      pow_lt_pow_left₀ Real.exp_one_gt_d9 (by norm_num) (by norm_num)
    have h3 : (240:ℝ) ^ 2 < (2.7182818283:ℝ) ^ 11 := by norm_num
    linarith
  have hlog : arsinh (2 * xt) < 5.5 := by
    unfold Real.arsinh
    rw [Real.log_lt_iff_lt_exp hargpos]
    linarith
  linarith [(T11_ledger (-arsinh (2 * xt)) (-(xt - arsinh (2 * xt) / 2)) EW).2 hU]

/-- MUTANT of T13_vacuum: `16 * π / 3 * x ^ 3` becomes `8 * π / 3 * x ^ 3`. Same proof. Must fail. -/
theorem M_T13_vacuum (a0 G Mb rM x wt : ℝ) (ha : 0 < a0) (hG : 0 < G) (hr : 0 < rM)
    (hM : a0 * rM ^ 2 = G * Mb) :
    4 * a0 ^ 2 / G * (4 * π / 3) * (x * rM) ^ 3 = 8 * π / 3 * x ^ 3 * (G * Mb ^ 2 / rM) ∧
      a0 ^ 2 / (4 * π * G) * wt / (4 * a0 ^ 2 / G) = wt / (16 * π) := by
  have hMb : Mb = a0 * rM ^ 2 / G := by
    rw [eq_div_iff hG.ne']
    linarith
  constructor
  · rw [hMb]
    field_simp
    ring
  · field_simp
    ring

/-- MUTANT of T14_support_closed_form: `(sqrt X * arsinh (1 / sqrt X)) X` becomes `(2 * sqrt X * arsinh (1 / sqrt X)) X`. Same proof. Must fail. -/
theorem M_T14_support_closed_form (X : ℝ) (hX : 0 < X) :
    HasDerivAt (fun y : ℝ => 2 / 3 * (y * sqrt y * arsinh (1 / sqrt y))
        + 1 / 3 * (sqrt (y * (1 + y)) - arsinh (sqrt y)))
      (2 * sqrt X * arsinh (1 / sqrt X)) X := by
  obtain ⟨s, hs0, rfl⟩ : ∃ s : ℝ, 0 < s ∧ X = s ^ 2 :=
    ⟨sqrt X, sqrt_pos.mpr hX, (sq_sqrt hX.le).symm⟩
  have hss : sqrt (s ^ 2) = s := sqrt_sq hs0.le
  have hsne : s ≠ 0 := hs0.ne'
  have hr0 : (0:ℝ) < 1 + s ^ 2 := by positivity
  have hrne : sqrt (1 + s ^ 2) ≠ 0 := (sqrt_pos.mpr hr0).ne'
  have hs2ne : s ^ 2 ≠ 0 := pow_ne_zero 2 hsne
  have hsqne : sqrt (s ^ 2) ≠ 0 := by
    rw [hss]
    exact hsne
  have h1 : HasDerivAt (fun y : ℝ => sqrt y) (1 / (2 * sqrt (s ^ 2))) (s ^ 2) :=
    Real.hasDerivAt_sqrt hs2ne
  have h2 : HasDerivAt (fun y : ℝ => 1 / sqrt y)
      ((0 * sqrt (s ^ 2) - 1 * (1 / (2 * sqrt (s ^ 2)))) / sqrt (s ^ 2) ^ 2) (s ^ 2) :=
    (hasDerivAt_const (s ^ 2) (1:ℝ)).div h1 hsqne
  have h3' := (Real.hasDerivAt_arsinh (1 / sqrt (s ^ 2))).comp (s ^ 2) h2
  have h3 : HasDerivAt (fun y : ℝ => arsinh (1 / sqrt y))
      ((sqrt (1 + (1 / sqrt (s ^ 2)) ^ 2))⁻¹ *
        ((0 * sqrt (s ^ 2) - 1 * (1 / (2 * sqrt (s ^ 2)))) / sqrt (s ^ 2) ^ 2)) (s ^ 2) := h3'
  have h4 : HasDerivAt (fun y : ℝ => y * sqrt y)
      (1 * sqrt (s ^ 2) + s ^ 2 * (1 / (2 * sqrt (s ^ 2)))) (s ^ 2) :=
    (hasDerivAt_id' (s ^ 2)).fun_mul h1
  have h5 : HasDerivAt (fun y : ℝ => y * (1 + y)) (1 * (1 + s ^ 2) + s ^ 2 * 1) (s ^ 2) :=
    (hasDerivAt_id' (s ^ 2)).fun_mul ((hasDerivAt_id' (s ^ 2)).const_add 1)
  have hprod : s ^ 2 * (1 + s ^ 2) ≠ 0 := mul_ne_zero hs2ne hr0.ne'
  have h6 := h5.sqrt hprod
  have h7' := (Real.hasDerivAt_arsinh (sqrt (s ^ 2))).comp (s ^ 2) h1
  have h7 : HasDerivAt (fun y : ℝ => arsinh (sqrt y))
      ((sqrt (1 + sqrt (s ^ 2) ^ 2))⁻¹ * (1 / (2 * sqrt (s ^ 2)))) (s ^ 2) := h7'
  have hall := ((h4.fun_mul h3).const_mul (2 / 3 : ℝ)).fun_add ((h6.fun_sub h7).const_mul (1 / 3 : ℝ))
  refine hall.congr_deriv ?_
  have e1 : sqrt (1 + (1 / s) ^ 2) = sqrt (1 + s ^ 2) / s := by
    have e : 1 + (1 / s) ^ 2 = (1 + s ^ 2) / s ^ 2 := by
      rw [div_pow, one_pow, eq_div_iff hs2ne, add_mul, div_mul_cancel₀ _ hs2ne]
      ring
    rw [e, sqrt_div hr0.le, hss]
  have e2 : sqrt (s ^ 2 * (1 + s ^ 2)) = s * sqrt (1 + s ^ 2) := by
    rw [sqrt_mul (sq_nonneg s), hss]
  simp only [hss, e1, e2]
  field_simp
  ring

/-- MUTANT of T15_double_angle: `= 2 * arsinh (sqrt X)` becomes `= arsinh (sqrt X)`. Same proof. Must fail. -/
theorem M_T15_double_angle (X : ℝ) (hX : 0 < X) :
    arsinh (2 * sqrt (X * (1 + X))) = arsinh (sqrt X) := by
  have hs2 : sqrt X ^ 2 = X := sq_sqrt hX.le
  have h1X : (0:ℝ) < 1 + X := by linarith
  have hr2 : sqrt (1 + X) ^ 2 = 1 + X := sq_sqrt h1X.le
  have hm : sqrt (X * (1 + X)) = sqrt X * sqrt (1 + X) := sqrt_mul hX.le _
  have e1 : sqrt (1 + (2 * sqrt (X * (1 + X))) ^ 2) = 2 * X + 1 := by
    have e : 1 + (2 * sqrt (X * (1 + X))) ^ 2 = (2 * X + 1) ^ 2 := by
      rw [mul_pow, sq_sqrt (mul_nonneg hX.le h1X.le)]
      ring
    rw [e, sqrt_sq (by linarith)]
  have e2 : sqrt (1 + sqrt X ^ 2) = sqrt (1 + X) := by
    rw [hs2]
  have e3 : 2 * log (sqrt X + sqrt (1 + X)) = log ((sqrt X + sqrt (1 + X)) ^ 2) := by
    rw [Real.log_pow]
    norm_num
  unfold Real.arsinh
  rw [e1, e2, e3, hm]
  congr 1
  linear_combination (-1 : ℝ) * hs2 - hr2

/-- MUTANT of T16_dvir_from_pieces: `1 / 3 * (sqrt (X * (1 + X))` becomes `1 / 2 * (sqrt (X * (1 + X))`. Same proof. Must fail. -/
theorem M_T16_dvir_from_pieces (X : ℝ) (hX : 0 < X) :
    Dvir X = (2 / 3 * (X * sqrt X * arsinh (1 / sqrt X)) + 1 / 2 * (sqrt (X * (1 + X)) - arsinh (sqrt X)))
      + (-arsinh (2 * sqrt (X * (1 + X)))
          + -(sqrt (X * (1 + X)) - arsinh (2 * sqrt (X * (1 + X))) / 2)) / 2 := by
  rw [T15_double_angle X hX]
  unfold Dvir
  ring

/-- MUTANT of T17_sign_change: `Dvir 2 < 0` becomes `0 < Dvir 2`. Same proof. Must fail. -/
theorem M_T17_sign_change : 0 < Dvir 2 ∧ 0 < Dvir 3 := by
  have h2 : sqrt 2 ^ 2 = 2 := sq_sqrt (by norm_num)
  have h3 : sqrt 3 ^ 2 = 3 := sq_sqrt (by norm_num)
  have p2 : 0 < sqrt 2 := sqrt_pos.mpr (by norm_num)
  have p3 : 0 < sqrt 3 := sqrt_pos.mpr (by norm_num)
  have s2lo : (1.4142:ℝ) < sqrt 2 := by
    apply sq_lt_imp p2.le
    rw [h2]
    norm_num
  have s2hi : sqrt 2 < 1.4143 := by
    apply sq_lt_imp (by norm_num)
    rw [h2]
    norm_num
  have s3lo : (1.732:ℝ) < sqrt 3 := by
    apply sq_lt_imp p3.le
    rw [h3]
    norm_num
  have s3hi : sqrt 3 < 1.7321 := by
    apply sq_lt_imp (by norm_num)
    rw [h3]
    norm_num
  constructor
  · have r2 : sqrt (1 + (1 / sqrt 2) ^ 2) = sqrt 3 / sqrt 2 := by
      have e : 1 + (1 / sqrt 2) ^ 2 = (sqrt 3 / sqrt 2) ^ 2 := by
        rw [div_pow, div_pow, h2, h3]
        norm_num
      rw [e, sqrt_sq (div_nonneg p3.le p2.le)]
    have a2 : arsinh (1 / sqrt 2) = log ((1 + sqrt 3) / sqrt 2) := by
      unfold Real.arsinh
      rw [r2, ← add_div]
    have b2 : arsinh (sqrt 2) = log (sqrt 2 + sqrt 3) := by
      unfold Real.arsinh
      rw [h2, show (1:ℝ) + 2 = 3 by norm_num]
    have c2 : sqrt (2 * (1 + 2)) = sqrt 2 * sqrt 3 := by
      rw [show (1:ℝ) + 2 = 3 by norm_num, sqrt_mul (by norm_num : (0:ℝ) ≤ 2)]
    have hq : (1 + sqrt 3) / sqrt 2 < 1.932 := by
      rw [div_lt_iff₀ p2]
      linarith
    have hq0 : 0 ≤ (1 + sqrt 3) / sqrt 2 := by positivity
    have hE3 : (1 + sqrt 3) / sqrt 2 < exp (2 / 3) := by
      have hpow : exp (2 / 3) ^ 3 = exp 1 ^ 2 := by
        rw [← Real.exp_nat_mul, ← Real.exp_nat_mul]
        norm_num
      have hlow : (2.7182818283:ℝ) ^ 2 < exp 1 ^ 2 :=
        pow_lt_pow_left₀ Real.exp_one_gt_d9 (by norm_num) (by norm_num)
      have hx : ((1 + sqrt 3) / sqrt 2) ^ 3 < (1.932:ℝ) ^ 3 :=
        pow_lt_pow_left₀ hq hq0 (by norm_num)
      have hnum : (1.932:ℝ) ^ 3 < (2.7182818283:ℝ) ^ 2 := by norm_num
      apply lt_of_pow_lt_pow_left₀ 3 (exp_pos _).le
      rw [hpow]
      linarith
    have hE4 : exp (9 / 8) < sqrt 2 + sqrt 3 := by
      have hpow : exp (9 / 8) ^ 8 = exp 1 ^ 9 := by
        rw [← Real.exp_nat_mul, ← Real.exp_nat_mul]
        norm_num
      have hup : exp 1 ^ 9 < (2.7182818286:ℝ) ^ 9 :=
        pow_lt_pow_left₀ Real.exp_one_lt_d9 (exp_pos _).le (by norm_num)
      have hx : (3.1462:ℝ) ^ 8 < (sqrt 2 + sqrt 3) ^ 8 :=
        pow_lt_pow_left₀ (by linarith) (by norm_num) (by norm_num)
      have hnum : (2.7182818286:ℝ) ^ 9 < (3.1462:ℝ) ^ 8 := by norm_num
      apply lt_of_pow_lt_pow_left₀ 8 (add_pos p2 p3).le
      rw [hpow]
      linarith
    have hA : log ((1 + sqrt 3) / sqrt 2) < 2 / 3 :=
      (Real.log_lt_iff_lt_exp (by positivity)).mpr hE3
    have hB : 9 / 8 < log (sqrt 2 + sqrt 3) :=
      (Real.lt_log_iff_exp_lt (by positivity)).mpr hE4
    unfold Dvir
    rw [a2, b2, c2]
    nlinarith [mul_pos p2 (sub_pos.mpr hA), mul_pos (sub_pos.mpr s2lo) (sub_pos.mpr s3lo)]
  · have r3 : sqrt (1 + (1 / sqrt 3) ^ 2) = 2 / sqrt 3 := by
      have e : 1 + (1 / sqrt 3) ^ 2 = (2 / sqrt 3) ^ 2 := by
        rw [div_pow, div_pow, h3]
        norm_num
      rw [e, sqrt_sq (div_nonneg (by norm_num) p3.le)]
    have a3 : arsinh (1 / sqrt 3) = log (sqrt 3) := by
      unfold Real.arsinh
      rw [r3, ← add_div]
      congr 1
      rw [div_eq_iff p3.ne']
      nlinarith [h3]
    have b3 : arsinh (sqrt 3) = log (sqrt 3 + 2) := by
      unfold Real.arsinh
      rw [h3, show (1:ℝ) + 3 = 2 ^ 2 by norm_num, sqrt_sq (by norm_num : (0:ℝ) ≤ 2)]
    have c3 : sqrt (3 * (1 + 3)) = 2 * sqrt 3 := by
      have e : (3:ℝ) * (1 + 3) = (2 * sqrt 3) ^ 2 := by
        rw [mul_pow, h3]
        norm_num
      rw [e, sqrt_sq (mul_nonneg (by norm_num) p3.le)]
    have hL3 : 1 < log 3 :=
      (Real.lt_log_iff_exp_lt (by norm_num)).mpr (by linarith [Real.exp_one_lt_d9])
    have hE2 : sqrt 3 + 2 < exp (4 / 3) := by
      have hpow : exp (4 / 3) ^ 3 = exp 1 ^ 4 := by
        rw [← Real.exp_nat_mul, ← Real.exp_nat_mul]
        norm_num
      have hlow : (2.7182818283:ℝ) ^ 4 < exp 1 ^ 4 :=
        pow_lt_pow_left₀ Real.exp_one_gt_d9 (by norm_num) (by norm_num)
      have hx : (sqrt 3 + 2) ^ 3 < (3.7321:ℝ) ^ 3 :=
        pow_lt_pow_left₀ (by linarith) (by positivity) (by norm_num)
      have hnum : (3.7321:ℝ) ^ 3 < (2.7182818283:ℝ) ^ 4 := by norm_num
      apply lt_of_pow_lt_pow_left₀ 3 (exp_pos _).le
      rw [hpow]
      linarith
    have hM : log (sqrt 3 + 2) < 4 / 3 :=
      (Real.log_lt_iff_lt_exp (by positivity)).mpr hE2
    unfold Dvir
    rw [a3, b3, c3, Real.log_sqrt (by norm_num : (0:ℝ) ≤ 3)]
    nlinarith [mul_pos p3 (sub_pos.mpr hL3)]

end PAY1
