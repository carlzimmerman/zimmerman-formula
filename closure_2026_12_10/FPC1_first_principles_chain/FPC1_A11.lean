import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.LinearCombination

/-!
# FPC1 addendum A11 (LOCK) — the held clock's cold term for any f(Q), and the composite as a bound

Lane FPC1 (closure_2026_12_10/FPC1_first_principles_chain/FROZEN_CRITERIA_A11.md). Carl's decision (2026-12-10).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. No footing is used.
The cold component is cold dark energy.

Standalone file (targeted Mathlib imports; no lane import). It restates what it needs: the 1+1 clock scalar squared
`Q2` of `fpc1_a6_expand.py` Part A (metric ds^2 = -(1 + 2 Phi) dt^2 + (1 - 2 Psi) dx^2 taken at Psi = Phi, tau = t + xi,
so d_t tau = 1 + xi_t, d_x tau = xi_x), and A5's linear cold term mu_K^2 (Phi + C) (`FPC1_A5.lean`, `ColdTermAbsent`),
restated as `coldLinear`. c = 1.

Held clock: tau = C t, C > 0. In the exponential weak-field form its rate seen by static observers is
Q(r) = C exp(-Phi(r)) (`Qh`). Cold term f(Q); its charge density is n = f'(Q), written `dens f C Phi r := deriv f (Qh ..)`
so that n is tied to f itself, never defined as a target.

* L1 `L1_Q2_pos`, `L1_composite`: on |a|, |b| <= 1/8, c^2 <= 1/8: Q2 > 0 and
  |-(1/2) log Q2 - (a - b + c^2/2)| <= 13 (a^2 + b^2 + c^4).
* L2 `L2_lock`, `L2_lock_cs2`.
* L3 `L3_image_mono`, `L3_image_anti`, `L3_absent_iff_flat_mono`, `L3_absent_iff_flat_anti`, `L3_ratio`.
* L4 `L4_dense_side`, `L4_dense_side_of_f2`, `L4_edge_positive`, `L4_one_sided`.
* L5 `fq`, `fq_deriv`, `fq'_deriv`, `L5_lock_quadratic`, `L5_absent_iff_mu_zero`, `L5_linear_A5`.
* L6 `tau_dt`, `tau_dx`, `Q2join`, `L6_Q2join_eq`, `L6_strictAnti`, `L6_zero`, `L6_pos_before`, `L6_neg_after`,
  `L6_layer`, `L6_layer_instance`, `L6_age_instance`.
-/

open Real Set

namespace FPC1A11

/-! ## L1: the composite as a bound -/

/-- the clock scalar squared, -g^{mn} d_m tau d_n tau, with a = Phi, b = xi_t, c = xi_x (Part A, Psi = Phi) -/
noncomputable def Q2 (a b c : ℝ) : ℝ := (1 + b) ^ 2 / (1 + 2 * a) - c ^ 2 / (1 - 2 * a)

/-- Q2 over its common denominator -/
theorem Q2_eq {a b c : ℝ} (h1 : 0 < 1 + 2 * a) (h2 : 0 < 1 - 2 * a) :
    Q2 a b c = ((1 + b) ^ 2 * (1 - 2 * a) - c ^ 2 * (1 + 2 * a)) / (1 - 4 * a ^ 2) := by
  have h3 : (1 - 4 * a ^ 2) = (1 + 2 * a) * (1 - 2 * a) := by ring
  unfold Q2; rw [h3]; field_simp

/-- L1 (positivity): on the box, Q2 > 0, so the clock gradient is timelike and -ln Q is defined -/
theorem L1_Q2_pos {a b c : ℝ} (ha : |a| ≤ 1 / 8) (hb : |b| ≤ 1 / 8) (hc : c ^ 2 ≤ 1 / 8) : 0 < Q2 a b c := by
  rw [abs_le] at ha hb
  have h1 : 0 < 1 + 2 * a := by linarith
  have h2 : 0 < 1 - 2 * a := by linarith
  rw [Q2_eq h1 h2]
  have hD : 0 < 1 - 4 * a ^ 2 := by nlinarith
  have hb2 : (7 / 8) ^ 2 ≤ (1 + b) ^ 2 := by nlinarith
  have hN : 2 / 5 ≤ (1 + b) ^ 2 * (1 - 2 * a) - c ^ 2 * (1 + 2 * a) := by
    nlinarith [mul_le_mul hb2 (by linarith : (3 / 4 : ℝ) ≤ 1 - 2 * a) (by norm_num) (sq_nonneg (1 + b)),
      mul_le_mul hc (by linarith : 1 + 2 * a ≤ 5 / 4) h1.le (by norm_num), sq_nonneg c]
  exact div_pos (by linarith) hD

/-- L1 core, in a, b, s = c^2 with the common denominator: the two polynomial remainders of the log bounds -/
theorem L1_P1 {a b s : ℝ} (ha1 : -(1 / 8) ≤ a) (ha2 : a ≤ 1 / 8) (hb1 : -(1 / 8) ≤ b) (hb2 : b ≤ 1 / 8)
    (hs0 : 0 ≤ s) (hs1 : s ≤ 1 / 8) :
    ((1 - 4 * a ^ 2) - ((1 + b) ^ 2 * (1 - 2 * a) - s * (1 + 2 * a)))
      - 2 * (a - b + s / 2) * ((1 + b) ^ 2 * (1 - 2 * a) - s * (1 + 2 * a)) ≤ 10 * (a ^ 2 + b ^ 2 + s ^ 2) := by
  have c1 : 4 * b ^ 2 + 8 * b + 4 * s ≤ 2 := by nlinarith
  have c2 : -4 * a * b + 2 * a * s - 8 * a + 2 * b - s ≤ 2 := by nlinarith
  have c3 : 2 * a ≤ 1 := by linarith
  have e : ((1 - 4 * a ^ 2) - ((1 + b) ^ 2 * (1 - 2 * a) - s * (1 + 2 * a)))
      - 2 * (a - b + s / 2) * ((1 + b) ^ 2 * (1 - 2 * a) - s * (1 + 2 * a))
      = (3 * b ^ 2 - 4 * a * b + 6 * a * s - 4 * b * s + s ^ 2) + a ^ 2 * (4 * b ^ 2 + 8 * b + 4 * s)
        + b ^ 2 * (-4 * a * b + 2 * a * s - 8 * a + 2 * b - s) + s ^ 2 * (2 * a) := by ring
  have q : 3 * b ^ 2 - 4 * a * b + 6 * a * s - 4 * b * s + s ^ 2 ≤ 5 * a ^ 2 + 7 * b ^ 2 + 6 * s ^ 2 := by
    nlinarith [sq_nonneg (a + b), sq_nonneg (a - s), sq_nonneg (b + s)]
  rw [e]
  nlinarith [mul_le_mul_of_nonneg_left c1 (sq_nonneg a), mul_le_mul_of_nonneg_left c2 (sq_nonneg b),
    mul_le_mul_of_nonneg_left c3 (sq_nonneg s)]

theorem L1_P2 {a b s : ℝ} (ha1 : -(1 / 8) ≤ a) (hb2 : b ≤ 1 / 8) (hs0 : 0 ≤ s) :
    -(10 * (a ^ 2 + b ^ 2 + s ^ 2)) ≤ ((1 - 4 * a ^ 2) - ((1 + b) ^ 2 * (1 - 2 * a) - s * (1 + 2 * a)))
      - 2 * (a - b + s / 2) * (1 - 4 * a ^ 2) := by
  have c1 : -2 ≤ 8 * a - 8 * b + 4 * s := by linarith
  have c2 : -1 ≤ 2 * a := by linarith
  have e : ((1 - 4 * a ^ 2) - ((1 + b) ^ 2 * (1 - 2 * a) - s * (1 + 2 * a)))
      - 2 * (a - b + s / 2) * (1 - 4 * a ^ 2)
      = (-4 * a ^ 2 + 4 * a * b + 2 * a * s - b ^ 2) + a ^ 2 * (8 * a - 8 * b + 4 * s) + b ^ 2 * (2 * a) := by ring
  have q : -(7 * a ^ 2 + 3 * b ^ 2 + s ^ 2) ≤ -4 * a ^ 2 + 4 * a * b + 2 * a * s - b ^ 2 := by
    nlinarith [sq_nonneg (a + b), sq_nonneg (a + s)]
  rw [e]
  nlinarith [mul_le_mul_of_nonneg_left c1 (sq_nonneg a), mul_le_mul_of_nonneg_left c2 (sq_nonneg b),
    sq_nonneg s]

/-- L1 (the composite as a bound): on |a| <= 1/8, |b| <= 1/8, c^2 <= 1/8,
    |-(1/2) log Q2(a, b, c) - (a - b + c^2/2)| <= 13 (a^2 + b^2 + c^4). With a = Phi, b = xi_t, c = xi_x this is
    -ln Q = Phi - xi_t + xi_x^2/2 + O(Phi^2 + xi_t^2 + xi_x^4), explicit constant 13 (Psi = Phi). -/
theorem L1_composite {a b c : ℝ} (ha : |a| ≤ 1 / 8) (hb : |b| ≤ 1 / 8) (hc : c ^ 2 ≤ 1 / 8) :
    |-(1 / 2) * Real.log (Q2 a b c) - (a - b + c ^ 2 / 2)| ≤ 13 * (a ^ 2 + b ^ 2 + c ^ 4) := by
  have hQ := L1_Q2_pos ha hb hc
  rw [abs_le] at ha hb
  obtain ⟨ha1, ha2⟩ := ha
  obtain ⟨hb1, hb2⟩ := hb
  have h1 : 0 < 1 + 2 * a := by linarith
  have h2 : 0 < 1 - 2 * a := by linarith
  obtain ⟨s, hs⟩ : ∃ s, s = c ^ 2 := ⟨_, rfl⟩
  have hs0 : 0 ≤ s := hs ▸ sq_nonneg c
  have hs1 : s ≤ 1 / 8 := hs ▸ hc
  have hc4 : c ^ 4 = s ^ 2 := by rw [hs]; ring
  have hQe : Q2 a b c = ((1 + b) ^ 2 * (1 - 2 * a) - s * (1 + 2 * a)) / (1 - 4 * a ^ 2) := by
    rw [Q2_eq h1 h2, hs]
  rw [hc4, ← hs]
  rw [hQe] at hQ ⊢
  have P1 := L1_P1 ha1 ha2 hb1 hb2 hs0 hs1
  have P2 := L1_P2 ha1 hb2 hs0
  generalize hN : (1 + b) ^ 2 * (1 - 2 * a) - s * (1 + 2 * a) = N at P1 P2 hQ ⊢
  generalize hD : 1 - 4 * a ^ 2 = D at P1 P2 hQ ⊢
  generalize hE : a ^ 2 + b ^ 2 + s ^ 2 = E at P1 P2 ⊢
  generalize hy : a - b + s / 2 = y at P1 P2 ⊢
  have hDp : 15 / 16 ≤ D := by
    rw [← hD]; nlinarith [mul_nonneg (by linarith : (0 : ℝ) ≤ 1 / 8 - a) (by linarith : (0 : ℝ) ≤ a + 1 / 8)]
  have hb7 : (7 / 8) ^ 2 ≤ (1 + b) ^ 2 := by nlinarith
  have hNp : 2 / 5 ≤ N := by
    rw [← hN]
    nlinarith [mul_le_mul hb7 (by linarith : (3 / 4 : ℝ) ≤ 1 - 2 * a) (by norm_num) (sq_nonneg (1 + b)),
      mul_le_mul hs1 (by linarith : 1 + 2 * a ≤ 5 / 4) h1.le (by norm_num)]
  have hE0 : 0 ≤ E := by rw [← hE]; positivity
  have hNpos : 0 < N := by linarith
  have hDpos : 0 < D := by linarith
  have hlogU := Real.log_le_sub_one_of_pos hQ
  have hlogL := Real.one_sub_inv_le_log_of_pos hQ
  rw [abs_le]
  constructor
  · -- lower side: log Q2 <= Q2 - 1
    have e1 : N / D - 1 = (N - D) / D := by field_simp
    rw [e1] at hlogU
    have k : -(1 / 2) * ((N - D) / D) - y = ((D - N) - 2 * y * D) / (2 * D) := by field_simp; ring
    have k2 : -(13 * E) ≤ -(10 * E) / (2 * D) := by
      rw [le_div_iff₀ (by linarith)]; nlinarith
    have k3 : -(10 * E) / (2 * D) ≤ ((D - N) - 2 * y * D) / (2 * D) :=
      div_le_div_of_nonneg_right P2 (by linarith)
    linarith
  · -- upper side: log Q2 >= 1 - 1/Q2
    have e1 : 1 - (N / D)⁻¹ = (N - D) / N := by field_simp
    rw [e1] at hlogL
    have k : -(1 / 2) * ((N - D) / N) - y = ((D - N) - 2 * y * N) / (2 * N) := by field_simp; ring
    have k2 : 10 * E / (2 * N) ≤ 13 * E := by
      rw [div_le_iff₀ (by linarith)]; nlinarith
    have k3 : ((D - N) - 2 * y * N) / (2 * N) ≤ 10 * E / (2 * N) :=
      div_le_div_of_nonneg_right P1 (by linarith)
    linarith

/-! ## The held clock and its cold term -/

/-- the held clock's rate seen by static observers, tau = C t in the exponential weak-field form: Q = C exp(-Phi) -/
noncomputable def Qh (C : ℝ) (Φ : ℝ → ℝ) (r : ℝ) : ℝ := C * Real.exp (-Φ r)

/-- the cold term's charge density n = f'(Q) on the held clock -/
noncomputable def dens (f : ℝ → ℝ) (C : ℝ) (Φ : ℝ → ℝ) (r : ℝ) : ℝ := deriv f (Qh C Φ r)

/-- the sound speed squared c_s^2 := f'/(Q f'') -/
noncomputable def cs2 (f1 f2 : ℝ → ℝ) (q : ℝ) : ℝ := f1 q / (q * f2 q)

theorem Qh_pos {C : ℝ} (hC : 0 < C) (Φ : ℝ → ℝ) (r : ℝ) : 0 < Qh C Φ r := mul_pos hC (Real.exp_pos _)

/-- Q(r) = Q(r_e) exp(Phi(r_e) - Phi(r)) -/
theorem Qh_shift (C : ℝ) (Φ : ℝ → ℝ) (r re : ℝ) : Qh C Φ r = Qh C Φ re * Real.exp (Φ re - Φ r) := by
  unfold Qh; rw [mul_assoc, ← Real.exp_add]; ring_nf

/-- Phi(r) <= Phi(r_e) (r deeper) => Q(r_e) <= Q(r) -/
theorem Qh_le {C : ℝ} (hC : 0 < C) {Φ : ℝ → ℝ} {r re : ℝ} (h : Φ r ≤ Φ re) : Qh C Φ re ≤ Qh C Φ r := by
  unfold Qh
  exact mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by linarith)) hC.le

/-- with f' = f1 on Q > 0, n is f1 composed with Q -/
theorem dens_eq {f f1 : ℝ → ℝ} {C : ℝ} (hC : 0 < C) (hf1 : ∀ q, 0 < q → HasDerivAt f (f1 q) q) (Φ : ℝ → ℝ) :
    dens f C Φ = fun r => f1 (Qh C Φ r) := by
  funext r; exact (hf1 _ (Qh_pos hC Φ r)).deriv

/-! ## L2: the lock identity -/

/-- L2: for f with f' = f1 and f1' = f2 on Q > 0, Phi differentiable at r with Phi'(r) = dPhi:
    n = f'(Q) has derivative -(Q f''(Q)) Phi'. The cold density's gradient is minus (Q f'') times the field the law
    reads. -/
theorem L2_lock {f f1 f2 Φ : ℝ → ℝ} {C r dΦ : ℝ} (hC : 0 < C) (hf1 : ∀ q, 0 < q → HasDerivAt f (f1 q) q)
    (hf2 : ∀ q, 0 < q → HasDerivAt f1 (f2 q) q) (hΦ : HasDerivAt Φ dΦ r) :
    HasDerivAt (dens f C Φ) (-(Qh C Φ r * f2 (Qh C Φ r)) * dΦ) r := by
  rw [dens_eq hC hf1]
  have hQ : HasDerivAt (Qh C Φ) (C * (Real.exp (-Φ r) * -dΦ)) r := (hΦ.neg.exp).const_mul C
  have h := (hf2 _ (Qh_pos hC Φ r)).comp r hQ
  refine h.congr_deriv ?_
  simp only [Qh]; ring

/-- L2 with the sound speed: where f'(Q) != 0 and f''(Q) != 0, n' = -(n/c_s^2) Phi', c_s^2 = f'/(Q f'') -/
theorem L2_lock_cs2 {f f1 f2 Φ : ℝ → ℝ} {C r dΦ : ℝ} (hC : 0 < C) (hf1 : ∀ q, 0 < q → HasDerivAt f (f1 q) q)
    (hf2 : ∀ q, 0 < q → HasDerivAt f1 (f2 q) q) (hΦ : HasDerivAt Φ dΦ r)
    (hn : f1 (Qh C Φ r) ≠ 0) (hn2 : f2 (Qh C Φ r) ≠ 0) :
    HasDerivAt (dens f C Φ) (-(dens f C Φ r / cs2 f1 f2 (Qh C Φ r)) * dΦ) r := by
  have h := L2_lock hC hf1 hf2 hΦ
  have hd : dens f C Φ r = f1 (Qh C Φ r) := by rw [dens_eq hC hf1]
  have hq := (Qh_pos hC Φ r).ne'
  convert h using 2
  rw [hd]; unfold cs2; field_simp

/-! ## L3: absent iff flat -/

theorem Qh_continuousOn {C : ℝ} {Φ : ℝ → ℝ} {I : Set ℝ} (hc : ContinuousOn Φ I) : ContinuousOn (Qh C Φ) I :=
  continuousOn_const.mul (Real.continuous_exp.comp_continuousOn hc.neg)

/-- L3: Phi continuous and non-decreasing on [r1, r2]: Q([r1, r2]) = [Q(r2), Q(r1)] -/
theorem L3_image_mono {C : ℝ} (hC : 0 < C) {Φ : ℝ → ℝ} {r1 r2 : ℝ} (hr : r1 ≤ r2) (hc : ContinuousOn Φ (Icc r1 r2))
    (hm : MonotoneOn Φ (Icc r1 r2)) : Qh C Φ '' Icc r1 r2 = Icc (Qh C Φ r2) (Qh C Φ r1) := by
  apply Subset.antisymm
  · rintro _ ⟨x, hx, rfl⟩
    exact ⟨Qh_le hC (hm hx (right_mem_Icc.2 hr) hx.2), Qh_le hC (hm (left_mem_Icc.2 hr) hx hx.1)⟩
  · exact intermediate_value_Icc' hr (Qh_continuousOn hc)

/-- L3: Phi continuous and non-increasing on [r1, r2]: Q([r1, r2]) = [Q(r1), Q(r2)] -/
theorem L3_image_anti {C : ℝ} (hC : 0 < C) {Φ : ℝ → ℝ} {r1 r2 : ℝ} (hr : r1 ≤ r2) (hc : ContinuousOn Φ (Icc r1 r2))
    (hm : AntitoneOn Φ (Icc r1 r2)) : Qh C Φ '' Icc r1 r2 = Icc (Qh C Φ r1) (Qh C Φ r2) := by
  apply Subset.antisymm
  · rintro _ ⟨x, hx, rfl⟩
    exact ⟨Qh_le hC (hm (left_mem_Icc.2 hr) hx hx.1), Qh_le hC (hm hx (right_mem_Icc.2 hr) hx.2)⟩
  · exact intermediate_value_Icc hr (Qh_continuousOn hc)

/-- the endpoint ratio: Q(r1)/Q(r2) = exp(Phi(r2) - Phi(r1)) -/
theorem L3_ratio {C : ℝ} (hC : 0 < C) (Φ : ℝ → ℝ) (r1 r2 : ℝ) :
    Qh C Φ r1 / Qh C Φ r2 = Real.exp (Φ r2 - Φ r1) := by
  rw [Qh_shift C Φ r1 r2]; field_simp [(Qh_pos hC Φ r2).ne']

/-- L3 (Phi strictly increasing on [r1, r2], r1 < r2): the cold term is absent on [r1, r2] iff f' = 0 on the whole
    interval of clock rates [Q(r2), Q(r1)] the region spans; that interval's endpoint ratio is exp(|Delta Phi|) > 1 -/
theorem L3_absent_iff_flat_mono {f : ℝ → ℝ} {C : ℝ} (hC : 0 < C) {Φ : ℝ → ℝ} {r1 r2 : ℝ} (hr : r1 < r2)
    (hc : ContinuousOn Φ (Icc r1 r2)) (hm : StrictMonoOn Φ (Icc r1 r2)) :
    ((∀ r ∈ Icc r1 r2, dens f C Φ r = 0) ↔ ∀ q ∈ Icc (Qh C Φ r2) (Qh C Φ r1), deriv f q = 0) ∧
      Qh C Φ r1 / Qh C Φ r2 = Real.exp |Φ r2 - Φ r1| ∧ 1 < Real.exp |Φ r2 - Φ r1| := by
  have hlt : Φ r1 < Φ r2 := hm (left_mem_Icc.2 hr.le) (right_mem_Icc.2 hr.le) hr
  refine ⟨?_, ?_, ?_⟩
  · rw [← L3_image_mono hC hr.le hc hm.monotoneOn, forall_mem_image]; rfl
  · rw [L3_ratio hC, abs_of_pos (by linarith)]
  · exact Real.one_lt_exp_iff.2 (abs_pos.2 (by linarith))

/-- L3 (Phi strictly decreasing on [r1, r2], r1 < r2): the mirror statement, rates [Q(r1), Q(r2)] -/
theorem L3_absent_iff_flat_anti {f : ℝ → ℝ} {C : ℝ} (hC : 0 < C) {Φ : ℝ → ℝ} {r1 r2 : ℝ} (hr : r1 < r2)
    (hc : ContinuousOn Φ (Icc r1 r2)) (hm : StrictAntiOn Φ (Icc r1 r2)) :
    ((∀ r ∈ Icc r1 r2, dens f C Φ r = 0) ↔ ∀ q ∈ Icc (Qh C Φ r1) (Qh C Φ r2), deriv f q = 0) ∧
      Qh C Φ r2 / Qh C Φ r1 = Real.exp |Φ r2 - Φ r1| ∧ 1 < Real.exp |Φ r2 - Φ r1| := by
  have hlt : Φ r2 < Φ r1 := hm (left_mem_Icc.2 hr.le) (right_mem_Icc.2 hr.le) hr
  refine ⟨?_, ?_, ?_⟩
  · rw [← L3_image_anti hC hr.le hc hm.antitoneOn, forall_mem_image]; rfl
  · rw [L3_ratio hC, abs_of_neg (by linarith)]; ring_nf
  · exact Real.one_lt_exp_iff.2 (abs_pos.2 (by linarith))

/-! ## L4: a well is on the dense side -/

/-- L4: f' non-decreasing on Q > 0 and Phi(r) <= Phi(r_e) (r deeper than the edge) => n(r) >= n(r_e) -/
theorem L4_dense_side {f : ℝ → ℝ} {C : ℝ} (hC : 0 < C) (hmono : MonotoneOn (deriv f) (Ioi 0)) {Φ : ℝ → ℝ}
    {r re : ℝ} (h : Φ r ≤ Φ re) : dens f C Φ re ≤ dens f C Φ r :=
  hmono (Qh_pos hC Φ re) (Qh_pos hC Φ r) (Qh_le hC h)

/-- f'' >= 0 on Q > 0 gives f' non-decreasing there (mean value theorem) -/
theorem monotone_of_f2 {f f1 f2 : ℝ → ℝ} (hf1 : ∀ q, 0 < q → HasDerivAt f (f1 q) q)
    (hf2 : ∀ q, 0 < q → HasDerivAt f1 (f2 q) q) (hnn : ∀ q, 0 < q → 0 ≤ f2 q) : MonotoneOn (deriv f) (Ioi 0) := by
  have m1 : MonotoneOn f1 (Ioi 0) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ioi 0)
      (fun q hq => (hf2 q hq).continuousAt.continuousWithinAt) (fun q hq => ?_) (fun q hq => ?_)
    · rw [interior_Ioi] at hq; exact (hf2 q hq).differentiableAt.differentiableWithinAt
    · rw [interior_Ioi] at hq; rw [(hf2 q hq).deriv]; exact hnn q hq
  intro a ha b hb hab
  rw [(hf1 a ha).deriv, (hf1 b hb).deriv]; exact m1 ha hb hab

/-- L4 with f'' >= 0 (non-negative sound speed squared) -/
theorem L4_dense_side_of_f2 {f f1 f2 : ℝ → ℝ} {C : ℝ} (hC : 0 < C) (hf1 : ∀ q, 0 < q → HasDerivAt f (f1 q) q)
    (hf2 : ∀ q, 0 < q → HasDerivAt f1 (f2 q) q) (hnn : ∀ q, 0 < q → 0 ≤ f2 q) {Φ : ℝ → ℝ} {r re : ℝ}
    (h : Φ r ≤ Φ re) : dens f C Φ re ≤ dens f C Φ r :=
  L4_dense_side hC (monotone_of_f2 hf1 hf2 hnn) h

/-- L4 (i): a held region whose edge touches cold fluid (n(r_e) > 0) has cold fluid at every deeper point -/
theorem L4_edge_positive {f : ℝ → ℝ} {C : ℝ} (hC : 0 < C) (hmono : MonotoneOn (deriv f) (Ioi 0)) {Φ : ℝ → ℝ}
    {r re : ℝ} (h : Φ r ≤ Φ re) (he : 0 < dens f C Φ re) : 0 < dens f C Φ r :=
  lt_of_lt_of_le he (L4_dense_side hC hmono h)

/-- a one-sided cold term: f' = 0 for 0 < Q <= Qd (dust-free branch), f' > 0 for Q > Qd -/
structure OneSided (f : ℝ → ℝ) (Qd : ℝ) : Prop where
  flat : ∀ q, 0 < q → q ≤ Qd → deriv f q = 0
  rise : ∀ q, Qd < q → 0 < deriv f q

/-- L4 (ii): one-sided f. n(r) = 0 at depth D = Phi(r_e) - Phi(r) iff Q(r_e) exp(D) <= Qd; with D >= 0 the edge sits
    below the dust threshold by the full depth of the well: Q(r_e) <= Qd exp(-D) <= Qd -/
theorem L4_one_sided {f : ℝ → ℝ} {Qd C : ℝ} (hf : OneSided f Qd) (hC : 0 < C) {Φ : ℝ → ℝ} {r re : ℝ} :
    dens f C Φ r = 0 ↔ Qh C Φ re * Real.exp (Φ re - Φ r) ≤ Qd := by
  unfold dens; rw [Qh_shift C Φ r re]
  constructor
  · intro h; by_contra hn; push Not at hn; exact (hf.rise _ hn).ne' h
  · intro h; exact hf.flat _ (by rw [← Qh_shift]; exact Qh_pos hC Φ r) h

theorem L4_one_sided_edge {f : ℝ → ℝ} {Qd C : ℝ} (hf : OneSided f Qd) (hC : 0 < C) {Φ : ℝ → ℝ} {r re : ℝ}
    (hD : Φ r ≤ Φ re) (hn : dens f C Φ r = 0) :
    Qh C Φ re * Real.exp (Φ re - Φ r) ≤ Qd ∧ Qh C Φ re ≤ Qd * Real.exp (-(Φ re - Φ r)) ∧ Qh C Φ re ≤ Qd := by
  have h := (L4_one_sided (re := re) hf hC).1 hn
  have he : 0 < Real.exp (Φ re - Φ r) := Real.exp_pos _
  have h1 : 1 ≤ Real.exp (Φ re - Φ r) := Real.one_le_exp (by linarith)
  have hq := Qh_pos hC Φ re
  refine ⟨h, ?_, ?_⟩
  · rw [Real.exp_neg, ← div_eq_mul_inv, le_div_iff₀ he]; exact h
  · nlinarith

/-! ## L5: the quadratic cold term recovers A5 -/

/-- the record's quadratic cold term f = mu^2 (Q - 1)^2/(2K) -/
noncomputable def fq (μ K q : ℝ) : ℝ := μ ^ 2 * (q - 1) ^ 2 / (2 * K)

/-- its derivative, computed (not assumed): mu^2 (Q - 1)/K -/
noncomputable def fq' (μ K q : ℝ) : ℝ := μ ^ 2 * (q - 1) / K

theorem fq_deriv {μ K : ℝ} (hK : K ≠ 0) (q : ℝ) : HasDerivAt (fq μ K) (fq' μ K q) q := by
  have h := ((((hasDerivAt_id q).sub_const 1).pow 2).const_mul (μ ^ 2)).div_const (2 * K)
  refine h.congr_deriv ?_
  simp only [fq', id]; field_simp; ring

theorem fq'_deriv {μ K : ℝ} (q : ℝ) : HasDerivAt (fq' μ K) (μ ^ 2 / K) q := by
  have h := (((hasDerivAt_id q).sub_const 1).const_mul (μ ^ 2)).div_const K
  refine h.congr_deriv ?_
  ring

/-- L5: for the quadratic, L2 gives n' = -(mu^2/K) Q Phi' -/
theorem L5_lock_quadratic {μ K C r dΦ : ℝ} (hK : K ≠ 0) (hC : 0 < C) {Φ : ℝ → ℝ} (hΦ : HasDerivAt Φ dΦ r) :
    HasDerivAt (dens (fq μ K) C Φ) (-(μ ^ 2 / K) * Qh C Φ r * dΦ) r := by
  have h := L2_lock (f1 := fq' μ K) (f2 := fun _ => μ ^ 2 / K) hC (fun q _ => fq_deriv hK q)
    (fun q _ => fq'_deriv q) hΦ
  convert h using 1; ring

/-- L5: n = 0 on [r1, r2] with Phi strictly monotone there iff mu = 0 (the quadratic's L3 instance: f' = 0 only at
    Q = 1, one point, never a non-degenerate interval) -/
theorem L5_absent_iff_mu_zero {μ K C : ℝ} (hK : K ≠ 0) (hC : 0 < C) {Φ : ℝ → ℝ} {r1 r2 : ℝ} (hr : r1 < r2)
    (hm : StrictMonoOn Φ (Icc r1 r2) ∨ StrictAntiOn Φ (Icc r1 r2)) :
    (∀ r ∈ Icc r1 r2, dens (fq μ K) C Φ r = 0) ↔ μ = 0 := by
  have hd : ∀ r, dens (fq μ K) C Φ r = μ ^ 2 * (Qh C Φ r - 1) / K := fun r => (fq_deriv hK _).deriv
  have hne : Φ r1 ≠ Φ r2 := by
    rcases hm with h | h
    · exact (h (left_mem_Icc.2 hr.le) (right_mem_Icc.2 hr.le) hr).ne
    · exact (h (left_mem_Icc.2 hr.le) (right_mem_Icc.2 hr.le) hr).ne'
  constructor
  · intro h
    by_contra hμ
    have hμ2 : μ ^ 2 ≠ 0 := pow_ne_zero 2 hμ
    have z : ∀ r ∈ Icc r1 r2, Qh C Φ r = 1 := fun r hr' => by
      have := h r hr'; rw [hd, div_eq_zero_iff] at this
      rcases this with h0 | h0
      · rcases mul_eq_zero.1 h0 with h1 | h1
        · exact absurd h1 hμ2
        · linarith
      · exact absurd h0 hK
    have e : Qh C Φ r1 = Qh C Φ r2 := by
      rw [z r1 (left_mem_Icc.2 hr.le), z r2 (right_mem_Icc.2 hr.le)]
    unfold Qh at e
    have e2 := Real.exp_injective (mul_left_cancel₀ hC.ne' e)
    exact hne (by linarith)
  · intro h r _; rw [hd, h]; ring

/-- A5's linear cold term mu_K^2 (Phi + C) (`FPC1_A5.lean`, `ColdTermAbsent`), restated standalone -/
def coldLinear (μK C0 : ℝ) (Φ : ℝ → ℝ) (r : ℝ) : ℝ := μK ^ 2 * (Φ r + C0)

/-- L5 (A5 restated): the linear cold term vanishes on [r1, r2] with Phi strictly monotone iff mu_K = 0 -/
theorem L5_linear_A5 {μK C0 : ℝ} {Φ : ℝ → ℝ} {r1 r2 : ℝ} (hr : r1 < r2)
    (hm : StrictMonoOn Φ (Icc r1 r2) ∨ StrictAntiOn Φ (Icc r1 r2)) :
    (∀ r ∈ Icc r1 r2, coldLinear μK C0 Φ r = 0) ↔ μK = 0 := by
  have hne : Φ r1 ≠ Φ r2 := by
    rcases hm with h | h
    · exact (h (left_mem_Icc.2 hr.le) (right_mem_Icc.2 hr.le) hr).ne
    · exact (h (left_mem_Icc.2 hr.le) (right_mem_Icc.2 hr.le) hr).ne'
  constructor
  · intro h
    by_contra hμ
    have hμ2 : μK ^ 2 ≠ 0 := pow_ne_zero 2 hμ
    have a := (mul_eq_zero.1 (h r1 (left_mem_Icc.2 hr.le))).resolve_left hμ2
    have b := (mul_eq_zero.1 (h r2 (right_mem_Icc.2 hr.le))).resolve_left hμ2
    exact hne (by linarith)
  · intro h r _; unfold coldLinear; rw [h]; ring

/-! ## L6: a join between two clock rates cannot be static -/

/-- -g^{mn} d_m tau d_n tau for the 1+1 weak-field metric at Psi = Phi, from the two partials of tau -/
noncomputable def Q2s (Φ τt τx : ℝ) : ℝ := τt ^ 2 / (1 + 2 * Φ) - τx ^ 2 / (1 - 2 * Φ)

/-- L1's Q2 is Q2s with d_t tau = 1 + xi_t, d_x tau = xi_x -/
theorem Q2_eq_Q2s (a b c : ℝ) : Q2 a b c = Q2s a (1 + b) c := rfl

/-- the partials of tau = C(x) t, computed -/
theorem tau_dt (Cf : ℝ → ℝ) (x t : ℝ) : HasDerivAt (fun s => Cf x * s) (Cf x) t := by
  simpa using (hasDerivAt_id t).const_mul (Cf x)

theorem tau_dx {Cf : ℝ → ℝ} {C' x : ℝ} (hC : HasDerivAt Cf C' x) (t : ℝ) :
    HasDerivAt (fun y => Cf y * t) (C' * t) x := hC.mul_const t

/-- the clock scalar squared of tau = C(x) t, built from its computed partials -/
noncomputable def Q2join (Φ : ℝ) (Cf : ℝ → ℝ) (x t : ℝ) : ℝ :=
  Q2s Φ (deriv (fun s => Cf x * s) t) (deriv (fun y => Cf y * t) x)

theorem L6_Q2join_eq {Φ : ℝ} {Cf : ℝ → ℝ} {C' x : ℝ} (hC : HasDerivAt Cf C' x) (t : ℝ) :
    Q2join Φ Cf x t = Cf x ^ 2 / (1 + 2 * Φ) - t ^ 2 * C' ^ 2 / (1 - 2 * Φ) := by
  unfold Q2join Q2s; rw [(tau_dt Cf x t).deriv, (tau_dx hC t).deriv]; ring

/-- L6: C'(x) != 0, |Phi| < 1/2: Q2 is strictly decreasing in t on t >= 0 -/
theorem L6_strictAnti {Φ : ℝ} (hΦ : |Φ| < 1 / 2) {Cf : ℝ → ℝ} {C' x : ℝ} (hC : HasDerivAt Cf C' x) (hC' : C' ≠ 0) :
    StrictAntiOn (fun t => Q2join Φ Cf x t) (Ici 0) := by
  rw [abs_lt] at hΦ
  intro t1 h1 t2 _ h12
  simp only [L6_Q2join_eq hC]
  have hp : 0 < 1 - 2 * Φ := by linarith
  have hc2 : 0 < C' ^ 2 := by positivity
  have ht : t1 ^ 2 < t2 ^ 2 := by
    have : (0 : ℝ) ≤ t1 := h1
    nlinarith
  have : t1 ^ 2 * C' ^ 2 / (1 - 2 * Φ) < t2 ^ 2 * C' ^ 2 / (1 - 2 * Φ) :=
    div_lt_div_of_pos_right (mul_lt_mul_of_pos_right ht hc2) hp
  linarith

/-- the time at which the joined clock stops being a time function: t* = C sqrt((1-2Phi)/(1+2Phi))/|C'| -/
noncomputable def tstar (Φ c c' : ℝ) : ℝ := c * Real.sqrt ((1 - 2 * Φ) / (1 + 2 * Φ)) / |c'|

theorem L6_zero {Φ : ℝ} (hΦ : |Φ| < 1 / 2) {Cf : ℝ → ℝ} {C' x : ℝ} (hC : HasDerivAt Cf C' x) (hC' : C' ≠ 0) :
    Q2join Φ Cf x (tstar Φ (Cf x) C') = 0 := by
  rw [abs_lt] at hΦ
  have hp : 0 < 1 - 2 * Φ := by linarith
  have hq : 0 < 1 + 2 * Φ := by linarith
  rw [L6_Q2join_eq hC]
  unfold tstar
  have hs : Real.sqrt ((1 - 2 * Φ) / (1 + 2 * Φ)) ^ 2 = (1 - 2 * Φ) / (1 + 2 * Φ) :=
    Real.sq_sqrt (div_nonneg hp.le hq.le)
  have ha : |C'| ^ 2 = C' ^ 2 := sq_abs C'
  have ha0 : |C'| ≠ 0 := abs_ne_zero.2 hC'
  rw [div_pow, mul_pow, hs, ha]
  field_simp
  ring

theorem tstar_nonneg {Φ c c' : ℝ} (hc : 0 ≤ c) : 0 ≤ tstar Φ c c' := by
  unfold tstar; positivity

/-- L6: before t* the clock gradient is timelike (Q2 > 0) -/
theorem L6_pos_before {Φ : ℝ} (hΦ : |Φ| < 1 / 2) {Cf : ℝ → ℝ} {C' x t : ℝ} (hC : HasDerivAt Cf C' x)
    (hC' : C' ≠ 0) (hc : 0 < Cf x) (ht0 : 0 ≤ t) (ht : t < tstar Φ (Cf x) C') : 0 < Q2join Φ Cf x t := by
  have := L6_strictAnti hΦ hC hC' (mem_Ici.2 ht0) (mem_Ici.2 (tstar_nonneg hc.le)) ht
  simp only at this
  rw [L6_zero hΦ hC hC'] at this; exact this

/-- L6: after t* it is not (Q2 < 0): the clock has stopped being a time function -/
theorem L6_neg_after {Φ : ℝ} (hΦ : |Φ| < 1 / 2) {Cf : ℝ → ℝ} {C' x t : ℝ} (hC : HasDerivAt Cf C' x)
    (hC' : C' ≠ 0) (hc : 0 < Cf x) (ht : tstar Φ (Cf x) C' < t) : Q2join Φ Cf x t < 0 := by
  have h0 := tstar_nonneg (Φ := Φ) (c' := C') hc.le
  have := L6_strictAnti hΦ hC hC' (mem_Ici.2 h0) (mem_Ici.2 (by linarith)) ht
  simp only at this
  rw [L6_zero hΦ hC hC'] at this; exact this

/-- L6 (layer): a rate difference delta > 0 across a layer of width w > 0 (C' = delta/w):
    t* = C sqrt((1-2Phi)/(1+2Phi)) w / delta -/
theorem L6_layer (Φ c : ℝ) {δ w : ℝ} (hδ : 0 < δ) (hw : 0 < w) :
    tstar Φ c (δ / w) = c * Real.sqrt ((1 - 2 * Φ) / (1 + 2 * Φ)) * w / δ := by
  unfold tstar; rw [abs_of_pos (div_pos hδ hw)]; field_simp

/-- L6 (instance): Phi = 0, C = 1, delta = 1e-6: t* = 1e6 w -/
theorem L6_layer_instance {w : ℝ} (hw : 0 < w) : tstar 0 1 (1e-6 / w) = 1e6 * w := by
  rw [L6_layer 0 1 (by norm_num) hw]; norm_num; ring

/-- L6 (instance): t* exceeds an age T iff w > T/1e6 -/
theorem L6_age_instance {w : ℝ} (hw : 0 < w) (T : ℝ) : T < tstar 0 1 (1e-6 / w) ↔ T / 1e6 < w := by
  rw [L6_layer_instance hw, div_lt_iff₀ (by norm_num)]; constructor <;> intro h <;> linarith

/-- L6 (numeric): with T = 1.38e10 (years, w in light-years, c = 1): t* > T iff w > 13800 light-years -/
theorem L6_age_numeric {w : ℝ} (hw : 0 < w) : 1.38e10 < tstar 0 1 (1e-6 / w) ↔ 13800 < w := by
  rw [L6_age_instance hw]; norm_num

end FPC1A11

#print axioms FPC1A11.Q2
#print axioms FPC1A11.Q2_eq
#print axioms FPC1A11.L1_Q2_pos
#print axioms FPC1A11.L1_P1
#print axioms FPC1A11.L1_P2
#print axioms FPC1A11.L1_composite
#print axioms FPC1A11.Qh
#print axioms FPC1A11.dens
#print axioms FPC1A11.cs2
#print axioms FPC1A11.Qh_pos
#print axioms FPC1A11.Qh_shift
#print axioms FPC1A11.Qh_le
#print axioms FPC1A11.dens_eq
#print axioms FPC1A11.L2_lock
#print axioms FPC1A11.L2_lock_cs2
#print axioms FPC1A11.Qh_continuousOn
#print axioms FPC1A11.L3_image_mono
#print axioms FPC1A11.L3_image_anti
#print axioms FPC1A11.L3_ratio
#print axioms FPC1A11.L3_absent_iff_flat_mono
#print axioms FPC1A11.L3_absent_iff_flat_anti
#print axioms FPC1A11.L4_dense_side
#print axioms FPC1A11.monotone_of_f2
#print axioms FPC1A11.L4_dense_side_of_f2
#print axioms FPC1A11.L4_edge_positive
#print axioms FPC1A11.OneSided
#print axioms FPC1A11.L4_one_sided
#print axioms FPC1A11.L4_one_sided_edge
#print axioms FPC1A11.fq
#print axioms FPC1A11.fq'
#print axioms FPC1A11.fq_deriv
#print axioms FPC1A11.fq'_deriv
#print axioms FPC1A11.L5_lock_quadratic
#print axioms FPC1A11.L5_absent_iff_mu_zero
#print axioms FPC1A11.coldLinear
#print axioms FPC1A11.L5_linear_A5
#print axioms FPC1A11.Q2s
#print axioms FPC1A11.Q2_eq_Q2s
#print axioms FPC1A11.tau_dt
#print axioms FPC1A11.tau_dx
#print axioms FPC1A11.Q2join
#print axioms FPC1A11.L6_Q2join_eq
#print axioms FPC1A11.L6_strictAnti
#print axioms FPC1A11.tstar
#print axioms FPC1A11.L6_zero
#print axioms FPC1A11.tstar_nonneg
#print axioms FPC1A11.L6_pos_before
#print axioms FPC1A11.L6_neg_after
#print axioms FPC1A11.L6_layer
#print axioms FPC1A11.L6_layer_instance
#print axioms FPC1A11.L6_age_instance
#print axioms FPC1A11.L6_age_numeric
