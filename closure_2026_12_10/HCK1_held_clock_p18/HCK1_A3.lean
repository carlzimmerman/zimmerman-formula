/-
HCK1 A3: P18M items 1-4 (frozen criteria FROZEN_CRITERIA_A3.md). Algebra only; profiles and numbers are sympy.
-/
import Mathlib

namespace HCK1A3

/-- A screen radius R is self-consistent for the rule "screened iff Psi in U" if the interior profile is in U for
every vacuum r < R and the exterior profile is outside U for every r > R. -/
def SelfConsistent (U : Set ℝ) (psiIn psiOut : ℝ → ℝ) (R : ℝ) : Prop :=
  (∀ r, 0 < r → r < R → psiIn r ∈ U) ∧ (∀ r, R < r → psiOut r ∉ U)

/-- L1 (class W_P): on P14's interior P = 0 and matter = 0, so a W_P scalar is a constant c0 there. Then if L* is
self-consistent, so is every R ≥ L*: the rule cannot pick L*. -/
theorem L1_no_unique (U : Set ℝ) (c0 : ℝ) (psiOut : ℝ → ℝ) (Ls R : ℝ) (hR : Ls ≤ R) (hL : 0 < Ls)
    (h : SelfConsistent U (fun _ => c0) psiOut Ls) : SelfConsistent U (fun _ => c0) psiOut R := by
  obtain ⟨hin, hout⟩ := h
  refine ⟨fun _ _ _ => hin (Ls / 2) (by linarith) (by linarith), fun r hr => hout r (by linarith)⟩

theorem L1_two_radii (U : Set ℝ) (c0 : ℝ) (psiOut : ℝ → ℝ) (Ls : ℝ) (hL : 0 < Ls)
    (h : SelfConsistent U (fun _ => c0) psiOut Ls) :
    SelfConsistent U (fun _ => c0) psiOut (2 * Ls) ∧ 2 * Ls ≠ Ls :=
  ⟨L1_no_unique U c0 psiOut Ls (2 * Ls) (by linarith) hL h, by intro h'; linarith⟩

/-- L2a the law reader. On the law x^2 = x y + y with y ∝ r^-2, implicit differentiation gives
x' = -2 x (1 + x)/((2 + x) r) (sympy). With p = x/(1+x), p' = x'/(1+x)^2:
-2 p (1 - p)/((2 - p) p') = r exactly. -/
theorem L2a_law_reader (x r : ℝ) (hx : 0 < x) (hr : 0 < r) :
    -2 * (x / (1 + x)) * (1 - x / (1 + x)) /
      ((2 - x / (1 + x)) * ((-2 * x * (1 + x) / ((2 + x) * r)) / (1 + x) ^ 2)) = r := by
  have h1 : (1 + x) ≠ 0 := by positivity
  have h2 : (2 + x) ≠ 0 := by positivity
  have h0 : x ≠ 0 := hx.ne'
  have hr0 : r ≠ 0 := hr.ne'
  have h3 : (2 - x / (1 + x)) = (2 + x) / (1 + x) := by field_simp; ring
  rw [h3]; field_simp; ring

/-- L2b the Schwarzschild reader: Kr = 48 m^2/r^6, J = 36 (1 - 2m/r)/r^2 give 36/(J + 72 sqrt(Kr/48)) = r^2. -/
theorem L2b_kretschmann_reader (m r : ℝ) (hm : 0 ≤ m) (hr : 0 < r) :
    36 / (36 * (1 - 2 * m / r) / r ^ 2 + 72 * Real.sqrt ((48 * m ^ 2 / r ^ 6) / 48)) = r ^ 2 := by
  have hr0 : r ≠ 0 := hr.ne'
  have hs : Real.sqrt ((48 * m ^ 2 / r ^ 6) / 48) = m / r ^ 3 := by
    rw [show (48 * m ^ 2 / r ^ 6) / 48 = (m / r ^ 3) ^ 2 by field_simp]
    exact Real.sqrt_sq (by positivity)
  have hden : 36 * (1 - 2 * m / r) / r ^ 2 + 72 * (m / r ^ 3) = 36 / r ^ 2 := by
    field_simp; ring
  rw [hs, hden]; field_simp

/-- L3: K W'(K|P|) = a0 p/(a0 - p) vanishes at p = 0, so the gamma_L = 0 leaf equation |A| = K W' forces A = 0:
P = 0 is not a state of (A)'s P-sector where A ≠ 0. -/
theorem L3_P_zero_needs_A_zero (a0 A : ℝ) (hA : A ≠ 0) : a0 * 0 / (a0 - 0) ≠ A := by
  simp; exact fun h => hA h.symm

/-- L4: the K(Q) symbol with f = a (sqrt X - 1)^2 at X = Q^2: f' = a (1 - 1/Q), f' + 2 X f'' = a; with the (1 - s)
factor the sound speed c_s^2 = f'/(f' + 2Xf'') = 1 - 1/Q is unchanged; zero at Q = 1, negative for Q < 1. -/
theorem L4_symbol (a s Q : ℝ) (ha : 0 < a) (hs : s < 1) (hQ : 0 < Q) :
    ((1 - s) * (a * (1 - 1 / Q))) / ((1 - s) * a) = 1 - 1 / Q := by
  have h1 : (1 - s) ≠ 0 := by linarith
  field_simp

theorem L4_degenerate_and_sign (Q : ℝ) (hQ : 0 < Q) : (1 - 1 / (1:ℝ) = 0) ∧ (Q < 1 → 1 - 1 / Q < 0) := by
  refine ⟨by norm_num, fun h => ?_⟩
  have : 1 < 1 / Q := by rw [lt_div_iff₀ hQ]; linarith
  linarith

/-- L4b: with the J term the principal dispersion is omega^2 (a + c2 k^2) = a (1 - 1/Q) k^2, so the growth rate is
bounded by a (1/Q - 1)/c2 for every k (no unbounded short-wavelength growth). -/
theorem L4b_bounded_growth (a c2 Q k : ℝ) (ha : 0 < a) (hc : 0 < c2) (hQ : 0 < Q) (hQ1 : Q < 1) :
    -(a * (1 - 1 / Q) * k ^ 2 / (a + c2 * k ^ 2)) ≤ a * (1 / Q - 1) / c2 := by
  have hb : 0 ≤ 1 / Q - 1 := by
    have : 1 < 1 / Q := by rw [lt_div_iff₀ hQ]; linarith
    linarith
  have hd : 0 < a + c2 * k ^ 2 := by positivity
  rw [show -(a * (1 - 1 / Q) * k ^ 2 / (a + c2 * k ^ 2)) = a * (1 / Q - 1) * k ^ 2 / (a + c2 * k ^ 2) by ring]
  rw [div_le_div_iff₀ hd hc]
  have hk : 0 ≤ k ^ 2 := sq_nonneg k
  nlinarith [mul_nonneg (mul_nonneg ha.le hb) hk, mul_nonneg (mul_nonneg ha.le hb) ha.le]

/-- L5: the layer's tidal acceleration G m_L r/L*^3 with m_L = F 4 pi L*^3 L_K/c^2 is F 4 pi G L_K r/c^2, independent
of L*. -/
theorem L5_tidal (G F LK r c Ls : ℝ) (hc : c ≠ 0) (hL : Ls ≠ 0) :
    G * (F * 4 * Real.pi * Ls ^ 3 * LK / c ^ 2) * r / Ls ^ 3 = F * 4 * Real.pi * G * LK * r / c ^ 2 := by
  field_simp

/-- L5b: canonical CTS1 embedded bound at Mars (F = 10, L_K ≤ 1.5e-14 J/m^3, r = 2.28e11 m) is below 1.4e-15. -/
theorem L5b_cts1_mars :
    10 * 4 * Real.pi * 6.674e-11 * 1.5e-14 * 2.28e11 / (2.998e8) ^ 2 < 1.4e-15 := by
  have := Real.pi_lt_d2
  rw [div_lt_iff₀ (by norm_num)]
  nlinarith [Real.pi_pos]

end HCK1A3

#print axioms HCK1A3.L1_no_unique
#print axioms HCK1A3.L1_two_radii
#print axioms HCK1A3.L2a_law_reader
#print axioms HCK1A3.L2b_kretschmann_reader
#print axioms HCK1A3.L3_P_zero_needs_A_zero
#print axioms HCK1A3.L4_symbol
#print axioms HCK1A3.L4_degenerate_and_sign
#print axioms HCK1A3.L4b_bounded_growth
#print axioms HCK1A3.L5_tidal
#print axioms HCK1A3.L5b_cts1_mars
