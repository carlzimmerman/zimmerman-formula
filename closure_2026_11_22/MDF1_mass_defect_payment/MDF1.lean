/-
MDF1 algebra certificate (2026-11-22). Lane closure_2026_11_22/MDF1_mass_defect_payment.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Certifies only algebraic identities the lane uses; no number or word.
  E1 energy ledger: charge n with energy per unit charge e (= c^2 + v^2/2 + Phi) and field energy Ef; the switch adds W to
     the field and the decrement changes the charge by dn. Total energy is unchanged iff dn * e = -W.
  P1 no rest-mass change pays a spacelike source: J (u0, u1) with u0^2 - u1^2 = 1 never equals (f0, f1) with f0^2 < f1^2.
  P2 the front's source (W V, W) (energy, momentum; c = 1) is spacelike when V^2 < 1 and W != 0.
  P3 hence no decrement pays the front's source (P1 + P2).
  S1 held-stress equilibrium (spherical): with W' P' = A P' and W* = P A - W, d_r W + 2 (W + W*)/r = A (P' + 2 P/r).
  K1 skin: with the first integral P'^2 = 2 m W and h = -P'/m, the gate force m h^2 / 2 equals W.
  C1 clock jump: Delta tau = 2 tau c_s N / c^2 vanishes for every tau iff c_s = 0 (N, c^2 nonzero).
-/
import Mathlib

namespace MDF1

theorem E1_ledger (n dn e Ef W : ℝ) :
    (n + dn) * e + (Ef + W) = n * e + Ef ↔ dn * e = -W := by
  constructor <;> intro h <;> linarith

theorem P1_no_pay (J u0 u1 f0 f1 : ℝ) (hu : u0 ^ 2 - u1 ^ 2 = 1) (hf : f0 ^ 2 < f1 ^ 2) :
    ¬ (J * u0 = f0 ∧ J * u1 = f1) := by
  rintro ⟨h0, h1⟩
  subst h0; subst h1
  have key : (J * u0) ^ 2 - (J * u1) ^ 2 = J ^ 2 := by
    calc (J * u0) ^ 2 - (J * u1) ^ 2 = J ^ 2 * (u0 ^ 2 - u1 ^ 2) := by ring
      _ = J ^ 2 := by rw [hu]; ring
  have hJ := sq_nonneg J
  linarith

theorem P2_front_spacelike (W V : ℝ) (hW : W ≠ 0) (hV : V ^ 2 < 1) : (W * V) ^ 2 < W ^ 2 := by
  have hW2 : 0 < W ^ 2 := lt_of_le_of_ne (sq_nonneg W) (Ne.symm (pow_ne_zero 2 hW))
  calc (W * V) ^ 2 = W ^ 2 * V ^ 2 := by ring
    _ < W ^ 2 * 1 := mul_lt_mul_of_pos_left hV hW2
    _ = W ^ 2 := by ring

theorem P3_front_not_paid (J u0 u1 W V : ℝ) (hu : u0 ^ 2 - u1 ^ 2 = 1) (hW : W ≠ 0) (hV : V ^ 2 < 1) :
    ¬ (J * u0 = W * V ∧ J * u1 = W) :=
  P1_no_pay J u0 u1 (W * V) W hu (P2_front_spacelike W V hW hV)

theorem S1_stress (A P P' r Wd W : ℝ) (_hr : r ≠ 0) (hWd : Wd = A * P') :
    Wd + 2 * (W + (P * A - W)) / r = A * (P' + 2 * P / r) := by
  rw [hWd]; ring

theorem K1_skin (m P' W : ℝ) (hm : m ≠ 0) (hfi : P' ^ 2 = 2 * m * W) :
    m * (-P' / m) ^ 2 / 2 = W := by
  have e1 : (-P' / m) ^ 2 = P' ^ 2 / m ^ 2 := by rw [neg_div, neg_sq, div_pow]
  rw [e1, hfi]; field_simp

theorem C1_clock_jump (cs N c2 : ℝ) (hN : N ≠ 0) (hc : c2 ≠ 0) :
    (∀ τ : ℝ, 2 * τ * cs * N / c2 = 0) ↔ cs = 0 := by
  constructor
  · intro h
    have h1 := h 1
    have h2 : 2 * 1 * cs * N = 0 := by
      have := div_eq_zero_iff.mp h1
      rcases this with h3 | h3
      · exact h3
      · exact absurd h3 hc
    have h4 : cs * N = 0 := by linarith
    rcases mul_eq_zero.mp h4 with h5 | h5
    · exact h5
    · exact absurd h5 hN
  · rintro rfl τ; simp

end MDF1
