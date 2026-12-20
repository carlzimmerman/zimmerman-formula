/-
DIP1 certificate: the algebra and the inequalities the dipole-radiation lane uses.
It certifies mathematics only. The physics premises (P-K, read from the literature, and the leading-order
transfer of the P sector) appear as explicit hypotheses and are not proved here.

Build: (cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_20/DIP1_dipole_radiation_sensitivities/DipoleBound.lean)
-/
import Mathlib

namespace DIP1

/-- (a) Two sensitivities bounded in size differ by at most the sum of the bounds. -/
theorem dsigma_bound (sA sB SA SB : ℝ) (hA : |sA| ≤ SA) (hB : |sB| ≤ SB) : |sA - sB| ≤ SA + SB := by
  rw [abs_le] at hA hB ⊢
  constructor <;> linarith [hA.1, hA.2, hB.1, hB.2]

/-- The dipole fraction has the form `c · Δσ² · x` (c = 5/48, x = [P_dip(Ω)/Ω]/v²). -/
def frac (c x d : ℝ) : ℝ := c * d ^ 2 * x

/-- (b) It vanishes when the two sensitivities are equal. -/
theorem frac_zero (c x : ℝ) : frac c x 0 = 0 := by
  simp [frac]

/-- (b) It is monotone in the size of the sensitivity difference. -/
theorem frac_mono (c x d D : ℝ) (hc : 0 ≤ c) (hx : 0 ≤ x) (hd : |d| ≤ D) : frac c x d ≤ frac c x D := by
  unfold frac
  have hd' := abs_le.mp hd
  have h2 : d ^ 2 ≤ D ^ 2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hd'.2) (show (0 : ℝ) ≤ D + d by linarith [hd'.1])]
  have h := mul_le_mul_of_nonneg_left h2 (mul_nonneg hc hx)
  have e1 : c * d ^ 2 * x = c * x * d ^ 2 := by ring
  have e2 : c * D ^ 2 * x = c * x * D ^ 2 := by ring
  rw [e1, e2]
  exact h

/-- Scaling every sensitivity by `m` scales the fraction by `m²` (D4 multiplies fractions by 1e12). -/
theorem frac_scale (c x d m : ℝ) : frac c x (m * d) = m ^ 2 * frac c x d := by
  unfold frac
  ring

/-- (c) The pass inequality: a bound on the worst-case fraction bounds the true one. -/
theorem dipole_pass (c x sA sB SA SB B : ℝ) (hc : 0 ≤ c) (hx : 0 ≤ x) (hA : |sA| ≤ SA) (hB : |sB| ≤ SB)
    (hb : frac c x (SA + SB) < B) : frac c x (sA - sB) < B :=
  lt_of_le_of_lt (frac_mono c x _ _ hc hx (dsigma_bound sA sB SA SB hA hB)) hb

/-- What the D4 margin buys: the pass survives true sensitivities up to `m` times the leading-order bounds. -/
theorem margin_pass (c x sA sB SA SB B m : ℝ) (hc : 0 ≤ c) (hx : 0 ≤ x)
    (hA : |sA| ≤ m * SA) (hB : |sB| ≤ m * SB) (hb : frac c x (m * (SA + SB)) < B) :
    frac c x (sA - sB) < B := by
  have h := dsigma_bound sA sB (m * SA) (m * SB) hA hB
  have e : m * SA + m * SB = m * (SA + SB) := by ring
  rw [e] at h
  exact lt_of_le_of_lt (frac_mono c x _ _ hc hx h) hb

/-- Addendum A1: the quadrupole power in the action's normalisation (4πG = 1) is the GR formula (32/5) G μ² a⁴ Ω⁶. -/
theorem gr_quadrupole (Ω μ a : ℝ) :
    (2 * Ω / (4 * Real.pi * 5)) * (μ ^ 2 * a ^ 4) * ((2 * Ω) ^ 5 / 2)
      = (32 / 5) * (1 / (4 * Real.pi)) * μ ^ 2 * a ^ 4 * Ω ^ 6 := by
  have hπ := Real.pi_ne_zero
  field_simp
  ring

/-- Addendum A1: dipole power over GR quadrupole power is (5/48) Δσ² [P_dip/Ω] / v², with v = aΩ. -/
theorem ratio_formula (Ω μ a dσ Pd : ℝ) (hΩ : 0 < Ω) (hμ : 0 < μ) (ha : 0 < a) :
    ((Ω / (4 * Real.pi * 3)) * (2 * μ ^ 2 * (a * Ω) ^ 2 * dσ ^ 2) * Pd)
        / ((2 * Ω / (4 * Real.pi * 5)) * (μ ^ 2 * a ^ 4) * ((2 * Ω) ^ 5 / 2))
      = (5 / 48) * dσ ^ 2 * (Pd / Ω) / (a * Ω) ^ 2 := by
  have h1 := hΩ.ne'
  have h2 := hμ.ne'
  have h3 := ha.ne'
  have hπ := Real.pi_ne_zero
  field_simp
  ring

/-- Addendum A1: with P_dip/Ω = (3/2) C the ratio is the published (5/32) Δσ² C / v². -/
theorem target_matches_published (dσ C v q : ℝ) (hq : q = 3 / 2 * C) :
    (5 / 48) * dσ ^ 2 * q / v ^ 2 = (5 / 32) * dσ ^ 2 * C / v ^ 2 := by
  subst hq
  ring

/-- (d) The conditional statement for dipole radiation. Premises: P-K (the khronon sector gives no sensitivity)
and the leading-order transfer of the P sector (its sensitivities are bounded by `SA`, `SB`). -/
theorem conditional_dipole (c x B SA SB σKA σKB σPA σPB : ℝ)
    (PK : σKA = 0 ∧ σKB = 0) (LO : |σPA| ≤ SA ∧ |σPB| ≤ SB)
    (hc : 0 ≤ c) (hx : 0 ≤ x) (hb : frac c x (SA + SB) < B) :
    frac c x ((σKA + σPA) - (σKB + σPB)) < B := by
  obtain ⟨hA, hB⟩ := PK
  rw [hA, hB, zero_add, zero_add]
  exact dipole_pass c x σPA σPB SA SB B hc hx LO.1 LO.2 hb

/-- (d) The conditional statement for the strong-equivalence test, same premises. -/
theorem conditional_sep (σK σP S B : ℝ) (PK : σK = 0) (LO : |σP| ≤ S) (hb : S < B) : |σK + σP| < B := by
  rw [PK, zero_add]
  exact lt_of_le_of_lt LO hb

/-! Numbers of the graded run (`dip1_dipole.out`), each rounded up, with the D4 margin of 1e6 on every sensitivity:
x = [P_dip(Ω)/Ω]/v² ≤ 40000 (PSR J1738+0333) and ≤ 610 (double pulsar); Δσ ≤ 2.4e-18 and ≤ 4.8e-18; abs(Δ) ≤ 2.4e-18. -/

theorem instance_j1738 : frac (5 / 48) 40000 (1e6 * 2.4e-18) < 0.198 := by
  unfold frac
  norm_num

theorem instance_double_pulsar : frac (5 / 48) 610 (1e6 * 4.8e-18) < 8.9e-5 := by
  unfold frac
  norm_num

theorem instance_triple : (1e6 : ℝ) * 2.4e-18 < 1.3e-6 := by
  norm_num

end DIP1

#print axioms DIP1.dsigma_bound
#print axioms DIP1.frac_mono
#print axioms DIP1.dipole_pass
#print axioms DIP1.margin_pass
#print axioms DIP1.gr_quadrupole
#print axioms DIP1.ratio_formula
#print axioms DIP1.target_matches_published
#print axioms DIP1.conditional_dipole
#print axioms DIP1.conditional_sep
#print axioms DIP1.instance_j1738
#print axioms DIP1.instance_double_pulsar
#print axioms DIP1.instance_triple
