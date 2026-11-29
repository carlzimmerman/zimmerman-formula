/-
JNC1 algebra certificate (2026-11-21). Lane closure_2026_11_21/JNC1_which_junction (script jnc1_account.py).

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

Certifies the T2 core (the static balance has one positive root, so a rescaled law halo violates it) and the charge
bookkeeping identities of the three junctions and the hybrid as criteria section 1 states them. It certifies no
number, row count, word or label of the lane (no EXCLUDED, NOT DECIDED or lane word), and nothing about T3, which the
lane itself fixes as NOT EVALUABLE.

CONTENTS (12 theorems)
  J1  the static balance g^2 = gN (g + a0) has a single positive root (restates QX1.lawS_unique)
  J2  T2 core, field form: if g > 0 solves it, s g with s > 0, s != 1 does not
  J3  T2 core, charge form: if C > 0 solves C^2 + C = x^2 (the law's enclosed charge), s C (s > 0, s != 1) does not
  J4  FZS1's T2a residual: |s C_B - C_B| / C_B = |s - 1| for C_B > 0
  J5  FZS1: with s = C_R(R_set) / C_B(R_set), s C_B(R_set) = C_R(R_set) (no sheet; reference beyond R_set)
  J6  XJ1 and H (one identity): P + t (Rb - Ra) = Rb with t = (Rb - P) / (Rb - Ra), Rb != Ra
      (XJ1: P = C_B(R_set), Ra = C_R(R_set), Rb = C_tot = C_R(r_ta); H: P = C_B(R_k), Ra = C_R(R_k), Rb = C_R(R_h))
  J7  the same outer formula at the junction radius equals the inner value P: no surface charge
  J8  t >= 0 iff Rb >= P when Rb > Ra
  J9  with t >= 0 the outer formula never decreases where the reference does not (no negative cold density)
  J10 BJ1 under branch: on R_set < r <= R_k the charge is flat (Q_k - Q_k = 0: the empty shell), continuous with
      C_R at R_k when Q_k = C_R(R_k)
  J11 BJ1 over branch: the charge moved out across R_k is Q_k - C_B(R_k), positive iff C_B(R_k) < Q_k
  J12 MU2: a total C_tot > 0 compared with 1.01 C_tot misses by more than 1e-9 (relative)
-/
import Mathlib

namespace JNC1

/-- J1. The positive solution of the static balance is unique. -/
theorem J1_balance_unique (g₁ g₂ gN a0 : ℝ) (hN : 0 ≤ gN) (ha : 0 ≤ a0) (h1 : 0 < g₁) (h2 : 0 < g₂)
    (e1 : g₁ ^ 2 = gN * (g₁ + a0)) (e2 : g₂ ^ 2 = gN * (g₂ + a0)) : g₁ = g₂ := by
  have : (g₁ - g₂) * (g₁ + g₂ - gN) = 0 := by nlinarith
  rcases mul_eq_zero.mp this with h | h
  · linarith
  · have hg1 : g₁ < gN := by linarith
    nlinarith [mul_nonneg hN ha, mul_pos h1 (sub_pos.2 hg1)]

/-- J2. A rescaled law field violates the static balance. -/
theorem J2_rescaled_field_not_balance (g gN a0 s : ℝ) (hN : 0 ≤ gN) (ha : 0 ≤ a0) (hg : 0 < g)
    (e : g ^ 2 = gN * (g + a0)) (hs : 0 < s) (hs1 : s ≠ 1) :
    ¬ ((s * g) ^ 2 = gN * (s * g + a0)) := by
  intro h
  have := J1_balance_unique (s * g) g gN a0 hN ha (mul_pos hs hg) hg h e
  apply hs1
  have hg' : g ≠ 0 := hg.ne'
  field_simp at this
  nlinarith [this]

/-- J3. A rescaled law charge violates the law's enclosed-charge relation C^2 + C = x^2. -/
theorem J3_rescaled_charge_not_law (C x s : ℝ) (hC : 0 < C) (e : C ^ 2 + C = x ^ 2) (hs : 0 < s) (hs1 : s ≠ 1) :
    ¬ ((s * C) ^ 2 + s * C = x ^ 2) := by
  intro h
  have hprod : (s * C - C) * (s * C + C + 1) = 0 := by linear_combination h - e
  have hpos : 0 < s * C + C + 1 := by nlinarith [mul_pos hs hC]
  have h0 := (mul_eq_zero.mp hprod).resolve_right hpos.ne'
  apply hs1
  have : (s - 1) * C = 0 := by linear_combination h0
  rcases mul_eq_zero.mp this with h' | h'
  · linarith
  · exact absurd h' hC.ne'

/-- J4. FZS1's T2a residual is |s - 1|. -/
theorem J4_fzs1_residual (s CB : ℝ) (hCB : 0 < CB) : |s * CB - CB| / CB = |s - 1| := by
  rw [show s * CB - CB = (s - 1) * CB by ring, abs_mul, abs_of_pos hCB, mul_div_assoc, div_self hCB.ne',
    mul_one]

/-- J5. FZS1: the rescaled interior meets the reference at R_set. -/
theorem J5_fzs1_continuity (CRs CBs : ℝ) (hCB : CBs ≠ 0) : (CRs / CBs) * CBs = CRs := by
  exact div_mul_cancel₀ CRs hCB

/-- J6. XJ1 and H: the drawn outer layout reaches the reference at its outer end (charge conserved there). -/
theorem J6_draw_conserves (P Ra Rb : ℝ) (h : Rb ≠ Ra) :
    P + (Rb - P) / (Rb - Ra) * (Rb - Ra) = Rb := by
  rw [div_mul_cancel₀ _ (sub_ne_zero.mpr h)]
  ring

/-- J7. The outer formula at the junction radius equals the inner value: no surface charge. -/
theorem J7_no_sheet (P t Ra : ℝ) : P + t * (Ra - Ra) = P := by
  ring

/-- J8. The draw factor is non-negative iff the outer end holds at least the inner value. -/
theorem J8_t_nonneg_iff (P Ra Rb : ℝ) (h : Ra < Rb) : 0 ≤ (Rb - P) / (Rb - Ra) ↔ P ≤ Rb := by
  rw [div_nonneg_iff]
  constructor
  · rintro (⟨h1, _⟩ | ⟨_, h2⟩)
    · linarith
    · linarith
  · intro hp
    exact Or.inl ⟨by linarith, by linarith⟩

/-- J9. With t >= 0 the outer charge grows wherever the reference grows: no negative cold density. -/
theorem J9_monotone_outer (P t Ra r1 r2 : ℝ) (ht : 0 ≤ t) (h : r1 ≤ r2) :
    P + t * (r1 - Ra) ≤ P + t * (r2 - Ra) := by
  nlinarith [mul_le_mul_of_nonneg_left h ht]

/-- J10. BJ1 under branch: the shell R_set < r <= R_k holds no cold charge, and meets C_R at R_k. -/
theorem J10_bj1_under (Qk CRk : ℝ) (hQ : Qk = CRk) : Qk - Qk = 0 ∧ Qk = CRk := by
  exact ⟨sub_self Qk, hQ⟩

/-- J11. BJ1 over branch: the charge moved outward across R_k. -/
theorem J11_bj1_over (Qk CBk : ℝ) : 0 < Qk - CBk ↔ CBk < Qk := by
  exact sub_pos

/-- J12. MU2: against 1.01 times the reference total, the conserved total misses T1(a) by more than 1e-9. -/
theorem J12_mu2 (Ctot : ℝ) (hC : 0 < Ctot) : (1e-9:ℝ) < |Ctot / (1.01 * Ctot) - 1| := by
  have e : Ctot / (1.01 * Ctot) = 1 / 1.01 := by
    field_simp
  rw [e]
  norm_num [abs_of_neg]

/-! ## MUTANTS. Each must fail. The text above this line is JNC1.lean up to `end JNC1`, unchanged. -/

/-- MUTANT of J1_balance_unique: `: g₁ = g₂` becomes `: g₁ = 2 * g₂`. Same proof. Must fail. -/
theorem M_J1_balance_unique (g₁ g₂ gN a0 : ℝ) (hN : 0 ≤ gN) (ha : 0 ≤ a0) (h1 : 0 < g₁) (h2 : 0 < g₂)
    (e1 : g₁ ^ 2 = gN * (g₁ + a0)) (e2 : g₂ ^ 2 = gN * (g₂ + a0)) : g₁ = 2 * g₂ := by
  have : (g₁ - g₂) * (g₁ + g₂ - gN) = 0 := by nlinarith
  rcases mul_eq_zero.mp this with h | h
  · linarith
  · have hg1 : g₁ < gN := by linarith
    nlinarith [mul_nonneg hN ha, mul_pos h1 (sub_pos.2 hg1)]

/-- MUTANT of J2_rescaled_field_not_balance: `(hs1 : s ≠ 1)` becomes `(hs1 : s = 1)`. Same proof. Must fail. -/
theorem M_J2_rescaled_field_not_balance (g gN a0 s : ℝ) (hN : 0 ≤ gN) (ha : 0 ≤ a0) (hg : 0 < g)
    (e : g ^ 2 = gN * (g + a0)) (hs : 0 < s) (hs1 : s = 1) :
    ¬ ((s * g) ^ 2 = gN * (s * g + a0)) := by
  intro h
  have := J1_balance_unique (s * g) g gN a0 hN ha (mul_pos hs hg) hg h e
  apply hs1
  have hg' : g ≠ 0 := hg.ne'
  field_simp at this
  nlinarith [this]

/-- MUTANT of J3_rescaled_charge_not_law: `(hs1 : s ≠ 1)` becomes `(hs1 : s = 1)`. Same proof. Must fail. -/
theorem M_J3_rescaled_charge_not_law (C x s : ℝ) (hC : 0 < C) (e : C ^ 2 + C = x ^ 2) (hs : 0 < s) (hs1 : s = 1) :
    ¬ ((s * C) ^ 2 + s * C = x ^ 2) := by
  intro h
  have hprod : (s * C - C) * (s * C + C + 1) = 0 := by linear_combination h - e
  have hpos : 0 < s * C + C + 1 := by nlinarith [mul_pos hs hC]
  have h0 := (mul_eq_zero.mp hprod).resolve_right hpos.ne'
  apply hs1
  have : (s - 1) * C = 0 := by linear_combination h0
  rcases mul_eq_zero.mp this with h' | h'
  · linarith
  · exact absurd h' hC.ne'

/-- MUTANT of J4_fzs1_residual: `= |s - 1|` becomes `= |s + 1|`. Same proof. Must fail. -/
theorem M_J4_fzs1_residual (s CB : ℝ) (hCB : 0 < CB) : |s * CB - CB| / CB = |s + 1| := by
  rw [show s * CB - CB = (s - 1) * CB by ring, abs_mul, abs_of_pos hCB, mul_div_assoc, div_self hCB.ne',
    mul_one]

/-- MUTANT of J5_fzs1_continuity: `* CBs = CRs` becomes `* CBs = CBs`. Same proof. Must fail. -/
theorem M_J5_fzs1_continuity (CRs CBs : ℝ) (hCB : CBs ≠ 0) : (CRs / CBs) * CBs = CBs := by
  exact div_mul_cancel₀ CRs hCB

/-- MUTANT of J6_draw_conserves: `* (Rb - Ra) = Rb` becomes `* (Rb - Ra) = Ra`. Same proof. Must fail. -/
theorem M_J6_draw_conserves (P Ra Rb : ℝ) (h : Rb ≠ Ra) :
    P + (Rb - P) / (Rb - Ra) * (Rb - Ra) = Ra := by
  rw [div_mul_cancel₀ _ (sub_ne_zero.mpr h)]
  ring

/-- MUTANT of J7_no_sheet: `(Ra - Ra) = P` becomes `(Ra - Ra) = t`. Same proof. Must fail. -/
theorem M_J7_no_sheet (P t Ra : ℝ) : P + t * (Ra - Ra) = t := by
  ring

/-- MUTANT of J8_t_nonneg_iff: `↔ P ≤ Rb` becomes `↔ Rb ≤ P`. Same proof. Must fail. -/
theorem M_J8_t_nonneg_iff (P Ra Rb : ℝ) (h : Ra < Rb) : 0 ≤ (Rb - P) / (Rb - Ra) ↔ Rb ≤ P := by
  rw [div_nonneg_iff]
  constructor
  · rintro (⟨h1, _⟩ | ⟨_, h2⟩)
    · linarith
    · linarith
  · intro hp
    exact Or.inl ⟨by linarith, by linarith⟩

/-- MUTANT of J9_monotone_outer: `≤ P + t * (r2 - Ra)` becomes `< P + t * (r2 - Ra)`. Same proof. Must fail. -/
theorem M_J9_monotone_outer (P t Ra r1 r2 : ℝ) (ht : 0 ≤ t) (h : r1 ≤ r2) :
    P + t * (r1 - Ra) < P + t * (r2 - Ra) := by
  nlinarith [mul_le_mul_of_nonneg_left h ht]

/-- MUTANT of J10_bj1_under: `Qk - Qk = 0` becomes `Qk - Qk = 1`. Same proof. Must fail. -/
theorem M_J10_bj1_under (Qk CRk : ℝ) (hQ : Qk = CRk) : Qk - Qk = 1 ∧ Qk = CRk := by
  exact ⟨sub_self Qk, hQ⟩

/-- MUTANT of J11_bj1_over: `↔ CBk < Qk` becomes `↔ Qk < CBk`. Same proof. Must fail. -/
theorem M_J11_bj1_over (Qk CBk : ℝ) : 0 < Qk - CBk ↔ Qk < CBk := by
  exact sub_pos

/-- MUTANT of J12_mu2: `(1e-9:ℝ) <` becomes `(1e-1:ℝ) <`. Same proof. Must fail. -/
theorem M_J12_mu2 (Ctot : ℝ) (hC : 0 < Ctot) : (1e-1:ℝ) < |Ctot / (1.01 * Ctot) - 1| := by
  have e : Ctot / (1.01 * Ctot) = 1 / 1.01 := by
    field_simp
  rw [e]
  norm_num [abs_of_neg]

end JNC1
