/-
SCR1 algebra certificate (2026-11-21). Lane closure_2026_11_21/SCR1_black_hole_bookkeeping_dwarf_checks
(scripts bhl1.py, bhl2.py, cbk1.py; dwf1.py is statistics only and has no certificate, see LEAN_NOTE.md).

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

Certifies only the closed forms and identities the scripts use. It certifies no number, word or label of the lane:
no black-hole mass, no energy ratio's value, no DESI distance, no CPL fit.

CONTENTS (13 theorems, one definition law, and one private helper lemma: sq_lt_imp)
  A1  the law's root g = [gN + sqrt(gN^2 + 4 gN a0)] / 2 solves g^2 = gN (g + a0)           (bhl1.py:27, bhl2.py:32)
  A2  it is the only positive solution
  A3  gN < g < gN + a0 for gN, a0 > 0
  B1  E = 0.1 M c^2 / (k Mb V^2) >= 1  iff  M >= 10 k Mb V^2 / c^2 (all positive)   (bhl1.py:70-71, bhl2.py:60-61)
  B2  E is strictly increasing in M (the same positives)
  C1  rho_eff(a) = rho0 - L(a) + C(a) / a^3 with L' = C' / a^3 has derivative -3 C(a) / a^4 at a > 0     (cbk1.py)
  C2  so rho_eff is non-increasing on a > 0 when C >= 0 there
  C3  the effective w: -1 - a rho_eff' / (3 rho_eff) = -1 + (C / a^3) / rho_eff
  C4  w_eff >= -1 when C >= 0 and rho_eff > 0 (stated on the derivative itself)
  D1  the CPL form ln rho = -3 (1 + w0 + wa) ln a - 3 wa (1 - a) is 0 at a = 1
  D2  the script's design matrix -3 (1 + w0) ln a - 3 wa (ln a + 1 - a) is the same CPL form   (cbk1.py:42-46)
  D3  d/da of the CPL form is -3 (1 + w(a)) / a with w(a) = w0 + wa (1 - a)
  D4  zero conversion (C = 0, L constant) leaves rho_eff constant: w0 = -1, wa = 0 reproduce it (ln ratio 0)
-/
import Mathlib

open Real

namespace SCR1

private theorem sq_lt_imp {s t : ℝ} (ht : 0 ≤ t) (h : s ^ 2 < t ^ 2) : s < t := by
  by_contra hlt
  have hlt' : t ≤ s := not_lt.mp hlt
  nlinarith [mul_nonneg (sub_nonneg.mpr hlt') (by linarith : (0:ℝ) ≤ s + t)]

/-- The law's root, as in bhl1.py / bhl2.py and FBC1. -/
noncomputable def law (a0 gN : ℝ) : ℝ := (gN + sqrt (gN ^ 2 + 4 * gN * a0)) / 2

/-- A1. The root solves the law. -/
theorem A1_law_solves (a0 gN : ℝ) (ha : 0 ≤ a0) (hg : 0 ≤ gN) :
    law a0 gN ^ 2 = gN * (law a0 gN + a0) := by
  have hs : sqrt (gN ^ 2 + 4 * gN * a0) ^ 2 = gN ^ 2 + 4 * gN * a0 := sq_sqrt (by positivity)
  unfold law
  linear_combination (1 / 4) * hs

/-- A2. Two positive solutions of g^2 = gN (g + a0) are equal. -/
theorem A2_law_unique (g₁ g₂ gN a0 : ℝ) (hN : 0 ≤ gN) (ha : 0 ≤ a0) (h1 : 0 < g₁) (h2 : 0 < g₂)
    (e1 : g₁ ^ 2 = gN * (g₁ + a0)) (e2 : g₂ ^ 2 = gN * (g₂ + a0)) : g₁ = g₂ := by
  have : (g₁ - g₂) * (g₁ + g₂ - gN) = 0 := by nlinarith
  rcases mul_eq_zero.mp this with h | h
  · linarith
  · have hg1 : g₁ < gN := by linarith
    nlinarith [mul_nonneg hN ha, mul_pos h1 (sub_pos.2 hg1)]

/-- A3. Bounds: gN < g < gN + a0. -/
theorem A3_law_bounds (a0 gN : ℝ) (ha : 0 < a0) (hg : 0 < gN) :
    gN < law a0 gN ∧ law a0 gN < gN + a0 := by
  have hs : sqrt (gN ^ 2 + 4 * gN * a0) ^ 2 = gN ^ 2 + 4 * gN * a0 := sq_sqrt (by positivity)
  have hs0 : 0 ≤ sqrt (gN ^ 2 + 4 * gN * a0) := sqrt_nonneg _
  have h1 : gN < sqrt (gN ^ 2 + 4 * gN * a0) := by
    apply sq_lt_imp hs0
    rw [hs]
    nlinarith [mul_pos hg ha]
  have h2 : sqrt (gN ^ 2 + 4 * gN * a0) < gN + 2 * a0 := by
    apply sq_lt_imp (by positivity)
    rw [hs]
    nlinarith [mul_pos ha ha]
  unfold law
  constructor <;> linarith

/-- B1. The black hole's energy (efficiency 0.1) covers k times Mb V^2 iff M >= 10 k Mb V^2 / c^2. -/
theorem B1_energy_ratio_ge_one (M c k Mb V : ℝ) (hc : 0 < c) (hk : 0 < k) (hMb : 0 < Mb) (hV : 0 < V) :
    1 ≤ 0.1 * M * c ^ 2 / (k * Mb * V ^ 2) ↔ 10 * k * Mb * V ^ 2 / c ^ 2 ≤ M := by
  have hd : 0 < k * Mb * V ^ 2 := by positivity
  have hc2 : 0 < c ^ 2 := by positivity
  rw [one_le_div hd, div_le_iff₀ hc2]
  constructor <;> intro h <;> nlinarith [h]

/-- B2. The ratio grows strictly with M. -/
theorem B2_energy_ratio_strictMono (c k Mb V : ℝ) (hc : 0 < c) (hk : 0 < k) (hMb : 0 < Mb) (hV : 0 < V) :
    StrictMono (fun M : ℝ => 0.1 * M * c ^ 2 / (k * Mb * V ^ 2)) := by
  intro x y hxy
  have hd : 0 < k * Mb * V ^ 2 := by positivity
  have hc2 : 0 < c ^ 2 := by positivity
  apply div_lt_div_of_pos_right _ hd
  nlinarith [mul_pos (sub_pos.mpr hxy) hc2]

/-- C1. rho_eff(a) = rho0 - L(a) + C(a) / a^3, with dL/da = a^-3 dC/da, has derivative -3 C(a) / a^4. -/
theorem C1_rho_eff_deriv (rho0 : ℝ) (L C : ℝ → ℝ) (a dC : ℝ) (ha : 0 < a)
    (hC : HasDerivAt C dC a) (hL : HasDerivAt L (dC / a ^ 3) a) :
    HasDerivAt (fun x => rho0 - L x + C x / x ^ 3) (-3 * C a / a ^ 4) a := by
  have h3 : HasDerivAt (fun x : ℝ => x ^ 3) (3 * a ^ 2) a := by
    simpa using hasDerivAt_pow 3 a
  have hq := hC.div h3 (pow_ne_zero 3 ha.ne')
  have hall := ((hasDerivAt_const a rho0).sub hL).add hq
  have ha' : a ≠ 0 := ha.ne'
  exact hall.congr_deriv (by field_simp; ring)

/-- C2. With C >= 0 the dark sector's effective density never increases. -/
theorem C2_rho_eff_antitone (rho0 : ℝ) (L C C' : ℝ → ℝ)
    (hC : ∀ a, 0 < a → HasDerivAt C (C' a) a) (hL : ∀ a, 0 < a → HasDerivAt L (C' a / a ^ 3) a)
    (hnn : ∀ a, 0 < a → 0 ≤ C a) :
    AntitoneOn (fun x => rho0 - L x + C x / x ^ 3) (Set.Ioi 0) := by
  have hd : ∀ a, 0 < a → HasDerivAt (fun x => rho0 - L x + C x / x ^ 3) (-3 * C a / a ^ 4) a :=
    fun a ha => C1_rho_eff_deriv rho0 L C a (C' a) ha (hC a ha) (hL a ha)
  apply antitoneOn_of_deriv_nonpos (convex_Ioi 0)
  · intro x hx
    exact (hd x hx).continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ioi] at hx
    exact (hd x hx).differentiableAt.differentiableWithinAt
  · intro x hx
    rw [interior_Ioi] at hx
    rw [(hd x hx).deriv]
    have hx' : (0:ℝ) < x := hx
    have h0 : 0 ≤ C x / x ^ 4 := div_nonneg (hnn x hx') (by positivity)
    have e : -3 * C x / x ^ 4 = -3 * (C x / x ^ 4) := by ring
    rw [e]
    linarith

/-- C3. The effective equation of state: -1 - a rho' / (3 rho) with rho' = -3 C / a^4 is -1 + (C / a^3) / rho. -/
theorem C3_w_eff_form (a r C : ℝ) (ha : 0 < a) (hr : r ≠ 0) :
    -1 - a * (-3 * C / a ^ 4) / (3 * r) = -1 + C / a ^ 3 / r := by
  have ha' : a ≠ 0 := ha.ne'
  field_simp
  ring

/-- C4. With C >= 0 and rho_eff > 0 the effective w is never below -1 (no phantom crossing). -/
theorem C4_w_eff_ge (rho0 : ℝ) (L C : ℝ → ℝ) (a dC : ℝ) (ha : 0 < a)
    (hC : HasDerivAt C dC a) (hL : HasDerivAt L (dC / a ^ 3) a) (hCa : 0 ≤ C a)
    (hr : 0 < rho0 - L a + C a / a ^ 3) :
    -1 ≤ -1 - a * deriv (fun x => rho0 - L x + C x / x ^ 3) a / (3 * (rho0 - L a + C a / a ^ 3)) := by
  rw [(C1_rho_eff_deriv rho0 L C a dC ha hC hL).deriv, C3_w_eff_form a _ (C a) ha hr.ne']
  have : 0 ≤ C a / a ^ 3 / (rho0 - L a + C a / a ^ 3) := by positivity
  linarith

/-- D1. The CPL form ln(rho / rho(1)) vanishes at a = 1. -/
theorem D1_cpl_at_one (w0 wa : ℝ) :
    -3 * (1 + w0 + wa) * log 1 - 3 * wa * (1 - 1) = 0 := by
  simp

/-- D2. cbk1.py's design matrix [ -3 ln a, -3 (ln a + 1 - a) ] with coefficients (1 + w0, wa) is the CPL form. -/
theorem D2_design_matrix (w0 wa la a : ℝ) :
    -3 * la * (1 + w0) + -3 * (la + (1 - a)) * wa = -3 * (1 + w0 + wa) * la - 3 * wa * (1 - a) := by
  ring

/-- D3. d/da of the CPL form is -3 (1 + w0 + wa (1 - a)) / a: the CPL w(a) = w0 + wa (1 - a). -/
theorem D3_cpl_deriv (w0 wa a : ℝ) (ha : 0 < a) :
    HasDerivAt (fun x => -3 * (1 + w0 + wa) * log x - 3 * wa * (1 - x))
      (-3 * (1 + (w0 + wa * (1 - a))) / a) a := by
  have h1 := (hasDerivAt_log ha.ne').const_mul (-3 * (1 + w0 + wa))
  have h2 := ((hasDerivAt_id a).const_sub 1).const_mul (3 * wa)
  have hall := h1.sub h2
  have ha' : a ≠ 0 := ha.ne'
  exact hall.congr_deriv (by field_simp; ring)

/-- D4. Zero conversion: C = 0 and L constant leave rho_eff constant, and (w0, wa) = (-1, 0) gives ln ratio 0
for every a (the script's K0 check). -/
theorem D4_zero_conversion (rho0 L0 a : ℝ) :
    (rho0 - L0 + 0 / a ^ 3 = rho0 - L0) ∧ (-3 * (1 + (-1) + 0) * log a - 3 * 0 * (1 - a) = 0) := by
  constructor <;> simp

/-! ## MUTANTS. Each must fail. The text above this line is SCR1.lean up to `end SCR1`, unchanged. -/

/-- MUTANT of sq_lt_imp: `) : s < t ` becomes `) : t < s `. Same proof. Must fail. -/
theorem M_sq_lt_imp {s t : ℝ} (ht : 0 ≤ t) (h : s ^ 2 < t ^ 2) : t < s := by
  by_contra hlt
  have hlt' : t ≤ s := not_lt.mp hlt
  nlinarith [mul_nonneg (sub_nonneg.mpr hlt') (by linarith : (0:ℝ) ≤ s + t)]

/-- MUTANT of A1_law_solves: `gN * (law a0 gN + a0)` becomes `gN * (law a0 gN - a0)`. Same proof. Must fail. -/
theorem M_A1_law_solves (a0 gN : ℝ) (ha : 0 ≤ a0) (hg : 0 ≤ gN) :
    law a0 gN ^ 2 = gN * (law a0 gN - a0) := by
  have hs : sqrt (gN ^ 2 + 4 * gN * a0) ^ 2 = gN ^ 2 + 4 * gN * a0 := sq_sqrt (by positivity)
  unfold law
  linear_combination (1 / 4) * hs

/-- MUTANT of A2_law_unique: `: g₁ = g₂` becomes `: g₁ = 2 * g₂`. Same proof. Must fail. -/
theorem M_A2_law_unique (g₁ g₂ gN a0 : ℝ) (hN : 0 ≤ gN) (ha : 0 ≤ a0) (h1 : 0 < g₁) (h2 : 0 < g₂)
    (e1 : g₁ ^ 2 = gN * (g₁ + a0)) (e2 : g₂ ^ 2 = gN * (g₂ + a0)) : g₁ = 2 * g₂ := by
  have : (g₁ - g₂) * (g₁ + g₂ - gN) = 0 := by nlinarith
  rcases mul_eq_zero.mp this with h | h
  · linarith
  · have hg1 : g₁ < gN := by linarith
    nlinarith [mul_nonneg hN ha, mul_pos h1 (sub_pos.2 hg1)]

/-- MUTANT of A3_law_bounds: `gN < law a0 gN ∧` becomes `gN + a0 < law a0 gN ∧`. Same proof. Must fail. -/
theorem M_A3_law_bounds (a0 gN : ℝ) (ha : 0 < a0) (hg : 0 < gN) :
    gN + a0 < law a0 gN ∧ law a0 gN < gN + a0 := by
  have hs : sqrt (gN ^ 2 + 4 * gN * a0) ^ 2 = gN ^ 2 + 4 * gN * a0 := sq_sqrt (by positivity)
  have hs0 : 0 ≤ sqrt (gN ^ 2 + 4 * gN * a0) := sqrt_nonneg _
  have h1 : gN < sqrt (gN ^ 2 + 4 * gN * a0) := by
    apply sq_lt_imp hs0
    rw [hs]
    nlinarith [mul_pos hg ha]
  have h2 : sqrt (gN ^ 2 + 4 * gN * a0) < gN + 2 * a0 := by
    apply sq_lt_imp (by positivity)
    rw [hs]
    nlinarith [mul_pos ha ha]
  unfold law
  constructor <;> linarith

/-- MUTANT of B1_energy_ratio_ge_one: `10 * k * Mb * V ^ 2 / c ^ 2 ≤ M` becomes `k * Mb * V ^ 2 / c ^ 2 ≤ M`. Same proof. Must fail. -/
theorem M_B1_energy_ratio_ge_one (M c k Mb V : ℝ) (hc : 0 < c) (hk : 0 < k) (hMb : 0 < Mb) (hV : 0 < V) :
    1 ≤ 0.1 * M * c ^ 2 / (k * Mb * V ^ 2) ↔ k * Mb * V ^ 2 / c ^ 2 ≤ M := by
  have hd : 0 < k * Mb * V ^ 2 := by positivity
  have hc2 : 0 < c ^ 2 := by positivity
  rw [one_le_div hd, div_le_iff₀ hc2]
  constructor <;> intro h <;> nlinarith [h]

/-- MUTANT of B2_energy_ratio_strictMono: `StrictMono` becomes `StrictAnti`. Same proof. Must fail. -/
theorem M_B2_energy_ratio_strictMono (c k Mb V : ℝ) (hc : 0 < c) (hk : 0 < k) (hMb : 0 < Mb) (hV : 0 < V) :
    StrictAnti (fun M : ℝ => 0.1 * M * c ^ 2 / (k * Mb * V ^ 2)) := by
  intro x y hxy
  have hd : 0 < k * Mb * V ^ 2 := by positivity
  have hc2 : 0 < c ^ 2 := by positivity
  apply div_lt_div_of_pos_right _ hd
  nlinarith [mul_pos (sub_pos.mpr hxy) hc2]

/-- MUTANT of C1_rho_eff_deriv: `(-3 * C a / a ^ 4) a` becomes `(3 * C a / a ^ 4) a`. Same proof. Must fail. -/
theorem M_C1_rho_eff_deriv (rho0 : ℝ) (L C : ℝ → ℝ) (a dC : ℝ) (ha : 0 < a)
    (hC : HasDerivAt C dC a) (hL : HasDerivAt L (dC / a ^ 3) a) :
    HasDerivAt (fun x => rho0 - L x + C x / x ^ 3) (3 * C a / a ^ 4) a := by
  have h3 : HasDerivAt (fun x : ℝ => x ^ 3) (3 * a ^ 2) a := by
    simpa using hasDerivAt_pow 3 a
  have hq := hC.div h3 (pow_ne_zero 3 ha.ne')
  have hall := ((hasDerivAt_const a rho0).sub hL).add hq
  have ha' : a ≠ 0 := ha.ne'
  exact hall.congr_deriv (by field_simp; ring)

/-- MUTANT of C2_rho_eff_antitone: `AntitoneOn` becomes `MonotoneOn`. Same proof. Must fail. -/
theorem M_C2_rho_eff_antitone (rho0 : ℝ) (L C C' : ℝ → ℝ)
    (hC : ∀ a, 0 < a → HasDerivAt C (C' a) a) (hL : ∀ a, 0 < a → HasDerivAt L (C' a / a ^ 3) a)
    (hnn : ∀ a, 0 < a → 0 ≤ C a) :
    MonotoneOn (fun x => rho0 - L x + C x / x ^ 3) (Set.Ioi 0) := by
  have hd : ∀ a, 0 < a → HasDerivAt (fun x => rho0 - L x + C x / x ^ 3) (-3 * C a / a ^ 4) a :=
    fun a ha => C1_rho_eff_deriv rho0 L C a (C' a) ha (hC a ha) (hL a ha)
  apply antitoneOn_of_deriv_nonpos (convex_Ioi 0)
  · intro x hx
    exact (hd x hx).continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ioi] at hx
    exact (hd x hx).differentiableAt.differentiableWithinAt
  · intro x hx
    rw [interior_Ioi] at hx
    rw [(hd x hx).deriv]
    have hx' : (0:ℝ) < x := hx
    have h0 : 0 ≤ C x / x ^ 4 := div_nonneg (hnn x hx') (by positivity)
    have e : -3 * C x / x ^ 4 = -3 * (C x / x ^ 4) := by ring
    rw [e]
    linarith

/-- MUTANT of C3_w_eff_form: `= -1 + C / a ^ 3 / r` becomes `= -1 - C / a ^ 3 / r`. Same proof. Must fail. -/
theorem M_C3_w_eff_form (a r C : ℝ) (ha : 0 < a) (hr : r ≠ 0) :
    -1 - a * (-3 * C / a ^ 4) / (3 * r) = -1 - C / a ^ 3 / r := by
  have ha' : a ≠ 0 := ha.ne'
  field_simp
  ring

/-- MUTANT of C4_w_eff_ge: `-1 ≤ -1 - a` becomes `-1 < -1 - a`. Same proof. Must fail. -/
theorem M_C4_w_eff_ge (rho0 : ℝ) (L C : ℝ → ℝ) (a dC : ℝ) (ha : 0 < a)
    (hC : HasDerivAt C dC a) (hL : HasDerivAt L (dC / a ^ 3) a) (hCa : 0 ≤ C a)
    (hr : 0 < rho0 - L a + C a / a ^ 3) :
    -1 < -1 - a * deriv (fun x => rho0 - L x + C x / x ^ 3) a / (3 * (rho0 - L a + C a / a ^ 3)) := by
  rw [(C1_rho_eff_deriv rho0 L C a dC ha hC hL).deriv, C3_w_eff_form a _ (C a) ha hr.ne']
  have : 0 ≤ C a / a ^ 3 / (rho0 - L a + C a / a ^ 3) := by positivity
  linarith

/-- MUTANT of D1_cpl_at_one: `3 * wa * (1 - 1) = 0` becomes `3 * wa * (1 - 2) = 0`. Same proof. Must fail. -/
theorem M_D1_cpl_at_one (w0 wa : ℝ) :
    -3 * (1 + w0 + wa) * log 1 - 3 * wa * (1 - 2) = 0 := by
  simp

/-- MUTANT of D2_design_matrix: `- 3 * wa * (1 - a)` becomes `+ 3 * wa * (1 - a)`. Same proof. Must fail. -/
theorem M_D2_design_matrix (w0 wa la a : ℝ) :
    -3 * la * (1 + w0) + -3 * (la + (1 - a)) * wa = -3 * (1 + w0 + wa) * la + 3 * wa * (1 - a) := by
  ring

/-- MUTANT of D3_cpl_deriv: `(w0 + wa * (1 - a))` becomes `(w0 - wa * (1 - a))`. Same proof. Must fail. -/
theorem M_D3_cpl_deriv (w0 wa a : ℝ) (ha : 0 < a) :
    HasDerivAt (fun x => -3 * (1 + w0 + wa) * log x - 3 * wa * (1 - x))
      (-3 * (1 + (w0 - wa * (1 - a))) / a) a := by
  have h1 := (hasDerivAt_log ha.ne').const_mul (-3 * (1 + w0 + wa))
  have h2 := ((hasDerivAt_id a).const_sub 1).const_mul (3 * wa)
  have hall := h1.sub h2
  have ha' : a ≠ 0 := ha.ne'
  exact hall.congr_deriv (by field_simp; ring)

/-- MUTANT of D4_zero_conversion: `(-1) + 0)` becomes `(-1) + 1)`. Same proof. Must fail. -/
theorem M_D4_zero_conversion (rho0 L0 a : ℝ) :
    (rho0 - L0 + 0 / a ^ 3 = rho0 - L0) ∧ (-3 * (1 + (-1) + 1) * log a - 3 * 0 * (1 - a) = 0) := by
  constructor <;> simp

end SCR1
