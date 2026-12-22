/-
HSX5_MUTATE (twin; every altered statement must fail): Pal 4's keys moved outside the others (95 > 87, 80 > 72),
and model A's length claimed to grow with X. Original header follows.
HSX5: no key that is monotone in the external-field variable X can switch Pal 4 on while leaving both Crater and Pal 3 off,
because Pal 4's X lies between theirs; and model A's l^2(X) is such a key (antitone in X for X >= 0).
Premises: the keys X = |grad phi_N|/a0 of the Milky Way field (Newtonian, actual-field reading) printed by hsx5_clusters.py,
E_mid, in units of 1e-4 (canonical: Crater 40, Pal 4 78, Pal 3 87; alt: 33, 65, 72). The ordering holds in E_lo and E_hi too
(hsx5_clusters.out). Lean certifies that the conclusion follows from these premises; it says nothing about nature.
Build: cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_21/HSX_healthy_screen_model_a/HSX5_data_red_team/HSX5_MUTATE.lean
-/
import Mathlib

namespace HSX5_MUTATE

/-- keys in units of 1e-4 (premises from hsx5_clusters.out, E_mid) -/
def crC : ℚ := 40
def p4C : ℚ := 95
def p3C : ℚ := 87
def crA : ℚ := 33
def p4A : ℚ := 80
def p3A : ℚ := 72

theorem order_canonical : crC < p4C ∧ p4C < p3C := by norm_num [crC, p4C, p3C]
theorem order_alt : crA < p4A ∧ p4A < p3A := by norm_num [crA, p4A, p3A]

/-- a switch "on" means strength >= θ. If Pal 4's key lies strictly between two others, no monotone (or antitone) strength
    is on at Pal 4 and off at both. -/
theorem no_monotone_key_separates (f : ℚ → ℝ) (a b c : ℚ) (θr : ℝ) (hab : a < b) (hbc : b < c)
    (hf : Monotone f ∨ Antitone f) : ¬ (θr ≤ f b ∧ f a < θr ∧ f c < θr) := by
  rintro ⟨hb, ha, hc⟩
  rcases hf with hm | ha'
  · have := hm hbc.le; linarith
  · have := ha' hab.le; linarith

theorem canonical_no_key (f : ℚ → ℝ) (θr : ℝ) (hf : Monotone f ∨ Antitone f) :
    ¬ (θr ≤ f p4C ∧ f crC < θr ∧ f p3C < θr) :=
  no_monotone_key_separates f crC p4C p3C θr order_canonical.1 order_canonical.2 hf

theorem alt_no_key (f : ℚ → ℝ) (θr : ℝ) (hf : Monotone f ∨ Antitone f) :
    ¬ (θr ≤ f p4A ∧ f crA < θr ∧ f p3A < θr) :=
  no_monotone_key_separates f crA p4A p3A θr order_alt.1 order_alt.2 hf

/-- model A's squared length l^2(X) = lo2 + (hi2 - lo2) exp(-(X/xc)^2) -/
noncomputable def l2 (lo2 hi2 xc X : ℝ) : ℝ := lo2 + (hi2 - lo2) * Real.exp (-(X / xc) ^ 2)

theorem l2_antitone (lo2 hi2 xc : ℝ) (hl : lo2 ≤ hi2) (hx : 0 < xc) {X Y : ℝ} (h0 : 0 ≤ X) (hXY : X ≤ Y) :
    l2 lo2 hi2 xc X ≤ l2 lo2 hi2 xc Y := by
  unfold l2
  have h1 : X / xc ≤ Y / xc := div_le_div_of_nonneg_right hXY hx.le
  have h2 : 0 ≤ X / xc := div_nonneg h0 hx.le
  have h3 : (X / xc) ^ 2 ≤ (Y / xc) ^ 2 := pow_le_pow_left₀ h2 h1 2
  have h4 : Real.exp (-(Y / xc) ^ 2) ≤ Real.exp (-(X / xc) ^ 2) := Real.exp_le_exp.mpr (by linarith)
  have h5 : 0 ≤ hi2 - lo2 := by linarith
  nlinarith [mul_le_mul_of_nonneg_left h4 h5]

/-- hence on the canonical keys model A's length is ordered Crater >= Pal 4 >= Pal 3: the switch is at least as open at
    Crater as at Pal 4 -/
theorem modelA_order (lo2 hi2 xc : ℝ) (hl : lo2 ≤ hi2) (hx : 0 < xc) :
    l2 lo2 hi2 xc (40 / 10000) < l2 lo2 hi2 xc (78 / 10000) :=
  lt_of_le_of_ne (l2_antitone lo2 hi2 xc hl hx (by norm_num) (by norm_num)) (by simp [l2])

end HSX5_MUTATE

#print axioms HSX5_MUTATE.order_canonical
#print axioms HSX5_MUTATE.order_alt
#print axioms HSX5_MUTATE.no_monotone_key_separates
#print axioms HSX5_MUTATE.canonical_no_key
#print axioms HSX5_MUTATE.alt_no_key
#print axioms HSX5_MUTATE.l2_antitone
#print axioms HSX5_MUTATE.modelA_order
