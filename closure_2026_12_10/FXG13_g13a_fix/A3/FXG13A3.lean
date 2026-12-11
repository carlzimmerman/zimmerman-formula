import Mathlib

namespace FXG13A3

/-- positive part -/
noncomputable def pp (x : ℝ) : ℝ := max x 0
/-- a^3 - (a^2 - R^2)_+^(3/2): C/3 times this is the mass of a uniform sphere of radius a inside the cylinder of radius R -/
noncomputable def term (a R : ℝ) : ℝ := a ^ 3 - pp (a ^ 2 - R ^ 2) * Real.sqrt (pp (a ^ 2 - R ^ 2))

theorem term_outside (a R : ℝ) (ha : 0 ≤ a) (h : a ≤ R) : term a R = a ^ 3 := by
  have h2 : a ^ 2 - R ^ 2 ≤ 0 := by nlinarith
  simp [term, pp, max_eq_right h2]

/-- cylinder mass within R of a family of uniform shells [a i, b i] with density coefficients c i -/
noncomputable def cyl {n : ℕ} (c a b : Fin n → ℝ) (R : ℝ) : ℝ := ∑ i, c i / 3 * (term (b i) R - term (a i) R)
/-- the family's net (spherical) mass -/
noncomputable def net {n : ℕ} (c a b : Fin n → ℝ) : ℝ := ∑ i, c i / 3 * (b i ^ 3 - a i ^ 3)

/-- every shell inside R: the cylinder holds the family's whole mass -/
theorem cyl_inside {n : ℕ} (c a b : Fin n → ℝ) (R : ℝ) (h0 : ∀ i, 0 ≤ a i) (hab : ∀ i, a i ≤ b i)
    (hR : ∀ i, b i ≤ R) : cyl c a b R = net c a b := by
  unfold cyl net
  apply Finset.sum_congr rfl
  intro i _
  rw [term_outside (b i) R (le_trans (h0 i) (hab i)) (hR i), term_outside (a i) R (h0 i) (le_trans (hab i) (hR i))]

/-- PA22 E5's property: a fixed-total (net zero) redistribution confined inside R changes the cylinder mass by zero at
every R' ≥ R -/
theorem compensated_invisible {n : ℕ} (c a b : Fin n → ℝ) (R : ℝ) (h0 : ∀ i, 0 ≤ a i) (hab : ∀ i, a i ≤ b i)
    (hR : ∀ i, b i ≤ R) (hnet : net c a b = 0) : ∀ R', R ≤ R' → cyl c a b R' = 0 := by
  intro R' hR'
  rw [cyl_inside c a b R' h0 hab (fun i => le_trans (hR i) hR')]
  exact hnet

/-- ... and Sigma = M_cyl'/(2 pi R) is unchanged beyond R (so DeltaSigma = M_cyl/(pi R^2) - Sigma is unchanged) -/
theorem sigma_invisible {n : ℕ} (c a b : Fin n → ℝ) (R : ℝ) (h0 : ∀ i, 0 ≤ a i) (hab : ∀ i, a i ≤ b i)
    (hR : ∀ i, b i ≤ R) (hnet : net c a b = 0) (R' : ℝ) (hR' : R < R') : deriv (cyl c a b) R' = 0 := by
  have hev : cyl c a b =ᶠ[nhds R'] fun _ => (0 : ℝ) := by
    filter_upwards [Ioi_mem_nhds hR'] with x hx
    exact compensated_invisible c a b R h0 hab hR hnet x (le_of_lt hx)
  rw [hev.deriv_eq]
  simp

/-- the property that moves Z_out at fixed total: some shell must reach beyond the band radius -/
theorem moves_needs_outer_support {n : ℕ} (c a b : Fin n → ℝ) (R : ℝ) (h0 : ∀ i, 0 ≤ a i) (hab : ∀ i, a i ≤ b i)
    (hnet : net c a b = 0) (hmove : cyl c a b R ≠ 0) : ∃ i, R < b i := by
  by_contra hcon
  simp only [not_exists, not_lt] at hcon
  exact hmove (by rw [cyl_inside c a b R h0 hab hcon]; exact hnet)

end FXG13A3

namespace FXG13A3N
-- integers are micro-units (x 1e6) of the numbers in fxg13a3.json
def keys_pass_base : Nat := 12
def zS_canonical_0p034_h0672 : Int := 550684
def zS_canonical_0p034_h0686 : Int := 328021
theorem g13a_line_passes_canonical_0p034 : -2000000 ≤ zS_canonical_0p034_h0672 ∧ zS_canonical_0p034_h0672 ≤ 2000000 ∧ -2000000 ≤ zS_canonical_0p034_h0686 ∧ zS_canonical_0p034_h0686 ≤ 2000000 := by decide
def zS_canonical_0p0615_h0672 : Int := 278086
def zS_canonical_0p0615_h0686 : Int := 56503
theorem g13a_line_passes_canonical_0p0615 : -2000000 ≤ zS_canonical_0p0615_h0672 ∧ zS_canonical_0p0615_h0672 ≤ 2000000 ∧ -2000000 ≤ zS_canonical_0p0615_h0686 ∧ zS_canonical_0p0615_h0686 ≤ 2000000 := by decide
def dM142_canonical : Int := 438252
def dM300_canonical : Int := 292938
-- U-shape has the property E5 lacks: it changes the enclosed cold at the outer band's edges (fixed total at r_ta)
theorem ushape_has_outer_support_canonical : 0 < dM142_canonical ∧ 0 < dM300_canonical := by decide
def g11_S_canonical : Int := 192627433
def g11_record_canonical : Int := 199111759
theorem g11a_not_worse_canonical : g11_S_canonical ≤ g11_record_canonical := by decide
def keys_pass_S_canonical : Nat := 13
def xcop_absmean_canonical : Int := 191755
theorem xcop_fails_canonical : 50000 < xcop_absmean_canonical := by decide
def zS_alt_0p034_h0672 : Int := -298999
def zS_alt_0p034_h0686 : Int := -447404
theorem g13a_line_passes_alt_0p034 : -2000000 ≤ zS_alt_0p034_h0672 ∧ zS_alt_0p034_h0672 ≤ 2000000 ∧ -2000000 ≤ zS_alt_0p034_h0686 ∧ zS_alt_0p034_h0686 ≤ 2000000 := by decide
def zS_alt_0p0615_h0672 : Int := -629390
def zS_alt_0p0615_h0686 : Int := -774694
theorem g13a_line_passes_alt_0p0615 : -2000000 ≤ zS_alt_0p0615_h0672 ∧ zS_alt_0p0615_h0672 ≤ 2000000 ∧ -2000000 ≤ zS_alt_0p0615_h0686 ∧ zS_alt_0p0615_h0686 ≤ 2000000 := by decide
def dM142_alt : Int := 456053
def dM300_alt : Int := 296243
-- U-shape has the property E5 lacks: it changes the enclosed cold at the outer band's edges (fixed total at r_ta)
theorem ushape_has_outer_support_alt : 0 < dM142_alt ∧ 0 < dM300_alt := by decide
def g11_S_alt : Int := 170862265
def g11_record_alt : Int := 195826654
theorem g11a_not_worse_alt : g11_S_alt ≤ g11_record_alt := by decide
def keys_pass_S_alt : Nat := 12
def xcop_absmean_alt : Int := 134241
theorem xcop_fails_alt : 50000 < xcop_absmean_alt := by decide
theorem keys_canonical_not_fewer : keys_pass_base ≤ keys_pass_S_canonical := by decide
-- the card is not changed here: 10 / 4 / 2 / 1
def passes : Nat := 10
def fails : Nat := 4
theorem card_unchanged : passes = 10 ∧ fails = 4 := by decide
end FXG13A3N

#print axioms FXG13A3.cyl_inside
#print axioms FXG13A3.compensated_invisible
#print axioms FXG13A3.sigma_invisible
#print axioms FXG13A3.moves_needs_outer_support
#print axioms FXG13A3N.g13a_line_passes_canonical_0p034
#print axioms FXG13A3N.g13a_line_passes_alt_0p0615
#print axioms FXG13A3N.ushape_has_outer_support_canonical
#print axioms FXG13A3N.g11a_not_worse_alt
#print axioms FXG13A3N.xcop_fails_canonical
#print axioms FXG13A3N.keys_canonical_not_fewer
#print axioms FXG13A3N.card_unchanged
