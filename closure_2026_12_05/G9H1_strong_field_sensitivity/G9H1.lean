/-
G9H1 (closure_2026_12_05/G9H1_strong_field_sensitivity): the final comparisons for hypothesis h1 of gate G9.
Inputs (not certified here; see RESULT.md):
* branch G (free-falling clock: P = 0, Q = 1, lambda = 0) is exactly GR + an inert khronon (g9h1_identity.out,
  sympy, 6/6), so a neutron star or a binary in that branch has sensitivity 0 and alpha-hat1 = alpha-hat2 = 0;
* KA2 (g9h1_ka2.out): the stationary-Lagrangian read-off gives, for the khronometric theory at first order in the
  couplings, sigma = -(alp (alp + 11 lam) / (3 lam)) Omega/m;
* the bounds as web-read by G9P1 (PROVISIONAL): alpha-hat1 in (-0.4 - 3.1, -0.4 + 3.7) e-5 (95 %),
  |alpha-hat2| < 1.6e-9 (95 %).
Branch G's values contain neither a0 nor L*; the canonical and alt theorems carry the same numbers and are kept
separate (footings never pooled). A theorem here certifies arithmetic under its stated inputs only.
kappa = 1/2 and 5.41 FITTED. Adopts nothing.
-/
import Mathlib

/-- The pulsar alpha-hat1 interval (95 %), as rationals. -/
def ah1_lo : ℚ := -4 / 10 ^ 6 - 31 / 10 ^ 6
def ah1_hi : ℚ := -4 / 10 ^ 6 + 37 / 10 ^ 6
/-- The pulsar |alpha-hat2| bound (95 %). -/
def ah2_bd : ℚ := 16 / 10 ^ 10

/-- Branch-G values (from the exact identity): sensitivity 0, alpha-hat1 = alpha-hat2 = 0. -/
def sigmaG : ℚ := 0
def ah1G : ℚ := 0
def ah2G : ℚ := 0

/-- KA2 arithmetic: the code's sigma equals (alpha1 - 2 alpha2 / 3) Omega/m with alpha1 = -4 alp and
alpha2 = (alp / 2)(alp / lam - 1), for every alp and every lam != 0 and every Omega/m. -/
theorem G9H1_KA2_identity (alp lam Om : ℚ) (hl : lam ≠ 0) :
    -(alp * (alp + 11 * lam) / (3 * lam)) * Om = (-4 * alp - 2 / 3 * ((alp / 2) * (alp / lam - 1))) * Om := by
  field_simp
  ring

/-- Canonical footing: branch-G alpha-hat1 strictly inside the pulsar interval, alpha-hat2 below its bound,
with the margins (distance to the nearer edge) 3.3e-5 and 1.6e-9. -/
theorem G9H1_canonical :
    ah1_lo < ah1G ∧ ah1G < ah1_hi ∧ |ah2G| < ah2_bd ∧
    min (ah1G - ah1_lo) (ah1_hi - ah1G) = 33 / 10 ^ 6 ∧ ah2_bd - |ah2G| = 16 / 10 ^ 10 := by
  unfold ah1_lo ah1_hi ah2_bd ah1G ah2G; norm_num

/-- Alt footing: the same comparisons (branch G is a0-free and L*-free). -/
theorem G9H1_alt :
    ah1_lo < ah1G ∧ ah1G < ah1_hi ∧ |ah2G| < ah2_bd ∧
    min (ah1G - ah1_lo) (ah1_hi - ah1G) = 33 / 10 ^ 6 ∧ ah2_bd - |ah2G| = 16 / 10 ^ 10 := by
  unfold ah1_lo ah1_hi ah2_bd ah1G ah2G; norm_num

/-- Branch G gives zero sensitivity; with any finite Foster-type map alpha-hat = alpha + c * sigma the shift
vanishes (here only the arithmetic: c * 0 = 0 for every rational c). -/
theorem G9H1_shift_zero (c : ℚ) : ah1G + c * sigmaG = 0 ∧ ah2G + c * sigmaG = 0 := by
  unfold ah1G ah2G sigmaG; ring_nf; exact ⟨trivial, trivial⟩

/-- Size comparison only (branch H, NOT a computed alpha-hat): the largest branch-H sector fraction at a
neutron star found by the lane, (mu_K R)^2 < 5e-19 (both footings; the P-sector fractions are smaller), is below the
alpha-hat2 bound by more than 1e9. -/
theorem G9H1_branchH_size : (5 : ℚ) / 10 ^ 19 * 10 ^ 9 < ah2_bd := by
  unfold ah2_bd; norm_num

#print axioms G9H1_KA2_identity
#print axioms G9H1_canonical
#print axioms G9H1_alt
#print axioms G9H1_shift_zero
#print axioms G9H1_branchH_size
