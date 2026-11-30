/-
NEON08 POST HOC (AMENDMENTS A2) certificate: the algebraic step of bound T2. Not graded.
  t2_step: with L > 0, A^2 <= L B (Cauchy-Schwarz for the integral, a standard fact not certified here),
     A >= c > 0 (the lower bound 2N(u_b - u_K) - I1 on A = int (chi + 2N u')), and B < R (the integrated health line
     with the endpoint terms bounded), c^2 < L R. Its contrapositive is what PH2 uses: c^2 >= L R excludes the lift.
  t2_identity_endpoint: the constant-n total derivative integrates to the endpoint term n u chi + n^2 u u'
     (fundamental theorem of calculus, Mathlib intervalIntegral.integral_eq_sub_of_hasDerivAt).
Cold dark energy is a gravitating field component, never a particle. kappa = 1/2 and 5.41 FITTED. Adopts nothing.
-/
import Mathlib

theorem t2_step (L A B c R : ℝ) (hL : 0 < L) (hcs : A ^ 2 ≤ L * B) (hc : 0 < c) (hA : c ≤ A) (hB : B < R) :
    c ^ 2 < L * R := by
  have h1 : c ^ 2 ≤ A ^ 2 := by nlinarith
  have h2 : L * B < L * R := by nlinarith
  linarith

theorem t2_identity_endpoint (G g : ℝ → ℝ) (a b : ℝ) (hG : ∀ x ∈ Set.uIcc a b, HasDerivAt G (g x) x)
    (hint : IntervalIntegrable g MeasureTheory.volume a b) : ∫ x in a..b, g x = G b - G a :=
  intervalIntegral.integral_eq_sub_of_hasDerivAt hG hint
