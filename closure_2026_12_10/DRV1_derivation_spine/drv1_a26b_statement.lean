import drv1_a26_statement

/-!
# DRV1 A26, second freeze: the area radius is free too. Definitions and statements, no proofs.

Committed alone, before the proofs. The independent reader of A26 found that the sentence frozen first, "the metric can be
no other", is false for Lam > 0: a space whose area radius is the same everywhere (Nariai) is static, round and empty too.
J1 leaves it out because it uses the area radius as a coordinate. Here the radius is a free function R(y) of any
coordinate y that the time symmetry leaves alone, so nothing is left out in that way.

`Stationary`, `WF`, `fS`, `Tc`, `D6`, `MBg`, `low` are the lanes' own definitions; J1 to J3 are in `drv1_a26_statement.lean`.
Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
-/

noncomputable section
namespace DRV1.A26
open BHS1.A5 BHS1.A6 HIL1 FEQ1 OPR2
open scoped ContDiff

/-- The inverse metric of a static, round space-time in the coordinates (T, y, theta, phi). T is the reading of a clock
that runs along with the time symmetry, y any coordinate that the symmetry leaves alone, R(y) the area radius.
G^TT = -1 says that the clock runs at unit rate. v, s and R are free. -/
def gR (v s R : ℝ → ℝ) : Field := fun a b x =>
  ![![-1, v (x 1), 0, 0],
    ![v (x 1), s (x 1), 0, 0],
    ![0, 0, (R (x 1) ^ 2)⁻¹, 0],
    ![0, 0, 0, (R (x 1) ^ 2 * Real.sin (x 2) ^ 2)⁻¹]] a b

/-- J4. If the action is stationary (P = 0, no multiplier) on a connected range of y, one of two things holds. Either R
changes everywhere, and with R as the coordinate the metric is J1's: its G^RR = R'^2 s is f(R) = 1 - 2M/R - Lam R^2/3 for
one constant M, and R'^2 (s + v^2) is one constant E^2 > 0. Or Lam > 0 and R is 1/sqrt(Lam) everywhere. -/
def RadiusFree : Prop :=
  ∀ Lam mu gam K : ℝ, K ≠ 0 → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 → ∀ (I : Set ℝ) (v s R : ℝ → ℝ), IsOpen I →
    IsPreconnected I → I.Nonempty → ContDiffOn ℝ ∞ v I → ContDiffOn ℝ ∞ s I → ContDiffOn ℝ ∞ R I →
      (∀ y ∈ I, 0 < R y ∧ 0 < s y + v y ^ 2) → Stationary Lam mu gam K W F (D6 I) (gR v s R) Tc →
        (∃ E M : ℝ, 0 < E ∧ ∀ y ∈ I, deriv R y ≠ 0 ∧ deriv R y ^ 2 * s y = fS M Lam (R y) ∧
            deriv R y ^ 2 * (s y + v y ^ 2) = E ^ 2) ∨
          (0 < Lam ∧ ∀ y ∈ I, R y = (Real.sqrt Lam)⁻¹)

/-- J5. The first case of J4 is Schwarzschild-de Sitter: off the horizons its line element is
-f dt^2 + dR^2/f + R^2 (dtheta^2 + sin^2 theta dphi^2) with f = f(R), dR = R' dy and dt = (dT - (R' v/f) dR)/E. -/
def RadiusLine : Prop :=
  ∀ (M Lam E : ℝ) (I : Set ℝ) (v s R : ℝ → ℝ), 0 < E → (∀ y ∈ I, 0 < R y ∧ deriv R y ≠ 0 ∧
    deriv R y ^ 2 * s y = fS M Lam (R y) ∧ deriv R y ^ 2 * (s y + v y ^ 2) = E ^ 2) →
      ∀ x ∈ D6 I, fS M Lam (R (x 1)) ≠ 0 → ∀ u : X, ∑ a, ∑ b, low (gR v s R) a b x * u a * u b =
        -fS M Lam (R (x 1)) * ((u 0 - deriv R (x 1) * v (x 1) / fS M Lam (R (x 1)) * (deriv R (x 1) * u 1)) / E) ^ 2 +
          (deriv R (x 1) * u 1) ^ 2 / fS M Lam (R (x 1)) + R (x 1) ^ 2 * (u 2 ^ 2 + Real.sin (x 2) ^ 2 * u 3 ^ 2)

/-- J6. The second case is real: for every Lam > 0 the space of area radius 1/sqrt(Lam), with v = sqrt(Lam) y and
s = 1 - Lam y^2 on the whole line, is a background of the action and stationary. -/
def OtherSpace : Prop :=
  ∀ Lam mu gam K : ℝ, 0 < Lam → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 →
    MBg (D6 Set.univ) (gR (fun y => Real.sqrt Lam * y) (fun y => 1 - Lam * y ^ 2) fun _ => (Real.sqrt Lam)⁻¹) Tc lam0 ∧
      Stationary Lam mu gam K W F (D6 Set.univ)
        (gR (fun y => Real.sqrt Lam * y) (fun y => 1 - Lam * y ^ 2) fun _ => (Real.sqrt Lam)⁻¹) Tc

/-- J7. No clock of this kind has a universal horizon: Q = 1 and u.chi = -1 at every point, whatever v, s and R are. -/
def NoUniversalHorizonAtAll : Prop :=
  ∀ (v s R : ℝ → ℝ) (x : X), FEQ1.Qc (gR v s R) Tc x = 1 ∧ (bj (gR v s R) Tc lam0 x).nl 0 = -1

/-- T3, to be proved FALSE: the sentence frozen first, taken at its word: J4 without its second case. -/
def NoOther : Prop :=
  ∀ Lam mu gam K : ℝ, K ≠ 0 → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 → ∀ (I : Set ℝ) (v s R : ℝ → ℝ), IsOpen I →
    IsPreconnected I → I.Nonempty → ContDiffOn ℝ ∞ v I → ContDiffOn ℝ ∞ s I → ContDiffOn ℝ ∞ R I →
      (∀ y ∈ I, 0 < R y ∧ 0 < s y + v y ^ 2) → Stationary Lam mu gam K W F (D6 I) (gR v s R) Tc →
        ∃ E M : ℝ, 0 < E ∧ ∀ y ∈ I, deriv R y ^ 2 * s y = fS M Lam (R y) ∧ deriv R y ^ 2 * (s y + v y ^ 2) = E ^ 2

end DRV1.A26
end
