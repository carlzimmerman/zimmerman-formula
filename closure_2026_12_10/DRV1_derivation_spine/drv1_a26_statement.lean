import OPR2_Statement

/-!
# DRV1 A26: what row S18 still needs. Definitions and statements, no proofs.

Committed alone, before the proofs. Lane OPR2 proved that Schwarzschild-de Sitter with the clock on Painleve-Gullstrand
time is a stationary point of action (A), and that no other flow v(r) on FLAT slices is one. Its own patch names what is
left out: "no free lapse or spatial curvature". Here the metric is free. A static, round space-time with a static clock
of unit rate is written in the clock's own coordinates, and nothing else is assumed about it.

`Stationary`, `WF`, `giS`, `fS`, `Tc`, `D6`, `MBg`, `low`, `pd` are the lanes' own definitions (OPR2, FEQ1, HIL1, BHS1).
Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
-/

noncomputable section
namespace DRV1.A26
open BHS1.A5 BHS1.A6 HIL1 FEQ1 OPR2
open scoped ContDiff

/-- The inverse metric of a static, round space-time in its clock's own coordinates (T, r, theta, phi): T is the clock's
reading and r the area radius. G^TT = -1 says that the clock runs at unit rate; G^Tr = v(r) and G^rr = s(r) are free. -/
def gS (v s : ℝ → ℝ) : Field := fun a b x =>
  ![![-1, v (x 1), 0, 0],
    ![v (x 1), s (x 1), 0, 0],
    ![0, 0, (x 1 ^ 2)⁻¹, 0],
    ![0, 0, 0, (x 1 ^ 2 * Real.sin (x 2) ^ 2)⁻¹]] a b

/-- the member with mass M and clock constant E: s = f and s + v^2 = E^2, with f = 1 - 2M/r - Lam r^2/3. -/
def gE (E M Lam : ℝ) : Field := gS (fun r => Real.sqrt (E ^ 2 - fS M Lam r)) (fS M Lam)

/-- the map (T, r, theta, phi) to (E T + h(r), r, theta, phi): the same space-time read off another static clock. -/
def otherClock (E : ℝ) (h : ℝ → ℝ) (x : X) : X := ![E * x 0 + h (x 1), x 1, x 2, x 3]

/-- J0. The lanes' own family (flat slices, flow v) is the part s = 1 - v^2 of this one. -/
def RowInside : Prop :=
  ∀ v : ℝ → ℝ, gS v (fun r => 1 - v r ^ 2) = fun a b x => gi v a b x

/-- J1. "IS", with the metric free: with P = 0, no multiplier and a static clock of unit rate, the action is stationary
exactly when G^rr = 1 - 2M/r - Lam r^2/3 for some M and s + v^2 is a constant E^2, on any connected range of radii. -/
def MetricForced : Prop :=
  ∀ Lam mu gam K : ℝ, K ≠ 0 → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 → ∀ (I : Set ℝ) (v s : ℝ → ℝ), IsOpen I →
    IsPreconnected I → I ⊆ Set.Ioi 0 → ContDiffOn ℝ ∞ v I → ContDiffOn ℝ ∞ s I → (∀ r ∈ I, 0 < s r + v r ^ 2) →
      (Stationary Lam mu gam K W F (D6 I) (gS v s) Tc ↔
        ∃ E M : ℝ, 0 < E ∧ ∀ r ∈ I, s r = fS M Lam r ∧ s r + v r ^ 2 = E ^ 2)

/-- J2. What J1 finds is Schwarzschild-de Sitter, whatever E is. (a) Off the horizons its line element is
-f dt^2 + dr^2/f + r^2 (dtheta^2 + sin^2 theta dphi^2) with dt = (dT - (v/f) dr)/E. (b) Where f < 1, horizons
included, it is the row's own hole (Painleve-Gullstrand time, branch sigma = +1 or -1) read off the clock E T + h(r). -/
def SameHole : Prop :=
  ∀ (M Lam E : ℝ) (I : Set ℝ) (v s : ℝ → ℝ), 0 < E → IsOpen I → IsPreconnected I → I ⊆ Set.Ioi 0 →
    ContDiffOn ℝ ∞ v I → (∀ r ∈ I, s r = fS M Lam r ∧ s r + v r ^ 2 = E ^ 2) →
      (∀ x ∈ D6 I, fS M Lam (x 1) ≠ 0 → ∀ u : X, ∑ a, ∑ b, low (gS v s) a b x * u a * u b =
        -fS M Lam (x 1) * ((u 0 - v (x 1) / fS M Lam (x 1) * u 1) / E) ^ 2 + u 1 ^ 2 / fS M Lam (x 1) +
          x 1 ^ 2 * (u 2 ^ 2 + Real.sin (x 2) ^ 2 * u 3 ^ 2)) ∧
      ∀ σ : ℝ, σ ^ 2 = 1 → (∀ r ∈ I, fS M Lam r < 1 ∧ 0 ≤ σ * v r) → ∃ h : ℝ → ℝ, ContDiffOn ℝ ∞ h I ∧
        ∀ x ∈ D6 I, ∀ a b, gS v s a b (otherClock E h x) =
          ∑ c, ∑ d, pd c (fun y => otherClock E h y a) x * pd d (fun y => otherClock E h y b) x * giS σ M Lam c d x

/-- J3. The equations do not choose the clock: every constant E > 0 occurs, wherever f < E^2. Each such clock has unit
rate, no acceleration and no charge current, and u.chi = -1 at every point: no universal horizon for any of them. -/
def ClockFree : Prop :=
  ∀ Lam mu gam K M E : ℝ, 0 < E → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 → ∀ I : Set ℝ, IsOpen I →
    (∀ r ∈ I, 0 < r ∧ fS M Lam r < E ^ 2) →
      MBg (D6 I) (gE E M Lam) Tc lam0 ∧ Stationary Lam mu gam K W F (D6 I) (gE E M Lam) Tc ∧
        ∀ x ∈ D6 I, FEQ1.Qc (gE E M Lam) Tc x = 1 ∧ (∀ m, (bj (gE E M Lam) Tc lam0 x).A m = 0) ∧
          (∀ m, clockCur mu K (gE E M Lam) Tc m x = 0) ∧ (∀ a b, pd 0 (gE E M Lam a b) x = 0) ∧
            (bj (gE E M Lam) Tc lam0 x).nl 0 = -1

/-- T1, to be proved FALSE: J1 with the clock forced onto Painleve-Gullstrand time (E = 1). -/
def ClockForced : Prop :=
  ∀ Lam mu gam K : ℝ, K ≠ 0 → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 → ∀ (I : Set ℝ) (v s : ℝ → ℝ), IsOpen I →
    IsPreconnected I → I ⊆ Set.Ioi 0 → ContDiffOn ℝ ∞ v I → ContDiffOn ℝ ∞ s I → (∀ r ∈ I, 0 < s r + v r ^ 2) →
      Stationary Lam mu gam K W F (D6 I) (gS v s) Tc → ∃ M : ℝ, ∀ r ∈ I, s r = fS M Lam r ∧ s r + v r ^ 2 = 1

/-- T2, to be proved FALSE: the hole of another cosmological constant is stationary too. -/
def OtherLambda : Prop :=
  ∀ Lam Lam' mu gam K M E : ℝ, K ≠ 0 → 0 < E → Lam' ≠ Lam → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 → ∀ I : Set ℝ,
    IsOpen I → (∀ r ∈ I, 0 < r ∧ fS M Lam' r < E ^ 2) → Stationary Lam mu gam K W F (D6 I) (gE E M Lam') Tc

end DRV1.A26
end
