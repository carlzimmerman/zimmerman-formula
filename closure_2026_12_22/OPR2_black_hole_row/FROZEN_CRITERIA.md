# OPR2 criteria: what is left of the spine row S18, the static black hole? Statements fixed before any new proof

2026-12-22. Information only: adopts nothing, moves no gate word, edits no gate file and no file of the derivation spine
(DRV1). kappa = 1/2, 5.41 and L* are FITTED. No number of any galaxy or hole enters. The word of row S18 belongs to DRV1;
this lane proposes text only.

## Question

Row S18 is graded OPEN. Its checklist (DRV1 A22) has six items. HIL1, FEQ1, BHW1, QW4_S18_INTEGRATED, QW5_S18_PHI,
QW4_B7 and QW5_B7 each proved parts and were never graded together. Which items are settled, by which Lean statement;
does the row as written need the rest; and can the missing part be proved?

## What was read before this page (not blind)

The row, A9, A14, A22, A23, the seven lanes' reports and Lean statements. Three gaps were seen while reading, before any
proof was tried:

1. **The axis.** Every integrated theorem (BHW1 and QW4 included) lives on the spherical chart with sin(theta) > 0. The
   axis is cut out, so no variation may touch it. A solution called spherical should be shown on whole spheres.
2. **The theory's own W.** Every integrated theorem asks `Continuous W` on the whole line. Action (A)'s own
   W(p) = (a0^2/K)(-p/a0 - ln(1 - p/a0)) blows up at p = a0. If it is not continuous in Lean, those theorems do not
   apply to it as stated (NVA1 used W = x^2 as its witness).
3. **"Is".** The row says the vacuum solution IS this hole. The theorems show that the hole solves; none shows that the
   equations force it. Also, photon sphere, shadow and "no universal horizon" are bare algebra in Lean (`photon_sphere`,
   `ut_ne_zero`), not statements about the metric or its light rays.

## The two readings, fixed now

- **Narrow (the row's own words):** a static, spherical, vacuum configuration with the clock ON Painleve-Gullstrand time,
  Q = 1, A = 0, P = 0, no charge; no universal horizon; photon sphere 3M; Schwarzschild's shadow. The place where this
  configuration exists is r > 0, f < 1.
- **Wide (the checklist):** also the extension with another clock through the bifurcation sphere, the same for Lam > 0,
  r = 0, clocks that are not static, and a hole inside a law zone.

RESULT.md argues both and names the one it finds right. It does not grade the row.

## Frozen statements

The Lean text at the end of this page was written before any proof. The machine was too busy to type-check it before this
commit; a change needed only to make it type-check is listed in DEPARTURES.md. P1 to P10 in words:

- **P1** the field equations of (A) for W, F continuous only near 0. **P2** the theory's own W qualifies, and is not
  continuous on the line.
- **P3, P4** one chart (T, x, y, z) with the axis inside carries the same hole, and for M > 0, Lam >= 0 it is all of space
  but the centre. **P5 (the missing piece)** the total action is stationary there for every smooth compactly supported
  variation of all fields.
- **P6** among smooth static flows on the Painleve clock only v^2 = 2M/r + Lam r^2/3 is stationary.
- **P7** u.chi = -1 everywhere. **P8** a circular light ray exists only at r = 3M. **P9** the shadow edge is 3 sqrt 3 M.
- **P10** the class of variations is not empty, at every point, axis and horizon included.
- **RowS18** is their conjunction. **Twins A, B** (wrong constant in the action; clock at twice the rate) must be proved
  FALSE. **ClockNotForced** is a second target outside the capstone: it says the row's clock is a choice.

## What counts

- **DONE**: Lean accepts `theorem row_S18 : RowS18` with exactly this definition, axioms only propext, Classical.choice,
  Quot.sound, no `sorry`, no added hypothesis; both twins are proved false, and at least one altered file is refused by Lean;
  the graded lanes are compiled again from source.
- **PART DONE**: some of P1 to P10 proved; the others named. **FAILED**: P5 not proved, or found false.
- If a frozen statement is false or badly put, that is said in DEPARTURES.md and the new one is written beside the old.
- A checklist item counts as settled only if the statement was read here, its class of variations holds a non-zero
  element, and its file was compiled here from source with exit code 0.

## What it will not show

That the hole is stable, that nature has it, that (A) has no other static hole, anything at r = 0, or the EHT comparison
(its bounds were quoted from memory in BHS1 and are provisional). A Lean proof is not evidence about nature.

## The Lean text (`OPR2_Statement.lean`)

```lean
import BHW1
import BHS1.Stiff

/-!
# OPR2: the row S18 (static black hole of action (A)) in one place. Definitions and statements, no proofs.

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
In this Mathlib `ContDiff ℝ ⊤` is the analytic level; every class here (`FEQ1.MVar`, `HIL1.Variation`) is at `∞`.
-/

noncomputable section
namespace OPR2
open BHS1.A5 BHS1.A6 HIL1 FEQ1
open scoped ContDiff

/-! ## The one chart with the axis inside: Painleve-Gullstrand in Cartesian space coordinates (T, x, y, z) -/

/-- the radius sqrt(x^2 + y^2 + z^2) of a point (T, x, y, z). -/
def rad (x : X) : ℝ := Real.sqrt (x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2)

/-- the chart: radius r > 0 with f(r) < 1. The axis, the horizons f = 0 and the inside f < 0 are in it. -/
def cU (M Lam : ℝ) : Set X := {x | rad x ∈ BHW1.UW M Lam}

/-- the flow velocity of the falling frame, v(r) x_i / r for i = 1, 2, 3, and 0 for i = 0. -/
def flow (s M Lam : ℝ) (i : Fin 4) (x : X) : ℝ := if i = 0 then 0 else vS s M Lam (rad x) / rad x * x i

/-- the hole's inverse metric: G^TT = -1, G^Ti = N_i, G^ij = delta_ij - N_i N_j. -/
def cG (s M Lam : ℝ) : Field := fun a b x =>
  if a = 0 then (if b = 0 then -1 else flow s M Lam b x)
  else (if b = 0 then flow s M Lam a x else (if a = b then 1 else 0) - flow s M Lam a x * flow s M Lam b x)

/-- the map (T, r, theta, phi) to (T, x, y, z). -/
def toCart (x : X) : X :=
  ![x 0, x 1 * Real.sin (x 2) * Real.cos (x 3), x 1 * Real.sin (x 2) * Real.sin (x 3), x 1 * Real.cos (x 2)]

/-! ## The functions W and F of action (A) -/

/-- what the statements ask of W and F: values at 0 and continuity NEAR 0 only. -/
structure WF (W F : ℝ → ℝ) (dF0 : ℝ) : Prop where
  W0 : W 0 = 0
  dW : HasDerivAt W 0 0
  cW : ∀ᶠ y in nhds 0, ContinuousAt W y
  F0 : F 0 = 0
  dF : HasDerivAt F dF0 0
  cF : ∀ᶠ y in nhds 0, ContinuousAt F y

/-- the record's own W(p) = (a0^2/K)(-p/a0 - ln(1 - p/a0)) (QX17, action (A)). -/
def lawW (a0 K p : ℝ) : ℝ := a0 ^ 2 / K * (-p / a0 - Real.log (1 - p / a0))

/-- the record's raw stiffness F(Pi) = max(Pi, 0)^2/2. -/
def rawF (y : ℝ) : ℝ := max y 0 ^ 2 / 2

/-- stationary: the total action difference of (A) has derivative 0 for EVERY smooth compactly supported variation of
the inverse metric, the clock, P and lambda inside the chart U. -/
def Stationary (Lam mu gam K : ℝ) (W F : ℝ → ℝ) (U : Set X) (Gf : Field) (tau : X → ℝ) : Prop :=
  ∀ (δ : BHS1.A7.Var) (Kc : Set X), MVar U δ Kc → HasDerivAt (dStot Lam mu gam K W F Gf tau lam0 δ) 0 0

/-! ## Statements -/

/-- P1. FEQ1's field equations with W and F asked to be continuous only near 0. -/
def LocalFieldEquations : Prop :=
  ∀ (Lam mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 → ∀ (U : Set X) (Gf : Field) (tau : X → ℝ),
    MBg U Gf tau lam0 → (Stationary Lam mu gam K W F U Gf tau ↔
      ∀ x ∈ U, (∀ m n, EG Lam mu gam K W F Gf tau lam0 m n x = 0) ∧ Etau mu K Gf tau x = 0 ∧
        ∀ c, FEQ1.EP gam dF0 Gf tau lam0 c x = 0)

/-- P2. the law's own W and the raw F qualify; the law's own W is NOT continuous on the line, so the earlier theorems,
which ask `Continuous W`, do not apply to it as stated. -/
def LawQualifies : Prop :=
  ∀ a0 K : ℝ, 0 < a0 → K ≠ 0 → WF (lawW a0 K) rawF 0 ∧ ¬ Continuous (lawW a0 K)

/-- P3. the Cartesian chart carries the hole: a smooth background with a timelike clock, Q = 1, no acceleration, no
charge current; and it is the spherical chart's inverse metric carried over by `toCart`. -/
def CartesianHole : Prop :=
  ∀ s M Lam : ℝ, MBg (cU M Lam) (cG s M Lam) Tc lam0 ∧
    (∀ x ∈ cU M Lam, FEQ1.Qc (cG s M Lam) Tc x = 1 ∧ (∀ m, (bj (cG s M Lam) Tc lam0 x).A m = 0) ∧
      ∀ mu K m, clockCur mu K (cG s M Lam) Tc m x = 0) ∧
    ∀ x ∈ D6 (BHW1.UW M Lam), toCart x ∈ cU M Lam ∧
      ∀ a b, cG s M Lam a b (toCart x) =
        ∑ c, ∑ d, pd c (fun y => toCart y a) x * pd d (fun y => toCart y b) x * giS s M Lam c d x

/-- P4. for M > 0 and Lam >= 0 the chart is all of space but the centre, at all times. -/
def ChartIsAllButCentre : Prop :=
  ∀ M Lam : ℝ, 0 < M → 0 ≤ Lam → cU M Lam = {x | ¬ (x 1 = 0 ∧ x 2 = 0 ∧ x 3 = 0)}

/-- P5. THE MISSING PIECE: stationary on the whole chart, axis, horizons and inside included. -/
def HoleStationary : Prop :=
  ∀ s M Lam mu gam K : ℝ, s ^ 2 = 1 → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 →
    (∀ x ∈ cU M Lam, ∀ m n, EinG (cG s M Lam) Lam m n x = 0) ∧
      Stationary Lam mu gam K W F (cU M Lam) (cG s M Lam) Tc

/-- P6. "IS", the converse: among all smooth static flows v(r) on the Painleve clock, on any connected range of radii,
the action is stationary only for v^2 = 2M/r + Lam r^2/3 with some constant M. -/
def FlowForced : Prop :=
  ∀ Lam mu gam K : ℝ, K ≠ 0 → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 → ∀ (I : Set ℝ) (v : ℝ → ℝ), IsOpen I →
    IsPreconnected I → I ⊆ Set.Ioi 0 → ContDiffOn ℝ ∞ v I →
      (Stationary Lam mu gam K W F (D6 I) (fun a b x => gi v a b x) Tc ↔
        ∃ M, ∀ r ∈ I, v r ^ 2 = 2 * M / r + Lam * r ^ 2 / 3)

/-- P7. no universal horizon: chi = d_T leaves the metric unchanged and u.chi = -1 at every point of the chart. -/
def NoUniversalHorizon : Prop :=
  ∀ s M Lam : ℝ, ∀ x ∈ cU M Lam, (∀ a b, pd 0 (cG s M Lam a b) x = 0) ∧ (bj (cG s M Lam) Tc lam0 x).nl 0 = -1

/-- P8. photon sphere: a light ray circling in the equator (tangent k = (kT, 0, 0, kP), null, no acceleration) exists
at radius r exactly when r = 3M, for every Lam. -/
def PhotonSphere : Prop :=
  ∀ s M Lam : ℝ, s ^ 2 = 1 → ∀ x ∈ D6 (BHW1.UW M Lam), Real.cos (x 2) = 0 → ∀ kT kP : ℝ, kT ≠ 0 →
    ((∑ b, ∑ c, g (vS s M Lam) b c x * ![kT, 0, 0, kP] b * ![kT, 0, 0, kP] c = 0 ∧
        ∀ a, ∑ b, ∑ c, Gam (vS s M Lam) a b c x * ![kT, 0, 0, kP] b * ![kT, 0, 0, kP] c = 0) ↔
      x 1 = 3 * M ∧ x 1 ^ 2 * kP ^ 2 = fS M Lam (x 1) * kT ^ 2)

/-- P9. shadow. (a) an equatorial null ray of energy 1 and angular momentum b has (dr/ds)^2 = 1 - f b^2/r^2, read off
the metric; (b) at Lam = 0 that is positive at every r > 0, so the ray falls in, exactly when b^2 < 27 M^2;
(c) sqrt(27 M^2) = 3 sqrt 3 M, Schwarzschild's. -/
def Shadow : Prop :=
  (∀ s M Lam : ℝ, s ^ 2 = 1 → ∀ x ∈ D6 (BHW1.UW M Lam), Real.cos (x 2) = 0 → ∀ kT kr kP b : ℝ,
    ∑ i, ∑ j, g (vS s M Lam) i j x * ![kT, kr, 0, kP] i * ![kT, kr, 0, kP] j = 0 →
    ∑ j, g (vS s M Lam) 0 j x * ![kT, kr, 0, kP] j = -1 → ∑ j, g (vS s M Lam) 3 j x * ![kT, kr, 0, kP] j = b →
      kr ^ 2 = 1 - fS M Lam (x 1) * b ^ 2 / x 1 ^ 2) ∧
  ∀ M : ℝ, 0 < M → (∀ b : ℝ, (∀ r, 0 < r → 0 < 1 - fS M 0 r * b ^ 2 / r ^ 2) ↔ b ^ 2 < 27 * M ^ 2) ∧
    Real.sqrt (27 * M ^ 2) = 3 * Real.sqrt 3 * M

/-- P10. the class of variations is not empty where it matters: at every point of the chart (a point of the axis on the
horizon is named) there is an admissible variation that is not zero there in the metric, the clock, P and lambda. -/
def ClassNotEmpty : Prop :=
  (∀ M Lam : ℝ, ∀ x ∈ cU M Lam, ∃ (δ : BHS1.A7.Var) (Kc : Set X), MVar (cU M Lam) δ Kc ∧ δ.G 0 0 x ≠ 0 ∧ δ.T x ≠ 0 ∧
      (∀ c, δ.P c x ≠ 0) ∧ δ.lam x ≠ 0) ∧
    (![0, 0, 0, 2] : X) ∈ cU 1 0 ∧ fS 1 0 (rad ![0, 0, 0, 2]) = 0

/-- the row's content in one statement. -/
def RowS18 : Prop :=
  CartesianHole ∧ ChartIsAllButCentre ∧ HoleStationary ∧ FlowForced ∧ LawQualifies ∧ NoUniversalHorizon ∧
    PhotonSphere ∧ Shadow ∧ ClassNotEmpty

/-- altered twin A, to be proved FALSE: the same hole and clock with the wrong cosmological constant in the action. -/
def TwinWrongLambda : Prop :=
  ∀ s M Lam Lam' mu gam K : ℝ, s ^ 2 = 1 → 0 < M → 0 ≤ Lam → K ≠ 0 → Lam' ≠ Lam → ∀ (W F : ℝ → ℝ) (dF0 : ℝ),
    WF W F dF0 → Stationary Lam' mu gam K W F (cU M Lam) (cG s M Lam) Tc

/-- altered twin B, to be proved FALSE: the same hole with the clock running at twice the rate (Q = 2). -/
def TwinDoubleClock : Prop :=
  ∀ s M Lam mu gam K : ℝ, s ^ 2 = 1 → 0 < M → 0 ≤ Lam → K ≠ 0 → mu ≠ 0 → ∀ (W F : ℝ → ℝ) (dF0 : ℝ),
    WF W F dF0 → Stationary Lam mu gam K W F (cU M Lam) (cG s M Lam) (fun x => 2 * x 0)

/-- second target, outside the capstone: the clock is not forced. For M > 0, Lam >= 0 and every E >= 1 there is a
static clock with d_T tau = E on the same hole that is stationary too (on the spherical chart, through the horizon). -/
def ClockNotForced : Prop :=
  ∀ M Lam mu gam K E : ℝ, 0 < M → 0 ≤ Lam → 1 ≤ E → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 →
    ∃ h : ℝ → ℝ, MBg (D6 (BHW1.UW M Lam)) (giS 1 M Lam) (fun x => E * x 0 + h (x 1)) lam0 ∧
      Stationary Lam mu gam K W F (D6 (BHW1.UW M Lam)) (giS 1 M Lam) (fun x => E * x 0 + h (x 1))

end OPR2
end
```
