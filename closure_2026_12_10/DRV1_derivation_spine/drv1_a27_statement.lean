import drv1_a26_statement

/-!
# DRV1 A27: what light rays do around the hole of row S18, and which clocks it allows. Definitions and statements, no proofs.

A26 left the row open because its sentence on light was false for rays that start close to the hole, and because Lean had
no more than the sign of (dr/ds)^2. Here a light ray is a curve: a null geodesic of the hole's own metric, on all of space
but the centre, in any plane, followed as far as it goes. The metric is the one of which `OPR2.hole_stationary` says that
the action is stationary: `OPR2.cG`, in the coordinates (T, x, y, z), T being the clock's reading. The Christoffel symbols
are those from which `HIL1` builds the action's curvature (`HIL1.GamG`), the lowered metric is `HIL1.low`.

The last part is about round clocks. A26's sentence said that a clock's constant E^2 is above f at every radius the clock
covers, and that the clock falls inward or outward. For Lambda > 0 there is one more: it stands still at the radius where f
is largest, and falls inward on one side of it and outward on the other. J1 of A26 allows it.
Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
-/

noncomputable section
namespace DRV1.A27
open BHS1.A5 BHS1.A6 HIL1 FEQ1 OPR2 DRV1.A26
open Filter Set
open scoped Topology ContDiff

/-! ## Light rays -/

/-- the hole's inverse metric at Lambda = 0, with the clock falling inward (s = 1: its flow is dx/dT = -sqrt(2M/r) x/r). -/
def hole (M : ℝ) : Field := cG 1 M 0

/-- the momentum p_a = g_ab k^b of a tangent k at the place x. -/
def mom (M : ℝ) (x k : X) (a : Fin 4) : ℝ := ∑ b, low (hole M) a b x * k b

/-- the square g_ab k^a k^b of a tangent. -/
def square (M : ℝ) (x k : X) : ℝ := ∑ a, ∑ b, low (hole M) a b x * k a * k b

/-- what the geodesic equation says of dk^a/ds: -Gam^a_bc k^b k^c. -/
def bend (M : ℝ) (x k : X) : X := fun a => -∑ b, ∑ c, GamG (hole M) a b c x * k b * k c

/-- a place and a direction of light: not at the centre, null, and towards the clock's future. -/
def Aim (M : ℝ) (x k : X) : Prop := 0 < rad x ∧ square M x k = 0 ∧ 0 < k 0

/-- a light ray (x, k) on a range J of its affine parameter: a null geodesic that runs to the clock's future. -/
def Ray (M : ℝ) (J : Set ℝ) (x k : ℝ → X) : Prop :=
  ∀ s ∈ J, Aim M (x s) (k s) ∧ HasDerivAt x (k s) s ∧ HasDerivAt k (bend M (x s) (k s)) s

/-- the WHOLE ray with the aim (x0, k0) at parameter 0: a ray on an open connected range J, such that every other ray with
the same aim, on any open connected range, is a part of it. By this definition there is at most one. -/
def Whole (M : ℝ) (J : Set ℝ) (x k : ℝ → X) (x0 k0 : X) : Prop :=
  IsOpen J ∧ IsPreconnected J ∧ (0:ℝ) ∈ J ∧ Ray M J x k ∧ x 0 = x0 ∧ k 0 = k0 ∧
    ∀ (J' : Set ℝ) (x' k' : ℝ → X), IsOpen J' → IsPreconnected J' → (0:ℝ) ∈ J' → Ray M J' x' k' → x' 0 = x0 → k' 0 = k0 →
      J' ⊆ J ∧ ∀ s ∈ J', x' s = x s ∧ k' s = k s

/-! ## Energy, angular momentum, impact parameter -/

/-- the length of the space part (v1, v2, v3) of a vector. -/
def len (v : X) : ℝ := Real.sqrt (v 1 ^ 2 + v 2 ^ 2 + v 3 ^ 2)

/-- the cross product of the space parts (component 0 is 0). -/
def cross (u v : X) : X := ![0, u 2 * v 3 - u 3 * v 2, u 3 * v 1 - u 1 * v 3, u 1 * v 2 - u 2 * v 1]

/-- the energy E = -p_T, conserved because the metric does not depend on T. -/
def energy (M : ℝ) (x k : X) : ℝ := -mom M x k 0

/-- the impact parameter: angular momentum |x cross p| over energy. -/
def impact (M : ℝ) (x k : X) : ℝ := len (cross x (mom M x k)) / energy M x k

/-- the distance at which the straight line through x along k passes the centre. -/
def miss (x k : X) : ℝ := len (cross x k) / len k

/-- moving inward: the radius decreases, x.k < 0. -/
def Inward (x k : X) : Prop := x 1 * k 1 + x 2 * k 2 + x 3 * k 3 < 0

/-- a ray from far away: at parameter 0 it is beyond r = 3M and moves inward. (R1 to R3 show that every such ray has come
in from r = infinity, and a ray that comes in from there is at some moment beyond r = 3M and moving inward.) -/
def FromAfar (M : ℝ) (x0 k0 : X) : Prop := Aim M x0 k0 ∧ 3 * M < rad x0 ∧ Inward x0 k0

/-! ## Statements -/

/-- R0. Every aim has a whole ray, so "the whole ray" is never an empty phrase. -/
def WholeRays : Prop := ∀ (M : ℝ) (x0 k0 : X), 0 < M → Aim M x0 k0 → ∃ J x k, Whole M J x k x0 k0

/-- R1. Below 3 sqrt 3 M the ray falls in: it has come from infinity, its radius decreases all the way, and it ends, at a
finite parameter S, at the centre. -/
def FallsIn : Prop :=
  ∀ (M : ℝ) (x0 k0 : X), 0 < M → FromAfar M x0 k0 → impact M x0 k0 < 3 * Real.sqrt 3 * M →
    ∃ (S : ℝ) (x k : ℝ → X), Whole M (Iio S) x k x0 k0 ∧ StrictAntiOn (fun s => rad (x s)) (Iio S) ∧
      Tendsto (fun s => rad (x s)) atBot atTop ∧ Tendsto (fun s => rad (x s)) (𝓝[<] S) (𝓝 0)

/-- R2. Above 3 sqrt 3 M its radius shrinks to a least value, larger than 3M, and then grows without end. -/
def TurnsRound : Prop :=
  ∀ (M : ℝ) (x0 k0 : X), 0 < M → FromAfar M x0 k0 → 3 * Real.sqrt 3 * M < impact M x0 k0 →
    ∃ (s1 : ℝ) (x k : ℝ → X), Whole M univ x k x0 k0 ∧ 0 < s1 ∧ 3 * M < rad (x s1) ∧
      StrictAntiOn (fun s => rad (x s)) (Iic s1) ∧ StrictMonoOn (fun s => rad (x s)) (Ici s1) ∧
      Tendsto (fun s => rad (x s)) atBot atTop ∧ Tendsto (fun s => rad (x s)) atTop atTop

/-- R3. At exactly 3 sqrt 3 M it comes ever closer to r = 3M, for ever, and never gets there. -/
def WindsDown : Prop :=
  ∀ (M : ℝ) (x0 k0 : X), 0 < M → FromAfar M x0 k0 → impact M x0 k0 = 3 * Real.sqrt 3 * M →
    ∃ x k : ℝ → X, Whole M univ x k x0 k0 ∧ StrictAnti (fun s => rad (x s)) ∧ (∀ s, 3 * M < rad (x s)) ∧
      Tendsto (fun s => rad (x s)) atBot atTop ∧ Tendsto (fun s => rad (x s)) atTop (𝓝 (3 * M))

/-- R4. "Exactly if": the whole ray from far away comes inside the horizon r = 2M if and only if its impact parameter is
below 3 sqrt 3 M. -/
def ExactlyIf : Prop :=
  ∀ (M : ℝ) (x0 k0 : X), 0 < M → FromAfar M x0 k0 →
    ((∃ J x k, Whole M J x k x0 k0 ∧ ∃ s ∈ J, rad (x s) < 2 * M) ↔ impact M x0 k0 < 3 * Real.sqrt 3 * M)

/-- R5. The impact parameter is what its name says: the energy is positive, the ratio stays the same along the ray, and it
is the distance, read off far away, at which the ray would pass the centre if it went straight on. -/
def ImpactMeaning : Prop :=
  ∀ (M : ℝ) (x0 k0 : X), 0 < M → FromAfar M x0 k0 → 0 < energy M x0 k0 ∧ ∀ J x k, Whole M J x k x0 k0 →
    (∀ s ∈ J, energy M (x s) (k s) = energy M x0 k0 ∧ impact M (x s) (k s) = impact M x0 k0) ∧
      Tendsto (fun s => miss (x s) (k s)) atBot (𝓝 (impact M x0 k0))

/-- R6. Close in it is different: a ray that moves inward at r = 3M or nearer falls to the centre, whatever its energy and
angular momentum. -/
def CloseIn : Prop :=
  ∀ (M : ℝ) (x0 k0 : X), 0 < M → Aim M x0 k0 → rad x0 ≤ 3 * M → Inward x0 k0 →
    ∃ (J : Set ℝ) (S : ℝ) (x k : ℝ → X), Whole M J x k x0 k0 ∧ 0 < S ∧ Ico 0 S ⊆ J ∧
      StrictAntiOn (fun s => rad (x s)) (Ico 0 S) ∧ Tendsto (fun s => rad (x s)) (𝓝[<] S) (𝓝 0)

/-- R7. Light can circle in the hole's equator (tangent (kT, 0, 0, kP) with kT and kP not zero, null, no acceleration) at
the radius r exactly if r = 3M and 9 M^2 Lambda < 1. For every Lambda, at the radii of OPR2's spherical chart (f < 1). -/
def Circles : Prop :=
  ∀ s M Lam : ℝ, s ^ 2 = 1 → 0 < M → ∀ x ∈ D6 (BHW1.UW M Lam), Real.cos (x 2) = 0 →
    ((∃ kT kP : ℝ, kT ≠ 0 ∧ kP ≠ 0 ∧ ∑ b, ∑ c, g (vS s M Lam) b c x * ![kT, 0, 0, kP] b * ![kT, 0, 0, kP] c = 0 ∧
        ∀ a, ∑ b, ∑ c, Gam (vS s M Lam) a b c x * ![kT, 0, 0, kP] b * ![kT, 0, 0, kP] c = 0) ↔
      x 1 = 3 * M ∧ 9 * M ^ 2 * Lam < 1)

/-- T4, to be proved FALSE: the clause of A26's second sentence, taken at its word: a ray from outside the hole that moves
inward falls in exactly if its impact parameter is below 3 sqrt 3 M. -/
def OldClause : Prop :=
  ∀ (M : ℝ) (x0 k0 : X), 0 < M → Aim M x0 k0 → 2 * M < rad x0 → Inward x0 k0 →
    ((∃ J x k, Whole M J x k x0 k0 ∧ ∃ s ∈ J, 0 < s ∧ rad (x s) < 2 * M) ↔ impact M x0 k0 < 3 * Real.sqrt 3 * M)

/-! ## Clocks: A26's clause on them, put right -/

/-- the rate dr/dT at which the clock's own flow u^a = -G^ab d_b T crosses the radii (u^T = 1). -/
def rate (v s : ℝ → ℝ) (x : X) : ℝ := -∑ b, gS v s 1 b x * pd b Tc x

/-- C1. On Schwarzschild-de Sitter, on any connected range of radii, exactly those static round clocks of unit rate are
stationary (P = 0, no multiplier) whose flow crosses the radii with (dr/dT)^2 = E^2 - f, for one constant E > 0. (Round:
the clock reads the same all over a sphere. Clocks that are not round are not in `gS`.) -/
def EveryClock : Prop :=
  ∀ Lam mu gam K : ℝ, K ≠ 0 → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 → ∀ (M : ℝ) (I : Set ℝ) (v : ℝ → ℝ), IsOpen I →
    IsPreconnected I → I ⊆ Ioi 0 → ContDiffOn ℝ ∞ v I → (∀ r ∈ I, 0 < fS M Lam r + v r ^ 2) →
      (Stationary Lam mu gam K W F (D6 I) (gS v (fS M Lam)) Tc ↔
        ∃ E : ℝ, 0 < E ∧ ∀ x ∈ D6 I, rate v (fS M Lam) x ^ 2 = E ^ 2 - fS M Lam (x 1))

/-- T5, to be proved FALSE: the clause of A26's second sentence, taken at its word, for round clocks and M > 0: each such
clock has a constant E > 0 with f below E^2 at every radius it covers, and falls inward everywhere or outward everywhere. -/
def OldClocks : Prop :=
  ∀ Lam mu gam K : ℝ, K ≠ 0 → ∀ (W F : ℝ → ℝ) (dF0 : ℝ), WF W F dF0 → ∀ (M : ℝ) (I : Set ℝ) (v : ℝ → ℝ), 0 < M → IsOpen I →
    IsPreconnected I → I ⊆ Ioi 0 → ContDiffOn ℝ ∞ v I → (∀ r ∈ I, 0 < fS M Lam r + v r ^ 2) →
      Stationary Lam mu gam K W F (D6 I) (gS v (fS M Lam)) Tc → ∃ E : ℝ, 0 < E ∧ (∀ r ∈ I, fS M Lam r < E ^ 2) ∧
        ((∀ r ∈ I, v r = Real.sqrt (E ^ 2 - fS M Lam r)) ∨ ∀ r ∈ I, v r = -Real.sqrt (E ^ 2 - fS M Lam r))

end DRV1.A27
end
