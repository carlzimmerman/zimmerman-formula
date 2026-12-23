import FEX5_Main

/-! FEX6, frozen statements: bodies with edges and jumps, and what every isolated body does far away and to itself. Nothing is proved here; every `def ... : Prop` is a target.
Same setting as FEX1 to FEX5: d = 2 c / a0^2 = 1 / (4 pi G), K.Df w = d |w| w / (a0 + |w|) is the flux, K.Pf its primitive (K.Pf 0 = 0).
g is the gradient of the potential and points outward; the acceleration of a star is -g. -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
namespace FEX6
open Astra63.Gap (Space energy)
open FEX1 (Test Potential Solves)
open FEX2 (Isolated)

/-- matter that may have edges and jumps: measurable, bounded, zero outside some ball. No continuity. -/
def Body (f : Space → ℝ) : Prop := Measurable f ∧ HasCompactSupport f ∧ ∃ m : ℝ, ∀ x, |f x| ≤ m

def d (K : SOB1.Coef) : ℝ := 2 * K.c / K.a0 ^ 2
/-- r g far away: sqrt(G M a0) when d = 1/(4 pi G) -/
def flat (K : SOB1.Coef) (M : ℝ) : ℝ := √(K.a0 * M / (4 * Real.pi * d K))
/-- three times the energy less flux times field; it is >= 0 and dies faster than the energy in weak fields -/
def excess (K : SOB1.Coef) (w : Space) : ℝ := 3 * K.Pf w - inner ℝ (K.Df w) w

/-! the parts -/

/-- A1. a body without total mass is the weak divergence of a square integrable field that is zero outside a ball -/
def BoundedSource : Prop := ∀ h : Space → ℝ, Body h → (∫ x, h x) = 0 → ∃ H : Space → Space, Astra63.Gap.Source volume H ∧ (∃ R : ℝ, ∀ x, R ≤ ‖x‖ → H x = 0) ∧
  ∀ φ, Test φ → (∫ x, inner ℝ (H x) (gradient φ x)) = - ∫ x, h x * φ x

/-- A2. every isolated body has a field -/
def BodyField (K : SOB1.Coef) : Prop := ∀ f : Space → ℝ, Body f → (∀ x, 0 ≤ f x) → ∃ g, Isolated K f g

/-- B1. the flux settles to a constant around every point, with ONE constant C for all laws, bodies, solutions and places -/
def UnitDecay : Prop := ∃ C : ℝ, 0 < C ∧ ∀ (K : SOB1.Coef) (f u : Space → ℝ) (g : Space → Space) (m : ℝ) (z : Space), Body f → Potential u g → Solves K f g →
  (∀ x ∈ ball z 4, |f x| ≤ m) → ∀ r : ℝ, 0 < r → r ≤ 1 → ∃ c : Space,
    (∫ x in ball z r, ‖K.Df (g x) - c‖ ^ 2) ≤ C * r ^ (25 / 8 : ℝ) * (m ^ 2 + ∫ x in ball z 4, ‖K.Df (g x)‖ ^ 2)

/-- B2. what such a decay says about a continuous field (analysis only) -/
def Campanato : Prop := ∃ C : ℝ, 0 < C ∧ ∀ (V : Space → Space) (z : Space) (N : ℝ), Continuous V → 0 ≤ N →
  (∀ y ∈ ball z 1, ∀ r : ℝ, 0 < r → r ≤ 1 → ∃ c : Space, (∫ x in ball y r, ‖V x - c‖ ^ 2) ≤ N * r ^ (25 / 8 : ℝ)) →
  ‖V z‖ ^ 2 ≤ C * (N + ∫ x in ball z 1, ‖V x‖ ^ 2) ∧ ∀ x ∈ ball z 1, ∀ y ∈ ball z 1, ‖V x - V y‖ ^ 2 ≤ C * N * ‖x - y‖ ^ (1 / 8 : ℝ)

/-- B3. the flux of every solution on every ball: its size at the centre and how fast it can change, one constant for everything -/
def FluxHolder : Prop := ∃ C : ℝ, 0 < C ∧ ∀ (K : SOB1.Coef) (f u : Space → ℝ) (g : Space → Space) (m : ℝ) (z : Space) (ρ : ℝ), Body f → Potential u g → Continuous g →
  Solves K f g → 0 < ρ → (∀ x ∈ ball z ρ, |f x| ≤ m) →
  ‖K.Df (g z)‖ ^ 2 ≤ C * (ρ ^ 2 * m ^ 2 + (ρ ^ 3)⁻¹ * ∫ x in ball z ρ, ‖K.Df (g x)‖ ^ 2) ∧
  ∀ x ∈ ball z (ρ / 8), ∀ y ∈ ball z (ρ / 8), ‖K.Df (g x) - K.Df (g y)‖ ^ 2 ≤
    C * (‖x - y‖ / ρ) ^ (1 / 8 : ℝ) * (ρ ^ 2 * m ^ 2 + (ρ ^ 3)⁻¹ * ∫ x in ball z ρ, ‖K.Df (g x)‖ ^ 2)

/-- C1. from the mean square to a lower mean (analysis only) -/
def LowMean : Prop := ∀ C : ℝ, 0 < C → ∃ C' : ℝ, 0 < C' ∧ ∀ (V : Space → Space) (z : Space) (ρ : ℝ), Continuous V → 0 < ρ →
  (∀ (y : Space) (s : ℝ), 0 < s → ball y s ⊆ ball z ρ → ‖V y‖ ^ 2 ≤ C * ((s ^ 3)⁻¹ * ∫ x in ball y s, ‖V x‖ ^ 2)) →
  ‖V z‖ ^ (3 / 2 : ℝ) ≤ C' * ((ρ ^ 3)⁻¹ * ∫ x in ball z ρ, ‖V x‖ ^ (3 / 2 : ℝ))

/-- C2. far away the flux is Newton's: M x / (4 pi |x|^3) and nothing else at that order -/
def FluxFar (K : SOB1.Coef) : Prop := ∀ (f : Space → ℝ) (g : Space → Space), Body f → (∀ x, 0 ≤ f x) → Isolated K f g → Continuous g →
  Tendsto (fun x : Space => ‖x‖ ^ 2 • K.Df (g x) - ((∫ y, f y) / (4 * Real.pi)) • (‖x‖⁻¹ • x)) (cocompact Space) (𝓝 0)

/-- D1. the balance of forces inside a solution with a C^1 potential, tested with φ in the fixed direction v -/
def Stress (K : SOB1.Coef) : Prop := ∀ (f u : Space → ℝ) (g : Space → Space), Body f → ContDiff ℝ 1 u → (∀ x, gradient (𝕜 := ℝ) u x = g x) → Continuous g → Solves K f g →
  ∀ (φ : Space → ℝ) (v : Space), Test φ →
    (∫ x, f x * φ x * inner ℝ (g x) v) = (∫ x, K.Pf (g x) * inner ℝ (gradient φ x) v) - ∫ x, inner ℝ (g x) v * inner ℝ (K.Df (g x)) (gradient φ x)

/-! THE TARGETS -/

/-- 1. edges and jumps are allowed: every weak solution on all of space has a C^1 potential whose gradient is the field -/
def Edges (K : SOB1.Coef) : Prop := ∀ (f u : Space → ℝ) (g : Space → Space), Body f → Potential u g → Solves K f g →
  ∃ φ : Space → ℝ, ContDiff ℝ 1 φ ∧ φ =ᵐ[volume] u ∧ (fun x => gradient (𝕜 := ℝ) φ x) =ᵐ[volume] g

/-- 2. an isolated body, edges and jumps allowed, has exactly one continuous field, everywhere the gradient of a C^1 potential; any other field agrees with it up to volume zero -/
def OneFieldEveryBody (K : SOB1.Coef) : Prop := ∀ f : Space → ℝ, Body f → (∀ x, 0 ≤ f x) → ∃ g : Space → Space, Isolated K f g ∧ Continuous g ∧
  (∃ u : Space → ℝ, ContDiff ℝ 1 u ∧ ∀ x, gradient (𝕜 := ℝ) u x = g x) ∧ (∀ g', Isolated K f g' → g' =ᵐ[volume] g) ∧ ∀ g', Isolated K f g' → Continuous g' → g' = g

/-- 3. far from any isolated body r g is sqrt(G M a0), pointing straight out: a flat rotation curve that knows the mass and nothing else about the body -/
def FlatFarAway (K : SOB1.Coef) : Prop := ∀ (f : Space → ℝ) (g : Space → Space), Body f → (∀ x, 0 ≤ f x) → Isolated K f g → Continuous g →
  Tendsto (fun x : Space => ‖x‖ • g x - flat K (∫ y, f y) • (‖x‖⁻¹ • x)) (cocompact Space) (𝓝 0)

/-- 4. no isolated body pushes itself -/
def NoSelfForce (K : SOB1.Coef) : Prop := ∀ (f : Space → ℝ) (g : Space → Space), Body f → (∀ x, 0 ≤ f x) → Isolated K f g → Continuous g → (∫ x, f x • g x) = 0

/-- 5. and none turns itself -/
def NoSelfTorque (K : SOB1.Coef) : Prop := ∀ (f : Space → ℝ) (g : Space → Space), Body f → (∀ x, 0 ≤ f x) → Isolated K f g → Continuous g →
  ∀ i j : Fin 3, (∫ x, f x * (x i * g x j - x j * g x i)) = 0

/-- 6. the virial of an isolated body: two thirds of M sqrt(G M a0), plus something that is never negative -/
def Virial (K : SOB1.Coef) : Prop := ∀ (f : Space → ℝ) (g : Space → Space), Body f → (∀ x, 0 ≤ f x) → Isolated K f g → Continuous g →
  Integrable (fun x => excess K (g x)) volume ∧ (∀ x, 0 ≤ excess K (g x)) ∧
  (∫ x, f x * inner ℝ (g x) x) = 2 / 3 * (∫ y, f y) * flat K (∫ y, f y) + ∫ x, excess K (g x)
end FEX6
