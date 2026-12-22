import WholeSpace

/-! FEX1, frozen statements. Nothing is proved here: every `def ... : Prop` below is a target.
Space is Euclidean three-space with Lebesgue volume. K.Df w = (2 c / a0^2) |w| w / (a0 + |w|), so with 2 c / a0^2 = 1 / (4 pi G) and matter density rho,
the equation div (K.Df g) = rho is the law  div ( |g| g / (a0 + |g|) ) = 4 pi G rho. -/
noncomputable section
open MeasureTheory Metric
open scoped ContDiff
namespace FEX1
open Astra63.Gap (Space gradients Minimizer Adherent)

/-- a test function: smooth with compact support -/
def Test (φ : Space → ℝ) : Prop := ContDiff ℝ ∞ φ ∧ HasCompactSupport φ

/-- u has the weak gradient g, and both are square integrable on every ball -/
structure Potential (u : Space → ℝ) (g : Space → Space) : Prop where
  meas_u : AEStronglyMeasurable u volume
  meas_g : AEStronglyMeasurable g volume
  sq_u : ∀ R : ℝ, IntegrableOn (fun x => u x ^ 2) (ball 0 R) volume
  sq_g : ∀ R : ℝ, IntegrableOn (fun x => ‖g x‖ ^ 2) (ball 0 R) volume
  weak : ∀ ψ, Test ψ → ∀ v : Space, (∫ x, u x * inner ℝ (gradient ψ x) v) = - ∫ x, ψ x * inner ℝ (g x) v

/-- g solves the law's equation with matter density f, tested with every test function; the integrand is integrable -/
def Solves (K : SOB1.Coef) (f : Space → ℝ) (g : Space → Space) : Prop :=
  ∀ φ, Test φ → Integrable (fun x => inner ℝ (K.Df (g x)) (gradient φ x)) volume ∧
    (∫ x, inner ℝ (K.Df (g x)) (gradient φ x)) = - ∫ x, f x * φ x

/-- A1. a source without total mass is the divergence of a continuous vector field of compact support -/
def VectorSource : Prop := ∀ h : Space → ℝ, Continuous h → HasCompactSupport h → (∫ x, h x) = 0 →
  ∃ H : Space → Space, Continuous H ∧ HasCompactSupport H ∧
    ∀ φ, Test φ → (∫ x, inner ℝ (H x) (gradient φ x)) = - ∫ x, h x * φ x

/-- a round field: p points along x and its size solves the law with the Newtonian flux of the mass inside -/
structure Round (K : SOB1.Coef) (f0 : Space → ℝ) (p : Space → Space) : Prop where
  cont : Continuous p
  along : ∀ x, ∃ k : ℝ, 0 ≤ k ∧ p x = k • x
  law : ∀ x, x ≠ 0 → 4 * Real.pi * ‖x‖ ^ 2 * (2 * K.c / K.a0 ^ 2) * (‖p x‖ ^ 2 / (K.a0 + ‖p x‖)) = ∫ y in ball 0 ‖x‖, f0 y

/-- A2. a round smooth lump of any mass M >= 0 has a round field with a potential that solves the equation -/
def RoundReference (K : SOB1.Coef) : Prop := ∀ M : ℝ, 0 ≤ M → ∃ (f0 : Space → ℝ) (u0 : Space → ℝ) (p : Space → Space),
  ContDiff ℝ ∞ f0 ∧ HasCompactSupport f0 ∧ (∀ x, 0 ≤ f0 x) ∧ (∀ x y, ‖x‖ = ‖y‖ → f0 x = f0 y) ∧ (∫ x, f0 x) = M ∧
  Round K f0 p ∧ Potential u0 p ∧ Solves K f0 p

/-- A3. the same for EVERY round smooth lump: a round galaxy's field is exactly the law -/
def RoundGalaxy (K : SOB1.Coef) : Prop := ∀ f0 : Space → ℝ, ContDiff ℝ ∞ f0 → HasCompactSupport f0 → (∀ x, 0 ≤ f0 x) →
  (∀ x y, ‖x‖ = ‖y‖ → f0 x = f0 y) → ∃ (u0 : Space → ℝ) (p : Space → Space), Round K f0 p ∧ Potential u0 p ∧ Solves K f0 p

/-- B. every field in the closure of the test gradients that is square integrable on balls has a potential -/
def HasPotential (K : SOB1.Coef) : Prop := ∀ q : Space → Space, AEStronglyMeasurable q volume → Adherent K volume gradients q →
  (∀ R : ℝ, IntegrableOn (fun x => ‖q x‖ ^ 2) (ball 0 R) volume) → ∃ v, Potential v q

/-- C, the main statement. For every continuous matter density f >= 0 of compact support there is a field g with a potential u on ALL of space that solves
the law's equation. It differs from the field p of a round lump of the same mass by q of finite energy, and q is the only minimiser of the energy. -/
def FieldEverywhere (K : SOB1.Coef) : Prop := ∀ f : Space → ℝ, Continuous f → HasCompactSupport f → (∀ x, 0 ≤ f x) →
  ∃ (u : Space → ℝ) (g : Space → Space) (f0 : Space → ℝ) (p H : Space → Space),
    Potential u g ∧ Solves K f g ∧
    (∫ x, f0 x) = (∫ x, f x) ∧ Round K f0 p ∧ Solves K f0 p ∧
    Minimizer K volume gradients p H (fun x => g x - p x) ∧
    (∀ r, Minimizer K volume gradients p H r → (fun x => g x - p x) =ᵐ[volume] r) ∧
    Integrable (fun x => ‖g x - p x‖ ^ 3 / (K.a0 + ‖g x - p x‖)) volume
end FEX1
