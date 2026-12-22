import FEX1_Statement

/-! FEX2, frozen statements: ONE field for one isolated body. Nothing is proved here; every `def ... : Prop` is a target.
Same setting as FEX1: d = 2 c / a0^2 = 1 / (4 pi G), K.Df w = d |w| w / (a0 + |w|). -/
noncomputable section
open MeasureTheory Metric Filter
open scoped ContDiff
namespace FEX2
open Astra63.Gap (Space energy)
open FEX1 (Test Potential Solves Round)

/-- a round lump of smooth matter of total mass M with its field p -/
structure RoundLump (K : SOB1.Coef) (M : ℝ) (f0 : Space → ℝ) (p : Space → Space) : Prop where
  smooth : ContDiff ℝ ∞ f0
  compact : HasCompactSupport f0
  nonneg : ∀ x, 0 ≤ f0 x
  round : ∀ x y, ‖x‖ = ‖y‖ → f0 x = f0 y
  mass : (∫ x, f0 x) = M
  field : Round K f0 p
  solves : Solves K f0 p

/-- g is a field of an isolated body with matter density f: it has a potential, it solves the law's equation on all of space,
and it differs from the field of some round lump of the same mass by a finite energy (nothing else pulls from far away) -/
def Isolated (K : SOB1.Coef) (f : Space → ℝ) (g : Space → Space) : Prop :=
  (∃ u, Potential u g) ∧ Solves K f g ∧ ∃ f0 p, RoundLump K (∫ x, f x) f0 p ∧ Integrable (energy K p (fun x => g x - p x)) volume

/-- the main statement: an isolated body of any shape has a field, and only one (up to a set of volume zero) -/
def OneField (K : SOB1.Coef) : Prop := ∀ f : Space → ℝ, Continuous f → HasCompactSupport f → (∀ x, 0 ≤ f x) →
  ∃ g, Isolated K f g ∧ ∀ g', Isolated K f g' → g' =ᵐ[volume] g

/-- for a round body that one field is the law itself: g^2/(a0 + g) = G M(r)/r^2 at every radius, pointing along the radius -/
def RoundIsLaw (K : SOB1.Coef) : Prop := ∀ f : Space → ℝ, ContDiff ℝ ∞ f → HasCompactSupport f → (∀ x, 0 ≤ f x) →
  (∀ x y, ‖x‖ = ‖y‖ → f x = f y) → ∃ p, Round K f p ∧ ∀ g, Isolated K f g → g =ᵐ[volume] p

/-! the parts -/

def N (a t : ℝ) : ℝ := t ^ 3 / (a + t)

/-- P. an inequality of Poincare's kind for the energy's own growth, with one constant for every ball, every a > 0 and every weight s >= 0 -/
def ModularPoincare : Prop := ∃ C : ℝ, 0 < C ∧ ∀ a s R : ℝ, 0 < a → 0 ≤ s → 0 < R → ∀ φ : Space → ℝ, ContDiff ℝ 1 φ → ∃ m : ℝ,
  (∫ x in ball (0 : Space) R, (N a (|φ x - m| / R) + s * (|φ x - m| / R) ^ 2)) ≤
    C * ∫ x in ball (0 : Space) R, (N a ‖gradient φ x‖ + s * ‖gradient φ x‖ ^ 2)

/-- M. a potential and its field are approached by test functions and their gradients, in mean square on any ball -/
def SmoothApprox : Prop := ∀ (v : Space → ℝ) (w : Space → Space), Potential v w → ∀ R ε : ℝ, 0 < ε → ∃ φ, Test φ ∧
  (∫ x in ball (0 : Space) R, (φ x - v x) ^ 2) < ε ∧ (∫ x in ball (0 : Space) R, ‖gradient φ x - w x‖ ^ 2) < ε

/-- U. two solutions with finite energy against the same background agree, if the background's size far out is s(r), falling, by at most a factor 4 per doubling -/
def UniqueCore (K : SOB1.Coef) : Prop := ∀ (f : Space → ℝ) (g1 g2 p : Space → Space) (s : ℝ → ℝ) (R1 : ℝ), Continuous p → 0 < R1 →
  (∀ r, 0 ≤ s r) → AntitoneOn s (Set.Ici R1) → (∀ r, R1 ≤ r → s r ≤ 4 * s (2 * r)) → (∀ x, R1 ≤ ‖x‖ → ‖p x‖ = s ‖x‖) →
  (∃ u, Potential u g1) → (∃ u, Potential u g2) → Solves K f g1 → Solves K f g2 →
  Integrable (energy K p (fun x => g1 x - p x)) volume → Integrable (energy K p (fun x => g2 x - p x)) volume → g1 =ᵐ[volume] g2
end FEX2
