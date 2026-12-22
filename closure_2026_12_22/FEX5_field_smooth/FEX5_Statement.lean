import FEX4_Statement

/-! FEX5, frozen statements: interior smoothness of every weak solution of the law's equation, with NO cited theorem as a premise. Nothing is proved here.
The unknown is not the field g but its flux V = K.Df g. The flux's divergence is the matter density, and the law's stiffness along the field and across it never
differ by more than a factor of two, so the flux is so nearly free of curl that its derivatives thin out faster than the radius around every point.
Matrices: `p i` is the derivative along axis i of a vector field, `p i j` its component j. -/
noncomputable section
open MeasureTheory Metric
open scoped ContDiff
namespace FEX5
open Astra63.Gap (Space)
open FEX1 (Test Potential Solves)

def e (i : Fin 3) : Space := EuclideanSpace.single i (1 : ℝ)
abbrev Mat := Fin 3 → Space
/-- the derivative matrix of a differentiable vector field -/
def jac (V : Space → Space) (x : Space) : Mat := fun i => fderiv ℝ V x (e i)
def hs (p : Mat) : ℝ := ∑ i, ‖p i‖ ^ 2
def tr2 (p : Mat) : ℝ := ∑ i, ∑ j, p i j * p j i
def dv (p : Mat) : ℝ := ∑ i, p i i
/-- the derivative of the vector field in the direction y -/
def along (p : Mat) (y : Space) : Space := ∑ i, y i • p i
/-- the gradient of the component along the frozen vector y -/
def normal (p : Mat) (y : Space) : Space := ∑ i, inner ℝ (p i) y • e i

/-- what a stiffness ratio of at most two gives, at one point -/
structure Good (p : Mat) : Prop where
  low : 4 / 5 * hs p ≤ tr2 p
  high : ∀ y : Space, ‖y‖ ^ 2 * hs p - ‖along p y‖ ^ 2 + ‖normal p y‖ ^ 2 ≤ 2 * ‖y‖ ^ 2 * tr2 p

/-- P is the weak derivative of V on the open set U, both square integrable there -/
structure SobolevOn (U : Set Space) (V : Space → Space) (P : Space → Mat) : Prop where
  memV : MemLp V 2 (volume.restrict U)
  memP : ∀ i, MemLp (fun x => P x i) 2 (volume.restrict U)
  weak : ∀ φ, Test φ → tsupport φ ⊆ U → ∀ i, (∫ x, fderiv ℝ φ x (e i) • V x) = - ∫ x, φ x • P x i

/-- w has the weak gradient G on all of space and both are limits of test functions in mean square -/
structure H1 (w : Space → ℝ) (G : Space → Space) : Prop where
  mem_w : MemLp w 2 volume
  mem_G : MemLp G 2 volume
  approx : ∀ δ : ℝ, 0 < δ → ∃ φ, Test φ ∧ (∫ x, (φ x - w x) ^ 2) < δ ∧ (∫ x, ‖gradient φ x - G x‖ ^ 2) < δ

/-- G solves div (K.Df G + ε G) = F on U -/
def SolvesOn (K : SOB1.Coef) (ε : ℝ) (U : Set Space) (G : Space → Space) (F : Space → ℝ) : Prop :=
  ∀ φ, Test φ → tsupport φ ⊆ U → (∫ x, inner ℝ (K.Df (G x) + ε • G x) (gradient φ x)) = - ∫ x, F x * φ x

/-! geometry, no physics -/

/-- S. on every sphere a function differs from some constant by less, in mean square, than its slope along the sphere allows (best constant 1/2; 289/400 is enough) -/
def SphereGap : Prop := ∀ f : Space → ℝ, ContDiff ℝ ∞ f → ∃ c : ℝ → ℝ, Continuous c ∧
  ∀ q : ℝ → ℝ, Continuous q → (∀ t, 0 ≤ q t) → (∃ ρ, ∀ t, ρ ≤ t → q t = 0) →
    (∫ x : Space, q (‖x‖ ^ 2) * (f x - c ‖x‖) ^ 2) ≤
      289 / 400 * ∫ x : Space, q (‖x‖ ^ 2) * (‖x‖ ^ 2 * ‖gradient f x‖ ^ 2 - inner ℝ x (gradient f x) ^ 2)

/-- F1. a field with a weak derivative on U is approached by smooth fields on every compact part of U -/
def SmoothPair : Prop := ∀ (U : Set Space) (V : Space → Space) (P : Space → Mat), IsOpen U → SobolevOn U V P → ∀ A : Set Space, IsCompact A → A ⊆ U →
  ∀ δ : ℝ, 0 < δ → ∃ V', ContDiff ℝ ∞ V' ∧ (∫ x in A, ‖V' x - V x‖ ^ 2) < δ ∧ ∀ i, (∫ x in A, ‖jac V' x i - P x i‖ ^ 2) < δ

/-- F2. the identity behind everything: tr P^2 - (div V)^2 is a divergence -/
def FluxIdentity : Prop := ∀ (U : Set Space) (V : Space → Space) (P : Space → Mat), IsOpen U → SobolevOn U V P → ∀ χ, Test χ → tsupport χ ⊆ U →
  (∫ x, χ x * (tr2 (P x) - dv (P x) ^ 2)) = ∫ x, (dv (P x) * inner ℝ (gradient χ x) (V x) - inner ℝ (gradient χ x) (along (P x) (V x)))

/-- F3. a field differs from some constant on a ball by at most the radius times its derivative, in mean square, one constant for all balls -/
def BallPoincare : Prop := ∃ C : ℝ, 0 < C ∧ ∀ (U : Set Space) (V : Space → Space) (P : Space → Mat), IsOpen U → SobolevOn U V P → ∀ (z : Space) (r : ℝ), 0 < r →
  closedBall z r ⊆ U → ∃ c : Space, (∫ x in ball z r, ‖V x - c‖ ^ 2) ≤ C * r ^ 2 * ∫ x in ball z r, hs (P x)

/-- F4. the flux through spheres, with any weight that depends on the distance from z only -/
def RadialFluxSmooth : Prop := ∀ V : Space → Space, ContDiff ℝ ∞ V → ∀ (z : Space) (ρ : ℝ) (Ψ : ℝ → ℝ), ContDiff ℝ ∞ Ψ → (∀ t, ρ ^ 2 ≤ t → Ψ t = 0) →
  (∫ x, Ψ (‖x - z‖ ^ 2) * (tr2 (jac V x) - dv (jac V x) ^ 2)) ≤ 17 / 20 * ∫ x, |deriv Ψ (‖x - z‖ ^ 2)| *
    (‖x - z‖ ^ 2 * hs (jac V x) - ‖along (jac V x) (x - z)‖ ^ 2 + ‖normal (jac V x) (x - z) - dv (jac V x) • (x - z)‖ ^ 2)

/-- F5. the same for a field with a weak derivative -/
def RadialFlux : Prop := ∀ (U : Set Space) (V : Space → Space) (P : Space → Mat), IsOpen U → SobolevOn U V P → ∀ (z : Space) (ρ : ℝ) (Ψ : ℝ → ℝ), 0 < ρ →
  closedBall z ρ ⊆ U → ContDiff ℝ ∞ Ψ → (∀ t, ρ ^ 2 ≤ t → Ψ t = 0) →
  (∫ x, Ψ (‖x - z‖ ^ 2) * (tr2 (P x) - dv (P x) ^ 2)) ≤ 17 / 20 * ∫ x, |deriv Ψ (‖x - z‖ ^ 2)| *
    (‖x - z‖ ^ 2 * hs (P x) - ‖along (P x) (x - z)‖ ^ 2 + ‖normal (P x) (x - z) - dv (P x) • (x - z)‖ ^ 2)

/-! the law -/

/-- L1. the algebra of a stiffness m across a direction n and m + τ along it, 0 <= τ <= m, acting on a symmetric matrix -/
def StiffnessAlgebra : Prop := ∀ (s : Mat) (n : Space) (m τ : ℝ), (∀ i j, s i j = s j i) → ‖n‖ = 1 → 0 ≤ τ → τ ≤ m →
  Good fun i => m • s i + (τ * inner ℝ (s i) n) • n

/-- L2. near any solution on a ball there is a solution of the equation with a little extra stiffness ε -/
def Regularised (K : SOB1.Coef) : Prop := ∀ (f u : Space → ℝ) (g : Space → Space), Continuous f → HasCompactSupport f → Potential u g → Solves K f g →
  ∀ R η : ℝ, 0 < R → 0 < η → ∃ (ε : ℝ) (w : Space → ℝ) (G : Space → Space) (F : Space → ℝ), 0 < ε ∧ H1 w G ∧ MemLp F 2 volume ∧ SolvesOn K ε (ball 0 R) G F ∧
    (∫ x in ball (0 : Space) R, ‖K.Df (G x) + ε • G x - K.Df (g x)‖ ^ 2) ≤ η ∧ (∫ x in ball (0 : Space) R, (F x - f x) ^ 2) ≤ η

/-- L3. with extra stiffness the flux has a weak derivative, and it is good almost everywhere -/
def SecondDerivatives (K : SOB1.Coef) : Prop := ∀ (ε R : ℝ) (w : Space → ℝ) (G : Space → Space) (F : Space → ℝ), 0 < ε → H1 w G → MemLp F 2 volume →
  SolvesOn K ε (ball 0 R) G F → ∀ R' : ℝ, 0 < R' → R' < R → ∃ P, SobolevOn (ball 0 R') (fun x => K.Df (G x) + ε • G x) P ∧
    ∀ᵐ x : Space ∂volume, x ∈ ball (0 : Space) R' → Good (P x) ∧ dv (P x) = F x

/-- L4. around every point the flux of a solution settles to a constant, faster than the radius -/
def FluxDecay (K : SOB1.Coef) : Prop := ∀ (f u : Space → ℝ) (g : Space → Space), Continuous f → HasCompactSupport f → Potential u g → Solves K f g →
  ∀ R : ℝ, 0 < R → ∃ C : ℝ, 0 ≤ C ∧ ∀ z ∈ ball (0 : Space) R, ∀ r : ℝ, 0 < r → r ≤ 1 → ∃ c : Space, (∫ x in ball z r, ‖K.Df (g x) - c‖ ^ 2) ≤ C * r ^ (25 / 8 : ℝ)

/-! from decay to a smooth potential -/

/-- C1. a field that settles to constants in this way has a continuous version -/
def ContinuousVersion : Prop := ∀ V : Space → Space, AEStronglyMeasurable V volume → (∀ R : ℝ, IntegrableOn (fun x => ‖V x‖ ^ 2) (ball 0 R) volume) →
  (∀ R : ℝ, 0 < R → ∃ C : ℝ, 0 ≤ C ∧ ∀ z ∈ ball (0 : Space) R, ∀ r : ℝ, 0 < r → r ≤ 1 → ∃ c : Space, (∫ x in ball z r, ‖V x - c‖ ^ 2) ≤ C * r ^ (25 / 8 : ℝ)) →
  ∃ W : Space → Space, Continuous W ∧ W =ᵐ[volume] V

/-- C2. the field can be read back from its flux, continuously -/
def ReadBack (K : SOB1.Coef) : Prop := ∃ B : Space → Space, Continuous B ∧ ∀ w, B (K.Df w) = w

/-- C3. a potential whose field has a continuous version has a C^1 version -/
def ClassicalPotential : Prop := ∀ (u : Space → ℝ) (g g' : Space → Space), Potential u g → Continuous g' → g' =ᵐ[volume] g →
  ∃ φ : Space → ℝ, ContDiff ℝ 1 φ ∧ φ =ᵐ[volume] u ∧ ∀ x, gradient (𝕜 := ℝ) φ x = g' x

/-! THE TARGETS -/

/-- the gap named in FEX4, word for word -/
def Target1 (K : SOB1.Coef) : Prop := FEX4.InteriorC1 K
/-- the classical picture of an isolated body, with no premise -/
def Target2 (K : SOB1.Coef) : Prop := FEX4.OneSmoothField K
end FEX5
