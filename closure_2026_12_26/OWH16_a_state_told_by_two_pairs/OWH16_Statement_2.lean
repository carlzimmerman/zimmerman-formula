import OWH16_Statement
/-! OWH16, second set of statements, frozen after a second reader had looked at the proofs of the first set and before any proof of these. They mend what that reader found: gravity waves without matter were left out; that the two and two are pairs was not shown; and the example with a push stood on a shape no slice of space can have.
Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set
open scoped RealInnerProductSpace
namespace OWH16
open OWH15 (Vec Slice Law)

variable {Ω : Type} [MeasurableSpace Ω] {K : ℕ}

/-! ## The two and two are pairs -/

/-- one table against another -/
def meet (A B : Fin 3 → Fin 3 → ℝ) : ℝ := ∑ i, ∑ j, A i j * B i j

/-- **A1. THE TWO AND TWO ARE PAIRS.** For a wave on even space, along q: the free bending does not see what new coordinates make, so it has its product with the shape up to coordinates; and that product loses nothing on either side. With W6: the two free parts of the bending are the momenta of the two free parts of the shape -/
def A1 : Prop := ∀ q : Fin 3 → ℝ, q ≠ 0 → (∀ B ∈ across q, ∀ A ∈ named q, meet B A = 0) ∧ (∀ B ∈ across q, (∀ A : flat3, meet B A = 0) → B = 0) ∧ ∀ A : flat3, (∀ B ∈ across q, meet B A = 0) → A ∈ named q

/-! ## Least volume and one state again, now with the weight of the bending: matter is not needed where there are waves -/

/-- mean of the square of the bending less its even part, k_ij k^ij - k^2/3 -/
noncomputable def Held.stir {S : Shape Ω} {r : Rule} {G : Given S K} (Z : Held S r G) : ℝ := (∫ x, (Z.phi : Ω → ℝ) x ^ 6 * (‖Z.bend x‖ ^ 2 / (Z.phi : Ω → ℝ) x ^ 12) ∂S.vol) / room S Z.phi

/-- the conditions, with the bending's weight beside matter's -/
structure Mild2 {S : Shape Ω} {r : Rule} {G : Given S K} (X : State S r G) (m M y q tau : ℝ) : Prop where
  shallow : 64 * y ^ 2 * q ^ 2 * toll q tau ≤ m ^ 2
  dense : G.be * (M - m) + (6 + 8 * toll q tau) * (r.a * X.nu * y) + 64 * r.a ^ 2 * y ^ 2 * q ^ 2 * toll q tau ^ 2 * X.law.D0 ^ 2 / m < m * (X.mean + 2 * X.stir)

/-- **A2.** W2 with these conditions (so W2 follows from it) -/
def A2 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (K : ℕ) (S : Shape Ω) (r : Rule) (G : Given S K) (X : State S r G) (Z : Held S r G) (m M y q tau : ℝ),
  S.vol ≠ 0 → 0 < m → 0 ≤ y → r.Slow tau → X.Calm m M y → Near X.toHeld Z q → Mild2 X m M y q tau →
  room S X.phi ≤ room S Z.phi ∧ (room S Z.phi = room S X.phi →
    (∀ᵐ x ∂S.vol, (X.phi : Ω → ℝ) x = (Z.phi : Ω → ℝ) x) ∧ (∀ᵐ x ∂S.vol, X.bend x = Z.bend x) ∧ (∀ᵐ x ∂S.vol, X.F x = Z.F x) ∧ ∀ᵐ x ∂S.vol, X.F x ≠ 0 → X.P x = Z.P x)

/-- **A3.** W3 with these conditions (so W3 follows from it) -/
def A3 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (K : ℕ) (S : Shape Ω) (r : Rule) (G : Given S K) (X Z : State S r G) (m M y q tau : ℝ),
  S.vol ≠ 0 → 0 < m → 0 ≤ y → r.Slow tau → X.Calm m M y → Z.Calm m M y → Near X.toHeld Z.toHeld q → Mild2 X m M y q tau → Mild2 Z m M y q tau →
  (∀ᵐ x ∂S.vol, (X.phi : Ω → ℝ) x = (Z.phi : Ω → ℝ) x) ∧ (∀ᵐ x ∂S.vol, X.bend x = Z.bend x) ∧ (∀ᵐ x ∂S.vol, X.F x = Z.F x) ∧ (∀ᵐ x ∂S.vol, X.F x ≠ 0 → X.P x = Z.P x) ∧
  ∀ C1 : ℝ, 0 ≤ C1 → (∀ f : S.Fn, ∫ x, (X.phi : Ω → ℝ) x ^ 6 * (f : Ω → ℝ) x ∂S.vol = 0 → ∫ x, (X.phi : Ω → ℝ) x ^ 6 * (f : Ω → ℝ) x ^ 2 ∂S.vol ≤ C1 ^ 2 * ∫ x, (X.phi : Ω → ℝ) x ^ 2 * ‖S.grad f x‖ ^ 2 ∂S.vol) →
    3 * (r.a * X.nu * C1 ^ 2) < 2 * √r.eps → ∫ x, (X.phi : Ω → ℝ) x ^ 6 * (X.N : Ω → ℝ) x ∂S.vol = ∫ x, (X.phi : Ω → ℝ) x ^ 6 * (Z.N : Ω → ℝ) x ∂S.vol →
      ∀ᵐ x ∂S.vol, (X.N : Ω → ℝ) x = (Z.N : Ω → ℝ) x ∧ S.grad X.Y x = S.grad Z.Y x

/-! ## An example that a slice of space can be -/

/-- the even box of side 1 whose sides are glued, with everything told along its first axis: all smooth functions that fit, their slopes, the strain of a vector field that changes along that axis only, and no curvature -/
structure EvenBox (S : Shape ℝ) : Prop where
  vol : S.vol = volume.restrict (Ioc 0 1)
  fn : ∀ f : ℝ → ℝ, f ∈ S.Fn ↔ ContDiff ℝ 1 f ∧ ∀ x, f (x + 1) = f x
  grad : ∀ (f : S.Fn) (x : ℝ), S.grad f x = deriv (f : ℝ → ℝ) x • EuclideanSpace.single 0 1
  vf : ∀ V : ℝ → Vec, V ∈ S.Vf ↔ ∀ i, ContDiff ℝ 1 (fun x => V x i) ∧ ∀ x, V (x + 1) i = V x i
  strain : ∀ (V : S.Vf) (x : ℝ) (i j : Fin 3), S.strain V x (i, j) =
    (if i = 0 then deriv (fun x => (V : ℝ → Vec) x j) x else 0) + (if j = 0 then deriv (fun x => (V : ℝ → Vec) x i) x else 0) - (if i = j then 2 / 3 * deriv (fun x => (V : ℝ → Vec) x 0) x else 0)
  R : ∀ x, S.R x = 0

/-- **A4. A STATE WITH A PUSH ON AN EVEN BOX.** For every rule and every total charge there is, with some a0 (small enough), a state on the even box of side 1, size 1 everywhere, whose push is not zero, whose bending is free (nothing of it is strained) and nowhere zero, whose calm charge is part of its matter, that meets all conditions of W2, whatever q. (The matter's density along the box and the strength of the bending are chosen so that energy and clock hold) -/
def A4 : Prop := ∀ (r : Rule) (q tau qa : ℝ), r.Slow tau → 1 ≤ q → 0 ≤ qa → ∃ (S : Shape ℝ) (r' : Rule) (G : Given S 1) (X : State S r' G) (y : ℝ), EvenBox S ∧ r'.eps = r.eps ∧ r'.thr = r.thr ∧ G.qa = qa ∧ 0 < G.be ∧
  0 ≤ y ∧ X.Calm 1 1 y ∧ Mild X 1 1 y q tau ∧ (∀ x, (X.phi : ℝ → ℝ) x = 1) ∧ (∀ x, 0 < G.s x ∧ 2 * r'.a * G.s x ≤ G.rho 1 x) ∧ (∀ x, S.strain X.X x = 0 ∧ X.bend x ≠ 0) ∧ ¬ ∀ᵐ x ∂S.vol, X.F x = 0

/-! ## F2 and F3 again, on the even box: to be proved false there too -/

/-- G1. F2 on the even box: the flux is one as well -/
def G1 : Prop := ∀ (S : Shape ℝ) (r : Rule) (G : Given S 1) (X Z : State S r G) (m M y q tau : ℝ), EvenBox S →
  0 < m → 0 ≤ y → r.Slow tau → X.Calm m M y → Z.Calm m M y → Near X.toHeld Z.toHeld q → Mild X m M y q tau → Mild Z m M y q tau → ∀ᵐ x ∂S.vol, X.P x = Z.P x

/-- G2. F3 on the even box: energy, momentum and charge are enough without the clock -/
def G2 : Prop := ∀ (S : Shape ℝ) (r : Rule) (G : Given S 1) (X : State S r G) (Z : Held S r G) (m M y q tau : ℝ), EvenBox S →
  0 < m → 0 ≤ y → r.Slow tau → X.Calm m M y → Near X.toHeld Z q → Mild X m M y q tau → ∀ᵐ x ∂S.vol, (X.phi : ℝ → ℝ) x = (Z.phi : ℝ → ℝ) x

end OWH16
