import SOB1.Functional
import Mathlib.Analysis.SpecialFunctions.SmoothTransition
import Mathlib.Analysis.Calculus.Gradient.Basic

/-! GRD1, frozen statements. Nothing is proved here: every `def ... : Prop` below is a target or a part.
The lattice is the one of the disc solver (closure_2026_12_10: hlz1_core.Grid with drv1_a10_var.operators), written out face by face, everything divided by 2 pi.
K.Pf w = c f(|w| / a0), f(t) = t^2 - 2 t + 2 log(1 + t); K.Df is its gradient. With c = a0^2 / (8 pi G) the equation div (K.Df G) = rho is the law
div ( |G| G / (a0 + |G|) ) = 4 pi G rho. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1

/-- vectors with d components -/
abbrev Ve (d : ℕ) := EuclideanSpace ℝ (Fin d)
/-- the vector (a, b) in the (R, z) plane -/
def vec (a b : ℝ) : Ve 2 := !₂[a, b]

/-! ## The solver's grid -/

/-- a row of N cells between the faces 0 = f 0 < f 1 < ... < f N = L -/
structure Row (L : ℝ) where
  N : ℕ
  f : ℕ → ℝ
  two : 2 ≤ N
  zero : f 0 = 0
  up : ∀ i < N, f i < f (i + 1)
  last : f N = L

namespace Row
variable {L : ℝ} (r : Row L)
/-- width of cell i -/
def d (i : ℕ) : ℝ := r.f (i + 1) - r.f i
/-- centre of cell i -/
def c (i : ℕ) : ℝ := (r.f i + r.f (i + 1)) / 2
/-- the next centre outward, or the outer wall behind the last cell -/
def next (i : ℕ) : ℝ := if i + 1 < r.N then r.c (i + 1) else L
/-- distance from centre i to the next centre, or to the wall -/
def gap (i : ℕ) : ℝ := r.next i - r.c i
/-- cell i -/
def cell (i : ℕ) : Set ℝ := Ioo (r.f i) (r.f (i + 1))
/-- the stretch between centre i and the next centre (or the wall): it holds face i + 1 -/
def dual (i : ℕ) : Set ℝ := Ioo (r.c i) (r.next i)
/-- slope across face i + 1; b is the value on the outer wall -/
def slope (u : ℕ → ℝ) (b : ℝ) (i : ℕ) : ℝ := ((if i + 1 < r.N then u (i + 1) else b) - u i) / r.gap i
/-- slope inside cell i from its two neighbours; mirrored at 0, one-sided in the last cell -/
def mid (u : ℕ → ℝ) (i : ℕ) : ℝ :=
  if i = 0 then (u 1 - u 0) / (r.c 1 + r.c 0)
  else if i + 1 < r.N then (u (i + 1) - u (i - 1)) / (r.c (i + 1) - r.c (i - 1))
  else (u i - u (i - 1)) / (r.c i - r.c (i - 1))
/-- where face i + 1 lies between the centres i and i + 1 -/
def wl (i : ℕ) : ℝ := (r.f (i + 1) - r.c i) / (r.c (i + 1) - r.c i)
/-- a cell quantity carried to face i + 1: straight-line interpolation, the last cell's own value at the wall -/
def toFace (u : ℕ → ℝ) (i : ℕ) : ℝ := if i + 1 < r.N then (1 - r.wl i) * u i + r.wl i * u (i + 1) else u i
/-- fine to e: no cell wider than e, and neighbours differ in width by at most the fraction e -/
def Fine (e : ℝ) : Prop := (∀ i < r.N, r.d i ≤ e) ∧ ∀ i, i + 1 < r.N → |r.d (i + 1) - r.d i| ≤ e * r.d i
end Row

/-- rings times layers: a row from the axis to R = X and a row from the plane to z = Z -/
structure Grid (X Z : ℝ) where
  R : Row X
  z : Row Z

namespace Grid
variable {X Z : ℝ} (g : Grid X Z)
def Fine (e : ℝ) : Prop := g.R.Fine e ∧ g.z.Fine e
/-- integral of R dR over ring i -/
def ring (i : ℕ) : ℝ := (g.R.f (i + 1) ^ 2 - g.R.f i ^ 2) / 2
/-- the field vector on the R-face outside cell (i, j); b carries the wall values -/
def faceR (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ) (i j : ℕ) : Ve 2 :=
  vec (g.R.slope (fun k => v k j) (b (X, g.z.c j)) i) (g.R.toFace (fun k => g.z.mid (v k) j) i)
/-- the field vector on the z-face above cell (i, j) -/
def facez (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ) (i j : ℕ) : Ve 2 :=
  vec (g.z.toFace (fun k => g.R.mid (fun l => v l k) i) j) (g.z.slope (v i) (b (g.R.c i, Z)) j)
/-- the field vector on the plane z = 0 under cell (i, 0): no slope across -/
def plane (v : ℕ → ℕ → ℝ) (i : ℕ) : Ve 2 := vec (g.R.mid (fun l => v l 0) i) 0
/-- the solver's energy of the state v (cell values), M the cell masses, each face with half of its volume -/
def energy (K : SOB1.Coef) (b : ℝ × ℝ → ℝ) (M v : ℕ → ℕ → ℝ) : ℝ :=
  (∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.R.f (i + 1) * g.z.d j * g.R.gap i / 2 * K.Pf (g.faceR b v i j))
  + (∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.gap j / 2 * K.Pf (g.facez b v i j))
  + (∑ i ∈ Finset.range g.R.N, g.ring i * g.z.c 0 / 2 * K.Pf (g.plane v i))
  + ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, M i j * v i j
end Grid

/-- a step function: the value g i j on the block A i x B j -/
def step {F : Type} [AddCommMonoid F] (N M : ℕ) (A B : ℕ → Set ℝ) (g : ℕ → ℕ → F) (p : ℝ × ℝ) : F :=
  ∑ i ∈ Finset.range N, ∑ j ∈ Finset.range M, (A i ×ˢ B j).indicator (fun _ => g i j) p

namespace Grid
variable {X Z : ℝ} (g : Grid X Z)
/-- the lattice potential as a function -/
def pot (v : ℕ → ℕ → ℝ) : ℝ × ℝ → ℝ := step g.R.N g.z.N g.R.cell g.z.cell v
/-- the lattice field on the R-faces as a function -/
def fieldR (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ) : ℝ × ℝ → Ve 2 := step g.R.N g.z.N g.R.dual g.z.cell (g.faceR b v)
/-- the lattice field on the z-faces (and on the plane) as a function -/
def fieldz (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ) : ℝ × ℝ → Ve 2 := fun p =>
  step g.R.N g.z.N g.R.cell g.z.dual (g.facez b v) p + step g.R.N 1 g.R.cell (fun _ => Ioo 0 (g.z.c 0)) (fun i _ => g.plane v i) p
end Grid

/-! ## The equation on the cylinder, in (R, z) -/

/-- R dR on (0, X) -/
def muR (X : ℝ) : Measure ℝ := (volume.restrict (Ioo 0 X)).withDensity fun R => ENNReal.ofReal R
/-- R dR dz on (0, X) x (0, Z): space, divided by 2 pi -/
def mu (X Z : ℝ) : Measure (ℝ × ℝ) := (muR X).prod (volume.restrict (Ioo 0 Z))
/-- (d/dR, d/dz) -/
def grad (φ : ℝ × ℝ → ℝ) (p : ℝ × ℝ) : Ve 2 := vec (fderiv ℝ φ p (1, 0)) (fderiv ℝ φ p (0, 1))
/-- a C^1 function that vanishes near the outer walls; nothing is asked at the axis or on the plane -/
def Test (X Z : ℝ) (φ : ℝ × ℝ → ℝ) : Prop := ContDiff ℝ 1 φ ∧ ∃ δ > 0, ∀ p : ℝ × ℝ, X - δ ≤ p.1 ∨ Z - δ ≤ p.2 → φ p = 0
/-- w is a potential with the wall values of b, and G is its gradient: mean-square limits of b + test functions and of their gradients -/
def Potential (X Z : ℝ) (b w : ℝ × ℝ → ℝ) (G : ℝ × ℝ → Ve 2) : Prop :=
  MemLp w 2 (mu X Z) ∧ MemLp G 2 (mu X Z) ∧ ∀ ε > 0, ∃ φ, Test X Z φ ∧
    eLpNorm (fun p => w p - (b p + φ p)) 2 (mu X Z) ≤ ENNReal.ofReal ε ∧
    eLpNorm (fun p => G p - (grad b p + grad φ p)) 2 (mu X Z) ≤ ENNReal.ofReal ε
/-- the energy of the law (AQUAL) with matter density rho -/
def aqual (K : SOB1.Coef) (X Z : ℝ) (ρ w : ℝ × ℝ → ℝ) (G : ℝ × ℝ → Ve 2) : ℝ :=
  (∫ p, K.Pf (G p) ∂mu X Z) + ∫ p, ρ p * w p ∂mu X Z
/-- the cell masses are right to e times the cell's volume -/
def Grid.Mass {X Z : ℝ} (g : Grid X Z) (ρ : ℝ × ℝ → ℝ) (M : ℕ → ℕ → ℝ) (e : ℝ) : Prop :=
  ∀ i < g.R.N, ∀ j < g.z.N, |M i j - ∫ p in g.R.cell i ×ˢ g.z.cell j, ρ p ∂mu X Z| ≤ e * (g.ring i * g.z.d j)

/-- TARGET 1. For every matter density and all wall values there is exactly one solution (w, G) of the law's equation in the cylinder, and the solver's grid goes to it:
however the grid is refined, the lattice has exactly one state of least energy, and every state within e of the least energy has its energy, its potential and both of its
face fields within eps of the law's. -/
def SolverGoesToLaw (K : SOB1.Coef) : Prop :=
  ∀ X Z : ℝ, 0 < X → 0 < Z → ∀ ρ : ℝ × ℝ → ℝ, Continuous ρ → ∀ b : ℝ × ℝ → ℝ, ContDiff ℝ 1 b →
  ∃ (w : ℝ × ℝ → ℝ) (G : ℝ × ℝ → Ve 2), Potential X Z b w G ∧
    (∀ w' G', Potential X Z b w' G' → aqual K X Z ρ w G ≤ aqual K X Z ρ w' G') ∧
    (∀ w' G', Potential X Z b w' G' → aqual K X Z ρ w' G' ≤ aqual K X Z ρ w G → w' =ᵐ[mu X Z] w ∧ G' =ᵐ[mu X Z] G) ∧
    (∀ φ, Test X Z φ → Integrable (fun p => inner ℝ (K.Df (G p)) (grad φ p)) (mu X Z) ∧
      (∫ p, inner ℝ (K.Df (G p)) (grad φ p) ∂mu X Z) = - ∫ p, ρ p * φ p ∂mu X Z) ∧
    ∀ ε > 0, ∃ e > 0, ∀ g : Grid X Z, g.Fine e → ∀ M, g.Mass ρ M e →
      (∃ v, ∀ v', g.energy K b M v ≤ g.energy K b M v') ∧
      (∀ v₁ v₂, (∀ v', g.energy K b M v₁ ≤ g.energy K b M v') → (∀ v', g.energy K b M v₂ ≤ g.energy K b M v') →
        ∀ i < g.R.N, ∀ j < g.z.N, v₁ i j = v₂ i j) ∧
      ∀ v, (∀ v', g.energy K b M v ≤ g.energy K b M v' + e) →
        |g.energy K b M v - aqual K X Z ρ w G| ≤ ε ∧
        eLpNorm (fun p => g.pot v p - w p) 2 (mu X Z) ≤ ENNReal.ofReal ε ∧
        eLpNorm (fun p => g.fieldR b v p - G p) 2 (mu X Z) ≤ ENNReal.ofReal ε ∧
        eLpNorm (fun p => g.fieldz b v p - G p) 2 (mu X Z) ≤ ENNReal.ofReal ε

/-- TARGET 1b, Gamma-convergence in mean square, both halves. If lattice potentials go to w while their energies stay at or below c again and again, then w is a potential
of energy at most c; and every potential is reached by lattice states whose energies go to its energy. -/
def GammaToLaw (K : SOB1.Coef) : Prop :=
  ∀ X Z : ℝ, 0 < X → 0 < Z → ∀ ρ : ℝ × ℝ → ℝ, Continuous ρ → ∀ b : ℝ × ℝ → ℝ, ContDiff ℝ 1 b →
  ∀ (g : ℕ → Grid X Z) (M : ℕ → ℕ → ℕ → ℝ) (e : ℕ → ℝ), Tendsto e atTop (𝓝 0) → (∀ n, (g n).Fine (e n)) → (∀ n, (g n).Mass ρ (M n) (e n)) →
    (∀ w, MemLp w 2 (mu X Z) → ∀ v : ℕ → ℕ → ℕ → ℝ, Tendsto (fun n => eLpNorm (fun p => (g n).pot (v n) p - w p) 2 (mu X Z)) atTop (𝓝 0) →
      ∀ c : ℝ, (∃ᶠ n in atTop, (g n).energy K b (M n) (v n) ≤ c) → ∃ G, Potential X Z b w G ∧ aqual K X Z ρ w G ≤ c) ∧
    ∀ w G, Potential X Z b w G → ∃ v : ℕ → ℕ → ℕ → ℝ,
      Tendsto (fun n => eLpNorm (fun p => (g n).pot (v n) p - w p) 2 (mu X Z)) atTop (𝓝 0) ∧
      Tendsto (fun n => (g n).energy K b (M n) (v n)) atTop (𝓝 (aqual K X Z ρ w G))

/-! ## From (R, z) to space -/

abbrev Space := EuclideanSpace ℝ (Fin 3)
/-- (R, |z|) of a point -/
def cyl (x : Space) : ℝ × ℝ := (√(x 0 ^ 2 + x 1 ^ 2), |x 2|)
/-- the field in space of a field in (R, z): outward from the axis, and away from the plane on both sides -/
def lift (G : ℝ × ℝ → Ve 2) (x : Space) : Space :=
  !₂[G (cyl x) 0 * (x 0 / (cyl x).1), G (cyl x) 0 * (x 1 / (cyl x).1), G (cyl x) 1 * (SignType.sign (x 2) : ℝ)]

/-- TARGET 2. The solution of target 1 is a solution in space: in the cylinder R < X, |z| < Z the field `lift G` is the weak gradient of w(R, |z|)
and solves the law's equation there, tested with every C^1 function of compact support in the cylinder. -/
def SolutionInSpace (K : SOB1.Coef) : Prop :=
  ∀ X Z : ℝ, 0 < X → 0 < Z → ∀ ρ : ℝ × ℝ → ℝ, Continuous ρ → ∀ b : ℝ × ℝ → ℝ, ContDiff ℝ 1 b → ∀ w G, Potential X Z b w G →
    (∀ φ, Test X Z φ → (∫ p, inner ℝ (K.Df (G p)) (grad φ p) ∂mu X Z) = - ∫ p, ρ p * φ p ∂mu X Z) →
    ∀ η : Space → ℝ, ContDiff ℝ 1 η → HasCompactSupport η → tsupport η ⊆ {x | √(x 0 ^ 2 + x 1 ^ 2) < X ∧ |x 2| < Z} →
      (Integrable (fun x => inner ℝ (K.Df (lift G x)) (gradient η x)) ∧
        (∫ x, inner ℝ (K.Df (lift G x)) (gradient η x)) = - ∫ x, ρ (cyl x) * η x) ∧
      ∀ u : Space, Integrable (fun x => w (cyl x) * inner ℝ (gradient η x) u) ∧ Integrable (fun x => η x * inner ℝ (lift G x) u) ∧
        (∫ x, w (cyl x) * inner ℝ (gradient η x) u) = - ∫ x, η x * inner ℝ (lift G x) u

/-! ## The cube lattice on the boxes of SOB1, any dimension -/

section Boxes
variable {n : ℕ} (B : SOB1.Box n) (m : ℕ)
/-- the m^d cells -/
def boxCells (n m : ℕ) : Finset (Fin (n + 1) → ℕ) := Fintype.piFinset fun _ => Finset.range m
/-- side i of a cell -/
def side (i : Fin (n + 1)) : ℝ := B.L i / m
/-- cell k -/
def boxCell (k : Fin (n + 1) → ℕ) : Set (SOB1.Pt n) := Set.univ.pi fun i => Ioo (k i * side B m i) ((k i + 1) * side B m i)
/-- the forward slopes from node k -/
def boxDiff (v : (Fin (n + 1) → ℕ) → ℝ) (k : Fin (n + 1) → ℕ) : SOB1.Vec n := WithLp.toLp 2 fun i => (v (k + Pi.single i 1) - v k) / side B m i
/-- node values that vanish on the walls -/
def Walls (m : ℕ) (v : (Fin (n + 1) → ℕ) → ℝ) : Prop := ∀ k, (∃ i, k i = 0 ∨ m ≤ k i) → v k = 0
/-- a step function on the cells -/
def boxStep {F : Type} [AddCommMonoid F] (q : (Fin (n + 1) → ℕ) → F) (x : SOB1.Pt n) : F := ∑ k ∈ boxCells n m, (boxCell B m k).indicator (fun _ => q k) x
/-- the lattice energy: a sum over cells of volume times K.Pf (slopes + offset), plus mass times value (DRV1's `latE` for the cube lattice) -/
def boxEnergy (K : SOB1.Coef) (γ : (Fin (n + 1) → ℕ) → SOB1.Vec n) (ρ : B.L2Q) (v : (Fin (n + 1) → ℕ) → ℝ) : ℝ :=
  (∑ k ∈ boxCells n m, (∏ i, side B m i) * K.Pf (boxDiff B m v k + γ k)) + ∑ k ∈ boxCells n m, (∫ x in boxCell B m k, ρ x ∂B.μ) * v k
end Boxes

/-- TARGET 3. On every box of SOB1, in every dimension, the cube lattice goes to `SOB1.Box.aqual_existsUnique`'s minimiser: energy, potential and field. -/
def BoxLatticeGoesToLaw (K : SOB1.Coef) : Prop :=
  ∀ (n : ℕ) (B : SOB1.Box n) (g : B.Y) (ρ : B.L2Q) (a : SOB1.Box.V n), (∀ a', B.Saq K g ρ a ≤ B.Saq K g ρ a') →
  ∀ ε > 0, ∃ e > 0, ∃ m₀ > 0, ∀ m ≥ m₀, ∀ γ : (Fin (n + 1) → ℕ) → SOB1.Vec n,
    eLpNorm (fun x => boxStep B m γ x - g x) 2 B.μ ≤ ENNReal.ofReal e →
    (∃ v, Walls m v ∧ ∀ v', Walls m v' → boxEnergy B m K γ ρ v ≤ boxEnergy B m K γ ρ v') ∧
    ∀ v, Walls m v → (∀ v', Walls m v' → boxEnergy B m K γ ρ v ≤ boxEnergy B m K γ ρ v' + e) →
      |boxEnergy B m K γ ρ v - B.Saq K g ρ a| ≤ ε ∧
      eLpNorm (fun x => boxStep B m v x - B.U a x) 2 B.μ ≤ ENNReal.ofReal ε ∧
      eLpNorm (fun x => boxStep B m (boxDiff B m v) x - B.Grad a x) 2 B.μ ≤ ENNReal.ofReal ε

/-! ## The parts -/

/-- PART A. Lattices n = 0, 1, 2, ... on a finite measure space: states S, potential P n, field T n s for each family s of faces with share α s, energy En n.
X0 is the closed linear class of pairs (potential, gradient) with zero wall values and (w0, G0) carries the wall values. If the energies are those of the law up to
a vanishing fraction, every pair of the class is reached, weak limits of bounded states stay in the class, and the field controls the potential, then: the law has exactly
one minimiser, it solves the weak equation, states of nearly least energy go to it strongly, and the energies Gamma-converge. -/
def AbstractLimit (K : SOB1.Coef) : Prop :=
  ∀ (Ω : Type) [MeasurableSpace Ω] (μ : Measure Ω) [IsFiniteMeasure μ] (d : ℕ) (σ : Type) [Fintype σ] [Nonempty σ] (α : σ → ℝ), (∀ s, 0 < α s) → ∑ s, α s = 1 →
  ∀ (X0 : Submodule ℝ (Lp ℝ 2 μ × Lp (Ve d) 2 μ)), IsClosed (X0 : Set (Lp ℝ 2 μ × Lp (Ve d) 2 μ)) → (∃ C : ℝ, ∀ x ∈ X0, ‖x.1‖ ≤ C * ‖x.2‖) →
  ∀ (w0 : Lp ℝ 2 μ) (G0 : Lp (Ve d) 2 μ) (ρ : Lp ℝ 2 μ) (S : Type) (P : ℕ → S → Lp ℝ 2 μ) (T : ℕ → σ → S → Lp (Ve d) 2 μ) (En : ℕ → S → ℝ) (ε : ℕ → ℝ),
    Tendsto ε atTop (𝓝 0) →
    (∀ n v, |En n v - ((∑ s, α s * ∫ x, K.Pf (T n s v x) ∂μ) + inner ℝ ρ (P n v))| ≤ ε n * (1 + ‖P n v‖ ^ 2 + ∑ s, ‖T n s v‖ ^ 2)) →
    (∀ x ∈ X0, ∀ δ > 0, ∃ r : ℕ → S, ∀ᶠ n in atTop, ‖P n (r n) - (w0 + x.1)‖ ≤ δ ∧ ∀ s, ‖T n s (r n) - (G0 + x.2)‖ ≤ δ) →
    (∀ 𝒰 : Ultrafilter ℕ, (𝒰 : Filter ℕ) ≤ atTop → ∀ v : ℕ → S, (∃ C : ℝ, ∀ᶠ n in (𝒰 : Filter ℕ), ∀ s, ‖T n s (v n)‖ ≤ C) → ∃ x ∈ X0,
      (∀ y, Tendsto (fun n => inner ℝ y (P n (v n))) 𝒰 (𝓝 (inner ℝ y (w0 + x.1)))) ∧
      ∀ s y, Tendsto (fun n => inner ℝ y (T n s (v n))) 𝒰 (𝓝 (inner ℝ y (G0 + x.2)))) →
    (∃ C : ℝ, ∀ n v v', ‖P n v - P n v'‖ ≤ C * ∑ s, ‖T n s v - T n s v'‖) →
    let A : Lp ℝ 2 μ × Lp (Ve d) 2 μ → ℝ := fun x => (∫ t, K.Pf ((G0 + x.2 : Lp (Ve d) 2 μ) t) ∂μ) + inner ℝ ρ (w0 + x.1)
    ∃ x ∈ X0, (∀ x' ∈ X0, A x ≤ A x') ∧ (∀ x' ∈ X0, A x' ≤ A x → x' = x) ∧
      (∀ y ∈ X0, Integrable (fun t => inner ℝ (K.Df ((G0 + x.2 : Lp (Ve d) 2 μ) t)) (y.2 t)) μ ∧
        (∫ t, inner ℝ (K.Df ((G0 + x.2 : Lp (Ve d) 2 μ) t)) (y.2 t) ∂μ) + inner ℝ ρ y.1 = 0) ∧
      (∀ (v : ℕ → S) (η : ℕ → ℝ), Tendsto η atTop (𝓝 0) → (∀ᶠ n in atTop, ∀ v', En n (v n) ≤ En n v' + η n) →
        Tendsto (fun n => En n (v n)) atTop (𝓝 (A x)) ∧ Tendsto (fun n => P n (v n)) atTop (𝓝 (w0 + x.1)) ∧
        ∀ s, Tendsto (fun n => T n s (v n)) atTop (𝓝 (G0 + x.2))) ∧
      (∀ (w' : Lp ℝ 2 μ) (v : ℕ → S), Tendsto (fun n => P n (v n)) atTop (𝓝 w') → ∀ c : ℝ, (∃ᶠ n in atTop, En n (v n) ≤ c) →
        ∃ x' ∈ X0, w0 + x'.1 = w' ∧ A x' ≤ c) ∧
      ∀ x' ∈ X0, ∃ v : ℕ → S, Tendsto (fun n => P n (v n)) atTop (𝓝 (w0 + x'.1)) ∧
        (∀ s, Tendsto (fun n => T n s (v n)) atTop (𝓝 (G0 + x'.2))) ∧ Tendsto (fun n => En n (v n)) atTop (𝓝 (A x'))

/-- the values of a function at the cell centres -/
def Grid.sample {X Z : ℝ} (g : Grid X Z) (φ : ℝ × ℝ → ℝ) (i j : ℕ) : ℝ := φ (g.R.c i, g.z.c j)

/-- PART D. sampling a C^1 function gives back the function and its gradient, on both families of faces -/
def Sampling : Prop := ∀ X Z : ℝ, 0 < X → 0 < Z → ∀ φ : ℝ × ℝ → ℝ, ContDiff ℝ 1 φ → ∀ ε > 0, ∃ e > 0, ∀ g : Grid X Z, g.Fine e →
  (∫ p, (g.pot (g.sample φ) p - φ p) ^ 2 ∂mu X Z) ≤ ε ∧ (∫ p, ‖g.fieldR φ (g.sample φ) p - grad φ p‖ ^ 2 ∂mu X Z) ≤ ε ∧
  (∫ p, ‖g.fieldz φ (g.sample φ) p - grad φ p‖ ^ 2 ∂mu X Z) ≤ ε

/-- PART P. the field on the z-faces controls the potential -/
def Poincare : Prop := ∀ X Z : ℝ, 0 < X → 0 < Z → ∀ (g : Grid X Z) (b : ℝ × ℝ → ℝ) (v v' : ℕ → ℕ → ℝ),
  (∫ p, (g.pot v p - g.pot v' p) ^ 2 ∂mu X Z) ≤ Z ^ 2 * ∫ p, ‖g.fieldz b v p - g.fieldz b v' p‖ ^ 2 ∂mu X Z

/-- PART W. the solver's energy is the law's energy of the two face fields, half each, up to a fraction of order e -/
def Weights (K : SOB1.Coef) : Prop := ∀ X Z : ℝ, 0 < X → 0 < Z → ∀ ρ : ℝ × ℝ → ℝ, Continuous ρ → ∃ C : ℝ, ∀ e, 0 ≤ e → ∀ g : Grid X Z, g.Fine e →
  ∀ M, g.Mass ρ M e → ∀ (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ),
    |g.energy K b M v - ((∫ p, K.Pf (g.fieldR b v p) ∂mu X Z) / 2 + (∫ p, K.Pf (g.fieldz b v p) ∂mu X Z) / 2 + ∫ p, ρ p * g.pot v p ∂mu X Z)|
      ≤ C * e * (1 + (∫ p, g.pot v p ^ 2 ∂mu X Z) + ∫ p, ‖g.fieldR b v p‖ ^ 2 ∂mu X Z)

/-- PART F. the solver's lattice has exactly one state of least energy -/
def LatticeSolution (K : SOB1.Coef) : Prop := ∀ X Z : ℝ, 0 < X → 0 < Z → ∀ (g : Grid X Z) (b : ℝ × ℝ → ℝ) (M : ℕ → ℕ → ℝ),
  (∃ v, ∀ v', g.energy K b M v ≤ g.energy K b M v') ∧
  ∀ v₁ v₂, (∀ v', g.energy K b M v₁ ≤ g.energy K b M v') → (∀ v', g.energy K b M v₂ ≤ g.energy K b M v') → ∀ i < g.R.N, ∀ j < g.z.N, v₁ i j = v₂ i j

/-- 0 up to a quarter of the way from centre i to the next one, 1 from three quarters on, smooth -/
def Row.ramp {L : ℝ} (r : Row L) (i : ℕ) (s : ℝ) : ℝ := Real.smoothTransition (2 * ((s - r.c i) / r.gap i) - 1 / 2)
/-- a smooth bump on cell i; the bumps add up to one, except near the outer wall, where they vanish -/
def Row.hat {L : ℝ} (r : Row L) (i : ℕ) (s : ℝ) : ℝ := (if i = 0 then 1 else r.ramp (i - 1) s) - r.ramp i s
/-- the smooth function through the lattice values -/
def Grid.smooth {X Z : ℝ} (g : Grid X Z) (v : ℕ → ℕ → ℝ) (p : ℝ × ℝ) : ℝ :=
  ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, v i j * (g.R.hat i p.1 * g.z.hat j p.2)

/-- PART N. the smooth function through a lattice state is a test function, and its size and gradient are bounded by the lattice's (wall values 0) -/
def SmoothState : Prop := ∃ C : ℝ, ∀ X Z : ℝ, 0 < X → 0 < Z → ∀ g : Grid X Z, g.Fine (1 / 2) → ∀ v : ℕ → ℕ → ℝ,
  Test X Z (g.smooth v) ∧ (∫ p, g.smooth v p ^ 2 ∂mu X Z) ≤ C * ∫ p, g.pot v p ^ 2 ∂mu X Z ∧
  (∫ p, ‖grad (g.smooth v) p‖ ^ 2 ∂mu X Z) ≤ C * ((∫ p, ‖g.fieldR 0 v p‖ ^ 2 ∂mu X Z) + ∫ p, ‖g.fieldz 0 v p‖ ^ 2 ∂mu X Z)

/-- PART I. seen through any fixed smooth window inside the cylinder, the lattice potential and both lattice fields are those of the smooth function (wall values 0) -/
def SameWeakLimit : Prop := ∀ X Z : ℝ, 0 < X → 0 < Z → ∀ ψ : ℝ × ℝ → ℝ, ContDiff ℝ 1 ψ → HasCompactSupport ψ → tsupport ψ ⊆ Ioo 0 X ×ˢ Ioo 0 Z →
  ∀ ε > 0, ∃ e > 0, ∀ g : Grid X Z, g.Fine e → ∀ v : ℕ → ℕ → ℝ,
    |∫ p, ψ p * (g.pot v p - g.smooth v p) ∂mu X Z| ≤ ε * √(∫ p, g.pot v p ^ 2 ∂mu X Z) ∧
    ∀ k : Fin 2,
      |∫ p, ψ p * (g.fieldR 0 v p k - grad (g.smooth v) p k) ∂mu X Z|
        ≤ ε * √((∫ p, ‖g.fieldR 0 v p‖ ^ 2 ∂mu X Z) + ∫ p, ‖g.fieldz 0 v p‖ ^ 2 ∂mu X Z) ∧
      |∫ p, ψ p * (g.fieldz 0 v p k - grad (g.smooth v) p k) ∂mu X Z|
        ≤ ε * √((∫ p, ‖g.fieldR 0 v p‖ ^ 2 ∂mu X Z) + ∫ p, ‖g.fieldz 0 v p‖ ^ 2 ∂mu X Z)

end GRD1
