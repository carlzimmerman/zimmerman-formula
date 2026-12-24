import Mathlib
/-! LCC1, frozen statements for the calm-charge form (FTC2 sections 3 to 6). Nothing is proved here: every `def ... : Prop` in part D is a target.
Starts from the static, slow form of RFM3's action. The step from the relativistic action to it is RFM3's computer algebra, not Lean.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set
open scoped ContDiff RealInnerProductSpace
namespace LCC1

abbrev Space := EuclideanSpace ℝ (Fin 3)

/-! ## A. The push -/

/-- G, a0, the threshold D0 and eps -/
structure Par where
  (G a0 D0 eps : ℝ)
  hG : 0 < G
  ha : 0 < a0
  h0 : 0 < D0
  he : 0 < eps

/-- the flux, in units of a0, that belongs to a push E > 0, in units of a0 -/
noncomputable def flux (D0 eps E : ℝ) : ℝ := max D0 (E / (1 + E)) + eps * E

/-- the page's rule: no push up to the threshold, the function above it -/
def Push (D0 eps D E : ℝ) : Prop := 0 ≤ E ∧ (E = 0 → D ≤ D0) ∧ (0 < E → D = flux D0 eps E)

/-- the push that belongs to the flux D (T1: there is exactly one) -/
noncomputable def push (D0 eps D : ℝ) : ℝ := Classical.epsilon (Push D0 eps D)

namespace Par
variable (c : Par)

/-- dW/d|P| = a0 E(D), D = 4 pi G |P|/a0 -/
noncomputable def slope (p : ℝ) : ℝ := c.a0 * push c.D0 c.eps (4 * Real.pi * c.G * p / c.a0)

/-- the energy of the push -/
noncomputable def W (p : ℝ) : ℝ := ∫ s in (0 : ℝ)..p, c.slope s

/-- the slope of W(|P|) as a vector: along P, of size a0 E(D) -/
noncomputable def w (P : Space) : Space := (c.slope ‖P‖ / ‖P‖) • P

/-- the law's function with eps: mu(s) = s/(1+s) - eps -/
noncomputable def mu (s : ℝ) : ℝ := s / (1 + s) - c.eps

/-- the pull where the law begins: a0 D0/(1 - D0), which is 0.08 a0 today -/
noncomputable def edge : ℝ := c.a0 * c.D0 / (1 - c.D0)

/-! ## B. The static action of ordinary matter, calm charge, gravity and the push -/

/-- energy per volume with the sign of an action. phi: potential of gravity; y, P: the push; rb: ordinary matter; rc: calm charge; X x: where the calm bit of x is put -/
noncomputable def density (rb rc : Space → ℝ) (phi y : Space → ℝ) (P X : Space → Space) (x : Space) : ℝ :=
  -‖gradient phi x‖ ^ 2 / (8 * Real.pi * c.G) - rb x * phi x + ⟪P x, gradient y x⟫ - c.W ‖P x‖ - rc x * (phi (X x) + y (X x))

/-- the change of the action from one set of fields to another -/
noncomputable def change (rb rc : Space → ℝ) (phi y : Space → ℝ) (P : Space → Space) (phi' y' : Space → ℝ) (P' X' : Space → Space) : ℝ :=
  ∫ x, (c.density rb rc phi' y' P' X' x - c.density rb rc phi y P id x)

/-- smooth, zero far away -/
def Test {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] (f : Space → F) : Prop := ContDiff ℝ ∞ f ∧ HasCompactSupport f

/-- what the fields may be: pull, push and flux bounded, matter and charge locally integrable. Jumps, edges and a 1/r cusp of the charge are allowed -/
structure Class (rb rc : Space → ℝ) (phi y : Space → ℝ) (P : Space → Space) : Prop where
  rb : LocallyIntegrable rb
  rc : LocallyIntegrable rc
  phi : ∃ K, LipschitzWith K phi
  y : ∃ K, LipschitzWith K y
  P_meas : Measurable P
  P_bound : ∃ B : ℝ, ∀ x, ‖P x‖ ≤ B

/-- the action does not change to first order when gravity, the potential of the push, the flux, or the place of the calm charge is varied -/
structure Stationary (rb rc : Space → ℝ) (phi y : Space → ℝ) (P : Space → Space) : Prop where
  vary_gravity : ∀ f : Space → ℝ, Test f → HasDerivAt (fun t : ℝ => c.change rb rc phi y P (fun x => phi x + t * f x) y P id) 0 0
  vary_potential : ∀ f : Space → ℝ, Test f → HasDerivAt (fun t : ℝ => c.change rb rc phi y P phi (fun x => y x + t * f x) P id) 0 0
  vary_flux : ∀ Q : Space → Space, Test Q → HasDerivAt (fun t : ℝ => c.change rb rc phi y P phi y (fun x => P x + t • Q x) id) 0 0
  vary_place : ∀ v : Space → Space, Test v → HasDerivAt (fun t : ℝ => c.change rb rc phi y P phi y P (fun x => x + t • v x)) 0 0

/-- the equations: Poisson for all matter; the flux starts on calm charge; the potential's slope is the push; calm charge is at rest -/
structure Field (rb rc : Space → ℝ) (phi y : Space → ℝ) (P : Space → Space) : Prop where
  gravity : ∀ f : Space → ℝ, Test f → ∫ x, ⟪gradient phi x, gradient f x⟫ = -(4 * Real.pi * c.G) * ∫ x, (rb x + rc x) * f x
  source : ∀ f : Space → ℝ, Test f → ∫ x, ⟪P x, gradient f x⟫ = ∫ x, rc x * f x
  slope_eq : ∀ᵐ x, gradient y x = c.w (P x)
  rest : ∀ᵐ x, rc x ≠ 0 → gradient phi x + gradient y x = 0

/-! ## C. The push on a closed slice: a flat box of side L whose opposite faces are one -/

end Par

abbrev Slice (L : ℝ) := Fin 3 → AddCircle L
def proj (L : ℝ) (x : Space) : Slice L := fun i => (x i : AddCircle L)

/-- u is smooth enough on the slice and v is its slope -/
def Grad (L : ℝ) (u : Slice L → ℝ) (v : Slice L → Space) : Prop :=
  Continuous u ∧ Continuous v ∧ ∀ x : Space, HasGradientAt (fun a => u (proj L a)) (v (proj L x)) x

/-- y has the slope z in the weak sense: both are mean-square limits of smooth pairs -/
def Pot (L : ℝ) [Fact (0 < L)] (y : Slice L → ℝ) (z : Slice L → Space) : Prop :=
  MemLp y 2 ∧ MemLp z 2 ∧ ∀ d : ENNReal, 0 < d → ∃ u v, Grad L u v ∧ eLpNorm (fun x => y x - u x) 2 < d ∧ eLpNorm (fun x => z x - v x) 2 < d

/-- the push on the slice for the calm charge r: potential y with slope z, flux P, mean nu -/
structure Par.Solves (c : Par) (L : ℝ) [Fact (0 < L)] (r : Slice L → ℝ) (nu : ℝ) (y : Slice L → ℝ) (z P : Slice L → Space) : Prop where
  flux_sq : MemLp P 2
  pot : Pot L y z
  mean : ∫ x, y x = 0
  slope_eq : ∀ᵐ x, z x = c.w (P x)
  source : ∀ u v, Grad L u v → ∫ x, ⟪P x, v x⟫ = ∫ x, (r x - nu) * u x

/-! ## D. Meetings, at any speed. c = 1, signs (- + + +) -/

abbrev Four := ℝ × Space
noncomputable def dot (a b : Four) : ℝ := -(a.1 * b.1) + ⟪a.2, b.2⟫
/-- a four-velocity -/
def Vel (U : Four) : Prop := dot U U = -1 ∧ 0 < U.1
/-- the part of x across P -/
noncomputable def perp (P x : Four) : Four := x - (dot x P / dot P P) • P
/-- RFM3's momentum of one bit: rest mass M, charge m, state f, depth y of the push, clock direction n -/
noncomputable def mom (kap y : ℝ) (n : Four) (m M f : ℝ) (U : Four) : Four := M • U + (m * (f * y + kap)) • n

/-- a touch: both calm. d: warmth gained per unit charge, the same for both. The motion across the pair's own momentum shrinks to the share 1 - q, along its own line -/
structure IsTouch (q m1 M1 m2 M2 : ℝ) (U1 U2 : Four) (d : ℝ) (V1 V2 : Four) : Prop where
  mass1 : 0 < M1 + m1 * d
  mass2 : 0 < M2 + m2 * d
  vel1 : Vel V1
  vel2 : Vel V2
  total : (M1 + m1 * d) • V1 + (M2 + m2 * d) • V2 = M1 • U1 + M2 • U2
  shrink : perp (M1 • U1 + M2 • U2) ((M1 + m1 * d) • V1) = (1 - q) • perp (M1 • U1 + M2 • U2) (M1 • U1)

/-- a breaking: every calm bit (f = 1) turns free; the energy y of the push stays inside as warmth, s y per unit charge that was calm.
    The two part as fast as they came, along the line of their motion against each other -/
structure IsBreak (m1 M1 f1 m2 M2 f2 y : ℝ) (n U1 U2 : Four) (s : ℝ) (V1 V2 : Four) : Prop where
  mass1 : 0 < M1 + m1 * (s * f1 * y)
  mass2 : 0 < M2 + m2 * (s * f2 * y)
  vel1 : Vel V1
  vel2 : Vel V2
  total : (M1 + m1 * (s * f1 * y)) • V1 + (M2 + m2 * (s * f2 * y)) • V2 = M1 • U1 + M2 • U2 + ((m1 * f1 + m2 * f2) * y) • n
  speed : dot V1 V2 = dot U1 U2
  line : ∃ k : ℝ, 0 < k ∧ perp (M1 • U1 + M2 • U2 + ((m1 * f1 + m2 * f2) * y) • n) (V1 - V2) =
    k • perp (M1 • U1 + M2 • U2 + ((m1 * f1 + m2 * f2) * y) • n) (U1 - U2)

/-! ## E. The targets -/

/-- T1. Each flux has exactly one push; the push never falls as the flux grows and has no jump; W is its energy, convex and never negative -/
def T1 : Prop := ∀ c : Par, (∀ D, 0 ≤ D → ∃! E, Push c.D0 c.eps D E) ∧ MonotoneOn c.slope (Ici 0) ∧ ContinuousOn c.slope (Ici 0) ∧
  (∀ p, 0 < p → HasDerivAt c.W (c.slope p) p) ∧ ConvexOn ℝ (Ici 0) c.W ∧ ∀ p, 0 ≤ p → 0 ≤ c.W p

/-- T2. The action is stationary exactly when the four equations hold -/
def T2 : Prop := ∀ (c : Par) (rb rc phi y : Space → ℝ) (P : Space → Space), Par.Class rb rc phi y P →
  (c.Stationary rb rc phi y P ↔ c.Field rb rc phi y P)

/-- T3. The law for a body of any shape, eps included: where calm charge rests in a pull of at least the edge, ordinary matter alone is the source of mu(g/a0) g -/
def T3 : Prop := ∀ (c : Par) (rb rc phi y : Space → ℝ) (P : Space → Space), c.D0 < 1 → Par.Class rb rc phi y P → c.Stationary rb rc phi y P →
  ∀ U : Set Space, IsOpen U → (∀ᵐ x, x ∈ U → rc x ≠ 0 ∧ c.edge ≤ ‖gradient phi x‖) →
  ∀ f : Space → ℝ, Par.Test f → tsupport f ⊆ U →
    ∫ x, ⟪c.mu (‖gradient phi x‖ / c.a0) • gradient phi x, gradient f x⟫ = -(4 * Real.pi * c.G) * ∫ x, rb x * f x

/-- V points along the radius and its size depends on the distance only -/
def Radial (V : Space → Space) : Prop := ∃ v : ℝ → ℝ, Measurable v ∧ ∀ᵐ x, V x = (v ‖x‖ / ‖x‖) • x

/-- T4. The law for a round body: g_N = g^2/(a0 + g) - eps g, g_N = G M_b(r)/r^2 of ordinary matter alone; and the calm charge inside r pulls with a0 g/(a0 + g) + eps g -/
def T4 : Prop := ∀ (c : Par) (rb rc phi y : Space → ℝ) (P : Space → Space), c.D0 < 1 → Par.Class rb rc phi y P → c.Stationary rb rc phi y P →
  Radial (gradient phi) → Radial P → (∀ᵐ x, 0 ≤ rb x + rc x) →
  ∀ᵐ x, rc x ≠ 0 → c.edge ≤ ‖gradient phi x‖ →
    c.G * (∫ z in Metric.ball 0 ‖x‖, rb z) / ‖x‖ ^ 2 = ‖gradient phi x‖ ^ 2 / (c.a0 + ‖gradient phi x‖) - c.eps * ‖gradient phi x‖ ∧
    c.G * (∫ z in Metric.ball 0 ‖x‖, rc z) / ‖x‖ ^ 2 = c.a0 * ‖gradient phi x‖ / (c.a0 + ‖gradient phi x‖) + c.eps * ‖gradient phi x‖

/-- T5. eps is a small matter: from the edge inward it takes at most the share eps/D0 off the law; with the page's numbers that is under 4.1 per cent -/
def T5 : Prop := (∀ c : Par, c.D0 < 1 → ∀ g, c.edge ≤ g → c.eps * g ≤ c.eps / c.D0 * (g ^ 2 / (c.a0 + g))) ∧ (0.003 : ℝ) / 0.0741 < 0.041

/-- T6. The premises of T3 and T4 can be met: for every pull at or above the edge there is a body with calm charge at rest everywhere, round, with that pull -/
def T6 : Prop := ∀ (c : Par) (g : ℝ), c.D0 < 1 → c.edge ≤ g → c.eps * (c.a0 + g) < g → ∃ (rb rc phi y : Space → ℝ) (P : Space → Space),
  Par.Class rb rc phi y P ∧ c.Stationary rb rc phi y P ∧ Radial (gradient phi) ∧ Radial P ∧
  ∀ x, x ≠ 0 → 0 < rb x ∧ 0 < rc x ∧ ‖gradient phi x‖ = g

/-- T7. One push for any calm charge: on a closed slice every square integrable charge has a solution; its mean, its potential and its slope are the only ones, and so is the flux wherever the push acts -/
def T7 : Prop := ∀ (c : Par) (L : ℝ) [Fact (0 < L)] (r : Slice L → ℝ), MemLp r 2 → ∃ nu y z P, c.Solves L r nu y z P ∧ nu * L ^ 3 = ∫ x, r x ∧
  ∀ nu' y' z' P', c.Solves L r nu' y' z' P' → nu' = nu ∧ y' =ᵐ[volume] y ∧ z' =ᵐ[volume] z ∧ ∀ᵐ x, z x ≠ 0 → P' x = P x

/-- T8. A touch at any speed: it has exactly one outcome; charge and momentum are kept; warmth never falls, and grows if the two moved against each other -/
def T8 : Prop := ∀ (q m1 M1 m2 M2 : ℝ) (U1 U2 : Four), 0 ≤ q → q ≤ 1 → 0 < m1 → 0 < M1 → 0 < m2 → 0 < M2 → Vel U1 → Vel U2 →
  (∃! o : ℝ × Four × Four, IsTouch q m1 M1 m2 M2 U1 U2 o.1 o.2.1 o.2.2) ∧
  ∀ d V1 V2, IsTouch q m1 M1 m2 M2 U1 U2 d V1 V2 → 0 ≤ d ∧ (0 < q → U1 ≠ U2 → 0 < d) ∧
    ∀ (kap y : ℝ) (n : Four), mom kap y n m1 (M1 + m1 * d) 1 V1 + mom kap y n m2 (M2 + m2 * d) 1 V2 = mom kap y n m1 M1 1 U1 + mom kap y n m2 M2 1 U2

/-- T9. A breaking at any speed, calm on calm (1, 1), calm on free (1, 0) or (0, 1): exactly one outcome; charge and momentum are kept; the warmth of every bit that was calm grows -/
def T9 : Prop := ∀ (m1 M1 f1 m2 M2 f2 y : ℝ) (n U1 U2 : Four), 0 < m1 → 0 < M1 → 0 < m2 → 0 < M2 → (f1 = 0 ∨ f1 = 1) → (f2 = 0 ∨ f2 = 1) → f1 + f2 ≠ 0 →
  0 < y → Vel n → Vel U1 → Vel U2 → U1 ≠ U2 →
  (∃! o : ℝ × Four × Four, IsBreak m1 M1 f1 m2 M2 f2 y n U1 U2 o.1 o.2.1 o.2.2) ∧
  ∀ s V1 V2, IsBreak m1 M1 f1 m2 M2 f2 y n U1 U2 s V1 V2 → 0 < s ∧
    ∀ kap : ℝ, mom kap y n m1 (M1 + m1 * (s * f1 * y)) 0 V1 + mom kap y n m2 (M2 + m2 * (s * f2 * y)) 0 V2 = mom kap y n m1 M1 f1 U1 + mom kap y n m2 M2 f2 U2

/-- T10. The same meeting seen from any other frame has the same warmth and the same outcome -/
def T10 : Prop := ∀ B : Four →ₗ[ℝ] Four, (∀ a b, dot (B a) (B b) = dot a b) → (∀ U, Vel U → Vel (B U)) →
  (∀ q m1 M1 m2 M2 U1 U2 d V1 V2, IsTouch q m1 M1 m2 M2 U1 U2 d V1 V2 → IsTouch q m1 M1 m2 M2 (B U1) (B U2) d (B V1) (B V2)) ∧
  (∀ m1 M1 f1 m2 M2 f2 y n U1 U2 s V1 V2, IsBreak m1 M1 f1 m2 M2 f2 y n U1 U2 s V1 V2 →
    IsBreak m1 M1 f1 m2 M2 f2 y (B n) (B U1) (B U2) s (B V1) (B V2))

/-- T11. Two alike bits: the warmth of a touch in closed form, gam = -U1.U2. For slow bits gam - 1 is w^2/2 and d is the page's q (2 - q) w^2/8 -/
def T11 : Prop := ∀ (q d : ℝ) (U1 U2 V1 V2 : Four), 0 ≤ q → q ≤ 1 → Vel U1 → Vel U2 → IsTouch q 1 1 1 1 U1 U2 d V1 V2 →
  1 + d = √(1 + q * (2 - q) * (-dot U1 U2 - 1) / 2)

/-- T12. At everyday speeds, two alike bits: the page's touch keeps the sum of the motions, and motion energy plus warmth -/
def T12 : Prop := ∀ (q : ℝ) (v1 v2 : Space), let w1 := v1 - (q / 2) • (v1 - v2); let w2 := v2 - (q / 2) • (v2 - v1)
  w1 + w2 = v1 + v2 ∧ w1 - w2 = (1 - q) • (v1 - v2) ∧
  ‖w1‖ ^ 2 / 2 + ‖w2‖ ^ 2 / 2 + 2 * (q * (2 - q) * ‖v1 - v2‖ ^ 2 / 8) = ‖v1‖ ^ 2 / 2 + ‖v2‖ ^ 2 / 2

end LCC1
