import Mathlib
/-! NCC1, frozen statements: what a cold fluid that pushes itself does to a round galaxy in Einstein's gravity, and what it takes to get the law of galaxies, v^4 = G M a0.
Nothing is proved here: every `def G... : Prop` is a target, every `def A... : Prop` an altered statement that is to be proved false.
c = 1, signs (- + + +). Curvature is built from the metric by its definition. The premises (`Galaxy`) assume no slow motion and no weak field.
The fluid is cold dark energy. What it is made of does not enter; how it pushes itself is an arbitrary function Q.
PUT IN: Einstein's equations; a cold fluid without pressure, with a field of its own that starts on it and on nothing else; the same Q in every galaxy and at every place, one that never falls; round shape, everything at rest but the stars on their circles.
PUT IN for the law itself: one property of the fluid, `Equal`: at weak field push and weight agree to first order, and what is left over is of second order, with a fixed sign and size 1/a0.
  How much is that? In everyday gravity as much as the law for ONE mass (G4). Its first half alone says just this: there are galaxies, as weak and as slow as one likes, whose share of ordinary matter is as small as one likes (G5).
  Besides: Q(s) <= s, fluid all the way from the centre out, weak pull and slow stars.
COMES OUT: the law, with one and the same a0 for every mass and every spread of the stars, in exact solutions, with the size of the error (G1 to G3); and that there are such solutions, one with a flat curve among them (G7, G8).
NOT HERE: that nature has such a fluid; why push and weight should agree; how large a0 is; the bend between weak and strong pull, which is put in with Q (G10). Whether such a body is stable, how fast ripples of the field run, and the expanding universe are not looked at.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set Filter Topology
namespace NCC1

/-! ## 1. Einstein's gravity, from its definition -/

abbrev Event := Fin 4 → ℝ
abbrev Tab := Matrix (Fin 4) (Fin 4) ℝ
/-- slope in the direction a -/
noncomputable def D (a : Fin 4) (f : Event → ℝ) (x : Event) : ℝ := fderiv ℝ f x (Pi.single a 1)
/-- Christoffel's symbols, c up, a and b down -/
noncomputable def Gam (g : Event → Tab) (c a b : Fin 4) (x : Event) : ℝ :=
  1 / 2 * ∑ d, (g x)⁻¹ c d * (D a (fun z => g z b d) x + D b (fun z => g z a d) x - D d (fun z => g z a b) x)
/-- Ricci's curvature -/
noncomputable def Ric (g : Event → Tab) (a b : Fin 4) (x : Event) : ℝ :=
  (∑ c, (D c (Gam g c a b) x - D b (Gam g c a c) x)) + ∑ c, ∑ d, (Gam g c c d x * Gam g d a b x - Gam g c b d x * Gam g d a c x)
noncomputable def Scal (g : Event → Tab) (x : Event) : ℝ := ∑ a, ∑ b, (g x)⁻¹ a b * Ric g a b x
/-- Einstein's equations at the event x, T the energy and stress of everything there -/
def Einstein (G : ℝ) (g T : Event → Tab) (x : Event) : Prop :=
  ∀ a b, Ric g a b x - Scal g x / 2 * g x a b = 8 * Real.pi * G * T x a b
/-- a path in free fall -/
def FreeFall (g : Event → Tab) (X : ℝ → Event) : Prop :=
  ∀ s a, deriv (deriv fun s => X s a) s + ∑ b, ∑ c, Gam g a b c (X s) * deriv (fun s => X s b) s * deriv (fun s => X s c) s = 0
/-- a vector with its index put down -/
def low (g : Tab) (U : Fin 4 → ℝ) (a : Fin 4) : ℝ := ∑ b, g a b * U b

/-! ## 2. The fluid: cold, and it pushes itself by a field of its own -/

/-- Q s is how hard the fluid pulls by its own weight (4 pi G times the flux) where its field pushes a unit of it with s. Any continuous function that never falls and is not negative -/
structure Fluid (Q : ℝ → ℝ) : Prop where
  cont : ContinuousOn Q (Ioi 0)
  mono : MonotoneOn Q (Ioi 0)
  nonneg : ∀ s, 0 < s → 0 ≤ Q s
/-- the field's Lagrangian at strength s; its slope Q s/(4 pi G) is the flux. (For Maxwell's field it is s^2/2 in his units) -/
noncomputable def lagr (G : ℝ) (Q : ℝ → ℝ) (s : ℝ) : ℝ := (∫ z in (0 : ℝ)..s, Q z) / (4 * Real.pi * G)
/-- energy and stress of an electric kind of field of strength s along the unit vector e, for one at rest with k (indices down): energy s p - L, the same pulled along the field, L pressed across it -/
noncomputable def field (G : ℝ) (Q : ℝ → ℝ) (g : Tab) (k e : Fin 4 → ℝ) (s : ℝ) : Tab := fun a b =>
  (s * (Q s / (4 * Real.pi * G)) - lagr G Q s) * (k a * k b - e a * e b) + lagr G Q s * (g a b + k a * k b - e a * e b)

/-! ## 3. A round galaxy at rest. x = (t, r, theta, phi); 4 pi r^2 is the true area of the sphere at r -/

structure Body where
  /-- rate of a clock that hovers at r -/
  N : ℝ → ℝ
  /-- true length per step of r -/
  A : ℝ → ℝ
  /-- the field's push on a unit of fluid -/
  E : ℝ → ℝ
  /-- by how much a bit of the fluid weighs more than its charge: extra energy per unit of its rest mass, WITHOUT pressure (so not a warm gas) -/
  u : ℝ → ℝ
  /-- rest mass of the fluid per volume -/
  rc : ℝ → ℝ
  /-- rest mass of the stars per volume, each counted in its own rest frame -/
  rs : ℝ → ℝ
  /-- speed of the stars on their circles, as one who hovers there measures it -/
  v : ℝ → ℝ

noncomputable def round (N A : ℝ → ℝ) (x : Event) : Tab := Matrix.diagonal ![-(N (x 1)) ^ 2, A (x 1) ^ 2, x 1 ^ 2, (x 1 * Real.sin (x 2)) ^ 2]
/-- four-velocity of one that circles the centre with speed v, in the direction psi across the radius; v = 0: at rest -/
noncomputable def whirl (N : ℝ → ℝ) (v psi : ℝ) (x : Event) : Fin 4 → ℝ :=
  ![1 / (N (x 1) * √(1 - v ^ 2)), 0, v * Real.cos psi / (x 1 * √(1 - v ^ 2)), v * Real.sin psi / (x 1 * Real.sin (x 2) * √(1 - v ^ 2))]
/-- the stars: as many go round in one direction as in any other -/
noncomputable def starStress (B : Body) (x : Event) : Tab := fun a b => B.rs (x 1) * (1 / (2 * Real.pi) *
  ∫ psi in (0 : ℝ)..(2 * Real.pi), low (round B.N B.A x) (whirl B.N (B.v (x 1)) psi x) a * low (round B.N B.A x) (whirl B.N (B.v (x 1)) psi x) b)
/-- the fluid at rest, and its field along the radius -/
noncomputable def fluidStress (G : ℝ) (Q : ℝ → ℝ) (B : Body) (x : Event) : Tab := fun a b =>
  let k := low (round B.N B.A x) (whirl B.N 0 0 x)
  (1 + B.u (x 1)) * B.rc (x 1) * (k a * k b) + field G Q (round B.N B.A x) k ![0, B.A (x 1), 0, 0] (B.E (x 1)) a b
/-- the field's flux as a tensor, indices up: size Q(E)/(4 pi G), along the radius -/
noncomputable def flux (G : ℝ) (Q : ℝ → ℝ) (B : Body) (x : Event) : Tab := fun a b =>
  Q (B.E (x 1)) / (4 * Real.pi * G) / (B.N (x 1) * B.A (x 1)) * (if a = 0 ∧ b = 1 then 1 else if a = 1 ∧ b = 0 then -1 else 0)
/-- a circle in the plane theta = pi/2, s the time of the star's own clock -/
noncomputable def circle (n r v s : ℝ) : Event := ![s / (n * √(1 - v ^ 2)), r, Real.pi / 2, v * s / (r * √(1 - v ^ 2))]

/-- **The premises.** Einstein's equations; the flux starts on the fluid and on nothing else (Maxwell's equation); the stars fall freely; nothing is packed into the very centre.
    No rotation law, no a0, and no word on how push and weight compare -/
structure Galaxy (G : ℝ) (Q : ℝ → ℝ) (R : ℝ) (B : Body) : Prop where
  N_smooth : ContDiffOn ℝ 2 B.N (Ioo 0 R)
  A_smooth : ContDiffOn ℝ 1 B.A (Ioo 0 R)
  flux_smooth : ContDiffOn ℝ 1 (fun r => Q (B.E r)) (Ioo 0 R)
  E_cont : ContinuousOn B.E (Ioo 0 R)
  rs_cont : ContinuousOn B.rs (Ioo 0 R)
  pos : ∀ r ∈ Ioo 0 R, 0 < B.N r ∧ 0 < B.A r ∧ 0 < B.E r ∧ 0 ≤ B.u r ∧ 0 ≤ B.rc r ∧ 0 ≤ B.rs r ∧ 0 ≤ B.v r ∧ B.v r < 1
  einstein : ∀ x : Event, x 1 ∈ Ioo 0 R → x 2 ∈ Ioo 0 Real.pi → Einstein G (round B.N B.A) (fun z => starStress B z + fluidStress G Q B z) x
  source : ∀ x : Event, x 1 ∈ Ioo 0 R → x 2 ∈ Ioo 0 Real.pi → ∀ a,
    ∑ b, D b (fun z => √(-(round B.N B.A z).det) * flux G Q B z a b) x = √(-(round B.N B.A x).det) * (B.rc (x 1) * whirl B.N 0 0 x a)
  fall : ∀ r ∈ Ioo 0 R, FreeFall (round B.N B.A) (circle (B.N r) r (B.v r))
  no_point_mass : Tendsto (fun r => r * (1 - 1 / B.A r ^ 2)) (𝓝[>] 0) (𝓝 0)
  no_point_charge : Tendsto (fun r => r ^ 2 * Q (B.E r)) (𝓝[>] 0) (𝓝 0)

namespace Body
/-- the pull at r: what one who hovers there feels -/
noncomputable def pull (B : Body) (r : ℝ) : ℝ := deriv B.N r / (B.N r * B.A r)
/-- ordinary matter inside r: the rest masses of its stars, added up -/
noncomputable def stars (B : Body) (r : ℝ) : ℝ := ∫ s in (0 : ℝ)..r, 4 * Real.pi * s ^ 2 * B.A s * (B.rs s / √(1 - B.v s ^ 2))
/-- fluid is everywhere from the centre out to r -/
def Filled (B : Body) (r : ℝ) : Prop := ∀ s, 0 < s → s ≤ r → 0 < B.rc s
/-- no star inside r is faster than the square root of w (light: 1), and the fluid's extra energy is nowhere above w -/
def Slow (B : Body) (r w : ℝ) : Prop := ∀ s, 0 < s → s ≤ r → B.v s ^ 2 ≤ w ∧ B.u s ≤ w
end Body

/-! ## 4. The targets -/

/-- G1. Nothing small, nothing weak, any fluid. At every place of every exact galaxy (a) the stars' speed is v^2 = r N'/N = r A g; (b) where there is fluid, push balances pull. Neither is assumed: (a) is free fall, (b) follows from
    Einstein's equations and the flux's law -/
def G1 : Prop := ∀ (G R : ℝ) (Q : ℝ → ℝ) (B : Body), 0 < G → Fluid Q → Galaxy G Q R B → ∀ r ∈ Ioo 0 R, B.v r ^ 2 = r * B.A r * B.pull r ∧ (0 < B.rc r → (1 + B.u r) * B.pull r = B.E r)

/-- G2. For any fluid that pushes at least as hard as it weighs, in every exact galaxy with fluid from the centre out to r: ordinary matter alone makes up the pull less the fluid's own, G M/r^2 = g - Q,
    but for at most 4 w^2/r, w the square of the greatest speed inside r (light: 1) or the greatest extra energy there, w up to 1/10 -/
def G2 : Prop := ∀ (G R : ℝ) (Q : ℝ → ℝ) (B : Body), 0 < G → Fluid Q → Galaxy G Q R B → ∀ r ∈ Ioo 0 R, B.Filled r → (∀ s, 0 < s → s ≤ r → Q (B.E s) ≤ B.E s) →
  ∀ w ≤ 1 / 10, B.Slow r w → abs (G * B.stars r / r - r * (B.pull r - Q (B.E r))) ≤ 4 * w ^ 2

/-- **Equal strength.** At weak field the fluid pushes itself as hard as it weighs, to first order; what is left over is of second order, and a0 is the name of its size.
    For a smooth Q: Q(0) = 0, Q'(0) = 1, Q''(0) = -2/a0 is enough (G6) -/
def Equal (Q : ℝ → ℝ) (a0 : ℝ) : Prop := Tendsto (fun s => (s - Q s) / s ^ 2) (𝓝[>] 0) (𝓝 (1 / a0))

/-- **G3. The law of galaxies.** If the strengths are equal (and Q(s) <= s everywhere), then in every exact galaxy with fluid from the centre out to r: v^4 = G M a0, M the ordinary matter inside r, as closely as one likes
    where the pull is weak, g below del a0, and the stars are slow, w^2 a0 below del g v^2 (with w = v^2 at r: v^2 below del g/a0, light: 1). However the stars are spread, one and the same a0 -/
def G3 : Prop := ∀ (G a0 : ℝ) (Q : ℝ → ℝ), 0 < G → 0 < a0 → Fluid Q → (∀ s, 0 < s → Q s ≤ s) → Equal Q a0 → ∀ err > 0, ∃ del > 0,
  ∀ (R : ℝ) (B : Body), Galaxy G Q R B → ∀ r ∈ Ioo 0 R, B.Filled r → ∀ w, B.Slow r w → B.pull r ≤ del * a0 → w ^ 2 * a0 ≤ del * B.pull r * B.v r ^ 2 →
    abs (B.v r ^ 4 - G * B.stars r * a0) ≤ err * B.v r ^ 4

/-- G4. What `Equal` is worth. In everyday gravity, around one mass M with fluid at rest at every distance, G M/r^2 = g - Q(g) and v^2 = r g. The speed far out tends to a constant with v^4 = G M a0 exactly if the strengths
    are equal with that a0. So `Equal` is the law for ONE mass, known out to any distance; that it then holds for every other mass, and in exact solutions, is what G3 adds -/
def G4 : Prop := ∀ (G M a0 : ℝ) (Q g : ℝ → ℝ), 0 < G → 0 < M → 0 < a0 → Fluid Q → StrictMonoOn (fun s => s - Q s) (Ioi 0) → Tendsto (fun s => s - Q s) (𝓝[>] 0) (𝓝 0) →
  (∀ r, 0 < r → 0 < g r ∧ g r - Q (g r) = G * M / r ^ 2) → (Tendsto (fun r => (r * g r) ^ 2) atTop (𝓝 (G * M * a0)) ↔ Equal Q a0)

/-- the share of ordinary matter fades: there are exact galaxies, as weak in pull and as slow as one likes, in which the stars' mass is as small as one likes beside the fluid's, r^2 Q/G -/
def Fades (G : ℝ) (Q : ℝ → ℝ) : Prop := ∀ err > 0, ∃ (R : ℝ) (B : Body), Galaxy G Q R B ∧ ∃ r ∈ Ioo 0 R, ∃ w ≤ err, B.Filled r ∧ B.Slow r w ∧ B.pull r ≤ err ∧ w ^ 2 ≤ err * (r * B.pull r) ∧
  G * B.stars r ≤ err * (r ^ 2 * Q (B.E r))

/-- G5. What the first half of `Equal` says: with k = Q'(0) the strengths agree to first order, k = 1, exactly if the share of ordinary matter fades. That is a word on which galaxies there can be, and it uses no flat curve
    (to measure the share one still needs the pull). The power 4 and the size a0 then come from the next term of a smooth push (G6, G3) -/
def G5 : Prop := ∀ (G k : ℝ) (Q : ℝ → ℝ), 0 < G → Fluid Q → (∀ s, 0 < s → 0 < Q s ∧ Q s < s) → Tendsto (fun s => Q s / s) (𝓝[>] 0) (𝓝 k) → (Fades G Q ↔ k = 1)

/-- G6. For a smooth fluid, Q(s) = k s + (b/2) s^2 + ...: (a) k = 1 and b < 0 is equal strength with a0 = -2/b, no matter what comes after; (b) if the push is the stronger one, k < 1, there is no flat curve in everyday gravity:
    v^2 r tends to G M/(1 - k), Kepler's falling speeds; (c) if weight wins, k > 1, then Q > s at weak field: in everyday gravity nothing can rest there -/
def G6 : Prop := ∀ (Q Q1 : ℝ → ℝ) (k b : ℝ), Q 0 = 0 → (∀ᶠ s in 𝓝 0, HasDerivAt Q (Q1 s) s) → Q1 0 = k → HasDerivAt Q1 b 0 →
  (k = 1 → b < 0 → Equal Q (-2 / b)) ∧
  (k < 1 → ∀ (G M : ℝ) (g : ℝ → ℝ), 0 < G → 0 < M → (∀ r, 0 < r → 0 < g r ∧ g r - Q (g r) = G * M / r ^ 2) → Tendsto g atTop (𝓝 0) → Tendsto (fun r => (r * g r) * r) atTop (𝓝 (G * M / (1 - k)))) ∧
  (1 < k → ∀ᶠ s in 𝓝[>] 0, s - Q s < 0)

/-- G7. There are such galaxies: for every fluid and every g with 0 < Q(g) < g an exact one with the same pull g at every place, stars and fluid everywhere in it, as slow as one likes. It is a plain one: its speeds rise like the root of r,
    its densities grow like 1/r toward the centre. With g and top small, and Q as G3 asks, it meets every premise of G3 -/
def G7 : Prop := ∀ (G g top : ℝ) (Q : ℝ → ℝ), 0 < G → Fluid Q → 0 < g → Q g < g → 0 < Q g → 0 < top → ∃ (R : ℝ) (B : Body), 0 < R ∧ Galaxy G Q R B ∧
  ∀ r ∈ Ioo 0 R, B.pull r = g ∧ B.E r = g ∧ B.u r = 0 ∧ 0 < B.rc r ∧ 0 < B.rs r ∧ 0 < B.v r ∧ B.v r ^ 2 ≤ top ∧ ∀ s, 0 < s → s ≤ r → B.v s ≤ B.v r

/-- **G8. An exact galaxy with a flat curve.** The push Q(s) = a0 s/(a0 + s) has equal strength with this a0. For every speed V up to a quarter of light's there is an exact galaxy with the pull V^2/r from the centre
    out to r = V/(2 a0) (light: 1), where the pull is down to 2 V a0. All its stars run with v^2 = V^2, but for at most 2 V^4. Their mass is G M = V^4 r/(a0 r + V^2) but for at most 6 V^4 r:
    at the edge V^4/a0, but for a part of order V. The stars are laid out so as to give this pull; their density grows like 1/r^2 toward the centre -/
def G8 : Prop := ∀ G a0 V : ℝ, 0 < G → 0 < a0 → 0 < V → V ≤ 1 / 4 → Equal (fun s => a0 * s / (a0 + s)) a0 ∧ ∃ B : Body, Galaxy G (fun s => a0 * s / (a0 + s)) (V / (2 * a0)) B ∧
  ∀ r ∈ Ioo 0 (V / (2 * a0)), B.pull r = V ^ 2 / r ∧ B.E r = V ^ 2 / r ∧ B.u r = 0 ∧ 0 < B.rc r ∧ 0 < B.rs r ∧ abs (B.v r ^ 2 - V ^ 2) ≤ 2 * V ^ 4 ∧
    abs (G * B.stars r - V ^ 4 * r / (a0 * r + V ^ 2)) ≤ 6 * V ^ 4 * r

/-- G9. Strong pulls are ordinary gravity's: if Q(s)/s goes to nothing at strong field, then where the pull is strong and the stars are slow, G M/r^2 = g with M the ordinary matter alone -/
def G9 : Prop := ∀ (G : ℝ) (Q : ℝ → ℝ), 0 < G → Fluid Q → (∀ s, 0 < s → Q s ≤ s) → Tendsto (fun s => Q s / s) atTop (𝓝 0) → ∀ err > 0, ∃ big > 0,
  ∀ (R : ℝ) (B : Body), Galaxy G Q R B → ∀ r ∈ Ioo 0 R, B.Filled r → ∀ w ≤ 1 / 10, B.Slow r w → big ≤ B.pull r → w ^ 2 ≤ err * (r * B.pull r) →
    abs (G * B.stars r / r ^ 2 - B.pull r) ≤ 6 * err * B.pull r

/-- G10. The bend between weak and strong pull is NOT forced. Take any law G M/r^2 = f(g) with 0 <= f(g) <= g for which g - f(g) never falls: there is a fluid whose exact galaxies follow it (where f(g) < g; where f(g) = g there is no fluid).
    So the shape of the bend IS put in, with Q. Each end takes only one fact about Q: `Equal` at weak pull (G3), Q(s)/s to nothing at strong pull (G9) -/
def G10 : Prop := ∀ f : ℝ → ℝ, ContinuousOn f (Ioi 0) → (∀ s, 0 < s → 0 ≤ f s ∧ f s ≤ s) → MonotoneOn (fun s => s - f s) (Ioi 0) → ∃ Q : ℝ → ℝ, Fluid Q ∧ (∀ s, 0 < s → Q s ≤ s) ∧
  ∀ (G R : ℝ) (B : Body), 0 < G → Galaxy G Q R B → ∀ r ∈ Ioo 0 R, B.Filled r → ∀ w ≤ 1 / 10, B.Slow r w → B.u r = 0 → abs (G * B.stars r / r - r * f (B.pull r)) ≤ 4 * w ^ 2

/-- G11. The push on record, threshold D0 and eps included, is the case Q(g) = a0 max(D0, g/(a0 + g)) + eps g: G M/r^2 = g^2/(a0 + g) - eps g, but for at most 6 w^2/r, in exact solutions and not only in the slow limit of an action, where the pull is at or above the edge
    a0 D0/(1 - D0) all the way to the centre. This Q has NOT equal strength in the strict sense (it tends to a0 D0, not to 0) and Q/s tends to eps, not to nothing: G3 and G9 do not speak about it, this target does -/
def G11 : Prop := ∀ (G a0 D0 eps R : ℝ) (B : Body), 0 < G → 0 < a0 → 0 < D0 → D0 < 1 → 0 < eps → eps ≤ D0 → Galaxy G (fun g => a0 * max D0 (g / (a0 + g)) + eps * g) R B →
  ∀ r ∈ Ioo 0 R, B.Filled r → (∀ s, 0 < s → s ≤ r → a0 * D0 / (1 - D0) ≤ B.pull s) → ∀ w ≤ 1 / 10, B.Slow r w →
    abs (G * B.stars r / r - r * (B.pull r ^ 2 / (a0 + B.pull r) - eps * B.pull r)) ≤ 6 * w ^ 2

/-! ## 5. Where the energy and stress come from -/

/-- strength of a field with the tensor f (indices down) in the metric g -/
noncomputable def strength (g f : Tab) : ℝ := √(-(1 / 2) * ∑ a, ∑ b, ∑ c, ∑ d, g⁻¹ a c * g⁻¹ b d * f a b * f c d)

/-- G12. They are not made up: (a) `field` is what one gets by varying the metric, all ten parts, in the field's action sqrt(-g) L(strength); (b) a stream's action -m sqrt(-g(U,U)) gives m U U.
    (That varying the metric in the action of gravity gives Einstein's equations is proved in lane HIL1) -/
def G12 : Prop :=
  (∀ (G : ℝ) (Q : ℝ → ℝ) (n l r q s : ℝ) (H : Tab), 0 < G → Fluid Q → 0 < n → 0 < l → 0 < r → 0 < q → 0 < s → H.IsSymm →
    let g : Tab := Matrix.diagonal ![-n ^ 2, l ^ 2, r ^ 2, q ^ 2]
    let f : Tab := fun a b => s * (n * l) * (if a = 1 ∧ b = 0 then 1 else if a = 0 ∧ b = 1 then -1 else 0)
    strength g f = s ∧ HasDerivAt (fun t : ℝ => √(-(g + t • H).det) * lagr G Q (strength (g + t • H) f))
      (1 / 2 * √(-g.det) * ∑ a, ∑ b, (g⁻¹ * field G Q g ![-n, 0, 0, 0] ![0, l, 0, 0] s * g⁻¹) a b * H a b) 0) ∧
  ∀ (g H : Tab) (U : Fin 4 → ℝ), ∑ a, ∑ b, g a b * U a * U b = -1 →
    HasDerivAt (fun t : ℝ => -√(-∑ a, ∑ b, (g + t • H) a b * U a * U b)) (1 / 2 * ∑ a, ∑ b, U a * U b * H a b) 0

/-! ## 6. Why equal strength is a special point of Einstein's gravity (Majumdar 1947, Papapetrou 1947). x = (t, x, y, z) -/

noncomputable def cloud (U : Event → ℝ) (x : Event) : Tab := Matrix.diagonal ![-(1 / U x) ^ 2, U x ^ 2, U x ^ 2, U x ^ 2]
/-- size of the slope of U -/
noncomputable def steep (U : Event → ℝ) (x : Event) : ℝ := √(∑ i : Fin 3, D i.succ U x ^ 2)

/-- G13. A fluid with Q(s) = s to all orders does not feel itself: a cloud of it of ANY shape rests, exactly, in Einstein's gravity. U is any positive function, twice smooth, that does not change in time; the density rho is DEFINED from it, and is one
    only where it comes out positive. (a) Einstein's equations hold: this is the content. (b) the flux starts on the fluid alone and (c) push and pull cancel at every place: these are identities -/
def G13 : Prop := ∀ (G : ℝ) (U : Event → ℝ), 0 < G → ContDiff ℝ 2 U → (∀ x, 0 < U x) → (∀ x t, U (Function.update x 0 t) = U x) →
  let k : Event → Fin 4 → ℝ := fun x => ![-(1 / U x), 0, 0, 0]
  let e : Event → Fin 4 → ℝ := fun x a => U x * D a U x / steep U x
  let s : Event → ℝ := fun x => steep U x / U x ^ 2
  let rho : Event → ℝ := fun x => -(∑ i : Fin 3, D i.succ (D i.succ U) x) / (4 * Real.pi * G * U x ^ 3)
  ∀ x, Einstein G (cloud U) (fun z a b => rho z * (k z a * k z b) + field G (fun q => q) (cloud U z) (k z) (e z) (s z) a b) x ∧
    ∑ i : Fin 3, D i.succ (fun z => √(-(cloud U z).det) * (-(D i.succ U z / U z ^ 2) / (4 * Real.pi * G))) x = √(-(cloud U x).det) * (rho x * U x) ∧
    ∀ a, D a (fun z => Real.log (1 / U z)) x + s x * e x a = 0

/-! ## 7. Altered statements, each to be proved false -/

/-- A1. G3 without equal strength -/
def A1 : Prop := ∀ (G a0 : ℝ) (Q : ℝ → ℝ), 0 < G → 0 < a0 → Fluid Q → (∀ s, 0 < s → Q s ≤ s) → ∀ err > 0, ∃ del > 0,
  ∀ (R : ℝ) (B : Body), Galaxy G Q R B → ∀ r ∈ Ioo 0 R, B.Filled r → ∀ w, B.Slow r w → B.pull r ≤ del * a0 → w ^ 2 * a0 ≤ del * B.pull r * B.v r ^ 2 →
    abs (B.v r ^ 4 - G * B.stars r * a0) ≤ err * B.v r ^ 4
/-- A2. G2 with no error at all: the law would be exact in Einstein's gravity -/
def A2 : Prop := ∀ (G R : ℝ) (Q : ℝ → ℝ) (B : Body), 0 < G → Fluid Q → Galaxy G Q R B → ∀ r ∈ Ioo 0 R, B.Filled r → (∀ s, 0 < s → s ≤ r → Q (B.E s) ≤ B.E s) →
  ∀ w ≤ 1 / 10, B.Slow r w → G * B.stars r / r = r * (B.pull r - Q (B.E r))
/-- A3. G3 with all matter, the fluid too, as the M of the law: what the fluid holds inside r is r^2 Q/G -/
def A3 : Prop := ∀ (G a0 : ℝ) (Q : ℝ → ℝ), 0 < G → 0 < a0 → Fluid Q → (∀ s, 0 < s → Q s ≤ s) → Equal Q a0 → ∀ err > 0, ∃ del > 0,
  ∀ (R : ℝ) (B : Body), Galaxy G Q R B → ∀ r ∈ Ioo 0 R, B.Filled r → ∀ w, B.Slow r w → B.pull r ≤ del * a0 → w ^ 2 * a0 ≤ del * B.pull r * B.v r ^ 2 →
    abs (B.v r ^ 4 - (G * B.stars r + r ^ 2 * Q (B.E r)) * a0) ≤ err * B.v r ^ 4
/-- A4. Every fluid that is smooth has equal strength for some a0 -/
def A4 : Prop := ∀ Q : ℝ → ℝ, Fluid Q → ContDiff ℝ 2 Q → Q 0 = 0 → ∃ a0 > 0, Equal Q a0

end NCC1
