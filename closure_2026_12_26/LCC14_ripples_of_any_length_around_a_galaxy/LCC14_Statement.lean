import LCC11_Statement
/-! LCC14, frozen statements: small ripples of ANY length around a galaxy at rest in open space, in the action on record since 2026-12-26 (STA1's push with OWH13's even clock; LCC11's `dens`).
Nothing is proved here: every `def S... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
c = 1, signs (- + + +). t = e 0 is the clock's time, e 1, e 2, e 3 are the places x. "Small": to second order in the ripple's height r in the action, so to first order in its equations. No limit is taken in the ripple's length, its pace or its time.
Free: all ten parts of the metric, the helper, the push's potential and flux, the places of all matter. Held: the six fields that only fix means over a whole slice; for a body alone in open space nu and kap are zero and the three vectors with them, and mu, which the threshold reads, is a number.
Matter is made of cold streams at rest; what holds it up is not in here, and the galaxy is not asked to solve any equation. Where it does not, the first order of the action's change is left to what holds matter up, and the second order is told in the names used here; other names would change it by terms of the size of the tides.
The galaxy, the threshold and Lambda = 0 are held at all times: its own slow change and the universe's expansion are left out.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC14
open LCC1 LCC2 LCC3
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix one)

/-! ## A. A galaxy at rest, and a ripple on it -/

/-- fields at rest. The slices have the metric f^4 (dx^2 + dy^2 + dz^2) and the clock's rate is N = n/f. Every round body can be told so exactly, every body to leading order in its depth. Y = N y: the push's potential. P: its flux per coordinate volume, sqrt(h) P^m. mu: the mean charge, which the threshold reads -/
structure Rest where
  (n f Y : Space → ℝ)
  P : Space → Space
  mu : ℝ

/-- a ripple in every free field. a, d: ripples of n and f. s: ripple of the shape of the slices, with no trace. b: drift, l: helper, u, p: ripples of Y and P, x j: how far matter of kind j is moved -/
structure Rip (k : ℕ) where
  (a d : Event → ℝ)
  s : Event → Shape
  (b l : Event → Space)
  u : Event → ℝ
  p : Event → Space
  x : Fin k → Event → Space

variable {k : ℕ}

/-- with r times the ripple G on S: the size f, the metric of the slices, the clock's rate N -/
noncomputable def size (S : Rest) (G : Rip k) (r : ℝ) (e : Event) : ℝ := S.f (place e) + r * G.d e
noncomputable def shape (S : Rest) (G : Rip k) (r : ℝ) (e : Event) : Shape := fun i j => size S G r e ^ 4 * ((if i = j then 1 else 0) + r * G.s e i j)
noncomputable def tick (S : Rest) (G : Rip k) (r : ℝ) (e : Event) : ℝ := (S.n (place e) + r * G.a e) / size S G r e
/-- r times the ripple G on S, as fields of the whole action -/
noncomputable def world (S : Rest) (G : Rip k) (r : ℝ) : World k where
  g e := mix (tick S G r e) (r • G.b e) (shape S G r e)
  y e := (S.Y (place e) + r * G.u e) / tick S G r e
  nu _ := 0
  kap _ := 0
  mu _ := S.mu
  P e := (√(Matrix.of (shape S G r e)).det)⁻¹ • (S.P (place e) + r • G.p e)
  Q _ := 0
  Z _ := 0
  Xi _ := 0
  v j e := r • G.x j e

/-- the change of the whole action from r G to r G' -/
noncomputable def shift (w : Law) (K : Fin k → Kind) (S : Rest) (G G' : Rip k) (r : ℝ) : ℝ :=
  ∫ e, (LCC11.dens w K (world S G' r) (fun z => r • G'.l z) e - LCC11.dens w K (world S G r) (fun z => r • G.l z) e)
/-- its second order (the part even in r) comes to v -/
def Comes (w : Law) (K : Fin k → Kind) (S : Rest) (G G' : Rip k) (v : ℝ) : Prop := Tendsto (fun r : ℝ => (shift w K S G G' r + shift w K S G G' (-r)) / (2 * r ^ 2)) (𝓝[≠] 0) (𝓝 v)

/-! ### How smooth. Z: the places where something sets in or ends (the push, the calm charge, the matter): closed and without volume. J: a stretch of times -/

section
variable (Z : Set Space) (J : Set ℝ) {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
/-- smooth off Z, and bounded on bounded pieces: it may jump at Z -/
def Jump (F : Event → E) : Prop := (∀ e, e 0 ∈ J → place e ∉ Z → ContDiffAt ℝ ∞ F e) ∧ ∀ C ⊆ {e : Event | e 0 ∈ J}, IsCompact C → ∃ B, ∀ e ∈ C, ‖F e‖ ≤ B
/-- smooth off Z, and its values change no faster than distance times a number: its slopes may jump at Z -/
def Kink (F : Event → E) : Prop := (∀ e, e 0 ∈ J → place e ∉ Z → ContDiffAt ℝ ∞ F e) ∧ LocallyLipschitzOn {e : Event | e 0 ∈ J} F
/-- smooth off Z, and it has slopes everywhere, which do the same: only its second slopes may jump at Z -/
def Soft (F : Event → E) : Prop := (∀ e, e 0 ∈ J → place e ∉ Z → ContDiffAt ℝ ∞ F e) ∧ (∀ e, e 0 ∈ J → DifferentiableAt ℝ F e) ∧ LocallyLipschitzOn {e : Event | e 0 ∈ J} (fderiv ℝ F)
end

/-- the galaxy: clock running, size above zero, matter within a bounded piece of space; off Z the flux is not at the threshold (there the push sets in) and the push not at the edge (there the law begins) -/
structure Home (c : Par) (K : Fin k → Kind) (S : Rest) (Z : Set Space) : Prop where
  closed : IsClosed Z
  thin : volume Z = 0
  low : c.D0 < 1
  n0 : ∀ x, 0 < S.n x
  f0 : ∀ x, 0 < S.f x
  n : Soft Z univ fun e => S.n (place e)
  f : Soft Z univ fun e => S.f (place e)
  Y : Soft Z univ fun e => S.Y (place e)
  P : Jump Z univ fun e => S.P (place e)
  M : ∀ j, Jump Z univ fun e => (K j).M (place e)
  m : ∀ j, Jump Z univ fun e => (K j).m (place e)
  ends : ∃ R : ℝ, ∀ j x, R ≤ ‖x‖ → (K j).M x = 0 ∧ (K j).m x = 0
  door : ∀ x, x ∉ Z → ‖S.P x‖ / S.f x ^ 4 ≠ door c
  edge : ∀ x, x ∉ Z → c.slope (‖S.P x‖ / S.f x ^ 4) ≠ c.edge

/-- a ripple, or a change of one, at the times J: smooth as said, so that an edge where matter's density jumps may move (a and d get a kink there), and the place where the push sets in (u has a kink there); its shape is symmetric and has no trace -/
structure Fair (Z : Set Space) (J : Set ℝ) (G : Rip k) : Prop where
  a : Kink Z J G.a
  d : Kink Z J G.d
  s : Soft Z J G.s
  b : Soft Z J G.b
  l : Soft Z J G.l
  u : Kink Z J G.u
  p : Jump Z J G.p
  x : ∀ j, Jump Z J (G.x j)
  v : ∀ j, Jump Z J fun e => (WithLp.toLp 2 fun i => D 0 (fun z => G.x j z i) e : Space)
  sym : ∀ e, e 0 ∈ J → ∀ i j, G.s e i j = G.s e j i
  even : ∀ e, e 0 ∈ J → ∑ i, G.s e i i = 0

/-- G' is G off C -/
def Same (C : Set Event) (G G' : Rip k) : Prop := ∀ e, e ∉ C → G'.a e = G.a e ∧ G'.d e = G.d e ∧ G'.s e = G.s e ∧ G'.b e = G.b e ∧ G'.l e = G.l e ∧ G'.u e = G.u e ∧ G'.p e = G.p e ∧ ∀ j, G'.x j e = G.x j e

/-! ## B. The action of small ripples -/

/-- how fast the ripple shears the slices, 2N times the part of K_ij without trace, over f^4 -/
noncomputable def twist (G : Rip k) (e : Event) (i j : Fin 3) : ℝ := D 0 (fun z => G.s z i j) e - D i.succ (fun z => G.b z j) e - D j.succ (fun z => G.b z i) e + 2 / 3 * one i j (spread G.b e)
/-- how fast it makes them grow, less what the helper takes: the trace of k_ij -/
noncomputable def swell (S : Rest) (G : Rip k) (e : Event) : ℝ :=
  let f := S.f (place e)
  f / S.n (place e) * (6 * D 0 G.d e / f - spread G.b e - 6 * ⟪G.b e, gradient S.f (place e)⟫ / f - 3 * spread G.l e / f ^ 6)
/-- dx/dt of kind j, with the drift -/
noncomputable def gait (G : Rip k) (j : Fin k) (e : Event) : Space := (WithLp.toLp 2 fun i => D 0 (fun z => G.x j z i) e : Space) + G.b e
/-- the part of motion -/
noncomputable def moving (c : Par) (K : Fin k → Kind) (S : Rest) (G : Rip k) (e : Event) : ℝ :=
  let n := S.n (place e); let f := S.f (place e)
  (f ^ 7 / (4 * n) * ∑ i, ∑ j, twist G e i j ^ 2 - 2 / 3 * (n * f ^ 5) * swell S G e ^ 2) / (16 * Real.pi * c.G) + ∑ j, (K j).M (place e) * (f ^ 5 / (2 * n)) * ‖gait G j e‖ ^ 2

/-- the slices' curvature and the clock's slope, to second order, by first slopes -/
noncomputable def bent (S : Rest) (G : Rip k) (e : Event) : ℝ :=
  let n := S.n (place e); let f := S.f (place e); let s := G.s e
  let dn := fun i : Fin 3 => D i.succ (fun z => S.n (place z)) e; let df := fun i : Fin 3 => D i.succ (fun z => S.f (place z)) e
  let da := fun i : Fin 3 => D i.succ G.a e; let dd := fun i : Fin 3 => D i.succ G.d e; let ds := fun m i j : Fin 3 => D m.succ (fun z => G.s z i j) e
  8 * ∑ i, dd i * da i - 8 * ∑ i, ∑ j, s i j * (dn i * dd j + da i * df j)
  + 8 * ∑ i, ∑ j, ((∑ m, s i m * s m j) - one i j (∑ m, ∑ q, s m q ^ 2) / 4) * dn i * df j
  + n * f * ∑ m, ∑ i, ∑ j, (-(ds m i j ^ 2) / 4 + ds m i j * ds i m j / 2)
  - ∑ m, (dn m * G.d e + n * dd m + df m * G.a e + f * da m) * ∑ i, ds i i m
  + ∑ m, (dn m * f + n * df m) * ∑ i, ∑ j, (s i j * ds i m j - s i j * ds m i j + s m i * ds j j i)

/-- the push at x: size of the flux in the slice, energy W, push W', and W'' (nothing where there is no push) -/
noncomputable def load (S : Rest) (x : Space) : ℝ := ‖S.P x‖ / S.f x ^ 4
noncomputable def rise (c : Par) (S : Rest) (x : Space) : ℝ := if c.slope (load S x) = 0 then 0 else stiff c (c.slope (load S x))
/-- the ripple of the size of the flux, along it; and the ripple across it -/
noncomputable def pull (S : Rest) (G : Rip k) (e : Event) : ℝ :=
  let v := dir (S.P (place e))
  ⟪v, G.p e⟫ / S.f (place e) ^ 4 + load S (place e) * ((∑ i, ∑ j, G.s e i j * v i * v j) / 2 - 4 * G.d e / S.f (place e))
noncomputable def veer (S : Rest) (G : Rip k) (e : Event) : Space := (S.f (place e) ^ 4)⁻¹ • (G.p e - ⟪dir (S.P (place e)), G.p e⟫ • dir (S.P (place e)))
/-- the second order of N sqrt(h) W -/
noncomputable def strain (c : Par) (S : Rest) (G : Rip k) (e : Event) : ℝ :=
  let x := place e; let n := S.n x; let f := S.f x; let v := dir (S.P x); let P := load S x; let q := G.d e / f; let z := pull S G e; let y := veer S G e
  let s1 := ∑ i, ∑ j, G.s e i j * v i * v j; let s2 := ∑ i, ∑ j, G.s e i j ^ 2
  f ^ 5 * (G.a e * (5 * c.W P * q + c.slope P * z)
    + n * (10 * c.W P * q ^ 2 - c.W P * s2 / 4 + rise c S x * z ^ 2 / 2
      + c.slope P * (‖y‖ ^ 2 / (2 * P) + (∑ i, ∑ j, G.s e i j * v i * y j) + s1 * z / 2 + q * z + P * (2 * q * s1 - 3 / 8 * s1 ^ 2 + s2 / 4 - 6 * q ^ 2))))

/-- the slope of the slope of a function of place, along v twice -/
noncomputable def twice (F : Space → ℝ) (x v : Space) : ℝ := fderiv ℝ (fun z => fderiv ℝ F z v) x v
/-- the ripple of the clock's rate N = n/f -/
noncomputable def beat (S : Rest) (G : Rip k) (e : Event) : ℝ := G.a e / S.f (place e) - S.n (place e) * G.d e / S.f (place e) ^ 2
/-- the part of place -/
noncomputable def holding (c : Par) (K : Fin k → Kind) (S : Rest) (G : Rip k) (e : Event) : ℝ :=
  -bent S G e / (16 * Real.pi * c.G) - ⟪G.p e, grad G.u e⟫ + strain c S G e
  + ∑ j, ((K j).M (place e) * (twice (fun x => S.n x / S.f x) (place e) (G.x j e) / 2 + ⟪G.x j e, grad (beat S G) e⟫ - G.d e / S.f (place e) * beat S G e)
      + (K j).m (place e) * (K j).f * (twice S.Y (place e) (G.x j e) / 2 + ⟪G.x j e, grad G.u e⟫))

/-- S1. WHERE THE RIPPLE'S ACTION COMES FROM. On every such galaxy, weak or not, the second order of the whole action's change between any two ripples that differ in a bounded piece of space-time comes to the change of moving - holding. (Lambda = 0: a body in open space) -/
def S1 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (J : Set ℝ) (G G' : Rip k) (C : Set Event),
  w.Lam = 0 → Home (w.par S.mu) K S Z → IsOpen J → Fair Z J G → Fair Z J G' → IsCompact C → C ⊆ {e | e 0 ∈ J} → Same C G G' →
  Comes w K S G G' (∫ e, ((moving (w.par S.mu) K S G' e - holding (w.par S.mu) K S G' e) - (moving (w.par S.mu) K S G e - holding (w.par S.mu) K S G e)))

/-! ## C. What the action allows -/

/-- a change of the fields: as smooth as a ripple, zero outside a bounded piece of space-time within the times J -/
def Bump (Z : Set Space) (J : Set ℝ) (X : Rip k) : Prop :=
  Fair Z J X ∧ ∃ C, IsCompact C ∧ C ⊆ {e | e 0 ∈ J} ∧ ∀ e, e ∉ C → X.a e = 0 ∧ X.d e = 0 ∧ X.s e = 0 ∧ X.b e = 0 ∧ X.l e = 0 ∧ X.u e = 0 ∧ X.p e = 0 ∧ ∀ j, X.x j e = 0
/-- G with t times the change X -/
def plus (G X : Rip k) (t : ℝ) : Rip k where
  a e := G.a e + t * X.a e
  d e := G.d e + t * X.d e
  s e := G.s e + t • X.s e
  b e := G.b e + t • X.b e
  l e := G.l e + t • X.l e
  u e := G.u e + t * X.u e
  p e := G.p e + t • X.p e
  x j e := G.x j e + t • X.x j e
/-- G is a small ripple that the action on record allows on S at the times J: however the free fields are changed, the second order of the whole action does not change to first order -/
def Allowed (w : Law) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (J : Set ℝ) (G : Rip k) : Prop :=
  ∀ X : Rip k, Bump Z J X → ∃ v : ℝ → ℝ, (∀ t, Comes w K S G (plus G X t) (v t)) ∧ HasDerivAt v 0 0

/-- how fast F changes at a place that is held: its slope in time alone. Off Z it is D 0 F; at Z, where F may have a kink in space, D 0 F reads 0 -/
noncomputable def ebb (F : Event → ℝ) (e : Event) : ℝ := deriv (fun t : ℝ => F (Fin.cons t fun i : Fin 3 => e i.succ)) (e 0)
/-- how fast every field of G changes -/
noncomputable def rate (G : Rip k) : Rip k where
  a := ebb G.a
  d := ebb G.d
  s e i j := D 0 (fun z => G.s z i j) e
  b e := WithLp.toLp 2 fun i => D 0 (fun z => G.b z i) e
  l e := WithLp.toLp 2 fun i => D 0 (fun z => G.l z i) e
  u := ebb G.u
  p e := WithLp.toLp 2 fun i => D 0 (fun z => G.p z i) e
  x j e := WithLp.toLp 2 fun i => D 0 (fun z => G.x j z i) e

/-- F fades with distance r as 1/r and its slopes in space as 1/r^2, evenly in time on every closed stretch of J -/
def Fades (J : Set ℝ) (F : Event → ℝ) : Prop := ∀ t t', Icc t t' ⊆ J → ∃ B, ∀ e, e 0 ∈ Icc t t' → |F e| ≤ B / (1 + ‖place e‖) ∧ ‖grad F e‖ ≤ B / (1 + ‖place e‖) ^ 2
/-- F fades as 1/r^2 -/
def Drops (J : Set ℝ) (F : Event → ℝ) : Prop := ∀ t t', Icc t t' ⊆ J → ∃ B, ∀ e, e 0 ∈ Icc t t' → |F e| ≤ B / (1 + ‖place e‖) ^ 2
/-- the ripple fades far from the galaxy -/
structure Far (J : Set ℝ) (G : Rip k) : Prop where
  a : Fades J G.a
  d : Fades J G.d
  s : ∀ i j, Fades J fun e => G.s e i j
  s' : ∀ i j, Drops J (D 0 fun e => G.s e i j)
  b : ∀ i, Fades J fun e => G.b e i
  u : Fades J G.u
  p : ∀ i, Drops J fun e => G.p e i

/-- A SMALL RIPPLE AROUND THE GALAXY S, of any length: the action on record allows it; it and its rates in time are smooth as said and fade far away; the helper spreads by nothing far away. The places are told so that the shape's ripple has no slopes that add up (`across`): a gravity wave's shape lies in its own crests.
    By hand: on a galaxy that solves its equations this is only a choice of names, for a ripple that fades fast enough; on any other it is a condition -/
structure Around (w : Law) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (J : Set ℝ) (G : Rip k) : Prop where
  allowed : Allowed w K S Z J G
  fair : Fair Z J G
  fair' : Fair Z J (rate G)
  far : Far J G
  far' : Far J (rate G)
  helper : ∀ t ∈ J, Tendsto (fun x : Space => spread G.l (Fin.cons t fun i => x i)) (cocompact Space) (𝓝 0)
  across : ∀ e, e 0 ∈ J → ∀ j, ∑ i : Fin 3, D i.succ (fun z => G.s z i j) e = 0

/-! ## D. A weak galaxy -/

/-- a way to weigh places: w squared times any function squared adds up to no more than four times its slopes squared -/
def Holds (w : Space → ℝ) : Prop := Continuous w ∧ (∀ x, 0 < w x) ∧ ∀ F : Space → ℝ, (∃ q, LipschitzWith q F) → HasCompactSupport F → ∫ x, (w x * F x) ^ 2 ≤ 4 * ∫ x, ‖gradient F x‖ ^ 2

/-- S2. SUCH WEIGHTS: (a) one over the distance from any one place, rounded off within any length q; (b) any mean of two of them, in squares, so any number of centres -/
def S2 : Prop := (∀ (x0 : Space) (q : ℝ), 0 < q → Holds fun x => (√(q ^ 2 + ‖x - x0‖ ^ 2))⁻¹) ∧
  ∀ (w w' : Space → ℝ) (t : ℝ), Holds w → Holds w' → 0 ≤ t → t ≤ 1 → Holds fun x => √(t * w x ^ 2 + (1 - t) * w' x ^ 2)

/-- THE GALAXY IS WEAK: its depth, and its pull, its push and its flux times the distance (one over w), and 4 pi G times its density times the distance squared, are at most ep, a thousandth, in units of light's speed squared; by numbers ep is under 10^-5 for the smooth fields of galaxies of 10^7 to 10^12 suns. Near a neutron star or a black hole it is not small.
    ep2: ep is small beside the root of the push rule's small number eps (0.003 on record, so ep = 0.001 will do). la: the pace at which matter falls together: 4 pi G times its density, and the tides, are at most la squared, everywhere. Far away the slopes and the flux fade as 1/r^2 -/
structure Weak (c : Par) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (w : Space → ℝ) (ep la : ℝ) : Prop where
  home : Home c K S Z
  weight : Holds w
  ep0 : 0 < ep
  ep1 : ep ≤ 1 / 1000
  ep2 : 1000 * ep ^ 2 ≤ c.eps
  eps1 : c.eps ≤ 1
  la0 : 0 ≤ la
  n : ∀ x, |S.n x - 1| ≤ ep ∧ ‖gradient S.n x‖ ≤ ep * w x
  f : ∀ x, |S.f x - 1| ≤ ep ∧ ‖gradient S.f x‖ ≤ ep * w x
  P : ∀ x, 4 * Real.pi * c.G * ‖S.P x‖ ≤ ep * w x ∧ c.slope (load S x) ≤ ep * w x
  M : ∀ j x, 0 ≤ (K j).M x
  M1 : ∀ x, 4 * Real.pi * c.G * ∑ j, (K j).M x ≤ ep * w x ^ 2 ∧ 4 * Real.pi * c.G * ∑ j, (K j).M x ≤ la ^ 2
  m : ∃ B : ℝ, ∀ j x, |(K j).m x * (K j).f| ≤ B * (K j).M x
  tide : ∀ j x v, x ∉ Z → |(K j).M x * twice (fun x => S.n x / S.f x) x v + (K j).m x * (K j).f * twice S.Y x v| ≤ (K j).M x * (la ^ 2 * ‖v‖ ^ 2)
  far : ∃ B : ℝ, ∀ x, ‖gradient S.n x‖ ≤ B / (1 + ‖x‖) ^ 2 ∧ ‖gradient S.f x‖ ≤ B / (1 + ‖x‖) ^ 2 ∧ ‖S.P x‖ ≤ B / (1 + ‖x‖) ^ 2

/-! ## E. Two waves, matter, and nothing else -/

/-- summed over the slice of time t -/
noncomputable def total (F : Event → ℝ) (t : ℝ) : ℝ := ∫ x : Space, F (Fin.cons t fun i => x i)

/-- S3. IT HAS A STORE THAT IS KEPT: moving + holding, summed over the slice, is the same at all times -/
def S3 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (h : Space → ℝ) (ep la : ℝ) (J : Set ℝ) (G : Rip k), w.Lam = 0 → Weak (w.par S.mu) K S Z h ep la → IsOpen J → J.OrdConnected →
  Around w K S Z J G → ∀ t ∈ J, ∀ t' ∈ J, total (fun e => moving (w.par S.mu) K S G e + holding (w.par S.mu) K S G e) t = total (fun e => moving (w.par S.mu) K S G e + holding (w.par S.mu) K S G e) t'

/-- S4. NOTHING ELSE, AT ANY LENGTH. Two ripples around the same weak galaxy that agree at one moment in the shape s and in how fast it changes (gravity's two waves: symmetric, no trace, nothing along the way they run; LCC11's S6 counts them), and in where matter is and how fast it moves,
    agree at all times, before and after, in every field that anything can feel: the clock's rate, the size of space, its shape, the drift, the helper's spreading, the push's slope, matter, and, where there is a push, its flux.
    So at every moment all these are fixed by the two waves and by matter: neither the clock nor the push nor the helper has a start of its own.
    This says that there is no more than one such ripple for each start, not that there is one: that is shown here only with no galaxy (S6) and on a thin cloud (S7) -/
def S4 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (h : Space → ℝ) (ep la : ℝ) (J : Set ℝ) (G G' : Rip k), w.Lam = 0 → Weak (w.par S.mu) K S Z h ep la → IsOpen J → J.OrdConnected →
  Around w K S Z J G → Around w K S Z J G' → ∀ t ∈ J,
  (∀ e, e 0 = t → G'.s e = G.s e ∧ (rate G').s e = (rate G).s e ∧ (place e ∉ Z → ∀ j, (K j).M (place e) ≠ 0 → G'.x j e = G.x j e ∧ (rate G').x j e = (rate G).x j e)) →
  ∀ e, e 0 ∈ J → (G'.a e = G.a e ∧ G'.d e = G.d e ∧ G'.s e = G.s e ∧ G'.b e = G.b e ∧ spread G'.l e = spread G.l e) ∧
    (place e ∉ Z → grad G'.u e = grad G.u e ∧ (∀ j, (K j).M (place e) ≠ 0 → G'.x j e = G.x j e) ∧ ((w.par S.mu).slope (load S (place e)) ≠ 0 → G'.p e = G.p e))

/-- how much ripple there is at e: the shear of the slices, the slopes of their shape, the push's ripple weighed as its energy is, and matter's motion and place. No part is negative -/
noncomputable def bulk (c : Par) (K : Fin k → Kind) (S : Rest) (la : ℝ) (G : Rip k) (e : Event) : ℝ :=
  let x := place e
  ∑ i, ∑ j, twist G e i j ^ 2 + ∑ m : Fin 3, ∑ i, ∑ j, D m.succ (fun z => G.s z i j) e ^ 2
  + 16 * Real.pi * c.G * (rise c S x * pull S G e ^ 2 + c.slope (load S x) / load S x * ‖veer S G e‖ ^ 2 + ∑ j, (K j).M x * (‖gait G j e‖ ^ 2 + la ^ 2 * ‖G.x j e‖ ^ 2))
/-- slopes of the ripples of n = N f, of the size f and of the drift -/
noncomputable def lean (G : Rip k) (e : Event) : ℝ := ‖grad G.a e‖ ^ 2 + ‖grad G.d e‖ ^ 2 + ∑ i : Fin 3, ∑ j : Fin 3, D i.succ (fun z => G.b z j) e ^ 2

/-- S5. NO RIPPLE, LONG OR SHORT, GROWS AT MORE THAN TWICE THE PACE la. (a) The sum of `bulk`, which is quadratic in the ripple, over the slice is finite and rises by no more than 12 times e^(4 la t) in the time t, forward or back; 1/la is the time in which matter falls together where it is densest. The ripple's length does not enter.
    If there is no matter anywhere, la may be zero, and `bulk` never passes 12 times what it was. (b) At every moment the slopes of n, of the size and of the drift add up to no more than `bulk` does.
    This is no proof that a galaxy is steady: over a galaxy's age e^(4 la t) is huge. It shuts out what grows faster than matter can fall -/
def S5 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (h : Space → ℝ) (ep la : ℝ) (J : Set ℝ) (G : Rip k), w.Lam = 0 → Weak (w.par S.mu) K S Z h ep la → IsOpen J → J.OrdConnected →
  Around w K S Z J G →
  (∀ t ∈ J, Integrable (fun x : Space => bulk (w.par S.mu) K S la G (Fin.cons t fun i => x i)) ∧ Integrable fun x : Space => lean G (Fin.cons t fun i => x i)) ∧
  (∀ t ∈ J, ∀ t' ∈ J, total (bulk (w.par S.mu) K S la G) t' ≤ 12 * Real.exp (4 * la * |t' - t|) * total (bulk (w.par S.mu) K S la G) t) ∧
  ∀ t ∈ J, total (lean G) t ≤ total (bulk (w.par S.mu) K S la G) t

/-- no galaxy: flat space, no push, no matter -/
def empty (mu : ℝ) : Rest := ⟨fun _ => 1, fun _ => 1, fun _ => 0, fun _ => 0, mu⟩

/-- S6. WITH NO GALAXY: (a) nothing but gravity's waves is left, besides a flux that nothing feels (F4) and the part of the helper that does not spread; they pass at light's speed; (b) they are there -/
def S6 : Prop := ∀ (w : Law) (K : Fin 0 → Kind) (mu : ℝ), w.Lam = 0 → (w.par mu).D0 < 1 →
  (∀ (J : Set ℝ) (G : Rip 0), IsOpen J → J.OrdConnected → Around w K (empty mu) ∅ J G → ∀ e, e 0 ∈ J → G.a e = 0 ∧ G.d e = 0 ∧ G.b e = 0 ∧ spread G.l e = 0 ∧ grad G.u e = 0 ∧
    ∀ i j, D 0 (D 0 fun z => G.s z i j) e = lap (fun z => G.s z i j) e) ∧
  ∃ G : Rip 0, Around w K (empty mu) ∅ univ G ∧ ∃ e i j, G.s e i j ≠ 0

/-- S7. ON A THIN CLOUD THERE IS ONE: a weak cloud of matter, held at rest, and a ripple around it that is no wave: matter turns and drags the drift along -/
def S7 : Prop := ∃ (w : Law) (K : Fin 1 → Kind) (h : Space → ℝ) (ep la : ℝ) (G : Rip 1), w.Lam = 0 ∧ Weak (w.par 0) K (empty 0) ∅ h ep la ∧ Around w K (empty 0) ∅ univ G ∧ (∀ e, G.s e = 0) ∧ ∃ e, G.b e ≠ 0

/-! ## F. Altered statements, each to be proved false -/

/-- F1. No gravity wave either -/
def F1 : Prop := ∀ (w : Law) (K : Fin 0 → Kind) (mu : ℝ) (G : Rip 0), w.Lam = 0 → (w.par mu).D0 < 1 → Around w K (empty mu) ∅ univ G → ∀ e i j, G.s e i j = 0
/-- F2. The waves pass at twice light's speed -/
def F2 : Prop := ∀ (w : Law) (K : Fin 0 → Kind) (mu : ℝ) (G : Rip 0), w.Lam = 0 → (w.par mu).D0 < 1 → Around w K (empty mu) ∅ univ G → ∀ e i j, D 0 (D 0 fun z => G.s z i j) e = 2 ^ 2 * lap (fun z => G.s z i j) e
/-- F3. S4 for ripples that need not fade: the drift is fixed all the same -/
def F3 : Prop := ∀ (w : Law) (K : Fin 0 → Kind) (mu : ℝ) (G G' : Rip 0), w.Lam = 0 → (w.par mu).D0 < 1 →
  (∀ H ∈ ({G, G'} : Set (Rip 0)), Allowed w K (empty mu) ∅ univ H ∧ Fair ∅ univ H ∧ Fair ∅ univ (rate H) ∧ (∀ t : ℝ, Tendsto (fun x : Space => spread H.l (Fin.cons t fun i => x i)) (cocompact Space) (𝓝 0)) ∧ ∀ e j, ∑ i : Fin 3, D i.succ (fun z => H.s z i j) e = 0) →
  (∀ e, e 0 = 0 → G'.s e = G.s e ∧ (rate G').s e = (rate G).s e) → ∀ e, G'.b e = G.b e
/-- F4. S4 with the flux fixed everywhere, also where there is no push -/
def F4 : Prop := ∀ (w : Law) (K : Fin 0 → Kind) (mu : ℝ) (G G' : Rip 0), w.Lam = 0 → (w.par mu).D0 < 1 → Around w K (empty mu) ∅ univ G → Around w K (empty mu) ∅ univ G' →
  (∀ e, e 0 = 0 → G'.s e = G.s e ∧ (rate G').s e = (rate G).s e) → ∀ e, G'.p e = G.p e
/-- F5. S4 without matter's places and speeds: the two waves alone fix the drift -/
def F5 : Prop := ∀ (w : Law) (K : Fin 1 → Kind) (S : Rest) (Z : Set Space) (h : Space → ℝ) (ep la : ℝ) (G G' : Rip 1), w.Lam = 0 → Weak (w.par S.mu) K S Z h ep la → Around w K S Z univ G → Around w K S Z univ G' →
  (∀ e, e 0 = 0 → G'.s e = G.s e ∧ (rate G').s e = (rate G).s e) → ∀ e, e 0 = 0 → G'.b e = G.b e

end LCC14
