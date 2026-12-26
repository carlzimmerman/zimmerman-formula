import LCC8_Statement
import LCC3_Statement
/-! LCC9, frozen statements: ripples of push and clock in the action on record since 2026-12-25 (STA1's: RFM3's with P^m D_m y -> P^m (D_m y + y a_m), Q^m D_m kap -> Q^m (D_m kap + kap a_m)).
Nothing is proved here: every `def Q... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
c = 1, signs (- + + +). t = e 0 numbers the clock's slices, e 1, e 2, e 3 are the places x. The metric is held flat: how gravity answers a ripple is not in here. Matter and charge are held at rest.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC9
open LCC1 LCC2 LCC3

/-! ## A. The whole action on record, every field a function of time and place -/

/-- V^m a_m for V in the slice, a_m = D_m ln N the clock's acceleration (LCC8's V1) -/
noncomputable def lift (g : Event → Tab) (V : Space) (e : Event) : ℝ := along V (fun z => lapse (g z)) e / lapse (g e)

/-- the action on record per coordinate volume and time: RFM3's (LCC3's `dens`) and the two new terms, y P^m a_m and kap Q^m a_m -/
noncomputable def dens {k : ℕ} (w : Law) (K : Fin k → Kind) (F : World k) (e : Event) : ℝ :=
  LCC3.dens w K F e + vol (F.g e) * (F.y e * lift F.g (F.P e) e + F.kap e * lift F.g (F.Q e) e)

/-- LCC8's fields at rest as a world; N kap is the number n.kap -/
noncomputable def rest (F : Fields) (n : LCC2.Num) (m : ℝ) : World 2 := { atRest F n m with kap := fun e => n.kap / lapse (F.h (place e)) }

/-- Q1. ONE ACTION: for fields at rest it is the one of LCC8, from which the law of galaxies was proved -/
def Q1 : Prop := ∀ (w : Law) (n : LCC2.Num) (m : ℝ) (rb rc u : Space → ℝ) (F : Fields) (e : Event), w.lam = n.lam → w.Lam = n.Lam →
  (∀ a b, ContDiffAt ℝ 1 (fun x => F.h x a b) (place e)) → DifferentiableAt ℝ F.y (place e) → (∀ x, (F.h x).det < 0) → (∀ x, (F.h x)⁻¹ 0 0 < 0) →
  dens w ![⟨rb, fun _ => 0, 0⟩, ⟨fun x => rc x * (1 + u x), rc, 1⟩] (rest F n m) e = LCC8.act (w.par m) n m rb rc u F (place e)

/-! ## B. A ripple on flat space-time -/

/-- slopes in space, and the spreading of a vector -/
noncomputable def grad (F : Event → ℝ) (e : Event) : Space := WithLp.toLp 2 fun i : Fin 3 => D i.succ F e
noncomputable def spread (V : Event → Space) (e : Event) : ℝ := ∑ i : Fin 3, D i.succ (fun z => V z i) e

/-- T e: the time, by clocks at rest, at which slice t passes the place x. Y = N y: the push's potential as it is felt at rest. P: the push's flux through places at rest -/
structure Rip where
  (T Y : Event → ℝ)
  P : Event → Space

/-- sqrt(1 - tilt^2); the tilt of the slices is grad T -/
noncomputable def root (F : Rip) (e : Event) : ℝ := √(1 - ‖grad F.T e‖ ^ 2)
/-- flat space-time, -dT^2 + dx^2, told in the numbers e -/
noncomputable def told (T : Event → ℝ) (e : Event) : Tab :=
  let J : Tab := Matrix.of fun a c => D c (fun x : Event => if a = 0 then T x else x a) e
  J.transpose * eta * J
/-- the ripple as fields of the action. mu0: the mean charge, which the threshold reads; the other uniform fields are held at zero -/
noncomputable def world (k : ℕ) (mu0 : ℝ) (F : Rip) : World k where
  g := told F.T
  y e := F.Y e / lapse (told F.T e)
  nu _ := 0
  kap _ := 0
  mu _ := mu0
  P e := (root F e)⁻¹ • F.P e
  Q _ := 0
  Z _ := 0
  Xi _ := 0
  v _ _ := 0

/-- the size of the flux in the slice -/
noncomputable def size (F : Rip) (e : Event) : ℝ := √(‖F.P e‖ ^ 2 - ⟪F.P e, grad F.T e⟫ ^ 2) / root F e
/-- the spreading of the slices, div n -/
noncomputable def theta (F : Rip) (e : Event) : ℝ := spread (fun z => (root F z)⁻¹ • grad F.T z) e
/-- what a ripple costs, per volume and time at rest: the push's field energy and the clock's own -/
noncomputable def cost (c : Par) (lam : ℝ) (F : Rip) (e : Event) : ℝ := c.W (size F e) + lam / (16 * Real.pi * c.G) * theta F e ^ 2
/-- the action of push and clock, with calm charge rc at rest -/
noncomputable def act (c : Par) (lam : ℝ) (rc : Space → ℝ) (F : Rip) (e : Event) : ℝ := ⟪F.P e, grad F.Y e⟫ - D 0 F.T e * cost c lam F e - rc (place e) * F.Y e

/-! ## C. Ripples of any size and any shape, in a box as large as you like -/

/-- the box: all times, places from 0 to L in each direction. And the places alone -/
def slab (L : ℝ) : Set Event := {e | ∀ i : Fin 3, e i.succ ∈ Icc 0 L}
def cube (L : ℝ) : Set (Fin 3 → ℝ) := Icc 0 fun _ => L
/-- the sides of the box are glued: what leaves on one side comes in on the other -/
def Glued (L : ℝ) {E : Type*} (f : Event → E) : Prop := ∀ (e : Event) (i : Fin 3), f (e + L • Pi.single i.succ 1) = f e
/-- smooth at the times J -/
def Fine (J : Set ℝ) {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (f : Event → E) : Prop := ∀ e, e 0 ∈ J → ContDiffAt ℝ ∞ f e
/-- a change of a field: smooth, fitting the box, and only within a stretch of the times J -/
def Try (J : Set ℝ) (L : ℝ) {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (f : Event → E) : Prop :=
  ContDiff ℝ ∞ f ∧ Glued L f ∧ ∃ a b, Icc a b ⊆ J ∧ ∀ e, e 0 ∉ Icc a b → f e = 0

/-- Q2. WHERE THE RIPPLE'S ACTION COMES FROM, with no limit taken. (a) On flat space-time, matter Mb and calm charge rc of rest mass Mc at rest, the action on record is gravity's and Lambda's part,
    a part D_0 T times something that does not change in time (no change of the slices feels it), and `act`. (b) Flat space-time told by any clock has no curvature, and gravity's part, summed up, does not change
    with the slices: not for changes within a bounded piece of space-time, and not in the box -/
def Q2 : Prop :=
  (∀ (w : Law) (mu0 : ℝ) (Mb Mc rc : Space → ℝ) (F : Rip) (e : Event), ContDiffAt ℝ ∞ F.T e → DifferentiableAt ℝ F.Y e → 0 < D 0 F.T e → ‖grad F.T e‖ < 1 →
    dens w ![⟨Mb, fun _ => 0, 0⟩, ⟨Mc, rc, 1⟩] (world 2 mu0 F) e = Lag (told F.T e) (slopes (told F.T) e) / (16 * Real.pi * w.c.G)
      - D 0 F.T e * (w.Lam / (8 * Real.pi * w.c.G) + Mb (place e) + Mc (place e)) + act (w.par mu0) w.lam rc F e) ∧
  (∀ (T : Event → ℝ) (e : Event), ContDiffAt ℝ ∞ T e → 0 < D 0 T e → Scal (told T) e = 0) ∧
  (∀ (T T' : Event → ℝ) (C : Set Event), ContDiff ℝ ∞ T → ContDiff ℝ ∞ T' → (∀ e, 0 < D 0 T e) → (∀ e, 0 < D 0 T' e) → IsCompact C → (∀ e, e ∉ C → T' e = T e) →
    ∫ e, (Lag (told T' e) (slopes (told T') e) - Lag (told T e) (slopes (told T) e)) = 0) ∧
  ∀ (T T' : Event → ℝ) (J : Set ℝ) (L a b : ℝ), IsOpen J → 0 < L → Icc a b ⊆ J → Fine J T → Fine J T' → (∀ e, e 0 ∈ J → 0 < D 0 T e ∧ 0 < D 0 T' e) →
    Glued L (fun e => T e - e 0) → Glued L (fun e => T' e - e 0) → (∀ e, e 0 ∉ Icc a b → T' e = T e) →
    ∫ e in slab L, (Lag (told T' e) (slopes (told T') e) - Lag (told T e) (slopes (told T) e)) = 0

/-- the change of the action in the box, no charge in it -/
noncomputable def change (c : Par) (lam L : ℝ) (F F' : Rip) : ℝ := ∫ e in slab L, (act c lam 0 F' e - act c lam 0 F e)

/-- the action does not change to first order when the clock's reading, the push's potential or its flux is changed -/
structure Rides (c : Par) (lam L : ℝ) (J : Set ℝ) (F : Rip) : Prop where
  clock : ∀ f : Event → ℝ, Try J L f → HasDerivAt (fun r : ℝ => change c lam L F { F with T := fun e => F.T e + r * f e }) 0 0
  potential : ∀ f : Event → ℝ, Try J L f → HasDerivAt (fun r : ℝ => change c lam L F { F with Y := fun e => F.Y e + r * f e }) 0 0
  flux : ∀ V : Event → Space, Try J L V → HasDerivAt (fun r : ℝ => change c lam L F { F with P := fun e => F.P e + r • V e }) 0 0

/-- the flux that belongs to a slope s of the push's potential; the threshold; and the flux of an even slope b -/
noncomputable def carry (c : Par) (s : ℝ) : ℝ := c.a0 / (4 * Real.pi * c.G) * flux c.D0 c.eps (s / c.a0)
noncomputable def door (c : Par) : ℝ := c.a0 * c.D0 / (4 * Real.pi * c.G)
noncomputable def calm (c : Par) (b : Space) : Space := (carry c ‖b‖ / ‖b‖) • b

/-- a ripple of any size and shape on an even push of slope b: smooth, the clock runs forward everywhere, the slices are tilted less than light. Nothing is taken to be small -/
structure Ripple (L : ℝ) (b : Space) (J : Set ℝ) (F : Rip) : Prop where
  T : Fine J F.T
  Y : Fine J F.Y
  P : Fine J F.P
  runs : ∀ e, e 0 ∈ J → 0 < D 0 F.T e
  tilts : ∀ e, e 0 ∈ J → ‖grad F.T e‖ < 1
  glueT : Glued L fun e => F.T e - e 0
  glueY : Glued L fun e => F.Y e - ⟪b, place e⟫
  glueP : Glued L F.P

/-- the energy of the ripple above rest, per volume -/
noncomputable def above (c : Par) (lam : ℝ) (b : Space) (F : Rip) (e : Event) : ℝ := cost c lam F e - c.W ‖calm c b‖ - ⟪b, F.P e - calm c b⟫
/-- how strongly the flux is held to its place; nothing at p = 0 -/
noncomputable def hold (c : Par) (p : ℝ) : ℝ := 4 * Real.pi * c.G / (1 + c.eps) * ((p - door c) / p)

/-- Q3. RIPPLES OF ANY SIZE AND SHAPE STAY BOUNDED in flux and spreading, summed over the box, for as long as they last (smooth, tilted less than light). (a) Its energy above rest, summed over the box, is the same at all times. (b) At every place it is at least a positive number times the square of
    the ripple in the flux, plus the clock's part. (c) So both, summed over the box, stay below what the ripple had at any one time. (d) If it had nothing, there is no ripple in the flux and the slices do not spread.
    Not said: the tilt itself is not bounded by this; at lam = 0 slices can be tilted at no cost, along the push -/
def Q3 : Prop := ∀ (c : Par) (lam L : ℝ) (b : Space) (J : Set ℝ) (F : Rip), 0 ≤ lam → 0 < L → b ≠ 0 → IsOpen J → J.OrdConnected → Ripple L b J F → Rides c lam L J F →
  (∀ t ∈ J, ∀ t' ∈ J, ∫ x in cube L, above c lam b F (Fin.cons t x) = ∫ x in cube L, above c lam b F (Fin.cons t' x)) ∧
  0 < hold c ‖calm c b‖ ∧ (∀ e, e 0 ∈ J → hold c ‖calm c b‖ / 2 * ‖F.P e - calm c b‖ ^ 2 + lam / (16 * Real.pi * c.G) * theta F e ^ 2 ≤ above c lam b F e) ∧
  (∀ t ∈ J, ∀ t' ∈ J, hold c ‖calm c b‖ / 2 * (∫ x in cube L, ‖F.P (Fin.cons t x) - calm c b‖ ^ 2) + lam / (16 * Real.pi * c.G) * (∫ x in cube L, theta F (Fin.cons t x) ^ 2)
    ≤ ∫ x in cube L, above c lam b F (Fin.cons t' x)) ∧
  ∀ t ∈ J, ∫ x in cube L, above c lam b F (Fin.cons t x) = 0 → ∀ e, e 0 ∈ J → F.P e = calm c b ∧ (0 < lam → theta F e = 0)

/-! ## D. A whole galaxy -/

/-- the cost at one moment, the slice given by its time T x at each place -/
noncomputable def costAt (c : Par) (lam : ℝ) (T : Space → ℝ) (P : Space → Space) (x : Space) : ℝ := cost c lam ⟨fun e => T (place e), 0, fun e => P (place e)⟩ (Fin.cons 0 fun i => x i)

/-- Q4. REST COSTS LEAST, for a whole galaxy of any shape. Y0, P0: potential and flux of calm charge at rest. Bend the slices and stir the flux in any way within a ball, the charge held where it is (div V = 0):
    the energy, summed over space, goes up by at least so much. This compares energies at one moment; that the energy is kept while time goes on is said for the box only, Q3 -/
def Q4 : Prop := ∀ (c : Par) (lam : ℝ) (Y0 T : Space → ℝ) (P0 V : Space → Space), 0 ≤ lam → (∃ K, LipschitzWith K Y0) → Measurable P0 → (∃ B : ℝ, ∀ x, ‖P0 x‖ ≤ B) → (∀ᵐ x, gradient Y0 x = c.w (P0 x)) →
  Par.Test V → (∀ x, ∑ i : Fin 3, fderiv ℝ (fun z => V z i) x (EuclideanSpace.single i 1) = 0) → ContDiff ℝ ∞ T → (∃ t0 : ℝ, HasCompactSupport fun x => T x - t0) → (∀ x, ‖gradient T x‖ < 1) →
  ∫ x, (max 0 (hold c ‖P0 x‖) / 2 * ‖V x‖ ^ 2 + lam / (16 * Real.pi * c.G) * theta ⟨fun e => T (place e), 0, 0⟩ (Fin.cons 0 fun i => x i) ^ 2) ≤ ∫ x, (costAt c lam T (fun x => P0 x + V x) x - c.W ‖P0 x‖)

/-! ## E. Small ripples: their equations, out of the action -/

/-- the even push of slope b with r times the ripple G on it -/
noncomputable def stir (c : Par) (b : Space) (G : Rip) (r : ℝ) : Rip := ⟨fun e => e 0 + r * G.T e, fun e => ⟪b, place e⟫ + r * G.Y e, fun e => calm c b + r • G.P e⟩

/-- the change of the action from ripple r G to ripple r G', over r^2, comes to l as the ripples get smaller -/
def Comes (c : Par) (lam L : ℝ) (b : Space) (G G' : Rip) (l : ℝ) : Prop := Tendsto (fun r : ℝ => change c lam L (stir c b G r) (stir c b G' r) / r ^ 2) (𝓝[≠] 0) (𝓝 l)
/-- along the ripples S t, which start at G, that limit is there for every t and does not change to first order -/
def Settles (c : Par) (lam L : ℝ) (b : Space) (G : Rip) (S : ℝ → Rip) : Prop := ∃ l : ℝ → ℝ, (∀ t, Comes c lam L b G (S t) (l t)) ∧ HasDerivAt l 0 0

/-- G is a small ripple that the action allows -/
structure Small (c : Par) (lam L : ℝ) (b : Space) (J : Set ℝ) (G : Rip) : Prop where
  clock : ∀ f : Event → ℝ, Try J L f → Settles c lam L b G fun t => { G with T := fun e => G.T e + t * f e }
  potential : ∀ f : Event → ℝ, Try J L f → Settles c lam L b G fun t => { G with Y := fun e => G.Y e + t * f e }
  flux : ∀ V : Event → Space, Try J L V → Settles c lam L b G fun t => { G with P := fun e => G.P e + t • V e }

/-- the direction of the push -/
noncomputable def dir (b : Space) : Space := ‖b‖⁻¹ • b
/-- ds/dP, how fast the slope rises with the flux -/
noncomputable def stiff (c : Par) (s : ℝ) : ℝ := 4 * Real.pi * c.G / ((if c.edge < s then (c.a0 / (c.a0 + s)) ^ 2 else 0) + c.eps)
/-- slopes twice in space, summed; and along the push -/
noncomputable def lap (F : Event → ℝ) (e : Event) : ℝ := ∑ i : Fin 3, D i.succ (D i.succ F) e
noncomputable def lapB (b : Space) (F : Event → ℝ) (e : Event) : ℝ := ∑ i : Fin 3, ∑ j : Fin 3, dir b i * dir b j * D i.succ (D j.succ F) e

/-- the equations of small ripples: no charge moves; slope and flux belong together by the push's rule, the clock's rate counted; and what the clock pays for its bending -/
structure Obeys (c : Par) (lam : ℝ) (b : Space) (J : Set ℝ) (G : Rip) : Prop where
  charge : ∀ e, e 0 ∈ J → spread G.P e = 0
  push : ∀ e, e 0 ∈ J → grad G.Y e = (‖b‖ * D 0 G.T e + stiff c ‖b‖ * ⟪G.P e, dir b⟫) • dir b + (‖b‖ / carry c ‖b‖) • (G.P e - ⟪G.P e, dir b⟫ • dir b)
  clock : ∀ e, e 0 ∈ J → ‖b‖ * D 0 (fun z => ⟪G.P z, dir b⟫) e + carry c ‖b‖ * ‖b‖ * (lap G.T e - lapB b G.T e) - lam / (8 * Real.pi * c.G) * lap (lap G.T) e = 0

/-- a ripple that fits the box -/
structure Fits (L : ℝ) (J : Set ℝ) (G : Rip) : Prop where
  T : Fine J G.T
  Y : Fine J G.Y
  P : Fine J G.P
  glueT : Glued L G.T
  glueY : Glued L G.Y
  glueP : Glued L G.P

/-- Q5. THE EQUATIONS OF SMALL RIPPLES, of any shape: the action allows a small ripple if and only if they hold. `stiff` is the slope of the push's rule there; the pull b is not the one at which the push sets in -/
def Q5 : Prop := ∀ (c : Par) (lam L : ℝ) (b : Space) (J : Set ℝ) (G : Rip), c.D0 < 1 → 0 < L → b ≠ 0 → ‖b‖ ≠ c.edge → IsOpen J → Fits L J G →
  HasDerivAt c.slope (stiff c ‖b‖) (carry c ‖b‖) ∧ (Small c lam L b J G ↔ Obeys c lam b J G)

/-! ## F. Small ripples do not grow -/

/-- the energy of a small ripple: flux along the push, flux across it, tilt of the slices across it, their bending -/
noncomputable def store (c : Par) (lam : ℝ) (b : Space) (G : Rip) (e : Event) : ℝ :=
  stiff c ‖b‖ / 2 * ⟪G.P e, dir b⟫ ^ 2 + ‖b‖ / carry c ‖b‖ / 2 * (‖G.P e‖ ^ 2 - ⟪G.P e, dir b⟫ ^ 2)
  + carry c ‖b‖ * ‖b‖ / 2 * (‖grad G.T e‖ ^ 2 - ⟪grad G.T e, dir b⟫ ^ 2) + lam / (16 * Real.pi * c.G) * lap G.T e ^ 2

/-- Q6. SMALL RIPPLES OF ANY SHAPE STAY BOUNDED in flux and bending, summed over the box: their energy is kept, no part of it can be negative, and so flux and bending stay below what the ripple had at any one time.
    Not bounded: a clock that runs a little faster or slower everywhere alike, with even flux (no wave) -/
def Q6 : Prop := ∀ (c : Par) (lam L : ℝ) (b : Space) (J : Set ℝ) (G : Rip), c.D0 < 1 → 0 ≤ lam → 0 < L → b ≠ 0 → ‖b‖ ≠ c.edge → IsOpen J → J.OrdConnected → Fits L J G → Small c lam L b J G →
  (∀ t ∈ J, ∀ t' ∈ J, ∫ x in cube L, store c lam b G (Fin.cons t x) = ∫ x in cube L, store c lam b G (Fin.cons t' x)) ∧
  (∀ e, ⟪G.P e, dir b⟫ ^ 2 ≤ ‖G.P e‖ ^ 2 ∧ ⟪grad G.T e, dir b⟫ ^ 2 ≤ ‖grad G.T e‖ ^ 2) ∧ 0 < ‖b‖ / carry c ‖b‖ ∧ ‖b‖ / carry c ‖b‖ ≤ stiff c ‖b‖ ∧
  ∀ t ∈ J, ∀ t' ∈ J, ‖b‖ / carry c ‖b‖ / 2 * (∫ x in cube L, ‖G.P (Fin.cons t x)‖ ^ 2) + lam / (16 * Real.pi * c.G) * (∫ x in cube L, lap G.T (Fin.cons t x) ^ 2) ≤ ∫ x in cube L, store c lam b G (Fin.cons t' x)

/-- q x -/
noncomputable def phase (q : Space) (e : Event) : ℝ := ∑ i : Fin 3, q i * e i.succ
/-- the square of the part of the wave number q across the push -/
noncomputable def side (b q : Space) : ℝ := ‖q‖ ^ 2 - ⟪q, dir b⟫ ^ 2
/-- STA1's formula: omega^2 = (k_e^2 + (P/(s K)) k_a^2) (1 + lam k^4/(8 pi G P s k_a^2)), K = dP/ds -/
noncomputable def om2 (c : Par) (lam : ℝ) (b q : Space) : ℝ :=
  (⟪q, dir b⟫ ^ 2 + carry c ‖b‖ * stiff c ‖b‖ / ‖b‖ * side b q) * (1 + lam * ‖q‖ ^ 4 / (8 * Real.pi * c.G * carry c ‖b‖ * ‖b‖ * side b q))

/-- G is a wave with crests across q, d its place; u, v, h: heights of clock, potential and flux -/
structure Wave (J : Set ℝ) (q : Space) (d : ℝ) (u v : ℝ → ℝ) (h : ℝ → Space) (G : Rip) : Prop where
  T : ∀ e, e 0 ∈ J → G.T e = u (e 0) * Real.cos (phase q e + d)
  Y : ∀ e, e 0 ∈ J → G.Y e = v (e 0) * Real.sin (phase q e + d)
  P : ∀ e, e 0 ∈ J → G.P e = Real.cos (phase q e + d) • h (e 0)
  u2 : ∀ t ∈ J, ContDiffAt ℝ ∞ u t
  h2 : ∀ t ∈ J, ContDiffAt ℝ ∞ h t

/-- Q7. EVERY WAVE RINGS. (a) With crests not exactly across the push its height obeys u'' = -om2 u with om2 > 0, STA1's formula, and never passes a bound set by its start.
    (b) With crests exactly across the push (q along it) there is no wave at all, if lam > 0 -/
def Q7 : Prop := ∀ (c : Par) (lam : ℝ) (b q : Space) (J : Set ℝ) (d : ℝ) (u v : ℝ → ℝ) (h : ℝ → Space) (G : Rip), c.D0 < 1 → 0 ≤ lam → b ≠ 0 → ‖b‖ ≠ c.edge → IsOpen J → J.OrdConnected →
  Wave J q d u v h G → Obeys c lam b J G →
  (0 < side b q → 0 < om2 c lam b q ∧ (∀ t ∈ J, deriv (deriv u) t = -(om2 c lam b q * u t)) ∧ ∀ t ∈ J, ∀ t' ∈ J, u t ^ 2 ≤ u t' ^ 2 + deriv u t' ^ 2 / om2 c lam b q) ∧
  (side b q = 0 → q ≠ 0 → 0 < lam → ∀ t ∈ J, u t = 0 ∧ v t = 0 ∧ h t = 0)

/-- Q8. THEY ARE THERE, FOR EVERY START, AND LAST FOR EVER: for any finite number of waves, whatever their directions (not along the push), lengths, places, heights A and speeds B at the time 0,
    the equations have a smooth ripple for all times with that start, and its clock never and nowhere passes the bound set by its start.
    That the equations are the action's is Q5: in the box, off the edge -/
def Q8 : Prop := ∀ (c : Par) (lam : ℝ) (b : Space) (m : ℕ) (q : Fin m → Space) (d A B : Fin m → ℝ), c.D0 < 1 → 0 ≤ lam → b ≠ 0 → (∀ j, 0 < side b (q j)) →
  ∃ G : Rip, ContDiff ℝ ∞ G.T ∧ ContDiff ℝ ∞ G.Y ∧ ContDiff ℝ ∞ G.P ∧ Obeys c lam b univ G ∧
    (∀ e, e 0 = 0 → G.T e = ∑ j, A j * Real.cos (phase (q j) e + d j) ∧ D 0 G.T e = ∑ j, B j * Real.cos (phase (q j) e + d j)) ∧
    ∀ e, |G.T e| ≤ ∑ j, √(A j ^ 2 + B j ^ 2 / om2 c lam b (q j))

/-! ## G. Altered statements, each to be proved false -/

/-- F1. Q3 (b) without the factor that goes to zero where the push sets in -/
def F1 : Prop := ∀ (c : Par) (b P : Space), b ≠ 0 → 4 * Real.pi * c.G / (1 + c.eps) / 2 * ‖P - calm c b‖ ^ 2 ≤ c.W ‖P‖ - c.W ‖calm c b‖ - ⟪b, P - calm c b⟫

/-- bounded waves: Q7's last line of (a), for equations E -/
def Rings (E : Par → ℝ → Space → Set ℝ → Rip → Prop) (lams : Set ℝ) : Prop := ∀ (c : Par) (lam : ℝ) (b q : Space) (d : ℝ) (u v : ℝ → ℝ) (h : ℝ → Space) (G : Rip), c.D0 < 1 → lam ∈ lams → b ≠ 0 → ‖b‖ ≠ c.edge →
  0 < side b q → ⟪q, dir b⟫ ≠ 0 → Wave univ q d u v h G → E c lam b univ G → ∃ B : ℝ, ∀ t, |u t| ≤ B

/-- F2. Waves are bounded whatever the sign of lam -/
def F2 : Prop := Rings Obeys univ

/-- RFM3's equations of small ripples, by hand: there the clock's rate stands in the flux's law. Y is y itself, P the flux in the slice -/
structure Old (c : Par) (lam : ℝ) (b : Space) (J : Set ℝ) (G : Rip) : Prop where
  charge : ∀ e, e 0 ∈ J → spread G.P e + carry c ‖b‖ * ⟪grad (D 0 G.T) e, dir b⟫ = 0
  push : ∀ e, e 0 ∈ J → grad G.Y e = (stiff c ‖b‖ * ⟪G.P e, dir b⟫) • dir b + (‖b‖ / carry c ‖b‖) • (G.P e - ⟪G.P e, dir b⟫ • dir b)
  clock : ∀ e, e 0 ∈ J → carry c ‖b‖ * ⟪grad (D 0 G.Y) e, dir b⟫ + carry c ‖b‖ * ‖b‖ * lapB b G.T e + lam / (8 * Real.pi * c.G) * lap (lap G.T) e = 0
/-- F3. The waves of RFM3's action are bounded, for lam > 0 -/
def F3 : Prop := Rings Old (Ioi 0)

/-- F4. STA1's formula without the tilt of the slices (the 1 in the second bracket) -/
def F4 : Prop := ∀ (c : Par) (lam : ℝ) (b q : Space) (d : ℝ) (u v : ℝ → ℝ) (h : ℝ → Space) (G : Rip), c.D0 < 1 → 0 < lam → b ≠ 0 → ‖b‖ ≠ c.edge → 0 < side b q → Wave univ q d u v h G → Obeys c lam b univ G →
  ∀ t, deriv (deriv u) t = -((⟪q, dir b⟫ ^ 2 + carry c ‖b‖ * stiff c ‖b‖ / ‖b‖ * side b q) * (lam * ‖q‖ ^ 4 / (8 * Real.pi * c.G * carry c ‖b‖ * ‖b‖ * side b q)) * u t)

/-- F5. Q7 (b) for lam = 0 -/
def F5 : Prop := ∀ (c : Par) (b q : Space) (d : ℝ) (u v : ℝ → ℝ) (h : ℝ → Space) (G : Rip), c.D0 < 1 → b ≠ 0 → ‖b‖ ≠ c.edge → side b q = 0 → q ≠ 0 → Wave univ q d u v h G → Obeys c 0 b univ G → ∀ t, u t = 0

end LCC9
