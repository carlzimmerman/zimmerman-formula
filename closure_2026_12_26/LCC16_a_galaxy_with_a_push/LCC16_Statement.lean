import LCC14_Statement
/-! LCC16, frozen statements: A WEAK GALAXY WITH A PUSH, WRITTEN OUT, AND A RIPPLE AROUND IT; and LCC14's theorems again, for the ripples they were meant for. Action on record since 2026-12-26 (STA1's push with OWH13's even clock).
Why again. LCC14 fixes how the places in a small ripple are told (`across`: its shape has no slopes that add up), and then asks the action to stand still under ALL changes, also those that tell the places otherwise. On a galaxy that solves all its equations that is no more than it should be. A galaxy at rest does not: what holds its matter up (turning, pressure) is not written down. There LCC14's `Around` asks three equations too many, and they shut out ripples that should be there. By the numbers of lcc16_known.py (d): in LCC14's box, whose fields are drawn at random and solve none of their own equations, all 266 ripples that keep the names miss them; in boxes whose fields solve the clock's equation gravity's waves still miss them, by second order in the depth. S6 shows it for a cloud in flat space. (There a gravity wave that leaves matter alone does meet them.) So LCC14's S3, S4, S5 are true, but of too few ripples.
Here a ripple keeps the names (`Kept`): the action stands still under every change that keeps them. S2 shows that every ripple of LCC14 is one of these, and S3 to S5 are LCC14's, for all of these.
Nothing is proved here: every `def S... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
c = 1. t = e 0 numbers the clock's slices, e 1, e 2, e 3 are the places. All names not made here are LCC14's.
Not said here: that there is a Kept ripple for every start (S1 writes out one, and in it the push does not ripple); that a galaxy is steady; that this galaxy solves the equations of size and shape, or that its ordinary matter, or the calm charge inside r = 1, is held by anything but by hand; that it is a galaxy like those in the sky: the law of galaxies holds in it only where the push carries the calm charge, from r = 1 to 2, and four fifths of its mass are ordinary; that `Kept` is free of the choice of names: on a galaxy that does not solve all its equations another choice than `across` would drop three other equations, which differ by terms of the size of what is not balanced there; or that nature is so.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed in S2 to S6); footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC16
open LCC1 LCC2 LCC3 LCC14
open LCC9 (dir spread grad lap)

variable {k : ℕ}

/-! ## A. A ripple that keeps the names -/

/-- F is no more than a number over (1 + r)^m, off Z, evenly in time on every closed stretch of J -/
def Dims (Z : Set Space) (J : Set ℝ) (m : ℕ) (F : Event → ℝ) : Prop := ∀ t t', Icc t t' ⊆ J → ∃ B, ∀ e, e 0 ∈ Icc t t' → place e ∉ Z → |F e| ≤ B / (1 + ‖place e‖) ^ m

/-- A CHANGE THAT KEEPS THE NAMES: as smooth as a ripple, over after a while (zero at all times outside a closed bounded piece of J), its shape with no slopes that add up. It need not end in space, but fades there as a ripple does, its shape one power faster; every change that keeps the names and ends in space is among them. Two parts need no such rule: matter's places, since matter ends in space, and the helper, since by its own equation its change meets only the growth of the slices less the helper's share (`swell`), which is zero in a ripple -/
structure Change (Z : Set Space) (J : Set ℝ) (X : Rip k) : Prop where
  fair : Fair Z J X
  ends : ∃ T : Set ℝ, IsCompact T ∧ T ⊆ J ∧ ∀ e, e 0 ∉ T → X.a e = 0 ∧ X.d e = 0 ∧ X.s e = 0 ∧ X.b e = 0 ∧ X.l e = 0 ∧ X.u e = 0 ∧ X.p e = 0 ∧ ∀ j, X.x j e = 0
  a : Dims Z J 1 X.a ∧ ∀ m : Fin 3, Dims Z J 2 (D m.succ X.a)
  d : Dims Z J 1 X.d ∧ ∀ m : Fin 3, Dims Z J 2 (D m.succ X.d)
  u : Dims Z J 1 X.u ∧ ∀ m : Fin 3, Dims Z J 2 (D m.succ X.u)
  b : ∀ i, (Dims Z J 1 fun e => X.b e i) ∧ ∀ m : Fin 3, Dims Z J 2 (D m.succ fun e => X.b e i)
  s : ∀ i j, (Dims Z J 2 fun e => X.s e i j) ∧ ∀ m : Fin 4, Dims Z J 2 (D m fun e => X.s e i j)
  p : ∀ i, Dims Z J 2 fun e => X.p e i
  across : ∀ e, e 0 ∈ J → ∀ j, ∑ i : Fin 3, D i.succ (fun z => X.s z i j) e = 0

/-- the action of small ripples at e: motion less place. By LCC14's S1 its sum is the second order of the whole action, for changes that end in space and time; `Change` allows more, which fade -/
noncomputable def act (c : Par) (K : Fin k → Kind) (S : Rest) (G : Rip k) (e : Event) : ℝ := moving c K S G e - holding c K S G e

/-- A SMALL RIPPLE AROUND THE GALAXY S THAT KEEPS THE NAMES: as LCC14's `Around`, but the action is asked to stand still only under changes that keep them too: its first change, summed over all places and times, is zero -/
structure Kept (w : Law) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (J : Set ℝ) (G : Rip k) : Prop where
  allowed : ∀ X : Rip k, Change Z J X → ∫ e, deriv (fun t : ℝ => act (w.par S.mu) K S (plus G X t) e) 0 = 0
  fair : Fair Z J G
  fair' : Fair Z J (rate G)
  far : Far J G
  far' : Far J (rate G)
  helper : ∀ t ∈ J, Tendsto (fun x : Space => spread G.l (Fin.cons t fun i => x i)) (cocompact Space) (𝓝 0)
  across : ∀ e, e 0 ∈ J → ∀ j, ∑ i : Fin 3, D i.succ (fun z => G.s z i j) e = 0

/-! ## B. The galaxy, written out -/

/-- THE GALAXY SOLVES ITS OWN EQUATIONS for the clock's rate, for the push and for its flux, off Z. clock: the size of space bends as rest mass and the push's energy ask (Poisson's equation, with the push's energy). gauss: the flux runs into the charge. push: the push's potential falls along the flux as the push rule says.
    By hand these are what the whole action asks under changes of n, Y and P; lcc16_known.py (b) checks the parts without matter against it. The parts with matter, M n/f and m f Y at rest, are read off -/
structure Own (c : Par) (K : Fin k → Kind) (S : Rest) (Z : Set Space) : Prop where
  clock : ∀ e : Event, place e ∉ Z → -lap (fun z => S.f (place z)) e / (2 * Real.pi * c.G) = (∑ j, (K j).M (place e)) / S.f (place e) + S.f (place e) ^ 5 * c.W (load S (place e))
  gauss : ∀ e : Event, place e ∉ Z → ∑ i : Fin 3, D i.succ (fun z => S.P (place z) i) e = -∑ j, (K j).m (place e) * (K j).f
  push : ∀ x, gradient S.Y x = (S.n x * S.f x * c.slope (load S x)) • dir (S.P x)

/-- at x the push carries matter of kind j: the pull on its rest mass and the push on its charge cancel -/
def Carried (K : Fin k → Kind) (S : Rest) (j : Fin k) (x : Space) : Prop := (K j).M x • gradient (fun x => S.n x / S.f x) x + ((K j).m x * (K j).f) • gradient S.Y x = 0

/-- the way things go that turn about the third axis: (-x2, x1, 0) -/
noncomputable def axle (x : Space) : Space := WithLp.toLp 2 ![-(x 1), x 0, 0]

/-- S1. THERE IS A WEAK GALAXY WITH A WORKING PUSH, AND A RIPPLE AROUND IT. The push rule's threshold and small number are those on record (0.0741 and 0.003); a0 is 1/2,000,000 in units of light's speed squared over the unit of length. (So that unit is about 13 kpc on the alt footing, a0 = 1.13e-10 m/s^2, and 16 kpc on the canonical one, 9.36e-11; the galaxy meant here has 5e11 and 6.5e11 suns. The statement does not give its mass.)
    The galaxy: weak in LCC14's sense, with ep = 1/100,000; two kinds of matter, ordinary (no charge) and calm charge (as much charge as rest mass); nothing beyond r = 4; it solves its equations for clock, push and flux. In the shell from r = 1 to 2 both kinds are there, the push is above its edge, where the law holds, and it carries the calm charge.
    The ripple: at all times; LCC14's `Around` and so also `Kept`. In the shell the calm charge turns about the third axis and drags the drift of the slices along; nothing of it is outside the shell; ordinary matter is not moved from its places, nor do the clock's rate, the size, the shape, the push and its flux ripple. At some place in the shell there is drift, and the calm charge moves against the slices -/
def S1 : Prop := ∃ (w : Law) (K : Fin 2 → Kind) (S : Rest) (Z : Set Space) (h : Space → ℝ) (la : ℝ) (G : Rip 2),
  w.Lam = 0 ∧ (w.par S.mu).a0 = 1 / 2000000 ∧ (w.par S.mu).D0 = 741 / 10000 ∧ (w.par S.mu).eps = 3 / 1000 ∧
  Weak (w.par S.mu) K S Z h (1 / 100000) la ∧ Own (w.par S.mu) K S Z ∧
  (∀ x, (K 0).m x = 0) ∧ (K 1).M = (K 1).m ∧ (K 1).f = 1 ∧ (∀ x, 4 < ‖x‖ → (K 0).M x = 0 ∧ (K 1).M x = 0 ∧ (w.par S.mu).slope (load S x) = 0) ∧
  (∀ x, 1 < ‖x‖ → ‖x‖ < 2 → x ∉ Z ∧ 0 < (K 0).M x ∧ 0 < (K 1).M x ∧ (w.par S.mu).edge < (w.par S.mu).slope (load S x) ∧ Carried K S 1 x) ∧
  Around w K S Z univ G ∧ Kept w K S Z univ G ∧
  (∀ e, G.a e = 0 ∧ G.d e = 0 ∧ G.s e = 0 ∧ G.u e = 0 ∧ G.p e = 0 ∧ G.x 0 e = 0) ∧
  (∀ e, (‖place e‖ ≤ 1 ∨ 2 ≤ ‖place e‖ → G.b e = 0 ∧ G.x 1 e = 0) ∧ ∃ p q : ℝ, G.b e = p • axle (place e) ∧ G.x 1 e = q • axle (place e)) ∧
  ∃ e, 1 < ‖place e‖ ∧ ‖place e‖ < 2 ∧ G.b e ≠ 0 ∧ gait G 1 e ≠ 0

/-! ## C. LCC14's theorems, for every ripple that keeps the names -/

/-- S2. EVERY RIPPLE OF LCC14 IS ONE OF THESE, around every weak galaxy. So S3 to S5 say all that LCC14's S3 to S5 say. That they say more, that is, that some ripple is `Kept` and not `Around`, is so by the numbers and by hand, not by a statement here -/
def S2 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (h : Space → ℝ) (ep la : ℝ) (J : Set ℝ) (G : Rip k), w.Lam = 0 → Weak (w.par S.mu) K S Z h ep la → IsOpen J → J.OrdConnected →
  Around w K S Z J G → Kept w K S Z J G

/-- S3. IT HAS A STORE THAT IS KEPT: moving + holding, summed over the slice, is the same at all times -/
def S3 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (h : Space → ℝ) (ep la : ℝ) (J : Set ℝ) (G : Rip k), w.Lam = 0 → Weak (w.par S.mu) K S Z h ep la → IsOpen J → J.OrdConnected →
  Kept w K S Z J G → ∀ t ∈ J, ∀ t' ∈ J, total (fun e => moving (w.par S.mu) K S G e + holding (w.par S.mu) K S G e) t = total (fun e => moving (w.par S.mu) K S G e + holding (w.par S.mu) K S G e) t'

/-- S4. NOTHING ELSE, AT ANY LENGTH. Two ripples that keep the names, around the same weak galaxy, which agree at one moment in the shape s and in how fast it changes (gravity's two waves), and in where matter is and how fast it moves, agree at all times, before and after, in every field that anything can feel: the clock's rate, the size of space, its shape, the drift, the helper's spreading, the push's slope, matter, and, where there is a push, its flux.
    So neither the clock nor the push nor the helper has a start of its own. This says that there is no more than one such ripple for each start, not that there is one -/
def S4 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (h : Space → ℝ) (ep la : ℝ) (J : Set ℝ) (G G' : Rip k), w.Lam = 0 → Weak (w.par S.mu) K S Z h ep la → IsOpen J → J.OrdConnected →
  Kept w K S Z J G → Kept w K S Z J G' → ∀ t ∈ J,
  (∀ e, e 0 = t → G'.s e = G.s e ∧ (rate G').s e = (rate G).s e ∧ (place e ∉ Z → ∀ j, (K j).M (place e) ≠ 0 → G'.x j e = G.x j e ∧ (rate G').x j e = (rate G).x j e)) →
  ∀ e, e 0 ∈ J → (G'.a e = G.a e ∧ G'.d e = G.d e ∧ G'.s e = G.s e ∧ G'.b e = G.b e ∧ spread G'.l e = spread G.l e) ∧
    (place e ∉ Z → grad G'.u e = grad G.u e ∧ (∀ j, (K j).M (place e) ≠ 0 → G'.x j e = G.x j e) ∧ ((w.par S.mu).slope (load S (place e)) ≠ 0 → G'.p e = G.p e))

/-- S5. NO SUCH RIPPLE, LONG OR SHORT, KEEPS GROWING AT MORE THAN TWICE THE PACE la, at which matter falls together where it is densest. (a) The sum of `bulk` over the slice is finite and rises by no more than 12 times e^(4 la t) in the time t, forward or back; the ripple's length does not enter. (b) At every moment the slopes of n, of the size and of the drift add up to no more than `bulk` does.
    This is no proof that a galaxy is steady: over a galaxy's age e^(4 la t) is huge -/
def S5 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (h : Space → ℝ) (ep la : ℝ) (J : Set ℝ) (G : Rip k), w.Lam = 0 → Weak (w.par S.mu) K S Z h ep la → IsOpen J → J.OrdConnected →
  Kept w K S Z J G →
  (∀ t ∈ J, Integrable (fun x : Space => bulk (w.par S.mu) K S la G (Fin.cons t fun i => x i)) ∧ Integrable fun x : Space => lean G (Fin.cons t fun i => x i)) ∧
  (∀ t ∈ J, ∀ t' ∈ J, total (bulk (w.par S.mu) K S la G) t' ≤ 12 * Real.exp (4 * la * |t' - t|) * total (bulk (w.par S.mu) K S la G) t) ∧
  ∀ t ∈ J, total (lean G) t ≤ total (bulk (w.par S.mu) K S la G) t

/-! ## D. How LCC14's condition was too strict -/

/-- S6. AROUND A CLOUD OF ORDINARY MATTER AT REST IN FLAT SPACE, LCC14's `Around` ties the ripple B of the clock's rate to the cloud's density M: 5 M times the slope of B is B times the slope of M. So where the cloud is even, B is even too: nothing pulls matter together there, though by Newton's law a cloud's own ripples do. The cloud is held in flat space, its own steady gravity left out, so it solves not even the clock's own equation. What does the harm is asking for all changes on such a background. `Kept` does not ask this (by hand; that no such equation follows from it is not proved here) -/
def S6 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (mu : ℝ) (J : Set ℝ) (G : Rip k), w.Lam = 0 → Home (w.par mu) K (empty mu) ∅ → (∀ j x, (K j).m x = 0) → IsOpen J → Around w K (empty mu) ∅ J G →
  ∀ e, e 0 ∈ J → ∀ i : Fin 3, 5 * (∑ j, (K j).M (place e)) * D i.succ (beat (empty mu) G) e = beat (empty mu) G e * D i.succ (fun z => ∑ j, (K j).M (place z)) e

/-! ## E. Altered statements, each to be proved false -/

/-- F1. S4 around galaxies with a push, without matter's places and speeds: the two waves alone fix the drift -/
def F1 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (h : Space → ℝ) (ep la : ℝ) (G G' : Rip k), w.Lam = 0 → Weak (w.par S.mu) K S Z h ep la → (∃ x, (w.par S.mu).edge < (w.par S.mu).slope (load S x)) →
  Kept w K S Z univ G → Kept w K S Z univ G' → (∀ e, e 0 = 0 → G'.s e = G.s e ∧ (rate G').s e = (rate G).s e) → ∀ e, e 0 = 0 → G'.b e = G.b e
/-- F2. S5 without the growing factor: `bulk` never passes 12 times what it was -/
def F2 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (h : Space → ℝ) (ep la : ℝ) (G : Rip k), w.Lam = 0 → Weak (w.par S.mu) K S Z h ep la → (∃ x, (w.par S.mu).edge < (w.par S.mu).slope (load S x)) →
  Kept w K S Z univ G → ∀ t t' : ℝ, total (bulk (w.par S.mu) K S la G) t' ≤ 12 * total (bulk (w.par S.mu) K S la G) t

end LCC16
