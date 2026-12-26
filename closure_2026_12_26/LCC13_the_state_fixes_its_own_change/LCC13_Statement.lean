import LCC12_Statement
/-! LCC13, frozen statements: in the action on record since 2026-12-26 (STA1's push with OWH13's even clock) THE STATE OF ONE SLICE FIXES ITS OWN CHANGE, not only for small ripples, within the limits written in `Reach` and `Shallow`.
The state is the shape of the slice, how it bends (k_ij: the usual K_ij with the helper's part taken off), and where matter is and how it moves. Once the numbering of the slices is matched, nothing else that the action feels can be set: not the clock's rate, not the push where it acts, not the helper's spreading. Nothing is proved here: every `def G... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
c = 1, signs (- + + +). t = e 0 numbers the clock's slices, e 1, e 2, e 3 are the places. The action is LCC11's `dens`, and "the action allows it" is LCC12's `Steady`: stationary under every change of every field that is smooth and zero outside a bounded piece of space-time, all ten parts of the metric among them. No equation is put in by hand.
Not said here: that motions with a push exist (G4's example has none); that two motions with one state stay together at later times; that anything is stable; what happens beyond `Reach` and `Shallow`; what cold streams do once they have folded, or gas with pressure, or light; or that nature is so.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC9 (Glued cube spread door)
open LCC10 (Shape mix Real3)
open LCC11 (bowk)

/-! ## A. A motion that the action allows -/

/-- n continuous slopes at the times J -/
def Soft (n : ℕ) (J : Set ℝ) {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (f : Event → E) : Prop := ∀ e, e 0 ∈ J → ContDiffAt ℝ n f e

/-- all fields, told by places that the clock carries along, so that there is no drift: clock's rate N, shape h of the slices, the helper l; and the rest: the push's potential y and flux P, the numbers nu, kap, mu with the vectors Q, Z, Xi that keep them even, the places v of each kind of matter -/
structure Story (k : ℕ) where
  N : Event → ℝ
  h : Event → Shape
  l : Event → Space
  F : World k

variable {k : ℕ}

/-- sqrt(h), the slice's volume per coordinate volume; k_ij, how the slice bends (LCC11's `bowk`, the helper's part taken off); its trace; Y = N y, the push's potential as it is felt at rest; dx/dt of a bit of matter by the clock's own time -/
noncomputable def Story.root (S : Story k) (e : Event) : ℝ := √(Matrix.of (S.h e)).det
noncomputable def Story.bend (S : Story k) (e : Event) : Shape := bowk S.N (fun _ => 0) S.h S.l e
noncomputable def Story.grow (S : Story k) (e : Event) : ℝ := ∑ i, ((Matrix.of (S.h e))⁻¹ * Matrix.of (S.bend e)) i i
noncomputable def Story.Y (S : Story k) (e : Event) : ℝ := S.N e * S.F.y e
noncomputable def Story.speed (S : Story k) (j : Fin k) (e : Event) (i : Fin 3) : ℝ := D 0 (fun z => S.F.v j z i) e / S.N (spot (S.F.v j) e)

/-- cold matter of k kinds, spread without jumps and fitting the box of side A; no rest mass and no calm charge below zero -/
structure Stuff (K : Fin k → Kind) (A : ℝ) : Prop where
  smooth : ∀ j, Continuous (K j).M ∧ Continuous (K j).m
  glued : ∀ j, Glued A (fun e => (K j).M (place e)) ∧ Glued A fun e => (K j).m (place e)
  pos : ∀ j x, 0 ≤ (K j).M x ∧ 0 ≤ (K j).m x * (K j).f

/-- A MOTION at the times J, not only a small one, in a box of side A with glued sides, told without drift. How smooth: the push's potential has one continuous slope and its flux is continuous, no more, as at the edge of a push; places and speeds of matter have one continuous slope each; clock, shape and helper two.
Matter is slower than light. `obeys`: the action on record is stationary there. A cold stream with rest mass that has folded is not such a motion: its density has no bound at the fold -/
structure Motion (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A : ℝ) (S : Story k) : Prop where
  told : ∀ e, S.F.g e = mix (S.N e) 0 (S.h e)
  N : Soft 2 J S.N ∧ ∀ e, e 0 ∈ J → 0 < S.N e
  h : Soft 2 J S.h ∧ ∀ e, e 0 ∈ J → Real3 (S.h e)
  l : Soft 2 J S.l
  y : Soft 1 J S.F.y
  P : ∀ e, e 0 ∈ J → ContinuousAt S.F.P e
  even : Soft 1 J S.F.nu ∧ Soft 1 J S.F.kap ∧ Soft 1 J S.F.mu
  keep : Soft 1 J S.F.Q ∧ Soft 1 J S.F.Z ∧ Soft 1 J S.F.Xi
  v : ∀ j, Soft 1 J (S.F.v j) ∧ ∀ i, Soft 1 J (D 0 fun z => S.F.v j z i)
  slow : ∀ j e, e 0 ∈ J → ∑ a, ∑ b, S.h (spot (S.F.v j) e) a b * D 0 (fun z => S.F.v j z a) e * D 0 (fun z => S.F.v j z b) e < S.N (spot (S.F.v j) e) ^ 2
  glued : Glued A S.N ∧ Glued A S.h ∧ Glued A S.l ∧ Glued A S.F.y ∧ Glued A S.F.P ∧ Glued A S.F.nu ∧ Glued A S.F.kap ∧ Glued A S.F.mu ∧ Glued A S.F.Q ∧ Glued A S.F.Z ∧ Glued A S.F.Xi ∧ ∀ j, Glued A (S.F.v j)
  thr : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 w.thr (S.F.mu e)
  obeys : LCC12.Steady w K J S.F S.l

/-! ## B. The state of a slice, and what it fixes -/

/-- THE SAME STATE at the time t: shape, bending, places and speeds. Nothing is said of the clock's rate, of the push (potential or flux), of the even numbers or of the helper -/
structure Same (t : ℝ) (S S' : Story k) : Prop where
  shape : ∀ e, e 0 = t → S'.h e = S.h e
  bend : ∀ e, e 0 = t → S'.bend e = S.bend e
  spots : ∀ j e, e 0 = t → S'.F.v j e = S.F.v j e
  speed : ∀ j e, e 0 = t → S'.speed j e = S.speed j e

/-- how the slices are numbered is free (t may be called 2 t), as in Newton's and in Einstein's gravity: at the time t both numberings run at the same mean pace -/
def Pace (A t : ℝ) (S S' : Story k) : Prop := ∫ x in cube A, S'.root (Fin.cons t x) * S'.N (Fin.cons t x) = ∫ x in cube A, S.root (Fin.cons t x) * S.N (Fin.cons t x)

/-- the slice's volume; the means over it of rest mass, of calm charge (state counted: what the push pulls on), and of all charge (what the threshold reads) -/
noncomputable def bulk (A t : ℝ) (S : Story k) : ℝ := ∫ x in cube A, S.root (Fin.cons t x)
noncomputable def mass (K : Fin k → Kind) (A t : ℝ) (S : Story k) : ℝ := (∑ j, ∫ x in cube A, (K j).M (place (Fin.cons t x))) / bulk A t S
noncomputable def calm (K : Fin k → Kind) (A t : ℝ) (S : Story k) : ℝ := (∑ j, ∫ x in cube A, (K j).m (place (Fin.cons t x)) * (K j).f) / bulk A t S
noncomputable def charge (K : Fin k → Kind) (A t : ℝ) (S : Story k) : ℝ := (∑ j, ∫ x in cube A, (K j).m (place (Fin.cons t x))) / bulk A t S

/-- C is a length of the slice: what is zero on the mean is, summed in squares, at most C^2 times its slopes squared (for a flat box the least C is its side over 2 pi) -/
def Long (A t C : ℝ) (S : Story k) : Prop := ∀ f : Event → ℝ, (∀ e, e 0 = t → ContDiffAt ℝ 1 f e) → Glued A f → ∫ x in cube A, S.root (Fin.cons t x) * f (Fin.cons t x) = 0 →
  ∫ x in cube A, S.root (Fin.cons t x) * f (Fin.cons t x) ^ 2 ≤ C ^ 2 * ∫ x in cube A, S.root (Fin.cons t x) * ∑ i : Fin 3, ∑ j : Fin 3, (Matrix.of (S.h (Fin.cons t x)))⁻¹ i j * D i.succ f (Fin.cons t x) * D j.succ f (Fin.cons t x)

/-- how far the first theorem reaches. lo, hi: the clock's rate is between them; d: the depth of the push's potential on the slice; the slices spread (or shrink) at least as fast as Lambda alone would make them; C is a length of the slice in the sense of `Long`;
`thin`: there is rest mass, and enough of it for the calm charge, the depth and that length -/
structure Reach (w : Law) (K : Fin k → Kind) (A t : ℝ) (S : Story k) (lo hi d C : ℝ) : Prop where
  rate : 0 < lo ∧ ∀ e, e 0 = t → lo ≤ S.N e ∧ S.N e ≤ hi
  depth : ∀ e e', e 0 = t → e' 0 = t → S.Y e - S.Y e' ≤ d
  grows : ∀ e, e 0 = t → 3 * w.Lam ≤ S.grow e ^ 2
  long : Long A t C S
  thin : 9 * Real.pi * w.c.G * calm K A t S ^ 2 * hi * (C * d) ^ 2 < lo ^ 3 * mass K A t S

/-- what the state has fixed of the slice itself: the clock's rate, the push's potential, its flux wherever the push acts (below the threshold the flux moves nothing and is not fixed), and the even numbers -/
structure Told (w : Law) (t : ℝ) (S S' : Story k) : Prop where
  clock : ∀ e, e 0 = t → S'.N e = S.N e
  push : ∀ e, e 0 = t → S'.F.y e = S.F.y e
  flux : ∀ e, e 0 = t → door (w.par (S.F.mu e)) < len (S.F.g e) (S.F.P e) → S'.F.P e = S.F.P e
  even : ∀ e, e 0 = t → S'.F.nu e = S.F.nu e ∧ S'.F.kap e = S.F.kap e ∧ S'.F.mu e = S.F.mu e

/-- G1. THE STATE FIXES CLOCK AND PUSH. Two motions that the action allows, in the same state at one moment, their slices numbered at the same pace there, have at that moment the same clock's rate at every place, the same push where it acts, the same even numbers -/
def G1 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t lo hi d C : ℝ) (S S' : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Motion w K J A S → Motion w K J A S' →
  Same t S S' → Pace A t S S' → Reach w K A t S lo hi d C → Told w t S S'

/-- how far the second theorem reaches: the clock's rate varies by at most one half over the slice, the push's potential is shallow, and there is more rest mass than the push's potential weighs; eps is at most 1. No length of the box is in here -/
structure Shallow (w : Law) (K : Fin k → Kind) (A t : ℝ) (S : Story k) (lo hi d : ℝ) : Prop where
  eps : w.c.eps ≤ 1
  rate : 2 * hi ≤ 3 * lo
  depth : 8 * d ≤ lo
  thin : 17 * calm K A t S * d + 16 * (w.c.a0 * w.thr (charge K A t S) * d) ^ 2 / (Real.pi * w.c.G * lo) < 3 * lo * mass K A t S

/-- how the state changes at the time t (speeds: where there is rest mass), and the helper: its spreading, which is all of it that the action feels -/
structure Moves (K : Fin k → Kind) (t : ℝ) (S S' : Story k) : Prop where
  helper : ∀ e, e 0 = t → spread S'.l e = spread S.l e
  shape : ∀ e, e 0 = t → ∀ i j, D 0 (fun z => S'.h z i j) e = D 0 (fun z => S.h z i j) e
  bend : ∀ e, e 0 = t → ∀ i j, D 0 (fun z => S'.bend z i j) e = D 0 (fun z => S.bend z i j) e
  spots : ∀ j e, e 0 = t → ∀ i, D 0 (fun z => S'.F.v j z i) e = D 0 (fun z => S.F.v j z i) e
  speed : ∀ j e, e 0 = t → (K j).M (place e) ≠ 0 → ∀ i, D 0 (fun z => S'.speed j z i) e = D 0 (fun z => S.speed j z i) e

/-- G2. THE STATE FIXES ITS OWN CHANGE. Two motions that the action allows, in the same state at one moment, their slices numbered at the same pace there, change in the same way at that moment: shape, bending, places and speeds of matter; and their helpers spread alike. So clock, push and helper have no state of their own beside that of shape and matter -/
def G2 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t lo hi d C : ℝ) (S S' : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Motion w K J A S → Motion w K J A S' →
  Same t S S' → Pace A t S S' → Reach w K A t S lo hi d C → Shallow w K A t S lo hi d → Told w t S S' ∧ Moves K t S S'

/-! ## C. What of nature is inside; and the statements are not empty, for worlds without a push -/

/-- G3. HOW FAR IT REACHES. (a) A slice whose lengths are everywhere between b and q b times those of the flat box has the length C, C^2 = 3/2 q^5 (b A)^2. (b) For galaxies, clusters and the mean universe the conditions `rate`, `depth` and `thin` hold, for either footing (only a0 threshold < 2 H is used, H the rate of expansion, and a0 is about H/5):
    rest mass between a tenth of the critical density and all of it, calm charge at most the rest mass, clock's rate within 0.2 per cent, the push's potential no deeper than 1/1000 of c^2 (galaxies: about 10^-6; the largest clusters: about 10^-4), and C d at most half of c/H: at a depth of 10^-4 that is C up to 5000 c/H, by (a) a flat box of side 4000 c/H.
    At the far corner `Reach.thin` holds with 15 per cent to spare, the others with much more. Neutron stars and black holes are outside: their clocks run more than 0.2 per cent apart from the rest -/
def G3 : Prop :=
  (∀ (k : ℕ) (A t b q : ℝ) (S : Story k), 0 < A → 0 < b → 1 ≤ q → (∀ e, e 0 = t → ContinuousAt S.h e) → (∀ e, e 0 = t → Real3 (S.h e)) → Glued A S.h →
    (∀ e, e 0 = t → ∀ u : Fin 3 → ℝ, b ^ 2 * ∑ i, u i ^ 2 ≤ ∑ i, ∑ j, S.h e i j * u i * u j ∧ ∑ i, ∑ j, S.h e i j * u i * u j ≤ (q * b) ^ 2 * ∑ i, u i ^ 2) →
    Long A t √(3 / 2 * q ^ 5 * (b * A) ^ 2) S) ∧
  ∀ G H rho nu a0D0 d C lo hi : ℝ, 0 < G → 0 < H → 3 * H ^ 2 / (80 * Real.pi * G) ≤ rho → rho ≤ 3 * H ^ 2 / (8 * Real.pi * G) → 0 ≤ nu → nu ≤ rho → 0 ≤ a0D0 → a0D0 ≤ 2 * H →
    0 ≤ d → d ≤ 1 / 1000 → 0 ≤ C → C * d * H ≤ 1 / 2 → 998 / 1000 ≤ lo → hi ≤ 1002 / 1000 →
    9 * Real.pi * G * nu ^ 2 * hi * (C * d) ^ 2 < lo ^ 3 * rho ∧ 17 * nu * d + 16 * (a0D0 * d) ^ 2 / (Real.pi * G * lo) < 3 * lo * rho ∧ 2 * hi ≤ 3 * lo ∧ 8 * d ≤ lo

/-- the expanding universe of LCC3 and LCC12 with cold matter and Lambda as a story; M, m, f: rest mass, charge and state of each kind, evenly spread; helper zero -/
noncomputable def cosmos (w : Law) (M m f : Fin k → ℝ) : Story k where
  N _ := 1
  h e := fun i j => if i = j then size w (∑ j, M j) (e 0) ^ 2 else 0
  l _ := 0
  F := uniform k (fun _ => 1) (size w (∑ j, M j)) (fun _ => 0) (fun t => (∑ j, m j * f j) / size w (∑ j, M j) t ^ 3) (fun _ => 0) fun t => (∑ j, m j) / size w (∑ j, M j) t ^ 3

/-- G4. THEY ARE NOT EMPTY, for worlds without a push. The expanding universe of cold matter and Lambda is such a motion in a box of any side A, at every time within the reach of both theorems; so every motion that is in its state at one moment, numbered at the same pace there, has at that moment the even clock, no push that acts, no spreading of the helper, and changes its shape as that universe does -/
def G4 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (A : ℝ), w.lam = 0 → 0 < w.Lam → w.c.eps ≤ 1 → ContDiff ℝ 1 w.thr → (∀ j, 0 ≤ M j ∧ 0 ≤ m j * f j) → 0 < ∑ j, M j → 0 < A →
  Stuff (spread M m f) A ∧ Motion w (spread M m f) (Ioi 0) A (cosmos w M m f) ∧
  (∀ t : ℝ, 0 < t → Reach w (spread M m f) A t (cosmos w M m f) 1 1 0 √(3 / 2 * (size w (∑ j, M j) t * A) ^ 2) ∧ Shallow w (spread M m f) A t (cosmos w M m f) 1 1 0) ∧
  ∀ (J : Set ℝ) (t : ℝ) (S : Story k), IsOpen J → J ⊆ Ioi 0 → t ∈ J → Motion w (spread M m f) J A S → Same t (cosmos w M m f) S → Pace A t (cosmos w M m f) S →
    ∀ e, e 0 = t → S.N e = 1 ∧ S.F.y e = 0 ∧ spread S.l e = 0 ∧ ∀ i j, D 0 (fun z => S.h z i j) e = D 0 (fun z => (cosmos w M m f).h z i j) e

/-! ## D. Altered statements, to be proved false -/

/-- F1. "The numbering of the slices need not be matched." False: the same universe with its time called otherwise -/
def F1 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t lo hi d C : ℝ) (S S' : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Motion w K J A S → Motion w K J A S' →
  Same t S S' → Reach w K A t S lo hi d C → Shallow w K A t S lo hi d → Told w t S S' ∧ Moves K t S S'

/-- F2. "The helper itself is fixed." False: only its spreading is; a helper that spreads nowhere can be added -/
def F2 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t lo hi d C : ℝ) (S S' : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Motion w K J A S → Motion w K J A S' →
  Same t S S' → Pace A t S S' → Reach w K A t S lo hi d C → Shallow w K A t S lo hi d → ∀ e, e 0 = t → S'.l e = S.l e

/-- F3. "Shape and matter are enough, the bending need not be given." False: a universe and the same one run backward -/
def F3 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t lo hi d C : ℝ) (S S' : Story k), IsOpen J → t ∈ J → 0 < A → Stuff K A → Motion w K J A S → Motion w K J A S' →
  (∀ e, e 0 = t → S'.h e = S.h e) → (∀ j e, e 0 = t → S'.F.v j e = S.F.v j e) → (∀ j e, e 0 = t → S'.speed j e = S.speed j e) →
  Pace A t S S' → Reach w K A t S lo hi d C → Shallow w K A t S lo hi d → Told w t S S' ∧ Moves K t S S'

end LCC13
