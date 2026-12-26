import NCC1_Main
/-! WPW1, frozen statements: why should the push of the cold fluid match its own weight where the pull is weak?
Lane NCC1 proved: in Einstein's gravity, for a fluid with 0 < Q(s) < s, the law of galaxies, v^4 = G M a0, holds ever more closely at weak pull and slow stars if and only if the push s is s^2/a0 more than the fluid's own weight Q(s), but for smaller terms.
That is two halves: push and weight agree to first order (the match), and what is left over is a square. NCC1 gave no reason. Here: what those halves ARE, what else says the same, and what could bring them about.
Nothing is proved in this file: every `def W... : Prop` and `def R... : Prop` is a target, every `def X... : Prop` an altered statement that is to be proved false. All words of NCC1 (`Galaxy`, `Fluid`, `Law`, `Equal`, `Einstein`, ...) are used as they stand there; c = 1.
THE PROPERTY: at weak pull the halo's pressures ADD UP TO NOTHING. Counted are the three pressures of the fluid's field and the three of gravity's own, which come to -g^2/(8 pi G). Direction by direction they are not nothing: 2/3 along the pull, -1/3 and -1/3 across it,
  times g^3/(4 pi G a0) (W10). The fluid itself has none: it is cold. In Einstein's gravity in full it says: the fluid's field cancels gravity's own part in the SCALAR curvature of the space of threads; what is left is the stars' pressure (W1, W4). That space is not flat; flat would be
  Q(s) = s, and no law.
HOW MUCH IS THAT? Exactly nothing below some pull: both halves, one number left open, a0 (W3, W4); that is more than the law asks. Fading faster than s^2: the match alone (W2), less than the law. For a fluid that is smooth at 0, this and a second slope that is not 0
  are together the law, both ways (W5). So the property is the law in other words, but for these margins, and NOT a reason. The scale symmetry behind it is Milgrom's (1997, 2009).
PUT IN: NCC1's premises; in W4 to W7 also that the push is always the stronger one, 0 < Q(s) < s; in W8 and R4 (b) that it is never the weaker one.
Part B: could something bring it about? R1 and R2 are known physics, of a hole and of a shell, not of this fluid, and give the first half only. R3 is a supposition with the law already in it. R4, a free ruler, is the property once more, and has a greatest value only where the match
  is there already. What speaks against each, and what else was tried, is in RESULT.md.
NOT COUNTED: the even pressure of dark energy itself, which is everywhere and not in NCC1's galaxies. At g = a0 it is some hundreds of times g^2/(8 pi G), and more at weaker pull, as 1/g^2.
NOT HERE: that nature has such a fluid, or a halo such pressures. The push on record has them only nearly, and only well above its threshold and below a0. How large a0 is; whether such a halo is stable; anything that moves; other shapes than round.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set Filter Topology
namespace WPW1
open NCC1

/-! ## Words -/

/-- **The halo's pressures added up,** times 4 pi G, where the whole pull is s, the stars' share included: the field's, 3 L - s Q (`field` in NCC1: -(s Q - L) along the pull, L across it, twice), and gravity's own, -s^2/2 -/
noncomputable def press (Q : ℝ → ℝ) (s : ℝ) : ℝ := 3 * (∫ z in (0 : ℝ)..s, Q z) - s * Q s - s ^ 2 / 2

/-- **The space of threads** round a body at rest: lengths are true lengths times the clock rate N. That is what it costs, seen from afar, to lay out a thread whose tension equals its energy per length (a cosmic string; no real thread), and such a thread at rest lies along
    the shortest lines of this space. It is the usual conformal 3-metric of bodies at rest. The -1 is a clock that runs evenly, so that all curvature of this metric is the space's own -/
noncomputable def threads (N A : ℝ → ℝ) (x : Event) : Tab := Matrix.diagonal ![-1, (N (x 1) * A (x 1)) ^ 2, (N (x 1) * x 1) ^ 2, (N (x 1) * x 1 * Real.sin (x 2)) ^ 2]

/-- the three pressures of a stress T, added up (for a metric g with nothing off the diagonal) -/
noncomputable def squeeze (g T : Tab) : ℝ := ∑ i : Fin 3, T i.succ i.succ / g i.succ i.succ

/-- gravity's own stress as Newton's gravity has it, (g_a g_b - h_ab g^2/2)/(4 pi G): g^2/(8 pi G) along the pull, as much with the other sign across it, twice. Only its space parts are used -/
noncomputable def own (G : ℝ) (B : Body) (x : Event) : Tab := fun a b =>
  ((![0, deriv B.N (x 1) / B.N (x 1), 0, 0] : Fin 4 → ℝ) a * (![0, deriv B.N (x 1) / B.N (x 1), 0, 0] : Fin 4 → ℝ) b - B.pull (x 1) ^ 2 / 2 * round B.N B.A x a b) / (4 * Real.pi * G)

/-! ## Part A. What the two halves are -/

/-- **W1. Pressures added up are the scalar curvature of the space of threads.** At every place of every exact galaxy of NCC1, nothing small and nothing weak: (a) all pressures added up, those of the stars and of the fluid's field and gravity's own -g^2/(8 pi G), are
    -N^2/(16 pi G) times the scalar curvature of the space of threads. (b) Where there is fluid and it has no extra energy, that sum is the stars' own, rs v^2/(1 - v^2), and the halo's `press`(g)/(4 pi G). (This is the trace of a textbook form of Einstein's equations at rest) -/
def W1 : Prop := ∀ (G R : ℝ) (Q : ℝ → ℝ) (B : Body), 0 < G → Fluid Q → Galaxy G Q R B → ∀ x : Event, x 1 ∈ Ioo 0 R → x 2 ∈ Ioo 0 Real.pi →
  let all : ℝ := squeeze (round B.N B.A x) (starStress B x + fluidStress G Q B x) - B.pull (x 1) ^ 2 / (8 * Real.pi * G)
  B.N (x 1) ^ 2 * Scal (threads B.N B.A) x = -(16 * Real.pi * G) * all ∧
  (0 < B.rc (x 1) → B.u (x 1) = 0 → all = B.rs (x 1) * B.v (x 1) ^ 2 / (1 - B.v (x 1) ^ 2) + press Q (B.pull (x 1)) / (4 * Real.pi * G))

/-- **W2. The first half.** For any fluid: push and weight agree to first order at weak pull, Q(s)/s to 1, if and only if the halo's pressures, added up, go to nothing beside the square of the pull. (Gravity's own alone is of the order of that square) -/
def W2 : Prop := ∀ Q : ℝ → ℝ, Fluid Q → (Tendsto (fun s => Q s / s) (𝓝[>] 0) (𝓝 1) ↔ Tendsto (fun s => press Q s / s ^ 2) (𝓝[>] 0) (𝓝 0))

/-- **W3.** (a) `press` is what stretching sets free: make a piece of the halo l times as large and leave the potentials as they are, so that the pull in it falls to s/l; then gravity's s^2/2 less the field's Lagrangian, times the volume, changes at the rate -press.
    (b) If the pressures add up to exactly nothing below s1, then Q(s) = s - k s^2 there, and the other way round: the match, and what is left over is a square. The number k stays open; it may be 0 or negative here (0 < Q(s) < s makes it positive, W4) -/
def W3 : Prop := ∀ Q : ℝ → ℝ, Fluid Q →
  (∀ s > 0, HasDerivAt (fun l : ℝ => l ^ 3 * ((s / l) ^ 2 / 2 - ∫ z in (0 : ℝ)..(s / l), Q z)) (-press Q s) 1) ∧
  ∀ s1 > 0, ((∀ s ∈ Ioo 0 s1, press Q s = 0) ↔ ∃ k, ∀ s ∈ Ioo 0 s1, Q s = s - k * s ^ 2)

/-- **W4. The same as a word on space.** Take a fluid with 0 < Q(s) < s and all its exact galaxies. The scalar curvature of the space of threads is that of the stars' own pressure alone, wherever there is fluid without extra energy and the pull is below s1, if and only if
    Q(s) = s - k s^2 for s below s1, with one number k > 0. And then the law of galaxies holds with a0 = 1/k -/
def W4 : Prop := ∀ (G s1 : ℝ) (Q : ℝ → ℝ), 0 < G → 0 < s1 → Fluid Q → (∀ s, 0 < s → 0 < Q s ∧ Q s < s) →
  ((∀ (R : ℝ) (B : Body), Galaxy G Q R B → ∀ x : Event, x 1 ∈ Ioo 0 R → x 2 ∈ Ioo 0 Real.pi → 0 < B.rc (x 1) → B.u (x 1) = 0 → B.pull (x 1) < s1 →
      B.N (x 1) ^ 2 * Scal (threads B.N B.A) x = -(16 * Real.pi * G) * (B.rs (x 1) * B.v (x 1) ^ 2 / (1 - B.v (x 1) ^ 2))) ↔
    ∃ k > 0, ∀ s ∈ Ioo 0 s1, Q s = s - k * s ^ 2) ∧
  ∀ k > 0, (∀ s ∈ Ioo 0 s1, Q s = s - k * s ^ 2) → Law G (1 / k) Q

/-- **W5. For a smooth fluid it is the law if b is not 0, both ways.** Take a fluid with 0 < Q(s) < s that is smooth at 0, b its second slope there. It gives the law with some a0 if and only if its halo's pressures, added up, go to nothing beside the square of the pull, and b is not 0.
    And then a0 = -2/b. (The first of the two is the match, W2; the second half of the law is that b is not 0, and that is put in) -/
def W5 : Prop := ∀ (G b : ℝ) (Q Q1 : ℝ → ℝ), 0 < G → Fluid Q → (∀ s, 0 < s → 0 < Q s ∧ Q s < s) → Q 0 = 0 → (∀ᶠ s in 𝓝 0, HasDerivAt Q (Q1 s) s) → HasDerivAt Q1 b 0 →
  ((∃ a0 > 0, Law G a0 Q) ↔ Tendsto (fun s => press Q s / s ^ 2) (𝓝[>] 0) (𝓝 0) ∧ b ≠ 0) ∧ ∀ a0 > 0, Law G a0 Q → a0 = -2 / b

/-- W6. A fluid that need not be smooth: if the pressures, added up, stay below K s^4 at weak pull, then (s - Q)/s^2 has a limit k >= 0. If k > 0 the law holds with a0 = 1/k; if k = 0 it holds for no a0 -/
def W6 : Prop := ∀ (Q : ℝ → ℝ) (K s1 : ℝ), Fluid Q → (∀ s, 0 < s → 0 < Q s ∧ Q s < s) → 0 < s1 → (∀ s ∈ Ioo 0 s1, |press Q s| ≤ K * s ^ 4) →
  ∃ k ≥ 0, Tendsto (fun s => (s - Q s) / s ^ 2) (𝓝[>] 0) (𝓝 k) ∧ (0 < k → ∀ G > 0, Law G (1 / k) Q) ∧ (k = 0 → ∀ G > 0, ∀ a0 > 0, ¬ Law G a0 Q)

/-- W7. What the law takes, smooth or not: if a fluid with 0 < Q(s) < s gives the law, with whatever a0, then its halo's pressures, added up, go to nothing beside the THIRD power of the pull. (Between that and W6's fourth power there is a gap: if they fade only a little
    faster than s^3, a0 may drift for ever) -/
def W7 : Prop := ∀ (G a0 : ℝ) (Q : ℝ → ℝ), 0 < G → 0 < a0 → Fluid Q → (∀ s, 0 < s → 0 < Q s ∧ Q s < s) → Law G a0 Q → Tendsto (fun s => press Q s / s ^ 3) (𝓝[>] 0) (𝓝 0)

/-- W8. How close is the match? Fluid from the centre out to r, at most as heavy as it pushes, no extra energy at r: by how much its weight falls short of the push at r IS the stars' share of the pull there, G M/(r^2 g), M the ordinary matter inside r, but for at most
    4 w^2/(r g), w the square of the greatest speed inside r or the greatest extra energy there (w up to 1/10). (NCC1's G2, divided by r g) -/
def W8 : Prop := ∀ (G R : ℝ) (Q : ℝ → ℝ) (B : Body), 0 < G → Fluid Q → Galaxy G Q R B → ∀ r ∈ Ioo 0 R, B.Filled r → (∀ s, 0 < s → s ≤ r → Q (B.E s) ≤ B.E s) → B.u r = 0 →
  ∀ w ≤ 1 / 10, B.Slow r w → abs ((1 - Q (B.pull r) / B.pull r) - G * B.stars r / (r ^ 2 * B.pull r)) ≤ 4 * w ^ 2 / (r * B.pull r)

/-- W9. This is about something: for every a0 there is a fluid with 0 < Q(s) < s whose halos' pressures add up to exactly nothing below a0/2 and which gives the law with this a0; and it has an exact galaxy, stars and fluid everywhere in it, at every pull -/
def W9 : Prop := ∀ G a0 : ℝ, 0 < G → 0 < a0 → ∃ Q : ℝ → ℝ, Fluid Q ∧ (∀ s, 0 < s → 0 < Q s ∧ Q s < s) ∧ (∀ s ∈ Ioo 0 (a0 / 2), press Q s = 0) ∧ Law G a0 Q ∧
  ∀ g > 0, ∃ (R : ℝ) (B : Body), 0 < R ∧ Galaxy G Q R B ∧ ∀ r ∈ Ioo 0 R, B.pull r = g ∧ B.u r = 0 ∧ 0 < B.rc r ∧ 0 < B.rs r

/-- **W10. Direction by direction they are not nothing.** (a) W1 direction by direction: Einstein's tensor of the space of threads is 8 pi G times the stress of all, gravity's own counted. (b) Where there is fluid without extra energy and Q(s) = s - k s^2, the halo's pressures,
    gravity's own counted, are 2/3 along the pull, -1/3 and -1/3 across it, times k g^3/(4 pi G). So, unless k = 0, they curve the space of threads, though they add nothing to its scalar curvature -/
def W10 : Prop := ∀ (G R : ℝ) (Q : ℝ → ℝ) (B : Body), 0 < G → Fluid Q → Galaxy G Q R B → ∀ x : Event, x 1 ∈ Ioo 0 R → x 2 ∈ Ioo 0 Real.pi →
  (∀ i j : Fin 3, Ric (threads B.N B.A) i.succ j.succ x - Scal (threads B.N B.A) x / 2 * threads B.N B.A x i.succ j.succ =
    8 * Real.pi * G * ((starStress B x + fluidStress G Q B x) i.succ j.succ + own G B x i.succ j.succ)) ∧
  ∀ k s1 : ℝ, (∀ s ∈ Ioo 0 s1, Q s = s - k * s ^ 2) → 0 < B.rc (x 1) → B.u (x 1) = 0 → B.pull (x 1) < s1 →
    (fluidStress G Q B x + own G B x) 1 1 / round B.N B.A x 1 1 = 2 / 3 * k * B.pull (x 1) ^ 3 / (4 * Real.pi * G) ∧
    ∀ i : Fin 4, 2 ≤ i → (fluidStress G Q B x + own G B x) i i / round B.N B.A x i i = -(1 / 3) * k * B.pull (x 1) ^ 3 / (4 * Real.pi * G)

/-! ## Part B. Could something bring it about? -/

/-- clock rate squared round a hole of weight M and push q in an expanding space, h = H^2 of the empty space far away. M and q in the same units (G = 1): but for the expansion, which carries them apart, two of them far from each other neither fall together nor fly apart if M = q -/
noncomputable def hole (M q h r : ℝ) : ℝ := 1 - 2 * M / r + q ^ 2 / r ^ 2 - h * r ^ 2

/-- **R1. Heat.** (a) Where `hole` is positive it solves Einstein's equations with a push of Maxwell's kind (Q(s) = s, strength q/r^2) and dark energy of density 3 h/(8 pi G). (b) Let p be the hole's outer edge and c the edge of the universe. An edge is as warm as the clock rate
    squared is steep there (Hawking, and Gibbons with him; not proved here). The hole is warmer than the universe if and only if its weight beats its push, and as warm if and only if M = q. (c) There are such holes: M = q = 1, h = 9/256.
    So IF heat runs from the warmer edge to the colder and the push cannot leak away, such a hole ends where push and weight match, and nobody has put that in. (Known: Romans 1992. First half only; no a0) -/
def R1 : Prop :=
  (∀ (G M q h : ℝ) (x : Event), 0 < G → 0 < x 1 → x 2 ∈ Ioo 0 Real.pi → 0 < hole M q h (x 1) →
    let N : ℝ → ℝ := fun r => √(hole M q h r)
    let A : ℝ → ℝ := fun r => 1 / √(hole M q h r)
    Einstein G (round N A) (fun z a b => field G (fun s => s) (round N A z) ![-N (z 1), 0, 0, 0] ![0, A (z 1), 0, 0] (q / z 1 ^ 2) a b - 3 * h / (8 * Real.pi * G) * round N A z a b) x) ∧
  (∀ M q h p c : ℝ, 0 ≤ q → 0 < h → 0 < p → p < c → hole M q h p = 0 → hole M q h c = 0 → 0 ≤ deriv (hole M q h) p →
    (-deriv (hole M q h) c < deriv (hole M q h) p ↔ q < M) ∧ (deriv (hole M q h) p = -deriv (hole M q h) c ↔ M = q)) ∧
  (hole 1 1 (9 / 256) (4 / 3) = 0 ∧ hole 1 1 (9 / 256) 4 = 0 ∧ deriv (hole 1 1 (9 / 256)) (4 / 3) = 3 / 16 ∧ deriv (hole 1 1 (9 / 256)) 4 = -(3 / 16))

/-- R2. A thing that is nothing but its push (G = 1). Its weight m is its bare mass m0, and the energy of its push, less that of its own pull, all of it on a thin shell. (a) With eps the shell's radius in the coordinate of Arnowitt, Deser and Misner (1960): as eps goes to
    nothing the weight becomes the push, m = |e|, whatever m0 was. But for m0 > -|e| that shell does not shrink to nothing: its true radius goes to (|e| + m0)/2 (not proved here). (b) With the true radius R the weight is m0 + (e^2 - m0^2)/(2 R), the bare mass in the pull's
    part, and runs off without end as R goes to nothing, unless |e| = |m0| already. (That both sums are Einstein's is not proved here. First half only; no a0) -/
def R2 : Prop :=
  (∀ (m0 e : ℝ) (m : ℝ → ℝ), (∀ᶠ eps in 𝓝[>] 0, 0 ≤ m eps ∧ m eps = m0 + e ^ 2 / (2 * eps) - m eps ^ 2 / (2 * eps)) → Tendsto m (𝓝[>] 0) (𝓝 |e|)) ∧
  ∀ m0 e : ℝ, |e| ≠ |m0| → Tendsto (fun R : ℝ => |m0 + (e ^ 2 - m0 ^ 2) / (2 * R)|) (𝓝[>] 0) atTop

/-- R3. The warmth of empty expanding space. Whoever is pushed with s there feels the warmth of sqrt(s^2 + H^2), who is not pushed that of H (Deser and Levin 1997; not proved here). Suppose, after Milgrom 1999, that the stars' share of the pull is the difference. That is a whole
    law of galaxies already, put in by hand; the theorem only reads off its weak end, which has both halves, with a0 = 2 H. That is about ten times the measured a0. (`Law` is for galaxies in a space that does not expand) -/
def R3 : Prop := ∀ H > 0, let Q : ℝ → ℝ := fun s => s - (√(s ^ 2 + H ^ 2) - H)
  Fluid Q ∧ (∀ s, 0 < s → 0 < Q s ∧ Q s < s) ∧ Equal Q (2 * H) ∧ ∀ G > 0, Law G (2 * H) Q

/-- R4. A free ruler: the property once more, and no way round the match. Let F(s) be gravity's s^2/2 less the Lagrangian of all else, and suppose the scale l were free at each place and took the value that makes l^3 F(s/l) GREATEST. (a) If there is such a value at one pull there is one at
    every pull, and what is left is C s^3: the cube comes from the scaling alone. (b) But a fluid with Q(s) <= s has a greatest value only if push and weight agree to first order already: the match must be put in first. (c) With no push at all, F = s^2/2 - V, a constant would do
    in its place, with a0 = sqrt(6 V) (C is 1/(3 a0)), but only if V > 0, an energy density below nothing. Dark energy has the other sign, and then there is no greatest value -/
def R4 : Prop :=
  (∀ (F : ℝ → ℝ) (C s : ℝ), 0 < s → IsLUB ((fun l : ℝ => l ^ 3 * F (1 / l)) '' Ioi 0) C → IsLUB ((fun l : ℝ => l ^ 3 * F (s / l)) '' Ioi 0) (C * s ^ 3)) ∧
  (∀ Q : ℝ → ℝ, Fluid Q → (∀ s > 0, Q s ≤ s) → BddAbove ((fun l : ℝ => l ^ 3 * ((1 / l) ^ 2 / 2 - ∫ z in (0 : ℝ)..(1 / l), Q z)) '' Ioi 0) → Tendsto (fun s => Q s / s) (𝓝[>] 0) (𝓝 1)) ∧
  (∀ V > 0, IsLUB ((fun l : ℝ => l ^ 3 * ((1 / l) ^ 2 / 2 - V)) '' Ioi 0) (1 / (3 * √(6 * V)))) ∧ ∀ V ≤ 0, ¬ BddAbove ((fun l : ℝ => l ^ 3 * ((1 / l) ^ 2 / 2 - V)) '' Ioi 0)

/-! ## Part C. Altered statements, each to be proved false -/

/-- X1. It would be enough for the match that the pressures of the field alone add up to nothing, gravity's own left out -/
def X1 : Prop := ∀ Q : ℝ → ℝ, Fluid Q → (∀ s > 0, 0 < Q s) → (∀ s > 0, 3 * (∫ z in (0 : ℝ)..s, Q z) - s * Q s = 0) → Tendsto (fun s => Q s / s) (𝓝[>] 0) (𝓝 1)
/-- X2. The first half alone, without a word on what is left over, would give the law with some a0 -/
def X2 : Prop := ∀ Q : ℝ → ℝ, Fluid Q → (∀ s, 0 < s → 0 < Q s ∧ Q s < s) → Tendsto (fun s => press Q s / s ^ 2) (𝓝[>] 0) (𝓝 0) → ∃ a0 > 0, Law 1 a0 Q
/-- X3. Pressures that add up to nothing would say how large a0 is -/
def X3 : Prop := ∃ a0 > 0, ∀ Q : ℝ → ℝ, Fluid Q → (∀ s, 0 < s → 0 < Q s ∧ Q s < s) → (∃ s1 > 0, ∀ s ∈ Ioo 0 s1, press Q s = 0) → Law 1 a0 Q
/-- X4. R1 (b) at any edge of the hole, the inner one too -/
def X4 : Prop := ∀ M q h p c : ℝ, 0 ≤ q → 0 < h → 0 < p → p < c → hole M q h p = 0 → hole M q h c = 0 → (-deriv (hole M q h) c < deriv (hole M q h) p ↔ q < M)
/-- X5. If the halo's pressures add up to nothing, Einstein's tensor of the space of threads has no part along the pull either (the stars, on their circles, press nothing along it) -/
def X5 : Prop := ∀ (G R s1 : ℝ) (Q : ℝ → ℝ) (B : Body), 0 < G → Fluid Q → (∀ s, 0 < s → 0 < Q s ∧ Q s < s) → (∀ s ∈ Ioo 0 s1, press Q s = 0) → Galaxy G Q R B → ∀ x : Event, x 1 ∈ Ioo 0 R → x 2 ∈ Ioo 0 Real.pi →
  0 < B.rc (x 1) → B.u (x 1) = 0 → B.pull (x 1) < s1 → Ric (threads B.N B.A) 1 1 x - Scal (threads B.N B.A) x / 2 * threads B.N B.A x 1 1 = 0

end WPW1
