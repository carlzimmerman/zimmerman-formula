import LCC22_Statement
/-! LCC23, frozen statements: AN EXACT HALO AROUND A MASS, in the action on record since 2026-12-26 (STA1's push with OWH13's even clock).
LCC22 wrote out an exact lone ball held up by the push. But the push in it stayed below the stretch of its rule that gives the law of galaxies, so nothing was said on that law. Here a mass is put in the middle, and calm matter around it. The push gets strong enough, and the law of galaxies can be put to the test in an exact world: no equation is put in by hand, and nothing is dropped as small.
WHAT IT LOOKS LIKE. All fields depend on the distance from one centre alone, and nothing changes with time. From the centre outwards:
the core: a ball of matter at rest whose rest mass is twice its calm charge at every place;
a gap without matter;
the halo: plain calm matter at rest, its rest mass equal to its charge at every place;
no matter from there on. The push goes on a little and ends; from its end on the metric is exactly Schwarzschild's.
Gravity pulls the matter in, the push drives it out, and the two cancel at every place but the centre.
WHAT IS CLAIMED OF THE HALO. Let g be gravity's pull there, A the area radius (girth over 2 pi), and M the core's excess: its rest mass less its charge. Then g^2/(a0 + g) - eps g = G M/A^2, up to an error of at most 2 a0^2 A (c = 1). That is the law of galaxies with the record's eps, and M stands where the ordinary mass stands in it. So a body circles there with nearly the same speed at every distance: v^4 = G M a0 up to the factor (a0 + g)/a0 and at most a fifth.
THE PRICE, said first.
Lambda is zero, put in by hand. In nature it is above zero. On one of the record's two footings a0 is itself tied to the density that Lambda stands for. Here a0 and the threshold's rule are kept while Lambda is set to zero.
THE MASS IN THE MIDDLE IS NOT ORDINARY MATTER. In the action ordinary matter is dust without charge: nothing holds it up, so it cannot rest. The core is calm matter with more rest mass than charge, which the record allows. What the halo feels of it is its excess, and for ordinary matter that would be all of its mass. But a world with ordinary matter in the middle is not written out here.
The core's ratio two, the gap and the halo's outer edge are chosen by hand. In the halo nothing is fitted: the ratio is one, and how dense the matter lies follows from the equations.
The core's matter lies denser toward the centre, like 1/r. The pull does not fade there; it turns over from one side to the other. At the centre itself the equations hold in the integrated sense, which is the sense of `Steady`.
The number that the threshold reads is chosen, as in LCC22. Zero is allowed.
THE LAW'S SHAPE IS NOT EXPLAINED. It comes from the push's rule E/(1 + E), which is part of the action. What is new is that it holds in an exact world with all of Einstein's gravity, and how well.
Nothing is proved here: every `def W... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
c = 1, signs (- + + +). `Body`, `far`, `out`, `story`, `stuff`, `pull` and `push` are LCC22's, `Acts` LCC19's, `Steady` ("the action allows it") LCC12's: all unchanged. `Steady` changes one field at a time, each change smooth and zero outside some bounded piece of space-time; it may reach over the centre, so that a hidden point mass or point charge there would be seen.
NOT SAID HERE.
How such a world could come about, or that it stays so when it is disturbed. It is not called stable.
What holds with Lambda above zero.
That a real galaxy is such a world, or that the three failures on record (small satellites, the Milky Way, galaxies in clusters) are touched.
That any of this is an advantage over ordinary gravity, or that nature is so.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set
open scoped ContDiff
namespace LCC23
open LCC1 LCC2 LCC3 LCC13 LCC19 LCC22

/-! ## A. The world -/

/-- the area radius at distance r: the girth of the sphere there over 2 pi -/
noncomputable def area (b : Body) (r : ℝ) : ℝ := r * b.B r

/-- the speed of a small body without charge that circles at distance r, as those at rest there measure it: its square is the slope of ln N along ln of the area radius -/
noncomputable def circ (b : Body) (r : ℝ) : ℝ := √(r * deriv b.N r / b.N r / (1 + r * deriv b.B r / b.B r))

/-- WHAT IS CLAIMED OF THE WORLD b. w: the action's numbers and the threshold's rule. mu0: the number the threshold reads. c1, c3: the area radii of the core and of the halo's outer edge, times a0. R1: the core's edge. R2, R3: the halo's inner and outer edge. R4: where the push ends. Mc: the core's excess, rest mass less charge. mass: the mass seen from outside (times G) -/
structure Galaxy (w : Law) (mu0 c1 c3 : ℝ) (b : Body) (R1 R2 R3 R4 Mc mass : ℝ) : Prop where
  /-- THE ACTION ON RECORD IS STATIONARY THERE, at all times and in all of space, under every smooth change of any one field within a bounded piece -/
  allowed : LCC12.Steady w b.stuff univ b.story.F b.story.l
  reads : b.mu = mu0
  /-- clock's rate, rods and potential are continuous everywhere, at the centre too -/
  whole : Continuous b.N ∧ Continuous b.B ∧ Continuous b.y ∧ ∀ r, 0 < b.N r ∧ 0 < b.B r
  /-- off the centre they have a continuous slope, and the slopes are bounded on every bounded piece, up to the centre -/
  slopes : (∀ r, 0 < r → ContDiffAt ℝ 1 b.N r ∧ ContDiffAt ℝ 1 b.B r ∧ ContDiffAt ℝ 1 b.y r) ∧
    ∀ A : ℝ, ∃ C : ℝ, ∀ r, 0 < r → r ≤ A → |deriv b.N r| ≤ C ∧ |deriv b.B r| ≤ C ∧ |deriv b.y r| ≤ C
  /-- the flows are continuous off the centre and bounded on every bounded piece, up to the centre -/
  flows : (∀ r, 0 < r → ContinuousAt b.P r ∧ ContinuousAt b.Q r ∧ ContinuousAt b.Z r ∧ ContinuousAt b.Xi r) ∧
    ∀ A : ℝ, ∃ C : ℝ, ∀ r, 0 < r → r ≤ A → |b.P r| ≤ C ∧ |b.Q r| ≤ C ∧ |b.Z r| ≤ C ∧ |b.Xi r| ≤ C
  edges : 0 < R1 ∧ R1 < R2 ∧ R2 < R3 ∧ R3 < R4
  /-- how large it is: the core and the halo's outer edge as asked, the gap no wider than a quarter of the core, and the push's end not far out -/
  sizes : w.c.a0 * area b R1 = c1 ∧ area b R2 ≤ 5 / 4 * area b R1 ∧ w.c.a0 * area b R3 = c3 ∧ w.thr mu0 * area b R4 ^ 2 ≤ area b R3 ^ 2
  /-- THE CORE: matter at every place but the centre, its rest mass twice its charge -/
  core : ∀ r, 0 < r → r ≤ R1 → 0 < b.m r ∧ b.M r = 2 * b.m r
  gap : ∀ r, R1 < r → r < R2 → b.M r = 0 ∧ b.m r = 0
  /-- THE HALO: matter at every place, its rest mass equal to its charge -/
  halo : ∀ r, R2 ≤ r → r ≤ R3 → 0 < b.m r ∧ b.M r = b.m r
  outside : ∀ r, R3 < r → b.M r = 0 ∧ b.m r = 0
  /-- no jumps within the core and within the halo, and toward the centre it grows no faster than 1/r: so the core's mass is finite, and every integral of `allowed` is a true one -/
  finite : ContinuousOn b.m (Ioc 0 R1) ∧ ContinuousOn b.m (Icc R2 R3) ∧ ∃ C : ℝ, ∀ r, 0 < r → r ≤ R1 → r * b.M r ≤ C
  /-- the push acts everywhere within R4 but at the centre, and nowhere else -/
  acts : ∀ e, Acts w b.story e ↔ 0 < far e ∧ far e < R4
  /-- THE PUSH HOLDS IT UP: the weight of the rest mass and the push on the calm charge are equal -/
  held : ∀ r, 0 < r → b.M r * b.pull r = b.m r * b.push r
  /-- THE PUSH IS STRONG: out to the halo's edge it is in the stretch of its rule that gives the law of galaxies, and in the core it is about three times a0 -/
  strong : (∀ r, 0 < r → r ≤ R3 → w.c.a0 * w.thr mu0 / (1 - w.thr mu0) ≤ b.push r) ∧ ∀ r, 0 < r → r ≤ R1 → 29 / 10 * w.c.a0 ≤ b.push r
  /-- the halo starts where the pull is about a0 -/
  start : 9 / 10 * w.c.a0 ≤ b.pull R2 ∧ ∀ r, R2 ≤ r → r ≤ R3 → b.pull r ≤ 11 / 10 * w.c.a0
  /-- THE MASS IN THE MIDDLE: all rest mass of the core less all its charge -/
  middle : Mc = ∫ r in (0 : ℝ)..R1, 4 * Real.pi * r ^ 2 * (b.M r - b.m r)
  /-- how much that is, for a core of this size -/
  much : 7 / 10 * c1 ^ 2 ≤ w.c.a0 * (w.c.G * Mc) ∧ w.c.a0 * (w.c.G * Mc) ≤ 9 / 10 * c1 ^ 2
  /-- THE LAW OF GALAXIES holds in the halo, with that mass, up to an error of at most 2 a0^2 A -/
  law : ∀ r, R2 ≤ r → r ≤ R3 → |b.pull r ^ 2 / (w.c.a0 + b.pull r) - w.c.eps * b.pull r - w.c.G * Mc / area b r ^ 2| ≤ 2 * w.c.a0 ^ 2 * area b r
  /-- THE SPEED OF A CIRCLING BODY in the halo: its fourth power is G M a0, up to the factor (a0 + g)/a0 and at most a fifth -/
  flat : ∀ r, R2 ≤ r → r ≤ R3 → 19 / 20 * (w.c.G * Mc * w.c.a0) ≤ circ b r ^ 4 ∧ circ b r ^ 4 ≤ 6 / 5 * (w.c.G * Mc * (w.c.a0 + b.pull r))
  /-- LONE: from R4 on the metric is exactly Schwarzschild's for the mass, and the potential is zero. (The flux goes on, below the threshold, and so do the flows that keep the three numbers even) -/
  alone : 0 < mass ∧ ∀ r, R4 ≤ r → b.N r = (1 - mass / (2 * r)) / (1 + mass / (2 * r)) ∧ b.B r = (1 + mass / (2 * r)) ^ 2 ∧ b.y r = 0

/-! ## B. The targets -/

/-- W1. THERE IS AN EXACT HALO AROUND A MASS, for every G and a0 above zero (so for either footing), every threshold rule that has a continuous slope where it is read and a value D0 there of at most 1/8, every eps up to D0/8, every size of the core, and every outer edge of the halo from 5/4 of the core out to 4/(5 D0) times the core (10.8 with the record's D0), as long as that edge lies within D0^2/100 of the length c^2/a0. Lambda is zero -/
def W1 : Prop := ∀ (w : Law) (mu0 c1 c3 : ℝ), w.Lam = 0 → ContDiffAt ℝ 1 w.thr mu0 → w.thr mu0 ≤ 1 / 8 → 8 * w.c.eps ≤ w.thr mu0 →
  0 < c1 → 5 / 4 * c1 < c3 → w.thr mu0 * c3 ≤ 4 / 5 * c1 → c3 ≤ w.thr mu0 ^ 2 / 100 →
  ∃ (b : Body) (R1 R2 R3 R4 Mc mass : ℝ), Galaxy w mu0 c1 c3 b R1 R2 R3 R4 Mc mass

/-- W2. IT CAN BE HAD WITH THE RECORD'S OWN KIND OF THRESHOLD RULE AND ITS NUMBERS: the square of the threshold is a constant plus a multiple of the mean charge, eps = 0.003, the threshold is 0.0741 where it is read, and the halo reaches to anything from twice to ten times the core. Then the law of galaxies holds from 5/4 of the core at most out to there, and the speeds of circling bodies at any two places of the halo differ by at most 30 per cent. (With nothing but the core's mass, ordinary gravity would have the speed fall by a factor of 2.8 between 5/4 and ten times the core) -/
def W2 : Prop := ∀ (c : Par) (p q mu0 c1 c3 : ℝ), c.eps = 3 / 1000 → 0 ≤ p → 0 ≤ q → 0 ≤ mu0 → p + q * mu0 = (741 / 10000) ^ 2 → 0 < c1 → 2 * c1 ≤ c3 → c3 ≤ 10 * c1 → c3 ≤ 1 / 20000 →
  ∃ (w : Law) (b : Body) (R1 R2 R3 R4 Mc mass : ℝ), w.c = c ∧ w.Lam = 0 ∧ (∀ x, 0 ≤ x → 0 < p + q * x → w.thr x ^ 2 = p + q * x) ∧ w.thr mu0 = 741 / 10000 ∧
    Galaxy w mu0 c1 c3 b R1 R2 R3 R4 Mc mass ∧ ∀ r s, R2 ≤ r → r ≤ R3 → R2 ≤ s → s ≤ R3 → circ b r ≤ 13 / 10 * circ b s

/-! ## C. Altered statements, to be proved false -/

/-- F1. "In a round world at rest that the action allows, the push never gets beyond the start of the stretch that gives the law of galaxies." False: in the core of W1's world it is about three times a0 -/
def F1 : Prop := ∀ (w : Law) (b : Body), w.thr b.mu < 1 → LCC12.Steady w b.stuff univ b.story.F b.story.l → ∀ r, 0 < r → b.push r ≤ w.c.a0 * w.thr b.mu / (1 - w.thr b.mu)

/-- F2. "In every such halo the law of galaxies holds exactly, with no error at all." False: Einstein's gravity leaves a small trace -/
def F2 : Prop := ∀ (w : Law) (mu0 c1 c3 : ℝ) (b : Body) (R1 R2 R3 R4 Mc mass : ℝ), Galaxy w mu0 c1 c3 b R1 R2 R3 R4 Mc mass →
  ∀ r, R2 ≤ r → r ≤ R3 → b.pull r ^ 2 / (w.c.a0 + b.pull r) - w.c.eps * b.pull r = w.c.G * Mc / area b r ^ 2

end LCC23
