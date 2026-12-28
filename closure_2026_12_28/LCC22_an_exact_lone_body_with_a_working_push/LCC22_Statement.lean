import LCC19_Statement_2
/-! LCC22, frozen statements: AN EXACT LONE BODY WITH A WORKING PUSH, in the action on record since 2026-12-26 (STA1's push with OWH13's even clock).
LCC21 wrote out an exact world in which the push acts, but as a box of endless flat layers, with Lambda below zero and a threshold rule far steeper than the record's. It left open whether there is one around a lone body. Here one is to be written out: a ball of calm matter at rest, alone in endless space, held up by the push at every place of it but the centre. The whole action is stationary there, at all times, under changes of every field, all ten parts of the metric among them. No equation is put in by hand, and nothing is dropped as small.
WHAT IT LOOKS LIKE. All fields depend on the distance r from one centre alone, and nothing changes with time. Within R lies matter with rest mass and calm charge, and rests. Gravity pulls it in, the push drives it out, and the two cancel. Beyond R lies no matter. The push still acts beyond the edge, up to R2; from there on the push is zero, the metric is exactly Schwarzschild's, and it fades to flat space. Clock's rate and size of rods are continuous everywhere, their slopes are continuous off the centre and bounded on every bounded piece. `del` is the ball's depth: pull times area radius at the edge is no less than del (times c^2), and about del if eps is small.
THE PRICE, said first.
Lambda is zero, put in by hand. In nature it is above zero. On one of the record's two footings a0 is itself tied to the density that Lambda stands for, and so is the constant in the threshold's rule. Here a0 and that rule are kept while Lambda is set to zero.
There is no ordinary matter in it. So nothing is said on the law of galaxies. The push in the ball lies between a0 D0/(1 - eps) and a little more, below the stretch of its rule that gives that law, though only just (F2). The pull is nearly the same at every distance, so the speed of a circling body would grow outwards like the square root of r. It is not flat.
The matter lies denser toward the centre, like 1/r (the entry `finite` lets it, and by hand it does). The pull does not fade there; it turns over from one side to the other. The curvature grows without bound toward the centre, like 1/r, and at the centre itself the equations hold in the integrated sense, which is the sense of `Steady`. By hand, with a smooth centre such matter could not be held at rest: near a smooth centre the flux is below the threshold and there is no push.
How much rest mass and how much calm charge lies at each distance is chosen so that all stands still. It is one kind of matter in the action's sense, but its ratio of rest mass to charge is not the same everywhere: by hand the excess falls from about the share del near the centre to about half of it at the edge. Rest mass is never below charge, as the record asks of calm matter. Balls of dust with an electric charge held in balance in this way have long been known in ordinary gravity (Majumdar, Papapetrou).
The number that the threshold reads is chosen. It is the mean charge in a box. A lone ball in endless space has the mean charge zero, and the action does not ask that the two agree. Zero is allowed.
WHAT IS NEW AGAINST LCC21. No box, no Lambda below zero, and any threshold rule that has a continuous slope where it is read and a value there of at least eps + 2 del, among them the record's own kind, whose square is a constant plus a multiple of the mean charge (W2).
Nothing is proved here: every `def W... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
c = 1, signs (- + + +). t = e 0 numbers the clock's slices, e 1, e 2, e 3 are the places. `Story` is LCC13's, `Acts` LCC19's, `Steady` ("the action allows it") LCC12's: all unchanged. `Steady` changes one field at a time, each change smooth and zero outside some bounded piece of space-time; it may reach over the centre, so that a hidden point mass or point charge there would be seen.
NOT SAID HERE.
How such a body could come about, or that it stays so when it is disturbed. Nothing is said of small changes of it, and it is not called stable.
What holds with Lambda above zero.
That a real galaxy's halo is such a ball. That the three failures on record (small satellites, the Milky Way, galaxies in clusters) are touched.
That any of this is an advantage over ordinary gravity, or that nature is so.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set
open scoped ContDiff
namespace LCC22
open LCC1 LCC2 LCC3 LCC13 LCC19

/-! ## A. The world -/

/-- the distance of a place from the centre, as the coordinates count it -/
noncomputable def far (e : Event) : ℝ := ‖place e‖

/-- the direction away from the centre, of length one in the coordinates (at the centre: zero) -/
noncomputable def out (e : Event) : Space := (far e)⁻¹ • place e

/-- WHAT A ROUND WORLD AT REST IS WRITTEN WITH: functions of the distance from the centre. N: the clock's rate. B: the size of rods. y: the calm charge's potential (the push follows N y). P, Q, Z, Xi: the four flows, along the radius. M, m: rest mass and calm charge in each unit of coordinate volume. mu: the number that the threshold reads -/
structure Body where
  (N B y P Q Z Xi M m : ℝ → ℝ)
  mu : ℝ

/-- THE WORLD ITSELF, in all of endless space and at all times: the metric is -N^2 dt^2 + B^2 dx^2, the helper and the two other potentials are zero, the matter rests -/
noncomputable def Body.story (b : Body) : Story 1 where
  N e := b.N (far e)
  h e i j := if i = j then b.B (far e) ^ 2 else 0
  l _ := 0
  F :=
    { g := fun e => LCC10.mix (b.N (far e)) 0 fun i j => if i = j then b.B (far e) ^ 2 else 0
      y := fun e => b.y (far e)
      nu := fun _ => 0
      kap := fun _ => 0
      mu := fun _ => b.mu
      P := fun e => b.P (far e) • out e
      Q := fun e => b.Q (far e) • out e
      Z := fun e => b.Z (far e) • out e
      Xi := fun e => b.Xi (far e) • out e
      v := fun _ _ => 0 }

/-- its matter: one kind, calm matter -/
noncomputable def Body.stuff (b : Body) : Fin 1 → Kind := fun _ => ⟨fun x => b.M ‖x‖, fun x => b.m ‖x‖, 1⟩

/-- GRAVITY'S PULL at distance r: the weight, for each unit of rest mass, of a body that rests there -/
noncomputable def Body.pull (b : Body) (r : ℝ) : ℝ := deriv b.N r / (b.N r * b.B r)

/-- THE PUSH at distance r, outwards, for each unit of calm charge at rest there -/
noncomputable def Body.push (b : Body) (r : ℝ) : ℝ := -deriv (fun s => b.N s * b.y s) r / (b.N r * b.B r)

/-- WHAT IS CLAIMED OF THE WORLD b. w: the action's numbers and the threshold's rule. mu0: the number the threshold reads. del: the ball's depth. R: the ball's edge. R2: where the push ends. mass: the mass seen from outside (times G) -/
structure Lone (w : Law) (mu0 del : ℝ) (b : Body) (R R2 mass : ℝ) : Prop where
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
  /-- the push reaches beyond the ball, but not far: the square of the area radius grows from R to R2 by at most the share eps/((1 - eps)(1 - del)^2) -/
  edges : 0 < R ∧ R < R2 ∧ (R2 * b.B R2) ^ 2 ≤ (1 + w.c.eps / ((1 - w.c.eps) * (1 - del) ^ 2)) * (R * b.B R) ^ 2
  /-- how large the ball is: its area radius (its girth divided by 2 pi) -/
  size : R * b.B R = del * (1 - del) * √(1 - w.c.eps) / (w.c.a0 * w.thr mu0)
  /-- MATTER at every place of the ball but the centre: calm charge above zero, rest mass no less than the charge, and more by at most the share del/(1 - del) -/
  inside : ∀ r, 0 < r → r ≤ R → 0 < b.m r ∧ b.m r ≤ b.M r ∧ (1 - del) * b.M r ≤ b.m r
  outside : ∀ r, R < r → b.M r = 0 ∧ b.m r = 0
  /-- it has no jumps within the ball, and grows toward the centre no faster than 1/r: so the ball's mass is finite, and every integral of `allowed` is a true one -/
  finite : ContinuousOn b.M (Ioc 0 R) ∧ ContinuousOn b.m (Ioc 0 R) ∧ ∃ C : ℝ, ∀ r, 0 < r → r ≤ R → r * b.M r ≤ C
  /-- THE PUSH ACTS everywhere within R2 but at the centre, and nowhere else -/
  acts : ∀ e, Acts w b.story e ↔ 0 < far e ∧ far e < R2
  /-- how strong pull and push are in the ball: neither below a0 D0/(1 - eps), neither above 1/(1 - del)^2 times that -/
  strong : ∀ r, 0 < r → r ≤ R → w.c.a0 * w.thr mu0 / (1 - w.c.eps) ≤ b.pull r ∧ b.pull r ≤ b.push r ∧ (1 - del) ^ 2 * b.push r ≤ w.c.a0 * w.thr mu0 / (1 - w.c.eps)
  /-- THE PUSH HOLDS IT UP: the weight of its rest mass and the push on its calm charge are equal -/
  held : ∀ r, 0 < r → b.M r * b.pull r = b.m r * b.push r
  /-- LONE: from R2 on the metric is exactly Schwarzschild's for the mass, and the potential is zero. (The flux goes on, below the threshold, and so do the flows that keep the three numbers even) -/
  alone : 0 < mass ∧ ∀ r, R2 ≤ r → b.N r = (1 - mass / (2 * r)) / (1 + mass / (2 * r)) ∧ b.B r = (1 + mass / (2 * r)) ^ 2 ∧ b.y r = 0

/-! ## B. The targets -/

/-- W1. THERE IS AN EXACT LONE BODY WITH A WORKING PUSH, for every G and a0 above zero (so for either footing), every threshold rule that has a continuous slope where it is read, and every depth del up to 1/10, if eps is at most 1/2 and eps + 2 del is no more than the threshold's value there. Lambda is zero -/
def W1 : Prop := ∀ (w : Law) (mu0 del : ℝ), w.Lam = 0 → ContDiffAt ℝ 1 w.thr mu0 → 0 < del → del ≤ 1 / 10 → w.c.eps ≤ 1 / 2 → w.c.eps + 2 * del ≤ w.thr mu0 →
  ∃ (b : Body) (R R2 mass : ℝ), Lone w mu0 del b R R2 mass

/-- W2. IT CAN BE HAD WITH THE RECORD'S OWN KIND OF THRESHOLD RULE AND ITS NUMBERS: the square of the threshold is a constant plus a multiple of the mean charge, eps = 0.003, the threshold is 0.0741 where it is read, the depth is anything up to 0.035. The number read may be zero, the mean charge of a world with nothing else in it. (a0 and the rule are kept, though Lambda is zero) -/
def W2 : Prop := ∀ (c : Par) (p q mu0 del : ℝ), c.eps = 3 / 1000 → 0 ≤ p → 0 ≤ q → 0 ≤ mu0 → p + q * mu0 = (741 / 10000) ^ 2 → 0 < del → del ≤ 35 / 1000 →
  ∃ (w : Law) (b : Body) (R R2 mass : ℝ), w.c = c ∧ w.Lam = 0 ∧ (∀ x, 0 ≤ x → 0 < p + q * x → w.thr x ^ 2 = p + q * x) ∧ w.thr mu0 = 741 / 10000 ∧ Lone w mu0 del b R R2 mass

/-! ## C. Altered statements, to be proved false -/

/-- F1. "With Lambda not below zero, no push acts in a round world at rest." False: W1 gives one with Lambda zero. (Above zero stays open) -/
def F1 : Prop := ∀ (w : Law) (b : Body), 0 ≤ w.Lam → LCC12.Steady w b.stuff univ b.story.F b.story.l → ∀ e, ¬ Acts w b.story e

/-- F2. "Somewhere in such a ball the push reaches the stretch of its rule that gives the law of galaxies." That stretch begins where the push E, in units of a0, has E/(1 + E) = D0, so at a0 D0/(1 - D0). False: the push stays below, though for deep balls only just (with the record's numbers the stretch begins at 0.0800 a0, and at depth 0.035 the push comes up to 0.0798 a0) -/
def F2 : Prop := ∃ (w : Law) (mu0 del : ℝ) (b : Body) (R R2 mass : ℝ), w.thr mu0 < 1 ∧ 0 < del ∧ w.c.eps + 2 * del ≤ w.thr mu0 ∧ Lone w mu0 del b R R2 mass ∧ ∃ r, 0 < r ∧ r ≤ R ∧ w.c.a0 * w.thr mu0 / (1 - w.thr mu0) ≤ b.push r

end LCC22
