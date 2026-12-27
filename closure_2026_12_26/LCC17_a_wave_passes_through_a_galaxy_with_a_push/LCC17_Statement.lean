import LCC16_Statement
/-! LCC17, frozen statements: A GRAVITY WAVE PASSES THROUGH A WEAK GALAXY WITH A WORKING PUSH. Action on record since 2026-12-26 (STA1's push with OWH13's even clock).
Why. LCC16 proved that a small ripple around a weak galaxy at rest has no start of its own besides the shape of space and matter, and wrote out one galaxy with a push and one ripple around it: calm charge that turns, and no wave. That there is a gravity wave in such a galaxy was left open. We know no closed form for one; here it is shown that there is one.
What is meant. A small ripple of the shape of space, at all times, that keeps the names (LCC16's `Kept`: the action allows it, it is as smooth as a ripple should be, and it fades far away), which stands in the galaxy at the time 0, also where the push works, and fades within every distance from the middle as time runs back and as time runs on (S1); its store is above zero, kept, and within every distance goes to zero (S2). So it comes from far away and goes far away.
HOW IT COMES AND GOES: from ALL SIDES at once. It closes in on the galaxy, goes through the middle and out again on all sides; its shape at the time -t is its shape at the time t (that follows from `band`). It is no beam that crosses from one side to the other.
Nothing is proved here: every `def S... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
c = 1. t = e 0 numbers the clock's slices, e 1, e 2, e 3 are the places. All names not made here are LCC14's and LCC16's. Z, the thin set where the ripple need not be smooth, may hold the galaxy's middle point.
Not said here: that there is a wave for every start, from one side, or of every length. The wave shown is made of swings of 1 to 2 (radians per unit of time), so it is about 3 to 6 units long, while the matter of this galaxy reaches out to 3.4; by the scale below that is 40 to 100 kpc, far longer than any wave an instrument has caught (short ripples: LCC11). How it is bent or held up on its way; what it does to the galaxy to second order; that a galaxy is steady; that this galaxy looks like one in the sky, or that all of its matter is held by anything but by hand (LCC16's page); or that nature is so.
The three failures on record stand: small satellites, the Milky Way, galaxies in clusters.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC14 LCC16

/-- A WEAK GALAXY WITH A WORKING PUSH, word for word that of LCC16's S1: Lambda = 0, the push rule's threshold and small number are those on record, a0 is 1/2,000,000 in units of light's speed squared over the unit of length (which is then about 13 kpc on the alt footing, 16 kpc on the canonical one); weak with ep = 1/100,000; two kinds of matter, ordinary (no charge) and calm charge; nothing beyond r = 4; it solves its equations for clock, push and flux; in the shell from r = 1 to 2 both kinds are there, the push is above its edge, where the law of galaxies holds, and it carries the calm charge -/
def Galaxy (w : Law) (K : Fin 2 → Kind) (S : Rest) (Z : Set Space) (h : Space → ℝ) (la : ℝ) : Prop :=
  w.Lam = 0 ∧ (w.par S.mu).a0 = 1 / 2000000 ∧ (w.par S.mu).D0 = 741 / 10000 ∧ (w.par S.mu).eps = 3 / 1000 ∧
  Weak (w.par S.mu) K S Z h (1 / 100000) la ∧ Own (w.par S.mu) K S Z ∧
  (∀ x, (K 0).m x = 0) ∧ (K 1).M = (K 1).m ∧ (K 1).f = 1 ∧ (∀ x, 4 < ‖x‖ → (K 0).M x = 0 ∧ (K 1).M x = 0 ∧ (w.par S.mu).slope (load S x) = 0) ∧
  (∀ x, 1 < ‖x‖ → ‖x‖ < 2 → x ∉ Z ∧ 0 < (K 0).M x ∧ 0 < (K 1).M x ∧ (w.par S.mu).edge < (w.par S.mu).slope (load S x) ∧ Carried K S 1 x)

/-- F fades within every distance R from the middle, evenly there, as time runs back and as it runs on: from some time T on, and before -T, it is no more than any number q above zero, wherever ‖place e‖ ≤ R -/
def Leaves (F : Event → ℝ) : Prop := ∀ R q : ℝ, 0 < q → ∃ T : ℝ, ∀ e, ‖place e‖ ≤ R → T ≤ |e 0| → |F e| ≤ q

/-- G IS A GRAVITY WAVE THAT PASSES THROUGH THE GALAXY.
    kept: it is a small ripple that keeps the names, at all times, so LCC16's S3 to S5 hold for it.
    leaves: within every distance from the middle these fade, in the past and in the future: the ripple of the shape, how fast it changes and its slopes; the drift and its slopes; the ripple of the push's flux; matter's way from its places and how fast that changes.
    there: at the time 0 it is in the galaxy: at some place in the shell where the push carries the calm charge the shape ripples, and the arrow of the push's flux with it.
    rest: the clock's rate, the size, the push's potential and the helper do not ripple in it.
    band: its shape is made of swings of 1 to 2 radians per unit of time, all at their height at the time 0 -/
structure Passes (w : Law) (K : Fin 2 → Kind) (S : Rest) (Z : Set Space) (G : Rip 2) : Prop where
  kept : Kept w K S Z univ G
  leaves : (∀ i j, (Leaves fun e => G.s e i j) ∧ ∀ m : Fin 4, Leaves (D m fun e => G.s e i j)) ∧ (∀ i, (Leaves fun e => G.b e i) ∧ ∀ m : Fin 3, Leaves (D m.succ fun e => G.b e i)) ∧
    (Leaves fun e => ‖G.p e‖) ∧ ∀ j, (Leaves fun e => ‖G.x j e‖) ∧ Leaves fun e => ‖(rate G).x j e‖
  there : ∃ e, e 0 = 0 ∧ 1 < ‖place e‖ ∧ ‖place e‖ < 2 ∧ G.s e ≠ 0 ∧ G.p e ≠ 0
  rest : ∀ e, G.a e = 0 ∧ G.d e = 0 ∧ G.u e = 0 ∧ G.l e = 0
  band : ∃ F : ℝ → Space → Fin 3 → Fin 3 → ℝ, ∀ e i j, G.s e i j = ∫ q in (1 : ℝ)..2, Real.cos (q * e 0) * F q (place e) i j

/-- S1. A GRAVITY WAVE PASSES THROUGH A WEAK GALAXY WITH A WORKING PUSH: there is such a galaxy and such a wave -/
def S1 : Prop := ∃ (w : Law) (K : Fin 2 → Kind) (S : Rest) (Z : Set Space) (h : Space → ℝ) (la : ℝ) (G : Rip 2), Galaxy w K S Z h la ∧ Passes w K S Z G

/-- the store at e: motion and place together (what LCC16's S3 says is kept) -/
noncomputable def store (c : Par) (K : Fin 2 → Kind) (S : Rest) (G : Rip 2) (e : Event) : ℝ := moving c K S G e + holding c K S G e
/-- matter's part of the motion, as it stands in `moving` -/
noncomputable def stir (K : Fin 2 → Kind) (S : Rest) (G : Rip 2) (e : Event) : ℝ := ∑ j, (K j).M (place e) * (S.f (place e) ^ 5 / (2 * S.n (place e))) * ‖gait G j e‖ ^ 2

/-- S2. IT BRINGS ITS STORE FROM FAR AWAY AND TAKES IT FAR AWAY AGAIN. There is a wave as in S1 with: (a) its store, summed over the slice, is one number E above zero at all times; (b) what of it is within any one distance from the middle goes to zero as time runs back and as time runs on; (c) matter hardly moves against the slices: at every time that motion holds at most a millionth of E. (The distances between its parts ripple as space does, and (c) does not bound matter's part in `holding`.)
    So the galaxy keeps nothing of the wave's store. That is said of the ripple to first order in its height and of its store to second; a push on the galaxy of second order is not worked out here -/
def S2 : Prop := ∃ (w : Law) (K : Fin 2 → Kind) (S : Rest) (Z : Set Space) (h : Space → ℝ) (la : ℝ) (G : Rip 2), Galaxy w K S Z h la ∧ Passes w K S Z G ∧ ∃ E : ℝ, 0 < E ∧
  (∀ t, Integrable (fun x : Space => store (w.par S.mu) K S G (Fin.cons t fun i => x i)) ∧ total (store (w.par S.mu) K S G) t = E) ∧
  (∀ R : ℝ, Tendsto (fun t : ℝ => ∫ x in Metric.closedBall (0 : Space) R, |store (w.par S.mu) K S G (Fin.cons t fun i => x i)|) (cocompact ℝ) (𝓝 0)) ∧
  ∀ t, Integrable (fun x : Space => stir K S G (Fin.cons t fun i => x i)) ∧ total (stir K S G) t ≤ E / 1000000

/-! ## Altered statements, each to be proved false -/

/-- F1. No gravity wave in a weak galaxy with a working push: the shape never ripples there -/
def F1 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (h : Space → ℝ) (ep la : ℝ) (G : Rip k), w.Lam = 0 → Weak (w.par S.mu) K S Z h ep la → (∃ x, (w.par S.mu).edge < (w.par S.mu).slope (load S x)) →
  Kept w K S Z univ G → ∀ e, G.s e = 0
/-- F2. Where the push works, the arrow of its flux never ripples. (In the wave shown it turns as the shape of space does; the flux's size and the push's potential do not ripple there) -/
def F2 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (h : Space → ℝ) (ep la : ℝ) (G : Rip k), w.Lam = 0 → Weak (w.par S.mu) K S Z h ep la →
  Kept w K S Z univ G → ∀ e, (w.par S.mu).slope (load S (place e)) ≠ 0 → G.p e = 0
/-- F3. The galaxy holds on to it: a ripple of the shape that is in the shell once comes back there again and again, however late, with some strength -/
def F3 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (h : Space → ℝ) (ep la : ℝ) (G : Rip k), w.Lam = 0 → Weak (w.par S.mu) K S Z h ep la → (∃ x, (w.par S.mu).edge < (w.par S.mu).slope (load S x)) →
  Kept w K S Z univ G → (∃ e, e 0 = 0 ∧ 1 < ‖place e‖ ∧ ‖place e‖ < 2 ∧ G.s e ≠ 0) → ∃ c : ℝ, 0 < c ∧ ∀ T : ℝ, ∃ e, T ≤ e 0 ∧ 1 < ‖place e‖ ∧ ‖place e‖ < 2 ∧ c ≤ ‖G.s e‖

end LCC17
