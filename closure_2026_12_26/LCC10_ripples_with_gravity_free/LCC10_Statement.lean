import LCC9_Statement
/-! LCC10, frozen statements: small, short ripples on fields at rest (a galaxy's, near one place), in the action on record since 2026-12-25 (STA1's; LCC9's `dens`), with gravity and matter free.
Nothing is proved here: every `def S... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
c = 1, signs (- + + +). t = e 0 is the clock's time, e 1, e 2, e 3 are the places x. "Small": to second order in the ripple's height r. "Short": the ripple's length is l times a fixed one, its time l^2 times a fixed one, and l goes to zero.
Free: all ten parts of the metric, the push's potential and flux, the places of all matter. Held: the six fields that only fix means over a whole slice (nu, N kap, mu and their vectors). At this size matter comes out free of the ripple: it neither feels it nor answers, to leading order.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3
open LCC9 (dir stiff carry calm side phase spread grad lap Glued Fine cube)

/-! ## A. The metric, told by the clock's rate N, the drift V of the places and the shape h of the slices -/

abbrev Shape := Fin 3 → Fin 3 → ℝ
/-- ds^2 = -N^2 dt^2 + h_ij (dx^i + V^i dt)(dx^j + V^j dt) -/
noncomputable def mix (N : ℝ) (V : Space) (h : Shape) : Tab := Matrix.of
  (Fin.cons (Fin.cons (-N ^ 2 + ∑ i, ∑ j, h i j * V i * V j) fun j => ∑ i, h i j * V i) fun i => Fin.cons (∑ j, h i j * V j) (h i))
/-- a shape that measures lengths -/
def Real3 (h : Shape) : Prop := (Matrix.of h).PosDef

/-- S1. NOTHING IS LEFT OUT: every metric whose slices measure lengths, and which has a time, is told by exactly one N > 0, V, h; and N is the clock's lapse -/
def S1 : Prop :=
  (∀ g : Tab, g.IsSymm → Real3 (fun i j => g i.succ j.succ) → g.det < 0 → ∃! s : ℝ × Space × Shape, 0 < s.1 ∧ mix s.1 s.2.1 s.2.2 = g) ∧
  ∀ (N : ℝ) (V : Space) (h : Shape), 0 < N → Real3 h → (mix N V h).IsSymm ∧ (mix N V h).det < 0 ∧ lapse (mix N V h) = N

/-! ## B. A galaxy at rest, and a ripple on it -/

/-- fields at rest: clock's rate, shape of space, the push's potential Y = N y and flux; the even numbers nu, N kap, mu and the three vectors that keep them even -/
structure Home where
  N : Space → ℝ
  h : Space → Shape
  Y : Space → ℝ
  P : Space → Space
  (nu kap mu : ℝ)
  (Q Z Xi : Space → Space)

/-- a ripple in every free field: clock's rate a, drift b, shape s, potential u, flux p, places x of each kind of matter -/
structure Rip (k : ℕ) where
  a : Event → ℝ
  b : Event → Space
  s : Event → Shape
  u : Event → ℝ
  p : Event → Space
  x : Fin k → Event → Space

variable {k : ℕ}

/-- r times the ripple G on the galaxy H, as fields of the whole action -/
noncomputable def stand (H : Home) (G : Rip k) (r : ℝ) : World k where
  g e := mix (H.N (place e) + r * G.a e) (r • G.b e) (H.h (place e) + r • G.s e)
  y e := (H.Y (place e) + r * G.u e) / (H.N (place e) + r * G.a e)
  nu _ := H.nu
  kap e := H.kap / (H.N (place e) + r * G.a e)
  mu _ := H.mu
  P e := H.P (place e) + r • G.p e
  Q e := H.Q (place e)
  Z e := H.Z (place e)
  Xi e := H.Xi (place e)
  v j e := r • G.x j e

/-- the change of the whole action from r G to r G' -/
noncomputable def shift (w : Law) (K : Fin k → Kind) (H : Home) (G G' : Rip k) (r : ℝ) : ℝ := ∫ e, (LCC9.dens w K (stand H G' r) e - LCC9.dens w K (stand H G r) e)
/-- no ripple -/
def still : Rip k := ⟨0, 0, 0, 0, 0, 0⟩

/-- a change of the fields: smooth, zero outside a bounded piece of space-time, within the set A; the shape stays symmetric -/
structure Bump (A : Set Event) (X : Rip k) : Prop where
  a : ContDiff ℝ ∞ X.a
  b : ContDiff ℝ ∞ X.b
  s : ContDiff ℝ ∞ X.s
  u : ContDiff ℝ ∞ X.u
  p : ContDiff ℝ ∞ X.p
  x : ∀ j, ContDiff ℝ ∞ (X.x j)
  sym : ∀ e i j, X.s e i j = X.s e j i
  ends : ∃ C, IsCompact C ∧ C ⊆ A ∧ ∀ e, e ∉ C → X.a e = 0 ∧ X.b e = 0 ∧ X.s e = 0 ∧ X.u e = 0 ∧ X.p e = 0 ∧ ∀ j, X.x j e = 0

/-- FIELDS AT REST THAT THE ACTION ALLOWS (a galaxy's), near the place x0: smooth within R of it, the whole action does not change to first order when all free fields are changed there in any way. Nothing is asked of the held fields' own equations.
    The coordinates are such that at x0 the shape is 1 on the diagonal (its slopes and its curvature may be anything) and the clock there shows the time; b is the slope of the push at x0, not zero and not the one at which the push sets in -/
structure AtRest (w : Law) (K : Fin k → Kind) (H : Home) (x0 : Space) (R : ℝ) (b : Space) : Prop where
  R0 : 0 < R
  N : ∀ x ∈ Metric.ball x0 R, ContDiffAt ℝ ∞ H.N x ∧ 0 < H.N x
  h : ∀ x ∈ Metric.ball x0 R, ContDiffAt ℝ ∞ H.h x ∧ Real3 (H.h x)
  Y : ∀ x ∈ Metric.ball x0 R, ContDiffAt ℝ ∞ H.Y x
  P : ∀ x ∈ Metric.ball x0 R, ContDiffAt ℝ ∞ H.P x
  M : ∀ j, ContinuousOn (K j).M (Metric.ball x0 R) ∧ ContinuousOn (K j).m (Metric.ball x0 R)
  here : H.N x0 = 1 ∧ H.h x0 = fun i j => if i = j then 1 else 0
  low : (w.par H.mu).D0 < 1
  push : b ≠ 0 ∧ ‖b‖ ≠ (w.par H.mu).edge ∧ H.P x0 = calm (w.par H.mu) b
  rests : ∀ X : Rip k, Bump {e | place e ∈ Metric.ball x0 R} X → HasDerivAt (fun r => shift w K H still X r) 0 0

/-! ## C. Small and short -/

/-- the glass through which a ripple of length l at x0 is seen in full size -/
noncomputable def glass (x0 : Space) (l : ℝ) (e : Event) : Event := Fin.cons (e 0 / l ^ 2) fun i : Fin 3 => (e i.succ - x0 i) / l
/-- the ripple G made l times shorter and l^2 times faster, at x0. Each field has the size that its own equation gives it; the places x, of which the pull would ask l^3, are given l^2, so that matter may also move on its own -/
noncomputable def short (x0 : Space) (l : ℝ) (G : Rip k) : Rip k where
  a e := G.a (glass x0 l e)
  b e := l • G.b (glass x0 l e)
  s e := l ^ 2 • G.s (glass x0 l e)
  u e := l * G.u (glass x0 l e)
  p e := G.p (glass x0 l e)
  x j e := l ^ 2 • G.x j (glass x0 l e)

/-- the change of the whole action from ripple G to ripple G', over r^2 and the ripple's volume and time l^5, comes to L when the ripple gets small and short, both at once, however one of them runs ahead of the other -/
def Comes (w : Law) (K : Fin k → Kind) (H : Home) (x0 : Space) (G G' : Rip k) (L : ℝ) : Prop :=
  Tendsto (fun q : ℝ × ℝ => shift w K H (short x0 q.1 G) (short x0 q.1 G') q.2 / (q.2 ^ 2 * q.1 ^ 5)) (𝓝[>] 0 ×ˢ 𝓝[≠] 0) (𝓝 L)

/-- how fast the slices bend, all six parts; its sum along the diagonal: how fast they swell -/
noncomputable def rate (G : Rip k) (e : Event) (i j : Fin 3) : ℝ := (D 0 (fun z => G.s z i j) e - D i.succ (fun z => G.b z j) e - D j.succ (fun z => G.b z i) e) / 2
noncomputable def swell (G : Rip k) (e : Event) : ℝ := ∑ i, rate G e i i
/-- the curvature of the slices -/
noncomputable def bent (G : Rip k) (e : Event) : ℝ := ∑ i : Fin 3, ∑ j : Fin 3, (D i.succ (D j.succ fun z => G.s z i j) e - D i.succ (D i.succ fun z => G.s z j j) e)
/-- 1 on the diagonal -/
def one (i j : Fin 3) (v : ℝ) : ℝ := if i = j then v else 0
/-- what stirring the flux costs, to second order -/
noncomputable def toll (c : Par) (b : Space) (p : Space) : ℝ := stiff c ‖b‖ / 2 * ⟪p, dir b⟫ ^ 2 + ‖b‖ / carry c ‖b‖ / 2 * (‖p‖ ^ 2 - ⟪p, dir b⟫ ^ 2)

/-- THE ACTION OF SMALL AND SHORT RIPPLES. m j: how much rest mass of kind j there is at x0 -/
noncomputable def soft (c : Par) (lam : ℝ) (b : Space) (m : Fin k → ℝ) (G : Rip k) (e : Event) : ℝ :=
  (∑ i, ∑ j, rate G e i j ^ 2 - (1 + lam) * swell G e ^ 2 + G.a e * bent G e) / (16 * Real.pi * c.G)
  + ⟪G.p e, grad G.u e⟫ - G.a e * ⟪G.p e, b⟫ - toll c b (G.p e) + ∑ j, m j / 2 * ∑ i : Fin 3, D 0 (fun z => G.x j z i) e ^ 2

/-- a ripple smooth at the times J; its shape is symmetric; matter is not displaced without bound -/
structure Smooth (J : Set ℝ) (G : Rip k) : Prop where
  a : Fine J G.a
  b : Fine J G.b
  s : Fine J G.s
  u : Fine J G.u
  p : Fine J G.p
  x : ∀ j, Fine J (G.x j)
  sym : ∀ e i j, G.s e i j = G.s e j i
  near : ∀ j t t', Icc t t' ⊆ J → ∃ B, ∀ e, e 0 ∈ Icc t t' → ‖G.x j e‖ ≤ B

/-- S2. WHERE THE RIPPLE'S ACTION COMES FROM: on all fields at rest that the action allows, the change of the whole action between any two ripples that differ in a bounded piece of space-time comes to the change of `soft` -/
def S2 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (H : Home) (x0 : Space) (R : ℝ) (b : Space) (J : Set ℝ) (G G' : Rip k) (C : Set Event),
  AtRest w K H x0 R b → IsOpen J → Smooth J G → Smooth J G' → IsCompact C → C ⊆ {e | e 0 ∈ J} → (∀ e, e ∉ C → G'.a e = G.a e ∧ G'.b e = G.b e ∧ G'.s e = G.s e ∧ G'.u e = G.u e ∧ G'.p e = G.p e ∧ ∀ j, G'.x j e = G.x j e) →
  Comes w K H x0 G G' (∫ e, (soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G' e - soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G e))

/-! ## D. Their equations -/

/-- G with t times the change X -/
def plus (G X : Rip k) (t : ℝ) : Rip k where
  a e := G.a e + t * X.a e
  b e := G.b e + t • X.b e
  s e := G.s e + t • X.s e
  u e := G.u e + t * X.u e
  p e := G.p e + t • X.p e
  x j e := G.x j e + t • X.x j e

/-- G is a small and short ripple that the action allows: however the free fields are changed, the limit of the action's change (S2) does not change to first order -/
def Allowed (w : Law) (K : Fin k → Kind) (H : Home) (x0 : Space) (J : Set ℝ) (G : Rip k) : Prop :=
  ∀ X : Rip k, Bump {e | e 0 ∈ J} X → ∃ L : ℝ → ℝ, (∀ t, Comes w K H x0 G (plus G X t) (L t)) ∧ HasDerivAt L 0 0

/-- the equations: the clock's rate (curvature of the slices = weight of the push's energy), the drift, the shape, the potential (no charge moves), the flux, and matter -/
structure Obeys (c : Par) (lam : ℝ) (b : Space) (m : Fin k → ℝ) (J : Set ℝ) (G : Rip k) : Prop where
  clock : ∀ e, e 0 ∈ J → bent G e = 16 * Real.pi * c.G * ⟪G.p e, b⟫
  drift : ∀ e, e 0 ∈ J → ∀ j, ∑ i : Fin 3, D i.succ (fun z => rate G z i j - one i j ((1 + lam) * swell G z)) e = 0
  shape : ∀ e, e 0 ∈ J → ∀ i j : Fin 3, D 0 (fun z => rate G z i j - one i j ((1 + lam) * swell G z)) e = D i.succ (D j.succ G.a) e - one i j (lap G.a e)
  charge : ∀ e, e 0 ∈ J → spread G.p e = 0
  push : ∀ e, e 0 ∈ J → grad G.u e = G.a e • b + (stiff c ‖b‖ * ⟪G.p e, dir b⟫) • dir b + (‖b‖ / carry c ‖b‖) • (G.p e - ⟪G.p e, dir b⟫ • dir b)
  matter : ∀ e, e 0 ∈ J → ∀ j i, m j * D 0 (D 0 fun z => G.x j z i) e = 0

/-- S3. THE EQUATIONS, of ripples of any shape: on all fields at rest that the action allows, a ripple is allowed if and only if they hold -/
def S3 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (H : Home) (x0 : Space) (R : ℝ) (b : Space) (J : Set ℝ) (G : Rip k),
  AtRest w K H x0 R b → IsOpen J → Smooth J G → (Allowed w K H x0 J G ↔ Obeys (w.par H.mu) w.lam b (fun j => (K j).M x0) J G)

/-! ## E. They do not grow -/

/-- lam as it acts when gravity answers -/
noncomputable def weak (lam : ℝ) : ℝ := lam / (1 + 3 * lam / 2)
/-- the energy of a ripple: of the flux, and of the swelling of the slices -/
noncomputable def store (c : Par) (lam : ℝ) (b : Space) (G : Rip k) (e : Event) : ℝ := toll c b (G.p e) + lam * (1 + 3 * lam / 2) / (16 * Real.pi * c.G) * swell G e ^ 2

/-- a ripple that fits the box -/
structure Fits (L : ℝ) (G : Rip k) : Prop where
  a : Glued L G.a
  b : Glued L G.b
  s : Glued L G.s
  u : Glued L G.u
  p : Glued L G.p

/-- S4. RIPPLES OF ANY SHAPE STAY BOUNDED, in a box as large as you like. (a) The energy, summed over the box, is the same at all times. (b) None of its parts can be negative, so flux and swelling, summed over the box, stay below a bound set by it.
    (c) All six parts of the bending rate together change, from any time to any other, exactly (1 + 2 lam + 3 lam^2/2) times as much as the swelling, in the sum of squares (from which, with (b), they stay bounded too).
    Not said: clock's rate, drift, potential and places of matter are not bounded here (waves: S5, S6; matter may drift at an even speed); the shape s is not bounded, places may be told by other names, and a gravity wave, slow against these ripples, is seen as an even drift -/
def S4 : Prop := ∀ (k : ℕ) (c : Par) (lam L : ℝ) (b : Space) (m : Fin k → ℝ) (J : Set ℝ) (G : Rip k), c.D0 < 1 → 0 < lam → 0 < L → b ≠ 0 → IsOpen J → J.OrdConnected → Smooth J G → Fits L G → Obeys c lam b m J G →
  (∀ t ∈ J, ∀ t' ∈ J, ∫ x in cube L, store c lam b G (Fin.cons t x) = ∫ x in cube L, store c lam b G (Fin.cons t' x)) ∧
  (0 < ‖b‖ / carry c ‖b‖ ∧ ∀ e, ‖b‖ / carry c ‖b‖ / 2 * ‖G.p e‖ ^ 2 ≤ toll c b (G.p e)) ∧
  (∀ t ∈ J, ∀ t' ∈ J, ‖b‖ / carry c ‖b‖ / 2 * (∫ x in cube L, ‖G.p (Fin.cons t x)‖ ^ 2) + lam * (1 + 3 * lam / 2) / (16 * Real.pi * c.G) * (∫ x in cube L, swell G (Fin.cons t x) ^ 2) ≤ ∫ x in cube L, store c lam b G (Fin.cons t' x)) ∧
  ∀ t ∈ J, ∀ t' ∈ J, ∫ x in cube L, ∑ i, ∑ j, (rate G (Fin.cons t x) i j - rate G (Fin.cons t' x) i j) ^ 2 = (1 + 2 * lam + 3 * lam ^ 2 / 2) * ∫ x in cube L, (swell G (Fin.cons t x) - swell G (Fin.cons t' x)) ^ 2

/-- STA1's formula for short waves, gravity answering: omega^2 = (k_e^2 + (P/(s K)) k_a^2) weak(lam) k^4/(8 pi G P s k_a^2) -/
noncomputable def om (c : Par) (lam : ℝ) (b q : Space) : ℝ :=
  (⟪q, dir b⟫ ^ 2 + carry c ‖b‖ * stiff c ‖b‖ / ‖b‖ * side b q) * (weak lam * ‖q‖ ^ 4 / (8 * Real.pi * c.G * carry c ‖b‖ * ‖b‖ * side b q))

/-- clock's rate and flux are a standing wave (two of them make one that travels) with crests across q, d its place; A, f: their heights. The other fields may do what they like -/
structure Wave (J : Set ℝ) (q : Space) (d : ℝ) (A : ℝ → ℝ) (f : ℝ → Space) (G : Rip k) : Prop where
  a : ∀ e, e 0 ∈ J → G.a e = A (e 0) * Real.cos (phase q e + d)
  p : ∀ e, e 0 ∈ J → G.p e = Real.cos (phase q e + d) • f (e 0)

/-- S5. EVERY SUCH WAVE RINGS. (a) With crests not exactly across the push: the height obeys A'' = -om A with om > 0, never passes a bound set by its start, and the flux goes with the clock's rate, always in the same ratio.
    (b) With crests exactly across the push there is no wave. (c) om is what LCC9's frequency, found with gravity held still, comes to for short waves, with weak(lam) in the place of lam: at this order that is all that gravity's answer does to it -/
def S5 : Prop :=
  (∀ (k : ℕ) (c : Par) (lam : ℝ) (b q : Space) (m : Fin k → ℝ) (J : Set ℝ) (d : ℝ) (A : ℝ → ℝ) (f : ℝ → Space) (G : Rip k), c.D0 < 1 → 0 < lam → b ≠ 0 → q ≠ 0 → IsOpen J → J.OrdConnected → Smooth J G → Wave J q d A f G → Obeys c lam b m J G →
    (0 < side b q → 0 < om c lam b q ∧ (∀ t ∈ J, deriv (deriv A) t = -(om c lam b q * A t)) ∧ (∀ t ∈ J, ∀ t' ∈ J, A t ^ 2 ≤ A t' ^ 2 + deriv A t' ^ 2 / om c lam b q) ∧ ∃ v : Space, ∀ t ∈ J, f t = A t • v) ∧
    (side b q = 0 → ∀ t ∈ J, A t = 0 ∧ f t = 0)) ∧
  ∀ (c : Par) (lam : ℝ) (b q : Space), 0 < lam → b ≠ 0 → 0 < side b q → Tendsto (fun l : ℝ => l ^ 4 * LCC9.om2 c (weak lam) b (l⁻¹ • q)) (𝓝[>] 0) (𝓝 (om c lam b q))

/-- S6. THEY ARE THERE, FOR EVERY SUCH START OF THE CLOCK'S RATE, AND LAST FOR EVER: for any finite number of waves, whatever their directions (not along the push), lengths, places, heights A and speeds B of the clock's rate at the time 0,
    the equations have a smooth ripple for all times with that start; its clock's rate never and nowhere passes the bound set by the start, and all its other fields stay bounded too -/
def S6 : Prop := ∀ (k : ℕ) (c : Par) (lam : ℝ) (b : Space) (m : Fin k → ℝ) (n : ℕ) (q : Fin n → Space) (d A B : Fin n → ℝ), c.D0 < 1 → 0 < lam → b ≠ 0 → (∀ j, 0 < side b (q j)) →
  ∃ G : Rip k, Smooth univ G ∧ Obeys c lam b m univ G ∧
    (∀ e, e 0 = 0 → G.a e = ∑ j, A j * Real.cos (phase (q j) e + d j) ∧ D 0 G.a e = ∑ j, B j * Real.cos (phase (q j) e + d j)) ∧
    (∀ e, |G.a e| ≤ ∑ j, √(A j ^ 2 + B j ^ 2 / om c lam b (q j))) ∧
    ∃ M : ℝ, ∀ e, ‖G.b e‖ ≤ M ∧ ‖G.s e‖ ≤ M ∧ |G.u e| ≤ M ∧ ‖G.p e‖ ≤ M ∧ ∀ j, ‖G.x j e‖ ≤ M

/-- S7. WHAT S2 AND S3 ASK FOR CAN BE MET: for every such law and every push off the edge there is a Lambda and there are fields at rest, within 1 of the place 0, that the action allows in the sense of AtRest.
    No galaxy is meant: they hold no matter, and Lambda is chosen to suit (the ones used have flat slices, an even flux, a clock that runs faster away from a plane, and a negative Lambda). That galaxies at rest solve the whole action exactly is not shown -/
def S7 : Prop := ∀ (k : ℕ) (w : Law) (mu s : ℝ), (w.par mu).D0 < 1 → 0 < s → s ≠ (w.par mu).edge →
  ∃ (Lam : ℝ) (H : Home) (b : Space), H.mu = mu ∧ ‖b‖ = s ∧ AtRest { w with Lam := Lam } (fun _ : Fin k => ⟨fun _ => 0, fun _ => 0, 0⟩) H 0 1 b

/-! ## F. Altered statements, each to be proved false -/

/-- F1. S5 (a) with lam itself: as if gravity did not answer -/
def F1 : Prop := ∀ (c : Par) (lam : ℝ) (b q : Space) (d : ℝ) (A : ℝ → ℝ) (f : ℝ → Space) (G : Rip 0), c.D0 < 1 → 0 < lam → b ≠ 0 → 0 < side b q → Smooth univ G → Wave univ q d A f G → Obeys c lam b (fun _ => 0) univ G →
  ∀ t, deriv (deriv A) t = -((⟪q, dir b⟫ ^ 2 + carry c ‖b‖ * stiff c ‖b‖ / ‖b‖ * side b q) * (lam * ‖q‖ ^ 4 / (8 * Real.pi * c.G * carry c ‖b‖ * ‖b‖ * side b q)) * A t)

/-- bounded waves, for equations E -/
def Rings (E : Par → ℝ → Space → (Fin 0 → ℝ) → Set ℝ → Rip 0 → Prop) (lams : Set ℝ) : Prop := ∀ (c : Par) (lam : ℝ) (b q : Space) (d : ℝ) (A : ℝ → ℝ) (f : ℝ → Space) (G : Rip 0), c.D0 < 1 → lam ∈ lams → b ≠ 0 → ‖b‖ ≠ c.edge →
  0 < side b q → ⟪q, dir b⟫ ≠ 0 → Smooth univ G → Wave univ q d A f G → E c lam b (fun _ => 0) univ G → ∃ B : ℝ, ∀ t, |A t| ≤ B

/-- F2. Waves are bounded whatever the sign of lam -/
def F2 : Prop := Rings Obeys {lam | 1 + 3 * lam / 2 ≠ 0}

/-- RFM3's equations of small and short ripples, by hand, gravity free: there the clock's rate stands in the flux's law. u is the ripple of y itself -/
structure Old (c : Par) (lam : ℝ) (b : Space) (m : Fin k → ℝ) (J : Set ℝ) (G : Rip k) : Prop where
  clock : ∀ e, e 0 ∈ J → bent G e = -(16 * Real.pi * c.G * (carry c ‖b‖ * ⟪grad G.u e, dir b⟫))
  drift : ∀ e, e 0 ∈ J → ∀ j, ∑ i : Fin 3, D i.succ (fun z => rate G z i j - one i j ((1 + lam) * swell G z)) e = 0
  shape : ∀ e, e 0 ∈ J → ∀ i j : Fin 3, D 0 (fun z => rate G z i j - one i j ((1 + lam) * swell G z)) e = D i.succ (D j.succ G.a) e - one i j (lap G.a e)
  charge : ∀ e, e 0 ∈ J → spread G.p e + carry c ‖b‖ * ⟪grad G.a e, dir b⟫ = 0
  push : ∀ e, e 0 ∈ J → grad G.u e = (stiff c ‖b‖ * ⟪G.p e, dir b⟫) • dir b + (‖b‖ / carry c ‖b‖) • (G.p e - ⟪G.p e, dir b⟫ • dir b)
  matter : ∀ e, e 0 ∈ J → ∀ j i, m j * D 0 (D 0 fun z => G.x j z i) e = 0
/-- F3. The waves of RFM3's action are bounded, for lam > 0, now that gravity may answer -/
def F3 : Prop := Rings Old (Ioi 0)

/-- F4. S5 (b) for lam = 0 -/
def F4 : Prop := ∀ (c : Par) (b q : Space) (d : ℝ) (A : ℝ → ℝ) (f : ℝ → Space) (G : Rip 0), c.D0 < 1 → b ≠ 0 → q ≠ 0 → side b q = 0 → Smooth univ G → Wave univ q d A f G → Obeys c 0 b (fun _ => 0) univ G → ∀ t, A t = 0

/-- F5. S4 for the shape of the slices itself: it stays bounded, in places that do not drift (b = 0) -/
def F5 : Prop := ∀ (c : Par) (lam L : ℝ) (b : Space) (G : Rip 0), c.D0 < 1 → 0 < lam → 0 < L → b ≠ 0 → Smooth univ G → Fits L G → (∀ e, G.b e = 0) → Obeys c lam b (fun _ => 0) univ G → ∃ B : ℝ, ∀ e, ‖G.s e‖ ≤ B

end LCC10
