import LCC10_Statement
/-! LCC11, frozen statements: in the action on record since 2026-12-26 (STA1's push with OWH13's even clock) small, short ripples on any smooth state, moving or at rest, ring as gravity's two waves and in no other way.
Nothing is proved here: every `def S... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
c = 1, signs (- + + +). t = e 0 is the clock's time, e 1, e 2, e 3 are the places x. "Small": to second order in the ripple's height r. "Short": the ripple's length goes to zero.
Free: all ten parts of the metric, the helper, the push's potential and flux, the places of all matter. Held: the six fields that only fix means over a whole slice (nu, N kap, mu and their vectors).
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC11
open LCC1 LCC2 LCC3
open LCC9 (dir stiff carry calm door phase spread grad lap Glued Fine cube)
open LCC10 (Shape mix Real3 one toll)

/-! ## A. The action on record since 26 December -/

/-- sqrt(h), h the metric in the slice -/
noncomputable def root (g : Tab) : ℝ := √(Matrix.of fun i j : Fin 3 => g i.succ j.succ).det
/-- the helper's spreading over N, D_m Lam^m / N. The helper is told as L^m = sqrt(h) Lam^m, which is another name for it: D_m Lam^m = (slopes of L, summed)/sqrt(h) -/
noncomputable def lift (g : Event → Tab) (L : Event → Space) (e : Event) : ℝ := spread L e / (root (g e) * lapse (g e))
/-- THE ACTION ON RECORD SINCE 2026-12-26, per coordinate volume and time: the one before (LCC9's `dens`) with lam theta^2 dropped, and k_ij = K_ij - h_ij D_m Lam^m / N in the place of K_ij in k_ij k^ij - k^2, which adds 4 theta s - 6 s^2, s = D_m Lam^m / N (S1) -/
noncomputable def dens {k : ℕ} (w : Law) (K : Fin k → Kind) (F : World k) (L : Event → Space) (e : Event) : ℝ :=
  LCC9.dens { w with lam := 0 } K F e + vol (F.g e) * (4 * Theta (F.g e) (slopes F.g e) * lift F.g L e - 6 * lift F.g L e ^ 2) / (16 * Real.pi * w.c.G)

/-- K_ij, how fast the slices bend, by clock's rate N, drift V and shape h; and k_ij -/
noncomputable def bow (N : Event → ℝ) (V : Event → Space) (h : Event → Shape) (e : Event) (i j : Fin 3) : ℝ :=
  (D 0 (fun z => h z i j) e - ∑ l : Fin 3, (V e l * D l.succ (fun z => h z i j) e + h e l j * D i.succ (fun z => V z l) e + h e i l * D j.succ (fun z => V z l) e)) / (2 * N e)
noncomputable def bowk (N : Event → ℝ) (V : Event → Space) (h : Event → Shape) (L : Event → Space) (e : Event) (i j : Fin 3) : ℝ :=
  bow N V h e i j - h e i j * (spread L e / √(Matrix.of (h e)).det / N e)
/-- k_ij k^ij - k^2, indices raised with h -/
noncomputable def pairs (h k : Shape) : ℝ := ∑ i, ∑ j, ((Matrix.of h)⁻¹ * Matrix.of k) i j * ((Matrix.of h)⁻¹ * Matrix.of k) j i - (∑ i, ((Matrix.of h)⁻¹ * Matrix.of k) i i) ^ 2
/-- R3, the slice's own curvature at e: that of the space-time in which the slice of e stands still -/
noncomputable def R3 (h : Event → Shape) (e : Event) : ℝ := Scal (fun z => mix 1 0 (h (Fin.cons (e 0) fun i => z i.succ))) e

/-- S1. IT IS THE RECORD'S: gravity's and the clock's part of `dens` (gravity told by first slopes; LCC3's X2 ties that to Hilbert's R) changes exactly as N sqrt(h) (R3 + k_ij k^ij - k^2), for all smooth fields and every change of them inside a bounded piece C of space-time -/
def S1 : Prop := ∀ (U C : Set Event) (N N' : Event → ℝ) (V V' : Event → Space) (h h' : Event → Shape) (L L' : Event → Space), IsOpen U → IsCompact C → C ⊆ U →
  (∀ e ∈ U, ContDiffAt ℝ ∞ N e ∧ ContDiffAt ℝ ∞ V e ∧ ContDiffAt ℝ ∞ h e ∧ ContDiffAt ℝ ∞ L e ∧ ContDiffAt ℝ ∞ N' e ∧ ContDiffAt ℝ ∞ V' e ∧ ContDiffAt ℝ ∞ h' e ∧ ContDiffAt ℝ ∞ L' e) →
  (∀ e, 0 < N e ∧ 0 < N' e ∧ Real3 (h e) ∧ Real3 (h' e)) → (∀ e, e ∉ C → N' e = N e ∧ V' e = V e ∧ h' e = h e ∧ L' e = L e) →
  let g := fun e => mix (N e) (V e) (h e)
  let g' := fun e => mix (N' e) (V' e) (h' e)
  ∫ e, ((Lag (g' e) (slopes g' e) + vol (g' e) * (4 * Theta (g' e) (slopes g' e) * lift g' L' e - 6 * lift g' L' e ^ 2)) - (Lag (g e) (slopes g e) + vol (g e) * (4 * Theta (g e) (slopes g e) * lift g L e - 6 * lift g L e ^ 2)))
    = ∫ e, (N' e * √(Matrix.of (h' e)).det * (R3 h' e + pairs (h' e) (bowk N' V' h' L' e)) - N e * √(Matrix.of (h e)).det * (R3 h e + pairs (h e) (bowk N V h L e)))

/-! ## B. Any smooth state, and a ripple on it -/

/-- a state, told by places that the clock carries along, so that there is no drift: clock's rate, shape of the slices, helper, the push's potential Y = N y and flux; the even numbers nu, N kap, mu, which may change in time, and the three vectors that keep them even;
where the bits of each kind of matter are, counted from where they were at one time. It need not be at rest -/
structure Scene (k : ℕ) where
  N : Event → ℝ
  h : Event → Shape
  L : Event → Space
  Y : Event → ℝ
  P : Event → Space
  (nu kap mu : ℝ → ℝ)
  (Q Z Xi : Event → Space)
  v : Fin k → Event → Space

/-- a ripple in every free field: clock's rate a, drift b, shape s, helper l, potential u, flux p, places x of each kind of matter -/
structure Rip (k : ℕ) where
  a : Event → ℝ
  b : Event → Space
  s : Event → Shape
  l : Event → Space
  u : Event → ℝ
  p : Event → Space
  x : Fin k → Event → Space

variable {k : ℕ}

/-- r times the ripple G on the state S, as fields of the whole action -/
noncomputable def world (S : Scene k) (G : Rip k) (r : ℝ) : World k where
  g e := mix (S.N e + r * G.a e) (r • G.b e) (S.h e + r • G.s e)
  y e := (S.Y e + r * G.u e) / (S.N e + r * G.a e)
  nu e := S.nu (e 0)
  kap e := S.kap (e 0) / (S.N e + r * G.a e)
  mu e := S.mu (e 0)
  P e := S.P e + r • G.p e
  Q := S.Q
  Z := S.Z
  Xi := S.Xi
  v j e := S.v j e + r • G.x j e

/-- the change of the whole action from r G to r G' -/
noncomputable def shift (w : Law) (K : Fin k → Kind) (S : Scene k) (G G' : Rip k) (r : ℝ) : ℝ :=
  ∫ e, (dens w K (world S G' r) (fun z => S.L z + r • G'.l z) e - dens w K (world S G r) (fun z => S.L z + r • G.l z) e)

/-- THE STATE IS SMOOTH NEAR THE EVENT z, within R of it, and nothing more is asked: it may move, its slices may be curved and bend, cold streams of matter may pass through it, and neither the action nor any equation needs to allow it.
    The coordinates are such that at z the shape is 1 on the diagonal and the clock there shows the time, and each bit of matter is counted from where it is at the time of z. v j: the speed of kind j at z, below light's.
    b: the push at z, off the edge at which it sets in; or none (b = 0), with the flux below the threshold -/
structure Near (w : Law) (K : Fin k → Kind) (S : Scene k) (z : Event) (R : ℝ) (b : Space) (v : Fin k → Space) : Prop where
  R0 : 0 < R
  N : ∀ e ∈ Metric.ball z R, ContDiffAt ℝ ∞ S.N e ∧ 0 < S.N e
  h : ∀ e ∈ Metric.ball z R, ContDiffAt ℝ ∞ S.h e ∧ Real3 (S.h e)
  L : ∀ e ∈ Metric.ball z R, ContDiffAt ℝ ∞ S.L e
  Y : ∀ e ∈ Metric.ball z R, ContDiffAt ℝ ∞ S.Y e
  P : ∀ e ∈ Metric.ball z R, ContDiffAt ℝ ∞ S.P e
  even : ∀ t ∈ Metric.ball (z 0) R, ContDiffAt ℝ ∞ S.nu t ∧ ContDiffAt ℝ ∞ S.kap t ∧ ContDiffAt ℝ ∞ S.mu t ∧ w.thr (S.mu t) = w.thr (S.mu (z 0))
  M : ∀ j, ContinuousOn (K j).M (Metric.ball (place z) R) ∧ ContinuousOn (K j).m (Metric.ball (place z) R)
  moves : ∀ j, ∀ e ∈ Metric.ball z R, ContDiffAt ℝ ∞ (S.v j) e
  from_z : ∀ j, ∃ B, ∀ e : Event, e 0 ∈ Metric.ball (z 0) R → ‖S.v j e‖ ≤ B * |e 0 - z 0|
  speed : ∀ j, (∀ i, D 0 (fun e => S.v j e i) z = v j i) ∧ ‖v j‖ < 1
  here : S.N z = 1 ∧ S.h z = fun i j => if i = j then 1 else 0
  low : (w.par (S.mu (z 0))).D0 < 1
  push : (b ≠ 0 ∧ ‖b‖ ≠ (w.par (S.mu (z 0))).edge ∧ S.P z = calm (w.par (S.mu (z 0))) b) ∨ (b = 0 ∧ ‖S.P z‖ < door (w.par (S.mu (z 0))))

/-- k_ij of the state at z -/
noncomputable def bend (S : Scene k) (z : Event) (i j : Fin 3) : ℝ := D 0 (fun e => S.h e i j) z / 2 - one i j (spread S.L z)

/-! ## C. Small and short, at any pace -/

/-- the glass through which a ripple at z is seen in full size: its length is o f times a fixed one, its time o times that. o = 1 is the pace of light; the smaller o, the faster the ripple. f = 1, o small is the pace of the ripple that the clock before this one had (LCC10) -/
noncomputable def glass (z : Event) (o f : ℝ) (e : Event) : Event := Fin.cons ((e 0 - z 0) / (o ^ 2 * f)) fun i : Fin 3 => (e i.succ - z i.succ) / (o * f)
/-- the ripple G made so short and of that pace. Each field has the size at which its own part of the action counts -/
noncomputable def short (z : Event) (o f : ℝ) (G : Rip k) : Rip k where
  a e := f * G.a (glass z o f e)
  b e := (o * f) • G.b (glass z o f e)
  s e := (o ^ 2 * f) • G.s (glass z o f e)
  l e := (o * f) • G.l (glass z o f e)
  u e := o * f * G.u (glass z o f e)
  p e := G.p (glass z o f e)
  x j e := (o ^ 2 * f) • G.x j (glass z o f e)

/-- the second order of the whole action's change from ripple G to ripple G' (its part even in r), over r^2 and the ripple's volume and time (o f)^3 o^2 f, comes to l as r goes to 0 and the pace (o', f'), above zero, goes to (o, f), in any order.
    o f = 0 below: the length goes to zero. (1, 0): light's pace. (0, 1): that of the old ripple. (0, 0): every pace between -/
def Comes (w : Law) (K : Fin k → Kind) (S : Scene k) (z : Event) (o f : ℝ) (G G' : Rip k) (l : ℝ) : Prop :=
  Tendsto (fun q : (ℝ × ℝ) × ℝ => (shift w K S (short z q.1.1 q.1.2 G) (short z q.1.1 q.1.2 G') q.2 + shift w K S (short z q.1.1 q.1.2 G) (short z q.1.1 q.1.2 G') (-q.2)) / (2 * (q.2 ^ 2 * (q.1.1 ^ 5 * q.1.2 ^ 4))))
    (𝓝[Ioi 0 ×ˢ Ioi 0] (o, f) ×ˢ 𝓝[≠] 0) (𝓝 l)

/-- how fast the ripple bends the slices; the same less the helper's part, and less what the clock's rate takes along of the state's own bending k0 -/
noncomputable def rate (G : Rip k) (e : Event) (i j : Fin 3) : ℝ := (D 0 (fun z => G.s z i j) e - D i.succ (fun z => G.b z j) e - D j.succ (fun z => G.b z i) e) / 2
noncomputable def tied (f : ℝ) (k0 : Shape) (G : Rip k) (e : Event) (i j : Fin 3) : ℝ := rate G e i j - one i j (spread G.l e) - f * G.a e * k0 i j
/-- A_ij B_ij - (trace of A)(trace of B) -/
noncomputable def bar (A B : Shape) : ℝ := ∑ i, ∑ j, A i j * B i j - (∑ i, A i i) * ∑ i, B i i
/-- the clock's slope against the shape's slopes -/
noncomputable def tilt (G : Rip k) (e : Event) : ℝ := -∑ n : Fin 3, D n.succ G.a e * ∑ i : Fin 3, (D i.succ (fun z => G.s z n i) e - D n.succ (fun z => G.s z i i) e)
/-- the slices' curvature, to second order, by first slopes -/
noncomputable def warp (G : Rip k) (e : Event) : ℝ :=
  (∑ n : Fin 3, ∑ i : Fin 3, ∑ j : Fin 3, (-(D n.succ (fun z => G.s z i j) e ^ 2) / 4 + D n.succ (fun z => G.s z i j) e * D i.succ (fun z => G.s z n j) e / 2))
  + ∑ n : Fin 3, (D n.succ (fun z => ∑ i, G.s z i i) e ^ 2 / 4 - D n.succ (fun z => ∑ i, G.s z i i) e * (∑ i : Fin 3, D i.succ (fun z => G.s z i n) e) / 2)
/-- dx/dt of kind j, less what the clock's rate takes along of the stream's speed v -/
noncomputable def drag (f : ℝ) (v : Fin k → Space) (G : Rip k) (j : Fin k) (e : Event) : Space := (WithLp.toLp 2 fun i => D 0 (fun z => G.x j z i) e : Space) - (f * G.a e) • v j
/-- what a change u of the speed v of a stream of unit rest mass costs, to second order; and the change of its momentum -/
noncomputable def heft (v u : Space) : ℝ := ((1 - ‖v‖ ^ 2) * ‖u‖ ^ 2 + ⟪v, u⟫ ^ 2) / (2 * √(1 - ‖v‖ ^ 2) ^ 3)
noncomputable def thrust (v u : Space) : Space := (√(1 - ‖v‖ ^ 2) ^ 3)⁻¹ • ((1 - ‖v‖ ^ 2) • u + ⟪v, u⟫ • v)

/-- THE ACTION OF SMALL AND SHORT RIPPLES. m j: how much rest mass of kind j there is at z -/
noncomputable def soft (c : Par) (o f : ℝ) (b : Space) (k0 : Shape) (m : Fin k → ℝ) (v : Fin k → Space) (G : Rip k) (e : Event) : ℝ :=
  (bar (tied f k0 G e) (tied f k0 G e) + tilt G e + o ^ 2 * warp G e) / (16 * Real.pi * c.G)
  + ⟪G.p e, grad G.u e⟫ - f * G.a e * ⟪G.p e, b⟫ - toll c b (G.p e) + ∑ j, m j * heft (v j) (drag f v G j e)

/-- a ripple smooth at the times J; its shape is symmetric; matter is not displaced without bound -/
structure Smooth (J : Set ℝ) (G : Rip k) : Prop where
  a : Fine J G.a
  b : Fine J G.b
  s : Fine J G.s
  l : Fine J G.l
  u : Fine J G.u
  p : Fine J G.p
  x : ∀ j, Fine J (G.x j)
  sym : ∀ e i j, G.s e i j = G.s e j i
  near : ∀ j t t', Icc t t' ⊆ J → ∃ B, ∀ e, e 0 ∈ Icc t t' → ‖G.x j e‖ ≤ B

/-- G' is G off C -/
def Same (C : Set Event) (G G' : Rip k) : Prop := ∀ e, e ∉ C → G'.a e = G.a e ∧ G'.b e = G.b e ∧ G'.s e = G.s e ∧ G'.l e = G.l e ∧ G'.u e = G.u e ∧ G'.p e = G.p e ∧ ∀ j, G'.x j e = G.x j e

/-- S2. WHERE THE RIPPLE'S ACTION COMES FROM: near every event of every smooth state (streams slower than light; flux not at the threshold, push not at the edge), and at every such pace, the second order of the whole action's change between any two ripples that differ in a bounded piece of space-time comes to the change of `soft` -/
def S2 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (S : Scene k) (z : Event) (R : ℝ) (b : Space) (v : Fin k → Space) (o f : ℝ) (J : Set ℝ) (G G' : Rip k) (C : Set Event),
  Near w K S z R b v → 0 ≤ o → 0 ≤ f → o * f = 0 → IsOpen J → Smooth J G → Smooth J G' → IsCompact C → C ⊆ {e | e 0 ∈ J} → Same C G G' →
  Comes w K S z o f G G' (∫ e, (soft (w.par (S.mu (z 0))) o f b (bend S z) (fun j => (K j).M (place z)) v G' e - soft (w.par (S.mu (z 0))) o f b (bend S z) (fun j => (K j).M (place z)) v G e))

/-! ## D. Their equations -/

/-- a change of the fields: smooth, zero outside a bounded piece of space-time, within the times J; the shape stays symmetric -/
structure Bump (J : Set ℝ) (X : Rip k) : Prop where
  a : ContDiff ℝ ∞ X.a
  b : ContDiff ℝ ∞ X.b
  s : ContDiff ℝ ∞ X.s
  l : ContDiff ℝ ∞ X.l
  u : ContDiff ℝ ∞ X.u
  p : ContDiff ℝ ∞ X.p
  x : ∀ j, ContDiff ℝ ∞ (X.x j)
  sym : ∀ e i j, X.s e i j = X.s e j i
  ends : ∃ C, IsCompact C ∧ C ⊆ {e | e 0 ∈ J} ∧ ∀ e, e ∉ C → X.a e = 0 ∧ X.b e = 0 ∧ X.s e = 0 ∧ X.l e = 0 ∧ X.u e = 0 ∧ X.p e = 0 ∧ ∀ j, X.x j e = 0

/-- G with t times the change X -/
def plus (G X : Rip k) (t : ℝ) : Rip k where
  a e := G.a e + t * X.a e
  b e := G.b e + t • X.b e
  s e := G.s e + t • X.s e
  l e := G.l e + t • X.l e
  u e := G.u e + t * X.u e
  p e := G.p e + t • X.p e
  x j e := G.x j e + t • X.x j e

/-- G is a small and short ripple that the action allows: however the free fields are changed, the limit of the action's change (S2) does not change to first order -/
def Allowed (w : Law) (K : Fin k → Kind) (S : Scene k) (z : Event) (o f : ℝ) (J : Set ℝ) (G : Rip k) : Prop :=
  ∀ X : Rip k, Bump J X → ∃ l : ℝ → ℝ, (∀ t, Comes w K S z o f G (plus G X t) (l t)) ∧ HasDerivAt l 0 0

/-- the curvature of the slices: R_ij and R, to first order -/
noncomputable def ricci (G : Rip k) (e : Event) (i j : Fin 3) : ℝ :=
  (∑ n : Fin 3, (D n.succ (D i.succ fun z => G.s z j n) e + D n.succ (D j.succ fun z => G.s z i n) e - D n.succ (D n.succ fun z => G.s z i j) e - D i.succ (D j.succ fun z => G.s z n n) e)) / 2
noncomputable def bent (G : Rip k) (e : Event) : ℝ := ∑ i : Fin 3, ∑ j : Fin 3, (D i.succ (D j.succ fun z => G.s z i j) e - D i.succ (D i.succ fun z => G.s z j j) e)
/-- the momentum of the slices' bending -/
noncomputable def firm (f : ℝ) (k0 : Shape) (G : Rip k) (e : Event) (i j : Fin 3) : ℝ := tied f k0 G e i j - one i j (∑ n, tied f k0 G e n n)

/-- the equations: the helper (the expansion is even), the clock's rate, the drift, the shape, the potential (no charge moves), the flux, and matter -/
structure Obeys (c : Par) (o f : ℝ) (b : Space) (k0 : Shape) (m : Fin k → ℝ) (v : Fin k → Space) (J : Set ℝ) (G : Rip k) : Prop where
  even : ∀ e, e 0 ∈ J → ∀ i : Fin 3, D i.succ (fun z => ∑ n, tied f k0 G z n n) e = 0
  clock : ∀ e, e 0 ∈ J → bent G e = f * (2 * bar k0 (tied f k0 G e) + 16 * Real.pi * c.G * (⟪G.p e, b⟫ + ∑ j, m j * ⟪v j, thrust (v j) (drag f v G j e)⟫))
  drift : ∀ e, e 0 ∈ J → ∀ j, ∑ i : Fin 3, D i.succ (fun z => firm f k0 G z i j) e = 0
  shape : ∀ e, e 0 ∈ J → ∀ i j : Fin 3, D 0 (fun z => firm f k0 G z i j) e = D i.succ (D j.succ G.a) e - one i j (lap G.a e) - o ^ 2 * (ricci G e i j - one i j (bent G e / 2))
  charge : ∀ e, e 0 ∈ J → spread G.p e = 0
  push : ∀ e, e 0 ∈ J → grad G.u e = (f * G.a e) • b + (stiff c ‖b‖ * ⟪G.p e, dir b⟫) • dir b + (‖b‖ / carry c ‖b‖) • (G.p e - ⟪G.p e, dir b⟫ • dir b)
  matter : ∀ e, e 0 ∈ J → ∀ j i, m j * D 0 (fun z => thrust (v j) (drag f v G j z) i) e = 0

/-- S3. THE EQUATIONS, of ripples of any shape: near every such event a small and short ripple is allowed if and only if they hold -/
def S3 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (S : Scene k) (z : Event) (R : ℝ) (b : Space) (v : Fin k → Space) (o f : ℝ) (J : Set ℝ) (G : Rip k),
  Near w K S z R b v → 0 ≤ o → 0 ≤ f → o * f = 0 → IsOpen J → Smooth J G →
  (Allowed w K S z o f J G ↔ Obeys (w.par (S.mu (z 0))) o f b (bend S z) (fun j => (K j).M (place z)) v J G)

/-! ## E. Two waves and nothing else -/

/-- a ripple that fits a box of side L whose opposite sides are one, the box as large as you like; and the pace at which the slices are numbered is not changed (the clock's rate has no even part: what that would change is a name) -/
structure Fits (L : ℝ) (J : Set ℝ) (G : Rip k) : Prop where
  a : Glued L G.a
  b : Glued L G.b
  s : Glued L G.s
  l : Glued L G.l
  u : Glued L G.u
  p : Glued L G.p
  pace : ∀ t ∈ J, ∫ x in cube L, G.a (Fin.cons t x) = 0

/-- S4. NOTHING ELSE. In a box, whatever its size and whatever the state's own bending k0, push b and streams v: the clock's rate, the helper's spreading, the push's slope and, where there is a push, the flux have no ripple at all. (The flux below the threshold, b = 0, is free, as it is without ripples, and nothing reads it. The part of the helper that does not spread is a name.)
    How fast the slices bend has no slopes that add up (across its own crests, for a wave), and its trace is one number for all places and times. Matter keeps its speed -/
def S4 : Prop := ∀ (k : ℕ) (c : Par) (o f L : ℝ) (b : Space) (k0 : Shape) (m : Fin k → ℝ) (v : Fin k → Space) (J : Set ℝ) (G : Rip k), c.D0 < 1 → 0 ≤ o → 0 ≤ f → o * f = 0 → 0 < L → (∀ j, ‖v j‖ < 1) → IsOpen J → J.OrdConnected →
  Smooth J G → Fits L J G → Obeys c o f b k0 m v J G → ∀ e, e 0 ∈ J →
  (G.a e = 0 ∧ spread G.l e = 0 ∧ grad G.u e = 0 ∧ (b ≠ 0 → G.p e = 0)) ∧
  ((∀ j, ∑ i : Fin 3, D i.succ (fun z => rate G z i j) e = 0) ∧ ∀ n, D n (fun z => ∑ i, rate G z i i) e = 0) ∧
  ∀ j, m j ≠ 0 → ∀ i, D 0 (D 0 fun z => G.x j z i) e = 0

/-- S5. AND IT PASSES AS LIGHT DOES. (a) How fast the slices bend obeys the wave equation, in each of its parts; seen in the glass light's pace is o. (b) Where o > 0 it tells all the curvature that the ripple gives the slices.
    (c) The sum of the squares of its change and of its slopes (times light's pace) over the box is the same at all times, so it does not grow. (d) Two ripples that agree in it and in its change at one time agree in it at all times.
    At o = 0, paces far above light's, this says that it stands still -/
def S5 : Prop := ∀ (k : ℕ) (c : Par) (o f L : ℝ) (b : Space) (k0 : Shape) (m : Fin k → ℝ) (v : Fin k → Space) (J : Set ℝ) (G : Rip k), c.D0 < 1 → 0 ≤ o → 0 ≤ f → o * f = 0 → 0 < L → (∀ j, ‖v j‖ < 1) → IsOpen J → J.OrdConnected →
  Smooth J G → Fits L J G → Obeys c o f b k0 m v J G →
  (∀ e, e 0 ∈ J → ∀ i j, D 0 (D 0 fun z => rate G z i j) e = o ^ 2 * lap (fun z => rate G z i j) e) ∧
  (∀ e, e 0 ∈ J → ∀ i j, o ^ 2 * ricci G e i j = -D 0 (fun z => rate G z i j) e) ∧
  (∀ t ∈ J, ∀ t' ∈ J, ∀ i j, ∫ x in cube L, (D 0 (fun z => rate G z i j) (Fin.cons t x) ^ 2 + o ^ 2 * ‖grad (fun z => rate G z i j) (Fin.cons t x)‖ ^ 2)
    = ∫ x in cube L, (D 0 (fun z => rate G z i j) (Fin.cons t' x) ^ 2 + o ^ 2 * ‖grad (fun z => rate G z i j) (Fin.cons t' x)‖ ^ 2)) ∧
  ∀ G' : Rip k, Smooth J G' → Fits L J G' → Obeys c o f b k0 m v J G' → ∀ t ∈ J, (∀ e, e 0 = t → ∀ i j, rate G' e i j = rate G e i j ∧ D 0 (fun z => rate G' z i j) e = D 0 (fun z => rate G z i j) e) →
    ∀ e, e 0 ∈ J → ∀ i j, rate G' e i j = rate G e i j

/-- the shapes a gravity wave with crests across q can have: symmetric, no trace, nothing along q -/
def shapes (q : Space) : Submodule ℝ Shape where
  carrier := {A | (∀ i j, A i j = A j i) ∧ ∑ i, A i i = 0 ∧ ∀ j, ∑ i, q i * A i j = 0}
  add_mem' := by
    rintro A B ⟨a, b, c⟩ ⟨a', b', c'⟩
    refine ⟨fun i j => by simp only [Pi.add_apply, a i j, a' i j], by simp only [Pi.add_apply, Finset.sum_add_distrib, b, b', add_zero], fun j => by simp only [Pi.add_apply, mul_add, Finset.sum_add_distrib, c j, c' j, add_zero]⟩
  zero_mem' := by simp
  smul_mem' := by
    rintro r A ⟨a, b, c⟩
    refine ⟨fun i j => by simp only [Pi.smul_apply, a i j], by simp only [Pi.smul_apply, smul_eq_mul, ← Finset.mul_sum, b, mul_zero], fun j => ?_⟩
    have : ∀ i, q i * (r • A) i j = r * (q i * A i j) := fun i => by simp only [Pi.smul_apply, smul_eq_mul]; ring
    simp only [this, ← Finset.mul_sum, c j, mul_zero]

/-- S6. THERE ARE TWO, AND THEY ARE THERE. (a) For each direction and length there are exactly two such shapes. (b) S4 and S5 leave a wave no others. (c) For any finite number of waves and every start of theirs, sizes A and speeds B of those shapes, the equations have a smooth ripple for all times with that start,
    with all its fields bounded; it fits the box if the waves do. (Light's pace and fixed shares or multiples of it: o > 0) -/
def S6 : Prop :=
  (∀ q : Space, q ≠ 0 → Module.finrank ℝ (shapes q) = 2) ∧
  (∀ (k : ℕ) (c : Par) (o f L : ℝ) (b : Space) (k0 : Shape) (m : Fin k → ℝ) (v : Fin k → Space) (J : Set ℝ) (G : Rip k) (q : Space) (d : ℝ) (A : ℝ → Shape), c.D0 < 1 → 0 ≤ o → 0 ≤ f → o * f = 0 → 0 < L → (∀ j, ‖v j‖ < 1) → IsOpen J → J.OrdConnected →
    Smooth J G → Fits L J G → Obeys c o f b k0 m v J G → q ≠ 0 → (∀ e, e 0 ∈ J → rate G e = Real.cos (phase q e + d) • A (e 0)) → ∀ t ∈ J, A t ∈ shapes q) ∧
  ∀ (k : ℕ) (c : Par) (o L : ℝ) (b : Space) (k0 : Shape) (m : Fin k → ℝ) (v : Fin k → Space) (n : ℕ) (q : Fin n → Space) (d : Fin n → ℝ) (A B : Fin n → Shape), 0 < o → (∀ j, q j ≠ 0 ∧ A j ∈ shapes (q j) ∧ B j ∈ shapes (q j)) →
  ∃ G : Rip k, Smooth univ G ∧ Obeys c o 0 b k0 m v univ G ∧
    (∀ e, e 0 = 0 → rate G e = ∑ j, Real.cos (phase (q j) e + d j) • A j ∧ ∀ i i', D 0 (fun z => rate G z i i') e = ∑ j, Real.cos (phase (q j) e + d j) * B j i i') ∧
    ((∀ j i, ∃ n : ℤ, q j i * L = 2 * Real.pi * n) → Fits L univ G) ∧
    ∃ M : ℝ, ∀ e, |G.a e| ≤ M ∧ ‖G.b e‖ ≤ M ∧ ‖G.s e‖ ≤ M ∧ ‖G.l e‖ ≤ M ∧ |G.u e| ≤ M ∧ ‖G.p e‖ ≤ M ∧ ∀ j, ‖G.x j e‖ ≤ M

/-! ## F. Altered statements, each to be proved false -/

/-- F1. S4 for the clock before this one (LCC10's equations, lam > 0): its clock's rate has no ripple -/
def F1 : Prop := ∀ (c : Par) (lam L : ℝ) (b : Space) (G : LCC10.Rip 0), c.D0 < 1 → 0 < lam → 0 < L → b ≠ 0 → LCC10.Smooth univ G → LCC10.Fits L G → (∀ t, ∫ x in cube L, G.a (Fin.cons t x) = 0) → LCC10.Obeys c lam b (fun _ => 0) univ G → ∀ e, G.a e = 0

/-- the equations, by hand, if the expansion theta itself is merely forced to be even (a multiplier l^m times D_m theta, the helper outside k_ij), at the old ripple's pace on a state at rest -/
structure Forced (c : Par) (b : Space) (G : Rip 0) : Prop where
  even : ∀ e, ∀ i : Fin 3, D i.succ (fun z => ∑ n, rate G z n n) e = 0
  clock : ∀ e, bent G e = 16 * Real.pi * c.G * ⟪G.p e, b⟫
  drift : ∀ e j, ∑ i : Fin 3, D i.succ (fun z => rate G z i j - one i j (∑ n, rate G z n n + spread G.l z)) e = 0
  shape : ∀ e, ∀ i j : Fin 3, D 0 (fun z => rate G z i j - one i j (∑ n, rate G z n n + spread G.l z)) e = D i.succ (D j.succ G.a) e - one i j (lap G.a e)
  charge : ∀ e, spread G.p e = 0
  push : ∀ e, grad G.u e = G.a e • b + (stiff c ‖b‖ * ⟪G.p e, dir b⟫) • dir b + (‖b‖ / carry c ‖b‖) • (G.p e - ⟪G.p e, dir b⟫ • dir b)
/-- F2. S4 for that: the clock's rate has no ripple -/
def F2 : Prop := ∀ (c : Par) (L : ℝ) (b : Space) (G : Rip 0), c.D0 < 1 → 0 < L → b ≠ 0 → Smooth univ G → Fits L univ G → Forced c b G → ∀ e, G.a e = 0

/-- F3. S4 for ripples that may change the pace: the clock's rate is fixed all the same -/
def F3 : Prop := ∀ (c : Par) (b : Space) (G : Rip 0), c.D0 < 1 → Smooth univ G → (∀ e (i : Fin 3), G.a (e + Pi.single i.succ 1) = G.a e) → Obeys c 1 0 b 0 (fun _ => 0) (fun _ => 0) univ G → ∀ e, G.a e = 0

/-- F4. S5 (a) with waves at twice light's pace -/
def F4 : Prop := ∀ (c : Par) (L : ℝ) (b : Space) (G : Rip 0), c.D0 < 1 → 0 < L → Smooth univ G → Fits L univ G → Obeys c 1 0 b 0 (fun _ => 0) (fun _ => 0) univ G → ∀ e i j, D 0 (D 0 fun z => rate G z i j) e = 2 ^ 2 * lap (fun z => rate G z i j) e

/-- F5. No gravity wave either: how fast the slices bend, if it has no even part over the box, is nothing -/
def F5 : Prop := ∀ (c : Par) (L : ℝ) (b : Space) (G : Rip 0), c.D0 < 1 → 0 < L → Smooth univ G → Fits L univ G → Obeys c 1 0 b 0 (fun _ => 0) (fun _ => 0) univ G → (∀ t i j, ∫ x in cube L, rate G (Fin.cons t x) i j = 0) → ∀ e i j, rate G e i j = 0

end LCC11
