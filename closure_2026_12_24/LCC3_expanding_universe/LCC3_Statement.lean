import LCC2_Statement
/-! LCC3, frozen statements: the expanding universe from RFM3's relativistic action, every field varied at every place and time. Nothing is proved here: every `def X... : Prop` is a target.
c = 1, signs (- + + +), time is the clock's time: tau = e 0. All ten parts of the metric are varied; uniform space is where the fields stand, not a limit on how they may be changed.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC3
open LCC1 LCC2

/-! ## A. The whole action, every field a function of time and place -/

/-- the numbers of the action. thr: the threshold, which reads the mean charge mu (c.D0 itself is not used) -/
structure Law where
  c : Par
  thr : ℝ → ℝ
  pos : ∀ x, 0 < thr x
  (lam Lam : ℝ)

/-- the push's numbers where the mean charge is m -/
def Law.par (w : Law) (m : ℝ) : Par := { w.c with D0 := w.thr m, h0 := w.pos m }

/-- one kind of cold matter, a stream with no random motion. M: rest mass, m: cold charge, both per coordinate volume; f: its state. Ordinary matter has m = 0 -/
structure Kind where
  (M m : Space → ℝ)
  f : ℝ

/-- the fields: metric; potential of the push; the four uniform numbers' fields; flux P and the vectors Q, zeta, xi that keep kap, nu, mu even, all in the slice; displacement of each kind -/
structure World (k : ℕ) where
  g : Event → Tab
  (y nu kap mu : Event → ℝ)
  (P Q Z Xi : Event → Space)
  v : Fin k → Event → Space

/-- V^m D_m F for V in the slice -/
noncomputable def along (V : Space) (F : Event → ℝ) (e : Event) : ℝ := ∑ i : Fin 3, V i * D i.succ F e
/-- the event where the bit that belongs to e stands, and its dx/dt -/
noncomputable def spot (v : Event → Space) (e : Event) : Event := Fin.cons (e 0) fun i : Fin 3 => e i.succ + v e i
noncomputable def pace (v : Event → Space) (e : Event) : Fin 4 → ℝ := Fin.cons 1 fun i : Fin 3 => D 0 (fun z => v z i) e

/-- the action of a bit of rest mass M, charge m, state f, per time: M sqrt(-g(V,V)) + m (f y + kap) N -/
noncomputable def bit (M m f : ℝ) (g : Tab) (y kap : ℝ) (V : Fin 4 → ℝ) : ℝ := M * √(-pair g V V) + m * (f * y + kap) * lapse g

/-- RFM3's action per coordinate volume and time. Gravity by first slopes (X2); chi and om have done their work: P and Q lie in the slice -/
noncomputable def dens {k : ℕ} (w : Law) (K : Fin k → Kind) (F : World k) (e : Event) : ℝ :=
  (Lag (F.g e) (slopes F.g e) - w.lam * (vol (F.g e) * Theta (F.g e) (slopes F.g e) ^ 2) - 2 * w.Lam * vol (F.g e)) / (16 * Real.pi * w.c.G)
  + vol (F.g e) * (along (F.P e) F.y e - (w.par (F.mu e)).W (len (F.g e) (F.P e)) + F.y e * F.nu e + F.kap e * F.mu e
      + along (F.Q e) F.kap e + along (F.Z e) F.nu e + along (F.Xi e) F.mu e)
  - ∑ j, bit ((K j).M (place e)) ((K j).m (place e)) (K j).f (F.g (spot (F.v j) e)) (F.y (spot (F.v j) e)) (F.kap (spot (F.v j) e)) (pace (F.v j) e)

/-- the change of the action from one set of fields to another -/
noncomputable def change {k : ℕ} (w : Law) (K : Fin k → Kind) (F F' : World k) : ℝ := ∫ e, (dens w K F' e - dens w K F e)

/-- a change of a field: smooth, zero outside a bounded piece of space-time, within the times T -/
def Bump (T : Set ℝ) {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (f : Event → E) : Prop :=
  ContDiff ℝ ∞ f ∧ HasCompactSupport f ∧ ∀ e ∈ tsupport f, e 0 ∈ T

/-- the action does not change to first order when any one field is changed, at any place and any time in T -/
structure Steady {k : ℕ} (w : Law) (K : Fin k → Kind) (T : Set ℝ) (F : World k) : Prop where
  metric : ∀ H : Event → Tab, (∀ e, (H e).IsSymm) → (∀ a b, Bump T fun e => H e a b) →
    HasDerivAt (fun s : ℝ => change w K F { F with g := fun e => F.g e + s • H e }) 0 0
  y : ∀ f : Event → ℝ, Bump T f → HasDerivAt (fun s : ℝ => change w K F { F with y := fun e => F.y e + s * f e }) 0 0
  nu : ∀ f : Event → ℝ, Bump T f → HasDerivAt (fun s : ℝ => change w K F { F with nu := fun e => F.nu e + s * f e }) 0 0
  kap : ∀ f : Event → ℝ, Bump T f → HasDerivAt (fun s : ℝ => change w K F { F with kap := fun e => F.kap e + s * f e }) 0 0
  mu : ∀ f : Event → ℝ, Bump T f → HasDerivAt (fun s : ℝ => change w K F { F with mu := fun e => F.mu e + s * f e }) 0 0
  P : ∀ V : Event → Space, Bump T V → HasDerivAt (fun s : ℝ => change w K F { F with P := fun e => F.P e + s • V e }) 0 0
  Q : ∀ V : Event → Space, Bump T V → HasDerivAt (fun s : ℝ => change w K F { F with Q := fun e => F.Q e + s • V e }) 0 0
  Z : ∀ V : Event → Space, Bump T V → HasDerivAt (fun s : ℝ => change w K F { F with Z := fun e => F.Z e + s • V e }) 0 0
  Xi : ∀ V : Event → Space, Bump T V → HasDerivAt (fun s : ℝ => change w K F { F with Xi := fun e => F.Xi e + s • V e }) 0 0
  v : ∀ (j : Fin k) (V : Event → Space), Bump T V →
    HasDerivAt (fun s : ℝ => change w K F { F with v := Function.update F.v j fun e => F.v j e + s • V e }) 0 0

/-! ## B. The same action as in LCC2, and the same as Hilbert's -/

/-- LCC2's fields at rest as a world; X x - x is the displacement of the calm charge -/
noncomputable def atRest (F : Fields) (n : LCC2.Num) (m : ℝ) : World 2 where
  g e := F.h (place e)
  y e := F.y (place e)
  nu _ := n.nu
  kap _ := n.kap
  mu _ := m
  P e := F.P (place e)
  Q _ := 0
  Z _ := 0
  Xi _ := 0
  v := ![fun _ => 0, fun e => F.X (place e) - place e]

/-- X1. One action: for fields at rest it is LCC2's, plus the term kap mu that LCC2 left out -/
def X1 : Prop := ∀ (w : Law) (n : LCC2.Num) (m : ℝ) (rb rc u : Space → ℝ) (F : Fields) (e : Event), w.lam = n.lam → w.Lam = n.Lam →
  (∀ a b, DifferentiableAt ℝ (fun x => F.h x a b) (place e)) → DifferentiableAt ℝ F.y (place e) →
  dens w ![⟨rb, fun _ => 0, 0⟩, ⟨fun x => rc x * (1 + u x), rc, 1⟩] (atRest F n m) e = rel (w.par m) n rb rc u F (place e) + vol (F.h (place e)) * (n.kap * m)

/-- X2. Gravity by first slopes changes exactly as Hilbert's sqrt(-g) R, for every smooth metric and every change inside a bounded piece C of space-time -/
def X2 : Prop := ∀ (U C : Set Event) (g g' : Event → Tab), IsOpen U → IsCompact C → C ⊆ U → (∀ e, (g e).IsSymm) → (∀ e, (g' e).IsSymm) →
  (∀ e ∈ U, ∀ a b, ContDiffAt ℝ 2 (fun z => g z a b) e) → (∀ e ∈ U, ∀ a b, ContDiffAt ℝ 2 (fun z => g' z a b) e) →
  (∀ e ∈ U, (g e).det < 0) → (∀ e ∈ U, (g' e).det < 0) → (∀ e, e ∉ C → g' e = g e) →
  ∫ e, (vol (g' e) * Scal g' e - vol (g e) * Scal g e) = ∫ e, (Lag (g' e) (slopes g' e) - Lag (g e) (slopes g e))

/-! ## C. Uniform space -/

/-- the metric of a universe that is the same everywhere: clock rate N, size a, flat slices -/
def even (N a : ℝ) : Tab := Matrix.diagonal ![-N ^ 2, a ^ 2, a ^ 2, a ^ 2]
/-- a uniform world: no direction is singled out, so every vector is zero; matter stays where it is -/
def uniform (k : ℕ) (N a y nu kap mu : ℝ → ℝ) : World k where
  g e := even (N (e 0)) (a (e 0))
  y e := y (e 0)
  nu e := nu (e 0)
  kap e := kap (e 0)
  mu e := mu (e 0)
  P _ := 0
  Q _ := 0
  Z _ := 0
  Xi _ := 0
  v _ _ := 0

/-- the rate of expansion by the clock's own time -/
noncomputable def rate (N a : ℝ → ℝ) (t : ℝ) : ℝ := deriv a t / (a t * N t)

/-- smooth enough on T, clock running, size above zero -/
structure Fine (T : Set ℝ) (N a : ℝ → ℝ) : Prop where
  N1 : ∀ t ∈ T, ContDiffAt ℝ 1 N t
  a2 : ∀ t ∈ T, ContDiffAt ℝ 2 a t
  N0 : ∀ t ∈ T, 0 < N t
  a0 : ∀ t ∈ T, 0 < a t

/-- X3. The definitions give what is known: theta = 3H, and R = 6 (H'/N + 2 H^2) -/
def X3 : Prop := ∀ (T : Set ℝ) (N a : ℝ → ℝ), IsOpen T → Fine T N a → ∀ e : Event, e 0 ∈ T →
  let g := fun z : Event => even (N (z 0)) (a (z 0))
  Theta (g e) (slopes g e) = 3 * rate N a (e 0) ∧ Scal g e = 6 * (deriv (rate N a) (e 0) / N (e 0) + 2 * rate N a (e 0) ^ 2)

/-- evenly spread matter: rest mass M j, charge m j, state f j -/
def spread {k : ℕ} (M m f : Fin k → ℝ) (j : Fin k) : Kind := ⟨fun _ => M j, fun _ => m j, f j⟩

/-- the equations of the expanding universe, rho = (sum of M)/a^3 -/
structure Expands {k : ℕ} (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (N a y nu kap mu : ℝ → ℝ) : Prop where
  y : ∀ t ∈ T, y t = 0
  kap : ∀ t ∈ T, kap t = 0
  nu : ∀ t ∈ T, nu t = (∑ j, m j * f j) / a t ^ 3
  mu : ∀ t ∈ T, mu t = (∑ j, m j) / a t ^ 3
  first : ∀ t ∈ T, (1 + 3 * w.lam / 2) * rate N a t ^ 2 = (8 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) + w.Lam) / 3
  second : ∀ t ∈ T, (1 + 3 * w.lam / 2) * (deriv (rate N a) t / N t) = -(4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3))

/-- X4. THE EXPANSION. In uniform space the action is stationary under every change of every field if and only if: there is no push (y = 0, kap = 0),
    nu is the mean calm charge and mu the mean charge, both thinning as 1/a^3, and the size obeys the two equations of cold matter and Lambda, with 1 + 3 lam/2 beside H^2 -/
def X4 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (N a y nu kap mu : ℝ → ℝ), IsOpen T → Fine T N a →
  ContinuousOn y T → ContinuousOn nu T → ContinuousOn kap T → ContinuousOn mu T →
  (Steady w (spread M m f) T (uniform k N a y nu kap mu) ↔ Expands w M m f T N a y nu kap mu)

/-- X5. Where the universe is not standing still, the second equation follows from the first; and H^2/H0^2 = Om mu/mu0 + 1 - Om, for any lam: the threshold's clock reads mu and nothing else -/
def X5 : Prop :=
  (∀ (lam A Lam : ℝ) (T : Set ℝ) (N a : ℝ → ℝ), IsOpen T → Fine T N a → (∀ t ∈ T, (1 + 3 * lam / 2) * rate N a t ^ 2 = (8 * Real.pi * (A / a t ^ 3) + Lam) / 3) →
    ∀ t ∈ T, deriv a t ≠ 0 → (1 + 3 * lam / 2) * (deriv (rate N a) t / N t) = -(4 * Real.pi * (A / a t ^ 3))) ∧
  ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (N a y nu kap mu : ℝ → ℝ), Fine T N a → Expands w M m f T N a y nu kap mu →
    0 < 1 + 3 * w.lam / 2 → 0 < ∑ j, M j → 0 ≤ w.Lam → (∑ j, m j) ≠ 0 → ∀ t0 ∈ T, ∀ t ∈ T,
    let Om := 8 * Real.pi * w.c.G * ((∑ j, M j) / a t0 ^ 3) / (8 * Real.pi * w.c.G * ((∑ j, M j) / a t0 ^ 3) + w.Lam)
    rate N a t ^ 2 / rate N a t0 ^ 2 = Om * (mu t / mu t0) + 1 - Om

/-! ## D. The history -/

/-- the size of a universe of cold matter and Lambda; A: rest mass per coordinate volume; t counted from the start -/
noncomputable def size (w : Law) (A t : ℝ) : ℝ :=
  (8 * Real.pi * w.c.G * A / w.Lam) ^ (1 / 3 : ℝ) * Real.sinh (3 / 2 * √(w.Lam / (3 * (1 + 3 * w.lam / 2))) * t) ^ (2 / 3 : ℝ)

/-- X6. (a) Such a universe exists, from the start on: the whole action is stationary there. (b) It is the only one: by the clock's own time (N = 1) every uniform universe that grows
    is this one, counted from its own start -/
def X6 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ), 0 < 1 + 3 * w.lam / 2 → 0 < w.Lam → 0 < ∑ j, M j →
  Steady w (spread M m f) (Ioi 0) (uniform k (fun _ => 1) (size w (∑ j, M j)) (fun _ => 0) (fun t => (∑ j, m j * f j) / size w (∑ j, M j) t ^ 3) (fun _ => 0)
    (fun t => (∑ j, m j) / size w (∑ j, M j) t ^ 3)) ∧
  ∀ (t0 t1 : ℝ) (a y nu kap mu : ℝ → ℝ), t0 < t1 → Fine (Ioo t0 t1) (fun _ => 1) a →
    ContinuousOn y (Ioo t0 t1) → ContinuousOn nu (Ioo t0 t1) → ContinuousOn kap (Ioo t0 t1) → ContinuousOn mu (Ioo t0 t1) → (∀ t ∈ Ioo t0 t1, 0 < deriv a t) →
    Steady w (spread M m f) (Ioo t0 t1) (uniform k (fun _ => 1) a y nu kap mu) → ∃ b ≤ t0, ∀ t ∈ Ioo t0 t1, a t = size w (∑ j, M j) (t - b)

/-! ## E. One bit in uniform space -/

/-- dx/dt on the path X -/
noncomputable def step (X : ℝ → Space) (t : ℝ) : Fin 4 → ℝ := Fin.cons 1 fun i : Fin 3 => deriv X t i

/-- X7. A bit of any state in uniform space, slower than light: its action is stationary if and only if a^2 X'/sqrt(N^2 - a^2 X'^2) stays the same.
    So own motion dies away as the universe grows, what is at rest stays at rest, and y and kap, being even, do not move it -/
def X7 : Prop := ∀ (M m f t0 t1 : ℝ) (N a y kap : ℝ → ℝ) (X : ℝ → Space), 0 < M → t0 < t1 → Fine (Ioo t0 t1) N a → ContDiffOn ℝ 2 X (Ioo t0 t1) →
  (∀ t ∈ Ioo t0 t1, a t * ‖deriv X t‖ < N t) →
  ((∀ V : ℝ → Space, ContDiff ℝ ∞ V → HasCompactSupport V → tsupport V ⊆ Ioo t0 t1 →
      HasDerivAt (fun s : ℝ => ∫ t in Ioo t0 t1, (bit M m f (even (N t) (a t)) (y t) (kap t) (step (fun t => X t + s • V t) t) - bit M m f (even (N t) (a t)) (y t) (kap t) (step X t))) 0 0) ↔
    ∃ p : Space, ∀ t ∈ Ioo t0 t1, (a t ^ 2 / √(N t ^ 2 - a t ^ 2 * ‖deriv X t‖ ^ 2)) • deriv X t = p)

end LCC3
