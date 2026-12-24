import LCC3_Statement
/-! LCC4, frozen statements: small ripples of the expanding universe, from RFM3's relativistic action. Nothing is proved here: every `def R... : Prop` is a target.
c = 1, signs (- + + +), time is the clock's time, N = 1. The ripples of the metric are those that go with density: clock rate A, shift grad B, size C. The changes the action is tested with are free in all ten parts of the metric.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

/-! ## A. What a small ripple is -/

/-- what is added to the fields of a uniform world by a ripple of height 1 -/
structure Ripple (k : ℕ) where
  (A B C : Event → ℝ)
  (y nu kap mu : Event → ℝ)
  (P Q Z Xi : Event → Space)
  v : Fin k → Event → Space

/-- the bending: g_00 = -(1 + 2A), g_0i = d_i B, g_ij = a^2 (1 + 2C) delta_ij, to first order -/
noncomputable def bend (a : ℝ → ℝ) (A B C : Event → ℝ) (e : Event) : Tab := fun i j =>
  if i = 0 then (if j = 0 then -(2 * A e) else D j B e) else if j = 0 then D i B e else if i = j then 2 * a (e 0) ^ 2 * C e else 0

/-- the world F with r times the ripple G on it -/
noncomputable def stir {k : ℕ} (F : World k) (a : ℝ → ℝ) (G : Ripple k) (r : ℝ) : World k where
  g e := F.g e + r • bend a G.A G.B G.C e
  y e := F.y e + r * G.y e
  nu e := F.nu e + r * G.nu e
  kap e := F.kap e + r * G.kap e
  mu e := F.mu e + r * G.mu e
  P e := F.P e + r • G.P e
  Q e := F.Q e + r • G.Q e
  Z e := F.Z e + r • G.Z e
  Xi e := F.Xi e + r • G.Xi e
  v j e := F.v j e + r • G.v j e

/-- S r s: the change of the action when the world with the ripple of height r is changed by s times something. Its slope in s is zero at r = 0 and stays zero to first order in r -/
def First (S : ℝ → ℝ → ℝ) : Prop := ∃ d : ℝ → ℝ, (∀ᶠ r in 𝓝 0, HasDerivAt (S r) (d r) 0) ∧ d 0 = 0 ∧ HasDerivAt d 0 0

/-- G is a small ripple the action allows: to first order in its height the action stays stationary under every change of every field, at any place and any time in T -/
structure Rides {k : ℕ} (w : Law) (K : Fin k → Kind) (T : Set ℝ) (F : World k) (a : ℝ → ℝ) (G : Ripple k) : Prop where
  metric : ∀ H : Event → Tab, (∀ e, (H e).IsSymm) → (∀ i j, Bump T fun e => H e i j) →
    First fun r s => change w K (stir F a G r) { stir F a G r with g := fun e => (stir F a G r).g e + s • H e }
  y : ∀ f : Event → ℝ, Bump T f → First fun r s => change w K (stir F a G r) { stir F a G r with y := fun e => (stir F a G r).y e + s * f e }
  nu : ∀ f : Event → ℝ, Bump T f → First fun r s => change w K (stir F a G r) { stir F a G r with nu := fun e => (stir F a G r).nu e + s * f e }
  kap : ∀ f : Event → ℝ, Bump T f → First fun r s => change w K (stir F a G r) { stir F a G r with kap := fun e => (stir F a G r).kap e + s * f e }
  mu : ∀ f : Event → ℝ, Bump T f → First fun r s => change w K (stir F a G r) { stir F a G r with mu := fun e => (stir F a G r).mu e + s * f e }
  P : ∀ V : Event → Space, Bump T V → First fun r s => change w K (stir F a G r) { stir F a G r with P := fun e => (stir F a G r).P e + s • V e }
  Q : ∀ V : Event → Space, Bump T V → First fun r s => change w K (stir F a G r) { stir F a G r with Q := fun e => (stir F a G r).Q e + s • V e }
  Z : ∀ V : Event → Space, Bump T V → First fun r s => change w K (stir F a G r) { stir F a G r with Z := fun e => (stir F a G r).Z e + s • V e }
  Xi : ∀ V : Event → Space, Bump T V → First fun r s => change w K (stir F a G r) { stir F a G r with Xi := fun e => (stir F a G r).Xi e + s • V e }
  v : ∀ (j : Fin k) (V : Event → Space), Bump T V →
    First fun r s => change w K (stir F a G r) { stir F a G r with v := Function.update (stir F a G r).v j fun e => (stir F a G r).v j e + s • V e }

/-- smooth at the times T; and no bit is thrown arbitrarily far -/
structure Smooth {k : ℕ} (T : Set ℝ) (G : Ripple k) : Prop where
  A : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ G.A e
  B : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ G.B e
  C : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ G.C e
  y : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ G.y e
  nu : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ G.nu e
  kap : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ G.kap e
  mu : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ G.mu e
  P : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ G.P e
  Q : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ G.Q e
  Z : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ G.Z e
  Xi : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ G.Xi e
  v : ∀ j e, e 0 ∈ T → ContDiffAt ℝ ∞ (G.v j) e
  bound : ∀ I ⊆ T, IsCompact I → ∃ L : ℝ, ∀ j e, e 0 ∈ I → ‖G.v j e‖ ≤ L

/-! ## B. The equations of small ripples -/

/-- H = a'/a -/
noncomputable def hub (a : ℝ → ℝ) (t : ℝ) : ℝ := deriv a t / a t
/-- slopes twice in space, summed -/
noncomputable def lap (F : Event → ℝ) (e : Event) : ℝ := ∑ i : Fin 3, D i.succ (D i.succ F) e
noncomputable def div (V : Event → Space) (e : Event) : ℝ := ∑ i : Fin 3, D i.succ (fun z => V z i) e
/-- the ripple of the clock's theta that a flow of matter must feed -/
noncomputable def turn {k : ℕ} (lam : ℝ) (a : ℝ → ℝ) (G : Ripple k) (e : Event) : ℝ :=
  (2 + 3 * lam) * (D 0 G.C e - hub a (e 0) * G.A e) - lam * lap G.B e / a (e 0) ^ 2
/-- the difference of the two potentials of gravity -/
noncomputable def slip {k : ℕ} (a : ℝ → ℝ) (G : Ripple k) (e : Event) : ℝ := G.A e + G.C e + D 0 G.B e + hub a (e 0) * G.B e

/-- the equations, at every place and every time in T -/
structure Obeys {k : ℕ} (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k) : Prop where
  clock : ∀ e, e 0 ∈ T → (1 + 3 * w.lam / 2) * hub a (e 0) * (3 * (D 0 G.C e - hub a (e 0) * G.A e) - lap G.B e / a (e 0) ^ 2) - lap G.C e / a (e 0) ^ 2
    = -(4 * Real.pi * w.c.G * (∑ j, M j * (div (G.v j) e + 3 * G.C e)) / a (e 0) ^ 3)
  shift : ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ (turn w.lam a G) e = 8 * Real.pi * w.c.G * (∑ j, M j * (D i.succ G.B e + a (e 0) ^ 2 * D 0 (fun z => G.v j z i) e)) / a (e 0) ^ 3
  shear : ∀ e, e 0 ∈ T → ∀ i j : Fin 3, D i.succ (D j.succ (slip a G)) e = if i = j then lap (slip a G) e / 3 else 0
  size : ∀ e, e 0 ∈ T → D 0 (turn w.lam a G) e + 3 * hub a (e 0) * turn w.lam a G e + 8 * Real.pi * w.c.G * ((∑ j, M j) / a (e 0) ^ 3 * G.A e + nu (e 0) * G.y e + mu (e 0) * G.kap e)
    = 2 / 3 * lap (slip a G) e / a (e 0) ^ 2
  bits : ∀ e, e 0 ∈ T → ∀ (j : Fin k) (i : Fin 3), D 0 (fun z => D i.succ G.B z + a (z 0) ^ 2 * D 0 (fun z => G.v j z i) z) e = -D i.succ G.A e
  no_push : ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ G.y e = 0 ∧ D i.succ G.kap e = 0
  even : ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ G.nu e = 0 ∧ D i.succ G.mu e = 0
  holds : ∀ e, e 0 ∈ T → G.y e = div G.Z e ∧ G.kap e = div G.Xi e
  flux : ∀ e, e 0 ∈ T → div G.P e = G.nu e + 3 * nu (e 0) * G.C e + (∑ j, m j * f j * div (G.v j) e) / a (e 0) ^ 3
  charge : ∀ e, e 0 ∈ T → div G.Q e = G.mu e + 3 * mu (e 0) * G.C e + (∑ j, m j * div (G.v j) e) / a (e 0) ^ 3

/-- R1. THE EQUATIONS OF SMALL RIPPLES, of any shape: on an expanding universe the action allows a ripple if and only if these equations hold. Nothing is pushed: the ripple's y and kap are the same everywhere,
    the flux only builds up below the threshold -/
def R1 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k), IsOpen T → (∀ t ∈ T, ContDiffAt ℝ ∞ a t) → (∀ t ∈ T, 0 < a t) → Continuous w.thr →
  (∀ j, 0 < M j) → Expands w M m f T (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu → Smooth T G →
  (Rides w (spread M m f) T (uniform k (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu) a G ↔ Obeys w M m f T a nu mu G)

/-! ## C. Waves -/

/-- q x -/
noncomputable def phase (q : Space) (e : Event) : ℝ := ∑ i : Fin 3, q i * e i.succ

/-- G is a wave cos(q x). h j: its height in kind j, the fraction by which matter per coordinate volume is up at the crest (-div v = h cos) -/
structure Wave {k : ℕ} (T : Set ℝ) (q : Space) (al be ga : ℝ → ℝ) (h : Fin k → ℝ → ℝ) (G : Ripple k) : Prop where
  A : ∀ e, e 0 ∈ T → G.A e = al (e 0) * Real.cos (phase q e)
  B : ∀ e, e 0 ∈ T → G.B e = be (e 0) * Real.cos (phase q e)
  C : ∀ e, e 0 ∈ T → G.C e = ga (e 0) * Real.cos (phase q e)
  v : ∀ j e, e 0 ∈ T → G.v j e = -(h j (e 0) * Real.sin (phase q e) / ‖q‖ ^ 2) • q

/-- mean height of all matter, each kind by its rest mass -/
noncomputable def mean {k : ℕ} (M : Fin k → ℝ) (h : Fin k → ℝ → ℝ) (t : ℝ) : ℝ := (∑ j, M j * h j t) / ∑ j, M j
/-- 12 pi G rho a^2/q^2: small for a wave much shorter than the horizon -/
noncomputable def wide (G A : ℝ) (q : Space) (a : ℝ → ℝ) (t : ℝ) : ℝ := 12 * Real.pi * G * (A / a t ^ 3) * a t ^ 2 / ‖q‖ ^ 2
/-- the density ripple that pulls: the height, less what the slower clock and the stretched space take away -/
noncomputable def pull (G A : ℝ) (q : Space) (a h : ℝ → ℝ) (t : ℝ) : ℝ := (h t - 3 * hub a t * a t ^ 2 * deriv h t / ‖q‖ ^ 2) / (1 + wide G A q a t)
/-- the law of growth for a wave of any length. lam stands in it only through the size a -/
def Grows (G A : ℝ) (q : Space) (T : Set ℝ) (a h : ℝ → ℝ) : Prop :=
  ∀ t ∈ T, deriv (deriv h) t + 2 * hub a t * deriv h t = 4 * Real.pi * G * (A / a t ^ 3) * pull G A q a h t

/-- R2. WHAT A WAVE DOES. One potential for matter and light; it obeys Poisson's equation with the full G, whatever lam is; every kind of cold matter, whatever its charge and state, grows alike;
    and their mean obeys the law of growth -/
def R2 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k) (q : Space) (al be ga : ℝ → ℝ) (h : Fin k → ℝ → ℝ),
  IsOpen T → (∀ t ∈ T, ContDiffAt ℝ ∞ a t) → (∀ t ∈ T, 0 < a t) → Continuous w.thr → 0 < k → (∀ j, 0 < M j) → Expands w M m f T (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu → Smooth T G → q ≠ 0 →
  Wave T q al be ga h G → Rides w (spread M m f) T (uniform k (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu) a G →
  (∀ t ∈ T, al t + deriv be t = -(ga t + hub a t * be t)) ∧
  (∀ t ∈ T, -(‖q‖ ^ 2 * (al t + deriv be t)) = 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * a t ^ 2 * pull w.c.G (∑ j, M j) q a (mean M h) t) ∧
  (∀ j, ∀ t ∈ T, deriv (deriv (h j)) t + 2 * hub a t * deriv (h j) t = 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * pull w.c.G (∑ j, M j) q a (mean M h) t) ∧
  Grows w.c.G (∑ j, M j) q T a (mean M h)

/-- R3. SUCH WAVES EXIST, for every start: at any time t0, whatever heights and speeds each kind is given, the action allows a wave with that start, for some time before and after -/
def R3 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (q : Space) (h0 h1 : Fin k → ℝ) (t0 : ℝ),
  IsOpen T → (∀ t ∈ T, ContDiffAt ℝ ∞ a t) → (∀ t ∈ T, 0 < a t) → Continuous w.thr → 0 < k → (∀ j, 0 < M j) → Expands w M m f T (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu → q ≠ 0 → t0 ∈ T →
  ∃ r > 0, Ioo (t0 - r) (t0 + r) ⊆ T ∧ ∃ (G : Ripple k) (al be ga : ℝ → ℝ) (h : Fin k → ℝ → ℝ), Smooth (Ioo (t0 - r) (t0 + r)) G ∧ Wave (Ioo (t0 - r) (t0 + r)) q al be ga h G ∧
    Rides w (spread M m f) (Ioo (t0 - r) (t0 + r)) (uniform k (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu) a G ∧ ∀ j, h j t0 = h0 j ∧ deriv (h j) t0 = h1 j

/-- R4. Without lam this is the textbook law, for waves of every length: d'' + 2H d' = 4 pi G rho d for the density ripple d that pulls -/
def R4 : Prop := ∀ (w : Law) (k : ℕ) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu h : ℝ → ℝ) (q : Space), w.lam = 0 → IsOpen T → (∀ t ∈ T, ContDiffAt ℝ ∞ a t) → (∀ t ∈ T, 0 < a t) →
  Expands w M m f T (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu → 0 < ∑ j, M j → q ≠ 0 → (∀ t ∈ T, ContDiffAt ℝ ∞ h t) → Grows w.c.G (∑ j, M j) q T a h →
  let d := pull w.c.G (∑ j, M j) q a h
  ∀ t ∈ T, deriv (deriv d) t + 2 * hub a t * deriv d t = 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * d t

/-! ## D. Against ordinary cold matter -/

/-- growth per fold of size -/
noncomputable def pitch (a h : ℝ → ℝ) (t : ℝ) : ℝ := deriv h t / (hub a t * h t)

/-- two universes of the same matter and Lambda, one with lam = 0 (ordinary cold matter), one with lam, and in each a growing wave of the same length; both start at the same size.
    The start: ordinary matter's wave grows at least as the growing wave of the matter age does; the other's pitch is not below it and at most 9 lam/10 above -/
structure Pair (w : Law) (A : ℝ) (q : Space) (T T' : Set ℝ) (a a' h h' : ℝ → ℝ) (t0 t0' : ℝ) : Prop where
  open_T : ∃ b c, T = Ioo b c
  open_T' : ∃ b c, T' = Ioo b c
  fine : Fine T (fun _ => 1) a
  fine' : Fine T' (fun _ => 1) a'
  up : ∀ t ∈ T, 0 < deriv a t
  up' : ∀ t ∈ T', 0 < deriv a' t
  first : ∀ t ∈ T, hub a t ^ 2 = (8 * Real.pi * w.c.G * (A / a t ^ 3) + w.Lam) / 3
  first' : ∀ t ∈ T', (1 + 3 * w.lam / 2) * hub a' t ^ 2 = (8 * Real.pi * w.c.G * (A / a' t ^ 3) + w.Lam) / 3
  smooth : ∀ t ∈ T, ContDiffAt ℝ 2 h t
  smooth' : ∀ t ∈ T', ContDiffAt ℝ 2 h' t
  grows : Grows w.c.G A q T a h
  grows' : Grows w.c.G A q T' a' h'
  mem : t0 ∈ T
  mem' : t0' ∈ T'
  same : a t0 = a' t0'
  pos : 0 < h t0
  pos' : 0 < h' t0'
  start : 1 ≤ (1 + 5 / 3 * wide w.c.G A q a t0) * pitch a h t0
  low : pitch a h t0 ≤ pitch a' h' t0'
  high : pitch a' h' t0' ≤ pitch a h t0 + 9 * w.lam / 10

/-- R5. ALMOST AS ORDINARY COLD MATTER. Whenever the two universes have the same size, ripples have grown at least as much as those of ordinary cold matter, and at most by the factor (size over size at the start)^(9 lam/10) more.
    For waves of every length, through the matter age and Lambda's -/
def R5 : Prop := ∀ (w : Law) (A : ℝ) (q : Space) (T T' : Set ℝ) (a a' h h' : ℝ → ℝ) (t0 t0' : ℝ), 0 ≤ w.lam → 0 < w.Lam → 0 < A → q ≠ 0 → Pair w A q T T' a a' h h' t0 t0' →
  ∀ t ∈ T, ∀ t' ∈ T', t0 ≤ t → a t = a' t' → h t / h t0 ≤ h' t' / h' t0' ∧ h' t' / h' t0' ≤ h t / h t0 * (a t / a t0) ^ (9 * w.lam / 10)

/-- R6. RFM3's number: with lam = 0.001, from a 1091st of the size on (recombination to today), the difference is less than 1 per cent. And the starts RFM3 used, the growing powers of the matter age
    for short waves, 1 and (sqrt(25 + 36 lam) - 1)/4, are within the band that R5 allows -/
def R6 : Prop :=
  (∀ (w : Law) (A : ℝ) (q : Space) (T T' : Set ℝ) (a a' h h' : ℝ → ℝ) (t0 t0' : ℝ), w.lam = 1 / 1000 → 0 < w.Lam → 0 < A → q ≠ 0 → Pair w A q T T' a a' h h' t0 t0' →
    ∀ t ∈ T, ∀ t' ∈ T', t0 ≤ t → a t = a' t' → a t ≤ 1091 * a t0 → |(h' t' / h' t0') / (h t / h t0) - 1| < 1 / 100) ∧
  ∀ lam : ℝ, 0 ≤ lam → let p := (√(25 + 36 * lam) - 1) / 4
    p ^ 2 + p / 2 = 3 / 2 * (1 + 3 * lam / 2) ∧ 1 ≤ p ∧ p ≤ 1 + 9 * lam / 10

end LCC4
