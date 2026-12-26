import LCC6_Statement
import LCC11_Statement
/-! LCC12, frozen statements: the action on record since 2026-12-26 (STA1's push with OWH13's even clock), taken as it stands: a body at rest, the law of galaxies, the expanding universe, its small ripples of every length, gravity waves.
Nothing is proved here: every `def E... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
c = 1, signs (- + + +), time is the clock's time: t = e 0. The action is LCC11's `dens`; that it is the record's N sqrt(h) (R3 + k_ij k^ij - k^2) is what LCC11's S1 says (another lane; S1 was frozen but not yet proved when this file was frozen). It does not read w.lam, that number is gone; w.lam = 0 is asked for only so that the definitions of LCC3 to LCC6 can be used as they are.
The helper is told as l^m = sqrt(h) Lam^m, as in LCC11; only its spreading stands in the action. "Small": to first order in the ripple's height.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC12
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6

/-! ## A. A body at rest, at any strength of gravity -/

/-- how much a vector field at rest spreads: its slopes, summed -/
noncomputable def vent (l : Space → Space) (x : Space) : ℝ := ∑ i : Fin 3, fderiv ℝ (fun z => l z i) x (EuclideanSpace.single i 1)
/-- what the even clock adds, for fields at rest: 4 theta s - 6 s^2, s = D_m Lam^m / N (LCC11's `lift`) -/
noncomputable def aid (G : ℝ) (h : Space → Tab) (l : Space → Space) (x : Space) : ℝ :=
  vol (h x) * (4 * Theta (h x) (still h x) * (vent l x / (LCC11.root (h x) * lapse (h x))) - 6 * (vent l x / (LCC11.root (h x) * lapse (h x))) ^ 2) / (16 * Real.pi * G)
/-- the action on record per volume and time, fields at rest: LCC8's with lam = 0, and the helper's part -/
noncomputable def act (c : Par) (n : LCC2.Num) (mu : ℝ) (rb rc u : Space → ℝ) (l : Space → Space) (F : Fields) (x : Space) : ℝ :=
  LCC8.act c { n with lam := 0 } mu rb rc u F x + aid c.G F.h l x

/-- E1. ONE ACTION: for fields at rest, the helper too, the action on record is `act` -/
def E1 : Prop := ∀ (w : Law) (n : LCC2.Num) (m : ℝ) (rb rc u : Space → ℝ) (l : Space → Space) (F : Fields) (e : Event), w.Lam = n.Lam →
  (∀ a b, ContDiffAt ℝ 1 (fun x => F.h x a b) (place e)) → DifferentiableAt ℝ F.y (place e) → DifferentiableAt ℝ l (place e) → (∀ x, (F.h x).det < 0) → (∀ x, (F.h x)⁻¹ 0 0 < 0) →
  LCC11.dens w ![⟨rb, fun _ => 0, 0⟩, ⟨fun x => rc x * (1 + u x), rc, 1⟩] (LCC9.rest F n m) (fun e => l (place e)) e = act (w.par m) n m rb rc u l F (place e)

/-- E2. AT REST, WITHOUT SHIFT, THE HELPER DOES NOTHING. (a) A helper that spreads nowhere adds nothing to the action, in any metric: what is left is LCC8's action with lam = 0. (b) Where the clock is at rest with the body (no shift), the action does not change to first order when
    the helper is varied if and only if the helper spreads nowhere. (With a shift theta is not zero in general, and the helper's own equation then asks it to spread as theta does; E3 to E5 hold all the same.) Asked for: the helper is bounded, which is how "it has no even part" is read here, and the volume per coordinate volume stays above some number -/
def E2 : Prop :=
  (∀ (c : Par) (n : LCC2.Num) (mu : ℝ) (rb rc u : Space → ℝ) (l : Space → Space), (∀ x, vent l x = 0) → act c n mu rb rc u l = LCC8.act c { n with lam := 0 } mu rb rc u) ∧
  ∀ (c : Par) (n : LCC2.Num) (mu : ℝ) (rb rc u : Space → ℝ) (l : Space → Space) (F : Fields), (∀ x, (F.h x).IsSymm) → (∀ a b, ContDiff ℝ 1 fun x => F.h x a b) → (∀ x, (F.h x).det < 0) → (∀ x, (F.h x)⁻¹ 0 0 < 0) →
    (∀ x, ∀ i : Fin 3, F.h x 0 i.succ = 0) → (∃ v : ℝ, 0 < v ∧ ∀ x, v ≤ vol (F.h x)) → ContDiff ℝ 2 l → (∃ B : ℝ, ∀ x, ‖l x‖ ≤ B) →
    ((∀ V : Space → Space, Par.Test V → HasDerivAt (fun t : ℝ => ∫ x, (act c n mu rb rc u (fun x => l x + t • V x) F x - act c n mu rb rc u l F x)) 0 0) ↔ ∀ x, vent l x = 0)

/-- E3. EXACT AT ANY STRENGTH OF GRAVITY, whatever the helper is: the flux starts on calm charge and on nothing else (LCC8's V7), and push and pull balance exactly (V8) -/
def E3 : Prop := ∀ (mu : ℝ) (l : Space → Space), LCC8.Gauss (fun c n rb rc u => act c n mu rb rc u l) ∧ LCC8.Balance fun c n rb rc u => act c n mu rb rc u l

/-! ### The slow limit, and the law of galaxies -/

/-- s = 1/c^2: the same numbers, given in everyday units, as they enter where c = 1 (as in LCC2 and LCC8); the helper is as small as the bending -/
noncomputable def actAt (c : Par) (n : LCC2.Num) (mu : ℝ) (rb rc u : Space → ℝ) (s : ℝ) (hs : 0 < s) (l : Space → Space) (F : Fields) : Space → ℝ :=
  act (LCC2.far c s hs) (n.far s) (s * mu) (fun x => s * rb x) (fun x => s * rc x) (fun x => s * u x) (fun x => s • l x) (F.far s)
/-- the change of the action from the fields F and the helper l to F' and l', times c^4, comes to v as c grows without bound -/
def Comes (c : Par) (n : LCC2.Num) (mu : ℝ) (rb rc u : Space → ℝ) (l : Space → Space) (F : Fields) (l' : Space → Space) (F' : Fields) (v : ℝ) : Prop :=
  ∀ err : ℝ, 0 < err → ∃ del : ℝ, 0 < del ∧ ∀ (s : ℝ) (hs : 0 < s), s < del →
    abs ((∫ x, (actAt c n mu rb rc u s hs l' F' x - actAt c n mu rb rc u s hs l F x)) / s ^ 2 - v) < err
/-- the helper's part of the slow action, h the bending -/
noncomputable def slowAid (G : ℝ) (h : Space → Tab) (l : Space → Space) (x : Space) : ℝ := (4 * Theta eta (still h x) * vent l x - 6 * vent l x ^ 2) / (16 * Real.pi * G)
/-- a helper with bounded slopes -/
def Soft (l : Space → Space) : Prop := ∀ i : Fin 3, ∃ K, LipschitzWith K fun x => l x i

/-- E4. The slow limit of the action on record is LCC2's slow action with lam = 0 and the helper's part, for any two sets of fields that agree outside a ball. All ten parts of the metric are free -/
def E4 : Prop := ∀ (c : Par) (n : LCC2.Num) (mu : ℝ) (rb rc u : Space → ℝ), LocallyIntegrable rb → LocallyIntegrable rc → LocallyIntegrable (fun x => rc x * u x) →
  ∀ (F F' : Fields) (l l' : Space → Space), LCC2.Fair F → LCC2.Fair F' → Soft l → Soft l' →
  ∀ R : ℝ, (∀ x, R < ‖x‖ → F'.h x = F.h x ∧ F'.y x = F.y x ∧ F'.P x = F.P x ∧ F'.X x = x ∧ F.X x = x ∧ l' x = l x) →
    Comes c n mu rb rc u l F l' F' (slowChange c { n with lam := 0 } rb rc F F' + ∫ x, (slowAid c.G F'.h l' x - slowAid c.G F.h l x))

/-- along the fields T t and the helpers S t, which start at F and l, the change of the action has a slow limit for every t, and that does not change to first order -/
def Settles (c : Par) (n : LCC2.Num) (mu : ℝ) (rb rc u : Space → ℝ) (l : Space → Space) (F : Fields) (S : ℝ → Space → Space) (T : ℝ → Fields) : Prop :=
  ∃ v : ℝ → ℝ, (∀ t, Comes c n mu rb rc u l F (S t) (T t) (v t)) ∧ HasDerivAt v 0 0

/-- a body at rest in the slow limit of the action on record: any part of the metric, the potential of the push, the flux, the place of the calm charge, or the helper may be varied. The slow action is not named here -/
structure AtRest (c : Par) (n : LCC2.Num) (mu : ℝ) (rb rc u : Space → ℝ) (l : Space → Space) (h : Space → Tab) (y : Space → ℝ) (P : Space → Space) : Prop where
  vary_metric : ∀ H : Space → Tab, (∀ x, (H x).IsSymm) → (∀ a b, Par.Test fun x => H x a b) → Settles c n mu rb rc u l ⟨h, y, P, id⟩ (fun _ => l) fun t => ⟨fun x => h x + t • H x, y, P, id⟩
  vary_potential : ∀ f : Space → ℝ, Par.Test f → Settles c n mu rb rc u l ⟨h, y, P, id⟩ (fun _ => l) fun t => ⟨h, fun x => y x + t * f x, P, id⟩
  vary_flux : ∀ Q : Space → Space, Par.Test Q → Settles c n mu rb rc u l ⟨h, y, P, id⟩ (fun _ => l) fun t => ⟨h, y, fun x => P x + t • Q x, id⟩
  vary_place : ∀ v : Space → Space, Par.Test v → Settles c n mu rb rc u l ⟨h, y, P, id⟩ (fun _ => l) fun t => ⟨h, y, P, fun x => x + t • v x⟩
  vary_helper : ∀ V : Space → Space, Par.Test V → Settles c n mu rb rc u l ⟨h, y, P, id⟩ (fun t x => l x + t • V x) fun _ => ⟨h, y, P, id⟩

/-- E5. THE LAW OF GALAXIES from the action on record, whatever the helper is, as long as its slopes are bounded: for an isolated body (Lambda = 0, nu = 0) of any shape with bounded pull, push and flux, at rest in the action's slow limit, eps included, with no form of the metric assumed,
    ordinary matter alone is the source of mu(g/a0) g wherever calm charge rests in a pull of at least the edge -/
def E5 : Prop := ∀ (c : Par) (kap mu : ℝ) (rb rc u : Space → ℝ) (l : Space → Space) (h : Space → Tab) (y : Space → ℝ) (P : Space → Space), c.D0 < 1 →
  (∀ x, (h x).IsSymm) → (∀ a b, ∃ K, LipschitzWith K fun x => h x a b) → Par.Class rb rc (fun x => pot (h x)) y P → LocallyIntegrable (fun x => rc x * u x) → Soft l →
  AtRest c ⟨0, 0, 0, kap⟩ mu rb rc u l h y P →
  ∀ U : Set Space, IsOpen U → (∀ᵐ x, x ∈ U → rc x ≠ 0 ∧ c.edge ≤ ‖gradient (fun z => pot (h z)) x‖) → ∀ f : Space → ℝ, Par.Test f → tsupport f ⊆ U →
    ∫ x, ⟪c.mu (‖gradient (fun z => pot (h z)) x‖ / c.a0) • gradient (fun z => pot (h z)) x, gradient f x⟫ = -(4 * Real.pi * c.G) * ∫ x, rb x * f x

/-- E6. E5 is not empty, and the helper is zero there. (a) Every solution of LCC1 is a body at rest in the slow limit of the action on record, with helper zero and one potential for matter and light.
    (b) For every pull g at or above the edge with eps (a0 + g) < g there is one, with calm charge and ordinary matter everywhere but at its centre -/
def E6 : Prop :=
  (∀ (c : Par) (kap mu : ℝ) (rb rc u phi y : Space → ℝ) (P : Space → Space), Par.Class rb rc phi y P → LocallyIntegrable (fun x => rc x * u x) → c.Stationary rb rc phi y P →
    AtRest c ⟨0, 0, 0, kap⟩ mu rb rc u (fun _ => 0) (fun x => (-2 * phi x) • (1 : Tab)) y P) ∧
  ∀ (c : Par) (kap mu u g : ℝ), c.D0 < 1 → c.edge ≤ g → c.eps * (c.a0 + g) < g → ∃ (rb rc phi y : Space → ℝ) (P : Space → Space),
    Par.Class rb rc phi y P ∧ AtRest c ⟨0, 0, 0, kap⟩ mu rb rc (fun _ => u) (fun _ => 0) (fun x => (-2 * phi x) • (1 : Tab)) y P ∧ ∀ x, x ≠ 0 → 0 < rb x ∧ 0 < rc x ∧ ‖gradient phi x‖ = g

/-! ## B. The expanding universe -/

/-- the change of the action from the fields F and the helper L to F' and L' -/
noncomputable def change {k : ℕ} (w : Law) (K : Fin k → Kind) (F : World k) (L : Event → Space) (F' : World k) (L' : Event → Space) : ℝ := ∫ e, (LCC11.dens w K F' L' e - LCC11.dens w K F L e)

/-- the action does not change to first order when any one field, or the helper, is changed, at any place and any time in T. All ten parts of the metric are free -/
structure Steady {k : ℕ} (w : Law) (K : Fin k → Kind) (T : Set ℝ) (F : World k) (L : Event → Space) : Prop where
  metric : ∀ H : Event → Tab, (∀ e, (H e).IsSymm) → (∀ a b, Bump T fun e => H e a b) → HasDerivAt (fun s : ℝ => change w K F L { F with g := fun e => F.g e + s • H e } L) 0 0
  y : ∀ f : Event → ℝ, Bump T f → HasDerivAt (fun s : ℝ => change w K F L { F with y := fun e => F.y e + s * f e } L) 0 0
  nu : ∀ f : Event → ℝ, Bump T f → HasDerivAt (fun s : ℝ => change w K F L { F with nu := fun e => F.nu e + s * f e } L) 0 0
  kap : ∀ f : Event → ℝ, Bump T f → HasDerivAt (fun s : ℝ => change w K F L { F with kap := fun e => F.kap e + s * f e } L) 0 0
  mu : ∀ f : Event → ℝ, Bump T f → HasDerivAt (fun s : ℝ => change w K F L { F with mu := fun e => F.mu e + s * f e } L) 0 0
  P : ∀ V : Event → Space, Bump T V → HasDerivAt (fun s : ℝ => change w K F L { F with P := fun e => F.P e + s • V e } L) 0 0
  Q : ∀ V : Event → Space, Bump T V → HasDerivAt (fun s : ℝ => change w K F L { F with Q := fun e => F.Q e + s • V e } L) 0 0
  Z : ∀ V : Event → Space, Bump T V → HasDerivAt (fun s : ℝ => change w K F L { F with Z := fun e => F.Z e + s • V e } L) 0 0
  Xi : ∀ V : Event → Space, Bump T V → HasDerivAt (fun s : ℝ => change w K F L { F with Xi := fun e => F.Xi e + s • V e } L) 0 0
  v : ∀ (j : Fin k) (V : Event → Space), Bump T V → HasDerivAt (fun s : ℝ => change w K F L { F with v := Function.update F.v j fun e => F.v j e + s • V e } L) 0 0
  helper : ∀ V : Event → Space, Bump T V → HasDerivAt (fun s : ℝ => change w K F L F fun e => L e + s • V e) 0 0

/-- what the helper may be at the times T: smooth, and bounded on every slice. A bounded helper spreads by nothing on the mean of ever larger balls: it has no even part -/
structure Held (T : Set ℝ) (L : Event → Space) : Prop where
  smooth : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ L e
  bound : ∀ t ∈ T, ∃ B : ℝ, ∀ e, e 0 = t → ‖L e‖ ≤ B

/-- E7. THE EXPANSION. In uniform space, with any such helper, the action on record is stationary under every change of every field if and only if the helper spreads nowhere, there is no push, nu and mu thin as 1/a^3, and the size obeys the two equations
    of cold matter and Lambda as in any textbook: at lam = 0 LCC3's `Expands` says H^2 = (8 pi G rho + Lambda)/3 and dH/dt = -4 pi G rho -/
def E7 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (N a y nu kap mu : ℝ → ℝ) (L : Event → Space), w.lam = 0 → IsOpen T → Fine T N a →
  ContinuousOn y T → ContinuousOn nu T → ContinuousOn kap T → ContinuousOn mu T → Held T L →
  (Steady w (spread M m f) T (uniform k N a y nu kap mu) L ↔ Expands w M m f T N a y nu kap mu ∧ ∀ e, e 0 ∈ T → div L e = 0)

/-- E8. THE HISTORY. (a) The size of LCC3's universe is the textbook's. (b) That universe exists, from the start on, with helper zero: the whole action is stationary there. (c) It is the only one: every uniform universe that grows is this one, counted from its own start, and its helper spreads nowhere -/
def E8 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ), w.lam = 0 → 0 < w.Lam → 0 < ∑ j, M j →
  (∀ A t : ℝ, size w A t = (8 * Real.pi * w.c.G * A / w.Lam) ^ (1 / 3 : ℝ) * Real.sinh (3 / 2 * √(w.Lam / 3) * t) ^ (2 / 3 : ℝ)) ∧
  Steady w (spread M m f) (Ioi 0) (uniform k (fun _ => 1) (size w (∑ j, M j)) (fun _ => 0) (fun t => (∑ j, m j * f j) / size w (∑ j, M j) t ^ 3) (fun _ => 0) fun t => (∑ j, m j) / size w (∑ j, M j) t ^ 3) (fun _ => 0) ∧
  ∀ (t0 t1 : ℝ) (a y nu kap mu : ℝ → ℝ) (L : Event → Space), t0 < t1 → Fine (Ioo t0 t1) (fun _ => 1) a →
    ContinuousOn y (Ioo t0 t1) → ContinuousOn nu (Ioo t0 t1) → ContinuousOn kap (Ioo t0 t1) → ContinuousOn mu (Ioo t0 t1) → (∀ t ∈ Ioo t0 t1, 0 < deriv a t) → Held (Ioo t0 t1) L →
    Steady w (spread M m f) (Ioo t0 t1) (uniform k (fun _ => 1) a y nu kap mu) L → (∃ b ≤ t0, ∀ t ∈ Ioo t0 t1, a t = size w (∑ j, M j) (t - b)) ∧ ∀ e, e 0 ∈ Ioo t0 t1 → div L e = 0

/-! ## C. Small ripples of the expanding universe, of every shape and length -/

/-- LCC5's `Allows` for the action on record: to first order in r the action stays stationary under every change of every field and of the helper, at any place and any time in T. F r, L r: the world and the helper with a ripple of height r -/
structure Allows {k : ℕ} (w : Law) (K : Fin k → Kind) (T : Set ℝ) (F : ℝ → World k) (L : ℝ → Event → Space) : Prop where
  metric : ∀ H : Event → Tab, (∀ e, (H e).IsSymm) → (∀ i j, Bump T fun e => H e i j) → First fun r s => change w K (F r) (L r) { F r with g := fun e => (F r).g e + s • H e } (L r)
  y : ∀ f : Event → ℝ, Bump T f → First fun r s => change w K (F r) (L r) { F r with y := fun e => (F r).y e + s * f e } (L r)
  nu : ∀ f : Event → ℝ, Bump T f → First fun r s => change w K (F r) (L r) { F r with nu := fun e => (F r).nu e + s * f e } (L r)
  kap : ∀ f : Event → ℝ, Bump T f → First fun r s => change w K (F r) (L r) { F r with kap := fun e => (F r).kap e + s * f e } (L r)
  mu : ∀ f : Event → ℝ, Bump T f → First fun r s => change w K (F r) (L r) { F r with mu := fun e => (F r).mu e + s * f e } (L r)
  P : ∀ V : Event → Space, Bump T V → First fun r s => change w K (F r) (L r) { F r with P := fun e => (F r).P e + s • V e } (L r)
  Q : ∀ V : Event → Space, Bump T V → First fun r s => change w K (F r) (L r) { F r with Q := fun e => (F r).Q e + s • V e } (L r)
  Z : ∀ V : Event → Space, Bump T V → First fun r s => change w K (F r) (L r) { F r with Z := fun e => (F r).Z e + s • V e } (L r)
  Xi : ∀ V : Event → Space, Bump T V → First fun r s => change w K (F r) (L r) { F r with Xi := fun e => (F r).Xi e + s • V e } (L r)
  v : ∀ (j : Fin k) (V : Event → Space), Bump T V → First fun r s => change w K (F r) (L r) { F r with v := Function.update (F r).v j fun e => (F r).v j e + s • V e } (L r)
  helper : ∀ V : Event → Space, Bump T V → First fun r s => change w K (F r) (L r) (F r) fun e => L r e + s • V e

section
variable {k : ℕ}
/-- the ripple of theta, how fast the slices expand -/
noncomputable def gain (a : ℝ → ℝ) (R : Small k) (e : Event) : ℝ := 3 * (D 0 (swell a R) e - hub a (e 0) * tick R e) - dive (drag R) e / a (e 0) ^ 2
/-- the ripple of the helper's spreading, D_m Lam^m / N -/
noncomputable def puff (a : ℝ → ℝ) (l : Event → Space) (e : Event) : ℝ := div l e / a (e 0) ^ 3
/-- what a flow of matter must feed -/
noncomputable def feed (a : ℝ → ℝ) (R : Small k) (l : Event → Space) (e : Event) : ℝ := 2 * (D 0 (swell a R) e - hub a (e 0) * tick R e - puff a l e)
/-- what the size of space asks -/
noncomputable def ask (w : Law) (M : Fin k → ℝ) (a nu mu : ℝ → ℝ) (R : Small k) (l : Event → Space) (e : Event) : ℝ :=
  D 0 (feed a R l) e + 3 * hub a (e 0) * feed a R l e + 8 * Real.pi * w.c.G * ((∑ j, M j) / a (e 0) ^ 3 * tick R e + nu (e 0) * R.y e + mu (e 0) * R.kap e)
end

/-- the equations, at every place and every time in T. l: the ripple of the helper -/
structure Follows {k : ℕ} (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (R : Small k) (l : Event → Space) : Prop where
  level : ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ (fun z => gain a R z - 3 * puff a l z) e = 0
  clock : ∀ e, e 0 ∈ T → hub a (e 0) * (gain a R e - 3 * puff a l e) - lap (swell a R) e / a (e 0) ^ 2 + dive (comb a R) e / (4 * a (e 0) ^ 2)
    = -(4 * Real.pi * w.c.G * (∑ j, M j * (div (R.v j) e + 3 * swell a R e)) / a (e 0) ^ 3)
  shift : ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ (feed a R l) e + (lap (drag R i) e - D i.succ (dive (drag R)) e) / (2 * a (e 0) ^ 2) - D 0 (comb a R i) e / 2
    = 8 * Real.pi * w.c.G * (∑ j, M j * LCC6.flow a R j i e) / a (e 0) ^ 3
  space : ∀ e, e 0 ∈ T → ∀ i j : Fin 3, D i.succ (D j.succ fun z => tick R z + swell a R z) e + (D i.succ (haul a R j) e + D j.succ (haul a R i) e) / 2
      - a (e 0) ^ 2 * chime a (skew a R i j) e / 2 - (D i.succ (comb a R j) e + D j.succ (comb a R i) e) / 2
      + (if i = j then a (e 0) ^ 2 * ask w M a nu mu R l e - lap (fun z => tick R z + swell a R z) e - dive (haul a R) e + dive (comb a R) e / 2 else 0) = 0
  bits : ∀ e, e 0 ∈ T → ∀ (j : Fin k) (i : Fin 3), D 0 (LCC6.flow a R j i) e = -D i.succ (tick R) e
  no_push : ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ R.y e = 0 ∧ D i.succ R.kap e = 0
  even : ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ R.nu e = 0 ∧ D i.succ R.mu e = 0
  holds : ∀ e, e 0 ∈ T → R.y e = div R.Z e ∧ R.kap e = div R.Xi e
  flux : ∀ e, e 0 ∈ T → div R.P e = R.nu e + 3 * nu (e 0) * swell a R e + (∑ j, m j * f j * div (R.v j) e) / a (e 0) ^ 3
  charge : ∀ e, e 0 ∈ T → div R.Q e = R.mu e + 3 * mu (e 0) * swell a R e + (∑ j, m j * div (R.v j) e) / a (e 0) ^ 3

/-- E9. THE EQUATIONS OF EVERY SMALL RIPPLE, of any shape, in all fields and the helper at once: on an expanding universe the action on record allows it if and only if these equations hold. `level` is the helper's own: what is left of theta's ripple is the same all over a slice -/
def E9 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (R : Small k) (l : Event → Space), w.lam = 0 → Home w M m f T a nu mu → Kept T R → (∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l e) →
  (Allows w (spread M m f) T (lay (cosmos k a nu mu) R) (fun r e => r • l e) ↔ Follows w M m f T a nu mu R l)

/-- E10. THE HELPER DOES NOTHING IN A SMALL RIPPLE EITHER, and the ripples are those of ordinary gravity with cold matter (LCC5's `Allows` at lam = 0), told on slices that expand evenly: the action on record allows a ripple if and only if the action without clock allows it, theta's ripple is
    the same all over each slice, and the helper spreads nowhere. For any shape in a universe with matter, if the ripple of the helper and its spreading are bounded on every slice; and for a helper of one wave number in any universe -/
def E10 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (R : Small k) (l : Event → Space), w.lam = 0 → Home w M m f T a nu mu → Kept T R → (∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l e) →
  ((0 < k ∧ ∀ t ∈ T, ∃ B : ℝ, ∀ e, e 0 = t → ‖l e‖ ≤ B ∧ |div l e| ≤ B) ∨ ∃ q : Space, q ≠ 0 ∧ ∀ i : Fin 3, Beat q T fun e => l e i) →
  (Allows w (spread M m f) T (lay (cosmos k a nu mu) R) (fun r e => r • l e) ↔
    LCC5.Allows w (spread M m f) T (lay (cosmos k a nu mu) R) ∧ (∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ (gain a R) e = 0) ∧ ∀ e, e 0 ∈ T → div l e = 0)

/-- the ripple R with its times read otherwise: the time t is called t - ze. The metric changes by LCC6's `name`, places keep their names, matter stays where it was; P and Q take up what keeps nu and mu even. For a ze of the one wave number q -/
noncomputable def retell {k : ℕ} (a nu mu : ℝ → ℝ) (q : Space) (ze : Event → ℝ) (R : Small k) : Small k :=
  { R with
    h := fun e => R.h e + name a (fun _ => 0) ze e
    P := fun e => R.P e - (3 * nu (e 0) * hub a (e 0) / ‖q‖ ^ 2) • LCC9.grad ze e
    Q := fun e => R.Q e - (3 * mu (e 0) * hub a (e 0) / ‖q‖ ^ 2) • LCC9.grad ze e }

/-- E11. THE EVEN CLOCK TAKES NO RIPPLE AWAY (that it adds none is E10). Every ripple of one wave number that ordinary gravity with cold matter allows can be told on evenly expanding slices, and among the smooth readings of the clock with that wave number by exactly one: it is given by theta's ripple -/
def E11 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (q : Space) (R : Small k), w.lam = 0 → Home w M m f T a nu mu → q ≠ 0 → Kept T R → One q T R →
  LCC5.Allows w (spread M m f) T (lay (cosmos k a nu mu) R) →
  let z := fun e : Event => gain a R e / (‖q‖ ^ 2 / a (e 0) ^ 2 + 12 * Real.pi * w.c.G * (∑ j, M j) / a (e 0) ^ 3)
  (∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ z e) ∧ Beat q T z ∧ ∀ ze : Event → ℝ, (∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ ze e) → Beat q T ze →
    (Allows w (spread M m f) T (lay (cosmos k a nu mu) (retell a nu mu q ze R)) (fun _ _ => 0) ↔ ∀ e, e 0 ∈ T → ze e = z e)

/-! ## D. How matter gathers -/

/-- E12. (a) THE TEXTBOOK LAW OF GROWTH, for waves of every length: where the action on record allows a wave of density, matter and light feel one potential, it obeys Poisson's equation with the full G for the ripple d that pulls, every kind of cold matter, whatever its charge and state, grows alike,
    and d'' + 2H d' = 4 pi G rho d. The last line says that theta has no ripple. (b) SUCH WAVES EXIST for every start, with helper zero: whatever heights and speeds each kind is given at any time t0, for some time before and after -/
def E12 : Prop :=
  (∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k) (q : Space) (al be ga : ℝ → ℝ) (h : Fin k → ℝ → ℝ) (l : Event → Space), w.lam = 0 → Home w M m f T a nu mu → 0 < k → Smooth T G → q ≠ 0 →
    Wave T q al be ga h G → (∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l e) → (∀ i : Fin 3, Beat q T fun e => l e i) → Allows w (spread M m f) T (stir (cosmos k a nu mu) a G) (fun r e => r • l e) →
    let d := pull w.c.G (∑ j, M j) q a (mean M h)
    (∀ t ∈ T, al t + deriv be t = -(ga t + hub a t * be t)) ∧
    (∀ t ∈ T, -(‖q‖ ^ 2 * (al t + deriv be t)) = 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * a t ^ 2 * d t) ∧
    (∀ j, ∀ t ∈ T, deriv (deriv (h j)) t + 2 * hub a t * deriv (h j) t = 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * d t) ∧
    (∀ t ∈ T, deriv (deriv d) t + 2 * hub a t * deriv d t = 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * d t) ∧
    ∀ t ∈ T, 3 * (deriv ga t - hub a t * al t) + ‖q‖ ^ 2 * be t / a t ^ 2 = 0) ∧
  ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (q : Space) (h0 h1 : Fin k → ℝ) (t0 : ℝ), w.lam = 0 → Home w M m f T a nu mu → 0 < k → q ≠ 0 → t0 ∈ T →
    ∃ r > 0, Ioo (t0 - r) (t0 + r) ⊆ T ∧ ∃ (G : Ripple k) (al be ga : ℝ → ℝ) (h : Fin k → ℝ → ℝ), Smooth (Ioo (t0 - r) (t0 + r)) G ∧ Wave (Ioo (t0 - r) (t0 + r)) q al be ga h G ∧
      Allows w (spread M m f) (Ioo (t0 - r) (t0 + r)) (stir (cosmos k a nu mu) a G) (fun _ _ => 0) ∧ ∀ j, h j t0 = h0 j ∧ deriv (h j) t0 = h1 j

/-! ## E. Gravity waves -/

/-- the gravity wave gam alone -/
noncomputable def alone (k : ℕ) (a : ℝ → ℝ) (gam : Event → Fin 3 → Fin 3 → ℝ) : Small k :=
  ⟨tilt a gam, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ _ => 0⟩

/-- E13. GRAVITY WAVES. (a) Lay a wave of any shape on any ripple the action on record allows: it allows the two together if and only if the wave obeys gam'' + 3H gam' = lap gam / a^2; the helper, the push and the clock do not stand in it. (b) So does a wave alone. (c) No such wave is faster than light, in every universe
    of the theory. (d) In still empty space a packet F of any shape moves at speed 1, and unless F'' = 0 at no other. (e) In a universe of Lambda alone and (f) in one of cold matter alone, of any kinds, a packet stands at every time where light has come: c' = 1/a -/
def E13 : Prop :=
  (∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (R : Small k) (l : Event → Space) (gam : Event → Fin 3 → Fin 3 → ℝ), w.lam = 0 → Home w M m f T a nu mu → Kept T R → (∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l e) → Cross T gam →
    Allows w (spread M m f) T (lay (cosmos k a nu mu) R) (fun r e => r • l e) →
    (Allows w (spread M m f) T (lay (cosmos k a nu mu) { R with h := fun e => R.h e + tilt a gam e }) (fun r e => r • l e) ↔ Waves T a gam)) ∧
  (∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (gam : Event → Fin 3 → Fin 3 → ℝ), w.lam = 0 → Home w M m f T a nu mu → Cross T gam →
    (Allows w (spread M m f) T (lay (cosmos k a nu mu) (alone k a gam)) (fun _ _ => 0) ↔ Waves T a gam)) ∧
  (∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (gam : Event → Fin 3 → Fin 3 → ℝ), w.lam = 0 → Home w M m f T a nu mu → Cross T gam → Allows w (spread M m f) T (lay (cosmos k a nu mu) (alone k a gam)) (fun _ _ => 0) →
    ∀ (t0 t1 R : ℝ) (x0 : Space), t0 ≤ t1 → Icc t0 t1 ⊆ T → (∀ e, e 0 = t0 → ‖place e - x0‖ < R → ∀ i j, gam e i j = 0 ∧ D 0 (fun z => gam z i j) e = 0) →
      ∀ e, e 0 = t1 → ‖place e - x0‖ < R - reach a t0 t1 → ∀ i j, gam e i j = 0) ∧
  (∀ (w : Law) (M m f : Fin 0 → ℝ), w.lam = 0 → Continuous w.thr → w.Lam = 0 → ∀ (F : ℝ → ℝ) (n : Space) (E : Fin 3 → Fin 3 → ℝ) (s : ℝ), ContDiff ℝ ∞ F → ‖n‖ = 1 → Plain n E →
    (Allows w (spread M m f) univ (lay (cosmos 0 (fun _ => 1) (fun _ => 0) (fun _ => 0)) (alone 0 (fun _ => 1) fun e i j => F (LCC4.phase n e - s * e 0) * E i j)) (fun _ _ => 0) ↔ s ^ 2 = 1 ∨ E = 0 ∨ ∀ x, deriv (deriv F) x = 0)) ∧
  (∀ (w : Law) (M m f : Fin 0 → ℝ), w.lam = 0 → Continuous w.thr → 0 < w.Lam →
    let a := fun t => Real.exp (√(w.Lam / 3) * t)
    let c := fun t => -Real.exp (-(√(w.Lam / 3) * t)) / √(w.Lam / 3)
    Home w M m f univ a (fun _ => 0) (fun _ => 0) ∧ (∀ t, HasDerivAt c (a t)⁻¹ t) ∧ ∀ (F : ℝ → ℝ) (n : Space) (E : Fin 3 → Fin 3 → ℝ), ContDiff ℝ ∞ F → ‖n‖ = 1 → Plain n E →
      Allows w (spread M m f) univ (lay (cosmos 0 a (fun _ => 0) (fun _ => 0)) (alone 0 a fun e i j => (F (LCC4.phase n e - c (e 0)) + c (e 0) * deriv F (LCC4.phase n e - c (e 0))) * E i j)) (fun _ _ => 0)) ∧
  ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ), w.lam = 0 → Continuous w.thr → w.Lam = 0 → (∀ j, 0 < M j) → 0 < k →
    let a := fun t : ℝ => (6 * Real.pi * w.c.G * ∑ j, M j) ^ (1 / 3 : ℝ) * t ^ (2 / 3 : ℝ)
    let c := fun t : ℝ => 3 * t ^ (1 / 3 : ℝ) / (6 * Real.pi * w.c.G * ∑ j, M j) ^ (1 / 3 : ℝ)
    let nu := fun t => (∑ j, m j * f j) / a t ^ 3
    let mu := fun t => (∑ j, m j) / a t ^ 3
    Home w M m f (Ioi 0) a nu mu ∧ (∀ t ∈ Ioi 0, HasDerivAt c (a t)⁻¹ t) ∧ ∀ (F : ℝ → ℝ) (n : Space) (E : Fin 3 → Fin 3 → ℝ), ContDiff ℝ ∞ F → ‖n‖ = 1 → Plain n E →
      Allows w (spread M m f) (Ioi 0) (lay (cosmos k a nu mu) (alone k a fun e i j => (deriv F (LCC4.phase n e - c (e 0)) / c (e 0) ^ 2 + F (LCC4.phase n e - c (e 0)) / c (e 0) ^ 3) * E i j)) (fun _ _ => 0)

/-! ## F. There is nothing else -/

/-- R is one of LCC5's gravity waves under other names of the places, and nothing else but what `Only` leaves free. The clock is read as it is: with the even clock its reading is a real thing (F1) -/
def Nothing {k : ℕ} (q : Space) (T : Set ℝ) (a nu mu : ℝ → ℝ) (R : Small k) : Prop :=
  ∃ (xi : Event → Space) (gam : Event → Fin 3 → Fin 3 → ℝ), (∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ xi e) ∧ Cross T gam ∧ Waves T a gam ∧ (∀ i j, Beat q T fun e => gam e i j) ∧ Only T a nu mu xi (fun _ => 0) gam R

/-- E14. THERE IS NOTHING ELSE THAT MATTER OR LIGHT CAN FEEL. "Up to names" means: up to other names of the places, which may change with time in any way; up to rings of P, Q, Z, Xi and of the helper that have no divergence, which nothing feels;
    and up to a slide of each stream's even sheet along itself that never changes (LCC6's `Only`). (a) In an empty universe, still or driven by Lambda, a ripple of one wave number is allowed if and only if it is, up to names, a gravity wave, and the helper spreads nowhere:
    no field of the theory has a wave of its own. (b) In a universe with matter, any number of streams: two ripples of one wave number that the action allows and whose matter is alike at one single time differ, at all times, by a gravity wave, up to names, and the helper of neither spreads.
    (c) In still empty space every allowed ripple of the wave number q is, up to names, a gravity wave that rings at light's own frequency |q| and at no other, and its helper spreads nowhere -/
def E14 : Prop :=
  (∀ (w : Law) (M m f : Fin 0 → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (q : Space) (R : Small 0) (l : Event → Space), w.lam = 0 → Home w M m f T a nu mu → q ≠ 0 → Kept T R → One q T R →
    (∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l e) → (∀ i : Fin 3, Beat q T fun e => l e i) →
    (Allows w (spread M m f) T (lay (cosmos 0 a nu mu) R) (fun r e => r • l e) ↔ Nothing q T a nu mu R ∧ ∀ e, e 0 ∈ T → div l e = 0)) ∧
  (∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (q : Space) (R R' : Small k) (l l' : Event → Space) (t0 : ℝ), w.lam = 0 → Home w M m f T a nu mu → IsPreconnected T → 0 < k → q ≠ 0 →
    Kept T R → Kept T R' → One q T R → One q T R' → (∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l e) → (∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l' e) → (∀ i : Fin 3, Beat q T fun e => l e i) → (∀ i : Fin 3, Beat q T fun e => l' e i) →
    Allows w (spread M m f) T (lay (cosmos k a nu mu) R) (fun r e => r • l e) → Allows w (spread M m f) T (lay (cosmos k a nu mu) R') (fun r e => r • l' e) →
    t0 ∈ T → Alike a t0 R R' → Nothing q T a nu mu (less R R') ∧ ∀ e, e 0 ∈ T → div l e = 0 ∧ div l' e = 0) ∧
  ∀ (w : Law) (M m f : Fin 0 → ℝ) (q : Space) (R : Small 0) (l : Event → Space), w.lam = 0 → Home w M m f univ (fun _ => 1) (fun _ => 0) (fun _ => 0) → q ≠ 0 → Kept univ R → One q univ R →
    (∀ e : Event, ContDiffAt ℝ ∞ l e) → (∀ i : Fin 3, Beat q univ fun e => l e i) → Allows w (spread M m f) univ (lay (cosmos 0 (fun _ => 1) (fun _ => 0) (fun _ => 0)) R) (fun r e => r • l e) →
    (∀ e, div l e = 0) ∧ ∃ (xi : Event → Space) (gam : Event → Fin 3 → Fin 3 → ℝ), (∀ e : Event, ContDiffAt ℝ ∞ xi e) ∧ Cross univ gam ∧ Only univ (fun _ => 1) (fun _ => 0) (fun _ => 0) xi (fun _ => 0) gam R ∧
      ∀ (e : Event) (i j : Fin 3), let e0 : Event := Fin.cons 0 fun l => e l.succ
        gam e i j = gam e0 i j * Real.cos (‖q‖ * e 0) + D 0 (fun z => gam z i j) e0 * (Real.sin (‖q‖ * e 0) / ‖q‖)

/-! ## G. Altered statements, each to be proved false -/

/-- F1. The clock is nothing real: every ripple that ordinary gravity with cold matter allows is allowed as it is told, whatever its slices do -/
def F1 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (R : Small k), w.lam = 0 → Home w M m f T a nu mu → Kept T R →
  LCC5.Allows w (spread M m f) T (lay (cosmos k a nu mu) R) → Allows w (spread M m f) T (lay (cosmos k a nu mu) R) (fun _ _ => 0)
/-- F2. E2 (b) without the bound on the helper -/
def F2 : Prop := ∀ (c : Par) (n : LCC2.Num) (mu : ℝ) (rb rc u : Space → ℝ) (l : Space → Space) (F : Fields), (∀ x, (F.h x).IsSymm) → (∀ a b, ContDiff ℝ 1 fun x => F.h x a b) → (∀ x, (F.h x).det < 0) → (∀ x, (F.h x)⁻¹ 0 0 < 0) →
  (∀ x, ∀ i : Fin 3, F.h x 0 i.succ = 0) → (∃ v : ℝ, 0 < v ∧ ∀ x, v ≤ vol (F.h x)) → ContDiff ℝ 2 l →
  (∀ V : Space → Space, Par.Test V → HasDerivAt (fun t : ℝ => ∫ x, (act c n mu rb rc u (fun x => l x + t • V x) F x - act c n mu rb rc u l F x)) 0 0) → ∀ x, vent l x = 0
/-- F3. E5 with all matter, calm charge too, as the source of the law -/
def F3 : Prop := ∀ (c : Par) (kap mu : ℝ) (rb rc u : Space → ℝ) (l : Space → Space) (h : Space → Tab) (y : Space → ℝ) (P : Space → Space), c.D0 < 1 →
  (∀ x, (h x).IsSymm) → (∀ a b, ∃ K, LipschitzWith K fun x => h x a b) → Par.Class rb rc (fun x => pot (h x)) y P → LocallyIntegrable (fun x => rc x * u x) → Soft l →
  AtRest c ⟨0, 0, 0, kap⟩ mu rb rc u l h y P →
  ∀ U : Set Space, IsOpen U → (∀ᵐ x, x ∈ U → rc x ≠ 0 ∧ c.edge ≤ ‖gradient (fun z => pot (h z)) x‖) → ∀ f : Space → ℝ, Par.Test f → tsupport f ⊆ U →
    ∫ x, ⟪c.mu (‖gradient (fun z => pot (h z)) x‖ / c.a0) • gradient (fun z => pot (h z)) x, gradient f x⟫ = -(4 * Real.pi * c.G) * ∫ x, (rb x + rc x) * f x
/-- F4. The old clock's number still stands in the expansion: E7 with 1 + 3 lam/2 beside H^2, for every lam -/
def F4 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (N a y nu kap mu : ℝ → ℝ), IsOpen T → Fine T N a →
  ContinuousOn y T → ContinuousOn nu T → ContinuousOn kap T → ContinuousOn mu T → Steady w (spread M m f) T (uniform k N a y nu kap mu) (fun _ => 0) → Expands w M m f T N a y nu kap mu
/-- F5. E10 with no bound on the helper: whatever an allowed ripple does far away, its helper spreads nowhere -/
def F5 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (R : Small k) (l : Event → Space), w.lam = 0 → Home w M m f T a nu mu → 0 < k → Kept T R → (∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l e) →
  Allows w (spread M m f) T (lay (cosmos k a nu mu) R) (fun r e => r • l e) → ∀ e, e 0 ∈ T → div l e = 0

end LCC12
