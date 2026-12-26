import LCC2_Statement
/-! LCC8, frozen statements: the law of galaxies from the whole action on record since 2026-12-25 (STA1's: RFM3's with P^m D_m y -> P^m (D_m y + y a_m), Q^m D_m kap -> Q^m (D_m kap + kap a_m)).
Nothing is proved here: every `def V... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
c = 1, signs (- + + +), time is the clock's time: tau = x0. The metric is free in all ten parts. Metric, volume, theta, streams and the slow action are LCC2's; Gam is Christoffel's symbol from its definition.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC8
open LCC1 LCC2

/-! ## A. The changed term, from its definition, in any space-time -/

/-- the clock's direction with the index down, n_m -/
noncomputable def low (g : Event → Tab) (m : Fin 4) (x : Event) : ℝ := ∑ a, g x m a * clock (g x) a
/-- the clock's acceleration, a_m = n^k D_k n_m, with the metric's own slope D -/
noncomputable def acc (g : Event → Tab) (m : Fin 4) (x : Event) : ℝ := ∑ k, clock (g x) k * (D k (low g m) x - ∑ c, Chr g c k m x * low g c x)
/-- the slope along the clock's slice, D_m y = d_m y + n_m n^k d_k y -/
noncomputable def along (g : Event → Tab) (y : Event → ℝ) (m : Fin 4) (x : Event) : ℝ := D m y x + low g m x * ∑ k, clock (g x) k * D k y x

/-- V1. In any space-time, N the clock's lapse: n_m = -N d_m tau; a_m = D_m ln N; D_m y + y a_m = D_m (N y)/N; it is the electric part n^k (d_k A_m - d_m A_k) of A_m = y n_m;
    and for a flux that lies in the slice, P^m n_m = 0, the term is P^i d_i (N y)/N -/
def V1 : Prop := ∀ (g : Event → Tab) (y : Event → ℝ) (x : Event), (∀ z, (g z).IsSymm) → (∀ a b, ContDiffAt ℝ 1 (fun z => g z a b) x) → DifferentiableAt ℝ y x →
  (g x).det < 0 → (g x)⁻¹ 0 0 < 0 →
  (∀ m, low g m x = if m = 0 then -lapse (g x) else 0) ∧
  (∀ m, acc g m x = along g (fun z => Real.log (lapse (g z))) m x) ∧
  (∀ m, along g y m x + y x * acc g m x = along g (fun z => lapse (g z) * y z) m x / lapse (g x)) ∧
  (∀ m, along g y m x + y x * acc g m x = ∑ k, clock (g x) k * (D k (fun z => y z * low g m z) x - D m (fun z => y z * low g k z) x)) ∧
  ∀ P : Fin 4 → ℝ, ∑ m, P m * low g m x = 0 →
    P 0 = 0 ∧ ∑ m, P m * (along g y m x + y x * acc g m x) = (∑ i : Fin 3, P i.succ * D i.succ (fun z => lapse (g z) * y z) x) / lapse (g x)

/-! ## B. Fields at rest -/

/-- a_i = d_i ln N of a metric at rest, from the metric and its slopes -/
noncomputable def lean (g : Tab) (k : Slopes) : Space := WithLp.toLp 2 fun i : Fin 3 => lapse g ^ 2 / 2 * dinv g k i.succ 0 0
/-- the volume of the clock's slice, sqrt(h) -/
noncomputable def room (g : Tab) : ℝ := √(g.submatrix Fin.succ Fin.succ).det

/-- V2. At rest the term of V1 is <P, grad y> + y <P, lean>; lean is the slope of the lapse over the lapse; and sqrt(-g) = N sqrt(h) -/
def V2 : Prop :=
  (∀ (g : Space → Tab) (y : Space → ℝ) (e : Event) (P : Space), (∀ z, (g z).IsSymm) → (∀ a b, ContDiffAt ℝ 1 (fun z => g z a b) (place e)) → DifferentiableAt ℝ y (place e) →
    (g (place e)).det < 0 → (g (place e))⁻¹ 0 0 < 0 →
    ∑ m, (Fin.cons 0 fun i => P i : Fin 4 → ℝ) m * (along (fun e => g (place e)) (fun e => y (place e)) m e + y (place e) * acc (fun e => g (place e)) m e) =
      ⟪P, gradient y (place e)⟫ + y (place e) * ⟪P, lean (g (place e)) (still g (place e))⟫) ∧
  (∀ (g : Space → Tab) (x : Space), (∀ a b, ContDiffAt ℝ 1 (fun z => g z a b) x) → (g x).det < 0 → (g x)⁻¹ 0 0 < 0 →
    gradient (fun z => lapse (g z)) x = lapse (g x) • lean (g x) (still g x)) ∧
  ∀ g : Tab, g.det < 0 → g⁻¹ 0 0 < 0 → vol g = lapse g * room g

/-- V3. kap is held by Q alone, and Q^m (D_m kap + kap a_m) is linear in Q: it does not change when Q is varied exactly if N kap is the same number everywhere (in RFM3's action: kap) -/
def V3 : Prop := ∀ (g : Space → Tab) (kap : Space → ℝ), (∀ a b, ContDiff ℝ 1 fun x => g x a b) → (∀ x, (g x).det < 0) → (∀ x, (g x)⁻¹ 0 0 < 0) → ContDiff ℝ 1 kap →
  ((∀ Q : Space → Space, Par.Test Q → ∫ x, vol (g x) * (⟪Q x, gradient kap x⟫ + kap x * ⟪Q x, lean (g x) (still g x)⟫) = 0) ↔ ∃ k : ℝ, ∀ x, kap x = k / lapse (g x))

/-- the action on record per volume and time, fields at rest, F.h the metric itself: gravity (first slopes), the clock, Lambda, the push with its new term, kap mu,
    ordinary matter held at its place, calm charge with warmth u at rest at X x. rb, rc: mass and charge per coordinate volume.
    What is solved out or given: Q by V3 (n.kap is the number N kap); the flux and Q lie in the slice, so the terms of chi and om are nothing; nu and mu are given numbers, so those of zeta and xi are nothing, and D0, which reads mu, is one too;
    the phase of a calm bit adds a total slope; momentum and factor of the streams by LCC2's U3 -/
noncomputable def act (c : Par) (n : LCC2.Num) (mu : ℝ) (rb rc u : Space → ℝ) (F : Fields) (x : Space) : ℝ :=
  (Lag (F.h x) (still F.h x) - n.lam * (vol (F.h x) * Theta (F.h x) (still F.h x) ^ 2) - 2 * n.Lam * vol (F.h x)) / (16 * Real.pi * c.G)
  + vol (F.h x) * (⟪F.P x, gradient F.y x⟫ + F.y x * ⟪F.P x, lean (F.h x) (still F.h x)⟫ - c.W (len (F.h x) (F.P x)) + F.y x * n.nu + n.kap / lapse (F.h x) * mu)
  - rb x * √(-(F.h x 0 0)) - rc x * ((1 + u x) * √(-(F.h (F.X x) 0 0)) + F.y (F.X x) * lapse (F.h (F.X x)) + n.kap)

/-! ## C. The slow limit, and the law -/

/-- s = 1/c^2: the same numbers, given in everyday units, as they enter where c = 1 (as in LCC2) -/
noncomputable def actAt (c : Par) (n : LCC2.Num) (mu : ℝ) (rb rc u : Space → ℝ) (s : ℝ) (hs : 0 < s) (F : Fields) : Space → ℝ :=
  act (LCC2.far c s hs) (n.far s) (s * mu) (fun x => s * rb x) (fun x => s * rc x) (fun x => s * u x) (F.far s)

/-- the change of the action from F to F', times c^4, comes to l as c grows without bound -/
def Comes (c : Par) (n : LCC2.Num) (mu : ℝ) (rb rc u : Space → ℝ) (F F' : Fields) (l : ℝ) : Prop :=
  ∀ err : ℝ, 0 < err → ∃ del : ℝ, 0 < del ∧ ∀ (s : ℝ) (hs : 0 < s), s < del →
    abs ((∫ x, (actAt c n mu rb rc u s hs F' x - actAt c n mu rb rc u s hs F x)) / s ^ 2 - l) < err

/-- V4. The slow limit of the action on record is LCC2's slow action, for any two sets of fields that agree outside a ball. All ten parts of the metric are free -/
def V4 : Prop := ∀ (c : Par) (n : LCC2.Num) (mu : ℝ) (rb rc u : Space → ℝ), LocallyIntegrable rb → LocallyIntegrable rc → LocallyIntegrable (fun x => rc x * u x) →
  ∀ F F' : Fields, Fair F → Fair F' →
  ∀ R : ℝ, (∀ x, R < ‖x‖ → F'.h x = F.h x ∧ F'.y x = F.y x ∧ F'.P x = F.P x ∧ F'.X x = x ∧ F.X x = x) → Comes c n mu rb rc u F F' (slowChange c n rb rc F F')

/-- along the fields T t, which start at F, the change of the action has a slow limit for every t, and that does not change to first order -/
def Settles (c : Par) (n : LCC2.Num) (mu : ℝ) (rb rc u : Space → ℝ) (F : Fields) (T : ℝ → Fields) : Prop :=
  ∃ l : ℝ → ℝ, (∀ t, Comes c n mu rb rc u F (T t) (l t)) ∧ HasDerivAt l 0 0

/-- a body at rest in the slow limit of the action on record: any part of the metric, the potential of the push, the flux, or the place of the calm charge may be varied. The slow action is not named here -/
structure AtRest (c : Par) (n : LCC2.Num) (mu : ℝ) (rb rc u : Space → ℝ) (h : Space → Tab) (y : Space → ℝ) (P : Space → Space) : Prop where
  vary_metric : ∀ H : Space → Tab, (∀ x, (H x).IsSymm) → (∀ a b, Par.Test fun x => H x a b) → Settles c n mu rb rc u ⟨h, y, P, id⟩ fun t => ⟨fun x => h x + t • H x, y, P, id⟩
  vary_potential : ∀ f : Space → ℝ, Par.Test f → Settles c n mu rb rc u ⟨h, y, P, id⟩ fun t => ⟨h, fun x => y x + t * f x, P, id⟩
  vary_flux : ∀ Q : Space → Space, Par.Test Q → Settles c n mu rb rc u ⟨h, y, P, id⟩ fun t => ⟨h, y, fun x => P x + t • Q x, id⟩
  vary_place : ∀ v : Space → Space, Par.Test v → Settles c n mu rb rc u ⟨h, y, P, id⟩ fun t => ⟨h, y, P, fun x => x + t • v x⟩

/-- V5. The law of galaxies from the action on record: for an isolated body (Lambda = 0, nu = 0) of any shape with bounded pull, push and flux, at rest in the action's slow limit, eps included, with no form of the metric assumed,
    ordinary matter alone is the source of mu(g/a0) g wherever calm charge rests in a pull of at least the edge. (The new term is too small to show in V4, V5, V6 and V9; V7 and V8 are where it shows) -/
def V5 : Prop := ∀ (c : Par) (lam kap mu : ℝ) (rb rc u : Space → ℝ) (h : Space → Tab) (y : Space → ℝ) (P : Space → Space), c.D0 < 1 →
  (∀ x, (h x).IsSymm) → (∀ a b, ∃ K, LipschitzWith K fun x => h x a b) → Par.Class rb rc (fun x => pot (h x)) y P → LocallyIntegrable (fun x => rc x * u x) →
  AtRest c ⟨lam, 0, 0, kap⟩ mu rb rc u h y P →
  ∀ U : Set Space, IsOpen U → (∀ᵐ x, x ∈ U → rc x ≠ 0 ∧ c.edge ≤ ‖gradient (fun z => pot (h z)) x‖) → ∀ f : Space → ℝ, Par.Test f → tsupport f ⊆ U →
    ∫ x, ⟪c.mu (‖gradient (fun z => pot (h z)) x‖ / c.a0) • gradient (fun z => pot (h z)) x, gradient f x⟫ = -(4 * Real.pi * c.G) * ∫ x, rb x * f x

/-- V6. V5 is not empty. (a) Every solution of LCC1 is a body at rest in the slow limit of the action on record, with one potential for matter and light.
    (b) For every pull g at or above the edge with eps (a0 + g) < g there is one, with calm charge and ordinary matter everywhere but at its centre -/
def V6 : Prop :=
  (∀ (c : Par) (lam kap mu : ℝ) (rb rc u phi y : Space → ℝ) (P : Space → Space), Par.Class rb rc phi y P → LocallyIntegrable (fun x => rc x * u x) → c.Stationary rb rc phi y P →
    AtRest c ⟨lam, 0, 0, kap⟩ mu rb rc u (fun x => (-2 * phi x) • (1 : Tab)) y P) ∧
  ∀ (c : Par) (lam kap mu u g : ℝ), c.D0 < 1 → c.edge ≤ g → c.eps * (c.a0 + g) < g → ∃ (rb rc phi y : Space → ℝ) (P : Space → Space),
    Par.Class rb rc phi y P ∧ AtRest c ⟨lam, 0, 0, kap⟩ mu rb rc (fun _ => u) (fun x => (-2 * phi x) • (1 : Tab)) y P ∧ ∀ x, x ≠ 0 → 0 < rb x ∧ 0 < rc x ∧ ‖gradient phi x‖ = g

/-! ## D. Exact at any strength of gravity: no limit is taken -/

/-- once smooth, zero far away -/
def Once (f : Space → ℝ) : Prop := ContDiff ℝ 1 f ∧ HasCompactSupport f

/-- the flux starts on calm charge and on nothing else: with E a density of an action, it does not change to first order when the push's potential is varied, exactly if
    div(sqrt(h) P) = sqrt(h) nu - rc, in the weak form below (signs as in the action: P points towards the charge). The clock's rate N does not occur in it -/
def Gauss (E : Par → LCC2.Num → (Space → ℝ) → (Space → ℝ) → (Space → ℝ) → Fields → Space → ℝ) : Prop :=
  ∀ (c : Par) (n : LCC2.Num) (rb rc u : Space → ℝ) (F : Fields), (∀ a b, ContDiff ℝ 1 fun x => F.h x a b) → (∀ x, (F.h x).det < 0) → (∀ x, (F.h x)⁻¹ 0 0 < 0) →
  Differentiable ℝ F.y → Measurable F.P → (∃ B : ℝ, ∀ x, ‖F.P x‖ ≤ B) → F.X = id → LocallyIntegrable rc →
  ((∀ f : Space → ℝ, Once f → HasDerivAt (fun t : ℝ => ∫ x, (E c n rb rc u { F with y := fun x => F.y x + t * f x } x - E c n rb rc u F x)) 0 0) ↔
    ∀ f : Space → ℝ, Once f → ∫ x, room (F.h x) * (⟪F.P x, gradient f x⟫ + n.nu * f x) = ∫ x, rc x * f x)

/-- V7. In the action on record the flux obeys that law, in every metric at rest -/
def V7 : Prop := ∀ mu : ℝ, Gauss fun c n rb rc u => act c n mu rb rc u

/-- the push is exactly the pull: with E a density of an action, at a place x where calm charge rests and the metric has no shift (the clock is at rest with the body), if E does not change to first order
    when the flux at x and when the place of the charge of x is varied, then (1 + u) a_i = -W'(|P|) P_i/|P|, and in size (1 + u) |a| = W'(|P|) = a0 E(D). a_i = d_i ln N is the pull -/
def Balance (E : Par → LCC2.Num → (Space → ℝ) → (Space → ℝ) → (Space → ℝ) → Fields → Space → ℝ) : Prop :=
  ∀ (c : Par) (n : LCC2.Num) (rb rc u : Space → ℝ) (F : Fields) (x : Space), (∀ z, (F.h z).IsSymm) → (∀ a b, ContDiffAt ℝ 1 (fun z => F.h z a b) x) → (F.h x).det < 0 → (F.h x)⁻¹ 0 0 < 0 →
  (∀ z, ∀ i : Fin 3, F.h z 0 i.succ = 0) → (∀ p : Space, p ≠ 0 → 0 < len (F.h x) p) → DifferentiableAt ℝ F.y x → F.X = id → F.P x ≠ 0 → rc x ≠ 0 → 0 < 1 + u x →
  (∀ Q : Space, HasDerivAt (fun t : ℝ => E c n rb rc u { F with P := fun z => F.P z + t • Q } x) 0 0) →
  (∀ v : Space, HasDerivAt (fun t : ℝ => E c n rb rc u { F with X := fun z => z + t • v } x) 0 0) →
  (∀ i : Fin 3, (1 + u x) * lean (F.h x) (still F.h x) i = -(c.slope (len (F.h x) (F.P x)) / len (F.h x) (F.P x) * ∑ j : Fin 3, F.h x i.succ j.succ * F.P x j)) ∧
  (1 + u x) * √(∑ i : Fin 3, ∑ j : Fin 3, (F.h x)⁻¹ i.succ j.succ * lean (F.h x) (still F.h x) i * lean (F.h x) (still F.h x) j) = c.slope (len (F.h x) (F.P x))

/-- V8. In the action on record push and pull balance exactly, at any strength of gravity and for any warmth -/
def V8 : Prop := ∀ mu : ℝ, Balance fun c n rb rc u => act c n mu rb rc u

/-! ## E. A bit that moves -/

/-- a bit of unit charge, state f, warmth u: its action per everyday time in the action on record, on the path X, in the metric g; kap is N kap. sg = 1/c -/
noncomputable def runs (f u kap sg : ℝ) (g : Space → Tab) (y : Space → ℝ) (X : ℝ → Space) (T : ℝ) : ℝ :=
  -((1 + u) * √(-pair (g (X T)) (way sg X T) (way sg X T))) - (f * y (X T) * lapse (g (X T)) + kap) * (1 / sg)

/-- V9. Its slow limit is LCC2's, so (LCC2, U8) its path is X'' = -grad Phi - f grad y -/
def V9 : Prop := ∀ (f u kap a b : ℝ) (h : Space → Tab) (y : Space → ℝ) (X X' : ℝ → Space), a ≤ b → (∀ i j, Continuous fun x => h x i j) → Continuous y → ContDiff ℝ 1 X → ContDiff ℝ 1 X' →
  ∀ err : ℝ, 0 < err → ∃ del : ℝ, 0 < del ∧ ∀ sg : ℝ, 0 < sg → sg < del →
    abs ((∫ T in a..b, (runs f (sg ^ 2 * u) (sg ^ 2 * kap) sg (fun x => eta + sg ^ 2 • h x) (fun x => sg ^ 2 * y x) X' T
        - runs f (sg ^ 2 * u) (sg ^ 2 * kap) sg (fun x => eta + sg ^ 2 • h x) (fun x => sg ^ 2 * y x) X T)) / sg
      - ∫ T in a..b, (slowRun f (fun x => pot (h x)) y X' T - slowRun f (fun x => pot (h x)) y X T)) < err

/-! ## F. Altered statements, each to be proved false -/

/-- F1. The action on record is RFM3's (LCC2.rel) under another name -/
def F1 : Prop := ∀ (c : Par) (n : LCC2.Num) (rb rc u : Space → ℝ) (F F' : Fields) (x : Space), act c n 0 rb rc u F' x - act c n 0 rb rc u F x = rel c n rb rc u F' x - rel c n rb rc u F x
/-- F2. V7 for RFM3's action -/
def F2 : Prop := Gauss rel
/-- F3. V8 for RFM3's action -/
def F3 : Prop := Balance rel
/-- F4. V3 with kap itself the same everywhere, as in RFM3's action -/
def F4 : Prop := ∀ (g : Space → Tab) (kap : Space → ℝ), (∀ a b, ContDiff ℝ 1 fun x => g x a b) → (∀ x, (g x).det < 0) → (∀ x, (g x)⁻¹ 0 0 < 0) → ContDiff ℝ 1 kap →
  (∀ Q : Space → Space, Par.Test Q → ∫ x, vol (g x) * (⟪Q x, gradient kap x⟫ + kap x * ⟪Q x, lean (g x) (still g x)⟫) = 0) → ∃ k : ℝ, ∀ x, kap x = k
/-- F5. V5 with all matter, calm charge too, as the source of the law -/
def F5 : Prop := ∀ (c : Par) (lam kap mu : ℝ) (rb rc u : Space → ℝ) (h : Space → Tab) (y : Space → ℝ) (P : Space → Space), c.D0 < 1 →
  (∀ x, (h x).IsSymm) → (∀ a b, ∃ K, LipschitzWith K fun x => h x a b) → Par.Class rb rc (fun x => pot (h x)) y P → LocallyIntegrable (fun x => rc x * u x) →
  AtRest c ⟨lam, 0, 0, kap⟩ mu rb rc u h y P →
  ∀ U : Set Space, IsOpen U → (∀ᵐ x, x ∈ U → rc x ≠ 0 ∧ c.edge ≤ ‖gradient (fun z => pot (h z)) x‖) → ∀ f : Space → ℝ, Par.Test f → tsupport f ⊆ U →
    ∫ x, ⟪c.mu (‖gradient (fun z => pot (h z)) x‖ / c.a0) • gradient (fun z => pot (h z)) x, gradient f x⟫ = -(4 * Real.pi * c.G) * ∫ x, (rb x + rc x) * f x

end LCC8
