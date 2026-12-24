import LCC1_Statement
/-! LCC2, frozen statements: from RFM3's relativistic action to the slow action that LCC1 starts from. Nothing is proved here: every `def U... : Prop` is a target.
c = 1, signs (- + + +), time is the clock's time: tau = x0. The metric is free in all ten parts. Curvature is built from its definition.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC2
open LCC1

/-! ## A. The metric at one place -/

abbrev Tab := Matrix (Fin 4) (Fin 4) ℝ
/-- k c a b: slope of g_ab in the direction c -/
abbrev Slopes := Fin 4 → Tab
/-- flat space-time -/
def eta : Tab := Matrix.diagonal ![-1, 1, 1, 1]
/-- sqrt(-g) -/
noncomputable def vol (g : Tab) : ℝ := √(-g.det)
/-- Christoffel's symbols: Gam g k c a b has c up, a and b down -/
noncomputable def Gam (g : Tab) (k : Slopes) (c a b : Fin 4) : ℝ := 1 / 2 * ∑ d, g⁻¹ c d * (k a d b + k b d a - k d a b)
/-- Einstein's action of gravity with first slopes only -/
noncomputable def Lag (g : Tab) (k : Slopes) : ℝ :=
  vol g * ∑ a, ∑ b, ∑ c, ∑ d, g⁻¹ a b * (Gam g k c a d * Gam g k d b c - Gam g k c a b * Gam g k d c d)
/-- the clock's lapse N = 1/sqrt(-g^00) -/
noncomputable def lapse (g : Tab) : ℝ := 1 / √(-(g⁻¹ 0 0))
/-- the clock's direction n^a = -N g^a0; with the index down it is -N d tau -/
noncomputable def clock (g : Tab) (a : Fin 4) : ℝ := -(lapse g * g⁻¹ a 0)
/-- slope of g^ab in the direction c -/
noncomputable def dinv (g : Tab) (k : Slopes) (c a b : Fin 4) : ℝ := -∑ d, ∑ e, g⁻¹ a d * k c d e * g⁻¹ e b
/-- theta = div n, from the metric and its slopes -/
noncomputable def Theta (g : Tab) (k : Slopes) : ℝ :=
  (∑ a, (-(lapse g ^ 3 / 2 * dinv g k a 0 0) * g⁻¹ a 0 - lapse g * dinv g k a a 0)) + ∑ a, ∑ b, Gam g k a a b * clock g b
/-- the size of a vector that lies in the clock's slice -/
noncomputable def len (g : Tab) (p : Space) : ℝ := √(∑ i : Fin 3, ∑ j : Fin 3, g i.succ j.succ * p i * p j)

/-! ## B. Space-time: curvature from its definition -/

abbrev Event := Fin 4 → ℝ
noncomputable def D (c : Fin 4) (F : Event → ℝ) (x : Event) : ℝ := fderiv ℝ F x (Pi.single c 1)
noncomputable def slopes (g : Event → Tab) (x : Event) : Slopes := fun c a b => D c (fun z => g z a b) x
noncomputable def Chr (g : Event → Tab) (c a b : Fin 4) (x : Event) : ℝ := Gam (g x) (slopes g x) c a b
noncomputable def Ric (g : Event → Tab) (a b : Fin 4) (x : Event) : ℝ :=
  (∑ c, (D c (Chr g c a b) x - D b (Chr g c a c) x)) + ∑ c, ∑ d, (Chr g c c d x * Chr g d a b x - Chr g c b d x * Chr g d a c x)
noncomputable def Scal (g : Event → Tab) (x : Event) : ℝ := ∑ a, ∑ b, (g x)⁻¹ a b * Ric g a b x
/-- what the first-slope form leaves out is the divergence of this -/
noncomputable def flow (g : Event → Tab) (c : Fin 4) (x : Event) : ℝ :=
  vol (g x) * ∑ a, ∑ b, ((g x)⁻¹ a b * Chr g c a b x - (g x)⁻¹ c b * Chr g a a b x)

/-- the place of an event -/
noncomputable def place (e : Event) : Space := WithLp.toLp 2 fun i : Fin 3 => e i.succ
/-- slopes of a metric that does not change with the clock's time -/
noncomputable def still (g : Space → Tab) (x : Space) : Slopes := fun c a b =>
  Fin.cases (motive := fun _ => ℝ) 0 (fun i : Fin 3 => fderiv ℝ (fun z => g z a b) x (EuclideanSpace.single i 1)) c

/-- U1. Hilbert's action of gravity, sqrt(-g) R, is the first-slope form plus a divergence, for every metric -/
def U1 : Prop := ∀ (g : Event → Tab) (x : Event), (∀ z, (g z).IsSymm) → (∀ a b, ContDiffAt ℝ 2 (fun z => g z a b) x) → (g x).det < 0 →
  vol (g x) * Scal g x = Lag (g x) (slopes g x) + ∑ c, D c (flow g c) x

/-- U2. Theta is the divergence of the clock's direction; and the slopes of a metric at rest are the ones used below -/
def U2 : Prop :=
  (∀ (g : Event → Tab) (x : Event), (∀ z, (g z).IsSymm) → (∀ a b, ContDiffAt ℝ 1 (fun z => g z a b) x) → (g x).det < 0 → (g x)⁻¹ 0 0 < 0 →
    vol (g x) * Theta (g x) (slopes g x) = ∑ a, D a (fun z => vol (g z) * clock (g z) a) x) ∧
  ∀ (g : Space → Tab) (e : Event), (∀ a b, DifferentiableAt ℝ (fun z => g z a b) (place e)) → slopes (fun e => g (place e)) e = still g (place e)

/-! ## C. The streams: place and momentum independent -/

noncomputable def pair (g : Tab) (V W : Fin 4 → ℝ) : ℝ := ∑ a, ∑ b, g a b * V a * W b
/-- RFM3's integrand p_m dx^m - (e/2)(g^mn p_m p_n + M^2) ds, V = dx/ds -/
noncomputable def stream (g : Tab) (M : ℝ) (V p : Fin 4 → ℝ) (e : ℝ) : ℝ := (∑ a, p a * V a) - e / 2 * (pair g⁻¹ p p + M ^ 2)
/-- it does not change to first order when the momentum p or the factor e is varied -/
def Settled (g : Tab) (M : ℝ) (V p : Fin 4 → ℝ) (e : ℝ) : Prop :=
  (∀ a, HasDerivAt (fun t : ℝ => stream g M V (p + t • Pi.single a 1) e) 0 0) ∧ HasDerivAt (fun t : ℝ => stream g M V p (e + t)) 0 0

/-- U3. Momentum and factor out of the way, a stream's part is -M sqrt(-g(V,V)): p = M times its four-velocity, and it can only move slower than light.
    (What the push adds, m (f y + kap) n_m dx^m, holds neither p nor e.) -/
def U3 : Prop := ∀ (g : Tab) (M : ℝ) (V : Fin 4 → ℝ), g.IsSymm → g.det ≠ 0 → 0 < M →
  (∀ p e, 0 < e → Settled g M V p e → pair g V V < 0 ∧ e = √(-pair g V V) / M ∧ (∀ a, p a = (∑ b, g a b * V b) / e) ∧ stream g M V p e = -(M * √(-pair g V V))) ∧
  (pair g V V < 0 → ∃ p e, 0 < e ∧ Settled g M V p e)

/-! ## D. The relativistic action of fields at rest, and its slow limit -/

/-- metric (or its bending), potential of the push, flux, and the place X x where the calm bit of x is put -/
structure Fields where
  h : Space → Tab
  y : Space → ℝ
  P : Space → Space
  X : Space → Space

/-- the clock's lam, Lambda, and the uniform nu and kap -/
structure Num where
  (lam Lam nu kap : ℝ)

/-- RFM3's action per volume and time, fields at rest, F.h the metric itself: gravity (first slopes), clock, Lambda, push, ordinary matter held at its place,
    calm charge with warmth u at rest at X x. rb, rc: mass and charge per coordinate volume -/
noncomputable def rel (c : Par) (n : Num) (rb rc u : Space → ℝ) (F : Fields) (x : Space) : ℝ :=
  (Lag (F.h x) (still F.h x) - n.lam * (vol (F.h x) * Theta (F.h x) (still F.h x) ^ 2) - 2 * n.Lam * vol (F.h x)) / (16 * Real.pi * c.G)
  + vol (F.h x) * (⟪F.P x, gradient F.y x⟫ - c.W (len (F.h x) (F.P x)) + n.nu * F.y x)
  - rb x * √(-(F.h x 0 0)) - rc x * ((1 + u x) * √(-(F.h (F.X x) 0 0)) + (F.y (F.X x) + n.kap) * lapse (F.h (F.X x)))

/-- s = 1/c^2: the same numbers, given in everyday units, as they enter where c = 1 -/
def far (c : Par) (s : ℝ) (hs : 0 < s) : Par := { c with a0 := s * c.a0, ha := mul_pos hs c.ha }
def Num.far (n : Num) (s : ℝ) : Num := ⟨n.lam, s * n.Lam, s * n.nu, s * n.kap⟩
noncomputable def Fields.far (F : Fields) (s : ℝ) : Fields := ⟨fun x => eta + s • F.h x, fun x => s * F.y x, fun x => s • F.P x, F.X⟩
noncomputable def relAt (c : Par) (n : Num) (rb rc u : Space → ℝ) (s : ℝ) (hs : 0 < s) (F : Fields) : Space → ℝ :=
  rel (LCC2.far c s hs) (n.far s) (fun x => s * rb x) (fun x => s * rc x) (fun x => s * u x) (F.far s)

/-- the potential of gravity in a bent metric eta + h: Phi = -h_00/2 -/
noncomputable def pot (m : Tab) : ℝ := -(m 0 0) / 2
/-- the slow action per volume, F.h the bending -/
noncomputable def slow (c : Par) (n : Num) (rb rc : Space → ℝ) (F : Fields) (x : Space) : ℝ :=
  (Lag eta (still F.h x) - n.lam * Theta eta (still F.h x) ^ 2 - n.Lam * (-(F.h x 0 0) + F.h x 1 1 + F.h x 2 2 + F.h x 3 3)) / (16 * Real.pi * c.G)
  + ⟪F.P x, gradient F.y x⟫ - c.W ‖F.P x‖ + n.nu * F.y x - rb x * pot (F.h x) - rc x * (pot (F.h (F.X x)) + F.y (F.X x))

/-- pull, push and flux bounded, as in LCC1 -/
structure Fair (F : Fields) : Prop where
  symm : ∀ x, (F.h x).IsSymm
  h : ∀ a b, ∃ K, LipschitzWith K fun x => F.h x a b
  y : ∃ K, LipschitzWith K F.y
  P_meas : Measurable F.P
  P_bound : ∃ B : ℝ, ∀ x, ‖F.P x‖ ≤ B
  X : Continuous F.X

/-- U4. The slow limit: for any two sets of fields that agree outside a ball, the change of the relativistic action times c^4 tends to the change of the slow action.
    All ten parts of the metric are free; lam, Lambda, nu, kap and the warmth are in -/
def U4 : Prop := ∀ (c : Par) (n : Num) (rb rc u : Space → ℝ), LocallyIntegrable rb → LocallyIntegrable rc → LocallyIntegrable (fun x => rc x * u x) →
  ∀ F F' : Fields, Fair F → Fair F' →
  ∀ R : ℝ, (∀ x, R < ‖x‖ → F'.h x = F.h x ∧ F'.y x = F.y x ∧ F'.P x = F.P x ∧ F'.X x = x ∧ F.X x = x) →
  ∀ err : ℝ, 0 < err → ∃ del : ℝ, 0 < del ∧ ∀ (s : ℝ) (hs : 0 < s), s < del →
    abs ((∫ x, (relAt c n rb rc u s hs F' x - relAt c n rb rc u s hs F x)) / s ^ 2 - ∫ x, (slow c n rb rc F' x - slow c n rb rc F x)) < err

/-! ## E. From the slow action to LCC1, with no form of the metric assumed -/

noncomputable def slowChange (c : Par) (n : Num) (rb rc : Space → ℝ) (F F' : Fields) : ℝ := ∫ x, (slow c n rb rc F' x - slow c n rb rc F x)

/-- the slow action does not change to first order when any part of the metric, the potential of the push, the flux, or the place of the calm charge is varied -/
structure Still (c : Par) (n : Num) (rb rc : Space → ℝ) (h : Space → Tab) (y : Space → ℝ) (P : Space → Space) : Prop where
  vary_metric : ∀ H : Space → Tab, (∀ x, (H x).IsSymm) → (∀ a b, Par.Test fun x => H x a b) →
    HasDerivAt (fun t : ℝ => slowChange c n rb rc ⟨h, y, P, id⟩ ⟨fun x => h x + t • H x, y, P, id⟩) 0 0
  vary_potential : ∀ f : Space → ℝ, Par.Test f → HasDerivAt (fun t : ℝ => slowChange c n rb rc ⟨h, y, P, id⟩ ⟨h, fun x => y x + t * f x, P, id⟩) 0 0
  vary_flux : ∀ Q : Space → Space, Par.Test Q → HasDerivAt (fun t : ℝ => slowChange c n rb rc ⟨h, y, P, id⟩ ⟨h, y, fun x => P x + t • Q x, id⟩) 0 0
  vary_place : ∀ v : Space → Space, Par.Test v → HasDerivAt (fun t : ℝ => slowChange c n rb rc ⟨h, y, P, id⟩ ⟨h, y, P, fun x => x + t • v x⟩) 0 0

/-- U5. Whatever the ten parts of the bending are, with Phi = -h_00/2. (a) To bend all four directions alike by -2 f changes the slow action exactly as Phi -> Phi + f
    changes LCC1's; Lambda enters as evenly spread ordinary matter of density -Lambda/(4 pi G). (b) Where the slow action is stationary, LCC1's action is (isolated body: Lambda = 0, nu = 0) -/
def U5 : Prop := ∀ (c : Par) (lam kap : ℝ) (rb rc : Space → ℝ) (h : Space → Tab) (y : Space → ℝ) (P : Space → Space),
  (∀ x, (h x).IsSymm) → (∀ a b, ∃ K, LipschitzWith K fun x => h x a b) → Par.Class rb rc (fun x => pot (h x)) y P →
  (∀ (Lam nu : ℝ) (f : Space → ℝ), Par.Test f →
    slowChange c ⟨lam, Lam, nu, kap⟩ rb rc ⟨h, y, P, id⟩ ⟨fun x => h x + (-2 * f x) • (1 : Tab), y, P, id⟩ =
      c.change (fun x => rb x - Lam / (4 * Real.pi * c.G)) rc (fun x => pot (h x)) y P (fun x => pot (h x) + f x) y P id) ∧
  (Still c ⟨lam, 0, 0, kap⟩ rb rc h y P → c.Stationary rb rc (fun x => pot (h x)) y P)

/-- U6. And back: LCC1's fields solve the slow equations of the whole metric, with h = -2 Phi in all four directions, so light and matter see one potential;
    and on such metrics the two actions change alike -/
def U6 : Prop := ∀ (c : Par) (lam kap : ℝ) (rb rc phi y : Space → ℝ) (P : Space → Space), Par.Class rb rc phi y P →
  (c.Stationary rb rc phi y P → Still c ⟨lam, 0, 0, kap⟩ rb rc (fun x => (-2 * phi x) • (1 : Tab)) y P) ∧
  ∀ (phi' y' : Space → ℝ) (P' X' : Space → Space), (∃ K, LipschitzWith K phi') →
    slowChange c ⟨lam, 0, 0, kap⟩ rb rc ⟨fun x => (-2 * phi x) • (1 : Tab), y, P, id⟩ ⟨fun x => (-2 * phi' x) • (1 : Tab), y', P', X'⟩ = c.change rb rc phi y P phi' y' P' X'

/-- U7. So the law of galaxies follows from the slow limit of the relativistic action, for a body of any shape, eps included, with no form of the metric assumed -/
def U7 : Prop := ∀ (c : Par) (lam kap : ℝ) (rb rc : Space → ℝ) (h : Space → Tab) (y : Space → ℝ) (P : Space → Space), c.D0 < 1 →
  (∀ x, (h x).IsSymm) → (∀ a b, ∃ K, LipschitzWith K fun x => h x a b) → Par.Class rb rc (fun x => pot (h x)) y P →
  Still c ⟨lam, 0, 0, kap⟩ rb rc h y P →
  ∀ U : Set Space, IsOpen U → (∀ᵐ x, x ∈ U → rc x ≠ 0 ∧ c.edge ≤ ‖gradient (fun z => pot (h z)) x‖) → ∀ f : Space → ℝ, Par.Test f → tsupport f ⊆ U →
    ∫ x, ⟪c.mu (‖gradient (fun z => pot (h z)) x‖ / c.a0) • gradient (fun z => pot (h z)) x, gradient f x⟫ = -(4 * Real.pi * c.G) * ∫ x, rb x * f x

/-! ## F. A bit that moves. sg = 1/c; T is everyday time, so x0 = T/sg -/

/-- dx/dT of a bit on the path X -/
noncomputable def way (sg : ℝ) (X : ℝ → Space) (T : ℝ) : Fin 4 → ℝ := Fin.cons (1 / sg) fun i : Fin 3 => deriv X T i
/-- a bit of unit charge, state f, warmth u: its action per everyday time, on the path X, in the metric g -/
noncomputable def run (f u kap sg : ℝ) (g : Space → Tab) (y : Space → ℝ) (X : ℝ → Space) (T : ℝ) : ℝ :=
  -((1 + u) * √(-pair (g (X T)) (way sg X T) (way sg X T))) - (f * y (X T) + kap) * lapse (g (X T)) * (1 / sg)
/-- Newton's: motion energy less the potentials -/
noncomputable def slowRun (f : ℝ) (Phi y : Space → ℝ) (X : ℝ → Space) (T : ℝ) : ℝ := ‖deriv X T‖ ^ 2 / 2 - Phi (X T) - f * y (X T)

/-- U8. The slow limit of a moving bit, and its path: X'' = -grad Phi - f grad y. Free charge (f = 0) falls as ordinary matter does -/
def U8 : Prop :=
  (∀ (f u kap a b : ℝ) (h : Space → Tab) (y : Space → ℝ) (X X' : ℝ → Space), a ≤ b → (∀ i j, Continuous fun x => h x i j) → Continuous y → ContDiff ℝ 1 X → ContDiff ℝ 1 X' →
    ∀ err : ℝ, 0 < err → ∃ del : ℝ, 0 < del ∧ ∀ sg : ℝ, 0 < sg → sg < del →
      abs ((∫ T in a..b, (run f (sg ^ 2 * u) (sg ^ 2 * kap) sg (fun x => eta + sg ^ 2 • h x) (fun x => sg ^ 2 * y x) X' T
          - run f (sg ^ 2 * u) (sg ^ 2 * kap) sg (fun x => eta + sg ^ 2 • h x) (fun x => sg ^ 2 * y x) X T)) / sg
        - ∫ T in a..b, (slowRun f (fun x => pot (h x)) y X' T - slowRun f (fun x => pot (h x)) y X T)) < err) ∧
  ∀ (f a b : ℝ) (Phi y : Space → ℝ) (X : ℝ → Space), a < b → ContDiff ℝ 1 Phi → ContDiff ℝ 1 y → ContDiff ℝ 2 X →
    ((∀ w : ℝ → Space, ContDiff ℝ ∞ w → HasCompactSupport w → tsupport w ⊆ Ioo a b →
        HasDerivAt (fun t : ℝ => ∫ T in a..b, slowRun f Phi y (fun T => X T + t • w T) T) 0 0) ↔
      ∀ T ∈ Ioo a b, deriv (deriv X) T = -gradient Phi (X T) - f • gradient y (X T))

end LCC2
