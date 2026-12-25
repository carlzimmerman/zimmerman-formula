import LCC3_Statement
/-! LCC7, frozen statements: ripples of push and clock of any size, from RFM3's relativistic action on flat space-time. Nothing is proved here: every `def S... : Prop` is a target.
c = 1, signs (- + + +). A plane ripple depends on t, which numbers the clock's slices, and on the place z it runs along. The metric is held flat: how gravity answers the ripple is not in here.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC7
open LCC1 LCC2 LCC3

/-! ## A. A plane ripple, and what the relativistic action says about it -/

/-- slopes of a function of t and z -/
noncomputable def dt (f : ℝ → ℝ → ℝ) (t z : ℝ) : ℝ := deriv (fun r => f r z) t
noncomputable def dz (f : ℝ → ℝ → ℝ) (t z : ℝ) : ℝ := deriv (f t) z

/-- the direction z -/
noncomputable def up : Space := EuclideanSpace.single 2 1

/-- T t z: the time at which slice t passes the place z, so dT/dt is the clock's rate N; y: potential of the push, less an even slope b across; P: flux of the push in the slice -/
structure Plane where
  T : ℝ → ℝ → ℝ
  y : ℝ → ℝ → ℝ
  P : ℝ → ℝ → Space

/-- the whole slope of the push's potential -/
noncomputable def grade (b : Space) (F : Plane) (t z : ℝ) : Space := b + dz F.y t z • up
/-- the spreading of the slices -/
noncomputable def theta (F : Plane) : ℝ → ℝ → ℝ := dz (dz F.T)

/-- flat space-time, told in the numbers (t, x, x', z) -/
noncomputable def told (T : ℝ → ℝ → ℝ) (e : Event) : Tab :=
  let J : Tab := Matrix.of fun a c => D c (fun x => if a = 0 then T (x 0) (x 3) else x a) e
  J.transpose * eta * J

/-- the ripple as fields of RFM3's action (LCC3's `dens`), far from matter and charge, the threshold read at the mean charge mu0 -/
noncomputable def world (mu0 : ℝ) (b : Space) (F : Plane) : World 0 where
  g := told F.T
  y e := ⟪b, place e⟫ + F.y (e 0) (e 3)
  nu _ := 0
  kap _ := 0
  mu _ := mu0
  P e := F.P (e 0) (e 3)
  Q _ := 0
  Z _ := 0
  Xi _ := 0
  v := Fin.elim0

/-- the part of clock and push, per dt dz. q = 1: all of it. q = 0: without what the tilt dT/dz of the slices does by itself -/
noncomputable def act (c : Par) (lam q : ℝ) (b : Space) (F : Plane) (t z : ℝ) : ℝ :=
  dt F.T t z * (⟪F.P t z, grade b F t z⟫ - c.W (√((F.P t z) 0 ^ 2 + (F.P t z) 1 ^ 2 + (1 - q * dz F.T t z ^ 2) * (F.P t z) 2 ^ 2))
    - lam / (16 * Real.pi * c.G) * dz (fun t z => dz F.T t z / √(1 - q * dz F.T t z ^ 2)) t z ^ 2)

/-- the same ripple, d times as long and d^2 times as slow: same N, same slopes, same theta -/
noncomputable def short (d : ℝ) (F : Plane) : Plane where
  T t z := d ^ 2 * F.T (t / d ^ 2) (z / d)
  y t z := d * F.y (t / d ^ 2) (z / d)
  P t z := F.P (t / d ^ 2) (z / d)

/-- the change of the ripple's action (q = 0) from one ripple to another -/
noncomputable def change (c : Par) (lam : ℝ) (b : Space) (F F' : Plane) : ℝ := ∫ p : ℝ × ℝ, (act c lam 0 b F' p.1 p.2 - act c lam 0 b F p.1 p.2)

/-- smooth enough at the times J. The slope of y may have kinks: they form where the push passes its threshold -/
structure Smooth (J : Set ℝ) (F : Plane) : Prop where
  T : ContDiffOn ℝ 3 (Function.uncurry F.T) (J ×ˢ univ)
  y : ContDiffOn ℝ 1 (Function.uncurry F.y) (J ×ˢ univ)
  P : ContinuousOn (Function.uncurry F.P) (J ×ˢ univ)

/-- S1. WHERE THE RIPPLE'S ACTION COMES FROM. (a) On flat space-time RFM3's action is gravity's and Lambda's part plus `act` with q = 1, exactly.
    (b) To make a ripple shorter by d is to put d^2 for q. (c) So for ripples ever shorter the action changes as the one with q = 0 does -/
def S1 : Prop :=
  (∀ (w : Law) (K : Fin 0 → Kind) (mu0 : ℝ) (b : Space) (F : Plane) (e : Event), ContDiffAt ℝ 2 (Function.uncurry F.T) (e 0, e 3) → DifferentiableAt ℝ (Function.uncurry F.y) (e 0, e 3) →
    0 < dt F.T (e 0) (e 3) → |dz F.T (e 0) (e 3)| < 1 →
    dens w K (world mu0 b F) e = (Lag (told F.T e) (slopes (told F.T) e) - 2 * w.Lam * vol (told F.T e)) / (16 * Real.pi * w.c.G) + act (w.par mu0) w.lam 1 b F (e 0) (e 3)) ∧
  (∀ (c : Par) (lam d : ℝ) (b : Space) (F : Plane) (t z : ℝ), 0 < d → act c lam 1 b (short d F) (d ^ 2 * t) (d * z) = act c lam (d ^ 2) b F t z) ∧
  ∀ (c : Par) (lam : ℝ) (b : Space) (J : Set ℝ) (F F' : Plane) (C : Set (ℝ × ℝ)), IsOpen J → Smooth J F → Smooth J F' → IsCompact C → C ⊆ J ×ˢ univ →
    (∀ p, p ∉ C → F'.T p.1 p.2 = F.T p.1 p.2 ∧ F'.y p.1 p.2 = F.y p.1 p.2 ∧ F'.P p.1 p.2 = F.P p.1 p.2) →
    Tendsto (fun q => ∫ p : ℝ × ℝ, (act c lam q b F' p.1 p.2 - act c lam q b F p.1 p.2)) (𝓝 0) (𝓝 (change c lam b F F'))

/-! ## B. The equations of ripples of any size -/

/-- a change of a field: twice smooth, zero outside a bounded piece, within the times J -/
def Test (J : Set ℝ) {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (f : ℝ → ℝ → E) : Prop :=
  ContDiff ℝ 2 (Function.uncurry f) ∧ HasCompactSupport (Function.uncurry f) ∧ ∀ p ∈ tsupport (Function.uncurry f), p.1 ∈ J

/-- the action does not change to first order when the clock's reading, the push's potential or its flux is changed -/
structure Rides (c : Par) (lam : ℝ) (b : Space) (J : Set ℝ) (F : Plane) : Prop where
  clock : ∀ f : ℝ → ℝ → ℝ, Test J f → HasDerivAt (fun r : ℝ => change c lam b F { F with T := fun t z => F.T t z + r * f t z }) 0 0
  potential : ∀ f : ℝ → ℝ → ℝ, Test J f → HasDerivAt (fun r : ℝ => change c lam b F { F with y := fun t z => F.y t z + r * f t z }) 0 0
  flux : ∀ V : ℝ → ℝ → Space, Test J V → HasDerivAt (fun r : ℝ => change c lam b F { F with P := fun t z => F.P t z + r • V t z }) 0 0

/-- a ripple of any size: the clock runs forward everywhere, and nowhere has the push let go along z. Nothing is taken to be small -/
structure Ripple (b : Space) (J : Set ℝ) (F : Plane) : Prop extends Smooth J F where
  across : b 2 = 0
  runs : ∀ t ∈ J, ∀ z, 0 < dt F.T t z
  pulls : ∀ t ∈ J, ∀ z, 0 < dz F.y t z

/-- the equations: slope and flux belong together by the push's rule; N P_z is the same everywhere in a slice; and so is N P_z dy/dt + (lam/8 pi G) N^2 dtheta/dz -/
structure Obeys (c : Par) (lam : ℝ) (b : Space) (J : Set ℝ) (F : Plane) : Prop where
  push : ∀ t ∈ J, ∀ z, grade b F t z = c.w (F.P t z)
  flux : ∀ t ∈ J, ∀ z z', dt F.T t z * (F.P t z) 2 = dt F.T t z' * (F.P t z') 2
  clock : ∀ t ∈ J, ∀ z z', dt F.T t z * (F.P t z) 2 * dt F.y t z + lam / (8 * Real.pi * c.G) * dt F.T t z ^ 2 * dz (theta F) t z
    = dt F.T t z' * (F.P t z') 2 * dt F.y t z' + lam / (8 * Real.pi * c.G) * dt F.T t z' ^ 2 * dz (theta F) t z'

/-- S2. THE EQUATIONS OF RIPPLES OF ANY SIZE: the action allows a ripple if and only if they hold. And where y is twice smooth they are RSG1's: dtheta/dt = N'' and Q ds/dt = -(lam/8 pi G) (N^2 theta')' -/
def S2 : Prop := ∀ (c : Par) (lam : ℝ) (b : Space) (J : Set ℝ) (F : Plane), IsOpen J → Ripple b J F →
  (Rides c lam b J F ↔ Obeys c lam b J F) ∧ (∀ t ∈ J, ∀ z, dt (theta F) t z = dz (dz (dt F.T)) t z) ∧
  (Obeys c lam b J F → ContDiffOn ℝ 2 (Function.uncurry F.y) (J ×ˢ univ) → ∀ t ∈ J, ∀ z,
    dt F.T t z * (F.P t z) 2 * dt (dz F.y) t z = -(lam / (8 * Real.pi * c.G) * dz (fun t z => dt F.T t z ^ 2 * dz (theta F) t z) t z))

/-! ## C. A quantity that can only rise -/

/-- the ripple repeats after the length L -/
structure Ring (L : ℝ) (J : Set ℝ) (F : Plane) : Prop where
  pos : 0 < L
  rate : ∀ t ∈ J, ∀ z, dt F.T t (z + L) = dt F.T t z
  slope : ∀ t ∈ J, ∀ z, dz F.y t (z + L) = dz F.y t z
  spread : ∀ t ∈ J, ∀ z, theta F t (z + L) = theta F t z

noncomputable def mean (L : ℝ) (f : ℝ → ℝ) : ℝ := (∫ z in (0 : ℝ)..L, f z) / L
/-- theta times slope, both counted from their means, summed over the ring -/
noncomputable def lift (L : ℝ) (F : Plane) (t : ℝ) : ℝ := ∫ z in (0 : ℝ)..L, (theta F t z - mean L (theta F t)) * (dz F.y t z - mean L (dz F.y t))
/-- its two sources -/
noncomputable def bow (L : ℝ) (F : Plane) (t : ℝ) : ℝ := ∫ z in (0 : ℝ)..L, dz (dz (dt F.T)) t z * dz F.y t z
noncomputable def shear (c : Par) (lam L : ℝ) (F : Plane) (t : ℝ) : ℝ := lam / (8 * Real.pi * c.G) * ∫ z in (0 : ℝ)..L, dt F.T t z / (F.P t z) 2 * dz (theta F) t z ^ 2

/-- S3. IT CAN ONLY RISE, whatever the size of the ripple; the mean slope and the mean theta stay -/
def S3 : Prop := ∀ (c : Par) (lam : ℝ) (b : Space) (J : Set ℝ) (F : Plane) (L : ℝ), IsOpen J → 0 ≤ lam → Ripple b J F → Obeys c lam b J F → Ring L J F → ∀ t ∈ J,
  HasDerivAt (lift L F) (bow L F t + shear c lam L F t) t ∧ 0 ≤ bow L F t ∧ 0 ≤ shear c lam L F t ∧
  HasDerivAt (fun t => mean L (dz F.y t)) 0 t ∧ HasDerivAt (fun t => mean L (theta F t)) 0 t

/-- S4. NO RINGING, NO STANDING, NO TRAVELLING. If the ripple of one time is there again at a later time, in its place, moved by any length, or mirrored, there was no ripple:
    from the first time to the second everything is even and stays as it is -/
def S4 : Prop := ∀ (c : Par) (lam : ℝ) (b : Space) (J : Set ℝ) (F : Plane) (L t0 t1 a : ℝ), IsOpen J → 0 < lam → Ripple b J F → Obeys c lam b J F → Ring L J F → t0 < t1 → Icc t0 t1 ⊆ J →
  ((∀ z, dz F.y t1 z = dz F.y t0 (z + a) ∧ theta F t1 z = theta F t0 (z + a)) ∨ ∀ z, dz F.y t1 z = dz F.y t0 (a - z) ∧ theta F t1 z = theta F t0 (a - z)) →
  ∀ t ∈ Icc t0 t1, ∀ z, dt F.T t z = dt F.T t 0 ∧ dz F.y t z = dz F.y t0 0 ∧ theta F t z = theta F t0 0

/-! ## D. How long it can last -/

/-- the flux that belongs to a whole slope S -/
noncomputable def most (c : Par) (S : ℝ) : ℝ := c.a0 / (4 * Real.pi * c.G) * flux c.D0 c.eps (S / c.a0)
/-- the slices are numbered so that N P_z = Q at all times: t is the time of a clock where the flux is Q; and the push is nowhere steeper than S -/
structure Within (b : Space) (F : Plane) (Q S : ℝ) (I : Set ℝ) : Prop where
  even : ∀ t ∈ I, ∀ z, dt F.T t z * (F.P t z) 2 = Q
  steep : ∀ t ∈ I, ∀ z, ‖grade b F t z‖ ≤ S
/-- m: the mean slope -/
noncomputable def reach (c : Par) (lam L m Q S : ℝ) : ℝ := 32 * Real.pi * c.G * m ^ 2 * L ^ 3 * most c S ^ 2 / (lam * Q)

/-- S5. A RISING RIPPLE ENDS. Once the quantity is above zero, the ripple cannot go on past a time that is written down, unless the push gets steeper than S, however large S is chosen -/
def S5 : Prop := ∀ (c : Par) (lam : ℝ) (b : Space) (J : Set ℝ) (F : Plane) (L Q S t0 t1 : ℝ), IsOpen J → 0 < lam → Ripple b J F → Obeys c lam b J F → Ring L J F → t0 ≤ t1 → Icc t0 t1 ⊆ J →
  Within b F Q S (Icc t0 t1) → 0 < lift L F t0 → t1 - t0 < reach c lam L (mean L (dz F.y t0)) Q S / lift L F t0

/-- S6. NO SETTLING BUT DYING OUT. (a) A ripple that lasts for ever with bounded slopes has the quantity below zero at all times, going to zero, and all that drives it, summed over all later time, goes to zero: it dies out.
    (b) A ripple with bounded slopes that was always there and always will be is no ripple -/
def S6 : Prop :=
  (∀ (c : Par) (lam : ℝ) (b : Space) (J : Set ℝ) (F : Plane) (L Q S t0 : ℝ), IsOpen J → 0 < lam → Ripple b J F → Obeys c lam b J F → Ring L J F → Ici t0 ⊆ J → Within b F Q S (Ici t0) →
    ∀ t, t0 < t → lift L F t ≤ 0 ∧ -(reach c lam L (mean L (dz F.y t0)) Q S / (t - t0)) ≤ lift L F t ∧
      ∀ t', t ≤ t' → ∫ r in t..t', (bow L F r + shear c lam L F r) ≤ reach c lam L (mean L (dz F.y t0)) Q S / (t - t0)) ∧
  ∀ (c : Par) (lam : ℝ) (b : Space) (F : Plane) (L Q S : ℝ), 0 < lam → Ripple b univ F → Obeys c lam b univ F → Ring L univ F → Within b F Q S univ →
    ∀ t z, dt F.T t z = dt F.T 0 0 ∧ dz F.y t z = dz F.y 0 0 ∧ theta F t z = theta F 0 0

/-! ## E. The same on a ring of cells, as the programs of RSG1 run it -/

/-- a rule of push, flux p x for the slope x along the ripple -/
structure Rule (p : ℝ → ℝ) : Prop where
  pos : ∀ x, 0 < x → 0 < p x
  up : StrictMonoOn p (Ioi 0)
  lip : LocallyLipschitzOn (Ioi 0) p

/-- the rule on record, with the even slope b across -/
noncomputable def along (c : Par) (b : Space) (x : ℝ) : ℝ := most c (√(‖b‖ ^ 2 + x ^ 2)) / √(‖b‖ ^ 2 + x ^ 2) * x

/-- x i, th i: slope and theta of cell i; h: size of a cell; K = lam/(8 pi G); the clock's rate is Q/p; between two cells N^2 is the product of theirs -/
structure Cells {n : ℕ} [NeZero n] (p : ℝ → ℝ) (K Q h : ℝ) (I : Set ℝ) (x th : ℝ → Fin n → ℝ) : Prop where
  pulls : ∀ t ∈ I, ∀ i, 0 < x t i
  slope : ∀ t ∈ I, ∀ i, HasDerivAt (fun r => x r i)
    (-(K / Q * (Q / p (x t i) * (Q / p (x t (i + 1))) * (th t (i + 1) - th t i) - Q / p (x t (i - 1)) * (Q / p (x t i)) * (th t i - th t (i - 1))) / h ^ 2)) t
  spread : ∀ t ∈ I, ∀ i, HasDerivAt (fun r => th r i) ((Q / p (x t (i + 1)) - 2 * (Q / p (x t i)) + Q / p (x t (i - 1))) / h ^ 2) t

/-- theta times slope, counted from the means, summed over the cells -/
noncomputable def climb {n : ℕ} (x th : Fin n → ℝ) : ℝ := ∑ i, (th i - (∑ j, th j) / n) * (x i - (∑ j, x j) / n)

/-- S7. (a) The push's rule on record is such a rule, and it is the one of S2. For every such rule, any number of cells: (b) every start runs for some time;
    (c) what returns was at rest; (d) a start with the quantity above zero cannot last past a time that is written down, with no condition on the slopes -/
def S7 : Prop :=
  (∀ (c : Par) (b : Space), b 2 = 0 → Rule (along c b) ∧ ∀ (P : Space) (x : ℝ), 0 < x → b + x • up = c.w P → P 2 = along c b x) ∧
  ∀ (n : ℕ) [NeZero n] (p : ℝ → ℝ) (K Q h : ℝ), Rule p → 0 < K → 0 < Q → 0 < h →
    (∀ x0 th0 : Fin n → ℝ, (∀ i, 0 < x0 i) → ∃ r > 0, ∃ x th : ℝ → Fin n → ℝ, x 0 = x0 ∧ th 0 = th0 ∧ Cells p K Q h (Ioo (-r) r) x th) ∧
    ∀ (x th : ℝ → Fin n → ℝ) (t0 t1 : ℝ), Cells p K Q h (Icc t0 t1) x th →
      (t0 < t1 → x t1 = x t0 → th t1 = th t0 → ∀ t ∈ Icc t0 t1, ∀ i, x t i = x t0 0 ∧ th t i = th t0 0) ∧
      (t0 ≤ t1 → 0 < climb (x t0) (th t0) → t1 - t0 < 4 * (∑ i, x t0 i) ^ 2 * n * h ^ 2 * p (∑ i, x t0 i) ^ 2 / (K * Q * climb (x t0) (th t0)))

end LCC7
