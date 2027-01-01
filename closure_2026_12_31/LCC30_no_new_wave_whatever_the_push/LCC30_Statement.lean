import LCC1_Statement
/-! LCC30, frozen statements, first part: one slice of space-time, closed (a box whose opposite faces are one), its shape h and the clock's rate N any smooth ones. However many kinds of calm cold charge there are, each with a push of its own,
and whatever local energy W of all their pulls stands in the action: the pulls and the pushes are fixed slice by slice. They bring nothing that could run on its own.
Nothing is proved here: every `def T... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
open MeasureTheory Set
open scoped ContDiff RealInnerProductSpace
namespace LCC30
open LCC1

/-! ## A. The slice -/

/-- a place of the slice, by its three coordinates -/
abbrev Pt := Fin 3 → ℝ
/-- the closed box of side L -/
def box (L : ℝ) : Set Pt := Icc 0 fun _ => L
/-- opposite faces of the box are one -/
def Glued {E : Type*} (L : ℝ) (f : Pt → E) : Prop := ∀ (x : Pt) (i : Fin 3), f (x + L • Pi.single i 1) = f x
/-- a smooth field on the closed slice -/
structure Field (L : ℝ) (f : Pt → ℝ) : Prop where
  smooth : ContDiff ℝ ∞ f
  glued : Glued L f
/-- D_m f, the slope in the slice, by its three coordinates -/
noncomputable def slope (f : Pt → ℝ) (x : Pt) : Space := WithLp.toLp 2 fun i => fderiv ℝ f x (Pi.single i 1)
abbrev Tab := Matrix (Fin 3) (Fin 3) ℝ
/-- the shape of the slice: any smooth positive h_mn that closes -/
structure Shape (L : ℝ) (h : Pt → Tab) : Prop where
  smooth : ∀ i j, ContDiff ℝ ∞ fun x => h x i j
  glued : Glued L h
  pos : ∀ x, (h x).PosDef
/-- the clock's rate: any smooth positive N that closes -/
structure Rate (L : ℝ) (N : Pt → ℝ) : Prop where
  smooth : ContDiff ℝ ∞ N
  glued : Glued L N
  pos : ∀ x, 0 < N x
/-- sqrt(h), and p^m q_m with the index raised by h -/
noncomputable def root (h : Pt → Tab) (x : Pt) : ℝ := √(h x).det
noncomputable def dot (h : Pt → Tab) (x : Pt) (p q : Space) : ℝ := ∑ i, ∑ j, (h x)⁻¹ i j * p i * q j

/-! ## B. The push's part of the action -/

variable {ι : Type} [Fintype ι]

/-- W, ANY local energy of all the pulls at a place: it reads the place x and the pulls p i there, of every kind i; once differentiable in the pulls, with a slope that has no jump -/
structure Local (W : Pt → (ι → Space) → ℝ) : Prop where
  cont : Continuous fun z : Pt × (ι → Space) => W z.1 z.2
  once : ∀ x, Differentiable ℝ (W x)
  slope : Continuous fun z : Pt × (ι → Space) => fderiv ℝ (W z.1) z.2

/-- per coordinate volume: sqrt(-g) { Sum_i [ P_i^m (D_m y_i + y_i a_m) + nu_i y_i ] - W(P) } and the coupling of the charge, with sqrt(-g) = N sqrt(h), a_m = D_m ln N.
    rho i: how much charge of kind i there is per coordinate volume; it couples to y_i, by its own clock, which runs there at the rate N. nu i: one number for the whole slice -/
noncomputable def dens (h : Pt → Tab) (N : Pt → ℝ) (W : Pt → (ι → Space) → ℝ) (rho : ι → Pt → ℝ) (P : ι → Pt → Space) (y : ι → Pt → ℝ) (nu : ι → ℝ) (x : Pt) : ℝ :=
  N x * root h x * ((∑ i, (dot h x (P i x) (slope (y i) x + y i x • slope (fun z => Real.log (N z)) x) + nu i * y i x)) - W x fun i => P i x) - ∑ i, rho i x * (N x * y i x)
/-- THE ACTION of one slice, push and coupling: the pull P_i of the charge is the slope of a potential chi_i -/
noncomputable def act (L : ℝ) (h : Pt → Tab) (N : Pt → ℝ) (W : Pt → (ι → Space) → ℝ) (rho chi y : ι → Pt → ℝ) (nu : ι → ℝ) : ℝ :=
  ∫ x in box L, dens h N W rho (fun i => slope (chi i)) y nu x

/-- fields, with s times a change -/
def plus (y f : ι → Pt → ℝ) (s : ℝ) : ι → Pt → ℝ := fun i x => y i x + s * f i x
/-- the action does not change to first order when the pushes y are changed -/
def StillY (L : ℝ) (h : Pt → Tab) (N : Pt → ℝ) (W : Pt → (ι → Space) → ℝ) (rho chi y : ι → Pt → ℝ) (nu : ι → ℝ) : Prop :=
  ∀ f : ι → Pt → ℝ, (∀ i, Field L (f i)) → HasDerivAt (fun s => act L h N W rho chi (plus y f s) nu) 0 0
/-- ... when the potentials chi are changed -/
def StillC (L : ℝ) (h : Pt → Tab) (N : Pt → ℝ) (W : Pt → (ι → Space) → ℝ) (rho chi y : ι → Pt → ℝ) (nu : ι → ℝ) : Prop :=
  ∀ f : ι → Pt → ℝ, (∀ i, Field L (f i)) → HasDerivAt (fun s => act L h N W rho (plus chi f s) y nu) 0 0
/-- ... when the numbers nu are changed -/
def StillN (L : ℝ) (h : Pt → Tab) (N : Pt → ℝ) (W : Pt → (ι → Space) → ℝ) (rho chi y : ι → Pt → ℝ) (nu : ι → ℝ) : Prop :=
  ∀ n : ι → ℝ, HasDerivAt (fun s : ℝ => act L h N W rho chi y fun i => nu i + s * n i) 0 0

/-! ## C. The targets T1 to T3 -/

/-- T1. THE PULLS ARE FIXED BY THE CHARGES, AND THE CLOCK'S RATE DOES NOT ENTER. (a) nu i is the mean of the charge. (b) What serves with one clock's rate N, one law W and one set of pushes y serves with every other.
    (c) Two answers for the same charges on the same slice, each with a clock's rate, a law and pushes of its own, have the same numbers nu and the same pulls everywhere -/
def T1 : Prop := ∀ (ι : Type) [Fintype ι] (L : ℝ) (h : Pt → Tab) (rho : ι → Pt → ℝ) (N N' : Pt → ℝ) (W W' : Pt → (ι → Space) → ℝ) (chi chi' y y' : ι → Pt → ℝ) (nu nu' : ι → ℝ),
  0 < L → Shape L h → (∀ i, Continuous (rho i)) → Rate L N → Rate L N' → Local W → Local W' → (∀ i, Field L (chi i) ∧ Field L (chi' i) ∧ Field L (y i) ∧ Field L (y' i)) →
  StillY L h N W rho chi y nu →
  (∀ i, nu i * ∫ x in box L, root h x = ∫ x in box L, rho i x) ∧ StillY L h N' W' rho chi y' nu ∧
  (StillY L h N' W' rho chi' y' nu' → nu' = nu ∧ ∀ i x, slope (chi' i) x = slope (chi i) x)

/-- T2. WHAT IS LEFT OF THE PUSH'S PART. With the pulls so fixed, the push's part of the action and the coupling together are - Int N W sqrt(h): no y is left in it, and it is linear in the clock's rate -/
def T2 : Prop := ∀ (ι : Type) [Fintype ι] (L : ℝ) (h : Pt → Tab) (rho : ι → Pt → ℝ) (N N' : Pt → ℝ) (W : Pt → (ι → Space) → ℝ) (chi y y' y'' : ι → Pt → ℝ) (nu : ι → ℝ),
  0 < L → Shape L h → (∀ i, Continuous (rho i)) → Rate L N → Rate L N' → Local W → (∀ i, Field L (chi i) ∧ Field L (y i) ∧ Field L (y' i) ∧ Field L (y'' i)) →
  StillY L h N W rho chi y nu →
  act L h N W rho chi y nu = -∫ x in box L, root h x * N x * W x (fun i => slope (chi i) x) ∧
  act L h (fun x => N x + N' x) W rho chi y'' nu = act L h N W rho chi y nu + act L h N' W rho chi y' nu

/-- T3. THE PUSHES ARE FIXED. Given the clock's rate N, two answers for the same charges have the same slopes of every Y_i = N y_i, for every W; and, with their even parts held to nothing as the numbers nu do, the same pushes -/
def T3 : Prop := ∀ (ι : Type) [Fintype ι] (L : ℝ) (h : Pt → Tab) (rho : ι → Pt → ℝ) (N : Pt → ℝ) (W : Pt → (ι → Space) → ℝ) (chi chi' y y' : ι → Pt → ℝ) (nu nu' : ι → ℝ),
  0 < L → Shape L h → (∀ i, Continuous (rho i)) → Rate L N → Local W → (∀ i, Field L (chi i) ∧ Field L (chi' i) ∧ Field L (y i) ∧ Field L (y' i)) →
  StillY L h N W rho chi y nu → StillC L h N W rho chi y nu → StillY L h N W rho chi' y' nu' → StillC L h N W rho chi' y' nu' →
  (∀ i x, slope (fun z => N z * y' i z) x = slope (fun z => N z * y i z) x) ∧ (StillN L h N W rho chi y nu → StillN L h N W rho chi' y' nu' → y' = y)

/-! ## D. The law of the working programs -/

/-- the step of the bonus: nothing up to half the door, one from the door on -/
noncomputable def S (t : ℝ) : ℝ := if t ≤ 1 / 2 then 0 else if 1 ≤ t then 1 else 3 * (2 * t - 1) ^ 2 - 2 * (2 * t - 1) ^ 3
/-- charge per area at the door, a0 D0/(4 pi G), and the size of the bonus b, a0^2 b/(4 pi G) -/
noncomputable def door (c : Par) : ℝ := c.a0 * c.D0 / (4 * Real.pi * c.G)
noncomputable def bonus (c : Par) (b : ℝ) : ℝ := c.a0 ^ 2 * b / (4 * Real.pi * c.G)
/-- W = U(|D_0|) + Sum_k [ U(|D_0 + D_k|) - U(|D_0|) - b S(|D_k|/D0) ], the loose charge (`none`) and one halo for each k; told by the pulls p = D a0/(4 pi G), so that a0^2/(4 pi G) U is LCC1's `W` -/
noncomputable def lawR (c : Par) (b : ℝ) (κ : Type) [Fintype κ] (p : Option κ → Space) : ℝ :=
  c.W ‖p none‖ + ∑ k, (c.W ‖p none + p (some k)‖ - c.W ‖p none‖ - bonus c b * S (‖p (some k)‖ / door c))
/-- F, the energy of the pulls in the law, by the clock -/
noncomputable def energy (L : ℝ) (N : Pt → ℝ) (W : Pt → (ι → Space) → ℝ) (chi : ι → Pt → ℝ) : ℝ := ∫ x in box L, N x * W x fun i => slope (chi i) x
/-- a flat slice; a clock that runs alike everywhere -/
def flat : Pt → Tab := fun _ => 1
def alike : Pt → ℝ := fun _ => 1
/-- a bit: a smooth lump eta of charge, as small as you like, with the pull (slope of beta) that it has alone; n is its mean -/
structure Bit (L : ℝ) (eta beta : Pt → ℝ) (n : ℝ) : Prop where
  lump : Field L eta
  pull : Field L beta
  source : ∀ f, Field L f → ∫ x in box L, (⟪slope beta x, slope f x⟫ + n * f x - eta x * f x) = 0

/-- T5a. The law of the programs is one of these W: T1 to T3 hold for it -/
def T5a : Prop := ∀ (c : Par) (b : ℝ) (κ : Type) [Fintype κ], Local fun _ : Pt => lawR c b κ

/-- T5b. THE SLOPE OF F IN THE PLACE OF A BIT IS THE SLOPE OF ITS PUSH, for every law, for loose and for settled charge: m of the lump eta, of kind i, is moved by s d; chiS s are the potentials of all charge then. F changes with s as m times the slope of y_i along d, taken over the lump -/
def T5b : Prop := ∀ (ι : Type) [Fintype ι] [DecidableEq ι] (L m n : ℝ) (W : Pt → (ι → Space) → ℝ) (rho chi y : ι → Pt → ℝ) (nu : ι → ℝ) (i : ι) (eta beta : Pt → ℝ) (d : Pt) (chiS : ℝ → ι → Pt → ℝ) (nuS : ℝ → ι → ℝ),
  0 < L → (∀ j, Continuous (rho j)) → Local W → (∀ j, Field L (chi j) ∧ Field L (y j)) → StillY L flat alike W rho chi y nu → StillC L flat alike W rho chi y nu → Bit L eta beta n →
  (∀ s, (∀ j, Field L (chiS s j)) ∧ StillY L flat alike W (fun j x => rho j x + if j = i then m * (eta (x - s • d) - eta x) else 0) (chiS s) y (nuS s)) →
  HasDerivAt (fun s => energy L alike W (chiS s)) (m * ∫ x in box L, eta x * ∑ k, d k * slope (y i) x k) 0

/-- T5c. A BIT THAT CHANGES ITS KIND: s times the lump eta goes from kind j to kind k. F changes with s as y_k - y_j, taken over the lump. (The even part of each y is held to nothing, as the numbers nu do: F7 shows that this is needed) -/
def T5c : Prop := ∀ (ι : Type) [Fintype ι] [DecidableEq ι] (L n : ℝ) (W : Pt → (ι → Space) → ℝ) (rho chi y : ι → Pt → ℝ) (nu : ι → ℝ) (j k : ι) (eta beta : Pt → ℝ) (chiS : ℝ → ι → Pt → ℝ) (nuS : ℝ → ι → ℝ),
  0 < L → (∀ l, Continuous (rho l)) → Local W → (∀ l, Field L (chi l) ∧ Field L (y l)) → StillY L flat alike W rho chi y nu → StillC L flat alike W rho chi y nu → StillN L flat alike W rho chi y nu → Bit L eta beta n →
  (∀ s, (∀ l, Field L (chiS s l)) ∧ StillY L flat alike W (fun l x => rho l x + s * ((if l = k then eta x else 0) - if l = j then eta x else 0)) (chiS s) y (nuS s)) →
  HasDerivAt (fun s => energy L alike W (chiS s)) (∫ x in box L, eta x * (y k x - y j x)) 0

/-- the charges of the kinds κ, and of more kinds μ, which have none -/
def more {κ μ : Type} (rho : Option κ → Pt → ℝ) : Option (κ ⊕ μ) → Pt → ℝ
  | none => rho none
  | some (.inl k) => rho (some k)
  | some (.inr _) => fun _ => 0
/-- T5d. A HALO WITHOUT CHARGE IS INVISIBLE: with any number of empty kinds μ added, F is the same and so is the slope of every push -/
def T5d : Prop := ∀ (c : Par) (b L : ℝ) (κ μ : Type) [Fintype κ] [Fintype μ] (N : Pt → ℝ) (rho chi y : Option κ → Pt → ℝ) (nu : Option κ → ℝ) (chi' y' : Option (κ ⊕ μ) → Pt → ℝ) (nu' : Option (κ ⊕ μ) → ℝ),
  0 < L → (∀ i, Continuous (rho i)) → Rate L N → (∀ i, Field L (chi i) ∧ Field L (y i)) → (∀ i, Field L (chi' i) ∧ Field L (y' i)) →
  StillY L flat N (fun _ => lawR c b κ) rho chi y nu → StillC L flat N (fun _ => lawR c b κ) rho chi y nu →
  StillY L flat N (fun _ => lawR c b (κ ⊕ μ)) (more rho) chi' y' nu' → StillC L flat N (fun _ => lawR c b (κ ⊕ μ)) (more rho) chi' y' nu' →
  energy L N (fun _ => lawR c b (κ ⊕ μ)) chi' = energy L N (fun _ => lawR c b κ) chi ∧
  ∀ (i : Option κ) x, slope (fun z => N z * y' (i.map Sum.inl) z) x = slope (fun z => N z * y i z) x

/-- the pulls where one halo alone has charge -/
def alone (p : Space) : Option Unit → Space
  | none => 0
  | some _ => p
/-- one halo at rest round a body, in open space: gravity; the pull P starts on the halo's charge; the push is the one that the law of the programs gives; the halo's charge is at rest -/
structure Halo (c : Par) (b : ℝ) (rb rc : Space → ℝ) (phi y : Space → ℝ) (P : Space → Space) : Prop where
  fields : Par.Class rb rc phi y P
  gravity : ∀ f : Space → ℝ, Par.Test f → ∫ x, ⟪gradient phi x, gradient f x⟫ = -(4 * Real.pi * c.G) * ∫ x, (rb x + rc x) * f x
  source : ∀ f : Space → ℝ, Par.Test f → ∫ x, ⟪P x, gradient f x⟫ = ∫ x, rc x * f x
  push : ∀ f : Space → ℝ, Par.Test f → ∫ x, ⟪gradient y x, gradient f x⟫ = ∫ x, fderiv ℝ (lawR c b Unit) (alone (P x)) (alone (gradient f x))
  rest : ∀ᵐ x, rc x ≠ 0 → gradient phi x + gradient y x = 0
/-- T5e. ONE ROUND HALO ALONE: the law comes back. Where its charge rests, with a pull past the door and gravity past the edge, g_N = g^2/(a0 + g) - eps g, g_N of ordinary matter alone -/
def T5e : Prop := ∀ (c : Par) (b : ℝ) (rb rc phi y : Space → ℝ) (P : Space → Space), c.D0 < 1 → Halo c b rb rc phi y P → Radial (gradient phi) → Radial (gradient y) → Radial P → (∀ᵐ x, 0 ≤ rb x + rc x) →
  ∀ᵐ x, rc x ≠ 0 → c.edge ≤ ‖gradient phi x‖ → door c ≤ ‖P x‖ →
    c.G * (∫ z in Metric.ball 0 ‖x‖, rb z) / ‖x‖ ^ 2 = ‖gradient phi x‖ ^ 2 / (c.a0 + ‖gradient phi x‖) - c.eps * ‖gradient phi x‖

/-! ## E. T6: altered statements, each to be proved false. Each is for ONE kind, a flat box and a law W as simple as can be -/

/-- F1. T1 (c) for a free flux P in the place of the slope of a potential: the flux would be fixed by the charge -/
def F1 : Prop := ∀ (L : ℝ) (rho : Unit → Pt → ℝ) (P P' : Unit → Pt → Space) (y : Unit → Pt → ℝ) (nu nu' : Unit → ℝ), 0 < L → (∀ i, Continuous (rho i)) →
  (∀ i k, Field L (fun x => P i x k) ∧ Field L fun x => P' i x k) → (∀ i, Field L (y i)) →
  (∀ f : Unit → Pt → ℝ, (∀ i, Field L (f i)) → HasDerivAt (fun s => ∫ x in box L, dens flat alike (fun _ _ => 0) rho P (plus y f s) nu x) 0 0) →
  (∀ f : Unit → Pt → ℝ, (∀ i, Field L (f i)) → HasDerivAt (fun s => ∫ x in box L, dens flat alike (fun _ _ => 0) rho P' (plus y f s) nu' x) 0 0) → P' = P

/-- the action without the term y_i a_m -/
noncomputable def bare (L : ℝ) (N : Pt → ℝ) (rho chi y : Unit → Pt → ℝ) (nu : Unit → ℝ) : ℝ :=
  ∫ x in box L, (N x * (∑ i, (⟪slope (chi i) x, slope (y i) x⟫ + nu i * y i x)) - ∑ i, rho i x * (N x * y i x))
/-- F2. T1 (c) for the action without the term y_i a_m: the clock's rate does not enter the pulls -/
def F2 : Prop := ∀ (L : ℝ) (rho : Unit → Pt → ℝ) (N N' : Pt → ℝ) (chi chi' y : Unit → Pt → ℝ) (nu nu' : Unit → ℝ), 0 < L → (∀ i, Continuous (rho i)) → Rate L N → Rate L N' → (∀ i, Field L (chi i) ∧ Field L (chi' i) ∧ Field L (y i)) →
  (∀ f : Unit → Pt → ℝ, (∀ i, Field L (f i)) → HasDerivAt (fun s => bare L N rho chi (plus y f s) nu) 0 0) →
  (∀ f : Unit → Pt → ℝ, (∀ i, Field L (f i)) → HasDerivAt (fun s => bare L N' rho chi' (plus y f s) nu') 0 0) → ∀ i x, slope (chi' i) x = slope (chi i) x

/-- F3. T1 (c) without the closed slice: a potential that does not close on itself -/
def F3 : Prop := ∀ (L : ℝ) (rho chi chi' y : Unit → Pt → ℝ) (nu : Unit → ℝ), 0 < L → (∀ i, Continuous (rho i)) → (∀ i, ContDiff ℝ ∞ (chi i) ∧ ContDiff ℝ ∞ (chi' i) ∧ Field L (y i)) →
  StillY L flat alike (fun _ _ => 0) rho chi y nu → StillY L flat alike (fun _ _ => 0) rho chi' y nu → ∀ i x, slope (chi' i) x = slope (chi i) x

/-- F4. The mean need not be taken off: every charge has a potential with nu = 0 -/
def F4 : Prop := ∀ (L : ℝ) (rho y : Unit → Pt → ℝ), 0 < L → (∀ i, Field L (rho i)) → (∀ i, Field L (y i)) → ∃ chi : Unit → Pt → ℝ, (∀ i, Field L (chi i)) ∧ StillY L flat alike (fun _ _ => 0) rho chi y fun _ => 0

/-- F5. T2 for an action in which W is not multiplied by the clock's rate: what is left is linear in N -/
def F5 : Prop := ∀ (L : ℝ) (rho : Unit → Pt → ℝ) (N N' : Pt → ℝ) (W : Pt → (Unit → Space) → ℝ) (chi y : Unit → Pt → ℝ) (nu : Unit → ℝ), 0 < L → (∀ i, Continuous (rho i)) → Rate L N → Rate L N' → Local W → (∀ i, Field L (chi i) ∧ Field L (y i)) →
  let out := fun M : Pt → ℝ => ∫ x in box L, (dens flat M (fun _ _ => 0) rho (fun i => slope (chi i)) y nu x - W x fun i => slope (chi i) x)
  StillY L flat N W rho chi y nu → out (fun x => N x + N' x) = out N + out N'

/-- F6. T3 without the same clock's rate: the slopes of Y = N y are fixed by the charges alone -/
def F6 : Prop := ∀ (L : ℝ) (rho : Unit → Pt → ℝ) (N N' : Pt → ℝ) (W : Pt → (Unit → Space) → ℝ) (chi y y' : Unit → Pt → ℝ) (nu : Unit → ℝ), 0 < L → (∀ i, Continuous (rho i)) → Rate L N → Rate L N' → Local W → (∀ i, Field L (chi i) ∧ Field L (y i) ∧ Field L (y' i)) →
  StillY L flat N W rho chi y nu → StillC L flat N W rho chi y nu → StillY L flat N' W rho chi y' nu → StillC L flat N' W rho chi y' nu →
  ∀ i x, slope (fun z => N' z * y' i z) x = slope (fun z => N z * y i z) x

/-- F7. T5c AS IT WAS HANDED OVER, with the even part of each y left free: false even for the law of the programs, with one halo and loose charge -/
def F7 : Prop := ∀ (c : Par) (b L n : ℝ) (rho chi y : Option Unit → Pt → ℝ) (nu : Option Unit → ℝ) (eta beta : Pt → ℝ) (chiS : ℝ → Option Unit → Pt → ℝ) (nuS : ℝ → Option Unit → ℝ),
  0 < L → (∀ l, Continuous (rho l)) → (∀ l, Field L (chi l) ∧ Field L (y l)) → StillY L flat alike (fun _ => lawR c b Unit) rho chi y nu → StillC L flat alike (fun _ => lawR c b Unit) rho chi y nu → Bit L eta beta n →
  (∀ s, (∀ l, Field L (chiS s l)) ∧ StillY L flat alike (fun _ => lawR c b Unit) (fun l x => rho l x + s * ((if l = some () then eta x else 0) - if l = none then eta x else 0)) (chiS s) y (nuS s)) →
  HasDerivAt (fun s => energy L alike (fun _ => lawR c b Unit) (chiS s)) (∫ x in box L, eta x * (y (some ()) x - y none x)) 0

end LCC30
