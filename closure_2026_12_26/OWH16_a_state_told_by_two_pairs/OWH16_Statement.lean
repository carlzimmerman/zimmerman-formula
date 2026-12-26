import OWH15_Statement
/-! OWH16, frozen statements: a state of the action on record on a closed slice is told by gravity's two pairs of free functions, by the even bending and by matter's own data; to these there is at most one state among all whose lengths differ by less than a factor q (ten in nature's range). Nothing is taken to be small in the difference of the two.
Nothing is proved here: every `def W... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
c = 1. The action is the one on record since 2026-12-26 (STA1's push, OWH13's even clock). Its conditions on a slice with metric h, bending k_ij (its trace k even), rate N of the clock, push F, flux P (D = 4 pi G P/a0 is called P, the push W' is a0 F, a = a0/c^2), potential Y = N y, calm charge s = 4 pi G rho_calm/a0 with even part nu:
  energy    R - k_ij k^ij + k^2 - 2 Lambda = 16 pi G rho + 4 a^2 W,   W = |P||F| - wt(|F|)
  momentum  D_j (k^ij - h^ij k) = 8 pi G J^i   (the push carries none: its fields have no change in time in the action)
  charge    div P = s - nu;     push  slope of Y = -a N F,  F and P by the law
  (LCC9's formula has the other sign in the last two; that is P and F for -P and -F)
  clock     -2 D^2 N + N [2 k_ij k^ij - 2 Lambda + 8 pi G (rho + S) + 4 a^2 wt] + 6 a nu Y = one number c1 everywhere      (OWH13's and OWH15's, times two; the threshold's own number, which reads the mean charge, adds only to c1)
YORK'S WAY OF TELLING A SLICE. h = phi^4 (given shape): the shape is given, the size phi is asked for. k_ij = phi^-2 (B_ij) + h_ij k/3, B = sig + (what a vector X strains); sig, the free part, is given, X is asked for. be = 2 k^2/3 - 2 Lambda.
All slopes, lengths of vectors and volumes below are those of the given shape. Matter is given by its own data, which do not know the size: number per coordinate volume and momentum p_i of each stream. Then
  8 pi G rho = sum n phi^-6 sqrt(m^2 + p^2 phi^-4).
NOT ASKED FOR here: the drift and the helper (they stand in no condition on one slice), and the even numbers that go with nu, kap, mu (c1 takes them up). Matter is any finite number of cold streams and streams of light; that the calm charge is part of the matter, and that J is the streams' own momentum, is not used.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set
open scoped RealInnerProductSpace
namespace OWH16
open OWH15 (Vec Slice Law)

/-- symmetric tensors without trace, told by their nine parts in a frame of unit vectors -/
abbrev Ten := EuclideanSpace ℝ (Fin 3 × Fin 3)

/-! ## A. What is given -/

/-- a closed slice's shape: OWH15's slice (volume, functions with bounded slopes), here with functions of functions; its vector fields and what each strains, D_i X_j + D_j X_i less its trace; its curvature R -/
structure Shape (Ω : Type) [MeasurableSpace Ω] extends Slice Ω where
  comp : ∀ (f : Fn) (F F' : ℝ → ℝ) (l u : ℝ), (∀ x, (f : Ω → ℝ) x ∈ Icc l u) → (∀ t ∈ Icc l u, HasDerivAt F (F' t) t) → ContinuousOn F' (Icc l u) →
    ∃ g : Fn, (∀ x, (g : Ω → ℝ) x = F ((f : Ω → ℝ) x)) ∧ ∀ x, grad g x = F' ((f : Ω → ℝ) x) • grad f x
  Vf : Submodule ℝ (Ω → Vec)
  strain : Vf →ₗ[ℝ] (Ω → Ten)
  smeas : ∀ X : Vf, Measurable (strain X)
  sbdd : ∀ X : Vf, ∃ K, ∀ x, ‖strain X x‖ ≤ K
  R : Ω → ℝ
  Rmeas : Measurable R
  Rbdd : ∃ K, ∀ x, |R x| ≤ K

/-- the numbers of the action: a = a0/c^2, eps, and the threshold D0, which reads the mean charge μ and may pass 1, as the one on record does beyond redshift 7 -/
structure Rule where
  a : ℝ
  eps : ℝ
  thr : ℝ → ℝ
  ha : 0 < a
  he : 0 < eps
  h1 : eps ≤ 1
  ht : ∀ μ, 0 ≤ μ → 0 < thr μ

/-- the law of the push when the mean charge is μ -/
def Rule.law (r : Rule) (μ : ℝ) : Law := ⟨r.thr (max μ 0), r.eps, r.ht _ (le_max_right _ _), r.he, r.h1⟩

variable {Ω : Type} [MeasurableSpace Ω] {K : ℕ}

/-- given on the slice besides its shape: be = 2 k^2/3 - 2 Lambda (k the even bending; never negative while 3 H^2 >= Lambda); the free part sig of the bending; 8 pi G times matter's momentum J; calm charge s, and the sum qa of all charge;
K streams of matter: n j is 8 pi G times number per volume, m j the rest mass of one (0 for light), p j the length of its momentum -/
structure Given (S : Shape Ω) (K : ℕ) where
  be : ℝ
  sig : Ω → Ten
  J : Ω → Vec
  s : Ω → ℝ
  qa : ℝ
  n : Fin K → Ω → ℝ
  m : Fin K → ℝ
  p : Fin K → Ω → ℝ
  hbe : 0 ≤ be
  hs : ∀ x, 0 ≤ s x
  hq : 0 ≤ qa
  hn : ∀ j x, 0 ≤ n j x
  hm : ∀ j, 0 ≤ m j
  hp : ∀ j x, 0 ≤ p j x
  sigm : Measurable sig
  sm : Measurable s
  nm : ∀ j, Measurable (n j)
  pm : ∀ j, Measurable (p j)
  bdd : ∃ B, ∀ x, ‖sig x‖ ≤ B ∧ s x ≤ B ∧ ∀ j, n j x ≤ B ∧ p j x ≤ B

/-! ## B. What is asked for -/

/-- the volume of the slice at size phi -/
noncomputable def room (S : Shape Ω) (phi : Ω → ℝ) : ℝ := ∫ x, phi x ^ 6 ∂S.vol
/-- 8 pi G rho and 8 pi G (trace of the stress) of all matter, at size f -/
noncomputable def Given.rho {S : Shape Ω} (G : Given S K) (f : ℝ) (x : Ω) : ℝ := ∑ j, G.n j x / f ^ 6 * √(G.m j ^ 2 + G.p j x ^ 2 / f ^ 4)
noncomputable def Given.str {S : Shape Ω} (G : Given S K) (f : ℝ) (x : Ω) : ℝ := ∑ j, G.n j x / f ^ 6 * (G.p j x ^ 2 / f ^ 4 / √(G.m j ^ 2 + G.p j x ^ 2 / f ^ 4))

/-- A SLICE THAT MEETS ENERGY, MOMENTUM AND CHARGE, and nothing about clock or potential is said: its size phi, the vector X of its bending, push F and flux P (P counts what passes through coordinate surfaces; in the slice's own lengths it is P/phi^4) -/
structure Held (S : Shape Ω) (r : Rule) (G : Given S K) where
  phi : S.Fn
  X : S.Vf
  F : Ω → Vec
  P : Ω → Vec
  low : ∃ l > 0, ∀ x, l ≤ (phi : Ω → ℝ) x
  mF : Measurable F
  mP : Measurable P
  bF : ∃ B, ∀ x, ‖F x‖ ≤ B
  fits : ∀ x, (r.law (G.qa / room S phi)).Fits (F x) (((phi : Ω → ℝ) x ^ 4)⁻¹ • P x)
  momentum : ∀ Z : S.Vf, ∫ x, ⟪G.sig x + S.strain X x, S.strain Z x⟫ ∂S.vol = -2 * ∫ x, ⟪G.J x, (Z : Ω → Vec) x⟫ ∂S.vol
  gauss : ∀ f : S.Fn, ∫ x, ⟪P x, S.grad f x⟫ ∂S.vol = -∫ x, (G.s x - (∫ z, G.s z ∂S.vol) / room S phi * (phi : Ω → ℝ) x ^ 6) * (f : Ω → ℝ) x ∂S.vol
  energy : ∀ f : S.Fn, 8 * ∫ x, ⟪S.grad phi x, S.grad f x⟫ ∂S.vol
      + ∫ x, (S.R x * (phi : Ω → ℝ) x - ‖G.sig x + S.strain X x‖ ^ 2 / (phi : Ω → ℝ) x ^ 7 + G.be * (phi : Ω → ℝ) x ^ 5
        - (4 * r.a ^ 2 * (‖((phi : Ω → ℝ) x ^ 4)⁻¹ • P x‖ * ‖F x‖ - (r.law (G.qa / room S phi)).wt ‖F x‖) + 2 * G.rho ((phi : Ω → ℝ) x) x) * (phi : Ω → ℝ) x ^ 5) * (f : Ω → ℝ) x ∂S.vol = 0

/-- its even calm charge, its law, its bending -/
noncomputable def Held.nu {S : Shape Ω} {r : Rule} {G : Given S K} (Z : Held S r G) : ℝ := (∫ x, G.s x ∂S.vol) / room S Z.phi
noncomputable def Held.law {S : Shape Ω} {r : Rule} {G : Given S K} (Z : Held S r G) : Law := r.law (G.qa / room S Z.phi)
noncomputable def Held.bend {S : Shape Ω} {r : Rule} {G : Given S K} (Z : Held S r G) (x : Ω) : Ten := G.sig x + S.strain Z.X x

/-- A STATE OF THE ACTION ON THE SLICE: all of that, and the clock's rate N and the push's potential Y with their conditions -/
structure State (S : Shape Ω) (r : Rule) (G : Given S K) extends Held S r G where
  N : S.Fn
  Y : S.Fn
  c1 : ℝ
  slope : ∀ x, S.grad Y x = -(r.a * (N : Ω → ℝ) x * (phi : Ω → ℝ) x ^ 2) • F x
  clock : ∀ f : S.Fn, 2 * ∫ x, (phi : Ω → ℝ) x ^ 2 * ⟪S.grad N x, S.grad f x⟫ ∂S.vol
      + ∫ x, (phi : Ω → ℝ) x ^ 6 * ((2 * ‖G.sig x + S.strain X x‖ ^ 2 / (phi : Ω → ℝ) x ^ 12 + G.be + G.rho ((phi : Ω → ℝ) x) x + G.str ((phi : Ω → ℝ) x) x
          + 4 * r.a ^ 2 * (r.law (G.qa / room S phi)).wt ‖F x‖) * (N : Ω → ℝ) x + 6 * r.a * toHeld.nu * (Y : Ω → ℝ) x) * (f : Ω → ℝ) x ∂S.vol
      = c1 * ∫ x, (phi : Ω → ℝ) x ^ 6 * (f : Ω → ℝ) x ∂S.vol

/-! ## C. The range. m and M hold the clock's rate, y is the whole depth of the potential, q how many times longer or shorter a length may be in the one slice than in the other -/

/-- the clock's rate lies between m and M, and the potential's whole depth is y at most (in units of c^2) -/
def State.Calm {S : Shape Ω} {r : Rule} {G : Given S K} (X : State S r G) (m M y : ℝ) : Prop :=
  (∀ x, m ≤ (X.N : Ω → ℝ) x ∧ (X.N : Ω → ℝ) x ≤ M) ∧ ∃ d, ∀ x, d ≤ (X.Y : Ω → ℝ) x ∧ (X.Y : Ω → ℝ) x ≤ d + y

/-- lengths go with phi^2 -/
def Near {S : Shape Ω} {r : Rule} {G : Given S K} (X Z : Held S r G) (q : ℝ) : Prop :=
  ∀ x, (Z.phi : Ω → ℝ) x ^ 2 ≤ q * (X.phi : Ω → ℝ) x ^ 2 ∧ (X.phi : Ω → ℝ) x ^ 2 ≤ q * (Z.phi : Ω → ℝ) x ^ 2

/-- how the threshold may change with the mean charge: its share of change is at most tau times that of the mean charge. The one on record, 0.0741 sqrt(Om μ/μ0 + 1 - Om), has tau = 1/2 at all times (W4) -/
def Rule.Slow (r : Rule) (tau : ℝ) : Prop := 0 ≤ tau ∧ ∀ μ μ', 0 ≤ μ → μ ≤ μ' → (r.thr μ' - r.thr μ) * μ ≤ tau * (μ' - μ) * r.thr μ

/-- 8 pi G times the mean density of matter -/
noncomputable def Held.mean {S : Shape Ω} {r : Rule} {G : Given S K} (Z : Held S r G) : ℝ := (∫ x, (Z.phi : Ω → ℝ) x ^ 6 * G.rho ((Z.phi : Ω → ℝ) x) x ∂S.vol) / room S Z.phi

/-- what the threshold's change costs: 1 if it does not move -/
def toll (q tau : ℝ) : ℝ := 1 + 2 * tau * q ^ 3

/-- THE CONDITIONS, both on the one state X: the potential is shallow against 1/q; and matter's mean density outweighs what the clock's unevenness, the even charge and the threshold can take from it -/
structure Mild {S : Shape Ω} {r : Rule} {G : Given S K} (X : State S r G) (m M y q tau : ℝ) : Prop where
  shallow : 64 * y ^ 2 * q ^ 2 * toll q tau ≤ m ^ 2
  dense : G.be * (M - m) + (6 + 8 * toll q tau) * (r.a * X.nu * y) + 64 * r.a ^ 2 * y ^ 2 * q ^ 2 * toll q tau ^ 2 * X.law.D0 ^ 2 / m < m * X.mean

/-! ## D. The targets -/

/-- W1. THE BENDING IS ONE, whatever the size, the push and the clock do (York): shape, free part and matter's momentum fix it -/
def W1 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (K : ℕ) (S : Shape Ω) (r : Rule) (G : Given S K) (X Z : Held S r G), ∀ᵐ x ∂S.vol, X.bend x = Z.bend x

/-- **W2. THE STATE HAS THE LEAST VOLUME** among all slices whose lengths differ from its own by less than a factor q. Take a state X of the action and such a slice Z that meets energy, momentum and charge with the same given data, whatever its push and flux are: its volume is not smaller; and if it is the same, then size, bending, push and, where there is a push, flux are the same -/
def W2 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (K : ℕ) (S : Shape Ω) (r : Rule) (G : Given S K) (X : State S r G) (Z : Held S r G) (m M y q tau : ℝ),
  S.vol ≠ 0 → 0 < m → 0 ≤ y → r.Slow tau → X.Calm m M y → Near X.toHeld Z q → Mild X m M y q tau →
  room S X.phi ≤ room S Z.phi ∧ (room S Z.phi = room S X.phi →
    (∀ᵐ x ∂S.vol, (X.phi : Ω → ℝ) x = (Z.phi : Ω → ℝ) x) ∧ (∀ᵐ x ∂S.vol, X.bend x = Z.bend x) ∧ (∀ᵐ x ∂S.vol, X.F x = Z.F x) ∧ ∀ᵐ x ∂S.vol, X.F x ≠ 0 → X.P x = Z.P x)

/-- **W3. ONE STATE.** Two states of the action with the same shape up to size, the same free bending, the same even bending and the same matter, whose lengths differ by less than a factor q, have the same size, bending, push and flux (where there is a push). And their clocks run alike, up to the pace, and so do their potentials' slopes, if 3 a nu C1^2 < 2 sqrt(eps), C1 the length that goes with the slice's size (OWH15's V3) -/
def W3 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (K : ℕ) (S : Shape Ω) (r : Rule) (G : Given S K) (X Z : State S r G) (m M y q tau : ℝ),
  S.vol ≠ 0 → 0 < m → 0 ≤ y → r.Slow tau → X.Calm m M y → Z.Calm m M y → Near X.toHeld Z.toHeld q → Mild X m M y q tau → Mild Z m M y q tau →
  (∀ᵐ x ∂S.vol, (X.phi : Ω → ℝ) x = (Z.phi : Ω → ℝ) x) ∧ (∀ᵐ x ∂S.vol, X.bend x = Z.bend x) ∧ (∀ᵐ x ∂S.vol, X.F x = Z.F x) ∧ (∀ᵐ x ∂S.vol, X.F x ≠ 0 → X.P x = Z.P x) ∧
  ∀ C1 : ℝ, 0 ≤ C1 → (∀ f : S.Fn, ∫ x, (X.phi : Ω → ℝ) x ^ 6 * (f : Ω → ℝ) x ∂S.vol = 0 → ∫ x, (X.phi : Ω → ℝ) x ^ 6 * (f : Ω → ℝ) x ^ 2 ∂S.vol ≤ C1 ^ 2 * ∫ x, (X.phi : Ω → ℝ) x ^ 2 * ‖S.grad f x‖ ^ 2 ∂S.vol) →
    3 * (r.a * X.nu * C1 ^ 2) < 2 * √r.eps → ∫ x, (X.phi : Ω → ℝ) x ^ 6 * (X.N : Ω → ℝ) x ∂S.vol = ∫ x, (X.phi : Ω → ℝ) x ^ 6 * (Z.N : Ω → ℝ) x ∂S.vol →
      ∀ᵐ x ∂S.vol, (X.N : Ω → ℝ) x = (Z.N : Ω → ℝ) x ∧ S.grad X.Y x = S.grad Z.Y x

/-- **W4. THE SIZES OF THE CONDITIONS.** (a) The threshold on record moves as Slow asks, with tau = 1/2, whatever its numbers are. (b) With that tau both conditions hold for lengths up to 10 times longer or shorter, if the clock's rate stays within a twentieth of one pace and the potential is no deeper than 1e-4 c^2 (a great cluster has 4e-5), and if,
D being 8 pi G times matter's mean density: be is at most 4 D (2 D in a flat even universe, by the energy condition), a nu at most D/2 (calm charge is matter), a^2 D0^2 at most D/1000. (c) If the threshold does not move, lengths may differ by a factor 1000, with the clock within a hundredth. Slices with neutron stars or black holes are not in here -/
def W4 : Prop :=
  (∀ (r : Rule) (c A B : ℝ), 0 < c → 0 ≤ A → 0 < B → (∀ μ, 0 ≤ μ → r.thr μ = c * √(A * μ + B)) → r.Slow (1 / 2)) ∧
  (∀ (be anu aD D y m M : ℝ), 0 < D → 0 ≤ be → be ≤ 4 * D → 0 ≤ anu → anu ≤ D / 2 → 0 ≤ aD → aD ≤ D / 1000 → 0 ≤ y → y ≤ 1 / 10000 → 19 / 20 ≤ m → m ≤ M → M ≤ 21 / 20 →
    64 * y ^ 2 * 10 ^ 2 * toll 10 (1 / 2) ≤ m ^ 2 ∧ be * (M - m) + (6 + 8 * toll 10 (1 / 2)) * (anu * y) + 64 * aD * y ^ 2 * 10 ^ 2 * toll 10 (1 / 2) ^ 2 / m < m * D) ∧
  ∀ (be anu aD D y m M : ℝ), 0 < D → 0 ≤ be → be ≤ 4 * D → 0 ≤ anu → anu ≤ D / 2 → 0 ≤ aD → aD ≤ D / 1000 → 0 ≤ y → y ≤ 1 / 10000 → 99 / 100 ≤ m → m ≤ M → M ≤ 101 / 100 →
    64 * y ^ 2 * 1000 ^ 2 * toll 1000 0 ≤ m ^ 2 ∧ be * (M - m) + (6 + 8 * toll 1000 0) * (anu * y) + 64 * aD * y ^ 2 * 1000 ^ 2 * toll 1000 0 ^ 2 / m < m * D

/-- symmetric 3 x 3 tables without trace; those with nothing along q; and those that a wave of new coordinates makes, q_i v_j + v_i q_j less its trace -/
def flat3 : Submodule ℝ (Fin 3 → Fin 3 → ℝ) where
  carrier := {A | (∀ i j, A i j = A j i) ∧ ∑ i, A i i = 0}
  add_mem' := by rintro A B ⟨a, b⟩ ⟨c, d⟩; exact ⟨fun i j => by simp only [Pi.add_apply, a i j, c i j], by simp only [Pi.add_apply, Finset.sum_add_distrib, b, d, add_zero]⟩
  zero_mem' := by simp
  smul_mem' := by rintro r A ⟨a, b⟩; exact ⟨fun i j => by simp only [Pi.smul_apply, a i j], by simp only [Pi.smul_apply, smul_eq_mul, ← Finset.mul_sum, b, mul_zero]⟩
def across (q : Fin 3 → ℝ) : Submodule ℝ flat3 where
  carrier := {A | ∀ j, ∑ i, q i * (A : Fin 3 → Fin 3 → ℝ) i j = 0}
  add_mem' := by intro A B a b j; have := a j; have := b j; simp only [Submodule.coe_add, Pi.add_apply, mul_add, Finset.sum_add_distrib]; linarith
  zero_mem' := by simp
  smul_mem' := by
    intro r A a j; have h := a j
    have : ∀ i, q i * ((r • A : flat3) : Fin 3 → Fin 3 → ℝ) i j = r * (q i * (A : Fin 3 → Fin 3 → ℝ) i j) := fun i => by simp only [Submodule.coe_smul, Pi.smul_apply, smul_eq_mul]; ring
    simp only [this, ← Finset.mul_sum, h, mul_zero]
def named (q : Fin 3 → ℝ) : Submodule ℝ flat3 :=
  Submodule.span ℝ {A | ∃ v : Fin 3 → ℝ, ∀ i j, (A : Fin 3 → Fin 3 → ℝ) i j = q i * v j + v i * q j - (if i = j then 2 / 3 * ∑ l, q l * v l else 0)}

/-- **W5. THE COUNT: TWO AND TWO.** For each direction and length q of a wave: of the free bending (no trace, nothing along q) two parts are left, and of the shape up to size (no trace), up to other coordinates, two as well. (This is the count for a wave on even space; that every closed shape has as many free functions at each place is York's and Ebin's, not in here) -/
def W5 : Prop := ∀ q : Fin 3 → ℝ, q ≠ 0 → Module.finrank ℝ (across q) = 2 ∧ Module.finrank ℝ (flat3 ⧸ named q) = 2

/-- **W6. THEY ARE PAIRS.** 16 pi G times gravity's momentum p^ij = sqrt(h) (k^ij - h^ij k) against the metric's change in time is: the free-and-strained bending B^ij against the change of the shape, and the even bending against the change of the volume. So the bending without trace is the momentum of the shape, place by place, and k that of the volume.
h = f^4 g, k^ij = f^-10 B^ij + h^ij k/3, B without trace; g and f change in time -/
def W6 : Prop := ∀ (g : ℝ → Matrix (Fin 3) (Fin 3) ℝ) (g' B : Matrix (Fin 3) (Fin 3) ℝ) (f : ℝ → ℝ) (f' t k : ℝ), (∀ s, (g s).IsSymm) → (∀ i j, HasDerivAt (fun s => g s i j) (g' i j) t) → HasDerivAt f f' t → 0 < f t → 0 < (g t).det → ∑ i, ∑ j, g t i j * B i j = 0 →
  ∃ (h' : Matrix (Fin 3) (Fin 3) ℝ) (v' : ℝ), (∀ i j, HasDerivAt (fun s => f s ^ 4 * g s i j) (h' i j) t) ∧ HasDerivAt (fun s => √(f s ^ 4 • g s).det) v' t ∧
    ∑ i, ∑ j, √(f t ^ 4 • g t).det * ((f t ^ 10)⁻¹ * B i j + (f t ^ 4 • g t)⁻¹ i j * (k / 3) - (f t ^ 4 • g t)⁻¹ i j * k) * h' i j = √(g t).det * ∑ i, ∑ j, B i j * g' i j - 4 / 3 * k * v'

/-- W7. NOT EMPTY. For every rule there is, with some a0 (small enough), a shape, data and a state X on it, with a push that is not zero, that meets all conditions of W2, whatever q. (Its curvature R is a function chosen to fit; that some slice in space has it is not said) -/
def W7 : Prop := ∀ (r : Rule) (q tau : ℝ), r.Slow tau → 1 ≤ q → ∃ (S : Shape ℝ) (r' : Rule) (G : Given S 1) (X : State S r' G) (y : ℝ), r'.eps = r.eps ∧ r'.thr = r.thr ∧
  S.vol ≠ 0 ∧ 0 ≤ y ∧ X.Calm 1 1 y ∧ Mild X 1 1 y q tau ∧ ¬ ∀ᵐ x ∂S.vol, X.F x = 0

/-! ## E. Altered statements, to be proved false -/

/-- F1. W3 in an empty even space that does not expand: no, its size is free (`dense` may not be an equality) -/
def F1 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (S : Shape Ω) (r : Rule) (G : Given S 0) (X Z : State S r G) (m M y q tau : ℝ),
  S.vol ≠ 0 → 0 < m → 0 ≤ y → r.Slow tau → X.Calm m M y → Z.Calm m M y → Near X.toHeld Z.toHeld q → 64 * y ^ 2 * q ^ 2 * toll q tau ≤ m ^ 2 →
  G.be * (M - m) + (6 + 8 * toll q tau) * (r.a * X.nu * y) + 64 * r.a ^ 2 * y ^ 2 * q ^ 2 * toll q tau ^ 2 * X.law.D0 ^ 2 / m ≤ m * X.mean → ∀ᵐ x ∂S.vol, (X.phi : Ω → ℝ) x = (Z.phi : Ω → ℝ) x

/-- F2. "the flux is one as well": no, below the threshold it is free and nothing feels it -/
def F2 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (S : Shape Ω) (r : Rule) (G : Given S 1) (X Z : State S r G) (m M y q tau : ℝ),
  S.vol ≠ 0 → 0 < m → 0 ≤ y → r.Slow tau → X.Calm m M y → Z.Calm m M y → Near X.toHeld Z.toHeld q → Mild X m M y q tau → Mild Z m M y q tau → ∀ᵐ x ∂S.vol, X.P x = Z.P x

/-- F3. "energy, momentum and charge are enough, the clock is not needed": no. A slice may hold a flux that runs in a ring, and is larger for it. W2 says only that it is not smaller -/
def F3 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (S : Shape Ω) (r : Rule) (G : Given S 1) (X : State S r G) (Z : Held S r G) (m M y q tau : ℝ),
  S.vol ≠ 0 → 0 < m → 0 ≤ y → r.Slow tau → X.Calm m M y → Near X.toHeld Z q → Mild X m M y q tau → ∀ᵐ x ∂S.vol, (X.phi : Ω → ℝ) x = (Z.phi : Ω → ℝ) x

end OWH16
