import Mathlib
/-! OWH15, frozen statements: with the even clock the push on record has at most one state on a slice, once matter and gravity there are given, wherever its potential is shallow. So it has no ripple of its own, small or large.
Nothing is proved here: every `def U... : Prop` is a target, every `def F... : Prop` an altered statement that is to be proved false.
c = 1. The action is the one on record since 2026-12-26 (STA1's push, OWH13's clock). Its conditions on a slice, from OWH13 and OWH14 (two programs):
  clock  -D^2 N + N [k_ij k^ij - Lambda + 4 pi G (E + S)] + 2 N (4 pi G)(|P| W' - W) + 3 (4 pi G nu) Y = the same number everywhere,   Y = N y
  flux   div P = calm charge - its mean,   slope of Y = - N W'(|P|) P/|P|
In units: D = 4 pi G P/a0 is called P here, the push W' is a0 F, a = a0/c^2 (one over a length), s = 4 pi G rho_calm/a0, nu its even part.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set
open scoped RealInnerProductSpace
namespace OWH15

abbrev Vec := EuclideanSpace ℝ (Fin 3)

/-! ## A. The law of the push -/

/-- the two numbers of the law: threshold D0 and eps -/
structure Law where
  D0 : ℝ
  eps : ℝ
  hD : 0 < D0
  he : 0 < eps
  h1 : eps ≤ 1

/-- the flux that goes with a push e > 0: D = max(D0, e/(1+e)) + eps e -/
noncomputable def Law.disp (L : Law) (e : ℝ) : ℝ := max L.D0 (e / (1 + e)) + L.eps * e

/-- push F and flux P belong together: no push up to the threshold, above it along the flux by the law -/
def Law.Fits (L : Law) (F P : Vec) : Prop := (F = 0 ∧ ‖P‖ ≤ L.D0) ∨ (F ≠ 0 ∧ P = (L.disp ‖F‖ / ‖F‖) • F)

/-- what the push weighs in the clock's equation, |P| W' - W, told by the push -/
noncomputable def Law.wt (L : Law) (e : ℝ) : ℝ := ∫ t in (0 : ℝ)..e, L.disp t

/-- U0. That is |P| W' - W: for the push E(D) of the record page and its energy W(D) = Int_0^D E -/
def U0 : Prop := ∀ (L : Law) (E : ℝ → ℝ), (∀ D, D ≤ L.D0 → E D = 0) → (∀ D, L.D0 < D → 0 < E D ∧ L.disp (E D) = D) →
  ∀ D, 0 ≤ D → L.wt (E D) = D * E D - ∫ t in (0 : ℝ)..D, E t

/-! ## B. A closed slice, of any shape -/

/-- a closed slice: its volume, its bounded functions with bounded slopes (told in a frame of unit vectors), and one length C that goes with its size (Poincare's) -/
structure Slice (Ω : Type) [MeasurableSpace Ω] where
  vol : Measure Ω
  fin : IsFiniteMeasure vol
  Fn : Subalgebra ℝ (Ω → ℝ)
  grad : Fn →ₗ[ℝ] (Ω → Vec)
  leib : ∀ (f g : Fn) (x : Ω), grad (f * g) x = (f : Ω → ℝ) x • grad g x + (g : Ω → ℝ) x • grad f x
  meas : ∀ f : Fn, Measurable (f : Ω → ℝ)
  bdd : ∀ f : Fn, ∃ K, ∀ x, |(f : Ω → ℝ) x| ≤ K
  gmeas : ∀ f : Fn, Measurable (grad f)
  gbdd : ∀ f : Fn, ∃ K, ∀ x, ‖grad f x‖ ≤ K
  C : ℝ
  hC : 0 ≤ C
  poinc : ∀ f : Fn, ∫ x, (f : Ω → ℝ) x ∂vol = 0 → ∫ x, (f : Ω → ℝ) x ^ 2 ∂vol ≤ C ^ 2 * ∫ x, ‖grad f x‖ ^ 2 ∂vol

variable {Ω : Type} [MeasurableSpace Ω]

/-- matter and gravity on the slice, given: w = k_ij k^ij - Lambda + 4 pi G (E + S) of all matter, s = 4 pi G rho_calm / a0.
k is even and k_ij k^ij is k^2/3 = 3 H^2 at least, so w is never negative while 3 H^2 >= Lambda, as it is in an expanding universe with matter -/
structure Given (S : Slice Ω) where
  w : Ω → ℝ
  s : Ω → ℝ
  hw : ∀ x, 0 ≤ w x
  hs : ∀ x, 0 ≤ s x
  iw : Integrable w S.vol
  is : Integrable s S.vol

/-! ## C. An answer: clock's rate N, potential Y, push F and flux P that meet every condition on the slice -/

/-- a = a0/c^2, nu the even part of s, b the number before the even part's term (3 in the action; its sign is not used) -/
structure Answer (S : Slice Ω) (L : Law) (G : Given S) (a nu b : ℝ) where
  N : S.Fn
  Y : S.Fn
  F : Ω → Vec
  P : Ω → Vec
  kap : ℝ
  pos : ∀ x, 0 < (N : Ω → ℝ) x
  mP : Measurable P
  fits : ∀ x, L.Fits (F x) (P x)
  slope : ∀ x, S.grad Y x = -(a * (N : Ω → ℝ) x) • F x
  gauss : ∀ f : S.Fn, ∫ x, ⟪P x, S.grad f x⟫ ∂S.vol = -∫ x, (G.s x - nu) * (f : Ω → ℝ) x ∂S.vol
  clock : ∀ f : S.Fn, ∫ x, ⟪S.grad N x, S.grad f x⟫ ∂S.vol
      + ∫ x, (G.w x * (N : Ω → ℝ) x + 2 * a ^ 2 * (N : Ω → ℝ) x * L.wt ‖F x‖ + b * (a * nu) * (Y : Ω → ℝ) x) * (f : Ω → ℝ) x ∂S.vol
      = kap * ∫ x, (f : Ω → ℝ) x ∂S.vol

/-- the clock's rate lies between m and M, and the potential's whole depth is y at most (in units of c^2) -/
def Answer.Shallow {S : Slice Ω} {L : Law} {G : Given S} {a nu b : ℝ} (X : Answer S L G a nu b) (m M y : ℝ) : Prop :=
  (∀ x, m ≤ (X.N : Ω → ℝ) x ∧ (X.N : Ω → ℝ) x ≤ M) ∧ ∃ c, ∀ x, c ≤ (X.Y : Ω → ℝ) x ∧ (X.Y : Ω → ℝ) x ≤ c + y

/-! ## D. The bound. d = a D0 C (threshold times size), n = a nu C^2 (even charge times size squared) -/

/-- how hard the push can lean on a change of the clock -/
noncomputable def lean (m y d n : ℝ) : ℝ := 4 * y / m + √((4 * y * d + 2 * y * n) / m)
/-- below 1 there is at most one answer -/
noncomputable def theta (L : Law) (m M y d n : ℝ) : ℝ :=
  2 * √(M / (m * L.eps)) * lean m y d n * √(d ^ 2 + 2 * lean m y d n ^ 2) + 3 * n * (√(1 / (2 * L.eps)) + √(M / (2 * m * L.eps))) * lean m y d n

/-- **U1. ONE ANSWER.** Two answers for the same matter and gravity, both shallow, with the same mean pace of the clock, are the same: clock, push and potential, and the flux wherever there is a push -/
def U1 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (S : Slice Ω) (L : Law) (G : Given S) (a nu b m M y : ℝ) (X Z : Answer S L G a nu b),
  0 < a → 0 ≤ nu → |b| ≤ 3 → 0 < m → 0 ≤ y → X.Shallow m M y → Z.Shallow m M y →
  ∫ x, (X.N : Ω → ℝ) x ∂S.vol = ∫ x, (Z.N : Ω → ℝ) x ∂S.vol → theta L m M y (a * L.D0 * S.C) (a * nu * S.C ^ 2) < 1 →
  (∀ᵐ x ∂S.vol, (X.N : Ω → ℝ) x = (Z.N : Ω → ℝ) x) ∧ (∀ᵐ x ∂S.vol, X.F x = Z.F x) ∧ (∀ᵐ x ∂S.vol, S.grad X.Y x = S.grad Z.Y x) ∧
  ∀ᵐ x ∂S.vol, X.F x ≠ 0 → X.P x = Z.P x

/-- U2. THE PACE IS THE ONLY FREEDOM: every answer, run r times as fast, is an answer -/
def U2 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (S : Slice Ω) (L : Law) (G : Given S) (a nu b r : ℝ) (X : Answer S L G a nu b), 0 < r →
  ∃ Z : Answer S L G a nu b, (∀ x, (Z.N : Ω → ℝ) x = r * (X.N : Ω → ℝ) x) ∧ (∀ x, (Z.Y : Ω → ℝ) x = r * (X.Y : Ω → ℝ) x) ∧ Z.F = X.F ∧ Z.P = X.P

/-- **U3. NO RIPPLE OF ITS OWN, OF ANY SIZE.** Two histories of clock and push over the same matter and gravity, shallow at every time, with the same pace: they never differ. T is any set of times -/
def U3 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (T : Set ℝ) (S : ℝ → Slice Ω) (L : ℝ → Law) (G : ∀ t, Given (S t)) (a nu b m M y : ℝ → ℝ)
  (X Z : ∀ t, Answer (S t) (L t) (G t) (a t) (nu t) (b t)),
  (∀ t ∈ T, 0 < a t ∧ 0 ≤ nu t ∧ |b t| ≤ 3 ∧ 0 < m t ∧ 0 ≤ y t ∧ (X t).Shallow (m t) (M t) (y t) ∧ (Z t).Shallow (m t) (M t) (y t) ∧
    ∫ x, ((X t).N : Ω → ℝ) x ∂(S t).vol = ∫ x, ((Z t).N : Ω → ℝ) x ∂(S t).vol ∧ theta (L t) (m t) (M t) (y t) (a t * (L t).D0 * (S t).C) (a t * nu t * (S t).C ^ 2) < 1) →
  ∀ t ∈ T, ∀ᵐ x ∂(S t).vol, ((X t).N : Ω → ℝ) x = ((Z t).N : Ω → ℝ) x ∧ (X t).F x = (Z t).F x

/-- **U4. NATURE IS INSIDE.** With eps = 0.003, a clock between half and twice its mean pace, a potential no deeper than 1e-4 c^2 (a great cluster has 4e-5), and a slice as large as the horizon (d <= 1/500, n <= 1/50), theta is below 1/50 -/
def U4 : Prop := ∀ (L : Law) (y d n : ℝ), L.eps = 3 / 1000 → 0 ≤ y → y ≤ 1 / 10000 → 0 ≤ d → d ≤ 1 / 500 → 0 ≤ n → n ≤ 1 / 50 → theta L (1 / 2) 2 y d n < 1 / 50

/-! ## E. The statements are not empty -/

/-- U5. On every slice with even matter there is the even answer: clock at one pace, no push -/
def U5 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (S : Slice Ω) (L : Law) (a nu b w : ℝ) (G : Given S), 0 ≤ nu → (∀ x, G.w x = w) → (∀ x, G.s x = nu) →
  ∃ X : Answer S L G a nu b, (∀ x, (X.N : Ω → ℝ) x = 1) ∧ X.F = 0 ∧ X.P = 0

/-- U6. There is such a slice with real slopes: a box of side 1 whose sides are glued, with everything that varies along one axis; C = 1 does -/
def U6 : Prop := ∃ S : Slice ℝ, S.vol = volume.restrict (Ioc 0 1) ∧ S.C = 1 ∧
  ∀ f : ℝ → ℝ, ContDiff ℝ 1 f → (∀ x, f (x + 1) = f x) → ∃ g : S.Fn, (g : ℝ → ℝ) = f ∧ ∀ x, S.grad g x = deriv f x • EuclideanSpace.single 0 1

/-! ## F. A push for each halo (OWH12's push with the same clock): the pull of a halo's own charge does not know the clock, so all is linear -/

/-- clock's rate N and potential Y, for given q (the pushes' weight in the clock's equation, either sign) and B (a times the push, summed over halos with their even parts) -/
def Many (S : Slice Ω) (w q : Ω → ℝ) (B : Ω → Vec) (n b : ℝ) (N Y : S.Fn) (kap : ℝ) : Prop :=
  (∀ f : S.Fn, ∫ x, ⟪S.grad Y x + (N : Ω → ℝ) x • B x, S.grad f x⟫ ∂S.vol = 0) ∧
  ∀ f : S.Fn, ∫ x, ⟪S.grad N x, S.grad f x⟫ ∂S.vol + ∫ x, ((w x + q x) * (N : Ω → ℝ) x + b * n * (Y : Ω → ℝ) x) * (f : Ω → ℝ) x ∂S.vol = kap * ∫ x, (f : Ω → ℝ) x ∂S.vol

/-- **U7. ONE ANSWER FOR MANY HALOS,** at any depth of the clock: q no lower than -q0, B no larger than B0, and (q0 + 3 n B0 C) C^2 < 1 -/
def U7 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (S : Slice Ω) (w q : Ω → ℝ) (B : Ω → Vec) (n b q0 B0 : ℝ) (N N' Y Y' : S.Fn) (kap kap' : ℝ),
  (∀ x, 0 ≤ w x) → Integrable w S.vol → Integrable q S.vol → (∀ x, -q0 ≤ q x) → Measurable B → (∀ x, ‖B x‖ ≤ B0) → 0 ≤ q0 → 0 ≤ B0 → 0 ≤ n → |b| ≤ 3 →
  Many S w q B n b N Y kap → Many S w q B n b N' Y' kap' → ∫ x, (N : Ω → ℝ) x ∂S.vol = ∫ x, (N' : Ω → ℝ) x ∂S.vol → (q0 + 3 * n * B0 * S.C) * S.C ^ 2 < 1 →
  (∀ᵐ x ∂S.vol, (N : Ω → ℝ) x = (N' : Ω → ℝ) x) ∧ ∀ᵐ x ∂S.vol, S.grad Y x = S.grad Y' x

/-! ## G. Altered statements, to be proved false -/

/-- F1. "the flux is one as well": no, below the threshold it is free and nothing feels it -/
def F1 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (S : Slice Ω) (L : Law) (G : Given S) (a nu b m M y : ℝ) (X Z : Answer S L G a nu b),
  0 < a → 0 ≤ nu → |b| ≤ 3 → 0 < m → 0 ≤ y → X.Shallow m M y → Z.Shallow m M y →
  ∫ x, (X.N : Ω → ℝ) x ∂S.vol = ∫ x, (Z.N : Ω → ℝ) x ∂S.vol → theta L m M y (a * L.D0 * S.C) (a * nu * S.C ^ 2) < 1 → ∀ᵐ x ∂S.vol, X.P x = Z.P x

/-- F2. "the pace is fixed too": no -/
def F2 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (S : Slice Ω) (L : Law) (G : Given S) (a nu b m M y : ℝ) (X Z : Answer S L G a nu b),
  0 < a → 0 ≤ nu → |b| ≤ 3 → 0 < m → 0 ≤ y → X.Shallow m M y → Z.Shallow m M y →
  theta L m M y (a * L.D0 * S.C) (a * nu * S.C ^ 2) < 1 → ∀ᵐ x ∂S.vol, (X.N : Ω → ℝ) x = (Z.N : Ω → ℝ) x

/-- F3. "one answer for many halos at any strength": no; with q low enough a second clock appears -/
def F3 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (S : Slice Ω) (w q : Ω → ℝ) (B : Ω → Vec) (n b q0 B0 : ℝ) (N N' Y Y' : S.Fn) (kap kap' : ℝ),
  (∀ x, 0 ≤ w x) → Integrable w S.vol → Integrable q S.vol → (∀ x, -q0 ≤ q x) → Measurable B → (∀ x, ‖B x‖ ≤ B0) → 0 ≤ q0 → 0 ≤ B0 → 0 ≤ n → |b| ≤ 3 →
  Many S w q B n b N Y kap → Many S w q B n b N' Y' kap' → ∫ x, (N : Ω → ℝ) x ∂S.vol = ∫ x, (N' : Ω → ℝ) x ∂S.vol → ∀ᵐ x ∂S.vol, (N : Ω → ℝ) x = (N' : Ω → ℝ) x

end OWH15
