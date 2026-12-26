import OWH15_Statement
/-! OWH15, second set of frozen statements, written after an independent reader attacked the first set (ADDENDUM_A.md). Nothing is proved here.
What is new: the energy condition is used, and then no depth and no smallness of the push is asked for (V2, V3); an answer that has a push is shown to exist (V5); many halos with OWH12's own clock equation (V6).
Given on a slice, everywhere here: its shape, its bending k_ij, and the matter on it. Asked for: the clock's rate and the push.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set
open scoped RealInnerProductSpace
namespace OWH15

variable {Ω : Type} [MeasurableSpace Ω]

/-! ## A. The energy condition -/

/-- the push's own energy W, told by push and flux: |P| W' - (|P| W' - W) -/
noncomputable def Law.en (L : Law) (F P : Vec) : ℝ := ‖P‖ * ‖F‖ - L.wt ‖F‖

/-- V1. It is W: for the push E(D) of the record page, W(D) = Int_0^D E -/
def V1 : Prop := ∀ (L : Law) (E : ℝ → ℝ), (∀ D, D ≤ L.D0 → E D = 0) → (∀ D, L.D0 < D → 0 < E D ∧ L.disp (E D) = D) →
  ∀ F P : Vec, L.Fits F P → L.en F P = ∫ t in (0 : ℝ)..‖P‖, E t

/-- the energy condition R3 - k_ij k^ij + k^2 - 2 Lambda = 16 pi G (rho + W) holds in both answers; all but W is given, so W is the same in both -/
def SameEnergy {S : Slice Ω} {L : Law} {G : Given S} {a nu b : ℝ} (X Z : Answer S L G a nu b) : Prop := ∀ x, L.en (X.F x) (X.P x) = L.en (Z.F x) (Z.P x)

/-! ## B. One answer, at any depth -/

/-- V2. THE PUSH IS ONE, whatever the two clocks do: only the push's own two conditions and the energy condition are used. (So this holds for STA1's old clock as well, which does have an extra ripple. It is a lemma and no word about ripples.) -/
def V2 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (S : Slice Ω) (L : Law) (G : Given S) (a nu : ℝ) (N N' Y Y' : S.Fn) (F F' P P' : Ω → Vec),
  0 < a → (∃ m > 0, ∀ x, m ≤ (N : Ω → ℝ) x ∧ m ≤ (N' : Ω → ℝ) x) → Measurable P → Measurable P' → (∀ x, L.Fits (F x) (P x)) → (∀ x, L.Fits (F' x) (P' x)) →
  (∀ x, S.grad Y x = -(a * (N : Ω → ℝ) x) • F x) → (∀ x, S.grad Y' x = -(a * (N' : Ω → ℝ) x) • F' x) →
  (∀ f : S.Fn, ∫ x, ⟪P x, S.grad f x⟫ ∂S.vol = -∫ x, (G.s x - nu) * (f : Ω → ℝ) x ∂S.vol) →
  (∀ f : S.Fn, ∫ x, ⟪P' x, S.grad f x⟫ ∂S.vol = -∫ x, (G.s x - nu) * (f : Ω → ℝ) x ∂S.vol) →
  (∀ x, L.en (F x) (P x) = L.en (F' x) (P' x)) → ∀ᵐ x ∂S.vol, F x = F' x

/-- **V3. ONE ANSWER AT ANY DEPTH.** Two answers that meet the energy condition as well, with the same mean pace, are the same as soon as 3 n < 2 sqrt(eps), n = a nu C^2: even charge times size squared. Nothing is asked of the push's strength, of the depth of its potential or of how slow the clock runs, only that it runs -/
def V3 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (S : Slice Ω) (L : Law) (G : Given S) (a nu b : ℝ) (X Z : Answer S L G a nu b),
  0 < a → 0 ≤ nu → |b| ≤ 3 → (∃ m > 0, ∀ x, m ≤ (X.N : Ω → ℝ) x ∧ m ≤ (Z.N : Ω → ℝ) x) → ∫ x, (X.N : Ω → ℝ) x ∂S.vol = ∫ x, (Z.N : Ω → ℝ) x ∂S.vol →
  SameEnergy X Z → 3 * (a * nu * S.C ^ 2) < 2 * √L.eps →
  (∀ᵐ x ∂S.vol, (X.N : Ω → ℝ) x = (Z.N : Ω → ℝ) x) ∧ (∀ᵐ x ∂S.vol, X.F x = Z.F x) ∧ (∀ᵐ x ∂S.vol, S.grad X.Y x = S.grad Z.Y x) ∧
  ∀ᵐ x ∂S.vol, X.F x ≠ 0 → X.P x = Z.P x

/-- V4. NATURE'S SIZE. In a box whose side is q horizons c/H, n = (3/2) O (q/2 pi)^2, O the share of calm charge in the expansion at that time (0.26 today, never above 0.85). With eps = 0.003 the condition of V3 holds at every time for a box as large as the horizon, and today for one 1.9 times as large -/
def V4 : Prop := ∀ (L : Law) (O q : ℝ), L.eps = 3 / 1000 → 0 ≤ O → 0 ≤ q → (O ≤ 85 / 100 ∧ q ≤ 1 ∨ O ≤ 265 / 1000 ∧ q ≤ 19 / 10) → 3 * (3 / 2 * O * (q / (2 * Real.pi)) ^ 2) < 2 * √L.eps

/-! ## C. Not empty: an answer with a push -/

/-- V5. For every law, and however small n and theta are asked to be: a slice with an answer whose push is not zero. So U1 and V3 speak about something -/
def V5 : Prop := ∀ (L : Law) (b δ : ℝ), 0 < δ → ∃ (S : Slice ℝ) (a nu m M y : ℝ) (G : Given S) (X : Answer S L G a nu b),
  0 < a ∧ 0 < nu ∧ 0 < m ∧ 0 ≤ y ∧ X.Shallow m M y ∧ a * nu * S.C ^ 2 < δ ∧ theta L m M y (a * L.D0 * S.C) (a * nu * S.C ^ 2) < δ ∧ ¬ ∀ᵐ x ∂S.vol, X.F x = 0

/-! ## D. A push for each halo, with OWH12's own clock equation -/

/-- Kinds i of calm charge. The flux of each is the pull of its own charge and does not know the clock. A i = a P_i, B i = a F_i, both given; n i = a nu_i; q = a^2 (sum of |P_i| W_i' - 2 W_i), either sign.
potential of kind i: div (D Y_i + N B_i) = 0;   clock: -D^2 N + (w + q) N - sum of A_i . D Y_i + 3 sum of n_i Y_i = the same number everywhere -/
def Kinds {k : ℕ} (S : Slice Ω) (w q : Ω → ℝ) (A B : Fin k → Ω → Vec) (n : Fin k → ℝ) (b : ℝ) (N : S.Fn) (Y : Fin k → S.Fn) (kap : ℝ) : Prop :=
  (∀ i, ∀ f : S.Fn, ∫ x, ⟪S.grad (Y i) x + (N : Ω → ℝ) x • B i x, S.grad f x⟫ ∂S.vol = 0) ∧
  ∀ f : S.Fn, ∫ x, ⟪S.grad N x, S.grad f x⟫ ∂S.vol + ∫ x, ((w x + q x) * (N : Ω → ℝ) x - ∑ i, ⟪A i x, S.grad (Y i) x⟫ + b * ∑ i, n i * (Y i : Ω → ℝ) x) * (f : Ω → ℝ) x ∂S.vol
    = kap * ∫ x, (f : Ω → ℝ) x ∂S.vol

/-- **V6. ONE ANSWER FOR MANY HALOS,** any number of them, at any depth: A0, B0, n0 bound the root of the sum of squares over kinds, and (q0 + (A0 + 3 n0 C) B0) C^2 < 1 -/
def V6 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (k : ℕ) (S : Slice Ω) (w q : Ω → ℝ) (A B : Fin k → Ω → Vec) (n : Fin k → ℝ) (b q0 A0 B0 n0 : ℝ) (N N' : S.Fn) (Y Y' : Fin k → S.Fn) (kap kap' : ℝ),
  (∀ x, 0 ≤ w x) → Integrable w S.vol → Integrable q S.vol → (∀ x, -q0 ≤ q x) → (∀ i, Measurable (A i)) → (∀ i, Measurable (B i)) →
  (∀ x, ∑ i, ‖A i x‖ ^ 2 ≤ A0 ^ 2) → (∀ x, ∑ i, ‖B i x‖ ^ 2 ≤ B0 ^ 2) → ∑ i, n i ^ 2 ≤ n0 ^ 2 → 0 ≤ q0 → 0 ≤ A0 → 0 ≤ B0 → 0 ≤ n0 → |b| ≤ 3 →
  Kinds S w q A B n b N Y kap → Kinds S w q A B n b N' Y' kap' → ∫ x, (N : Ω → ℝ) x ∂S.vol = ∫ x, (N' : Ω → ℝ) x ∂S.vol → (q0 + (A0 + 3 * n0 * S.C) * B0) * S.C ^ 2 < 1 →
  (∀ᵐ x ∂S.vol, (N : Ω → ℝ) x = (N' : Ω → ℝ) x) ∧ ∀ i, ∀ᵐ x ∂S.vol, S.grad (Y i) x = S.grad (Y' i) x

/-! ## E. Altered statements, to be proved false -/

/-- H1. V3 without the same mean pace -/
def H1 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (S : Slice Ω) (L : Law) (G : Given S) (a nu b : ℝ) (X Z : Answer S L G a nu b),
  0 < a → 0 ≤ nu → |b| ≤ 3 → (∃ m > 0, ∀ x, m ≤ (X.N : Ω → ℝ) x ∧ m ≤ (Z.N : Ω → ℝ) x) → SameEnergy X Z → 3 * (a * nu * S.C ^ 2) < 2 * √L.eps →
  ∀ᵐ x ∂S.vol, (X.N : Ω → ℝ) x = (Z.N : Ω → ℝ) x

/-- H2. V6 at any strength -/
def H2 : Prop := ∀ (Ω : Type) [MeasurableSpace Ω] (k : ℕ) (S : Slice Ω) (w q : Ω → ℝ) (A B : Fin k → Ω → Vec) (n : Fin k → ℝ) (b q0 A0 B0 n0 : ℝ) (N N' : S.Fn) (Y Y' : Fin k → S.Fn) (kap kap' : ℝ),
  (∀ x, 0 ≤ w x) → Integrable w S.vol → Integrable q S.vol → (∀ x, -q0 ≤ q x) → (∀ i, Measurable (A i)) → (∀ i, Measurable (B i)) →
  (∀ x, ∑ i, ‖A i x‖ ^ 2 ≤ A0 ^ 2) → (∀ x, ∑ i, ‖B i x‖ ^ 2 ≤ B0 ^ 2) → ∑ i, n i ^ 2 ≤ n0 ^ 2 → 0 ≤ q0 → 0 ≤ A0 → 0 ≤ B0 → 0 ≤ n0 → |b| ≤ 3 →
  Kinds S w q A B n b N Y kap → Kinds S w q A B n b N' Y' kap' → ∫ x, (N : Ω → ℝ) x ∂S.vol = ∫ x, (N' : Ω → ℝ) x ∂S.vol → ∀ᵐ x ∂S.vol, (N : Ω → ℝ) x = (N' : Ω → ℝ) x

end OWH15
