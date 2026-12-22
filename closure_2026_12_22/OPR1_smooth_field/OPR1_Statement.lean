import FEX4_Statement

/-! OPR1, frozen statements. Nothing is proved here: every `def ... : Prop` is a target or a named published theorem carried as a hypothesis.
Purpose: replace the home-made hypothesis `FEX4.InteriorC1` by a theorem as published, in its own generality, and check its hypotheses for form B. -/
noncomputable section
open MeasureTheory Metric Set
open scoped ContDiff
namespace OPR1
abbrev Sp (n : ℕ) := EuclideanSpace ℝ (Fin n)

/-- entry (i, j) of the derivative of a flux with respect to its last argument -/
def entry {n : ℕ} (F : Sp n → Sp n) (ξ : Sp n) (i j : Fin n) : ℝ := (fderiv ℝ F ξ (EuclideanSpace.single j 1)) i

/-- C_c^∞(Ω) -/
def TestIn {n : ℕ} (Ω : Set (Sp n)) (φ : Sp n → ℝ) : Prop := ContDiff ℝ ∞ φ ∧ HasCompactSupport φ ∧ tsupport φ ⊆ Ω

/-- Du is the distributional gradient of u in Ω -/
def WeakGrad {n : ℕ} (Ω : Set (Sp n)) (u : Sp n → ℝ) (Du : Sp n → Sp n) : Prop :=
  ∀ φ, TestIn Ω φ → ∀ v : Sp n, (∫ x in Ω, u x * fderiv ℝ φ x v) = - ∫ x in Ω, φ x * inner ℝ (Du x) v

/-- the Young function B(t) = ∫_0^t b -/
def Young (b : ℝ → ℝ) (t : ℝ) : ℝ := ∫ s in (0 : ℝ)..t, b s

/-- u has a version of class C^{1,β}_loc(Ω) whose gradient is Du -/
def HasC1beta {n : ℕ} (Ω : Set (Sp n)) (β : ℝ) (u : Sp n → ℝ) (Du : Sp n → Sp n) : Prop :=
  ∃ φ : Sp n → ℝ, ContDiffOn ℝ 1 φ Ω ∧ (∀ᵐ x ∂(volume.restrict Ω), φ x = u x ∧ gradient (𝕜 := ℝ) φ x = Du x) ∧
    ∀ K : Set (Sp n), IsCompact K → K ⊆ Ω → ∃ C : ℝ, ∀ x ∈ K, ∀ y ∈ K, ‖gradient (𝕜 := ℝ) φ x - gradient (𝕜 := ℝ) φ y‖ ≤ C * ‖x - y‖ ^ β

/-! ## 1. C. A. Antonini, Nonlinear Analysis (2026), doi 10.1016/j.na.2026.114266 = arXiv:2601.07140v3, Theorem 1.1 -/

/-- (1.2), (1.4), (1.5), (1.6), (1.11): b with a(t) = b(t)/t -/
structure Profile (b : ℝ → ℝ) (ia sa : ℝ) : Prop where
  cont : ContinuousOn b (Ici 0)
  smooth : ContDiffOn ℝ 1 b (Ioi 0)
  pos : ∀ t, 0 < t → 0 < b t
  mono : MonotoneOn b (Ioi 0)
  index : ∀ t, 0 < t → ia ≤ t * deriv (fun s => b s / s) t / (b t / t) ∧ t * deriv (fun s => b s / s) t / (b t / t) ≤ sa
  one : b 1 = 1

/-- (1.8), (1.9), (1.10): the flux A(x, ξ) on the closure of Ω -/
structure Flux {n : ℕ} (Ω : Set (Sp n)) (A : Sp n → Sp n → Sp n) (b : ℝ → ℝ) (lam Lam Lamh α : ℝ) : Prop where
  cont : ContinuousOn (fun z : Sp n × Sp n => A z.1 z.2) (closure Ω ×ˢ univ)
  diff : ∀ x ∈ closure Ω, ContDiffOn ℝ 1 (A x) {0}ᶜ
  growth : ∀ x ∈ closure Ω, ∀ ξ, ξ ≠ 0 → ∑ i, ∑ j, |entry (A x) ξ i j| ≤ Lam * (b ‖ξ‖ / ‖ξ‖)
  coercive : ∀ x ∈ closure Ω, ∀ ξ, ξ ≠ 0 → ∀ η : Sp n, lam * (b ‖ξ‖ / ‖ξ‖) * ‖η‖ ^ 2 ≤ ∑ i, ∑ j, entry (A x) ξ i j * η i * η j
  holder : ∀ x ∈ closure Ω, ∀ y ∈ closure Ω, ∀ ξ, ‖A x ξ - A y ξ‖ ≤ Lamh * (1 + b ‖ξ‖) * ‖x - y‖ ^ α
  zero : ∀ x ∈ closure Ω, ‖A x 0‖ ≤ Lam

/-- (1.12) with Section 2.2: u in W^{1,B}_loc(Ω) is a local weak solution of -div A(x, Du) = f -/
structure LocalSolution {n : ℕ} (Ω : Set (Sp n)) (A : Sp n → Sp n → Sp n) (b : ℝ → ℝ) (f u : Sp n → ℝ) (Du : Sp n → Sp n) : Prop where
  int_u : ∀ K, IsCompact K → K ⊆ Ω → IntegrableOn u K volume
  int_Du : ∀ K, IsCompact K → K ⊆ Ω → IntegrableOn Du K volume
  modular : ∀ K, IsCompact K → K ⊆ Ω → IntegrableOn (fun x => Young b ‖Du x‖) K volume
  weak : WeakGrad Ω u Du
  solves : ∀ φ, TestIn Ω φ → (∫ x in Ω, inner ℝ (A x (Du x)) (gradient φ x)) = ∫ x in Ω, f x * φ x

/-- the theorem with the sign condition on the lower ellipticity constant left as a parameter, so that the twin alters one hypothesis and nothing else.
The quantitative estimate (1.13) is left out: what is stated is weaker than what is published. -/
def LocalC1beta (good : ℝ → Prop) : Prop := ∀ (n : ℕ) (ia sa lam Lam α d : ℝ), 2 ≤ n → -1 < ia → ia ≤ sa → good lam → lam ≤ Lam → 0 < α → α ≤ 1 → (n : ℝ) < d →
  ∃ β : ℝ, 0 < β ∧ β < 1 ∧ ∀ (Ω : Set (Sp n)) (A : Sp n → Sp n → Sp n) (b : ℝ → ℝ) (Lamh : ℝ) (f u : Sp n → ℝ) (Du : Sp n → Sp n),
    IsOpen Ω → 0 < Lamh → Profile b ia sa → Flux Ω A b lam Lam Lamh α → (∀ K, IsCompact K → K ⊆ Ω → MemLp f (ENNReal.ofReal d) (volume.restrict K)) →
    LocalSolution Ω A b f u Du → HasC1beta Ω β u Du

/-- NOT PROVED here; carried as a hypothesis: Antonini 2026, Theorem 1.1 -/
def Antonini11 : Prop := LocalC1beta fun lam => 0 < lam

/-- twin: the lower ellipticity constant may be zero -/
def Antonini11NoEllipticity : Prop := LocalC1beta fun lam => 0 ≤ lam

/-! ## 2. G. M. Lieberman, Comm. PDE 16 (1991) 311, Theorem 1.7, interior form. RECONSTRUCTED from later papers that use it, not read in the original. -/

structure LProfile (g : ℝ → ℝ) (δ g0 : ℝ) : Prop where
  cont : ContinuousOn g (Ici 0)
  smooth : ContDiffOn ℝ 1 g (Ioi 0)
  pos : ∀ t, 0 < t → 0 < g t
  index : ∀ t, 0 < t → δ ≤ t * deriv g t / g t ∧ t * deriv g t / g t ≤ g0

structure LFlux {n : ℕ} (Ω : Set (Sp n)) (A : Sp n → ℝ → Sp n → Sp n) (B : Sp n → ℝ → Sp n → ℝ) (g : ℝ → ℝ) (lam Lam Lam1 M0 α : ℝ) : Prop where
  cont : Continuous fun z : Sp n × ℝ × Sp n => A z.1 z.2.1 z.2.2
  diff : ∀ x ∈ Ω, ∀ z, |z| ≤ M0 → ContDiffOn ℝ 1 (A x z) {0}ᶜ
  zero : ∀ x ∈ Ω, ∀ z, |z| ≤ M0 → A x z 0 = 0
  growth : ∀ x ∈ Ω, ∀ z, |z| ≤ M0 → ∀ p, p ≠ 0 → ∑ i, ∑ j, |entry (A x z) p i j| ≤ Lam * (g ‖p‖ / ‖p‖)
  coercive : ∀ x ∈ Ω, ∀ z, |z| ≤ M0 → ∀ p, p ≠ 0 → ∀ η : Sp n, lam * (g ‖p‖ / ‖p‖) * ‖η‖ ^ 2 ≤ ∑ i, ∑ j, entry (A x z) p i j * η i * η j
  holder : ∀ x ∈ Ω, ∀ y ∈ Ω, ∀ z w, |z| ≤ M0 → |w| ≤ M0 → ∀ p, ‖A x z p - A y w p‖ ≤ Lam1 * (1 + g ‖p‖) * (‖x - y‖ ^ α + |z - w| ^ α)
  source : ∀ x ∈ Ω, ∀ z, |z| ≤ M0 → ∀ p, |B x z p| ≤ Lam1 * (1 + g ‖p‖ * ‖p‖)

/-- u in W^{1,G}(Ω), |u| <= M0, is a bounded weak solution of div A(x, u, Du) + B(x, u, Du) = 0 -/
structure BoundedSolution {n : ℕ} (Ω : Set (Sp n)) (A : Sp n → ℝ → Sp n → Sp n) (B : Sp n → ℝ → Sp n → ℝ) (g : ℝ → ℝ) (M0 : ℝ) (u : Sp n → ℝ) (Du : Sp n → Sp n) : Prop where
  int_u : IntegrableOn u Ω volume
  int_Du : IntegrableOn Du Ω volume
  modular : IntegrableOn (fun x => Young g ‖Du x‖) Ω volume
  bound : ∀ᵐ x ∂(volume.restrict Ω), |u x| ≤ M0
  meas : AEStronglyMeasurable (fun x => B x (u x) (Du x)) (volume.restrict Ω)
  weak : WeakGrad Ω u Du
  solves : ∀ φ, TestIn Ω φ → (∫ x in Ω, inner ℝ (A x (u x) (Du x)) (gradient φ x)) = ∫ x in Ω, B x (u x) (Du x) * φ x

def BoundedC1beta (good : ℝ → Prop) : Prop := ∀ (n : ℕ) (δ g0 lam Lam Lam1 M0 α : ℝ), 2 ≤ n → 0 < δ → δ ≤ g0 → good lam → lam ≤ Lam → 0 < Lam1 → 0 < M0 → 0 < α → α ≤ 1 →
  ∃ β : ℝ, 0 < β ∧ β < 1 ∧ ∀ (Ω : Set (Sp n)) (A : Sp n → ℝ → Sp n → Sp n) (B : Sp n → ℝ → Sp n → ℝ) (g : ℝ → ℝ) (u : Sp n → ℝ) (Du : Sp n → Sp n),
    IsOpen Ω → IsConnected Ω → Bornology.IsBounded Ω → LProfile g δ g0 → LFlux Ω A B g lam Lam Lam1 M0 α → BoundedSolution Ω A B g M0 u Du → HasC1beta Ω β u Du

/-- NOT PROVED here; a hypothesis: the interior statement for which later papers cite Lieberman 1991, Theorem 1.7 -/
def Lieberman17 : Prop := BoundedC1beta fun lam => 0 < lam
def Lieberman17NoEllipticity : Prop := BoundedC1beta fun lam => 0 ≤ lam

/-! ## 3. Targets -/
open Astra63.Gap (Space)
open FEX1 (Potential Solves)

/-- T1 -/
def InteriorFromAntonini (K : SOB1.Coef) : Prop := Antonini11 → FEX4.InteriorC1 K
/-- T2 -/
def SmoothFromAntonini (K : SOB1.Coef) : Prop := Antonini11 → FEX4.OneSmoothField K
/-- T3, no unproved premise: potentials of the law's fields are bounded on every ball -/
def LocallyBounded (K : SOB1.Coef) : Prop := ∀ (f u : Space → ℝ) (g : Space → Space), Continuous f → HasCompactSupport f → Potential u g → Solves K f g →
  ∀ R : ℝ, 0 < R → ∃ M : ℝ, ∀ᵐ x : Space ∂volume, x ∈ ball (0 : Space) R → |u x| ≤ M
/-- T4 -/
def InteriorFromLieberman (K : SOB1.Coef) : Prop := Lieberman17 → FEX4.InteriorC1 K
/-- T5: the hypotheses of Antonini's theorem are met, for form B, by a field that is not zero, with matter in it -/
def WitnessAntonini (K : SOB1.Coef) : Prop := ∃ (A : Sp 3 → Sp 3 → Sp 3) (b : ℝ → ℝ) (ia sa lam Lam Lamh : ℝ) (f u : Sp 3 → ℝ) (Du : Sp 3 → Sp 3),
  -1 < ia ∧ ia ≤ sa ∧ 0 < lam ∧ lam ≤ Lam ∧ 0 < Lamh ∧ Profile b ia sa ∧ Flux univ A b lam Lam Lamh 1 ∧ (∀ x ξ, A x ξ = K.Df ξ) ∧
  (∀ S, IsCompact S → S ⊆ univ → MemLp f (ENNReal.ofReal 4) (volume.restrict S)) ∧ LocalSolution univ A b f u Du ∧ (∃ x, f x ≠ 0) ∧ ¬ Du =ᵐ[volume] 0
/-- T6: the same for the reconstructed theorem, on the unit ball -/
def WitnessLieberman (K : SOB1.Coef) : Prop := ∃ (A : Sp 3 → ℝ → Sp 3 → Sp 3) (B : Sp 3 → ℝ → Sp 3 → ℝ) (g : ℝ → ℝ) (δ g0 lam Lam Lam1 M0 : ℝ) (u : Sp 3 → ℝ) (Du : Sp 3 → Sp 3),
  0 < δ ∧ δ ≤ g0 ∧ 0 < lam ∧ lam ≤ Lam ∧ 0 < Lam1 ∧ 0 < M0 ∧ LProfile g δ g0 ∧ LFlux (ball 0 1) A B g lam Lam Lam1 M0 1 ∧ (∀ x z p, A x z p = K.Df p) ∧
  BoundedSolution (ball 0 1) A B g M0 u Du ∧ ¬ Du =ᵐ[volume.restrict (ball 0 1)] 0
/-- T7, T8: with the lower ellipticity constant allowed to be zero both statements are false -/
def TwinAntonini : Prop := ¬ Antonini11NoEllipticity
def TwinLieberman : Prop := ¬ Lieberman17NoEllipticity
end OPR1
