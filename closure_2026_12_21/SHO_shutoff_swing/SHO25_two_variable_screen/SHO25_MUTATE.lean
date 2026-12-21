/-
TWIN: one premise or conclusion changed in each theorem below; every one must fail on its own.
SHO25: which pairs of variables can carry a screen (finite geometry), and the clock's dispersion with a lambda K^2 term.
Coordinates are thousandths of a decade: r = log10(size / m), m = log10(mass / kg), e = log10(external field / (m s^-2)).
The points are premises: values inside the ranges of ALT1 (log10, SI), the dwarf table, SPARC and the ultra-diffuse galaxy table, the same
points on both footings. The Newton constant drops out of every comparison. The dispersion formula `w2` is derived in sho25.py, section 5.
Says nothing about nature. Build: cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_21/SHO_shutoff_swing/SHO25_two_variable_screen/SHO25_MUTATE.lean
-/
import Mathlib

namespace SHO25

structure Pt where
  r : ℤ
  m : ℤ
  e : ℤ

/-- a variable is p r + q m + s e -/
structure V where
  p : ℤ
  q : ℤ
  s : ℤ
def V.at (v : V) (x : Pt) : ℤ := v.p * x.r + v.q * x.m + v.s * x.e

def size : V := ⟨1, 0, 0⟩
def mass : V := ⟨0, 1, 0⟩
def dens : V := ⟨-3, 1, 0⟩   -- density, tide, orbit time
def gint : V := ⟨-2, 1, 0⟩   -- internal field
def pot : V := ⟨-1, 1, 0⟩    -- potential
def ext : V := ⟨0, 0, 1⟩     -- external field

-- must be screened
def mercury : Pt := ⟨10763, 30299, -9721⟩
def saturn : Pt := ⟨12156, 30299, -9721⟩
def pal4a : Pt := ⟨17609, 34345, -11000⟩
def pal4b : Pt := ⟨17689, 34345, -11000⟩
-- must follow the law
def wb1 : Pt := ⟨14477, 29999, -9721⟩
def wb2 : Pt := ⟨15651, 29999, -9721⟩
def wb3 : Pt := ⟨14477, 30696, -9721⟩
-- the galaxies' external fields are not used by any theorem that names them; set to 0
def sculptor1 : Pt := ⟨18941, 37040, 0⟩
def sculptor2 : Pt := ⟨18941, 37165, 0⟩
def draco : Pt := ⟨18834, 36052, 0⟩
def wlm : Pt := ⟨19814, 38511, 0⟩
def sextans : Pt := ⟨19331, 36252, 0⟩
def d631 : Pt := ⟨20288, 39046, 0⟩
def ugc2487 : Pt := ⟨20792, 41690, 0⟩
-- ultra-diffuse galaxies, which G10c wants below the law
def agc258471 : Pt := ⟨20268, 38469, 0⟩
def agc268200 : Pt := ⟨20328, 39432, 0⟩
def agc333214 : Pt := ⟨20245, 38848, 0⟩

def SCR : List Pt := [mercury, saturn, pal4a, pal4b]
def HUD : List Pt := [agc258471, agc268200, agc333214]
def LAW : List Pt := [wb1, wb2, wb3, sculptor1, sculptor2, draco, wlm, sextans, d631, ugc2487]

/-- `P` is a screened region with a monotone boundary: going further in direction (s, t) from a screened place stays screened -/
def Mono (s t : ℤ) (P : ℤ → ℤ → Prop) : Prop := ∀ a b c d, s * a ≤ s * c → t * b ≤ t * d → P a b → P c d

/-- some monotone region, in one of the four orientations, holds every point of S and no point of L -/
def Separates (S L : List Pt) (u v : V) : Prop :=
  ∃ s ∈ [(1 : ℤ), -1], ∃ t ∈ [(1 : ℤ), -1], ∃ P, Mono s t P ∧ (∀ a ∈ S, P (u.at a) (v.at a)) ∧ ∀ b ∈ L, ¬ P (u.at b) (v.at b)

def Blocked (S L : List Pt) (u v : V) : Prop :=
  ∀ s ∈ [(1 : ℤ), -1], ∀ t ∈ [(1 : ℤ), -1], ∃ a ∈ S, ∃ b ∈ L, s * u.at a ≤ s * u.at b ∧ t * v.at a ≤ t * v.at b
instance (S L : List Pt) (u v : V) : Decidable (Blocked S L u v) := by unfold Blocked; infer_instance

theorem not_separates {S L : List Pt} {u v : V} (h : Blocked S L u v) : ¬ Separates S L u v := by
  rintro ⟨s, hs, t, ht, P, hP, hS, hL⟩
  obtain ⟨a, ha, b, hb, h1, h2⟩ := h s hs t ht
  exact hL b hb (hP _ _ _ _ h1 h2 (hS a ha))

theorem MUT_not_separates {S L : List Pt} {u v : V} (h : Blocked S L u v) : ¬ Separates S L v v := by
  rintro ⟨s, hs, t, ht, P, hP, hS, hL⟩
  obtain ⟨a, ha, b, hb, h1, h2⟩ := h s hs t ht
  exact hL b hb (hP _ _ _ _ h1 h2 (hS a ha))

/-- no straight line in (log size, log mass), hence in no pair of internal power-law variables: four named points are enough -/
theorem MUT_straight_none (a b c : ℝ) (h1 : c < a * 12156 + b * 30299) (h2 : c < a * 10763 + b * 30299)
    (h3 : a * 14477 + b * 30696 < c) (h4 : a * 20792 + b * 41690 < c) : False := by nlinarith

/-- the internal field with any other internal variable: no monotone boundary -/
theorem MUT_internal_field_pairs_none : ∀ u ∈ [size, mass, dens, pot], ¬ Separates SCR LAW u size := by
  intro u hu; apply not_separates; revert u; decide

/-- mass and external field: the Sun and the binaries share both -/
theorem MUT_mass_external_none : ¬ Separates [saturn] [wb1] mass ext := not_separates (by decide)

/-- without the ultra-diffuse galaxies some pairs do separate these points: the negatives above are not automatic -/
theorem MUT_size_mass_separates : Separates (HUD ++ SCR) LAW size mass := by
  refine ⟨-1, by decide, 1, by decide, fun x y => (x ≤ 12156 ∧ 30299 ≤ y) ∨ (x ≤ 17689 ∧ 34345 ≤ y), ?_, by decide, by decide⟩
  intro a b c d h1 h2 h3; omega

/-- with three ultra-diffuse galaxies to be screened too, no pair of different internal variables has a monotone boundary -/
theorem MUT_udg_all_internal_none : ∀ x ∈ [(size, mass), (size, dens), (size, gint), (size, pot), (mass, dens), (mass, gint), (mass, pot),
    (dens, gint), (dens, pot), (gint, pot)], ¬ Separates SCR LAW x.1 x.2 := by
  intro x hx; apply not_separates; revert x; decide

/-- size and external field separate for all values inside the ranges (units: decades, SI) -/
theorem MUT_size_external_separates {r e : ℝ} : (r ≤ 12.157 ∧ -10 ≤ e → r < 13 ∨ (r < 18 ∧ e < -10.5)) ∧ (r ≤ 17.691 ∧ e ≤ -10.8 → r < 13 ∨ (r < 18 ∧ e < -10.5))
    ∧ (14.475 ≤ r ∧ -9.73 ≤ e → ¬ (r < 13 ∨ (r < 18 ∧ e < -10.5))) ∧ (17.5 ≤ r → ¬ (r < 13 ∨ (r < 18 ∧ e < -10.5))) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · rintro ⟨h, _⟩; left; linarith
  · rintro ⟨h, h'⟩; right; constructor <;> linarith
  · rintro ⟨h, h'⟩ (h1 | ⟨_, h2⟩) <;> linarith
  · rintro h (h1 | ⟨h2, _⟩) <;> linarith

/-- clock frequency squared over (c k)^2: alpha is the acceleration coefficient at this wavenumber, lam the coefficient of K^2 -/
noncomputable def w2 (al lam : ℝ) : ℝ := lam * (2 - al) / (al * (2 + 3 * lam))

/-- the law's slope W > 0 and the filter F give an acceleration coefficient between 0 and 2 -/
theorem MUT_filtered_alpha_range {W F : ℝ} (hW : 0 < W) (hF : F ≠ 0) : 0 < 2 * W * F ^ 2 / (1 + W * F ^ 2) ∧ 2 * W * F ^ 2 / (1 + W * F ^ 2) < 1 := by
  have h : 0 < W * F ^ 2 := by positivity
  constructor
  · positivity
  · rw [div_lt_iff₀ (by linarith)]; linarith

theorem MUT_lambda_stable {al lam : ℝ} (h0 : 0 < al) (h2 : al < 3) (hl : 0 < lam) : 0 < w2 al lam ∧ 0 < (4 + 6 * lam) / lam := by
  unfold w2; have : 0 < 2 - al := by linarith
  constructor <;> positivity

/-- if the clock also carries a charge (alpha -> alpha + mu2 / k^2) every lambda > 0 has growing long waves -/
theorem MUT_lambda_with_clock_dust_unstable {al lam mu2 : ℝ} (h0 : 0 < al) (hl : 0 < lam) (_hm : 0 < mu2) : ∀ k : ℝ, 0 < k → k ^ 2 < mu2 * 2 → w2 (al + mu2 / k ^ 2) lam < 0 := by
  intro k hk h
  have h1 : 2 < mu2 / k ^ 2 := by rw [lt_div_iff₀ (by positivity)]; linarith
  unfold w2
  apply div_neg_of_neg_of_pos
  · apply mul_neg_of_pos_of_neg hl; linarith
  · apply mul_pos <;> linarith

end SHO25
