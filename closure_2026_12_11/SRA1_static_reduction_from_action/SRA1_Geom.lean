import SRA1_Defs

/-!
# SRA1_Geom: block C, the Hilbert density of the static spherical configuration

Closed-form tables (lowered metric, its derivatives, Christoffel symbols and their derivatives, the diagonal Ricci
tensor) for g = diag(-N^2, B^2, B^2 r^2, B^2 r^2 sin^2 theta), each proved equal to HIL1's first-principles object
on the chart domain `D6 U`, in the pattern of BHS1 A5 (`Gam_cf`, `pd_Gam1`, `Ric_cf`).
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
-/

noncomputable section
namespace SRA1
open BHS1.A5 BHS1.A6 HIL1 MeasureTheory
open scoped ContDiff

variable {U : Set ℝ} {N B p : ℝ → ℝ} {lam : X → ℝ}

/-! ## Tables (sympy closed forms, transcribed; each proved below) -/

def ge_gcf (N N1 N2 B B1 B2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![((-1:ℝ) * (N r ^ 2)), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (B r ^ 2), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((B r ^ 2) * (r ^ 2)), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((B r ^ 2) * (Real.sin θ ^ 2) * (r ^ 2))]]
def ge_dgr (N N1 N2 B B1 B2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![((-2:ℝ) * N r * N1 r), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), ((2:ℝ) * B r * B1 r), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((2:ℝ) * B r * r * (B r + (B1 r * r))), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((2:ℝ) * B r * r * (Real.sin θ ^ 2) * (B r + (B1 r * r)))]]
def ge_dgt (N N1 N2 B B1 B2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((2:ℝ) * Real.cos θ * Real.sin θ * (B r ^ 2) * (r ^ 2))]]
def ge_Gcf (N N1 N2 B B1 B2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → Fin 4 → ℝ := ![![![(0:ℝ), (N1 r * (N r)⁻¹), (0:ℝ), (0:ℝ)], ![(N1 r * (N r)⁻¹), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)]], ![![(N r * N1 r * ((B r) ^ 2)⁻¹), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (B1 r * (B r)⁻¹), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (r * (B r)⁻¹ * (((-1:ℝ) * B r) + ((-1:ℝ) * B1 r * r))), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (r * (B r)⁻¹ * (Real.sin θ ^ 2) * (((-1:ℝ) * B r) + ((-1:ℝ) * B1 r * r)))]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((B r)⁻¹ * (r)⁻¹ * (B r + (B1 r * r))), (0:ℝ)], ![(0:ℝ), ((B r)⁻¹ * (r)⁻¹ * (B r + (B1 r * r))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * Real.cos θ * Real.sin θ)]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((B r)⁻¹ * (r)⁻¹ * (B r + (B1 r * r)))], ![(0:ℝ), (0:ℝ), (0:ℝ), (Real.cos θ * (Real.sin θ)⁻¹)], ![(0:ℝ), ((B r)⁻¹ * (r)⁻¹ * (B r + (B1 r * r))), (Real.cos θ * (Real.sin θ)⁻¹), (0:ℝ)]]]
def ge_dGr (N N1 N2 B B1 B2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → Fin 4 → ℝ := ![![![(0:ℝ), (((N r) ^ 2)⁻¹ * (((-1:ℝ) * (N1 r ^ 2)) + (N r * N2 r))), (0:ℝ), (0:ℝ)], ![(((N r) ^ 2)⁻¹ * (((-1:ℝ) * (N1 r ^ 2)) + (N r * N2 r))), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)]], ![![(((B r) ^ 3)⁻¹ * ((B r * (N1 r ^ 2)) + (B r * N r * N2 r) + ((-2:ℝ) * B1 r * N r * N1 r))), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (((B r) ^ 2)⁻¹ * (((-1:ℝ) * (B1 r ^ 2)) + (B r * B2 r))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (((B r) ^ 2)⁻¹ * (((-1:ℝ) * (B r ^ 2)) + ((B1 r ^ 2) * (r ^ 2)) + ((-1:ℝ) * B r * B2 r * (r ^ 2)) + ((-2:ℝ) * B r * B1 r * r))), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (((B r) ^ 2)⁻¹ * (Real.sin θ ^ 2) * (((-1:ℝ) * (B r ^ 2)) + ((B1 r ^ 2) * (r ^ 2)) + ((-1:ℝ) * B r * B2 r * (r ^ 2)) + ((-2:ℝ) * B r * B1 r * r)))]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (((B r) ^ 2)⁻¹ * ((r) ^ 2)⁻¹ * (((-1:ℝ) * (B r ^ 2)) + ((-1:ℝ) * (B1 r ^ 2) * (r ^ 2)) + (B r * B2 r * (r ^ 2)))), (0:ℝ)], ![(0:ℝ), (((B r) ^ 2)⁻¹ * ((r) ^ 2)⁻¹ * (((-1:ℝ) * (B r ^ 2)) + ((-1:ℝ) * (B1 r ^ 2) * (r ^ 2)) + (B r * B2 r * (r ^ 2)))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (((B r) ^ 2)⁻¹ * ((r) ^ 2)⁻¹ * (((-1:ℝ) * (B r ^ 2)) + ((-1:ℝ) * (B1 r ^ 2) * (r ^ 2)) + (B r * B2 r * (r ^ 2))))], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (((B r) ^ 2)⁻¹ * ((r) ^ 2)⁻¹ * (((-1:ℝ) * (B r ^ 2)) + ((-1:ℝ) * (B1 r ^ 2) * (r ^ 2)) + (B r * B2 r * (r ^ 2)))), (0:ℝ), (0:ℝ)]]]
def ge_dGt (N N1 N2 B B1 B2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → Fin 4 → ℝ := ![![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((2:ℝ) * Real.cos θ * Real.sin θ * r * (B r)⁻¹ * (((-1:ℝ) * B r) + ((-1:ℝ) * B1 r * r)))]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((Real.sin θ ^ 2) + ((-1:ℝ) * (Real.cos θ ^ 2)))]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (((Real.sin θ) ^ 2)⁻¹ * (((-1:ℝ) * (Real.cos θ ^ 2)) + ((-1:ℝ) * (Real.sin θ ^ 2))))], ![(0:ℝ), (0:ℝ), (((Real.sin θ) ^ 2)⁻¹ * (((-1:ℝ) * (Real.cos θ ^ 2)) + ((-1:ℝ) * (Real.sin θ ^ 2)))), (0:ℝ)]]]
def ge_Riccf (N N1 N2 B B1 B2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → ℝ := ![(N r * ((B r) ^ 3)⁻¹ * (r)⁻¹ * (((2:ℝ) * B r * N1 r) + (B r * N2 r * r) + (B1 r * N1 r * r))), (((B r) ^ 2)⁻¹ * (N r)⁻¹ * (r)⁻¹ * (((-1:ℝ) * N2 r * r * (B r ^ 2)) + ((-2:ℝ) * B r * B1 r * N r) + ((2:ℝ) * N r * r * (B1 r ^ 2)) + (B r * B1 r * N1 r * r) + ((-2:ℝ) * B r * B2 r * N r * r))), (r * (B r)⁻¹ * (N r)⁻¹ * (((-1:ℝ) * B r * N1 r) + ((-3:ℝ) * B1 r * N r) + ((-1:ℝ) * B1 r * N1 r * r) + ((-1:ℝ) * B2 r * N r * r))), (r * (B r)⁻¹ * (N r)⁻¹ * (Real.sin θ ^ 2) * (((-1:ℝ) * B r * N1 r) + ((-3:ℝ) * B1 r * N r) + ((-1:ℝ) * B1 r * N1 r * r) + ((-1:ℝ) * B2 r * N r * r)))]

/-! ## The tables equal HIL1's objects on `D6 U` (general N1, N2, B1, B2 with derivative hypotheses) -/

section ge_general
variable {N1 N2 B1 B2 : ℝ → ℝ}

/-- the hypotheses used by the tables: positivity and first/second derivatives on U. -/
structure ge_Hyp (U : Set ℝ) (N N1 N2 B B1 B2 : ℝ → ℝ) : Prop where
  hU : IsOpen U
  pos : ∀ r ∈ U, 0 < r
  Np : ∀ r ∈ U, 0 < N r
  Bp : ∀ r ∈ U, 0 < B r
  dN : ∀ r ∈ U, HasDerivAt N (N1 r) r
  dN1 : ∀ r ∈ U, HasDerivAt N1 (N2 r) r
  dB : ∀ r ∈ U, HasDerivAt B (B1 r) r
  dB1 : ∀ r ∈ U, HasDerivAt B1 (B2 r) r

lemma ge_low (hH : ge_Hyp U N N1 N2 B B1 B2) {y : X} (hy : y ∈ D6 U) (a b : Fin 4) :
    low (sGf N B) a b y = ge_gcf N N1 N2 B B1 B2 (y 1) (y 2) a b := by
  have h1 : y 1 ≠ 0 := (hH.pos _ hy.1).ne'
  have h2 : Real.sin (y 2) ≠ 0 := hy.2.ne'
  have h3 : N (y 1) ≠ 0 := (hH.Np _ hy.1).ne'
  have h4 : B (y 1) ≠ 0 := (hH.Bp _ hy.1).ne'
  unfold low gl mat
  fin_cases a <;> fin_cases b <;>
    simp [det4, cof, sGf, scf, ge_gcf, Matrix.cons_val] <;> field_simp

lemma ge_low_on (hH : ge_Hyp U N N1 N2 B B1 B2) (a b : Fin 4) :
    ∀ y ∈ D6 U, low (sGf N B) a b y = (fun r θ => ge_gcf N N1 N2 B B1 B2 r θ a b) (y 1) (y 2) :=
  fun _ hy => ge_low hH hy a b

lemma ge_pdl0 (hH : ge_Hyp U N N1 N2 B B1 B2) {y : X} (hy : y ∈ D6 U) (a b : Fin 4) :
    pd 0 (low (sGf N B) a b) y = 0 := by
  rw [pd_congr (isOpen_D6 hH.hU) (ge_low_on hH a b) hy]
  exact pd0 (fun r θ => ge_gcf N N1 N2 B B1 B2 r θ a b) y

lemma ge_pdl3 (hH : ge_Hyp U N N1 N2 B B1 B2) {y : X} (hy : y ∈ D6 U) (a b : Fin 4) :
    pd 3 (low (sGf N B) a b) y = 0 := by
  rw [pd_congr (isOpen_D6 hH.hU) (ge_low_on hH a b) hy]
  exact pd3 (fun r θ => ge_gcf N N1 N2 B B1 B2 r θ a b) y

lemma ge_pdl1 (hH : ge_Hyp U N N1 N2 B B1 B2) {y : X} (hy : y ∈ D6 U) (a b : Fin 4) :
    pd 1 (low (sGf N B) a b) y = ge_dgr N N1 N2 B B1 B2 (y 1) (y 2) a b := by
  rw [pd_congr (isOpen_D6 hH.hU) (ge_low_on hH a b) hy]
  refine (pd1 (fun r θ => ge_gcf N N1 N2 B B1 B2 r θ a b) y).trans ?_
  have e1 := hH.dN _ hy.1
  have e2 := hH.dB _ hy.1
  fin_cases a <;> fin_cases b <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, ge_gcf, ge_dgr, Matrix.cons_val] <;>
    first | (simp; done) | hd_close

lemma ge_pdl2 (hH : ge_Hyp U N N1 N2 B B1 B2) {y : X} (hy : y ∈ D6 U) (a b : Fin 4) :
    pd 2 (low (sGf N B) a b) y = ge_dgt N N1 N2 B B1 B2 (y 1) (y 2) a b := by
  rw [pd_congr (isOpen_D6 hH.hU) (ge_low_on hH a b) hy]
  refine (pd2 (fun r θ => ge_gcf N N1 N2 B B1 B2 r θ a b) y).trans ?_
  fin_cases a <;> fin_cases b <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, ge_gcf, ge_dgt, Matrix.cons_val] <;>
    first | (simp; done) | hd_close

lemma ge_Gam (hH : ge_Hyp U N N1 N2 B B1 B2) {y : X} (hy : y ∈ D6 U) (a b c : Fin 4) :
    GamG (sGf N B) a b c y = ge_Gcf N N1 N2 B B1 B2 (y 1) (y 2) a b c := by
  have h1 : y 1 ≠ 0 := (hH.pos _ hy.1).ne'
  have h2 : Real.sin (y 2) ≠ 0 := hy.2.ne'
  have h3 : N (y 1) ≠ 0 := (hH.Np _ hy.1).ne'
  have h4 : B (y 1) ≠ 0 := (hH.Bp _ hy.1).ne'
  have P0 := ge_pdl0 hH hy
  have P1 := ge_pdl1 hH hy
  have P2 := ge_pdl2 hH hy
  have P3 := ge_pdl3 hH hy
  fin_cases a <;> fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, GamG, Fin.sum_univ_four, P0, P1, P2, P3,
      sGf, scf, ge_dgr, ge_dgt, ge_Gcf, Matrix.cons_val] <;>
    fs_close

lemma ge_Gam_on (hH : ge_Hyp U N N1 N2 B B1 B2) (a b c : Fin 4) :
    ∀ y ∈ D6 U, GamG (sGf N B) a b c y = (fun r θ => ge_Gcf N N1 N2 B B1 B2 r θ a b c) (y 1) (y 2) :=
  fun _ hy => ge_Gam hH hy a b c

lemma ge_pdG0 (hH : ge_Hyp U N N1 N2 B B1 B2) {y : X} (hy : y ∈ D6 U) (a b c : Fin 4) :
    pd 0 (GamG (sGf N B) a b c) y = 0 := by
  rw [pd_congr (isOpen_D6 hH.hU) (ge_Gam_on hH a b c) hy]
  exact pd0 (fun r θ => ge_Gcf N N1 N2 B B1 B2 r θ a b c) y

lemma ge_pdG3 (hH : ge_Hyp U N N1 N2 B B1 B2) {y : X} (hy : y ∈ D6 U) (a b c : Fin 4) :
    pd 3 (GamG (sGf N B) a b c) y = 0 := by
  rw [pd_congr (isOpen_D6 hH.hU) (ge_Gam_on hH a b c) hy]
  exact pd3 (fun r θ => ge_Gcf N N1 N2 B B1 B2 r θ a b c) y

lemma ge_pdG1 (hH : ge_Hyp U N N1 N2 B B1 B2) {y : X} (hy : y ∈ D6 U) (a b c : Fin 4) :
    pd 1 (GamG (sGf N B) a b c) y = ge_dGr N N1 N2 B B1 B2 (y 1) (y 2) a b c := by
  rw [pd_congr (isOpen_D6 hH.hU) (ge_Gam_on hH a b c) hy]
  refine (pd1 (fun r θ => ge_Gcf N N1 N2 B B1 B2 r θ a b c) y).trans ?_
  have h1 : y 1 ≠ 0 := (hH.pos _ hy.1).ne'
  have h3 : N (y 1) ≠ 0 := (hH.Np _ hy.1).ne'
  have h4 : B (y 1) ≠ 0 := (hH.Bp _ hy.1).ne'
  have h5 : B (y 1) ^ 2 ≠ 0 := pow_ne_zero 2 h4
  have e1 := hH.dN _ hy.1
  have e2 := hH.dB _ hy.1
  have e3 := hH.dN1 _ hy.1
  have e4 := hH.dB1 _ hy.1
  fin_cases a <;> fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, ge_Gcf, ge_dGr, Matrix.cons_val] <;>
    first | (simp; done) | hd_close

lemma ge_pdG2 (hH : ge_Hyp U N N1 N2 B B1 B2) {y : X} (hy : y ∈ D6 U) (a b c : Fin 4) :
    pd 2 (GamG (sGf N B) a b c) y = ge_dGt N N1 N2 B B1 B2 (y 1) (y 2) a b c := by
  rw [pd_congr (isOpen_D6 hH.hU) (ge_Gam_on hH a b c) hy]
  refine (pd2 (fun r θ => ge_Gcf N N1 N2 B B1 B2 r θ a b c) y).trans ?_
  have h1 : y 1 ≠ 0 := (hH.pos _ hy.1).ne'
  have h2 : Real.sin (y 2) ≠ 0 := hy.2.ne'
  have h4 : B (y 1) ≠ 0 := (hH.Bp _ hy.1).ne'
  fin_cases a <;> fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, ge_Gcf, ge_dGt, Matrix.cons_val] <;>
    first | (simp; done) | hd_close

lemma ge_Ric (hH : ge_Hyp U N N1 N2 B B1 B2) {y : X} (hy : y ∈ D6 U) (b : Fin 4) :
    RicG (sGf N B) b b y = ge_Riccf N N1 N2 B B1 B2 (y 1) (y 2) b := by
  have h1 : y 1 ≠ 0 := (hH.pos _ hy.1).ne'
  have h2 : Real.sin (y 2) ≠ 0 := hy.2.ne'
  have h3 : N (y 1) ≠ 0 := (hH.Np _ hy.1).ne'
  have h4 : B (y 1) ≠ 0 := (hH.Bp _ hy.1).ne'
  have P0 := ge_pdG0 hH hy
  have P1 := ge_pdG1 hH hy
  have P2 := ge_pdG2 hH hy
  have P3 := ge_pdG3 hH hy
  have GC := ge_Gam hH hy
  fin_cases b <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, RicG, Fin.sum_univ_four, P0, P1, P2, P3, GC, ge_Gcf,
      ge_dGr, ge_dGt, ge_Riccf, Matrix.cons_val] <;>
    fs_close

lemma ge_RsG (hH : ge_Hyp U N N1 N2 B B1 B2) {y : X} (hy : y ∈ D6 U) :
    RsG (sGf N B) y = ∑ b, scf N B (y 1) (y 2) b b * ge_Riccf N N1 N2 B B1 B2 (y 1) (y 2) b := by
  unfold RsG
  refine Finset.sum_congr rfl fun b _ => ?_
  rw [Fin.sum_univ_four]
  fin_cases b <;> simp [sGf, scf, Matrix.cons_val, ge_Ric hH hy]

end ge_general

/-! ## Specialisation to SData: N1 = N', N2 = N'' -/

lemma ge_hyp (hS : SData U N B) : ge_Hyp U N (deriv N) (deriv (deriv N)) B (deriv B) (deriv (deriv B)) := by
  have hdN := hS.N_smooth.deriv_of_isOpen hS.hU (m := ∞) (by simp)
  have hdB := hS.B_smooth.deriv_of_isOpen hS.hU (m := ∞) (by simp)
  have dif : ∀ {f : ℝ → ℝ}, ContDiffOn ℝ ∞ f U → ∀ r ∈ U, HasDerivAt f (deriv f r) r := fun hf r hr =>
    ((hf.contDiffAt (hS.hU.mem_nhds hr)).differentiableAt (by simp)).hasDerivAt
  exact ⟨hS.hU, hS.pos, hS.N_pos, hS.B_pos, dif hS.N_smooth, dif hdN, dif hS.B_smooth, dif hdB⟩

lemma ge_sq (hS : SData U N B) {x : X} (hx : x ∈ D6 U) :
    HIL1.sq (sGf N B) x = N (x 1) * B (x 1) ^ 3 * x 1 ^ 2 * Real.sin (x 2) := by
  have h1 := hS.pos _ hx.1
  have h2 := hx.2
  have h3 := hS.N_pos _ hx.1
  have h4 := hS.B_pos _ hx.1
  have hp : 0 < N (x 1) * B (x 1) ^ 3 * x 1 ^ 2 * Real.sin (x 2) := by positivity
  have hd : -det4 (mat (sGf N B) x) = ((N (x 1) * B (x 1) ^ 3 * x 1 ^ 2 * Real.sin (x 2))⁻¹) ^ 2 := by
    simp [det4, mat, sGf, scf, Matrix.cons_val]
    field_simp
  unfold HIL1.sq Sg
  rw [hd, Real.sqrt_sq (inv_pos.mpr hp).le, inv_inv]


/-- C1: HIL1's Ricci scalar of the static configuration, closed form (needs N, B twice differentiable: SData). -/
theorem RsG_static (hS : SData U N B) {x : X} (hx : x ∈ D6 U) : RsG (sGf N B) x = RsS N B (x 1) := by
  have hH := ge_hyp hS
  rw [ge_RsG hH hx]
  have h1 : x 1 ≠ 0 := (hS.pos _ hx.1).ne'
  have h2 : Real.sin (x 2) ≠ 0 := hx.2.ne'
  have h3 : N (x 1) ≠ 0 := (hS.N_pos _ hx.1).ne'
  have h4 : B (x 1) ≠ 0 := (hS.B_pos _ hx.1).ne'
  simp only [Fin.sum_univ_four, scf, ge_Riccf, RsS, Matrix.cons_val, Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk]
  field_simp
  ring

/-- C2 (main of block C): sqrt(-g)(R - 2 Lam)/(4K) = sin theta [ Vg'/(4K) + r^2 (4N'B' + 2N B'^2/B)/(4K)
  - Lam N B^3 r^2/(2K) ], Vg = -r^2 (4 N B' + 2 B N'). Exact; the first term is a total r-derivative. -/
theorem LEH_static (hS : SData U N B) {x : X} (hx : x ∈ D6 U) (Lam K : ℝ) :
    LEH Lam K (sGf N B) x =
      Real.sin (x 2) * (deriv (Vg N B) (x 1) / (4 * K) +
        lgrav Lam K (x 1) (N (x 1)) (deriv N (x 1)) (B (x 1)) (deriv B (x 1))) := by
  have hH := ge_hyp hS
  have e1 := hH.dN _ hx.1
  have e2 := hH.dB _ hx.1
  have e3 := hH.dN1 _ hx.1
  have e4 := hH.dB1 _ hx.1
  have h1 : x 1 ≠ 0 := (hS.pos _ hx.1).ne'
  have h3 : N (x 1) ≠ 0 := (hS.N_pos _ hx.1).ne'
  have h4 : B (x 1) ≠ 0 := (hS.B_pos _ hx.1).ne'
  have hV : deriv (Vg N B) (x 1) = -(2 * x 1 * (4 * N (x 1) * deriv B (x 1) + 2 * B (x 1) * deriv N (x 1)) +
      x 1 ^ 2 * (4 * deriv N (x 1) * deriv B (x 1) + 4 * N (x 1) * deriv (deriv B) (x 1) +
        2 * deriv B (x 1) * deriv N (x 1) + 2 * B (x 1) * deriv (deriv N) (x 1))) := by
    unfold Vg
    hd_close
  unfold LEH
  rw [ge_sq hS hx, RsG_static hS hx, hV]
  unfold lgrav RsS
  rcases eq_or_ne K 0 with hK | hK
  · simp [hK]
  field_simp
  ring

/-- C3: on flat slices (B = 1, B' = 0) the Hilbert density carries no gradient term at all: the Newtonian
-(grad Phi)^2/(2K) of L_static needs the spatial potential (B != 1). -/
theorem lgrav_flat (Lam K r n n1 : ℝ) : lgrav Lam K r n n1 1 0 = -(Lam * n * r ^ 2 / (2 * K)) := by
  unfold lgrav
  simp

/-- C4: with no slip imposed (N = 1 + phi, B = 1 - phi) the gradient part is -(r^2 q^2)/(2K) times (1 - 2 phi/(1 - phi)),
i.e. the Newtonian term and an O(phi) correction (q = phi'). -/
theorem lgrav_noslip (K r φ q : ℝ) (hφ : φ ≠ 1) :
    lgrav 0 K r (1 + φ) q (1 - φ) (-q) = r ^ 2 * (-(q ^ 2 / (2 * K)) + q ^ 2 * φ / (K * (1 - φ))) := by
  have h : (1 : ℝ) - φ ≠ 0 := sub_ne_zero.mpr (Ne.symm hφ)
  unfold lgrav
  rcases eq_or_ne K 0 with hK | hK
  · simp [hK]
  field_simp
  ring

/-- C-witness: the gradient part is not zero on the witness (C2 is not 0 = 0): at r = 1 it is -1/(32 K). -/
theorem lgrav_witness (K : ℝ) :
    lgrav 0 K 1 (Nw 1) (deriv Nw 1) (Bw 1) (deriv Bw 1) = -(1 / (32 * K)) := by
  have hN : deriv Nw 1 = 1 / 4 := by
    unfold Nw
    hd_close
  have hB : deriv Bw 1 = -(1 / 4) := by
    unfold Bw
    hd_close
  rw [hN, hB]
  unfold lgrav Nw Bw
  rcases eq_or_ne K 0 with hK | hK
  · simp [hK]
  field_simp
  ring

end SRA1
end
