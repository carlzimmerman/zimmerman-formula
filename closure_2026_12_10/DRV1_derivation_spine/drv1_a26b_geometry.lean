import drv1_a26b_statement
import drv1_a26_geometry

/-!
# DRV1 A26, second geometry file: the curvature of `gR v s R`, the area radius R(y) free, from first principles

As `drv1_a26_geometry.lean`, with R(y) in place of the coordinate r. p = s + v^2; q, q1, q2 stand for R, R', R''. The tables
are sympy's closed forms; each is PROVED equal to the object of HIL1 (`low`, `GamG`, `RicG`, `RsG`, `EinG`).
Information only; adopts nothing; moves no gate word.
-/

noncomputable section
namespace DRV1.A26
open BHS1.A5 BHS1.A6 HIL1 FEQ1 OPR2
open scoped ContDiff
set_option linter.unusedVariables false

/-- the same family written with p = s + v^2 -/
def gQ (v p q : ℝ → ℝ) : Field := gR v (fun r => p r - v r ^ 2) q

lemma gR_eq_gQ (v s q : ℝ → ℝ) : gR v s q = gQ v (fun r => s r + v r ^ 2) q := by
  funext a b x; simp [gQ, gR]

/-! ## tables (sympy's closed forms; v1, v2, p1, p2, q1, q2 stand for derivatives) -/

def tabL (v v1 v2 p p1 p2 q q1 q2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![((-1:ℝ) + ((p r)⁻¹ * (v r ^ 2))), ((p r)⁻¹ * v r), (0:ℝ), (0:ℝ)], ![((p r)⁻¹ * v r), (p r)⁻¹, (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (q r ^ 2), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((Real.sin θ ^ 2) * (q r ^ 2))]]
def tabLr (v v1 v2 p p1 p2 q q1 q2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![(((p r ^ 2)⁻¹) * v r * (((2:ℝ) * p r * v1 r) + ((-1:ℝ) * p1 r * v r))), (((p r ^ 2)⁻¹) * ((p r * v1 r) + ((-1:ℝ) * p1 r * v r))), (0:ℝ), (0:ℝ)], ![(((p r ^ 2)⁻¹) * ((p r * v1 r) + ((-1:ℝ) * p1 r * v r))), ((-1:ℝ) * ((p r ^ 2)⁻¹) * p1 r), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((2:ℝ) * q r * q1 r), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((2:ℝ) * (Real.sin θ ^ 2) * q r * q1 r)]]
def tabLt (v v1 v2 p p1 p2 q q1 q2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((2:ℝ) * Real.cos θ * Real.sin θ * (q r ^ 2))]]
def tabG (v v1 v2 p p1 p2 q q1 q2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → Fin 4 → ℝ := ![![![((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 2)⁻¹) * (v r ^ 2) * (((2:ℝ) * p r * v1 r) + ((-1:ℝ) * p1 r * v r))), ((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 2)⁻¹) * v r * (((2:ℝ) * p r * v1 r) + ((-1:ℝ) * p1 r * v r))), (0:ℝ), (0:ℝ)], ![((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 2)⁻¹) * v r * (((2:ℝ) * p r * v1 r) + ((-1:ℝ) * p1 r * v r))), ((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 2)⁻¹) * (((2:ℝ) * p r * v1 r) + ((-1:ℝ) * p1 r * v r))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((-1:ℝ) * q r * q1 r * v r), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * (Real.sin θ ^ 2) * q r * q1 r * v r)]], ![![((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 2)⁻¹) * v r * (p r + ((-1:ℝ) * (v r ^ 2))) * (((2:ℝ) * p r * v1 r) + ((-1:ℝ) * p1 r * v r))), (((1:ℝ) / (2:ℝ)) * ((p r ^ 2)⁻¹) * (v r ^ 2) * (((2:ℝ) * p r * v1 r) + ((-1:ℝ) * p1 r * v r))), (0:ℝ), (0:ℝ)], ![(((1:ℝ) / (2:ℝ)) * ((p r ^ 2)⁻¹) * (v r ^ 2) * (((2:ℝ) * p r * v1 r) + ((-1:ℝ) * p1 r * v r))), ((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 2)⁻¹) * ((p r * p1 r) + ((-1:ℝ) * (2:ℝ) * p r * v r * v1 r) + (p1 r * (v r ^ 2)))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((-1:ℝ) * q r * q1 r * (p r + ((-1:ℝ) * (v r ^ 2)))), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * (Real.sin θ ^ 2) * q r * q1 r * (p r + ((-1:ℝ) * (v r ^ 2))))]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((q r)⁻¹ * q1 r), (0:ℝ)], ![(0:ℝ), ((q r)⁻¹ * q1 r), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * Real.cos θ * Real.sin θ)]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((q r)⁻¹ * q1 r)], ![(0:ℝ), (0:ℝ), (0:ℝ), (Real.cos θ * (Real.sin θ)⁻¹)], ![(0:ℝ), ((q r)⁻¹ * q1 r), (Real.cos θ * (Real.sin θ)⁻¹), (0:ℝ)]]]
def tabGr (v v1 v2 p p1 p2 q q1 q2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → Fin 4 → ℝ := ![![![((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 3)⁻¹) * v r * (((2:ℝ) * (p r ^ 2) * v r * v2 r) + ((4:ℝ) * (p r ^ 2) * (v1 r ^ 2)) + ((-1:ℝ) * (5:ℝ) * p r * p1 r * v r * v1 r) + ((-1:ℝ) * p r * p2 r * (v r ^ 2)) + ((2:ℝ) * (p1 r ^ 2) * (v r ^ 2)))), ((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 3)⁻¹) * (((2:ℝ) * (p r ^ 2) * v r * v2 r) + ((2:ℝ) * (p r ^ 2) * (v1 r ^ 2)) + ((-1:ℝ) * (4:ℝ) * p r * p1 r * v r * v1 r) + ((-1:ℝ) * p r * p2 r * (v r ^ 2)) + ((2:ℝ) * (p1 r ^ 2) * (v r ^ 2)))), (0:ℝ), (0:ℝ)], ![((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 3)⁻¹) * (((2:ℝ) * (p r ^ 2) * v r * v2 r) + ((2:ℝ) * (p r ^ 2) * (v1 r ^ 2)) + ((-1:ℝ) * (4:ℝ) * p r * p1 r * v r * v1 r) + ((-1:ℝ) * p r * p2 r * (v r ^ 2)) + ((2:ℝ) * (p1 r ^ 2) * (v r ^ 2)))), ((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 3)⁻¹) * (((2:ℝ) * (p r ^ 2) * v2 r) + ((-1:ℝ) * (3:ℝ) * p r * p1 r * v1 r) + ((-1:ℝ) * p r * p2 r * v r) + ((2:ℝ) * (p1 r ^ 2) * v r))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (((-1:ℝ) * q r * q1 r * v1 r) + ((-1:ℝ) * q r * q2 r * v r) + ((-1:ℝ) * (q1 r ^ 2) * v r)), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * (Real.sin θ ^ 2) * ((q r * q1 r * v1 r) + (q r * q2 r * v r) + ((q1 r ^ 2) * v r)))]], ![![((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 3)⁻¹) * (((2:ℝ) * (p r ^ 3) * v r * v2 r) + ((2:ℝ) * (p r ^ 3) * (v1 r ^ 2)) + ((-1:ℝ) * (2:ℝ) * (p r ^ 2) * p1 r * v r * v1 r) + ((-1:ℝ) * (p r ^ 2) * p2 r * (v r ^ 2)) + ((-1:ℝ) * (2:ℝ) * (p r ^ 2) * (v r ^ 3) * v2 r) + ((-1:ℝ) * (6:ℝ) * (p r ^ 2) * (v r ^ 2) * (v1 r ^ 2)) + (p r * (p1 r ^ 2) * (v r ^ 2)) + ((6:ℝ) * p r * p1 r * (v r ^ 3) * v1 r) + (p r * p2 r * (v r ^ 4)) + ((-1:ℝ) * (2:ℝ) * (p1 r ^ 2) * (v r ^ 4)))), (((1:ℝ) / (2:ℝ)) * ((p r ^ 3)⁻¹) * v r * (((2:ℝ) * (p r ^ 2) * v r * v2 r) + ((4:ℝ) * (p r ^ 2) * (v1 r ^ 2)) + ((-1:ℝ) * (5:ℝ) * p r * p1 r * v r * v1 r) + ((-1:ℝ) * p r * p2 r * (v r ^ 2)) + ((2:ℝ) * (p1 r ^ 2) * (v r ^ 2)))), (0:ℝ), (0:ℝ)], ![(((1:ℝ) / (2:ℝ)) * ((p r ^ 3)⁻¹) * v r * (((2:ℝ) * (p r ^ 2) * v r * v2 r) + ((4:ℝ) * (p r ^ 2) * (v1 r ^ 2)) + ((-1:ℝ) * (5:ℝ) * p r * p1 r * v r * v1 r) + ((-1:ℝ) * p r * p2 r * (v r ^ 2)) + ((2:ℝ) * (p1 r ^ 2) * (v r ^ 2)))), ((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 3)⁻¹) * (((p r ^ 2) * p2 r) + ((-1:ℝ) * (2:ℝ) * (p r ^ 2) * v r * v2 r) + ((-1:ℝ) * (2:ℝ) * (p r ^ 2) * (v1 r ^ 2)) + ((-1:ℝ) * p r * (p1 r ^ 2)) + ((4:ℝ) * p r * p1 r * v r * v1 r) + (p r * p2 r * (v r ^ 2)) + ((-1:ℝ) * (2:ℝ) * (p1 r ^ 2) * (v r ^ 2)))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (((-1:ℝ) * p r * q r * q2 r) + ((-1:ℝ) * p r * (q1 r ^ 2)) + ((-1:ℝ) * p1 r * q r * q1 r) + ((2:ℝ) * q r * q1 r * v r * v1 r) + (q r * q2 r * (v r ^ 2)) + ((q1 r ^ 2) * (v r ^ 2))), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * (Real.sin θ ^ 2) * ((p r * q r * q2 r) + (p r * (q1 r ^ 2)) + (p1 r * q r * q1 r) + ((-1:ℝ) * (2:ℝ) * q r * q1 r * v r * v1 r) + ((-1:ℝ) * q r * q2 r * (v r ^ 2)) + ((-1:ℝ) * (q1 r ^ 2) * (v r ^ 2))))]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (((q r ^ 2)⁻¹) * ((q r * q2 r) + ((-1:ℝ) * (q1 r ^ 2)))), (0:ℝ)], ![(0:ℝ), (((q r ^ 2)⁻¹) * ((q r * q2 r) + ((-1:ℝ) * (q1 r ^ 2)))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (((q r ^ 2)⁻¹) * ((q r * q2 r) + ((-1:ℝ) * (q1 r ^ 2))))], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (((q r ^ 2)⁻¹) * ((q r * q2 r) + ((-1:ℝ) * (q1 r ^ 2)))), (0:ℝ), (0:ℝ)]]]
def tabGt (v v1 v2 p p1 p2 q q1 q2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → Fin 4 → ℝ := ![![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * (2:ℝ) * Real.cos θ * Real.sin θ * q r * q1 r * v r)]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * (2:ℝ) * Real.cos θ * Real.sin θ * q r * q1 r * (p r + ((-1:ℝ) * (v r ^ 2))))]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * (Real.cos θ + ((-1:ℝ) * Real.sin θ)) * (Real.cos θ + Real.sin θ))]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * ((Real.sin θ ^ 2)⁻¹) * ((Real.cos θ ^ 2) + (Real.sin θ ^ 2)))], ![(0:ℝ), (0:ℝ), ((-1:ℝ) * ((Real.sin θ ^ 2)⁻¹) * ((Real.cos θ ^ 2) + (Real.sin θ ^ 2))), (0:ℝ)]]]
def tabRic (v v1 v2 p p1 p2 q q1 q2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![((-1:ℝ) * ((1:ℝ) / (4:ℝ)) * ((p r ^ 3)⁻¹) * (q r)⁻¹ * (p r + ((-1:ℝ) * (v r ^ 2))) * (((4:ℝ) * (p r ^ 2) * q r * v r * v2 r) + ((4:ℝ) * (p r ^ 2) * q r * (v1 r ^ 2)) + ((8:ℝ) * (p r ^ 2) * q1 r * v r * v1 r) + ((-1:ℝ) * (6:ℝ) * p r * p1 r * q r * v r * v1 r) + ((-1:ℝ) * (4:ℝ) * p r * p1 r * q1 r * (v r ^ 2)) + ((-1:ℝ) * (2:ℝ) * p r * p2 r * q r * (v r ^ 2)) + ((3:ℝ) * (p1 r ^ 2) * q r * (v r ^ 2)))), (((1:ℝ) / (4:ℝ)) * ((p r ^ 3)⁻¹) * (q r)⁻¹ * v r * (((4:ℝ) * (p r ^ 2) * q r * v r * v2 r) + ((4:ℝ) * (p r ^ 2) * q r * (v1 r ^ 2)) + ((8:ℝ) * (p r ^ 2) * q1 r * v r * v1 r) + ((-1:ℝ) * (6:ℝ) * p r * p1 r * q r * v r * v1 r) + ((-1:ℝ) * (4:ℝ) * p r * p1 r * q1 r * (v r ^ 2)) + ((-1:ℝ) * (2:ℝ) * p r * p2 r * q r * (v r ^ 2)) + ((3:ℝ) * (p1 r ^ 2) * q r * (v r ^ 2)))), (0:ℝ), (0:ℝ)], ![(((1:ℝ) / (4:ℝ)) * ((p r ^ 3)⁻¹) * (q r)⁻¹ * v r * (((4:ℝ) * (p r ^ 2) * q r * v r * v2 r) + ((4:ℝ) * (p r ^ 2) * q r * (v1 r ^ 2)) + ((8:ℝ) * (p r ^ 2) * q1 r * v r * v1 r) + ((-1:ℝ) * (6:ℝ) * p r * p1 r * q r * v r * v1 r) + ((-1:ℝ) * (4:ℝ) * p r * p1 r * q1 r * (v r ^ 2)) + ((-1:ℝ) * (2:ℝ) * p r * p2 r * q r * (v r ^ 2)) + ((3:ℝ) * (p1 r ^ 2) * q r * (v r ^ 2)))), ((-1:ℝ) * ((1:ℝ) / (4:ℝ)) * ((p r ^ 3)⁻¹) * (q r)⁻¹ * (((8:ℝ) * (p r ^ 3) * q2 r) + ((4:ℝ) * (p r ^ 2) * p1 r * q1 r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * q r * v r * v2 r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * q r * (v1 r ^ 2)) + ((-1:ℝ) * (8:ℝ) * (p r ^ 2) * q1 r * v r * v1 r) + ((6:ℝ) * p r * p1 r * q r * v r * v1 r) + ((4:ℝ) * p r * p1 r * q1 r * (v r ^ 2)) + ((2:ℝ) * p r * p2 r * q r * (v r ^ 2)) + ((-1:ℝ) * (3:ℝ) * (p1 r ^ 2) * q r * (v r ^ 2)))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * (p r)⁻¹ * (((2:ℝ) * (p r ^ 2) * q r * q2 r) + ((2:ℝ) * (p r ^ 2) * (q1 r ^ 2)) + (p r * p1 r * q r * q1 r) + ((-1:ℝ) * (4:ℝ) * p r * q r * q1 r * v r * v1 r) + ((-1:ℝ) * (2:ℝ) * p r * q r * q2 r * (v r ^ 2)) + ((-1:ℝ) * (2:ℝ) * p r * (q1 r ^ 2) * (v r ^ 2)) + ((-1:ℝ) * (2:ℝ) * p r) + (p1 r * q r * q1 r * (v r ^ 2)))), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * (Real.sin θ ^ 2) * (p r)⁻¹ * (((2:ℝ) * (p r ^ 2) * q r * q2 r) + ((2:ℝ) * (p r ^ 2) * (q1 r ^ 2)) + (p r * p1 r * q r * q1 r) + ((-1:ℝ) * (4:ℝ) * p r * q r * q1 r * v r * v1 r) + ((-1:ℝ) * (2:ℝ) * p r * q r * q2 r * (v r ^ 2)) + ((-1:ℝ) * (2:ℝ) * p r * (q1 r ^ 2) * (v r ^ 2)) + ((-1:ℝ) * (2:ℝ) * p r) + (p1 r * q r * q1 r * (v r ^ 2))))]]
def tabRs (v v1 v2 p p1 p2 q q1 q2 : ℝ → ℝ) (r θ : ℝ) : ℝ := ((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 2)⁻¹) * ((q r ^ 2)⁻¹) * (((8:ℝ) * (p r ^ 3) * q r * q2 r) + ((4:ℝ) * (p r ^ 3) * (q1 r ^ 2)) + ((4:ℝ) * (p r ^ 2) * p1 r * q r * q1 r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * (q r ^ 2) * v r * v2 r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * (q r ^ 2) * (v1 r ^ 2)) + ((-1:ℝ) * (16:ℝ) * (p r ^ 2) * q r * q1 r * v r * v1 r) + ((-1:ℝ) * (8:ℝ) * (p r ^ 2) * q r * q2 r * (v r ^ 2)) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * (q1 r ^ 2) * (v r ^ 2)) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2)) + ((6:ℝ) * p r * p1 r * (q r ^ 2) * v r * v1 r) + ((4:ℝ) * p r * p1 r * q r * q1 r * (v r ^ 2)) + ((2:ℝ) * p r * p2 r * (q r ^ 2) * (v r ^ 2)) + ((-1:ℝ) * (3:ℝ) * (p1 r ^ 2) * (q r ^ 2) * (v r ^ 2))))
def tabE (v v1 v2 p p1 p2 q q1 q2 : ℝ → ℝ) (Lam r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![((-1:ℝ) * (p r)⁻¹ * ((q r ^ 2)⁻¹) * (p r + ((-1:ℝ) * (v r ^ 2))) * ((Lam * (q r ^ 2)) + ((2:ℝ) * p r * q r * q2 r) + (p r * (q1 r ^ 2)) + (p1 r * q r * q1 r) + ((-1:ℝ) * (2:ℝ) * q r * q1 r * v r * v1 r) + ((-1:ℝ) * (2:ℝ) * q r * q2 r * (v r ^ 2)) + ((-1:ℝ) * (q1 r ^ 2) * (v r ^ 2)) + (-1:ℝ))), ((p r)⁻¹ * ((q r ^ 2)⁻¹) * v r * ((Lam * (q r ^ 2)) + ((2:ℝ) * p r * q r * q2 r) + (p r * (q1 r ^ 2)) + (p1 r * q r * q1 r) + ((-1:ℝ) * (2:ℝ) * q r * q1 r * v r * v1 r) + ((-1:ℝ) * (2:ℝ) * q r * q2 r * (v r ^ 2)) + ((-1:ℝ) * (q1 r ^ 2) * (v r ^ 2)) + (-1:ℝ))), (0:ℝ), (0:ℝ)], ![((p r)⁻¹ * ((q r ^ 2)⁻¹) * v r * ((Lam * (q r ^ 2)) + ((2:ℝ) * p r * q r * q2 r) + (p r * (q1 r ^ 2)) + (p1 r * q r * q1 r) + ((-1:ℝ) * (2:ℝ) * q r * q1 r * v r * v1 r) + ((-1:ℝ) * (2:ℝ) * q r * q2 r * (v r ^ 2)) + ((-1:ℝ) * (q1 r ^ 2) * (v r ^ 2)) + (-1:ℝ))), ((p r)⁻¹ * ((q r ^ 2)⁻¹) * ((Lam * (q r ^ 2)) + (p r * (q1 r ^ 2)) + ((-1:ℝ) * (2:ℝ) * q r * q1 r * v r * v1 r) + ((-1:ℝ) * (2:ℝ) * q r * q2 r * (v r ^ 2)) + ((-1:ℝ) * (q1 r ^ 2) * (v r ^ 2)) + (-1:ℝ))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (((1:ℝ) / (4:ℝ)) * ((p r ^ 2)⁻¹) * q r * (((4:ℝ) * Lam * (p r ^ 2) * q r) + ((4:ℝ) * (p r ^ 3) * q2 r) + ((2:ℝ) * (p r ^ 2) * p1 r * q1 r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * q r * v r * v2 r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * q r * (v1 r ^ 2)) + ((-1:ℝ) * (8:ℝ) * (p r ^ 2) * q1 r * v r * v1 r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * q2 r * (v r ^ 2)) + ((6:ℝ) * p r * p1 r * q r * v r * v1 r) + ((2:ℝ) * p r * p1 r * q1 r * (v r ^ 2)) + ((2:ℝ) * p r * p2 r * q r * (v r ^ 2)) + ((-1:ℝ) * (3:ℝ) * (p1 r ^ 2) * q r * (v r ^ 2)))), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (((1:ℝ) / (4:ℝ)) * (Real.sin θ ^ 2) * ((p r ^ 2)⁻¹) * q r * (((4:ℝ) * Lam * (p r ^ 2) * q r) + ((4:ℝ) * (p r ^ 3) * q2 r) + ((2:ℝ) * (p r ^ 2) * p1 r * q1 r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * q r * v r * v2 r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * q r * (v1 r ^ 2)) + ((-1:ℝ) * (8:ℝ) * (p r ^ 2) * q1 r * v r * v1 r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * q2 r * (v r ^ 2)) + ((6:ℝ) * p r * p1 r * q r * v r * v1 r) + ((2:ℝ) * p r * p1 r * q1 r * (v r ^ 2)) + ((2:ℝ) * p r * p2 r * q r * (v r ^ 2)) + ((-1:ℝ) * (3:ℝ) * (p1 r ^ 2) * q r * (v r ^ 2))))]]

/-- the inverse metric's own table -/
def tabI (v p q : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ :=
  ![![-1, v r, 0, 0], ![v r, p r - v r ^ 2, 0, 0], ![0, 0, (q r ^ 2)⁻¹, 0], ![0, 0, 0, (q r ^ 2 * Real.sin θ ^ 2)⁻¹]]

lemma gQ_apply (v p q : ℝ → ℝ) (a b : Fin 4) (x : X) : gQ v p q a b x = tabI v p q (x 1) (x 2) a b := rfl

/-! ## each table is the metric's own -/

section geometry
variable {v v1 v2 p p1 p2 q q1 q2 : ℝ → ℝ}

lemma det_gQ (x : X) (hr : q (x 1) ≠ 0) (hs : Real.sin (x 2) ≠ 0) :
    det4 (mat (gQ v p q) x) = -(p (x 1)) * ((q (x 1) ^ 2 * Real.sin (x 2))⁻¹) ^ 2 := by
  simp [det4, mat, gQ, gR, Matrix.cons_val]
  field_simp
  ring

lemma low_gQ (x : X) (hr : q (x 1) ≠ 0) (hs : Real.sin (x 2) ≠ 0) (hp : p (x 1) ≠ 0) (a b : Fin 4) :
    low (gQ v p q) a b x = tabL v v1 v2 p p1 p2 q q1 q2 (x 1) (x 2) a b := by
  have hd := det_gQ (v := v) (p := p) (q := q) x hr hs
  unfold low
  simp only [gl, hd]
  fin_cases a <;> fin_cases b <;> simp [cof, mat, gQ, gR, tabL, Matrix.cons_val] <;> field_simp <;> ring

variable {I : Set ℝ}

/-- everything the tables need on an open range of radii -/
structure FamR (I : Set ℝ) (v v1 v2 p p1 p2 q q1 q2 : ℝ → ℝ) : Prop where
  hI : IsOpen I
  pos : ∀ r ∈ I, 0 < q r
  pp : ∀ r ∈ I, 0 < p r
  dv : ∀ r ∈ I, HasDerivAt v (v1 r) r
  dv1 : ∀ r ∈ I, HasDerivAt v1 (v2 r) r
  dp : ∀ r ∈ I, HasDerivAt p (p1 r) r
  dp1 : ∀ r ∈ I, HasDerivAt p1 (p2 r) r
  dq : ∀ r ∈ I, HasDerivAt q (q1 r) r
  dq1 : ∀ r ∈ I, HasDerivAt q1 (q2 r) r

variable (H : FamR I v v1 v2 p p1 p2 q q1 q2)
include H

lemma lowR_on (a b : Fin 4) : ∀ y ∈ D6 I, low (gQ v p q) a b y = (fun r θ => tabL v v1 v2 p p1 p2 q q1 q2 r θ a b) (y 1) (y 2) :=
  fun y hy => low_gQ y (H.pos _ hy.1).ne' hy.2.ne' (H.pp _ hy.1).ne' a b

lemma pdR_low0 {x : X} (hx : x ∈ D6 I) (a b : Fin 4) : pd 0 (low (gQ v p q) a b) x = 0 := by
  rw [pd_congr (isOpen_D6 H.hI) (lowR_on H a b) hx]; exact pd0 (fun r θ => tabL v v1 v2 p p1 p2 q q1 q2 r θ a b) x

lemma pdR_low3 {x : X} (hx : x ∈ D6 I) (a b : Fin 4) : pd 3 (low (gQ v p q) a b) x = 0 := by
  rw [pd_congr (isOpen_D6 H.hI) (lowR_on H a b) hx]; exact pd3 (fun r θ => tabL v v1 v2 p p1 p2 q q1 q2 r θ a b) x

lemma pdR_low1 {x : X} (hx : x ∈ D6 I) (a b : Fin 4) :
    pd 1 (low (gQ v p q) a b) x = tabLr v v1 v2 p p1 p2 q q1 q2 (x 1) (x 2) a b := by
  rw [pd_congr (isOpen_D6 H.hI) (lowR_on H a b) hx]
  refine (pd1 (fun r θ => tabL v v1 v2 p p1 p2 q q1 q2 r θ a b) x).trans ?_
  have h1 := H.dv _ hx.1
  have h2 := H.dp _ hx.1
  have h6 := H.dq _ hx.1
  have h3 := (H.pp _ hx.1).ne'
  fin_cases a <;> fin_cases b <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, tabL, tabLr, Matrix.cons_val] <;>
    first | (simp; done) | hd_close

lemma pdR_low2 {x : X} (hx : x ∈ D6 I) (a b : Fin 4) :
    pd 2 (low (gQ v p q) a b) x = tabLt v v1 v2 p p1 p2 q q1 q2 (x 1) (x 2) a b := by
  rw [pd_congr (isOpen_D6 H.hI) (lowR_on H a b) hx]
  refine (pd2 (fun r θ => tabL v v1 v2 p p1 p2 q q1 q2 r θ a b) x).trans ?_
  fin_cases a <;> fin_cases b <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, tabL, tabLt, Matrix.cons_val] <;>
    first | (simp; done) | hd_close

set_option maxHeartbeats 2000000 in
theorem Gam_gQ {x : X} (hx : x ∈ D6 I) (a b c : Fin 4) :
    GamG (gQ v p q) a b c x = tabG v v1 v2 p p1 p2 q q1 q2 (x 1) (x 2) a b c := by
  have L0 := pdR_low0 H hx
  have L1 := pdR_low1 H hx
  have L2 := pdR_low2 H hx
  have L3 := pdR_low3 H hx
  have h3 := (H.pp _ hx.1).ne'
  have h4 := (H.pos _ hx.1).ne'
  have h5 : Real.sin (x 2) ≠ 0 := hx.2.ne'
  fin_cases a <;> fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, GamG, Fin.sum_univ_four, L0, L1, L2, L3, gQ_apply, tabI, tabLr, tabLt, tabG,
      Matrix.cons_val] <;>
    fs_close

lemma GamR_on (a b c : Fin 4) :
    ∀ y ∈ D6 I, GamG (gQ v p q) a b c y = (fun r θ => tabG v v1 v2 p p1 p2 q q1 q2 r θ a b c) (y 1) (y 2) :=
  fun _ hy => Gam_gQ H hy a b c

lemma pdR_GT0 {x : X} (hx : x ∈ D6 I) (a b c : Fin 4) : pd 0 (GamG (gQ v p q) a b c) x = 0 := by
  rw [pd_congr (isOpen_D6 H.hI) (GamR_on H a b c) hx]; exact pd0 (fun r θ => tabG v v1 v2 p p1 p2 q q1 q2 r θ a b c) x

lemma pdR_GT3 {x : X} (hx : x ∈ D6 I) (a b c : Fin 4) : pd 3 (GamG (gQ v p q) a b c) x = 0 := by
  rw [pd_congr (isOpen_D6 H.hI) (GamR_on H a b c) hx]; exact pd3 (fun r θ => tabG v v1 v2 p p1 p2 q q1 q2 r θ a b c) x

set_option maxHeartbeats 2000000 in
lemma pdR_GT1 {x : X} (hx : x ∈ D6 I) (a b c : Fin 4) :
    pd 1 (GamG (gQ v p q) a b c) x = tabGr v v1 v2 p p1 p2 q q1 q2 (x 1) (x 2) a b c := by
  rw [pd_congr (isOpen_D6 H.hI) (GamR_on H a b c) hx]
  refine (pd1 (fun r θ => tabG v v1 v2 p p1 p2 q q1 q2 r θ a b c) x).trans ?_
  have h1 := H.dv _ hx.1
  have h2 := H.dp _ hx.1
  have h6 := H.dq _ hx.1
  have h1' := H.dv1 _ hx.1
  have h2' := H.dp1 _ hx.1
  have h6' := H.dq1 _ hx.1
  have h3 := (H.pp _ hx.1).ne'
  have h3' : p (x 1) ^ 2 ≠ 0 := pow_ne_zero 2 h3
  have h4 := (H.pos _ hx.1).ne'
  have h5 : Real.sin (x 2) ≠ 0 := hx.2.ne'
  fin_cases a <;> fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, tabG, tabGr, Matrix.cons_val] <;>
    first | (simp; done) | hd_close

lemma pdR_GT2 {x : X} (hx : x ∈ D6 I) (a b c : Fin 4) :
    pd 2 (GamG (gQ v p q) a b c) x = tabGt v v1 v2 p p1 p2 q q1 q2 (x 1) (x 2) a b c := by
  rw [pd_congr (isOpen_D6 H.hI) (GamR_on H a b c) hx]
  refine (pd2 (fun r θ => tabG v v1 v2 p p1 p2 q q1 q2 r θ a b c) x).trans ?_
  have h4 := (H.pos _ hx.1).ne'
  have h5 : Real.sin (x 2) ≠ 0 := hx.2.ne'
  fin_cases a <;> fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, tabG, tabGt, Matrix.cons_val] <;>
    first | (simp; done) | hd_close

set_option maxHeartbeats 2000000 in
theorem Ric_gQ {x : X} (hx : x ∈ D6 I) (b c : Fin 4) :
    RicG (gQ v p q) b c x = tabRic v v1 v2 p p1 p2 q q1 q2 (x 1) (x 2) b c := by
  have P0 := pdR_GT0 H hx
  have P1 := pdR_GT1 H hx
  have P2 := pdR_GT2 H hx
  have P3 := pdR_GT3 H hx
  have GC := Gam_gQ H hx
  have h3 := (H.pp _ hx.1).ne'
  have h4 := (H.pos _ hx.1).ne'
  have h5 : Real.sin (x 2) ≠ 0 := hx.2.ne'
  fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, RicG, Fin.sum_univ_four, P0, P1, P2, P3, GC, tabG, tabGr, tabGt, tabRic,
      Matrix.cons_val] <;>
    fs_close

set_option maxHeartbeats 2000000 in
theorem Rs_gQ {x : X} (hx : x ∈ D6 I) : RsG (gQ v p q) x = tabRs v v1 v2 p p1 p2 q q1 q2 (x 1) (x 2) := by
  have RC := Ric_gQ H hx
  have h3 := (H.pp _ hx.1).ne'
  have h4 := (H.pos _ hx.1).ne'
  have h5 : Real.sin (x 2) ≠ 0 := hx.2.ne'
  simp only [RsG, Fin.sum_univ_four, RC, gQ_apply, tabI, tabRic, tabRs, Matrix.cons_val]
  fs_close

set_option maxHeartbeats 2000000 in
/-- G_bc + Lam g_bc of the metric, in closed form -/
theorem Ein_gQ (Lam : ℝ) {x : X} (hx : x ∈ D6 I) (b c : Fin 4) :
    EinG (gQ v p q) Lam b c x = tabE v v1 v2 p p1 p2 q q1 q2 Lam (x 1) (x 2) b c := by
  have RC := Ric_gQ H hx
  have QS' := Rs_gQ H hx
  have LO := low_gQ (v := v) (v1 := v1) (v2 := v2) (p := p) (p1 := p1) (p2 := p2) (q := q) (q1 := q1) (q2 := q2) x (H.pos _ hx.1).ne' hx.2.ne'
    (H.pp _ hx.1).ne'
  have h3 := (H.pp _ hx.1).ne'
  have h4 := (H.pos _ hx.1).ne'
  have h5 : Real.sin (x 2) ≠ 0 := hx.2.ne'
  fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, EinG, RC, QS', LO, tabL, tabRic, tabRs, tabE, Matrix.cons_val] <;>
    fs_close

end geometry
end DRV1.A26
end
