import drv1_a26_statement
import OPR2_Local

/-!
# DRV1 A26, geometry: the curvature of the metric `gS v s`, from first principles

The inverse metric is G^TT = -1, G^Tr = v, G^rr = s; with p = s + v^2 (p = -det of its (T, r) block) the lowered metric is
g_TT = -1 + v^2/p, g_Tr = v/p, g_rr = 1/p. The tables are sympy's closed forms; each is PROVED equal to the object of HIL1
(`low`, `GamG`, `RicG`, `RsG`, `EinG`), which are built from Mathlib's `deriv` by the textbook formulas. Same pattern as
BHS1.Covariant, which treats the part p = 1. Information only; adopts nothing; moves no gate word.
-/

noncomputable section
namespace DRV1.A26
open BHS1.A5 BHS1.A6 HIL1 FEQ1 OPR2
open scoped ContDiff
set_option linter.unusedVariables false

/-- the same family written with p = s + v^2 -/
def gP (v p : ℝ → ℝ) : Field := gS v (fun r => p r - v r ^ 2)

lemma gS_eq_gP (v s : ℝ → ℝ) : gS v s = gP v (fun r => s r + v r ^ 2) := by
  funext a b x; simp [gP, gS]

/-! ## tables (sympy's closed forms; v1, v2, p1, p2 stand for derivatives) -/

def gT (v v1 v2 p p1 p2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![((-1:ℝ) + ((p r)⁻¹ * (v r ^ 2))), ((p r)⁻¹ * v r), (0:ℝ), (0:ℝ)], ![((p r)⁻¹ * v r), (p r)⁻¹, (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (r ^ 2), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((Real.sin θ ^ 2) * (r ^ 2))]]
def gr (v v1 v2 p p1 p2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![(((p r ^ 2)⁻¹) * v r * (((2:ℝ) * p r * v1 r) + ((-1:ℝ) * p1 r * v r))), (((p r ^ 2)⁻¹) * ((p r * v1 r) + ((-1:ℝ) * p1 r * v r))), (0:ℝ), (0:ℝ)], ![(((p r ^ 2)⁻¹) * ((p r * v1 r) + ((-1:ℝ) * p1 r * v r))), ((-1:ℝ) * ((p r ^ 2)⁻¹) * p1 r), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((2:ℝ) * r), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((2:ℝ) * (Real.sin θ ^ 2) * r)]]
def gt (v v1 v2 p p1 p2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((2:ℝ) * Real.cos θ * Real.sin θ * (r ^ 2))]]
def GT (v v1 v2 p p1 p2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → Fin 4 → ℝ := ![![![((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 2)⁻¹) * (v r ^ 2) * (((2:ℝ) * p r * v1 r) + ((-1:ℝ) * p1 r * v r))), ((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 2)⁻¹) * v r * (((2:ℝ) * p r * v1 r) + ((-1:ℝ) * p1 r * v r))), (0:ℝ), (0:ℝ)], ![((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 2)⁻¹) * v r * (((2:ℝ) * p r * v1 r) + ((-1:ℝ) * p1 r * v r))), ((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 2)⁻¹) * (((2:ℝ) * p r * v1 r) + ((-1:ℝ) * p1 r * v r))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((-1:ℝ) * r * v r), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * (Real.sin θ ^ 2) * r * v r)]], ![![((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 2)⁻¹) * v r * (p r + ((-1:ℝ) * (v r ^ 2))) * (((2:ℝ) * p r * v1 r) + ((-1:ℝ) * p1 r * v r))), (((1:ℝ) / (2:ℝ)) * ((p r ^ 2)⁻¹) * (v r ^ 2) * (((2:ℝ) * p r * v1 r) + ((-1:ℝ) * p1 r * v r))), (0:ℝ), (0:ℝ)], ![(((1:ℝ) / (2:ℝ)) * ((p r ^ 2)⁻¹) * (v r ^ 2) * (((2:ℝ) * p r * v1 r) + ((-1:ℝ) * p1 r * v r))), ((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 2)⁻¹) * ((p r * p1 r) + ((-1:ℝ) * (2:ℝ) * p r * v r * v1 r) + (p1 r * (v r ^ 2)))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((-1:ℝ) * r * (p r + ((-1:ℝ) * (v r ^ 2)))), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * (Real.sin θ ^ 2) * r * (p r + ((-1:ℝ) * (v r ^ 2))))]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (r)⁻¹, (0:ℝ)], ![(0:ℝ), (r)⁻¹, (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * Real.cos θ * Real.sin θ)]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (r)⁻¹], ![(0:ℝ), (0:ℝ), (0:ℝ), (Real.cos θ * (Real.sin θ)⁻¹)], ![(0:ℝ), (r)⁻¹, (Real.cos θ * (Real.sin θ)⁻¹), (0:ℝ)]]]
def Gr (v v1 v2 p p1 p2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → Fin 4 → ℝ := ![![![((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 3)⁻¹) * v r * (((2:ℝ) * (p r ^ 2) * v r * v2 r) + ((4:ℝ) * (p r ^ 2) * (v1 r ^ 2)) + ((-1:ℝ) * (5:ℝ) * p r * p1 r * v r * v1 r) + ((-1:ℝ) * p r * p2 r * (v r ^ 2)) + ((2:ℝ) * (p1 r ^ 2) * (v r ^ 2)))), ((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 3)⁻¹) * (((2:ℝ) * (p r ^ 2) * v r * v2 r) + ((2:ℝ) * (p r ^ 2) * (v1 r ^ 2)) + ((-1:ℝ) * (4:ℝ) * p r * p1 r * v r * v1 r) + ((-1:ℝ) * p r * p2 r * (v r ^ 2)) + ((2:ℝ) * (p1 r ^ 2) * (v r ^ 2)))), (0:ℝ), (0:ℝ)], ![((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 3)⁻¹) * (((2:ℝ) * (p r ^ 2) * v r * v2 r) + ((2:ℝ) * (p r ^ 2) * (v1 r ^ 2)) + ((-1:ℝ) * (4:ℝ) * p r * p1 r * v r * v1 r) + ((-1:ℝ) * p r * p2 r * (v r ^ 2)) + ((2:ℝ) * (p1 r ^ 2) * (v r ^ 2)))), ((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 3)⁻¹) * (((2:ℝ) * (p r ^ 2) * v2 r) + ((-1:ℝ) * (3:ℝ) * p r * p1 r * v1 r) + ((-1:ℝ) * p r * p2 r * v r) + ((2:ℝ) * (p1 r ^ 2) * v r))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (((-1:ℝ) * r * v1 r) + ((-1:ℝ) * v r)), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * (Real.sin θ ^ 2) * ((r * v1 r) + v r))]], ![![((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 3)⁻¹) * (((2:ℝ) * (p r ^ 3) * v r * v2 r) + ((2:ℝ) * (p r ^ 3) * (v1 r ^ 2)) + ((-1:ℝ) * (2:ℝ) * (p r ^ 2) * p1 r * v r * v1 r) + ((-1:ℝ) * (p r ^ 2) * p2 r * (v r ^ 2)) + ((-1:ℝ) * (2:ℝ) * (p r ^ 2) * (v r ^ 3) * v2 r) + ((-1:ℝ) * (6:ℝ) * (p r ^ 2) * (v r ^ 2) * (v1 r ^ 2)) + (p r * (p1 r ^ 2) * (v r ^ 2)) + ((6:ℝ) * p r * p1 r * (v r ^ 3) * v1 r) + (p r * p2 r * (v r ^ 4)) + ((-1:ℝ) * (2:ℝ) * (p1 r ^ 2) * (v r ^ 4)))), (((1:ℝ) / (2:ℝ)) * ((p r ^ 3)⁻¹) * v r * (((2:ℝ) * (p r ^ 2) * v r * v2 r) + ((4:ℝ) * (p r ^ 2) * (v1 r ^ 2)) + ((-1:ℝ) * (5:ℝ) * p r * p1 r * v r * v1 r) + ((-1:ℝ) * p r * p2 r * (v r ^ 2)) + ((2:ℝ) * (p1 r ^ 2) * (v r ^ 2)))), (0:ℝ), (0:ℝ)], ![(((1:ℝ) / (2:ℝ)) * ((p r ^ 3)⁻¹) * v r * (((2:ℝ) * (p r ^ 2) * v r * v2 r) + ((4:ℝ) * (p r ^ 2) * (v1 r ^ 2)) + ((-1:ℝ) * (5:ℝ) * p r * p1 r * v r * v1 r) + ((-1:ℝ) * p r * p2 r * (v r ^ 2)) + ((2:ℝ) * (p1 r ^ 2) * (v r ^ 2)))), ((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 3)⁻¹) * (((p r ^ 2) * p2 r) + ((-1:ℝ) * (2:ℝ) * (p r ^ 2) * v r * v2 r) + ((-1:ℝ) * (2:ℝ) * (p r ^ 2) * (v1 r ^ 2)) + ((-1:ℝ) * p r * (p1 r ^ 2)) + ((4:ℝ) * p r * p1 r * v r * v1 r) + (p r * p2 r * (v r ^ 2)) + ((-1:ℝ) * (2:ℝ) * (p1 r ^ 2) * (v r ^ 2)))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (((-1:ℝ) * p r) + ((-1:ℝ) * p1 r * r) + ((2:ℝ) * r * v r * v1 r) + (v r ^ 2)), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * (Real.sin θ ^ 2) * (p r + (p1 r * r) + ((-1:ℝ) * (2:ℝ) * r * v r * v1 r) + ((-1:ℝ) * (v r ^ 2))))]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((-1:ℝ) * ((r ^ 2)⁻¹)), (0:ℝ)], ![(0:ℝ), ((-1:ℝ) * ((r ^ 2)⁻¹)), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * ((r ^ 2)⁻¹))], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), ((-1:ℝ) * ((r ^ 2)⁻¹)), (0:ℝ), (0:ℝ)]]]
def Gt (v v1 v2 p p1 p2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → Fin 4 → ℝ := ![![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * (2:ℝ) * Real.cos θ * Real.sin θ * r * v r)]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * (2:ℝ) * Real.cos θ * Real.sin θ * r * (p r + ((-1:ℝ) * (v r ^ 2))))]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * (Real.cos θ + ((-1:ℝ) * Real.sin θ)) * (Real.cos θ + Real.sin θ))]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * ((Real.sin θ ^ 2)⁻¹) * ((Real.cos θ ^ 2) + (Real.sin θ ^ 2)))], ![(0:ℝ), (0:ℝ), ((-1:ℝ) * ((Real.sin θ ^ 2)⁻¹) * ((Real.cos θ ^ 2) + (Real.sin θ ^ 2))), (0:ℝ)]]]
def RT (v v1 v2 p p1 p2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![((-1:ℝ) * ((1:ℝ) / (4:ℝ)) * ((p r ^ 3)⁻¹) * (r)⁻¹ * (p r + ((-1:ℝ) * (v r ^ 2))) * (((4:ℝ) * (p r ^ 2) * r * v r * v2 r) + ((4:ℝ) * (p r ^ 2) * r * (v1 r ^ 2)) + ((8:ℝ) * (p r ^ 2) * v r * v1 r) + ((-1:ℝ) * (6:ℝ) * p r * p1 r * r * v r * v1 r) + ((-1:ℝ) * (4:ℝ) * p r * p1 r * (v r ^ 2)) + ((-1:ℝ) * (2:ℝ) * p r * p2 r * r * (v r ^ 2)) + ((3:ℝ) * (p1 r ^ 2) * r * (v r ^ 2)))), (((1:ℝ) / (4:ℝ)) * ((p r ^ 3)⁻¹) * (r)⁻¹ * v r * (((4:ℝ) * (p r ^ 2) * r * v r * v2 r) + ((4:ℝ) * (p r ^ 2) * r * (v1 r ^ 2)) + ((8:ℝ) * (p r ^ 2) * v r * v1 r) + ((-1:ℝ) * (6:ℝ) * p r * p1 r * r * v r * v1 r) + ((-1:ℝ) * (4:ℝ) * p r * p1 r * (v r ^ 2)) + ((-1:ℝ) * (2:ℝ) * p r * p2 r * r * (v r ^ 2)) + ((3:ℝ) * (p1 r ^ 2) * r * (v r ^ 2)))), (0:ℝ), (0:ℝ)], ![(((1:ℝ) / (4:ℝ)) * ((p r ^ 3)⁻¹) * (r)⁻¹ * v r * (((4:ℝ) * (p r ^ 2) * r * v r * v2 r) + ((4:ℝ) * (p r ^ 2) * r * (v1 r ^ 2)) + ((8:ℝ) * (p r ^ 2) * v r * v1 r) + ((-1:ℝ) * (6:ℝ) * p r * p1 r * r * v r * v1 r) + ((-1:ℝ) * (4:ℝ) * p r * p1 r * (v r ^ 2)) + ((-1:ℝ) * (2:ℝ) * p r * p2 r * r * (v r ^ 2)) + ((3:ℝ) * (p1 r ^ 2) * r * (v r ^ 2)))), ((-1:ℝ) * ((1:ℝ) / (4:ℝ)) * ((p r ^ 3)⁻¹) * (r)⁻¹ * (((4:ℝ) * (p r ^ 2) * p1 r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * r * v r * v2 r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * r * (v1 r ^ 2)) + ((-1:ℝ) * (8:ℝ) * (p r ^ 2) * v r * v1 r) + ((6:ℝ) * p r * p1 r * r * v r * v1 r) + ((4:ℝ) * p r * p1 r * (v r ^ 2)) + ((2:ℝ) * p r * p2 r * r * (v r ^ 2)) + ((-1:ℝ) * (3:ℝ) * (p1 r ^ 2) * r * (v r ^ 2)))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * (p r)⁻¹ * (((2:ℝ) * (p r ^ 2)) + (p r * p1 r * r) + ((-1:ℝ) * (4:ℝ) * p r * r * v r * v1 r) + ((-1:ℝ) * (2:ℝ) * p r * (v r ^ 2)) + ((-1:ℝ) * (2:ℝ) * p r) + (p1 r * r * (v r ^ 2)))), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * (Real.sin θ ^ 2) * (p r)⁻¹ * (((2:ℝ) * (p r ^ 2)) + (p r * p1 r * r) + ((-1:ℝ) * (4:ℝ) * p r * r * v r * v1 r) + ((-1:ℝ) * (2:ℝ) * p r * (v r ^ 2)) + ((-1:ℝ) * (2:ℝ) * p r) + (p1 r * r * (v r ^ 2))))]]
def RS (v v1 v2 p p1 p2 : ℝ → ℝ) (r θ : ℝ) : ℝ := ((-1:ℝ) * ((1:ℝ) / (2:ℝ)) * ((p r ^ 2)⁻¹) * ((r ^ 2)⁻¹) * (((4:ℝ) * (p r ^ 3)) + ((4:ℝ) * (p r ^ 2) * p1 r * r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * (r ^ 2) * v r * v2 r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * (r ^ 2) * (v1 r ^ 2)) + ((-1:ℝ) * (16:ℝ) * (p r ^ 2) * r * v r * v1 r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * (v r ^ 2)) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2)) + ((6:ℝ) * p r * p1 r * (r ^ 2) * v r * v1 r) + ((4:ℝ) * p r * p1 r * r * (v r ^ 2)) + ((2:ℝ) * p r * p2 r * (r ^ 2) * (v r ^ 2)) + ((-1:ℝ) * (3:ℝ) * (p1 r ^ 2) * (r ^ 2) * (v r ^ 2))))
def ET (v v1 v2 p p1 p2 : ℝ → ℝ) (Lam r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![((-1:ℝ) * (p r)⁻¹ * ((r ^ 2)⁻¹) * (p r + ((-1:ℝ) * (v r ^ 2))) * ((Lam * (r ^ 2)) + p r + (p1 r * r) + ((-1:ℝ) * (2:ℝ) * r * v r * v1 r) + ((-1:ℝ) * (v r ^ 2)) + (-1:ℝ))), ((p r)⁻¹ * ((r ^ 2)⁻¹) * v r * ((Lam * (r ^ 2)) + p r + (p1 r * r) + ((-1:ℝ) * (2:ℝ) * r * v r * v1 r) + ((-1:ℝ) * (v r ^ 2)) + (-1:ℝ))), (0:ℝ), (0:ℝ)], ![((p r)⁻¹ * ((r ^ 2)⁻¹) * v r * ((Lam * (r ^ 2)) + p r + (p1 r * r) + ((-1:ℝ) * (2:ℝ) * r * v r * v1 r) + ((-1:ℝ) * (v r ^ 2)) + (-1:ℝ))), ((p r)⁻¹ * ((r ^ 2)⁻¹) * ((Lam * (r ^ 2)) + p r + ((-1:ℝ) * (2:ℝ) * r * v r * v1 r) + ((-1:ℝ) * (v r ^ 2)) + (-1:ℝ))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (((1:ℝ) / (4:ℝ)) * ((p r ^ 2)⁻¹) * r * (((4:ℝ) * Lam * (p r ^ 2) * r) + ((2:ℝ) * (p r ^ 2) * p1 r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * r * v r * v2 r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * r * (v1 r ^ 2)) + ((-1:ℝ) * (8:ℝ) * (p r ^ 2) * v r * v1 r) + ((6:ℝ) * p r * p1 r * r * v r * v1 r) + ((2:ℝ) * p r * p1 r * (v r ^ 2)) + ((2:ℝ) * p r * p2 r * r * (v r ^ 2)) + ((-1:ℝ) * (3:ℝ) * (p1 r ^ 2) * r * (v r ^ 2)))), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (((1:ℝ) / (4:ℝ)) * (Real.sin θ ^ 2) * ((p r ^ 2)⁻¹) * r * (((4:ℝ) * Lam * (p r ^ 2) * r) + ((2:ℝ) * (p r ^ 2) * p1 r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * r * v r * v2 r) + ((-1:ℝ) * (4:ℝ) * (p r ^ 2) * r * (v1 r ^ 2)) + ((-1:ℝ) * (8:ℝ) * (p r ^ 2) * v r * v1 r) + ((6:ℝ) * p r * p1 r * r * v r * v1 r) + ((2:ℝ) * p r * p1 r * (v r ^ 2)) + ((2:ℝ) * p r * p2 r * r * (v r ^ 2)) + ((-1:ℝ) * (3:ℝ) * (p1 r ^ 2) * r * (v r ^ 2))))]]

/-- the inverse metric's own table -/
def gI (v p : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ :=
  ![![-1, v r, 0, 0], ![v r, p r - v r ^ 2, 0, 0], ![0, 0, (r ^ 2)⁻¹, 0], ![0, 0, 0, (r ^ 2 * Real.sin θ ^ 2)⁻¹]]

lemma gP_apply (v p : ℝ → ℝ) (a b : Fin 4) (x : X) : gP v p a b x = gI v p (x 1) (x 2) a b := rfl

/-! ## each table is the metric's own -/

section geometry
variable {v v1 v2 p p1 p2 : ℝ → ℝ}

lemma det_gP (x : X) (hr : x 1 ≠ 0) (hs : Real.sin (x 2) ≠ 0) :
    det4 (mat (gP v p) x) = -(p (x 1)) * ((x 1 ^ 2 * Real.sin (x 2))⁻¹) ^ 2 := by
  simp [det4, mat, gP, gS, Matrix.cons_val]
  field_simp
  ring

lemma low_gP (x : X) (hr : x 1 ≠ 0) (hs : Real.sin (x 2) ≠ 0) (hp : p (x 1) ≠ 0) (a b : Fin 4) :
    low (gP v p) a b x = gT v v1 v2 p p1 p2 (x 1) (x 2) a b := by
  have hd := det_gP (v := v) (p := p) x hr hs
  unfold low
  simp only [gl, hd]
  fin_cases a <;> fin_cases b <;> simp [cof, mat, gP, gS, gT, Matrix.cons_val] <;> field_simp <;> ring

variable {I : Set ℝ}

/-- everything the tables need on an open range of radii -/
structure Fam (I : Set ℝ) (v v1 v2 p p1 p2 : ℝ → ℝ) : Prop where
  hI : IsOpen I
  pos : ∀ r ∈ I, 0 < r
  pp : ∀ r ∈ I, 0 < p r
  dv : ∀ r ∈ I, HasDerivAt v (v1 r) r
  dv1 : ∀ r ∈ I, HasDerivAt v1 (v2 r) r
  dp : ∀ r ∈ I, HasDerivAt p (p1 r) r
  dp1 : ∀ r ∈ I, HasDerivAt p1 (p2 r) r

variable (H : Fam I v v1 v2 p p1 p2)
include H

lemma low_on (a b : Fin 4) : ∀ y ∈ D6 I, low (gP v p) a b y = (fun r θ => gT v v1 v2 p p1 p2 r θ a b) (y 1) (y 2) :=
  fun y hy => low_gP y (H.pos _ hy.1).ne' hy.2.ne' (H.pp _ hy.1).ne' a b

lemma pd_low0 {x : X} (hx : x ∈ D6 I) (a b : Fin 4) : pd 0 (low (gP v p) a b) x = 0 := by
  rw [pd_congr (isOpen_D6 H.hI) (low_on H a b) hx]; exact pd0 (fun r θ => gT v v1 v2 p p1 p2 r θ a b) x

lemma pd_low3 {x : X} (hx : x ∈ D6 I) (a b : Fin 4) : pd 3 (low (gP v p) a b) x = 0 := by
  rw [pd_congr (isOpen_D6 H.hI) (low_on H a b) hx]; exact pd3 (fun r θ => gT v v1 v2 p p1 p2 r θ a b) x

lemma pd_low1 {x : X} (hx : x ∈ D6 I) (a b : Fin 4) :
    pd 1 (low (gP v p) a b) x = gr v v1 v2 p p1 p2 (x 1) (x 2) a b := by
  rw [pd_congr (isOpen_D6 H.hI) (low_on H a b) hx]
  refine (pd1 (fun r θ => gT v v1 v2 p p1 p2 r θ a b) x).trans ?_
  have h1 := H.dv _ hx.1
  have h2 := H.dp _ hx.1
  have h3 := (H.pp _ hx.1).ne'
  fin_cases a <;> fin_cases b <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, gT, gr, Matrix.cons_val] <;>
    first | (simp; done) | hd_close

lemma pd_low2 {x : X} (hx : x ∈ D6 I) (a b : Fin 4) :
    pd 2 (low (gP v p) a b) x = gt v v1 v2 p p1 p2 (x 1) (x 2) a b := by
  rw [pd_congr (isOpen_D6 H.hI) (low_on H a b) hx]
  refine (pd2 (fun r θ => gT v v1 v2 p p1 p2 r θ a b) x).trans ?_
  fin_cases a <;> fin_cases b <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, gT, gt, Matrix.cons_val] <;>
    first | (simp; done) | hd_close

set_option maxHeartbeats 2000000 in
theorem Gam_gP {x : X} (hx : x ∈ D6 I) (a b c : Fin 4) :
    GamG (gP v p) a b c x = GT v v1 v2 p p1 p2 (x 1) (x 2) a b c := by
  have L0 := pd_low0 H hx
  have L1 := pd_low1 H hx
  have L2 := pd_low2 H hx
  have L3 := pd_low3 H hx
  have h3 := (H.pp _ hx.1).ne'
  have h4 := (H.pos _ hx.1).ne'
  have h5 : Real.sin (x 2) ≠ 0 := hx.2.ne'
  fin_cases a <;> fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, GamG, Fin.sum_univ_four, L0, L1, L2, L3, gP_apply, gI, gr, gt, GT,
      Matrix.cons_val] <;>
    fs_close

lemma Gam_on (a b c : Fin 4) :
    ∀ y ∈ D6 I, GamG (gP v p) a b c y = (fun r θ => GT v v1 v2 p p1 p2 r θ a b c) (y 1) (y 2) :=
  fun _ hy => Gam_gP H hy a b c

lemma pd_GT0 {x : X} (hx : x ∈ D6 I) (a b c : Fin 4) : pd 0 (GamG (gP v p) a b c) x = 0 := by
  rw [pd_congr (isOpen_D6 H.hI) (Gam_on H a b c) hx]; exact pd0 (fun r θ => GT v v1 v2 p p1 p2 r θ a b c) x

lemma pd_GT3 {x : X} (hx : x ∈ D6 I) (a b c : Fin 4) : pd 3 (GamG (gP v p) a b c) x = 0 := by
  rw [pd_congr (isOpen_D6 H.hI) (Gam_on H a b c) hx]; exact pd3 (fun r θ => GT v v1 v2 p p1 p2 r θ a b c) x

set_option maxHeartbeats 2000000 in
lemma pd_GT1 {x : X} (hx : x ∈ D6 I) (a b c : Fin 4) :
    pd 1 (GamG (gP v p) a b c) x = Gr v v1 v2 p p1 p2 (x 1) (x 2) a b c := by
  rw [pd_congr (isOpen_D6 H.hI) (Gam_on H a b c) hx]
  refine (pd1 (fun r θ => GT v v1 v2 p p1 p2 r θ a b c) x).trans ?_
  have h1 := H.dv _ hx.1
  have h2 := H.dp _ hx.1
  have h1' := H.dv1 _ hx.1
  have h2' := H.dp1 _ hx.1
  have h3 := (H.pp _ hx.1).ne'
  have h3' : p (x 1) ^ 2 ≠ 0 := pow_ne_zero 2 h3
  have h4 := (H.pos _ hx.1).ne'
  have h5 : Real.sin (x 2) ≠ 0 := hx.2.ne'
  fin_cases a <;> fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, GT, Gr, Matrix.cons_val] <;>
    first | (simp; done) | hd_close

lemma pd_GT2 {x : X} (hx : x ∈ D6 I) (a b c : Fin 4) :
    pd 2 (GamG (gP v p) a b c) x = Gt v v1 v2 p p1 p2 (x 1) (x 2) a b c := by
  rw [pd_congr (isOpen_D6 H.hI) (Gam_on H a b c) hx]
  refine (pd2 (fun r θ => GT v v1 v2 p p1 p2 r θ a b c) x).trans ?_
  have h4 := (H.pos _ hx.1).ne'
  have h5 : Real.sin (x 2) ≠ 0 := hx.2.ne'
  fin_cases a <;> fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, GT, Gt, Matrix.cons_val] <;>
    first | (simp; done) | hd_close

set_option maxHeartbeats 2000000 in
theorem Ric_gP {x : X} (hx : x ∈ D6 I) (b c : Fin 4) :
    RicG (gP v p) b c x = RT v v1 v2 p p1 p2 (x 1) (x 2) b c := by
  have P0 := pd_GT0 H hx
  have P1 := pd_GT1 H hx
  have P2 := pd_GT2 H hx
  have P3 := pd_GT3 H hx
  have GC := Gam_gP H hx
  have h3 := (H.pp _ hx.1).ne'
  have h4 := (H.pos _ hx.1).ne'
  have h5 : Real.sin (x 2) ≠ 0 := hx.2.ne'
  fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, RicG, Fin.sum_univ_four, P0, P1, P2, P3, GC, GT, Gr, Gt, RT,
      Matrix.cons_val] <;>
    fs_close

set_option maxHeartbeats 2000000 in
theorem Rs_gP {x : X} (hx : x ∈ D6 I) : RsG (gP v p) x = RS v v1 v2 p p1 p2 (x 1) (x 2) := by
  have RC := Ric_gP H hx
  have h3 := (H.pp _ hx.1).ne'
  have h4 := (H.pos _ hx.1).ne'
  have h5 : Real.sin (x 2) ≠ 0 := hx.2.ne'
  simp only [RsG, Fin.sum_univ_four, RC, gP_apply, gI, RT, RS, Matrix.cons_val]
  fs_close

set_option maxHeartbeats 2000000 in
/-- G_bc + Lam g_bc of the metric, in closed form -/
theorem Ein_gP (Lam : ℝ) {x : X} (hx : x ∈ D6 I) (b c : Fin 4) :
    EinG (gP v p) Lam b c x = ET v v1 v2 p p1 p2 Lam (x 1) (x 2) b c := by
  have RC := Ric_gP H hx
  have RS' := Rs_gP H hx
  have LO := low_gP (v := v) (v1 := v1) (v2 := v2) (p := p) (p1 := p1) (p2 := p2) x (H.pos _ hx.1).ne' hx.2.ne'
    (H.pp _ hx.1).ne'
  have h3 := (H.pp _ hx.1).ne'
  have h4 := (H.pos _ hx.1).ne'
  have h5 : Real.sin (x 2) ≠ 0 := hx.2.ne'
  fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, EinG, RC, RS', LO, gT, RT, RS, ET, Matrix.cons_val] <;>
    fs_close

end geometry
end DRV1.A26
end
