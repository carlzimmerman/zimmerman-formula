import BHS1.Variations

/-!
# HIL1 definitions: the Einstein-Hilbert density on a chart of R^4, for a general inverse-metric field

Lane HIL1 (Hilbert's variation, Carroll gr-qc/9712019v1 eqs. (4.65)-(4.66), in Lean). This file holds definitions
only. The geometry is written from the inverse-metric field G^ab(x) (the varied variable of (4.66)) with the same
expressions as `BHS1.A5` (`Gam`, `Ric`, `Rs`, `Ein`), the lowered metric being the cofactor inverse `BHS1.A6.gl`
and sqrt(-g) being `BHS1.A6.Sg`. Partial derivatives are `BHS1.A5.pd`.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
-/

noncomputable section
namespace HIL1
open BHS1.A5 BHS1.A6
open scoped ContDiff

/-- an inverse-metric field G^ab(x) on R^4, or a variation of one. -/
abbrev Field := Fin 4 → Fin 4 → X → ℝ

/-- the matrix G^ab at the point x. -/
def mat (Gf : Field) (x : X) : M4 := fun a b => Gf a b x

/-- the lowered metric g_ab(x): the inverse matrix of G^ab(x), by cofactors. -/
def low (Gf : Field) (a b : Fin 4) (x : X) : ℝ := gl (mat Gf x) a b

/-- sqrt(-g)(x) = 1/sqrt(-det G^ab(x)). -/
def sq (Gf : Field) (x : X) : ℝ := Sg (mat Gf x)

/-- Christoffel symbols Gam^a_bc = G^ad (d_b g_dc + d_c g_db - d_d g_bc)/2 (the expression of `BHS1.A5.Gam`). -/
def GamG (Gf : Field) (a b c : Fin 4) (x : X) : ℝ :=
  ∑ d, Gf a d x * (pd b (low Gf d c) x + pd c (low Gf d b) x - pd d (low Gf b c) x) / 2

/-- Ricci tensor R_bc = d_a Gam^a_bc - d_c Gam^a_ba + Gam^a_ae Gam^e_bc - Gam^a_ce Gam^e_ba (as `BHS1.A5.Ric`). -/
def RicG (Gf : Field) (b c : Fin 4) (x : X) : ℝ :=
  (∑ a, (pd a (GamG Gf a b c) x - pd c (GamG Gf a b a) x)) +
    ∑ a, ∑ e, (GamG Gf a a e x * GamG Gf e b c x - GamG Gf a c e x * GamG Gf e b a x)

/-- Ricci scalar. -/
def RsG (Gf : Field) (x : X) : ℝ := ∑ b, ∑ c, Gf b c x * RicG Gf b c x

/-- G_bc + Lam g_bc. -/
def EinG (Gf : Field) (Lam : ℝ) (b c : Fin 4) (x : X) : ℝ :=
  RicG Gf b c x - RsG Gf x * low Gf b c x / 2 + Lam * low Gf b c x

/-- the Einstein-Hilbert Lagrangian density with cosmological constant: sqrt(-g) (R - 2 Lam)/(4K). -/
def LEH (Lam K : ℝ) (Gf : Field) (x : X) : ℝ := sq Gf x * (RsG Gf x - 2 * Lam) / (4 * K)

/-- the varied field G + eps dG. -/
def vary (Gf dG : Field) (ε : ℝ) : Field := fun a b x => Gf a b x + ε * dG a b x

/-- the action difference S[G + eps dG] - S[G] = int (L(G + eps dG) - L(G)) d^4x. The integrand vanishes off the
support of the variation; the action itself is not defined (it need not converge on a chart). -/
def dS (Lam K : ℝ) (Gf dG : Field) (ε : ℝ) : ℝ := ∫ x, (LEH Lam K (vary Gf dG ε) x - LEH Lam K Gf x)

/-- the first variation of the Christoffel symbols. -/
def dGam (Gf dG : Field) (a b c : Fin 4) (x : X) : ℝ := deriv (fun ε => GamG (vary Gf dG ε) a b c x) 0

/-- the boundary flux of Hilbert's variation: sqrt(-g) (G^bc dGam^a_bc - G^ab dGam^c_cb)/(4K). -/
def flux (K : ℝ) (Gf dG : Field) (a : Fin 4) (x : X) : ℝ :=
  sq Gf x * ((∑ b, ∑ c, Gf b c x * dGam Gf dG a b c x) - ∑ b, ∑ c, Gf a b x * dGam Gf dG c c b x) / (4 * K)

/-- admissible backgrounds on a chart domain U: smooth (C^infinity, not analytic), symmetric, det G^ab < 0. -/
structure Background (U : Set X) (Gf : Field) : Prop where
  hU : IsOpen U
  smooth : ∀ a b, ContDiffOn ℝ ∞ (Gf a b) U
  symm : ∀ a b, ∀ x ∈ U, Gf a b x = Gf b a x
  det : ∀ x ∈ U, det4 (mat Gf x) < 0

/-- admissible variations: smooth (C^infinity, not analytic), symmetric, supported in a compact Kc inside U. -/
structure Variation (U : Set X) (dG : Field) (Kc : Set X) : Prop where
  smooth : ∀ a b, ContDiff ℝ ∞ (dG a b)
  symm : ∀ a b x, dG a b x = dG b a x
  hK : IsCompact Kc
  hKU : Kc ⊆ U
  supp : ∀ a b, tsupport (dG a b) ⊆ Kc

end HIL1
end
