import SLP1_Main
import TPS1_Var

/-!
# QW4LIFT definitions: the compact-support lift of the static A variation, and the common weak ordering

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and
L* FITTED.

Two of SLP1's four named open steps are addressed here.

Step 1 (lift). SLP1 read the radial (A) slot of the reduced static density `SLP1.Dbulk` pointwise. The
density has no `A'` slot, so the A slot is algebraic: the first variation of the reduced action under
`A -> A + eps * δA` is an integral of `δA` against `dD/dA`, with no boundary term and no integration by
parts. `Ared` is that action difference; `Avar` is the admissible class (smooth, supported in a compact
set inside the open radius set); `spvar` is the same first variation for a product variation
`δA (t, θ, r) = χ t * η θ * ψ r`, i.e. with the time cutoff and the angular localisation of SLP1's open
step (1). `QW4LIFT_Lift` proves that the time and angle factors are positive scalars and that the
compact-support class gives exactly SLP1's `Erad = 0`.

Step 2 (ordering). `Dbulk` is split into its four pieces (`Dgr`, and the Lam, mass and law sectors), and
the slot partials are assembled from the sector partials (`Dn`, `Dn1`, `Drr`, `Dr1`). `ENjet`, `ERjet`,
`EAjet` are the three slot Euler-Lagrange residuals along the common family `N = 1 + eps Φ`,
`A = 1 - eps Ψ`, `R = r (1 - eps Ψ)`, `Lam -> eps Lam`. `QW4LIFT_Order` proves what is common and what is
not.

The Abs enters only through `SRA1.legH (|n1| / (a0 * n * a))`; the derivative lemmas use the identity
`|x| * sign x = x` and `SRA1.legH 0 = 0`.
-/

noncomputable section
namespace QW4LIFT
open Set MeasureTheory
open scoped ContDiff

/-! ## Step 1 — the reduced A-slot action of the static class, and its variation class -/

/-- the reduced A-slot action difference of the static class: `A -> A + eps * δA` in `SLP1.Dbulk`, every
other jet slot and the cosmological constant held. The density has no `A'` slot, so this is the whole A
dependence of the reduced action (no boundary term can arise). -/
def Ared (a0 Lam mu : ℝ) (N N1 A R1 R δA : ℝ → ℝ) (eps : ℝ) : ℝ :=
  ∫ r, (SLP1.Dbulk a0 Lam mu (N r) (N1 r) (A r + eps * δA r) (R1 r) (R r)
    - SLP1.Dbulk a0 Lam mu (N r) (N1 r) (A r) (R1 r) (R r))

/-- admissible A-slot variations on an open radius set `U`: smooth (`∞`), supported in a compact `Kc ⊆ U`. -/
structure Avar (U : Set ℝ) (δA : ℝ → ℝ) (Kc : Set ℝ) : Prop where
  cA : ContDiff ℝ ∞ δA
  hK : IsCompact Kc
  hKU : Kc ⊆ U
  sA : tsupport δA ⊆ Kc

/-- the (reduced) first variation under the product variation `δA (t, θ, r) = χ t * η θ * ψ r`: the
iterated integral of that product against the A-slot derivative `g`, with the record's angular measure
`sin θ`. The time cutoff `χ` and the angular profile `η` are SLP1's open-step-(1) devices. -/
def spvar (g χ η ψ : ℝ → ℝ) : ℝ :=
  ∫ t, ∫ θ, ∫ r, χ t * (η θ * Real.sin θ) * (ψ r * g r)

/-! ## Step 2 — the density split into its sectors, and the slot partials -/

/-- the gravity part of `SLP1.Dbulk` (carries no sector parameter). -/
def Dgr (n n1 a r1 rr : ℝ) : ℝ := n * (a + r1 ^ 2 / a) + 2 * n1 * rr * r1 / a

/-- the Lam sector of the density: the `- Lam n a R^2` term. -/
def Dlam (Lam n a rr : ℝ) : ℝ := -Lam * n * a * rr ^ 2

/-- the mass sector of the density: the `mu^2 n a R^2 (1/n - 1)^2` term. -/
def Dmu (mu n a rr : ℝ) : ℝ := mu ^ 2 * n * a * rr ^ 2 * (1 / n - 1) ^ 2

/-- the law sector of the density: the `2 a0^2 n a R^2 h(|N'|/(a0 n a))` term, `h = SRA1.legH`. -/
def Dlaw (a0 n n1 a rr : ℝ) : ℝ := 2 * a0 ^ 2 * n * a * rr ^ 2 * SRA1.legH (|n1| / (a0 * n * a))

/-- the exact split of the record density into its four pieces. -/
theorem Dbulk_decomp (a0 Lam mu n n1 a r1 rr : ℝ) :
    SLP1.Dbulk a0 Lam mu n n1 a r1 rr
      = Dgr n n1 a r1 rr + Dlam Lam n a rr + Dmu mu n a rr + Dlaw a0 n n1 a rr := by
  unfold SLP1.Dbulk Dgr Dlam Dmu Dlaw
  ring

/-! ### the sector partials (the exact slot derivatives of the four pieces) -/

/-- `d Dgr / d n`. -/
def pDgr_n (n n1 a r1 rr : ℝ) : ℝ := a + r1 ^ 2 / a

/-- `d Dgr / d n1`. -/
def pDgr_n1 (_n n1 a r1 rr : ℝ) : ℝ := 2 * rr * r1 / a

/-- `d Dgr / d a`. -/
def pDgr_a (n n1 a r1 rr : ℝ) : ℝ := -(n * r1 ^ 2) / a ^ 2 - 2 * n1 * rr * r1 / a ^ 2

/-- `d Dgr / d r1`. -/
def pDgr_r1 (n n1 a r1 rr : ℝ) : ℝ := 2 * n * r1 / a + 2 * n1 * rr / a

/-- `d Dgr / d rr`. -/
def pDgr_rr (n n1 a r1 rr : ℝ) : ℝ := 2 * n1 * r1 / a

/-- `d Dlam / d n`. -/
def pDlam_n (Lam n a rr : ℝ) : ℝ := -Lam * a * rr ^ 2

/-- `d Dlam / d a`. -/
def pDlam_a (Lam n a rr : ℝ) : ℝ := -Lam * n * rr ^ 2

/-- `d Dlam / d rr`. -/
def pDlam_rr (Lam n a rr : ℝ) : ℝ := -2 * Lam * n * a * rr

/-- `d Dmu / d n`. -/
def pDmu_n (mu n a rr : ℝ) : ℝ := mu ^ 2 * a * rr ^ 2 * (n ^ 2 - 1) / n ^ 2

/-- `d Dmu / d a`. -/
def pDmu_a (mu n a rr : ℝ) : ℝ := mu ^ 2 * n * rr ^ 2 * (1 / n - 1) ^ 2

/-- `d Dmu / d rr`. -/
def pDmu_rr (mu n a rr : ℝ) : ℝ := 2 * mu ^ 2 * n * a * rr * (1 / n - 1) ^ 2

/-- `d Dlaw / d n` (`legH'(u) = u/(1+u)` and `du/dn = -u/n` give `legH u - u^2/(1+u)`). -/
def pDlaw_n (a0 n n1 a rr : ℝ) : ℝ :=
  2 * a0 ^ 2 * a * rr ^ 2
    * (SRA1.legH (|n1| / (a0 * n * a)) - (|n1| / (a0 * n * a)) ^ 2 / (1 + |n1| / (a0 * n * a)))

/-- `d Dlaw / d n1` (`|x| * sign x = x` cancels the sign). -/
def pDlaw_n1 (a0 n n1 a rr : ℝ) : ℝ := 2 * rr ^ 2 * n1 / (n * a * (1 + |n1| / (a0 * n * a)))

/-- `d Dlaw / d a`. -/
def pDlaw_a (a0 n n1 a rr : ℝ) : ℝ :=
  2 * a0 ^ 2 * n * rr ^ 2
    * (SRA1.legH (|n1| / (a0 * n * a)) - (|n1| / (a0 * n * a)) ^ 2 / (1 + |n1| / (a0 * n * a)))

/-- `d Dlaw / d rr`. -/
def pDlaw_rr (a0 n n1 a rr : ℝ) : ℝ := 4 * a0 ^ 2 * n * a * rr * SRA1.legH (|n1| / (a0 * n * a))

/-! ### the assembled slot partials of the density -/

/-- `d Dbulk / d n`. -/
def Dn (a0 Lam mu n n1 a r1 rr : ℝ) : ℝ :=
  pDgr_n n n1 a r1 rr + pDlam_n Lam n a rr + pDmu_n mu n a rr + pDlaw_n a0 n n1 a rr

/-- `d Dbulk / d n1`. -/
def Dn1 (a0 Lam mu n n1 a r1 rr : ℝ) : ℝ :=
  pDgr_n1 n n1 a r1 rr + pDlaw_n1 a0 n n1 a rr

/-- `d Dbulk / d rr`. -/
def Drr (a0 Lam mu n n1 a r1 rr : ℝ) : ℝ :=
  pDgr_rr n n1 a r1 rr + pDlam_rr Lam n a rr + pDmu_rr mu n a rr + pDlaw_rr a0 n n1 a rr

/-- `d Dbulk / d r1`. -/
def Dr1 (_a0 _Lam _mu n n1 a r1 rr : ℝ) : ℝ := pDgr_r1 n n1 a r1 rr

/-! ### the common weak family and the three slot residuals

The family is SLP1's: one `eps` for every slot, `N = 1 + eps Φ`, `A = 1 - eps Ψ`, `R = r (1 - eps Ψ)`,
`Lam -> eps Lam`. The potentials are functions of the radius (`Φ`, `Φ'`, `Ψ`, `Ψ'`), because the N and R
slot residuals differentiate their fluxes in the radius. -/

/-- the lapse of the common family at `r`. -/
def wN (Φ : ℝ → ℝ) (r ε : ℝ) : ℝ := 1 + ε * Φ r

/-- the radial metric function of the common family at `r`. -/
def wA (Ψ : ℝ → ℝ) (r ε : ℝ) : ℝ := 1 - ε * Ψ r

/-- `R'` of the common family at `r` (`R = r (1 - eps Ψ)`). -/
def wR1 (Ψ Ψ' : ℝ → ℝ) (r ε : ℝ) : ℝ := 1 - ε * Ψ r - ε * r * Ψ' r

/-- `R` of the common family at `r`. -/
def wR (Ψ : ℝ → ℝ) (r ε : ℝ) : ℝ := r * (1 - ε * Ψ r)

/-- `∂(Dbulk)/∂N` along the common family. -/
def wDn (a0 Lam mu : ℝ) (Φ Φ' Ψ Ψ' : ℝ → ℝ) (r ε : ℝ) : ℝ :=
  Dn a0 (ε * Lam) mu (wN Φ r ε) (ε * Φ' r) (wA Ψ r ε) (wR1 Ψ Ψ' r ε) (wR Ψ r ε)

/-- `∂(Dbulk)/∂N'` along the common family. -/
def wDn1 (a0 Lam mu : ℝ) (Φ Φ' Ψ Ψ' : ℝ → ℝ) (r ε : ℝ) : ℝ :=
  Dn1 a0 (ε * Lam) mu (wN Φ r ε) (ε * Φ' r) (wA Ψ r ε) (wR1 Ψ Ψ' r ε) (wR Ψ r ε)

/-- `∂(Dbulk)/∂R` along the common family. -/
def wDrr (a0 Lam mu : ℝ) (Φ Φ' Ψ Ψ' : ℝ → ℝ) (r ε : ℝ) : ℝ :=
  Drr a0 (ε * Lam) mu (wN Φ r ε) (ε * Φ' r) (wA Ψ r ε) (wR1 Ψ Ψ' r ε) (wR Ψ r ε)

/-- `∂(Dbulk)/∂R'` along the common family. -/
def wDr1 (a0 Lam mu : ℝ) (Φ Φ' Ψ Ψ' : ℝ → ℝ) (r ε : ℝ) : ℝ :=
  Dr1 a0 (ε * Lam) mu (wN Φ r ε) (ε * Φ' r) (wA Ψ r ε) (wR1 Ψ Ψ' r ε) (wR Ψ r ε)

/-- the N-slot residual of the density along the common family: `dD/dn - d/dr (dD/dn1)`. -/
def ENjet (a0 Lam mu : ℝ) (Φ Φ' Ψ Ψ' : ℝ → ℝ) (r ε : ℝ) : ℝ :=
  wDn a0 Lam mu Φ Φ' Ψ Ψ' r ε - deriv (fun s => wDn1 a0 Lam mu Φ Φ' Ψ Ψ' s ε) r

/-- the R-slot residual of the density along the common family: `dD/drr - d/dr (dD/dr1)`. -/
def ERjet (a0 Lam mu : ℝ) (Φ Φ' Ψ Ψ' : ℝ → ℝ) (r ε : ℝ) : ℝ :=
  wDrr a0 Lam mu Φ Φ' Ψ Ψ' r ε - deriv (fun s => wDr1 a0 Lam mu Φ Φ' Ψ Ψ' s ε) r

/-- the A-slot residual of the density along the common family: SLP1's `(dD/dA)/N` on its own family. -/
def EAjet (a0 Lam mu : ℝ) (Φ Φ' Ψ Ψ' : ℝ → ℝ) (r ε : ℝ) : ℝ :=
  SLP1.weak a0 Lam mu r (Φ r) (Ψ r) (Φ' r) (Ψ' r) ε

/-! ### the frozen first-order coefficients (definitions; the N- and R-slot ones are computer-algebra
claims of this lane, not Lean results — see FROZEN_CRITERIA O8 / QW4_SLIP_LIFT_results.json) -/

/-- the A-slot first-order coefficient, SLP1's `E1` (`2 r (Ψ' - Φ') - Lam r^2`). -/
def EA1 (Lam r Φ1 Ψ1 : ℝ) : ℝ := 2 * r * (Ψ1 - Φ1) - Lam * r ^ 2

/-- the N-slot first-order coefficient (computer algebra, K3; not Lean-proved here). -/
def EN1 (Lam mu r Φ Φ1 Φ2 Ψ1 Ψ2 : ℝ) : ℝ :=
  r * (-(Lam * r) + 2 * mu ^ 2 * r * Φ - 2 * r * Φ2 + 2 * r * Ψ2 - 4 * Φ1 + 4 * Ψ1)

/-- the R-slot first-order coefficient (computer algebra, K3; not Lean-proved here). -/
def ER1 (Lam r Φ1 Φ2 Ψ1 Ψ2 : ℝ) : ℝ :=
  -2 * Lam * r - 2 * r * Φ2 + 2 * r * Ψ2 - 2 * Φ1 + 2 * Ψ1

end QW4LIFT
end
