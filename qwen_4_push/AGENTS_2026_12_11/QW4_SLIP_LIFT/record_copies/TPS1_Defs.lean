import SRA1_Link

/-!
# TPS1 definitions: the two-potential weak field of action (A)'s reduced static density (slip not put in)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Definitions only (frozen with the criteria). SRA1 put the slice N = 1 + phi, B = 1 - phi ("no slip") into the P-eliminated
reduced density `SRA1.lstar` BEFORE varying. Here the two potentials are kept apart:
  N = 1 + phi, B = 1 - psi, q = phi', s = psi'   (so n1 = q, b1 = -s in `SRA1.lstar`).
* `L2`: the two-potential leading density (per r^2), `Rem2`: its exact remainder;
  lstar a0 Lam mu K r (1 + phi) q (1 - psi) (-s) = r^2 (L2 + Rem2) for |phi|, |psi| < 1.
* `EPsi`, `EPhi`: the two Euler-Lagrange expressions of r^2 (L2 - rho phi) in closed form, written as
  d/dr (r^2 x slot derivative in the gradient) - r^2 x slot derivative in the field.
* `ELpsi`, `ELphi`: the same expressions built from Mathlib `deriv` of L2 (never from the closed forms).
* `TData`: two potentials C^2 on an open set of radii inside r > 0. `TVar`, `dS`: the variation class and the
  action difference of block (4). Witnesses: `Phiw`, `Psiw`, `rhow`.
The dust source -rho phi is added by hand (as in SRA1 `Ldens_baryons`).
-/

noncomputable section
namespace TPS1
open MeasureTheory
open scoped ContDiff

/-! ## The two-potential leading density and its remainder -/

/-- the two-potential leading density (per r^2):
-q s/K + s^2/(2K) - Lam (1 + phi - 3 psi)/(2K) + mu^2 phi^2/(2K) + (a0^2/K) h(|q|/a0), h = `SRA1.legH`. -/
def L2 (a0 K mu Lam φ ψ q s : ℝ) : ℝ :=
  -(q * s) / K + s ^ 2 / (2 * K) - Lam * (1 + φ - 3 * ψ) / (2 * K) + mu ^ 2 * φ ^ 2 / (2 * K)
    + a0 ^ 2 / K * SRA1.legH (|q| / a0)

/-- the exact remainder: (lstar at N = 1 + phi, B = 1 - psi, N' = q, B' = -s)/r^2 - L2. Four parts: gravity
s^2 (phi + psi)/(2K(1 - psi)); Lambda -Lam[(1+phi)(1-psi)^3 - (1 + phi - 3 psi)]/(2K); mass
mu^2 phi^2 [(1-psi)^3/(1+phi) - 1]/(2K); law (a0^2/K)[(1+phi)(1-psi)^3 h(|q|/(a0(1+phi)(1-psi))) - h(|q|/a0)]. -/
def Rem2 (a0 Lam mu K φ ψ q s : ℝ) : ℝ :=
  s ^ 2 * (φ + ψ) / (2 * K * (1 - ψ))
    - Lam * ((1 + φ) * (1 - ψ) ^ 3 - (1 + φ - 3 * ψ)) / (2 * K)
    + mu ^ 2 * φ ^ 2 / (2 * K) * ((1 - ψ) ^ 3 / (1 + φ) - 1)
    + a0 ^ 2 / K * ((1 + φ) * (1 - ψ) ^ 3 * SRA1.legH (|q| / (a0 * (1 + φ) * (1 - ψ))) - SRA1.legH (|q| / a0))

/-! ## The two Euler-Lagrange expressions (dust source -rho phi) -/

/-- the psi equation, closed form: d/dr [r^2 (Psi' - Phi')/K] - 3 Lam r^2/(2K). -/
def EPsi (K Lam : ℝ) (Φ Ψ : ℝ → ℝ) (r : ℝ) : ℝ :=
  deriv (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t) / K) r - 3 * Lam * r ^ 2 / (2 * K)

/-- the phi equation, closed form:
d/dr [r^2 (-Psi' + a0 Phi'/(a0 + |Phi'|))/K] - r^2 (-Lam/(2K) + mu^2 Phi/K - rho). -/
def EPhi (a0 K mu Lam : ℝ) (ρ Φ Ψ : ℝ → ℝ) (r : ℝ) : ℝ :=
  deriv (fun t => t ^ 2 * (-deriv Ψ t + a0 * deriv Φ t / (a0 + |deriv Φ t|)) / K) r
    - r ^ 2 * (-(Lam / (2 * K)) + mu ^ 2 * Φ r / K - ρ r)

/-- the psi Euler-Lagrange expression of r^2 (L2 - rho phi) from Mathlib `deriv`:
d/dr (d/ds) - d/dpsi. -/
def ELpsi (a0 K mu Lam : ℝ) (ρ Φ Ψ : ℝ → ℝ) (r : ℝ) : ℝ :=
  deriv (fun t => deriv (fun x => t ^ 2 * (L2 a0 K mu Lam (Φ t) (Ψ t) (deriv Φ t) x - ρ t * Φ t)) (deriv Ψ t)) r
    - deriv (fun x => r ^ 2 * (L2 a0 K mu Lam (Φ r) x (deriv Φ r) (deriv Ψ r) - ρ r * Φ r)) (Ψ r)

/-- the phi Euler-Lagrange expression of r^2 (L2 - rho phi) from Mathlib `deriv`:
d/dr (d/dq) - d/dphi. -/
def ELphi (a0 K mu Lam : ℝ) (ρ Φ Ψ : ℝ → ℝ) (r : ℝ) : ℝ :=
  deriv (fun t => deriv (fun x => t ^ 2 * (L2 a0 K mu Lam (Φ t) (Ψ t) x (deriv Ψ t) - ρ t * Φ t)) (deriv Φ t)) r
    - deriv (fun x => r ^ 2 * (L2 a0 K mu Lam x (Ψ r) (deriv Φ r) (deriv Ψ r) - ρ r * x)) (Φ r)

/-! ## Admissible data and variations -/

/-- admissible two-potential data on a set U of radii: U open inside r > 0, Phi and Psi C^2 on U. -/
structure TData (U : Set ℝ) (Φ Ψ : ℝ → ℝ) : Prop where
  hU : IsOpen U
  pos : ∀ r ∈ U, 0 < r
  Φ2 : ContDiffOn ℝ 2 Φ U
  Ψ2 : ContDiffOn ℝ 2 Ψ U

/-- admissible variations: dPhi, dPsi smooth (`∞`) with support in a compact Kc inside U. -/
structure TVar (U : Set ℝ) (δΦ δΨ : ℝ → ℝ) (Kc : Set ℝ) : Prop where
  cΦ : ContDiff ℝ ∞ δΦ
  cΨ : ContDiff ℝ ∞ δΨ
  hK : IsCompact Kc
  hKU : Kc ⊆ U
  sΦ : tsupport δΦ ⊆ Kc
  sΨ : tsupport δΨ ⊆ Kc

/-- the action difference along a variation: integral over r of
r^2 [L2 - rho phi](varied jet) - r^2 [L2 - rho phi](jet), jet = (Phi, Psi, Phi', Psi'). -/
def dS (a0 K mu Lam : ℝ) (ρ Φ Ψ δΦ δΨ : ℝ → ℝ) (ε : ℝ) : ℝ :=
  ∫ r, (r ^ 2 * (L2 a0 K mu Lam (Φ r + ε * δΦ r) (Ψ r + ε * δΨ r) (deriv Φ r + ε * deriv δΦ r)
          (deriv Ψ r + ε * deriv δΨ r) - ρ r * (Φ r + ε * δΦ r))
        - r ^ 2 * (L2 a0 K mu Lam (Φ r) (Ψ r) (deriv Φ r) (deriv Ψ r) - ρ r * Φ r))

/-! ## Witness data (a0 = K = mu = Lam = 1) -/

/-- witness potential Phi(r) = r. -/
def Phiw (r : ℝ) : ℝ := r

/-- witness family Psi_c(r) = r + r^2/4 - c/r: r^2 (Psi_c' - Phi') = r^3/2 + c on r > 0. -/
def Psiw (c r : ℝ) : ℝ := r + r ^ 2 / 4 - c / r

/-- witness density rho(r) = 1/r + 1 + r (the one-potential equation's source for Phi = r at a0 = K = mu = Lam = 1). -/
def rhow (r : ℝ) : ℝ := 1 / r + 1 + r

end TPS1
end
