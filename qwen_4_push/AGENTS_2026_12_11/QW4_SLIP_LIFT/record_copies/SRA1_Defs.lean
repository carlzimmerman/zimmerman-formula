import FEQ1_Defs
import FPC1_A5

/-!
# SRA1 definitions: action (A) on the static spherical configuration, the P = P* elimination, and the weak-field link
# to FPC1 A5's L_static

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

DESIGN DRAFT (definitions only). Chart x = (t, r, theta, phi) of `BHS1.A5.X`, domain `BHS1.A6.D6 U`
(r in U, sin theta > 0). The configuration:
  G^ab = diag(-1/N(r)^2, 1/B(r)^2, 1/(B(r)^2 r^2), 1/(B(r)^2 r^2 sin^2 theta))   (static, isotropic gauge),
  clock tau = t (`BHS1.A5.Tc`), P = (0, p(r), 0, 0), multiplier lam (any field).
Its jet is FEQ1's `cj`; the matter density is the record's `BHS1.A6.Ldens`; gravity is HIL1's `LEH`.
The record's law function: W(s) = (a0^2/K)[-s/a0 - ln(1 - s/a0)] (QX17 RESULT.md section 0), domain 0 <= s < a0.
-/

noncomputable section
namespace SRA1
open BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff

/-! ## The static spherical configuration -/

/-- the static isotropic inverse metric diag(-N^-2, B^-2, B^-2 r^-2, B^-2 r^-2 sin^-2) at (r, theta). -/
def scf (N B : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ :=
  ![![-(N r ^ 2)⁻¹, 0, 0, 0], ![0, (B r ^ 2)⁻¹, 0, 0], ![0, 0, (B r ^ 2 * r ^ 2)⁻¹, 0],
    ![0, 0, 0, (B r ^ 2 * r ^ 2 * Real.sin θ ^ 2)⁻¹]]

/-- the static inverse-metric field. -/
def sGf (N B : ℝ → ℝ) : Field := fun a b x => scf N B (x 1) (x 2) a b

/-- the static radial P field: P_c = p(r) for c = 1 (the r slot), 0 otherwise. -/
def sP (p : ℝ → ℝ) : Fin 4 → X → ℝ := fun c x => if c = 1 then p (x 1) else 0

/-- the jet of the static configuration (G = sGf N B, tau = t, P = sP p, lam) at x (FEQ1's `cj`). -/
def sj (N B p : ℝ → ℝ) (lam : X → ℝ) (x : X) : Jet := FEQ1.cj (sGf N B) Tc (sP p) lam x

/-- admissible static data on an open set U of radii (U inside r > 0): N, B smooth (`∞`) and positive. -/
structure SData (U : Set ℝ) (N B : ℝ → ℝ) : Prop where
  hU : IsOpen U
  pos : ∀ r ∈ U, 0 < r
  N_smooth : ContDiffOn ℝ ∞ N U
  B_smooth : ContDiffOn ℝ ∞ B U
  N_pos : ∀ r ∈ U, 0 < N r
  B_pos : ∀ r ∈ U, 0 < B r

/-! ## Closed forms of the reduced (per sin theta) density -/

/-- Pi = D_i P^i on the static configuration: p'/B^2 + 2p/(r B^2) + p B'/B^3 ( = (B r^2 p)'/(B^3 r^2) ). -/
def PiS (B p : ℝ → ℝ) (r : ℝ) : ℝ :=
  deriv p r / B r ^ 2 + 2 * p r / (r * B r ^ 2) + p r * deriv B r / B r ^ 3

/-- the matter part per sin theta: n b^3 r^2 [mu^2 (1/n - 1)^2/(2K) + p n1/(n b^2) - W(K|p|/b) - gam F(pi)]. -/
def lmat (mu gam K : ℝ) (W F : ℝ → ℝ) (r n n1 b p pi : ℝ) : ℝ :=
  n * b ^ 3 * r ^ 2 * (mu ^ 2 * (1 / n - 1) ^ 2 / (2 * K) + p * n1 / (n * b ^ 2) - W (K * |p| / b) - gam * F pi)

/-- the gravity part per sin theta, divergence removed: r^2 (4 n1 b1 + 2 n b1^2/b)/(4K) - Lam n b^3 r^2/(2K). -/
def lgrav (Lam K r n n1 b b1 : ℝ) : ℝ :=
  r ^ 2 * (4 * n1 * b1 + 2 * n * b1 ^ 2 / b) / (4 * K) - Lam * n * b ^ 3 * r ^ 2 / (2 * K)

/-- the reduced density per sin theta (two potentials N, B and the field p). -/
def lred (Lam mu gam K : ℝ) (W F : ℝ → ℝ) (r n n1 b b1 p pi : ℝ) : ℝ :=
  lgrav Lam K r n n1 b b1 + lmat mu gam K W F r n n1 b p pi

/-- the radial flux of the dropped divergence: Vg = -r^2 (4 N B' + 2 B N'). -/
def Vg (N B : ℝ → ℝ) (r : ℝ) : ℝ := -(r ^ 2 * (4 * N r * deriv B r + 2 * B r * deriv N r))

/-- the Ricci scalar of the static configuration, closed form (sympy, sra1_check.py K5). -/
def RsS (N B : ℝ → ℝ) (r : ℝ) : ℝ :=
  -(2 * deriv (deriv N) r / (N r * B r ^ 2)) - 4 * deriv (deriv B) r / B r ^ 3 + 2 * deriv B r ^ 2 / B r ^ 4
    - 2 * deriv N r * deriv B r / (N r * B r ^ 3) - 4 * deriv N r / (r * N r * B r ^ 2)
    - 8 * deriv B r / (r * B r ^ 3)

/-! ## The law's W, the Legendre step -/

/-- QX17's W(s) = (a0^2/K)[-s/a0 - ln(1 - s/a0)] (the record's action (A)); meaningful for 0 <= s < a0. -/
def Wlaw (a0 K s : ℝ) : ℝ := a0 ^ 2 / K * (-(s / a0) - Real.log (1 - s / a0))

/-- h(u) = u - ln(1 + u): the Legendre value (a0^2/K) h(|A|/a0) of max_P [P.A - W(K|P|)]. -/
def legH (u : ℝ) : ℝ := u - Real.log (1 + u)

/-- the maximiser p* = (b/K) a0 y/(a0 + |y|), y = n1/(n b) (= |A| in the leaf metric, signed). -/
def pstar (a0 K n n1 b : ℝ) : ℝ := b / K * (a0 * (n1 / (n * b)) / (a0 + |n1 / (n * b)|))

/-- the matter part with P eliminated: n b^3 r^2 [mu^2 (1/n - 1)^2/(2K) + (a0^2/K) h(|n1|/(a0 n b))]. -/
def lmatstar (a0 mu K r n n1 b : ℝ) : ℝ :=
  n * b ^ 3 * r ^ 2 * (mu ^ 2 * (1 / n - 1) ^ 2 / (2 * K) + a0 ^ 2 / K * legH (|n1| / (a0 * n * b)))

/-- the reduced density with P eliminated. -/
def lstar (a0 Lam mu K r n n1 b b1 : ℝ) : ℝ := lgrav Lam K r n n1 b b1 + lmatstar a0 mu K r n n1 b

/-! ## The weak-field remainder (N = 1 + phi, B = 1 - phi, q = phi') -/

/-- Rem = (lstar at N = 1 + phi, B = 1 - phi)/r^2 - FPC1A5.Ldens a0 K mu 0 Lam (-Lam/K) phi q (sra1_check.py K10). -/
def Rem (a0 Lam mu K φ q : ℝ) : ℝ :=
  q ^ 2 * φ / (K * (1 - φ)) - Lam * (2 * φ ^ 3 - φ ^ 4) / (2 * K)
    + mu ^ 2 * φ ^ 2 / (2 * K) * ((1 - φ) ^ 3 / (1 + φ) - 1)
    + a0 ^ 2 / K * ((1 + φ) * (1 - φ) ^ 3 * legH (|q| / (a0 * (1 - φ ^ 2))) - legH (|q| / a0))

/-! ## The P slot at P != 0 and the P / multiplier equations -/

/-- dPi along P -> P + eps e (Pi is affine in P): -(G^bc Gamma^d_bc e_d) - G^bc e_b A_c. -/
def piE (j : Jet) (e : Fin 4 → ℝ) : ℝ :=
  -(∑ b, ∑ c, j.G b c * ∑ d, j.Gm d b c * e d) - ∑ b, ∑ c, j.G b c * e b * j.A c

/-- the P line through a jet: P -> P + eps e (every other slot fixed). -/
def jPl (j : Jet) (e : Fin 4 → ℝ) (ε : ℝ) : Jet := { j with P := fun a => j.P a + ε * e a }

/-- the P equation's density at gam = 0, W = Wlaw (the coefficient of dP_c in the first variation):
E_P^c = sqrt(-g) [ G^cb A_b - a0 K ((G^cb + G^bc)/2) P_b/(a0 - K|P|) + lam n^c ]. -/
def EPj (a0 K : ℝ) (j : Jet) (c : Fin 4) : ℝ :=
  Sg j.G * (∑ b, j.G c b * j.A b - a0 * K * (∑ b, (j.G c b + j.G b c) / 2 * j.P b) / (a0 - K * j.Pn)
    + j.lam * j.nu c)

/-- the multiplier equation's density: sqrt(-g) n^a P_a. -/
def Elamj (j : Jet) : ℝ := Sg j.G * ∑ a, j.nu a * j.P a

/-- admissible P / multiplier variations: smooth (`∞`), supported in a compact Kc inside the chart domain D6 U. -/
structure PVar (U : Set ℝ) (δP : Fin 4 → X → ℝ) (δl : X → ℝ) (Kc : Set X) : Prop where
  cP : ∀ c, ContDiff ℝ ∞ (δP c)
  cl : ContDiff ℝ ∞ δl
  hK : IsCompact Kc
  hKD : Kc ⊆ D6 U
  sP : ∀ c, tsupport (δP c) ⊆ Kc
  sl : tsupport δl ⊆ Kc

/-- the jet of the static configuration with P and lam varied. -/
def pvj (N B p : ℝ → ℝ) (lam : X → ℝ) (δP : Fin 4 → X → ℝ) (δl : X → ℝ) (ε : ℝ) (x : X) : Jet :=
  FEQ1.cj (sGf N B) Tc (fun c y => sP p c y + ε * δP c y) (fun y => lam y + ε * δl y) x

/-- the matter action difference along a P / multiplier variation, gam = 0, W = Wlaw (metric and clock held). -/
def dSP (a0 mu K : ℝ) (F : ℝ → ℝ) (N B p : ℝ → ℝ) (lam : X → ℝ) (δP : Fin 4 → X → ℝ) (δl : X → ℝ) (ε : ℝ) : ℝ :=
  ∫ x, (Ldens mu 0 K (Wlaw a0 K) F (pvj N B p lam δP δl ε x) - Ldens mu 0 K (Wlaw a0 K) F (sj N B p lam x))

/-! ## Witness data -/

/-- witness lapse N(r) = 2 - 1/(r + 1). -/
def Nw (r : ℝ) : ℝ := 2 - 1 / (r + 1)
/-- witness conformal factor B(r) = 1 + 1/(r + 1). -/
def Bw (r : ℝ) : ℝ := 1 + 1 / (r + 1)

end SRA1
end
