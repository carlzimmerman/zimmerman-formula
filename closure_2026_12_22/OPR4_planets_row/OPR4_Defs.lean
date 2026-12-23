import FEQ1_Main
import DRV1.PNDerive
import ELV1.Domain3
import PNX1.Extract

/-!
# OPR4 definitions (spine row S12d: the post-Newtonian sector of action (A))

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.

Action (A) carries, beside gravity, the clock, P and the multiplier, ordinary matter `L_m`. The record's Lean density
(BHS1 A6, FEQ1) has no `L_m`. Here `L_m` is a perfect fluid with a prescribed rest-mass current density
J^a = rho0 v^a (independent of the metric) and an energy function e(n) of the rest density n: the textbook density
-sqrt(-g) e(n), n = sqrt(-g_ab J^a J^b)/sqrt(-g). Only its metric variation is taken.
-/

noncomputable section
namespace OPR4
open BHS1.A5 BHS1.A6 HIL1 FEQ1
open scoped ContDiff

/-! ## Item 1: ordinary matter and the total action -/

/-- |v|^2 = -g_ab v^a v^b, with g_ab the lowered metric of the inverse-metric field. -/
def vsq (Gf : Field) (v : Fin 4 → X → ℝ) (x : X) : ℝ := -∑ a, ∑ b, low Gf a b x * v a x * v b x

/-- the rest density n = rho0 |v| / sqrt(-g). -/
def nF (Gf : Field) (r0 : X → ℝ) (v : Fin 4 → X → ℝ) (x : X) : ℝ := r0 x * Real.sqrt (vsq Gf v x) / HIL1.sq Gf x

/-- the fluid's Lagrangian density -sqrt(-g) e(n). -/
def Lfl (e : ℝ → ℝ) (r0 : X → ℝ) (v : Fin 4 → X → ℝ) (Gf : Field) (x : X) : ℝ :=
  -(HIL1.sq Gf x * e (nF Gf r0 v x))

/-- the fluid's action difference under a metric variation. -/
def dSfl (e : ℝ → ℝ) (r0 : X → ℝ) (v : Fin 4 → X → ℝ) (Gf dG : Field) (ε : ℝ) : ℝ :=
  ∫ x, (Lfl e r0 v (vary Gf dG ε) x - Lfl e r0 v Gf x)

/-- the unit covector u_a = g_ab v^b / |v|. -/
def uF (Gf : Field) (v : Fin 4 → X → ℝ) (a : Fin 4) (x : X) : ℝ :=
  (∑ b, low Gf a b x * v b x) / Real.sqrt (vsq Gf v x)

/-- energy density e(n) and pressure n e'(n) - e(n). -/
def rhoF (e : ℝ → ℝ) (r0 : X → ℝ) (v : Fin 4 → X → ℝ) (Gf : Field) (x : X) : ℝ := e (nF Gf r0 v x)
def prF (e : ℝ → ℝ) (r0 : X → ℝ) (v : Fin 4 → X → ℝ) (Gf : Field) (x : X) : ℝ :=
  nF Gf r0 v x * deriv e (nF Gf r0 v x) - e (nF Gf r0 v x)

/-- the perfect-fluid stress T_mn = (rho + p) u_m u_n + p g_mn. -/
def Tfl (e : ℝ → ℝ) (r0 : X → ℝ) (v : Fin 4 → X → ℝ) (Gf : Field) (m n : Fin 4) (x : X) : ℝ :=
  (rhoF e r0 v Gf x + prF e r0 v Gf x) * uF Gf v m x * uF Gf v n x + prF e r0 v Gf x * low Gf m n x

/-- admissible fluids on U: smooth data and energy function, a timelike flow vector. rho0 may vanish. -/
structure FluidOK (U : Set X) (Gf : Field) (e : ℝ → ℝ) (r0 : X → ℝ) (v : Fin 4 → X → ℝ) : Prop where
  he : ContDiff ℝ ∞ e
  hr : ContDiffOn ℝ ∞ r0 U
  hv : ∀ a, ContDiffOn ℝ ∞ (v a) U
  tl : ∀ x ∈ U, 0 < vsq Gf v x

/-- the total action difference of (A) with its ordinary matter. -/
def dSA (Lam mu gam K : ℝ) (W F e : ℝ → ℝ) (Gf : Field) (tau lam r0 : X → ℝ) (v : Fin 4 → X → ℝ)
    (δ : BHS1.A7.Var) (ε : ℝ) : ℝ :=
  dStot Lam mu gam K W F Gf tau lam δ ε + dSfl e r0 v Gf δ.G ε

/-! ## Static fields -/

/-- the static inverse metric of ds^2 = -e^(2 n) dt^2 + e^(2 z) dx^2 (t = x 0). -/
def stG (n z : X → ℝ) : Field := fun a b x =>
  if a = b then (if a = 0 then -Real.exp (-2 * n x) else Real.exp (-2 * z x)) else 0

/-- static data on U: smooth, independent of the time x 0. -/
structure StaticOK (U : Set X) (n z : X → ℝ) : Prop where
  hU : IsOpen U
  hn : ContDiffOn ℝ ∞ n U
  hz : ContDiffOn ℝ ∞ z U
  tn : ∀ x ∈ U, pd 0 n x = 0
  tz : ∀ x ∈ U, pd 0 z x = 0

/-- the spatial Laplacian and gradient product. -/
def lap (f : X → ℝ) (x : X) : ℝ := ∑ i : Fin 3, pd i.succ (fun y => pd i.succ f y) x
def dot (f g : X → ℝ) (x : X) : ℝ := ∑ i : Fin 3, pd i.succ f x * pd i.succ g x

/-- the held clock: tau = t everywhere. -/
def tauH : X → ℝ := fun x => x 0

/-- a fluid at rest: v = d_t. -/
def vrest : Fin 4 → X → ℝ := fun a _ => if a = 0 then 1 else 0

/-- left side minus right side of the 00 equation (trace-reversed, times e^(2 z - 2 n)) with the held clock's
charge: lap n + grad n . grad (n + z) - e^(2 z) [ K (rho + 3 p) + mu^2 (Q - 1)(2 Q - 1) ], Q = e^(-n). -/
def E00 (K mu : ℝ) (n z rho p : X → ℝ) (x : X) : ℝ :=
  lap n x + dot n (fun y => n y + z y) x -
    Real.exp (2 * z x) * (K * (rho x + 3 * p x) +
      mu ^ 2 * (Real.exp (-n x) - 1) * (2 * Real.exp (-n x) - 1))

/-- left side minus right side of the spatial equation: R_ij - delta_ij e^(2 z) [ K (rho - p) + mu^2 (Q - 1) ]. -/
def Eij (K mu : ℝ) (n z rho p : X → ℝ) (i j : Fin 3) (x : X) : ℝ :=
  -(pd i.succ (fun y => pd j.succ n y) x + pd i.succ (fun y => pd j.succ z y) x)
    - pd i.succ n x * pd j.succ n x + pd i.succ z x * pd j.succ z x
    + pd i.succ n x * pd j.succ z x + pd i.succ z x * pd j.succ n x
    - (if i = j then lap z x + dot z z x + dot n z x +
        Real.exp (2 * z x) * (K * (rho x - p x) + mu ^ 2 * (Real.exp (-n x) - 1)) else 0)

/-! ## The post-Newtonian family -/

/-- n = -eps U + eps^2 N, z = eps gam U + eps^2 Z, rho = eps r (1 + eps Pi), p = eps^2 q. -/
def nE (U N : X → ℝ) (ε : ℝ) : X → ℝ := fun x => -ε * U x + ε ^ 2 * N x
def zE (gam : ℝ) (U Z : X → ℝ) (ε : ℝ) : X → ℝ := fun x => ε * gam * U x + ε ^ 2 * Z x
def rE (r Pi : X → ℝ) (ε : ℝ) : X → ℝ := fun x => ε * r x * (1 + ε * Pi x)
def pE (q : X → ℝ) (ε : ℝ) : X → ℝ := fun x => ε ^ 2 * q x

/-- first and second order of the 00 equation. -/
def A1 (K mu : ℝ) (U r : X → ℝ) (x : X) : ℝ := lap U x + mu ^ 2 * U x + K * r x
def A2 (K mu gam : ℝ) (U N r Pi q : X → ℝ) (x : X) : ℝ :=
  lap N x + mu ^ 2 * N x + (1 - gam) * dot U U x - K * (r x * Pi x + 3 * q x + 2 * gam * U x * r x) -
    mu ^ 2 * (5 / 2 + 2 * gam) * U x ^ 2

/-- the O(eps^2) lapse of the PPN form g_00 = -1 + 2U - 2 beta U^2 + k2 Phi2 + k3 Phi3 + k4 Phi4 (g_00 = -e^(2 n)). -/
def Nppn (beta k2 k3 k4 : ℝ) (U P2 P3 P4 : X → ℝ) : X → ℝ := fun x =>
  (beta - 1) * U x ^ 2 - (k2 * P2 x + k3 * P3 x + k4 * P4 x) / 2

/-! ## Item 2: radial Lagrangians nonlinear in the field -/

section radial
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- S[y] = int_a^b L(r, y(r), y'(r)) dr. -/
def actR (L : ℝ × E × E → ℝ) (a b : ℝ) (y : ℝ → E) : ℝ := ∫ r in a..b, L (r, y r, deriv y r)

/-- admissible variations: smooth, compact support inside the open interval. -/
def RTest (a b : ℝ) (η : ℝ → E) : Prop := ContDiff ℝ ∞ η ∧ HasCompactSupport η ∧ tsupport η ⊆ Set.Ioo a b

/-- stationary under every admissible variation. -/
def RStat (L : ℝ × E × E → ℝ) (a b : ℝ) (y : ℝ → E) : Prop :=
  ∀ η, RTest a b η → HasDerivAt (fun ε : ℝ => actR L a b (fun r => y r + ε • η r)) 0 0

/-- dL/dpsi and dL/dpsi' along the field, in the direction v. -/
def Lpsi (L : ℝ × E × E → ℝ) (y : ℝ → E) (v : E) (r : ℝ) : ℝ := fderiv ℝ L (r, y r, deriv y r) (0, v, 0)
def Lpr (L : ℝ × E × E → ℝ) (y : ℝ → E) (v : E) (r : ℝ) : ℝ := fderiv ℝ L (r, y r, deriv y r) (0, 0, v)

end radial

/-- KM3's first-order radial Lagrangian as a Lagrangian of the pair (n, zeta). -/
def L1pair (alpha : ℝ) : ℝ × (ℝ × ℝ) × (ℝ × ℝ) → ℝ := fun q => DRV1.L1 alpha q.1 q.2.1.1 q.2.1.2 q.2.2.1 q.2.2.2

/-! ## Item 3: the quadratic static action on R^3 -/

open ELV1.D3 in
/-- KM3's density in three dimensions, N sqrt(gamma)(R3 + alpha a^2) = e^(n+z)[-(4 lap z + 2 |grad z|^2) + alpha
|grad n|^2]. -/
def dens3 (alpha : ℝ) (n z : (Fin 3 → ℝ) → ℝ) (x : Fin 3 → ℝ) : ℝ :=
  Real.exp (n x + z x) * (-(4 * divV (fun i => pdi z i) x + 2 * gsq z x) + alpha * gsq n x)

open ELV1.D3 in
/-- the first-order form e^(n+z)[4 grad n . grad z + 2 |grad z|^2 + alpha |grad n|^2]. -/
def dens3F (alpha : ℝ) (n z : (Fin 3 → ℝ) → ℝ) (x : Fin 3 → ℝ) : ℝ :=
  Real.exp (n x + z x) * (4 * (∑ i, pdi n i x * pdi z i x) + 2 * gsq z x + alpha * gsq n x)

open ELV1.D3 in
/-- the quadratic density with the dust coupling -16 pi G rho n. -/
def quad3 (G alpha : ℝ) (rho n z : (Fin 3 → ℝ) → ℝ) (x : Fin 3 → ℝ) : ℝ :=
  4 * (∑ i, pdi n i x * pdi z i x) + 2 * gsq z x + alpha * gsq n x - 16 * Real.pi * G * rho x * n x

/-- the quadratic action difference under (n, z) -> (n + eps a, z + eps b). -/
def dS3 (G alpha : ℝ) (rho n z a b : (Fin 3 → ℝ) → ℝ) (ε : ℝ) : ℝ :=
  ∫ x, (quad3 G alpha rho (fun y => n y + ε * a y) (fun y => z y + ε * b y) x - quad3 G alpha rho n z x)

end OPR4
end
