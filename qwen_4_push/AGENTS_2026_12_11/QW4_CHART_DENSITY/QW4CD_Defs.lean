import SLP1_Main

/-!
# QW4CD definitions: the unfixed static chart density (N, A, R independent) and the restored source terms

Lane QW4_CHART_DENSITY, qwen_4_push wave 2026-12-11. Carl's decision (2026-12-11). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

The chart x = (t, r, θ, phi) of `BHS1.A5.X`, clock tau = t, and the static configuration
ds^2 = -N^2 dt^2 + A^2 dr^2 + R^2 dOmega^2 with N, A, R three INDEPENDENT positive functions of r: the inverse
metric field is `sG3 N A R`, the record's `HIL1.LEH` is its Hilbert density, and the record's `HIL1.low`,
`HIL1.GamG`, `HIL1.RicG`, `HIL1.RsG` are its lowered metric, Christoffels, Ricci tensor and scalar. Nothing
is put equal before the density is written; the isotropic slice A = B, R = r B is a specialisation only.

The closed-form tables (`lowcf` .. `fluxD`) are emitted by `cd_sympy_check.py` K8 and each is PROVED equal to
the record's own object in `QW4CD_Geom.lean`. `Picf` is the radial Pi of the record's P field in closed form.
-/

noncomputable section
namespace QW4CD
open BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff

/-! ## The static field with N, A, R independent -/

/-- the static inverse metric diag(-N^-2, A^-2, R^-2, (R sin θ)^-2) at (r, θ). -/
def scf3 (N A R : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ :=
  ![![(-(N r ^ 2)⁻¹), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), ((A r) ^ 2)⁻¹, (0 : ℝ), (0 : ℝ)],
    ![(0 : ℝ), (0 : ℝ), ((R r) ^ 2)⁻¹, (0 : ℝ)],
    ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (((R r) ^ 2) * Real.sin θ ^ 2)⁻¹]]

/-- the static inverse-metric field. -/
def sG3 (N A R : ℝ → ℝ) : Field := fun a b x => scf3 N A R (x 1) (x 2) a b

/-- admissible static data on an open set U of radii: N, A, R smooth (infinity) and positive, U inside r > 0. -/
structure SData3 (U : Set ℝ) (N A R : ℝ → ℝ) : Prop where
  hU : IsOpen U
  pos : ∀ r ∈ U, 0 < r
  N_smooth : ContDiffOn ℝ ∞ N U
  A_smooth : ContDiffOn ℝ ∞ A U
  R_smooth : ContDiffOn ℝ ∞ R U
  N_pos : ∀ r ∈ U, 0 < N r
  A_pos : ∀ r ∈ U, 0 < A r
  R_pos : ∀ r ∈ U, 0 < R r

/-- SLP1's bulk density, here the divergence-free part of the chart density. -/
def Db3 (a0 Lam mu n n1 a r1 rr : ℝ) : ℝ := SLP1.Dbulk a0 Lam mu n n1 a r1 rr

/-! ## Closed-form tables (emitted by cd_sympy_check.py K8; proved equal to the record objects in QW4CD_Geom) -/

/-- the lowered metric of the static field: diag(-N^2, A^2, R^2, R^2 sin^2 θ). -/
def lowcf (n a rr θ : ℝ) : Fin 4 → Fin 4 → ℝ :=
  ![![(-(n ^ 2)), 0, 0, 0], ![0, (a ^ 2), 0, 0], ![0, 0, (rr ^ 2), 0], ![0, 0, 0, ((rr ^ 2) * (Real.sin θ) ^ 2)]]

/-- Christoffel symbols Gam^a_bc of the static field (slots n, n1, a, a1, rr, r1, θ). -/
def Gamcf (n n1 a a1 rr r1 θ : ℝ) : Fin 4 → Fin 4 → Fin 4 → ℝ :=
  ![![![(0 : ℝ), (n1) / (n), (0 : ℝ), (0 : ℝ)], ![(n1) / (n), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)]], ![![((n * n1)) / ((a) ^ 2), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (a1) / (a), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (((-1 : ℝ) * rr * r1)) / ((a) ^ 2), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (((-1 : ℝ) * rr * r1 * (Real.sin (θ)) ^ 2)) / ((a) ^ 2)]], ![![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (r1) / (rr), (0 : ℝ)], ![(0 : ℝ), (r1) / (rr), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (-(Real.sin θ * Real.cos θ))]], ![![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (r1) / (rr)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (Real.cos θ / Real.sin θ)], ![(0 : ℝ), (r1) / (rr), (Real.cos θ / Real.sin θ), (0 : ℝ)]]]

/-- d Gam^a_bc / dr in slots (second derivatives of N, A, R enter). -/
def dGrcf (n n1 n2 a a1 a2 rr r1 r2 θ : ℝ) : Fin 4 → Fin 4 → Fin 4 → ℝ :=
  ![![![(0 : ℝ), ((((-1 : ℝ) * (n1) ^ 2) + (n * n2))) / ((n) ^ 2), (0 : ℝ), (0 : ℝ)], ![((((-1 : ℝ) * (n1) ^ 2) + (n * n2))) / ((n) ^ 2), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)]], ![![(((a * (n1) ^ 2) + (a * n * n2) + ((-2 : ℝ) * a1 * n * n1))) / ((a) ^ 3), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), ((((-1 : ℝ) * (a1) ^ 2) + (a * a2))) / ((a) ^ 2), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), ((((-1 : ℝ) * a * (r1) ^ 2) + ((-1 : ℝ) * rr * a * r2) + ((2 : ℝ) * rr * a1 * r1))) / ((a) ^ 3), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), ((((-1 : ℝ) * a * (r1) ^ 2 * (Real.sin (θ)) ^ 2) + ((-1 : ℝ) * rr * a * r2 * (Real.sin (θ)) ^ 2) + ((2 : ℝ) * rr * a1 * r1 * (Real.sin (θ)) ^ 2))) / ((a) ^ 3)]], ![![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), ((((-1 : ℝ) * (r1) ^ 2) + (rr * r2))) / ((rr) ^ 2), (0 : ℝ)], ![(0 : ℝ), ((((-1 : ℝ) * (r1) ^ 2) + (rr * r2))) / ((rr) ^ 2), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)]], ![![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), ((((-1 : ℝ) * (r1) ^ 2) + (rr * r2))) / ((rr) ^ 2)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), ((((-1 : ℝ) * (r1) ^ 2) + (rr * r2))) / ((rr) ^ 2), (0 : ℝ), (0 : ℝ)]]]

/-- d Gam^a_bc / d θ in slots. -/
def dGtcf (n n1 a a1 rr r1 θ : ℝ) : Fin 4 → Fin 4 → Fin 4 → ℝ :=
  ![![![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)]], ![![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (((-1 : ℝ) * rr * r1 * ((2 : ℝ) * Real.sin θ * Real.cos θ))) / ((a) ^ 2)]], ![![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), ((Real.sin θ) ^ 2 - (Real.cos θ) ^ 2)]], ![![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), ((-1 : ℝ)) / ((Real.sin (θ)) ^ 2)], ![(0 : ℝ), (0 : ℝ), ((-1 : ℝ)) / ((Real.sin (θ)) ^ 2), (0 : ℝ)]]]

/-- the diagonal Ricci tensor Ric_bb in slots (b = 0,1,2,3; the phi-phi entry carries sin^2 θ). -/
def Riccf (n n1 n2 a a1 a2 rr r1 r2 θ : ℝ) : Fin 4 → ℝ :=
  ![(((rr * a * n * n2) + ((-1 : ℝ) * rr * a1 * n * n1) + ((2 : ℝ) * a * n * n1 * r1))) / ((rr * (a) ^ 3)), (((rr * a1 * n1) + ((-1 : ℝ) * rr * a * n2) + ((-2 : ℝ) * a * n * r2) + ((2 : ℝ) * a1 * n * r1))) / ((rr * a * n)), (((n * (a) ^ 3) + ((-1 : ℝ) * a * n * (r1) ^ 2) + (rr * a1 * n * r1) + ((-1 : ℝ) * rr * a * n * r2) + ((-1 : ℝ) * rr * a * n1 * r1))) / ((n * (a) ^ 3)), (((n * (a) ^ 3 * (Real.sin (θ)) ^ 2) + ((-1 : ℝ) * a * n * (r1) ^ 2 * (Real.sin (θ)) ^ 2) + (rr * a1 * n * r1 * (Real.sin (θ)) ^ 2) + ((-1 : ℝ) * rr * a * n * r2 * (Real.sin (θ)) ^ 2) + ((-1 : ℝ) * rr * a * n1 * r1 * (Real.sin (θ)) ^ 2))) / ((n * (a) ^ 3))]

/-- the Ricci scalar in slots, θ-free. -/
def RsU (n n1 n2 a a1 a2 rr r1 r2 : ℝ) : ℝ :=
  ((((2 : ℝ) * n * (a) ^ 3) + ((-2 : ℝ) * a * n * (r1) ^ 2) + ((-2 : ℝ) * a * n2 * (rr) ^ 2) + ((2 : ℝ) * a1 * n1 * (rr) ^ 2) + ((-4 : ℝ) * rr * a * n * r2) + ((-4 : ℝ) * rr * a * n1 * r1) + ((4 : ℝ) * rr * a1 * n * r1))) / ((n * (rr) ^ 2 * (a) ^ 3))

/-- the gravity part of the chart density: N (A + R'^2/A - Lam A R^2) + 2 N' R R'/A. -/
def gravU (Lam n n1 a r1 rr : ℝ) : ℝ :=
  (((n * (a) ^ 2) + (n * (r1) ^ 2) + ((2 : ℝ) * rr * n1 * r1) + ((-1 : ℝ) * Lam * n * (rr) ^ 2 * (a) ^ 2))) / (a)

/-- the divergence d/dr[(R^2 N' + 2 N R R')/A] in slots. -/
def fluxD (n n1 n2 a a1 rr r1 r2 : ℝ) : ℝ :=
  (((a * n2 * (rr) ^ 2) + ((-1 : ℝ) * a1 * n1 * (rr) ^ 2) + ((2 : ℝ) * a * n * (r1) ^ 2) + ((-2 : ℝ) * rr * a1 * n * r1) + ((2 : ℝ) * rr * a * n * r2) + ((4 : ℝ) * rr * a * n1 * r1))) / ((a) ^ 2)

/-- the A-slot mass of the divergence: d/dr of -(R^2 N' + 2 N R R')/A^2 in slots. -/
def fluxDa (n n1 n2 a a1 rr r1 r2 : ℝ) : ℝ :=
  ((((-1 : ℝ) * a * n2 * (rr) ^ 2) + ((-2 : ℝ) * a * n * (r1) ^ 2) + ((2 : ℝ) * a1 * n1 * (rr) ^ 2) + ((-4 : ℝ) * rr * a * n1 * r1) + ((-2 : ℝ) * rr * a * n * r2) + ((4 : ℝ) * rr * a1 * n * r1))) / ((a) ^ 3)

/-- the dark matter density per sqrt(-g), P eliminated at the Legendre value. -/
def Ldark (a0 mu K n n1 a : ℝ) : ℝ :=
  mu ^ 2 * (1 / n - 1) ^ 2 / (2 * K) + a0 ^ 2 / K * SRA1.legH (|n1| / (a0 * n * a))

/-- the A-slot closed form of Pi at fixed p, p1 (cd_sympy_check K6), for the gamma term. -/
def Picf (n n1 a a1 p p1 rr r1 : ℝ) : ℝ :=
  (((rr * a * n * p1) + ((-1 : ℝ) * rr * a * n1 * p) + ((-1 : ℝ) * rr * a1 * n * p) + ((2 : ℝ) * a * n * r1 * p))) / ((rr * n * (a) ^ 3))

/-- the A-derivative dPi/da of `Picf` at fixed p, p1 (cd_sympy_check K9). -/
def PiAcf (n n1 a a1 p p1 rr r1 : ℝ) : ℝ :=
  (-2 * p1 / a ^ 3) + (2 * n1 * p / (a ^ 3 * n)) + (3 * a1 * p / a ^ 4) - (4 * p * r1 / (rr * a ^ 3))

/-! ## Restored source terms (Task 2) -/

/-- a stratified matter density per sin θ times 2K: -2K n a R^2 rho(m), m = M/(a^ar R^br). -/
def Dstrat (K M ar br : ℝ) (rho : ℝ → ℝ) (n a rr : ℝ) : ℝ :=
  -2 * K * n * a * rr ^ 2 * rho (M / (a ^ ar * rr ^ br))

/-- the gamma term's density per sin θ times 2K: -2K n a R^2 gam F(Pi). -/
def Dgam (K gam : ℝ) (F : ℝ → ℝ) (n n1 a a1 p p1 rr r1 : ℝ) : ℝ :=
  -2 * K * n * a * rr ^ 2 * gam * F (Picf n n1 a a1 p p1 rr r1)

/-- the first-order radial residual with the restored sources: baryon radial pressure p_b1 and the gamma term
(F'(0) = F1, Phi'' = phid). -/
def E1src (K Lam r φ1 ψ1 pb1 gam F1 phid : ℝ) : ℝ :=
  2 * r * (ψ1 - φ1) - Lam * r ^ 2 + 2 * K * r ^ 2 * pb1 - 2 * r ^ 2 * gam * F1 * (phid + 2 * φ1 / r)

end QW4CD
end

/-! qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word. -/
