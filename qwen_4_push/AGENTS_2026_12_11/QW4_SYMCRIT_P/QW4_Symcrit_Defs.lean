import SRA1_Defs

/-!
# QW4_SYMCRIT_P definitions: the static metric and clock equations at P != 0 on the general static spherical chart

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Chart x = (t, r, theta, phi) of `BHS1.A5.X`, domain `BHS1.A6.D6 U`. The configuration:
  G^ab = diag(-N^-2, B^-2, R^-2, R^-2 sin^-2)            (general static spherical chart,
                                                          ds^2 = -N^2 dt^2 + B^2 dr^2 + R^2 dOmega^2),
  clock tau = t (`BHS1.A5.Tc`), P = (0, p, 0, 0) with p > 0, multiplier lambda.
N is the lapse, B the radial function and **R the areal radius, an independent slot**. The isotropic gauge is
R = B r and is used only for the comparison (the two-slot gauge slice).

The closed forms below are the exact per-sin(theta) densities of `BHS1.A6.Ldens` and `HIL1.LEH` on this chart and
their slot partials and Euler-Lagrange expressions, as derived and proved exactly by `qw4_symcrit_derive.py`
(`QW4_SYMCRIT_P_results.json`, rows K1-K9). Written as functions of the twelve jet reals
(n, n1, n2, b, b1, b2, rr, rr1, rr2, pp, pp1), with `wv` the value of W at K p / B and `w1` the value of W' there.
-/

noncomputable section
namespace QW4SP
open BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff

/-! ## The static spherical configuration -/

/-- the static inverse metric diag(-N^-2, B^-2, R^-2, R^-2 sin^-2) at (r, theta). -/
def sG3 (N B R : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ :=
  ![![-(N r ^ 2)⁻¹, 0, 0, 0], ![0, (B r ^ 2)⁻¹, 0, 0], ![0, 0, (R r ^ 2)⁻¹, 0],
    ![0, 0, 0, (R r ^ 2 * Real.sin θ ^ 2)⁻¹]]

/-- the static inverse-metric field. -/
def sGf3 (N B R : ℝ → ℝ) : Field := fun a b x => sG3 N B R (x 1) (x 2) a b

/-- the static radial P field. -/
def sP3 (p : ℝ → ℝ) : Fin 4 → X → ℝ := fun c x => if c = 1 then p (x 1) else 0

/-- the jet of the static configuration (G = sGf3 N B R, tau = t, P = sP3 p, lam) at x. -/
def sj3 (N B R p : ℝ → ℝ) (lam : X → ℝ) (x : X) : Jet := FEQ1.cj (sGf3 N B R) Tc (sP3 p) lam x

/-- admissible static data on an open set U of radii (U inside r > 0): N, B, R smooth (`infinity`) and positive. -/
structure S3Data (U : Set ℝ) (N B R : ℝ → ℝ) : Prop where
  hU : IsOpen U
  pos : ∀ r ∈ U, 0 < r
  N_smooth : ContDiffOn ℝ ∞ N U
  B_smooth : ContDiffOn ℝ ∞ B U
  R_smooth : ContDiffOn ℝ ∞ R U
  N_pos : ∀ r ∈ U, 0 < N r
  B_pos : ∀ r ∈ U, 0 < B r
  R_pos : ∀ r ∈ U, 0 < R r

/-! ## The matter density (per sin theta) and the total reduced density -/

/-- the matter part per sin theta: n b R^2 [mu^2 (1/n - 1)^2/(2K) + p n1/(n b^2) - W(K p / b)]. -/
def lmat3 (mu K : ℝ) (W : ℝ → ℝ) (r n n1 b rr pp : ℝ) : ℝ :=
  n * b * rr ^ 2 * (mu ^ 2 * (1 / n - 1) ^ 2 / (2 * K) + pp * n1 / (n * b ^ 2) - W (K * pp / b))

/-! ## The twelve slot partials and the four Euler-Lagrange expressions (closed forms of the script) -/

/-! ### closed forms -/

-- closed forms dumped by qw4_symcrit_derive.py; transcribed verbatim into the Lean files

def lg3 (Lam K r n n1 n2 b b1 b2 rr rr1 rr2 : ℝ) : ℝ :=
  (((1 / 2) * b * n * (1 / K ^ 1)) + ((-1 / 2) * n * (1 / K ^ 1) * (1 / b ^ 1) * (rr1 ^ 2)) + ((-1 / 2) * n2 * (1 / K ^ 1) * (1 / b ^ 1) * (rr ^ 2)) + ((1 / 2) * b1 * n1 * (1 / K ^ 1) * (1 / b ^ 2) * (rr ^ 2)) + (-1 * n * rr * rr2 * (1 / K ^ 1) * (1 / b ^ 1)) + (-1 * n1 * rr * rr1 * (1 / K ^ 1) * (1 / b ^ 1)) + ((-1 / 2) * Lam * b * n * (1 / K ^ 1) * (rr ^ 2)) + (b1 * n * rr * rr1 * (1 / K ^ 1) * (1 / b ^ 2)))

def pN0 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp : ℝ) : ℝ :=
  (((1 / 2) * b * (1 / K ^ 1)) + (-1 * wv * b * (rr ^ 2)) + ((-1 / 2) * (1 / K ^ 1) * (1 / b ^ 1) * (rr1 ^ 2)) + ((1 / 2) * b * (1 / K ^ 1) * (mu ^ 2) * (rr ^ 2)) + (-1 * rr * rr2 * (1 / K ^ 1) * (1 / b ^ 1)) + ((-1 / 2) * Lam * b * (1 / K ^ 1) * (rr ^ 2)) + (b1 * rr * rr1 * (1 / K ^ 1) * (1 / b ^ 2)) + ((-1 / 2) * b * (1 / K ^ 1) * (mu ^ 2) * (1 / n ^ 2) * (rr ^ 2)))

def pN1 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp : ℝ) : ℝ :=
  ((pp * (1 / b ^ 1) * (rr ^ 2)) + ((1 / 2) * b1 * (1 / K ^ 1) * (1 / b ^ 2) * (rr ^ 2)) + (-1 * rr * rr1 * (1 / K ^ 1) * (1 / b ^ 1)))

def pN2 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp : ℝ) : ℝ :=
  ((-1 / 2) * (1 / K ^ 1) * (1 / b ^ 1) * (rr ^ 2))

def pB0 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp : ℝ) : ℝ :=
  (((1 / 2) * n * (1 / K ^ 1)) + (-1 * wv * n * (rr ^ 2)) + (-1 * (1 / K ^ 1) * (mu ^ 2) * (rr ^ 2)) + ((1 / 2) * n * (1 / K ^ 1) * (1 / b ^ 2) * (rr1 ^ 2)) + ((1 / 2) * n * (1 / K ^ 1) * (mu ^ 2) * (rr ^ 2)) + ((1 / 2) * n2 * (1 / K ^ 1) * (1 / b ^ 2) * (rr ^ 2)) + ((1 / 2) * (1 / K ^ 1) * (mu ^ 2) * (1 / n ^ 1) * (rr ^ 2)) + (-1 * n1 * pp * (1 / b ^ 2) * (rr ^ 2)) + ((-1 / 2) * Lam * n * (1 / K ^ 1) * (rr ^ 2)) + (n * rr * rr2 * (1 / K ^ 1) * (1 / b ^ 2)) + (n1 * rr * rr1 * (1 / K ^ 1) * (1 / b ^ 2)) + (-1 * b1 * n1 * (1 / K ^ 1) * (1 / b ^ 3) * (rr ^ 2)) + (w1 * K * n * pp * (1 / b ^ 1) * (rr ^ 2)) + (-2 * b1 * n * rr * rr1 * (1 / K ^ 1) * (1 / b ^ 3)))

def pB1 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp : ℝ) : ℝ :=
  (((1 / 2) * n1 * (1 / K ^ 1) * (1 / b ^ 2) * (rr ^ 2)) + (n * rr * rr1 * (1 / K ^ 1) * (1 / b ^ 2)))

def pB2 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp : ℝ) : ℝ :=
  0

def pR0 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp : ℝ) : ℝ :=
  ((-1 * n * rr2 * (1 / K ^ 1) * (1 / b ^ 1)) + (-1 * n1 * rr1 * (1 / K ^ 1) * (1 / b ^ 1)) + (-1 * n2 * rr * (1 / K ^ 1) * (1 / b ^ 1)) + (-2 * wv * b * n * rr) + (-2 * b * rr * (1 / K ^ 1) * (mu ^ 2)) + (2 * n1 * pp * rr * (1 / b ^ 1)) + (b * n * rr * (1 / K ^ 1) * (mu ^ 2)) + (b * rr * (1 / K ^ 1) * (mu ^ 2) * (1 / n ^ 1)) + (b1 * n * rr1 * (1 / K ^ 1) * (1 / b ^ 2)) + (b1 * n1 * rr * (1 / K ^ 1) * (1 / b ^ 2)) + (-1 * Lam * b * n * rr * (1 / K ^ 1)))

def pR1 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp : ℝ) : ℝ :=
  ((-1 * n * rr1 * (1 / K ^ 1) * (1 / b ^ 1)) + (-1 * n1 * rr * (1 / K ^ 1) * (1 / b ^ 1)) + (b1 * n * rr * (1 / K ^ 1) * (1 / b ^ 2)))

def pR2 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp : ℝ) : ℝ :=
  (-1 * n * rr * (1 / K ^ 1) * (1 / b ^ 1))

def pP0 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp : ℝ) : ℝ :=
  ((n1 * (1 / b ^ 1) * (rr ^ 2)) + (-1 * w1 * K * n * (rr ^ 2)))

def pP1 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp : ℝ) : ℝ :=
  0

def EN (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  (((1 / 2) * b * (1 / K ^ 1)) + (-1 * wv * b * (rr ^ 2)) + (-1 * pp1 * (1 / b ^ 1) * (rr ^ 2)) + ((-1 / 2) * (1 / K ^ 1) * (1 / b ^ 1) * (rr1 ^ 2)) + (b1 * pp * (1 / b ^ 2) * (rr ^ 2)) + ((1 / 2) * b * (1 / K ^ 1) * (mu ^ 2) * (rr ^ 2)) + (-1 * rr * rr2 * (1 / K ^ 1) * (1 / b ^ 1)) + (-2 * pp * rr * rr1 * (1 / b ^ 1)) + ((-1 / 2) * Lam * b * (1 / K ^ 1) * (rr ^ 2)) + (b1 * rr * rr1 * (1 / K ^ 1) * (1 / b ^ 2)) + ((-1 / 2) * b * (1 / K ^ 1) * (mu ^ 2) * (1 / n ^ 2) * (rr ^ 2)))

def EB (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  (((1 / 2) * n * (1 / K ^ 1)) + (-1 * wv * n * (rr ^ 2)) + (-1 * (1 / K ^ 1) * (mu ^ 2) * (rr ^ 2)) + ((1 / 2) * n * (1 / K ^ 1) * (mu ^ 2) * (rr ^ 2)) + ((1 / 2) * (1 / K ^ 1) * (mu ^ 2) * (1 / n ^ 1) * (rr ^ 2)) + (-1 * n1 * pp * (1 / b ^ 2) * (rr ^ 2)) + ((-1 / 2) * Lam * n * (1 / K ^ 1) * (rr ^ 2)) + ((-1 / 2) * n * (1 / K ^ 1) * (1 / b ^ 2) * (rr1 ^ 2)) + (-1 * n1 * rr * rr1 * (1 / K ^ 1) * (1 / b ^ 2)) + (w1 * K * n * pp * (1 / b ^ 1) * (rr ^ 2)))

def ER (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  ((-1 * n * rr2 * (1 / K ^ 1) * (1 / b ^ 1)) + (-1 * n1 * rr1 * (1 / K ^ 1) * (1 / b ^ 1)) + (-1 * n2 * rr * (1 / K ^ 1) * (1 / b ^ 1)) + (-2 * wv * b * n * rr) + (-2 * b * rr * (1 / K ^ 1) * (mu ^ 2)) + (2 * n1 * pp * rr * (1 / b ^ 1)) + (b * n * rr * (1 / K ^ 1) * (mu ^ 2)) + (b * rr * (1 / K ^ 1) * (mu ^ 2) * (1 / n ^ 1)) + (b1 * n * rr1 * (1 / K ^ 1) * (1 / b ^ 2)) + (b1 * n1 * rr * (1 / K ^ 1) * (1 / b ^ 2)) + (-1 * Lam * b * n * rr * (1 / K ^ 1)))

def FFN0 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  (pp * (1 / b ^ 1) * (rr ^ 2))

def FFB0 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  (((1 / 2) * n1 * (1 / K ^ 1) * (1 / b ^ 2) * (rr ^ 2)) + (n * rr * rr1 * (1 / K ^ 1) * (1 / b ^ 2)))

def FFR0 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  0

def FFP0 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  0

def dFFN0 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  ((pp1 * (1 / b ^ 1) * (rr ^ 2)) + (-1 * b1 * pp * (1 / b ^ 2) * (rr ^ 2)) + (2 * pp * rr * rr1 * (1 / b ^ 1)))

def dFFN1 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  (((1 / 2) * b1 * (1 / K ^ 1) * (1 / b ^ 2) * (rr ^ 2)) + (-1 * rr * rr1 * (1 / K ^ 1) * (1 / b ^ 1)))

def dFFB0 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  ((n * (1 / K ^ 1) * (1 / b ^ 2) * (rr1 ^ 2)) + ((1 / 2) * n2 * (1 / K ^ 1) * (1 / b ^ 2) * (rr ^ 2)) + (n * rr * rr2 * (1 / K ^ 1) * (1 / b ^ 2)) + (-1 * b1 * n1 * (1 / K ^ 1) * (1 / b ^ 3) * (rr ^ 2)) + (2 * n1 * rr * rr1 * (1 / K ^ 1) * (1 / b ^ 2)) + (-2 * b1 * n * rr * rr1 * (1 / K ^ 1) * (1 / b ^ 3)))

def dFFB1 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  0

def dFFR0 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  0

def dFFR1 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  ((-1 * n * rr1 * (1 / K ^ 1) * (1 / b ^ 1)) + (-1 * n1 * rr * (1 / K ^ 1) * (1 / b ^ 1)) + (b1 * n * rr * (1 / K ^ 1) * (1 / b ^ 2)))

def dFFP0 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  0

def proj00 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  (((1 / 4) * b * (1 / K ^ 1) * (n ^ 3)) + ((-1 / 2) * wv * b * (n ^ 3) * (rr ^ 2)) + ((-1 / 2) * pp1 * (1 / b ^ 1) * (n ^ 3) * (rr ^ 2)) + ((-1 / 4) * (1 / K ^ 1) * (1 / b ^ 1) * (n ^ 3) * (rr1 ^ 2)) + ((1 / 2) * b1 * pp * (1 / b ^ 2) * (n ^ 3) * (rr ^ 2)) + (-1 * pp * rr * rr1 * (1 / b ^ 1) * (n ^ 3)) + ((-1 / 2) * rr * rr2 * (1 / K ^ 1) * (1 / b ^ 1) * (n ^ 3)) + ((-1 / 4) * Lam * b * (1 / K ^ 1) * (n ^ 3) * (rr ^ 2)) + ((-1 / 4) * b * n * (1 / K ^ 1) * (mu ^ 2) * (rr ^ 2)) + ((1 / 4) * b * (1 / K ^ 1) * (mu ^ 2) * (n ^ 3) * (rr ^ 2)) + ((1 / 2) * b1 * rr * rr1 * (1 / K ^ 1) * (1 / b ^ 2) * (n ^ 3)))

def proj11 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  (((-1 / 4) * n * (1 / K ^ 1) * (b ^ 3)) + ((1 / 2) * wv * n * (b ^ 3) * (rr ^ 2)) + ((1 / 2) * b * n1 * pp * (rr ^ 2)) + ((1 / 2) * (1 / K ^ 1) * (b ^ 3) * (mu ^ 2) * (rr ^ 2)) + ((1 / 4) * b * n * (1 / K ^ 1) * (rr1 ^ 2)) + ((1 / 2) * b * n1 * rr * rr1 * (1 / K ^ 1)) + ((-1 / 4) * n * (1 / K ^ 1) * (b ^ 3) * (mu ^ 2) * (rr ^ 2)) + ((-1 / 4) * (1 / K ^ 1) * (b ^ 3) * (mu ^ 2) * (1 / n ^ 1) * (rr ^ 2)) + ((1 / 4) * Lam * n * (1 / K ^ 1) * (b ^ 3) * (rr ^ 2)) + ((-1 / 2) * w1 * K * n * pp * (b ^ 2) * (rr ^ 2)))

def proj22 (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  (((1 / 2) * wv * b * n * (rr ^ 4)) + ((1 / 2) * b * (1 / K ^ 1) * (mu ^ 2) * (rr ^ 4)) + ((-1 / 2) * n1 * pp * (1 / b ^ 1) * (rr ^ 4)) + ((1 / 4) * n2 * (1 / K ^ 1) * (1 / b ^ 1) * (rr ^ 4)) + ((-1 / 4) * b * n * (1 / K ^ 1) * (mu ^ 2) * (rr ^ 4)) + ((-1 / 4) * b * (1 / K ^ 1) * (mu ^ 2) * (1 / n ^ 1) * (rr ^ 4)) + ((-1 / 4) * b1 * n1 * (1 / K ^ 1) * (1 / b ^ 2) * (rr ^ 4)) + ((1 / 4) * Lam * b * n * (1 / K ^ 1) * (rr ^ 4)) + ((1 / 4) * n * rr2 * (1 / K ^ 1) * (1 / b ^ 1) * (rr ^ 3)) + ((1 / 4) * n1 * rr1 * (1 / K ^ 1) * (1 / b ^ 1) * (rr ^ 3)) + ((-1 / 4) * b1 * n * rr1 * (1 / K ^ 1) * (1 / b ^ 2) * (rr ^ 3)))

def proj33p (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  (((1 / 2) * wv * b * n * (rr ^ 4)) + ((1 / 2) * b * (1 / K ^ 1) * (mu ^ 2) * (rr ^ 4)) + ((-1 / 2) * n1 * pp * (1 / b ^ 1) * (rr ^ 4)) + ((1 / 4) * n2 * (1 / K ^ 1) * (1 / b ^ 1) * (rr ^ 4)) + ((-1 / 4) * b * n * (1 / K ^ 1) * (mu ^ 2) * (rr ^ 4)) + ((-1 / 4) * b * (1 / K ^ 1) * (mu ^ 2) * (1 / n ^ 1) * (rr ^ 4)) + ((-1 / 4) * b1 * n1 * (1 / K ^ 1) * (1 / b ^ 2) * (rr ^ 4)) + ((1 / 4) * Lam * b * n * (1 / K ^ 1) * (rr ^ 4)) + ((1 / 4) * n * rr2 * (1 / K ^ 1) * (1 / b ^ 1) * (rr ^ 3)) + ((1 / 4) * n1 * rr1 * (1 / K ^ 1) * (1 / b ^ 1) * (rr ^ 3)) + ((-1 / 4) * b1 * n * rr1 * (1 / K ^ 1) * (1 / b ^ 2) * (rr ^ 3)))

def etau3 (lam r n n1 b b1 rr rr1 pp pp1 : ℝ) : ℝ :=
  ((lam * pp1 * (1 / b ^ 1) * (n ^ 2) * (rr ^ 2)) + (-1 * lam * b1 * pp * (1 / b ^ 2) * (n ^ 2) * (rr ^ 2)) + (2 * lam * n * n1 * pp * (1 / b ^ 1) * (rr ^ 2)) + (2 * lam * pp * rr * rr1 * (1 / b ^ 1) * (n ^ 2)))

def Ep (Lam mu K wv w1 r n n1 n2 b b1 b2 rr rr1 rr2 pp pp1 : ℝ) : ℝ :=
  ((n1 * (1 / b ^ 1) * (rr ^ 2)) + (-1 * w1 * K * n * (rr ^ 2)))


/-- the reduced density per sin theta: gravity closed form + matter. -/
def lr3 (Lam mu K : ℝ) (W : ℝ → ℝ) (r n n1 n2 b b1 b2 rr rr1 rr2 pp : ℝ) : ℝ :=
  lg3 Lam K r n n1 n2 b b1 b2 rr rr1 rr2 + lmat3 mu K W r n n1 b rr pp

/-- the two-slot isotropic B equation: the B equation of the density with R = B r and only N, B varied,
i.e. EB + (R/B) ER at R = B r, R' = B + r B', R'' = 2 B' + r B''. -/
def EBiso (Lam mu K wv w1 r n n1 n2 b b1 b2 pp pp1 : ℝ) : ℝ :=
  EB Lam mu K wv w1 r n n1 n2 b b1 b2 (b * r) (b + r * b1) (2 * b1 + r * b2) pp pp1
    + (b * r / b) * ER Lam mu K wv w1 r n n1 n2 b b1 b2 (b * r) (b + r * b1) (2 * b1 + r * b2) pp pp1

/-- the same, with wv = W(K p / B) and w1 = W'(K p / B) for a W with a derivative at K p / B. -/
def EBisoW (Lam mu K : ℝ) (W W' : ℝ → ℝ) (r n n1 n2 b b1 b2 pp pp1 : ℝ) : ℝ :=
  EBiso Lam mu K (W (K * pp / b)) (W' (K * pp / b)) r n n1 n2 b b1 b2 pp pp1

end QW4SP
end
