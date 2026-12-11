import HIL1_Cert
import HIL1_Witness
import FPC1_FULL
import ELV1.Bianchi

/-!
# FEQ1 definitions: the field equations of action (A) in the P = 0 sector, on a chart, for every smooth background

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

DESIGN DRAFT (definitions only). The matter density is the record's `BHS1.A6.Ldens` evaluated on the jet `cj` of a
field configuration (inverse metric Gf, clock tau, P, lambda) built with the record's coordinate derivative
`BHS1.A5.pd`, exactly as `BHS1.A6.j0` builds the hole's jet. The gravitational part is `HIL1.dS`. The variation fields
are the record's `BHS1.A7.Var` (background-generic); the admissible class `MVar` is the smooth (`∞`, not `⊤`) class of
`HIL1.A7s.VarOKs` with the hole's chart replaced by a general open set U and the metric part given by `HIL1.Variation`.
-/

noncomputable section
namespace FEQ1
open BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff

/-! ## Configuration jet, admissible backgrounds and variations -/

/-- the jet of a field configuration at x, in the slot layout of `BHS1.A6.Jet` (as `BHS1.A6.j0`):
G^ab, d_c G^ab, d_a tau, d_a d_b tau, P_c, d_b P_c, lambda. -/
def cj (Gf : Field) (tau : X → ℝ) (P : Fin 4 → X → ℝ) (lam : X → ℝ) (x : X) : Jet where
  G := mat Gf x
  dG := fun c a b => pd c (Gf a b) x
  T1 := fun a => pd a tau x
  T2 := fun a b => pd a (fun y => pd b tau y) x
  P := fun c => P c x
  dP := fun b c => pd b (P c) x
  lam := lam x

/-- the background configuration of the P = 0 sector: P = 0. -/
def bj (Gf : Field) (tau lam : X → ℝ) (x : X) : Jet := cj Gf tau 0 lam x

/-- the varied configuration (G + eps dG, tau + eps dtau, eps dP, lambda + eps dlambda), as a jet at x. -/
def vj (Gf : Field) (tau lam : X → ℝ) (δ : BHS1.A7.Var) (ε : ℝ) (x : X) : Jet :=
  cj (vary Gf δ.G ε) (fun y => tau y + ε * δ.T y) (fun c y => ε * δ.P c y) (fun y => lam y + ε * δ.lam y) x

/-- admissible matter backgrounds of the P = 0 sector on the chart domain U: an HIL1 background, a smooth clock with
timelike gradient (Q^2 = -G^ab d_a tau d_b tau > 0), a smooth multiplier. -/
structure MBg (U : Set X) (Gf : Field) (tau lam : X → ℝ) : Prop where
  bg : Background U Gf
  tau_smooth : ContDiffOn ℝ ∞ tau U
  lam_smooth : ContDiffOn ℝ ∞ lam U
  timelike : ∀ x ∈ U, 0 < -∑ a, ∑ b, Gf a b x * pd a tau x * pd b tau x

/-- admissible variations of all fields: the metric part an HIL1 `Variation`, the clock, P and lambda parts smooth
(`∞`) with support in the same compact Kc inside U. -/
structure MVar (U : Set X) (δ : BHS1.A7.Var) (Kc : Set X) : Prop where
  hG : Variation U δ.G Kc
  cT : ContDiff ℝ ∞ δ.T
  cP : ∀ c, ContDiff ℝ ∞ (δ.P c)
  cl : ContDiff ℝ ∞ δ.lam
  sT : tsupport δ.T ⊆ Kc
  sP : ∀ c, tsupport (δ.P c) ⊆ Kc
  sl : tsupport δ.lam ⊆ Kc

/-! ## Action differences -/

/-- the matter action difference S_m[varied] - S_m[background] = int (L_m(varied) - L_m(background)) d^4x. -/
def dSm (mu gam K : ℝ) (W F : ℝ → ℝ) (Gf : Field) (tau lam : X → ℝ) (δ : BHS1.A7.Var) (ε : ℝ) : ℝ :=
  ∫ x, (Ldens mu gam K W F (vj Gf tau lam δ ε x) - Ldens mu gam K W F (bj Gf tau lam x))

/-- the total action difference: Hilbert's (`HIL1.dS`, metric part of the variation) plus the matter one. -/
def dStot (Lam mu gam K : ℝ) (W F : ℝ → ℝ) (Gf : Field) (tau lam : X → ℝ) (δ : BHS1.A7.Var) (ε : ℝ) : ℝ :=
  dS Lam K Gf δ.G ε + dSm mu gam K W F Gf tau lam δ ε

/-! ## Euler-Lagrange densities of the P = 0 sector -/

/-- Q = sqrt(-G^ab d_a tau d_b tau) of the configuration. -/
def Qc (Gf : Field) (tau : X → ℝ) (x : X) : ℝ := Qf (mat Gf x) (fun a => pd a tau x)

/-- the clock current V^m = sqrt(-g) (mu^2/K) ((Q-1)/Q) G^mn d_n tau (minus the coefficient of d_m(dtau) in A6's
`var_T1`, symmetric G). -/
def clockCur (mu K : ℝ) (Gf : Field) (tau : X → ℝ) (m : Fin 4) (y : X) : ℝ :=
  sq Gf y * (mu ^ 2 / K) * ((Qc Gf tau y - 1) / Qc Gf tau y) * ∑ n, Gf m n y * pd n tau y

/-- the clock equation's density E_tau = d_m V^m. -/
def Etau (mu K : ℝ) (Gf : Field) (tau : X → ℝ) (x : X) : ℝ := ∑ m, pd m (clockCur mu K Gf tau m) x

/-- the P equation's density E_P^c = sqrt(-g) [ (1 + gam F'(0)) G^cb A_b + lambda n^c ] (A, n from the record's jet). -/
def EP (gam dF0 : ℝ) (Gf : Field) (tau lam : X → ℝ) (c : Fin 4) (x : X) : ℝ :=
  sq Gf x * ((1 + gam * dF0) * ∑ b, Gf c b x * (bj Gf tau lam x).A b + lam x * (bj Gf tau lam x).nu c)

/-- the matter stress coefficient of the configuration (the record's `Tm` on the background jet). -/
def TmF (mu gam K : ℝ) (W F : ℝ → ℝ) (Gf : Field) (tau lam : X → ℝ) (m n : Fin 4) (x : X) : ℝ :=
  Tm mu gam K W F (bj Gf tau lam x) m n

/-- the metric equation's density sqrt(-g) ((G_mn + Lam g_mn)/(4K) + Tm_mn). -/
def EG (Lam mu gam K : ℝ) (W F : ℝ → ℝ) (Gf : Field) (tau lam : X → ℝ) (m n : Fin 4) (x : X) : ℝ :=
  sq Gf x * (EinG Gf Lam m n x / (4 * K) + TmF mu gam K W F Gf tau lam m n x)

/-- the matter first-variation integrand after integration by parts (value of (M)). -/
def DmVal (mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (Gf : Field) (tau lam : X → ℝ) (δ : BHS1.A7.Var) (x : X) : ℝ :=
  (∑ m, ∑ n, sq Gf x * TmF mu gam K W F Gf tau lam m n x * δ.G m n x) + Etau mu K Gf tau x * δ.T x +
    ∑ c, EP gam dF0 Gf tau lam c x * δ.P c x

/-- the total first-variation integrand after integration by parts (value of (T)). -/
def DVal (Lam mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (Gf : Field) (tau lam : X → ℝ) (δ : BHS1.A7.Var) (x : X) : ℝ :=
  (∑ m, ∑ n, EG Lam mu gam K W F Gf tau lam m n x * δ.G m n x) + Etau mu K Gf tau x * δ.T x +
    ∑ c, EP gam dF0 Gf tau lam c x * δ.P c x

/-- the matter boundary flux dropped by the integration by parts:
J^b = -V^b dtau - gam F'(0) sqrt(-g) G^bc dP_c. -/
def Jm (mu gam K dF0 : ℝ) (Gf : Field) (tau : X → ℝ) (δ : BHS1.A7.Var) (b : Fin 4) (y : X) : ℝ :=
  -(clockCur mu K Gf tau b y * δ.T y) - gam * dF0 * (sq Gf y * ∑ c, Gf b c y * δ.P c y)

/-! ## Flat FRW -/

/-- the flat FRW inverse metric diag(-1, a^-2, a^-2, a^-2) as a field (the record's `ELV1.FRW.giT`), x 0 = t. -/
def frwG (a : ℝ → ℝ) : Field := fun m n x => ELV1.FRW.giT a (x 0) m n

/-- the slab chart domain {x | x 0 ∈ I}. -/
def frwU (I : Set ℝ) : Set X := {x | x 0 ∈ I}

/-- a homogeneous clock tau(t). -/
def frwTau (τ : ℝ → ℝ) : X → ℝ := fun x => τ (x 0)

/-- FRW data on an open time set I: a smooth and positive, tau smooth with tau' > 0. -/
structure FRWData (I : Set ℝ) (a τ : ℝ → ℝ) : Prop where
  hI : IsOpen I
  a_smooth : ContDiffOn ℝ ∞ a I
  a_pos : ∀ t ∈ I, 0 < a t
  tau_smooth : ContDiffOn ℝ ∞ τ I
  tau_rate : ∀ t ∈ I, 0 < deriv τ t

/-- the zero multiplier field. -/
def lam0 : X → ℝ := fun _ => 0

end FEQ1
end
