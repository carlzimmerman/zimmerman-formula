# OPR4 frozen criteria: the planets row (spine row S12d), its missing proofs

Written and committed alone, before any proof of this lane. Information only: adopts nothing, moves no gate word.
kappa = 1/2, 5.41 and L* are FITTED. No footing enters (no number here depends on a0). The row's word belongs to the
spine's owner lane.

## Question

Row S12d says what action (A) implies for the Solar System beyond Newton. Its checklist (A22 in SPINE.md) has six
items. Which of the plain missing proofs (items 1, 2, 3, 6) can be closed in Lean, is `DRV1.coeff2_zero` repairable, and
what exactly does the postulate item (5, candidate P18M) still need?

## What was known before writing (not blind)

- HIL1 proves the gravity half and FEQ1 the clock, P and multiplier half of the first variation of (A) at P = 0, for a
  general smooth background. FEQ1's patch says so for item 1 and leaves open whether the row's equations follow.
- (A)'s Lean density has no ordinary matter. That is the missing term this lane adds.
- A second computer-algebra step sits behind the row and is not on the checklist: PNX1 expanded Einstein's equations on
  the post-Newtonian metric in sympy (its D3). This lane tries to prove the static part of it.
- The statements below were type-checked with their proofs left out, and the static curvature and trace-reversal
  formulas were checked once in sympy. No proof existed.

## Targets and what counts as done

| Target | Checklist | Done if |
|---|---|---|
| T1 | item 1 | T1.1 to T1.5 proved |
| T2 | item 1, the expansion step (static) | T2.1 to T2.4 proved |
| T3 | items 1 and 6 | T3.1 to T3.6 proved |
| T4 | item 2 | T4.1 to T4.3 proved |
| T5 | `coeff2_zero` | T5.1, T5.2 proved |
| T6 | item 3 | T6.1 to T6.4 proved |
| T7 | item 5 | one page, no proof, no adoption |

- **Done** means: the statement below, unchanged, proved in Lean with only propext, Classical.choice, Quot.sound; the
  lane compiled from source; no sorry, admit, axiom, native_decide.
- **Partly done** means some of a target's theorems are proved; the rest are named.
- **Failure** means a statement is false or not proved. A changed hypothesis is a departure and is listed, with the
  reason, in RESULT.md; the item then counts as settled only if the changed statement still covers the row's use.
- **Witnesses.** Each target gets a non-zero example of its hypotheses in Lean: T1 an expanding universe of dust that
  solves the equations and a fluid whose first variation is not zero; T2 a non-constant static field with matter;
  T3 a ball of constant density; T4 a field that is stationary and one that is not; T5 the row's own ansatz; T6 a
  quadratic potential with constant density.
- **Twins.** At least one altered statement per target, refused by Lean or proved false: T1 the matter term with the
  opposite sign; T2 the 00 equation without its gradient term; T3 gamma = 2; T4 one bracket with a coefficient changed;
  T5 the original hypothesis on the row's ansatz; T6 the cross term 4 replaced by 3.

## Limits fixed in advance

- P = 0 sector only (the screened Solar System, by P14). The sector that carries the law is not touched.
- The fluid's own equation of motion is not varied; its rest-mass current is prescribed.
- T3 covers the static metric only. The moving-source part (alpha1, alpha2) stays PNX1's sympy.
- Item 4 (literature values of zeta1, alpha3, the Nordtvedt and Mercury combinations) is not attempted.
- T7 states what P18M assumes, which checks are met, not met or undecided, and what single calculation or observation
  would decide it. Adoption is Carl's decision.

## Frozen definitions (`OPR4_Defs.lean`, sha256 5219135c49c49739c3ee31004ce3d332a3198af703cf822a8a09a2d4c7a6d6f6)

```lean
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
```

## Frozen statements

```lean
import OPR4_Defs

noncomputable section
namespace OPR4
open BHS1.A5 BHS1.A6 HIL1 FEQ1
open scoped ContDiff

variable {U : Set X} {Gf : Field} {tau lam : X → ℝ}

/-! ## T1: item 1 -/

/-- T1.1 the metric variation of the ordinary matter: -(1/2) int sqrt(-g) T_mn dG^mn. -/
theorem fluid_variation {e : ℝ → ℝ} {r0 : X → ℝ} {v : Fin 4 → X → ℝ} {dG : Field} {Kc : Set X}
    (hB : Background U Gf) (hV : Variation U dG Kc) (hf : FluidOK U Gf e r0 v) :
    HasDerivAt (dSfl e r0 v Gf dG)
      (∫ x, ∑ m, ∑ n, -(1 / 2) * HIL1.sq Gf x * Tfl e r0 v Gf m n x * dG m n x) 0

/-- T1.2 the field equations of (A) with its ordinary matter, P = 0 sector, all fields varied. -/
theorem field_equations_matter (Lam mu gam K : ℝ) (hK : K ≠ 0) {W F e : ℝ → ℝ} {dF0 : ℝ} {r0 : X → ℝ}
    {v : Fin 4 → X → ℝ} (hWc : Continuous W) (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0)
    (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hbg : MBg U Gf tau lam) (hf : FluidOK U Gf e r0 v) :
    (∀ (δ : BHS1.A7.Var) (Kc : Set X), MVar U δ Kc →
        HasDerivAt (dSA Lam mu gam K W F e Gf tau lam r0 v δ) 0 0) ↔
      ∀ x ∈ U, (∀ m n, EinG Gf Lam m n x + 4 * K * TmF mu gam K W F Gf tau lam m n x = 2 * K * Tfl e r0 v Gf m n x) ∧
        Etau mu K Gf tau x = 0 ∧ ∀ c, EP gam dF0 Gf tau lam c x = 0

/-- T1.3 the screened sector (P held at zero, not varied): the metric and clock equations only. -/
theorem field_equations_screened (Lam mu gam K : ℝ) (hK : K ≠ 0) {W F e : ℝ → ℝ} {dF0 : ℝ} {r0 : X → ℝ}
    {v : Fin 4 → X → ℝ} (hWc : Continuous W) (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0)
    (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hbg : MBg U Gf tau lam) (hf : FluidOK U Gf e r0 v) :
    (∀ (δ : BHS1.A7.Var) (Kc : Set X), MVar U δ Kc → (∀ c, δ.P c = 0) →
        HasDerivAt (dSA Lam mu gam K W F e Gf tau lam r0 v δ) 0 0) ↔
      ∀ x ∈ U, (∀ m n, EinG Gf Lam m n x + 4 * K * TmF mu gam K W F Gf tau lam m n x = 2 * K * Tfl e r0 v Gf m n x) ∧
        Etau mu K Gf tau x = 0

/-- T1.4 a clock with Q = 1 on U is in free fall: its acceleration vanishes. -/
theorem A_zero_of_Q_one (hbg : MBg U Gf tau lam) (hQ : ∀ x ∈ U, Qc Gf tau x = 1) {x : X} (hx : x ∈ U) (m : Fin 4) :
    (bj Gf tau lam x).A m = 0

/-- T1.5 S-fall: with the clock in free fall (Q = 1) and no multiplier, (A) is stationary under every admissible
variation of all its fields iff the metric solves Einstein's equations with the ordinary matter as only source. -/
theorem screened_is_einstein (Lam mu gam K : ℝ) (hK : K ≠ 0) {W F e : ℝ → ℝ} {dF0 : ℝ} {r0 : X → ℝ}
    {v : Fin 4 → X → ℝ} (hWc : Continuous W) (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0)
    (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hbg : MBg U Gf tau lam0) (hf : FluidOK U Gf e r0 v)
    (hQ : ∀ x ∈ U, Qc Gf tau x = 1) :
    (∀ (δ : BHS1.A7.Var) (Kc : Set X), MVar U δ Kc →
        HasDerivAt (dSA Lam mu gam K W F e Gf tau lam0 r0 v δ) 0 0) ↔
      ∀ x ∈ U, ∀ m n, EinG Gf Lam m n x = 2 * K * Tfl e r0 v Gf m n x

/-! ## T2: exact static equations (the step PNX1 D3 did in sympy) -/

/-- T2.1 the Ricci tensor of the static metric. -/
theorem ricci_static {n z : X → ℝ} (hs : StaticOK U n z) {x : X} (hx : x ∈ U) :
    RicG (stG n z) 0 0 x = Real.exp (2 * n x - 2 * z x) * (lap n x + dot n (fun y => n y + z y) x) ∧
    (∀ i : Fin 3, RicG (stG n z) 0 i.succ x = 0 ∧ RicG (stG n z) i.succ 0 x = 0) ∧
    ∀ i j : Fin 3, RicG (stG n z) i.succ j.succ x =
      -(pd i.succ (fun y => pd j.succ n y) x + pd i.succ (fun y => pd j.succ z y) x)
        - pd i.succ n x * pd j.succ n x + pd i.succ z x * pd j.succ z x
        + pd i.succ n x * pd j.succ z x + pd i.succ z x * pd j.succ n x
        - (if i = j then lap z x + dot z z x + dot n z x else 0)

/-- T2.2 the held clock on a static field: admissible, Q = e^(-n), and its own equation holds. -/
theorem held_clock {n z : X → ℝ} (hs : StaticOK U n z) (mu K : ℝ) :
    MBg U (stG n z) tauH lam0 ∧ ∀ x ∈ U, Qc (stG n z) tauH x = Real.exp (-n x) ∧
      Etau mu K (stG n z) tauH x = 0

/-- T2.3 the metric equation of (A) with the held clock and a fluid at rest, Lam = 0, is E00 = 0 and Eij = 0. -/
theorem static_held_iff {n z r0 : X → ℝ} {e W F : ℝ → ℝ} (hs : StaticOK U n z) (mu gam K : ℝ) (hK : K ≠ 0)
    (hW0 : W 0 = 0) (hF0 : F 0 = 0) (hf : FluidOK U (stG n z) e r0 vrest) {x : X} (hx : x ∈ U) :
    (∀ a b, EinG (stG n z) 0 a b x + 4 * K * TmF mu gam K W F (stG n z) tauH lam0 a b x =
        2 * K * Tfl e r0 vrest (stG n z) a b x) ↔
      E00 K mu n z (rhoF e r0 vrest (stG n z)) (prF e r0 vrest (stG n z)) x = 0 ∧
        ∀ i j, Eij K mu n z (rhoF e r0 vrest (stG n z)) (prF e r0 vrest (stG n z)) i j x = 0

/-- T2.4 Einstein's equations (S-fall, T1.5) for a fluid at rest, Lam = 0: the same with mu = 0. -/
theorem static_fall_iff {n z r0 : X → ℝ} {e : ℝ → ℝ} (hs : StaticOK U n z) (K : ℝ)
    (hf : FluidOK U (stG n z) e r0 vrest) {x : X} (hx : x ∈ U) :
    (∀ a b, EinG (stG n z) 0 a b x = 2 * K * Tfl e r0 vrest (stG n z) a b x) ↔
      E00 K 0 n z (rhoF e r0 vrest (stG n z)) (prF e r0 vrest (stG n z)) x = 0 ∧
        ∀ i j, Eij K 0 n z (rhoF e r0 vrest (stG n z)) (prF e r0 vrest (stG n z)) i j x = 0

/-! ## T3: the post-Newtonian orders, held clock included (item 6) -/

/-- smooth static potentials on U. -/
def Pot (U : Set X) (f : X → ℝ) : Prop := ContDiffOn ℝ ∞ f U

/-- T3.1 E00 on the family holds to order eps^2 iff A1 = 0 and A2 = 0. -/
theorem pn_00 (K mu gam : ℝ) (hU : IsOpen U) {V N Z r Pi q : X → ℝ} (hV : Pot U V) (hN : Pot U N) (hZ : Pot U Z)
    {x : X} (hx : x ∈ U) :
    Filter.Tendsto (fun ε => E00 K mu (nE V N ε) (zE gam V Z ε) (rE r Pi ε) (pE q ε) x / ε ^ 2)
        (nhdsWithin 0 {0}ᶜ) (nhds 0) ↔ A1 K mu V r x = 0 ∧ A2 K mu gam V N r Pi q x = 0

/-- T3.2 the off-diagonal equation at first order: (gam - 1) d_i d_j U = 0, with or without the held clock. -/
theorem pn_ij (K mu gam : ℝ) (hU : IsOpen U) {V N Z r Pi q : X → ℝ} (hV : Pot U V) (hN : Pot U N) (hZ : Pot U Z)
    {x : X} (hx : x ∈ U) {i j : Fin 3} (hij : i ≠ j) :
    Filter.Tendsto (fun ε => Eij K mu (nE V N ε) (zE gam V Z ε) (rE r Pi ε) (pE q ε) i j x / ε)
        (nhdsWithin 0 {0}ᶜ) (nhds 0) ↔ (gam - 1) * pd i.succ (fun y => pd j.succ V y) x = 0

/-- T3.3 on the PPN form with K = 4 pi and mu = 0, A2 is the combination of PNX1's sympy coefficients. -/
theorem A2_is_pnx1 (gam beta k2 k3 k4 : ℝ) (hU : IsOpen U) {V r Pi q P2 P3 P4 : X → ℝ} (hV : Pot U V)
    (h2 : Pot U P2) (h3 : Pot U P3) (h4 : Pot U P4) {x : X} (hx : x ∈ U) (hP : lap V x = -(4 * Real.pi * r x))
    (e2 : lap P2 x = -(4 * Real.pi * (r x * V x))) (e3 : lap P3 x = -(4 * Real.pi * (r x * Pi x)))
    (e4 : lap P4 x = -(4 * Real.pi * q x)) :
    A2 (4 * Real.pi) 0 gam V (Nppn beta k2 k3 k4 V P2 P3 P4) r Pi q x =
      PNX1.eqGrad gam beta * dot V V x + PNX1.eqRU gam beta k2 * (r x * V x) + PNX1.eqRPi k3 * (r x * Pi x) +
        PNX1.eqP k4 * q x

/-- T3.4 general source, held clock: with lap U_N = -K r and the superpotential lap Y = 2 U_N, the potential
U_N - mu^2 Y/2 solves the held equation up to -(mu^4/2) Y. -/
theorem held_superpotential (K mu : ℝ) (hU : IsOpen U) {UN Y r : X → ℝ} (h1 : Pot U UN) (h2 : Pot U Y) {x : X}
    (hx : x ∈ U) (e1 : lap UN x = -(K * r x)) (e2 : lap Y x = 2 * UN x) :
    A1 K mu (fun y => UN y - mu ^ 2 / 2 * Y y) r x = -(mu ^ 4 / 2) * Y x

/-- T3.5 point mass: U = M cos(mu r)/r is within (5/96) M mu^4 r^3 of M/r - (mu^2/2) M r for mu r <= 1. -/
theorem held_point_expansion {M mu r : ℝ} (hM : 0 ≤ M) (hr : 0 < r) (h1 : |mu * r| ≤ 1) :
    |M * Real.cos (mu * r) / r - (M / r - mu ^ 2 / 2 * (M * r))| ≤ 5 / 96 * M * mu ^ 4 * r ^ 3

/-- T3.6 it is not of PPN form: no static exterior a/r + b/r^2 equals it. -/
theorem held_not_ppn {M mu : ℝ} (hM : M ≠ 0) (hmu : 0 < mu) :
    ¬ ∃ a b : ℝ, ∀ r : ℝ, 0 < r → M * Real.cos (mu * r) / r = a / r + b / r ^ 2

/-! ## T4: item 2 -/

/-- T4.1 first variation of int L(r, psi, psi') dr for L nonlinear in psi and psi'. -/
theorem radial_first_variation {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {L : ℝ × E × E → ℝ}
    (hL : ContDiff ℝ 1 L) {a b : ℝ} (hab : a ≤ b) {V : Set ℝ} (hV : IsOpen V) (hI : Set.Icc a b ⊆ V) {y η : ℝ → E}
    (hy : ContDiffOn ℝ 1 y V) (hη : ContDiff ℝ 1 η) :
    HasDerivAt (fun ε : ℝ => actR L a b (fun r => y r + ε • η r))
      (∫ r in a..b, (Lpsi L y (η r) r + Lpr L y (deriv η r) r)) 0

/-- T4.2 stationary iff the Euler-Lagrange equation holds in every direction at every interior point. -/
theorem radial_stationary_iff {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {L : ℝ × E × E → ℝ}
    (hL : ContDiff ℝ 2 L) {a b : ℝ} (hab : a < b) {V : Set ℝ} (hV : IsOpen V) (hI : Set.Icc a b ⊆ V) {y : ℝ → E}
    (hy : ContDiffOn ℝ 2 y V) :
    RStat L a b y ↔ ∀ r ∈ Set.Ioo a b, ∀ v : E, Lpsi L y v r - deriv (Lpr L y v) r = 0

/-- T4.3 KM3's radial action is stationary iff the row's two brackets vanish. -/
theorem km3_stationary_iff (alpha : ℝ) {a b : ℝ} (hab : a < b) {V : Set ℝ} (hV : IsOpen V)
    (hI : Set.Icc a b ⊆ V) {n z : ℝ → ℝ} (hn : ContDiffOn ℝ 2 n V) (hz : ContDiffOn ℝ 2 z V) :
    RStat (L1pair alpha) a b (fun r => (n r, z r)) ↔
      ∀ r ∈ Set.Ioo a b,
        DRV1.Bn alpha r (deriv n r) (deriv (deriv n) r) (deriv z r) (deriv (deriv z) r) = 0 ∧
        DRV1.Bz alpha r (deriv n r) (deriv (deriv n) r) (deriv z r) (deriv (deriv z) r) = 0

/-! ## T5: item 5 of the lane (coeff2_zero repaired) -/

/-- T5.1 if the field equation holds to order e^2, its e^2 coefficient vanishes, and conversely. -/
theorem coeff2_zero_iff (C2 C3 C4 : ℝ) (u : ℝ → ℝ) (hu : Continuous u) (hu0 : u 0 = 0) :
    Filter.Tendsto (fun e => Real.exp (u e) * (e ^ 2 * C2 + e ^ 3 * C3 + e ^ 4 * C4) / e ^ 2)
      (nhdsWithin 0 {0}ᶜ) (nhds 0) ↔ C2 = 0

/-- T5.2 KM3's ansatz solves both derived equations to order e^2 iff b = 0 and d = (alpha - 2)/8 (at gamma = 1). -/
theorem ansatz_order2_iff (alpha b d m r : ℝ) (ha : alpha ≠ 2) (hm : m ≠ 0) (hr : r ≠ 0) (u : ℝ → ℝ)
    (hu : Continuous u) (hu0 : u 0 = 0) :
    (Filter.Tendsto (fun e => Real.exp (u e) * DRV1.Bn alpha r (DRV1.aN1 e m r b) (DRV1.aN2 e m r b)
        (DRV1.aZ1 e m r 1 d) (DRV1.aZ2 e m r 1 d) / e ^ 2) (nhdsWithin 0 {0}ᶜ) (nhds 0) ∧
      Filter.Tendsto (fun e => Real.exp (u e) * DRV1.Bz alpha r (DRV1.aN1 e m r b) (DRV1.aN2 e m r b)
        (DRV1.aZ1 e m r 1 d) (DRV1.aZ2 e m r 1 d) / e ^ 2) (nhdsWithin 0 {0}ᶜ) (nhds 0)) ↔
      b = 0 ∧ d = (alpha - 2) / 8

/-! ## T6: item 3 -/

section quad
open ELV1.D3
variable {O : Set (Fin 3 → ℝ)} {rho n z : (Fin 3 → ℝ) → ℝ}

/-- T6.1 KM3's density is its first-order form minus a divergence. -/
theorem dens3_ibp (alpha : ℝ) (hn : ContDiff ℝ 2 n) (hz : ContDiff ℝ 2 z) (x : Fin 3 → ℝ) :
    dens3 alpha n z x = dens3F alpha n z x - divV (fun i y => 4 * Real.exp (n y + z y) * pdi z i y) x

/-- T6.2 the quadratic part of the first-order form (no lower order). -/
theorem dens3_quadratic (alpha : ℝ) (hn : ContDiff ℝ 1 n) (hz : ContDiff ℝ 1 z) (x : Fin 3 → ℝ) :
    Filter.Tendsto (fun s : ℝ => dens3F alpha (fun y => s * n y) (fun y => s * z y) x / s ^ 2)
      (nhdsWithin 0 {0}ᶜ) (nhds (quad3 0 alpha rho n z x))

/-- T6.3 the quadratic action is stationary under all test variations iff the two linear field equations hold. -/
theorem quad3_stationary_iff (G alpha : ℝ) (hO : IsOpen O) (hrho : ContinuousOn rho O) (hn : ContDiff ℝ 2 n)
    (hz : ContDiff ℝ 2 z) :
    (∀ a b, IsTestU O a → IsTestU O b → HasDerivAt (dS3 G alpha rho n z a b) 0 0) ↔
      ∀ x ∈ O, 4 * divV (fun i => pdi z i) x + 2 * alpha * divV (fun i => pdi n i) x + 16 * Real.pi * G * rho x = 0 ∧
        4 * divV (fun i => pdi n i) x + 4 * divV (fun i => pdi z i) x = 0

/-- T6.4 on plane waves n = A cos(k.x), z = -B cos(k.x), rho = R cos(k.x) these are the row's ppnH = ppnT = 0. -/
theorem quad3_plane_wave (G alpha A B R : ℝ) (k : Fin 3 → ℝ) (κ : ℝ) (hκ : κ ^ 2 = ∑ i, k i ^ 2) :
    (∀ a b, IsTestU Set.univ a → IsTestU Set.univ b →
        HasDerivAt (dS3 G alpha (fun x => R * Real.cos (∑ i, k i * x i)) (fun x => A * Real.cos (∑ i, k i * x i))
          (fun x => -B * Real.cos (∑ i, k i * x i)) a b) 0 0) ↔
      DRV1.ppnH G κ alpha R A B = 0 ∧ DRV1.ppnT κ A B = 0

end quad

end OPR4
end
```
