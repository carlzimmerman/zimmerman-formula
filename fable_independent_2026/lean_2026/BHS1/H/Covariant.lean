import Mathlib

/-!
# BHS1.Covariant — addendum A5: the full 4-D field equations of action (A) on the Painleve-Gullstrand SdS chart

One chart x = (T, r, theta, phi) : Fin 4 -> R. Metric ds^2 = -(1 - v^2) dT^2 + 2 v dT dr + dr^2 + r^2 dOmega^2 for a
general function v (C^2 on an open set U of radii), then v = s sqrt(2M/r + Lam r^2/3) (Schwarzschild-de Sitter,
s = +-1). Partial derivatives are Mathlib `deriv` along coordinate lines; the inverse metric is written out and proved
to be the inverse (`inverse`); Christoffel symbols `Gam`, Ricci `Ric`, scalar `Rs` and `Ein` = G + Lam g are built from
them by their textbook formulas. The tables `gcf ... Ecf` are sympy's closed forms (K0 prints and differences both);
each is PROVED equal to the first-principles object (`Gam_cf`, `pd_Gam1`, `Ric_cf`, `Ein_cf`).

Clock T = x 0: `Q_one` (Q = 1 identically), `Acc_zero` (free fall). P = 0, lambda = 0. The covariant equations of (A)
on configurations with P = 0, lambda = 0 (`Eg`, `ET`, `EP`, `Elam`) vanish at every point of the chart domain
(`stealth_covariant`) for every s = +-1, M, Lam, mu, gam, K != 0 and every W, F with W 0 = 0, F 0 = 0, W' 0 = 0.
The one named premise `CovariantELForm`: these are (A)'s Euler-Lagrange equations at P = 0, lambda = 0 (Hilbert's
variation plus the algebraic matter variations, sympy-derived; no symmetry reduction, no Palais).
-/

namespace BHS1H.A5

open Real

noncomputable section

/-- chart points (T, r, theta, phi). -/
abbrev X := Fin 4 → ℝ

/-- partial derivative along the i-th coordinate line. -/
def pd (i : Fin 4) (F : X → ℝ) (x : X) : ℝ := deriv (fun t => F (Function.update x i t)) (x i)

lemma pd0 (φ : ℝ → ℝ → ℝ) (x : X) : pd 0 (fun y => φ (y 1) (y 2)) x = 0 := by unfold pd; simp
lemma pd3 (φ : ℝ → ℝ → ℝ) (x : X) : pd 3 (fun y => φ (y 1) (y 2)) x = 0 := by unfold pd; simp
lemma pd1 (φ : ℝ → ℝ → ℝ) (x : X) :
    pd 1 (fun y => φ (y 1) (y 2)) x = deriv (fun t => φ t (x 2)) (x 1) := by unfold pd; simp
lemma pd2 (φ : ℝ → ℝ → ℝ) (x : X) :
    pd 2 (fun y => φ (y 1) (y 2)) x = deriv (fun t => φ (x 1) t) (x 2) := by unfold pd; simp
lemma pd_const (c : ℝ) (i : Fin 4) (x : X) : pd i (fun _ => c) x = 0 := by unfold pd; simp

/-- locality: functions equal on an open set have equal partial derivatives there. -/
lemma pd_congr {D : Set X} (hD : IsOpen D) {F G : X → ℝ} (h : ∀ y ∈ D, F y = G y) {x : X} (hx : x ∈ D)
    (i : Fin 4) : pd i F x = pd i G x := by
  unfold pd
  apply Filter.EventuallyEq.deriv_eq
  have hc : Continuous (fun t : ℝ => Function.update x i t) := continuous_const.update i continuous_id
  have hm : (fun t : ℝ => Function.update x i t) ⁻¹' D ∈ nhds (x i) := by
    apply hc.continuousAt.preimage_mem_nhds
    rw [Function.update_eq_self]; exact hD.mem_nhds hx
  filter_upwards [hm] with t ht
  exact h _ ht

macro "hd_step" : tactic => `(tactic| first
  | exact hasDerivAt_const _ _
  | exact hasDerivAt_id' _
  | (apply HasDerivAt.sin) | (apply HasDerivAt.cos)
  | (apply HasDerivAt.pow) | (apply HasDerivAt.inv)
  | (apply HasDerivAt.sqrt) | (apply HasDerivAt.neg)
  | (apply HasDerivAt.add) | (apply HasDerivAt.sub)
  | (apply HasDerivAt.mul) | (apply HasDerivAt.div))

/-- close `deriv f x = e` for explicit f built from + - * / ^ inv sqrt sin cos and hypotheses. -/
macro "fs_close" : tactic => `(tactic| first | ring1 | (field_simp; done) | (field_simp; ring1))

macro "hd_close" : tactic => `(tactic| (
  apply HasDerivAt.deriv
  apply HasDerivAt.congr_deriv
  repeat' (first | hd_step | assumption | (norm_num; done))
  try simp only [npowRec]
  all_goals fs_close))

/-! ## Chart tables (sympy closed forms, transcribed; each is proved equal to the first-principles object) -/

def gcf (v v1 v2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![(((1:ℝ) + v r) * ((-1:ℝ) + v r)), v r, (0:ℝ), (0:ℝ)], ![v r, (1:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (r ^ 2), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((Real.sin θ ^ 2) * (r ^ 2))]]
def gicf (v v1 v2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![(-1:ℝ), v r, (0:ℝ), (0:ℝ)], ![v r, ((-1:ℝ) * ((1:ℝ) + v r) * ((-1:ℝ) + v r)), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((r ^ 2)⁻¹), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (((Real.sin θ ^ 2)⁻¹) * ((r ^ 2)⁻¹))]]
def dgr (v v1 v2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![((2:ℝ) * v r * v1 r), v1 r, (0:ℝ), (0:ℝ)], ![v1 r, (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((2:ℝ) * r), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((2:ℝ) * r * (Real.sin θ ^ 2))]]
def dgt (v v1 v2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((2:ℝ) * Real.cos θ * Real.sin θ * (r ^ 2))]]
def Gcf (v v1 v2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → Fin 4 → ℝ := ![![![((-1:ℝ) * v1 r * (v r ^ 2)), ((-1:ℝ) * v r * v1 r), (0:ℝ), (0:ℝ)], ![((-1:ℝ) * v r * v1 r), ((-1:ℝ) * v1 r), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((-1:ℝ) * r * v r), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * r * v r * (Real.sin θ ^ 2))]], ![![(v r * v1 r * ((1:ℝ) + v r) * ((-1:ℝ) + v r)), (v1 r * (v r ^ 2)), (0:ℝ), (0:ℝ)], ![(v1 r * (v r ^ 2)), (v r * v1 r), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (r * ((1:ℝ) + v r) * ((-1:ℝ) + v r)), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (r * (Real.sin θ ^ 2) * ((1:ℝ) + v r) * ((-1:ℝ) + v r))]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((r)⁻¹), (0:ℝ)], ![(0:ℝ), ((r)⁻¹), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * Real.cos θ * Real.sin θ)]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((r)⁻¹)], ![(0:ℝ), (0:ℝ), (0:ℝ), (Real.cos θ * ((Real.sin θ)⁻¹))], ![(0:ℝ), ((r)⁻¹), (Real.cos θ * ((Real.sin θ)⁻¹)), (0:ℝ)]]]
def dGr (v v1 v2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → Fin 4 → ℝ := ![![![((-1:ℝ) * v r * (((2:ℝ) * (v1 r ^ 2)) + (v r * v2 r))), (((-1:ℝ) * (v1 r ^ 2)) + ((-1:ℝ) * v r * v2 r)), (0:ℝ), (0:ℝ)], ![(((-1:ℝ) * (v1 r ^ 2)) + ((-1:ℝ) * v r * v2 r)), ((-1:ℝ) * v2 r), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (((-1:ℝ) * v r) + ((-1:ℝ) * r * v1 r)), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * (Real.sin θ ^ 2) * (v r + (r * v1 r)))]], ![![(((-1:ℝ) * (v1 r ^ 2)) + (v2 r * (v r ^ 3)) + ((-1:ℝ) * v r * v2 r) + ((3:ℝ) * (v r ^ 2) * (v1 r ^ 2))), (v r * (((2:ℝ) * (v1 r ^ 2)) + (v r * v2 r))), (0:ℝ), (0:ℝ)], ![(v r * (((2:ℝ) * (v1 r ^ 2)) + (v r * v2 r))), ((v1 r ^ 2) + (v r * v2 r)), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((-1:ℝ) + (v r ^ 2) + ((2:ℝ) * r * v r * v1 r)), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((Real.sin θ ^ 2) * ((-1:ℝ) + (v r ^ 2) + ((2:ℝ) * r * v r * v1 r)))]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((-1:ℝ) * ((r ^ 2)⁻¹)), (0:ℝ)], ![(0:ℝ), ((-1:ℝ) * ((r ^ 2)⁻¹)), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * ((r ^ 2)⁻¹))], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), ((-1:ℝ) * ((r ^ 2)⁻¹)), (0:ℝ), (0:ℝ)]]]
def dGt (v v1 v2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → Fin 4 → ℝ := ![![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-2:ℝ) * Real.cos θ * Real.sin θ * r * v r)]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((2:ℝ) * Real.cos θ * Real.sin θ * r * ((1:ℝ) + v r) * ((-1:ℝ) + v r))]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * (Real.cos θ + Real.sin θ) * (Real.cos θ + ((-1:ℝ) * Real.sin θ)))]], ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * ((Real.sin θ ^ 2)⁻¹) * ((Real.cos θ ^ 2) + (Real.sin θ ^ 2)))], ![(0:ℝ), (0:ℝ), ((-1:ℝ) * ((Real.sin θ ^ 2)⁻¹) * ((Real.cos θ ^ 2) + (Real.sin θ ^ 2))), (0:ℝ)]]]
def Riccf (v v1 v2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![(((r)⁻¹) * ((1:ℝ) + v r) * ((-1:ℝ) + v r) * ((r * (v1 r ^ 2)) + ((2:ℝ) * v r * v1 r) + (r * v r * v2 r))), (v r * ((r)⁻¹) * ((r * (v1 r ^ 2)) + ((2:ℝ) * v r * v1 r) + (r * v r * v2 r))), (0:ℝ), (0:ℝ)], ![(v r * ((r)⁻¹) * ((r * (v1 r ^ 2)) + ((2:ℝ) * v r * v1 r) + (r * v r * v2 r))), (((r)⁻¹) * ((r * (v1 r ^ 2)) + ((2:ℝ) * v r * v1 r) + (r * v r * v2 r))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (v r * (v r + ((2:ℝ) * r * v1 r))), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (v r * (Real.sin θ ^ 2) * (v r + ((2:ℝ) * r * v1 r)))]]
def Rscf (v v1 v2 : ℝ → ℝ) (r θ : ℝ) : ℝ := ((2:ℝ) * ((r ^ 2)⁻¹) * ((v r ^ 2) + ((r ^ 2) * (v1 r ^ 2)) + (v r * v2 r * (r ^ 2)) + ((4:ℝ) * r * v r * v1 r)))
def Ecf (v v1 v2 : ℝ → ℝ) (Lam r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![(((r ^ 2)⁻¹) * ((1:ℝ) + v r) * ((-1:ℝ) + v r) * (((-1:ℝ) * (v r ^ 2)) + (Lam * (r ^ 2)) + ((-2:ℝ) * r * v r * v1 r))), (v r * ((r ^ 2)⁻¹) * (((-1:ℝ) * (v r ^ 2)) + (Lam * (r ^ 2)) + ((-2:ℝ) * r * v r * v1 r))), (0:ℝ), (0:ℝ)], ![(v r * ((r ^ 2)⁻¹) * (((-1:ℝ) * (v r ^ 2)) + (Lam * (r ^ 2)) + ((-2:ℝ) * r * v r * v1 r))), (((r ^ 2)⁻¹) * (((-1:ℝ) * (v r ^ 2)) + (Lam * (r ^ 2)) + ((-2:ℝ) * r * v r * v1 r))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((-1:ℝ) * r * ((r * (v1 r ^ 2)) + ((-1:ℝ) * Lam * r) + ((2:ℝ) * v r * v1 r) + (r * v r * v2 r))), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * r * (Real.sin θ ^ 2) * ((r * (v1 r ^ 2)) + ((-1:ℝ) * Lam * r) + ((2:ℝ) * v r * v1 r) + (r * v r * v2 r)))]]

/-! ## Geometry from first principles on the chart -/

/-- metric components g_ab(x). -/
def g (v : ℝ → ℝ) (a b : Fin 4) (x : X) : ℝ := gcf v v v (x 1) (x 2) a b
/-- the inverse metric g^ab(x), written out (`inverse` proves it). -/
def gi (v : ℝ → ℝ) (a b : Fin 4) (x : X) : ℝ := gicf v v v (x 1) (x 2) a b
/-- Christoffel symbols Gam^a_bc = g^ad (d_b g_dc + d_c g_db - d_d g_bc)/2. -/
def Gam (v : ℝ → ℝ) (a b c : Fin 4) (x : X) : ℝ :=
  ∑ d, gi v a d x * (pd b (g v d c) x + pd c (g v d b) x - pd d (g v b c) x) / 2
/-- Ricci tensor R_bc = d_a Gam^a_bc - d_c Gam^a_ba + Gam^a_ae Gam^e_bc - Gam^a_ce Gam^e_ba. -/
def Ric (v : ℝ → ℝ) (b c : Fin 4) (x : X) : ℝ :=
  (∑ a, (pd a (Gam v a b c) x - pd c (Gam v a b a) x)) +
    ∑ a, ∑ e, (Gam v a a e x * Gam v e b c x - Gam v a c e x * Gam v e b a x)
/-- Ricci scalar. -/
def Rs (v : ℝ → ℝ) (x : X) : ℝ := ∑ b, ∑ c, gi v b c x * Ric v b c x
/-- G_bc + Lam g_bc. -/
def Ein (v : ℝ → ℝ) (Lam : ℝ) (b c : Fin 4) (x : X) : ℝ :=
  Ric v b c x - Rs v x * g v b c x / 2 + Lam * g v b c x

/-- chart domain: radius in U, sin theta != 0. -/
def D (U : Set ℝ) : Set X := {y | y 1 ∈ U ∧ Real.sin (y 2) ≠ 0}

lemma isOpen_D {U : Set ℝ} (hU : IsOpen U) : IsOpen (D U) :=
  (hU.preimage (continuous_apply 1)).inter
    (isOpen_ne_fun (Real.continuous_sin.comp (continuous_apply 2)) continuous_const)

theorem inverse (v : ℝ → ℝ) (x : X) (hr : x 1 ≠ 0) (hs : Real.sin (x 2) ≠ 0) (a c : Fin 4) :
    ∑ b, g v a b x * gi v b c x = if a = c then 1 else 0 := by
  fin_cases a <;> fin_cases c <;>
    simp [Fin.sum_univ_four, g, gi, gcf, gicf, Matrix.cons_val] <;> field_simp <;> ring

theorem gsym (v : ℝ → ℝ) (x : X) (a b : Fin 4) : g v a b x = g v b a x := by
  fin_cases a <;> fin_cases b <;> simp [g, gcf, Matrix.cons_val]

lemma g_eq (v : ℝ → ℝ) (a b : Fin 4) : g v a b = fun y => (fun r θ => gcf v v v r θ a b) (y 1) (y 2) := rfl

lemma pd_g0 (v : ℝ → ℝ) (x : X) (a b : Fin 4) : pd 0 (g v a b) x = 0 := pd0 (fun r θ => gcf v v v r θ a b) x
lemma pd_g3 (v : ℝ → ℝ) (x : X) (a b : Fin 4) : pd 3 (g v a b) x = 0 := pd3 (fun r θ => gcf v v v r θ a b) x
lemma pd_g1 {v v1 : ℝ → ℝ} {x : X} (hv : HasDerivAt v (v1 (x 1)) (x 1)) (v2 : ℝ → ℝ) (a b : Fin 4) :
    pd 1 (g v a b) x = dgr v v1 v2 (x 1) (x 2) a b := by
  refine (pd1 (fun r θ => gcf v v v r θ a b) x).trans ?_
  fin_cases a <;> fin_cases b <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, gcf, dgr, Matrix.cons_val] <;>
    first | (simp; done) | hd_close
lemma pd_g2 (v v1 v2 : ℝ → ℝ) (x : X) (a b : Fin 4) : pd 2 (g v a b) x = dgt v v1 v2 (x 1) (x 2) a b := by
  refine (pd2 (fun r θ => gcf v v v r θ a b) x).trans ?_
  fin_cases a <;> fin_cases b <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, gcf, dgt, Matrix.cons_val] <;>
    first | (simp; done) | hd_close

theorem Gam_cf {v v1 : ℝ → ℝ} {y : X} (hv : HasDerivAt v (v1 (y 1)) (y 1)) (hr : y 1 ≠ 0)
    (hs : Real.sin (y 2) ≠ 0) (v2 : ℝ → ℝ) (a b c : Fin 4) : Gam v a b c y = Gcf v v1 v2 (y 1) (y 2) a b c := by
  fin_cases a <;> fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, Gam, Fin.sum_univ_four, pd_g0, pd_g3, pd_g1 hv v2,
      pd_g2 v v1 v2, gi, gicf, dgr, dgt, Gcf, Matrix.cons_val] <;>
    fs_close

/-! ## Derivatives of the Christoffel symbols and the Ricci tensor (general v, C^2 on an open U) -/

section general
variable {v v1 v2 : ℝ → ℝ} {U : Set ℝ}

lemma Gam_eq_on (hU0 : ∀ r ∈ U, r ≠ 0) (hv : ∀ r ∈ U, HasDerivAt v (v1 r) r) (a b c : Fin 4) :
    ∀ y ∈ D U, Gam v a b c y = (fun r θ => Gcf v v1 v2 r θ a b c) (y 1) (y 2) :=
  fun y hy => Gam_cf (hv _ hy.1) (hU0 _ hy.1) hy.2 v2 a b c

lemma pd_Gam0 (hU : IsOpen U) (hU0 : ∀ r ∈ U, r ≠ 0) (hv : ∀ r ∈ U, HasDerivAt v (v1 r) r) {x : X}
    (hx : x ∈ D U) (a b c : Fin 4) : pd 0 (Gam v a b c) x = 0 := by
  rw [pd_congr (isOpen_D hU) (Gam_eq_on (v2 := v1) hU0 hv a b c) hx]
  exact pd0 (fun r θ => Gcf v v1 v1 r θ a b c) x

lemma pd_Gam3 (hU : IsOpen U) (hU0 : ∀ r ∈ U, r ≠ 0) (hv : ∀ r ∈ U, HasDerivAt v (v1 r) r) {x : X}
    (hx : x ∈ D U) (a b c : Fin 4) : pd 3 (Gam v a b c) x = 0 := by
  rw [pd_congr (isOpen_D hU) (Gam_eq_on (v2 := v1) hU0 hv a b c) hx]
  exact pd3 (fun r θ => Gcf v v1 v1 r θ a b c) x

lemma pd_Gam1 (hU : IsOpen U) (hU0 : ∀ r ∈ U, r ≠ 0) (hv : ∀ r ∈ U, HasDerivAt v (v1 r) r)
    (hv1 : ∀ r ∈ U, HasDerivAt v1 (v2 r) r) {x : X} (hx : x ∈ D U) (a b c : Fin 4) :
    pd 1 (Gam v a b c) x = dGr v v1 v2 (x 1) (x 2) a b c := by
  rw [pd_congr (isOpen_D hU) (Gam_eq_on (v2 := v2) hU0 hv a b c) hx]
  refine (pd1 (fun r θ => Gcf v v1 v2 r θ a b c) x).trans ?_
  have h1 := hv _ hx.1
  have h2 := hv1 _ hx.1
  have h3 := hU0 _ hx.1
  have h4 := hx.2
  fin_cases a <;> fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, Gcf, dGr, Matrix.cons_val] <;>
    first | (simp; done) | hd_close

lemma pd_Gam2 (hU : IsOpen U) (hU0 : ∀ r ∈ U, r ≠ 0) (hv : ∀ r ∈ U, HasDerivAt v (v1 r) r) {x : X}
    (hx : x ∈ D U) (a b c : Fin 4) : pd 2 (Gam v a b c) x = dGt v v1 v2 (x 1) (x 2) a b c := by
  rw [pd_congr (isOpen_D hU) (Gam_eq_on (v2 := v2) hU0 hv a b c) hx]
  refine (pd2 (fun r θ => Gcf v v1 v2 r θ a b c) x).trans ?_
  have h3 := hU0 _ hx.1
  have h4 := hx.2
  fin_cases a <;> fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, Gcf, dGt, Matrix.cons_val] <;>
    first | (simp; done) | hd_close

theorem Ric_cf (hU : IsOpen U) (hU0 : ∀ r ∈ U, r ≠ 0) (hv : ∀ r ∈ U, HasDerivAt v (v1 r) r)
    (hv1 : ∀ r ∈ U, HasDerivAt v1 (v2 r) r) {x : X} (hx : x ∈ D U) (b c : Fin 4) :
    Ric v b c x = Riccf v v1 v2 (x 1) (x 2) b c := by
  have P0 := pd_Gam0 hU hU0 hv hx
  have P1 := pd_Gam1 hU hU0 hv hv1 hx
  have P2 := pd_Gam2 (v2 := v2) hU hU0 hv hx
  have P3 := pd_Gam3 hU hU0 hv hx
  have GC := Gam_cf (hv _ hx.1) (hU0 _ hx.1) hx.2 v2
  have h3 := hU0 _ hx.1
  have h4 := hx.2
  fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, Ric, Fin.sum_univ_four, P0, P1, P2, P3, GC, Gcf, dGr,
      dGt, Riccf, Matrix.cons_val] <;>
    fs_close

theorem Rs_cf (hU : IsOpen U) (hU0 : ∀ r ∈ U, r ≠ 0) (hv : ∀ r ∈ U, HasDerivAt v (v1 r) r)
    (hv1 : ∀ r ∈ U, HasDerivAt v1 (v2 r) r) {x : X} (hx : x ∈ D U) :
    Rs v x = Rscf v v1 v2 (x 1) (x 2) := by
  have RC := Ric_cf hU hU0 hv hv1 hx
  have h3 := hU0 _ hx.1
  have h4 := hx.2
  simp only [Rs, Fin.sum_univ_four, RC, gi, gicf, Riccf, Rscf, Matrix.cons_val]
  fs_close

theorem Ein_cf (hU : IsOpen U) (hU0 : ∀ r ∈ U, r ≠ 0) (hv : ∀ r ∈ U, HasDerivAt v (v1 r) r)
    (hv1 : ∀ r ∈ U, HasDerivAt v1 (v2 r) r) (Lam : ℝ) {x : X} (hx : x ∈ D U) (b c : Fin 4) :
    Ein v Lam b c x = Ecf v v1 v2 Lam (x 1) (x 2) b c := by
  have RC := Ric_cf hU hU0 hv hv1 hx
  have RS := Rs_cf hU hU0 hv hv1 hx
  have h3 := hU0 _ hx.1
  have h4 := hx.2
  fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, Ein, RC, RS, g, gcf, Riccf, Rscf, Ecf, Matrix.cons_val] <;>
    fs_close

end general

/-! ## Clock sector: T = x 0 -/

/-- the clock (khronon) field: the PG time coordinate. -/
def Tc (x : X) : ℝ := x 0

lemma pdT (i : Fin 4) (x : X) : pd i Tc x = if i = 0 then 1 else 0 := by
  unfold pd Tc
  fin_cases i <;> simp [Function.update_apply]

/-- Q = sqrt(-g^ab d_aT d_bT). -/
def Qc (v : ℝ → ℝ) (x : X) : ℝ := Real.sqrt (-(∑ a, ∑ b, gi v a b x * pd a Tc x * pd b Tc x))

/-- Q = 1 at every chart point (g^TT = -1). -/
theorem Q_one (v : ℝ → ℝ) (x : X) : Qc v x = 1 := by
  simp [Qc, Fin.sum_univ_four, pdT, gi, gicf, Matrix.cons_val]

/-- unit clock covector n_a = -d_aT/Q, vector n^a, acceleration A_m = n^a nabla_a n_m. -/
def nc (v : ℝ → ℝ) (m : Fin 4) (x : X) : ℝ := -pd m Tc x / Qc v x
def nup (v : ℝ → ℝ) (a : Fin 4) (x : X) : ℝ := ∑ b, gi v a b x * nc v b x
def Acc (v : ℝ → ℝ) (m : Fin 4) (x : X) : ℝ :=
  ∑ a, nup v a x * (pd a (nc v m) x - ∑ c, Gam v c a m x * nc v c x)

lemma nc_const (v : ℝ → ℝ) (m : Fin 4) : nc v m = fun _ => if m = 0 then -1 else 0 := by
  funext x; simp only [nc, Q_one, pdT]; split_ifs <;> simp

/-- the clock is in free fall: A_m = 0 on the chart domain (general v). -/
theorem Acc_zero {v v1 : ℝ → ℝ} {U : Set ℝ} (hU0 : ∀ r ∈ U, r ≠ 0) (hv : ∀ r ∈ U, HasDerivAt v (v1 r) r)
    {x : X} (hx : x ∈ D U) (m : Fin 4) : Acc v m x = 0 := by
  have GC := Gam_cf (hv _ hx.1) (hU0 _ hx.1) hx.2 v1
  have h3 := hU0 _ hx.1
  have h4 := hx.2
  fin_cases m <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, Acc, nup, nc_const, pd_const, Fin.sum_univ_four, GC, gi,
      gicf, Gcf, Matrix.cons_val] <;> simp <;> fs_close

/-! ## The covariant equations of (A) on configurations with P = 0, lambda = 0 -/

/-- sqrt(-g) on the chart (r^2 |sin theta|; any factor works below since the current vanishes). -/
def sdet (x : X) : ℝ := x 1 ^ 2 * |Real.sin (x 2)|
/-- P = 0 (covariant components) and the multiplier lambda = 0. -/
def Pv (_a : Fin 4) (_x : X) : ℝ := 0
def lam (_x : X) : ℝ := 0
/-- Pi = nabla.P - P.A. -/
def Pi (v : ℝ → ℝ) (x : X) : ℝ :=
  (∑ a, pd a (fun y => sdet y * ∑ b, gi v a b y * Pv b y) x) / sdet x - ∑ a, nup v a x * 0 - ∑ m, Pv m x * Acc v m x
/-- khronon current J^a = (Q - 1)/Q g^ab d_bT (from the mu_K term). -/
def Jc (v : ℝ → ℝ) (a : Fin 4) (x : X) : ℝ := (Qc v x - 1) / Qc v x * ∑ b, gi v a b x * pd b Tc x

/-- metric equation: (G + Lam g)/(4K) + d L_m / d g^bc - g_bc L_m / 2, L_m at P = 0. -/
def Eg (v : ℝ → ℝ) (Lam mu gam K : ℝ) (W F : ℝ → ℝ) (b c : Fin 4) (x : X) : ℝ :=
  Ein v Lam b c x / (4 * K) - mu ^ 2 * (Qc v x - 1) / (2 * K * Qc v x) * pd b Tc x * pd c Tc x -
    g v b c x / 2 * (mu ^ 2 * (Qc v x - 1) ^ 2 / (2 * K) - W 0 - gam * F (Pi v x))
/-- clock equation: d_a(sqrt(-g) J^a) (times mu^2/K). -/
def ET (v : ℝ → ℝ) (mu K : ℝ) (x : X) : ℝ := mu ^ 2 / K * ∑ a, pd a (fun y => sdet y * Jc v a y) x
/-- P equation: A_m + lambda n_m + gam (d_m F'(Pi) + F'(Pi) A_m) - K W'(0) e_m (from -gam F(Pi), Pi = nabla.P - P.A). -/
def EP (v : ℝ → ℝ) (gam K : ℝ) (dF dW : ℝ → ℝ) (e : Fin 4 → X → ℝ) (m : Fin 4) (x : X) : ℝ :=
  Acc v m x + lam x * nc v m x + gam * (pd m (fun y => dF (Pi v y)) x + dF (Pi v x) * Acc v m x) -
    K * dW 0 * e m x
/-- multiplier equation: n.P = 0. -/
def Elam (v : ℝ → ℝ) (x : X) : ℝ := ∑ a, nup v a x * Pv a x

lemma Pi_zero (v : ℝ → ℝ) (x : X) : Pi v x = 0 := by simp [Pi, Pv, pd_const]

lemma Jc_zero (v : ℝ → ℝ) (a : Fin 4) (x : X) : Jc v a x = 0 := by simp [Jc, Q_one]

/-! ## Schwarzschild-de Sitter on the Painleve-Gullstrand clock -/

def wS (M Lam r : ℝ) : ℝ := 2 * M / r + Lam * r ^ 2 / 3
def w1S (M Lam r : ℝ) : ℝ := -(2 * M / r ^ 2) + 2 * Lam * r / 3
def w2S (M Lam r : ℝ) : ℝ := 4 * M / r ^ 3 + 2 * Lam / 3
/-- f = 1 - 2M/r - Lam r^2/3 = 1 - v^2. -/
def fS (M Lam r : ℝ) : ℝ := 1 - 2 * M / r - Lam * r ^ 2 / 3
def vS (s M Lam : ℝ) (r : ℝ) : ℝ := s * Real.sqrt (wS M Lam r)
def v1S (s M Lam : ℝ) (r : ℝ) : ℝ := s * w1S M Lam r / (2 * Real.sqrt (wS M Lam r))
def v2S (s M Lam : ℝ) (r : ℝ) : ℝ := deriv (v1S s M Lam) r
/-- BHS1 A9: radii with r > 0 and f < 1 (no lower bound on f: the black-hole horizon f = 0 and the interior f < 0
are inside; A5-A8 used 0 < f < 1). -/
def US (M Lam : ℝ) : Set ℝ := {r | 0 < r ∧ fS M Lam r < 1}

section sds
variable {s M Lam : ℝ}

lemma fS_eq (r : ℝ) : fS M Lam r = 1 - wS M Lam r := by unfold fS wS; ring

lemma w_hasDeriv {r : ℝ} (hr : r ≠ 0) : HasDerivAt (wS M Lam) (w1S M Lam r) r := by
  unfold wS w1S
  apply HasDerivAt.congr_deriv
  · repeat' (first | hd_step | assumption | (norm_num; done))
  · field_simp; ring

lemma w1_hasDeriv {r : ℝ} (hr : r ≠ 0) : HasDerivAt (w1S M Lam) (w2S M Lam r) r := by
  have hr2 : r ^ 2 ≠ 0 := pow_ne_zero 2 hr
  unfold w1S w2S
  apply HasDerivAt.congr_deriv
  · repeat' (first | hd_step | assumption | (norm_num; done))
  · field_simp; ring

lemma isOpen_US : IsOpen (US M Lam) := by
  have hf : fS M Lam = fun t => 1 - wS M Lam t := funext fS_eq
  have hc : ContinuousOn (fS M Lam) (Set.Ioi 0) := fun r hr => by
    rw [hf]
    exact (continuousAt_const.sub (w_hasDeriv (M := M) (Lam := Lam) (ne_of_gt hr)).continuousAt).continuousWithinAt
  have := hc.isOpen_inter_preimage isOpen_Ioi (isOpen_Iio (a := (1:ℝ)))
  convert this using 1
  ext r
  simp only [US, Set.mem_setOf_eq, Set.mem_inter_iff, Set.mem_Ioi, Set.mem_preimage, Set.mem_Iio]

lemma US_ne {r : ℝ} (hr : r ∈ US M Lam) : r ≠ 0 := ne_of_gt hr.1
lemma US_w {r : ℝ} (hr : r ∈ US M Lam) : 0 < wS M Lam r := by
  have := hr.2; rw [fS_eq] at this; linarith

lemma v_hasDeriv {r : ℝ} (hr : r ∈ US M Lam) : HasDerivAt (vS s M Lam) (v1S s M Lam r) r := by
  have hw := w_hasDeriv (M := M) (Lam := Lam) (US_ne hr)
  have hpos := US_w hr
  have hsq : Real.sqrt (wS M Lam r) ≠ 0 := (Real.sqrt_pos.mpr hpos).ne'
  have := (hw.sqrt hpos.ne').const_mul s
  unfold vS v1S
  exact this.congr_deriv (by field_simp)

lemma v1_hasDeriv {r : ℝ} (hr : r ∈ US M Lam) : HasDerivAt (v1S s M Lam) (v2S s M Lam r) r := by
  have hw := w_hasDeriv (M := M) (Lam := Lam) (US_ne hr)
  have hw1 := w1_hasDeriv (M := M) (Lam := Lam) (US_ne hr)
  have hpos := US_w hr
  have hsq : Real.sqrt (wS M Lam r) ≠ 0 := (Real.sqrt_pos.mpr hpos).ne'
  have hd : HasDerivAt (fun t => s * w1S M Lam t / (2 * Real.sqrt (wS M Lam t)))
      (((0 * w1S M Lam r + s * w2S M Lam r) * (2 * Real.sqrt (wS M Lam r)) -
        s * w1S M Lam r * (0 * Real.sqrt (wS M Lam r) + 2 * (w1S M Lam r / (2 * Real.sqrt (wS M Lam r))))) /
          (2 * Real.sqrt (wS M Lam r)) ^ 2) r :=
    ((hasDerivAt_const r s).mul hw1).div ((hasDerivAt_const r 2).mul (hw.sqrt hpos.ne')) (by positivity)
  unfold v2S
  exact hd.differentiableAt.hasDerivAt

lemma I1 {r : ℝ} (hs : s ^ 2 = 1) (hr : r ∈ US M Lam) : vS s M Lam r ^ 2 = wS M Lam r := by
  unfold vS; rw [mul_pow, hs, Real.sq_sqrt (US_w hr).le, one_mul]

lemma I2 {r : ℝ} (hs : s ^ 2 = 1) (hr : r ∈ US M Lam) : vS s M Lam r * v1S s M Lam r = w1S M Lam r / 2 := by
  have hsq : Real.sqrt (wS M Lam r) ≠ 0 := (Real.sqrt_pos.mpr (US_w hr)).ne'
  unfold vS v1S; field_simp; rw [hs]; ring

lemma I3 {r : ℝ} (hs : s ^ 2 = 1) (hr : r ∈ US M Lam) :
    v1S s M Lam r ^ 2 + vS s M Lam r * v2S s M Lam r = w2S M Lam r / 2 := by
  have h1 : HasDerivAt (fun t => vS s M Lam t * v1S s M Lam t)
      (v1S s M Lam r * v1S s M Lam r + vS s M Lam r * v2S s M Lam r) r := (v_hasDeriv hr).mul (v1_hasDeriv hr)
  have h2 : HasDerivAt (fun t => w1S M Lam t / 2) (w2S M Lam r / 2) r := (w1_hasDeriv (US_ne hr)).div_const 2
  have hev : (fun t => vS s M Lam t * v1S s M Lam t) =ᶠ[nhds r] (fun t => w1S M Lam t / 2) := by
    filter_upwards [isOpen_US.mem_nhds hr] with t ht using I2 hs ht
  have := h1.unique (h2.congr_of_eventuallyEq hev)
  rw [← this]; ring

lemma hw0 {r : ℝ} (hr : r ≠ 0) : Lam * r ^ 2 - r * w1S M Lam r - wS M Lam r = 0 := by
  unfold w1S wS; field_simp; ring
lemma hw2 {r : ℝ} (hr : r ≠ 0) : -2 * Lam * r + r * w2S M Lam r + 2 * w1S M Lam r = 0 := by
  unfold w2S w1S; field_simp; ring

/-- G_bc + Lam g_bc = 0 for Schwarzschild-de Sitter on the PG chart, from first principles. -/
theorem sds_einstein (hs : s ^ 2 = 1) {x : X} (hx : x ∈ D (US M Lam)) (b c : Fin 4) :
    Ein (vS s M Lam) Lam b c x = 0 := by
  rw [Ein_cf (v1 := v1S s M Lam) (v2 := v2S s M Lam) isOpen_US (fun r hr => US_ne hr) (fun r hr => v_hasDeriv hr)
    (fun r hr => v1_hasDeriv hr) Lam hx]
  have hr := US_ne hx.1
  have h1 := I1 hs hx.1
  have h2 := I2 hs hx.1
  have h3 := I3 hs hx.1
  have k0 := hw0 (M := M) (Lam := Lam) hr
  have k2 := hw2 (M := M) (Lam := Lam) hr
  set V := vS s M Lam (x 1)
  set V1 := v1S s M Lam (x 1)
  set V2 := v2S s M Lam (x 1)
  set R := x 1
  set S := Real.sin (x 2)
  fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, Ecf, Matrix.cons_val] <;>
    first
    | ring1
    | linear_combination ((V - 1) * (V + 1) * (R ^ 2)⁻¹) * k0 - (2 * R * (V - 1) * (V + 1) * (R ^ 2)⁻¹) * h2 -
        ((V - 1) * (V + 1) * (R ^ 2)⁻¹) * h1
    | linear_combination (V * (R ^ 2)⁻¹) * k0 - (2 * R * V * (R ^ 2)⁻¹) * h2 - (V * (R ^ 2)⁻¹) * h1
    | linear_combination ((R ^ 2)⁻¹) * k0 - (2 * R * (R ^ 2)⁻¹) * h2 - ((R ^ 2)⁻¹) * h1
    | linear_combination (-(R * R)) * h3 - (2 * R) * h2 - (R / 2) * k2
    | linear_combination (-(S ^ 2 * R * R)) * h3 - (2 * S ^ 2 * R) * h2 - (S ^ 2 * R / 2) * k2

/-- The free-fall clock on SdS. -/
theorem sds_free_fall {x : X} (hx : x ∈ D (US M Lam)) (m : Fin 4) : Acc (vS s M Lam) m x = 0 :=
  Acc_zero (fun r hr => US_ne hr) (fun r hr => v_hasDeriv hr) hx m

/-- **A5 main theorem.** Every covariant equation of (A) at P = 0, lambda = 0 vanishes on the PG SdS chart:
metric (all 16 components), clock, P (all 4) and multiplier, with Q = 1, for every s = +-1, M, Lam, mu, gam, K != 0,
and every W, F, F', W' with W 0 = 0, F 0 = 0, W' 0 = 0 (F' arbitrary). -/
theorem stealth_covariant (hs : s ^ 2 = 1) (mu gam K : ℝ) (_hK : K ≠ 0) (W F dF dW : ℝ → ℝ)
    (hW0 : W 0 = 0) (hF0 : F 0 = 0) (hdW0 : dW 0 = 0) (e : Fin 4 → X → ℝ) {x : X} (hx : x ∈ D (US M Lam)) :
    (∀ b c, Eg (vS s M Lam) Lam mu gam K W F b c x = 0) ∧ ET (vS s M Lam) mu K x = 0 ∧
      (∀ m, EP (vS s M Lam) gam K dF dW e m x = 0) ∧ Elam (vS s M Lam) x = 0 ∧ Qc (vS s M Lam) x = 1 := by
  refine ⟨fun b c => ?_, ?_, fun m => ?_, ?_, Q_one _ x⟩
  · simp only [Eg, sds_einstein hs hx, Q_one, Pi_zero, hW0, hF0]; simp
  · simp only [ET, Jc_zero, mul_zero, pd_const]; simp
  · have hP : (fun y => dF (Pi (vS s M Lam) y)) = fun _ => dF 0 := by funext y; rw [Pi_zero]
    simp only [EP, sds_free_fall hx, lam, hP, pd_const, hdW0]; simp
  · simp [Elam, Pv]

/-- the elementary fact behind the mu_K term: S (Q - 1)^2 has zero first variation where Q = 1. -/
theorem sq_density_stationary {S Q : ℝ → ℝ} {S' Q' : ℝ} (hS : HasDerivAt S S' 0) (hQ : HasDerivAt Q Q' 0)
    (h1 : Q 0 = 1) : HasDerivAt (fun ε => S ε * (Q ε - 1) ^ 2) 0 0 := by
  have := hS.mul ((hQ.sub_const 1).pow 2)
  refine this.congr_deriv ?_
  simp [h1]

/-- **The one named premise.** The Euler-Lagrange equations of (A) on configurations with P = 0 and lambda = 0 are
`Eg`, `ET`, `EP`, `Elam` (Hilbert's variation of sqrt(-g)(R - 2 Lam)/(4K); the mu_K term's algebraic variations in
g^bc and d_aT; the P terms linear in the P jets). `SolvesA` is the statement that the configuration solves (A). -/
def CovariantELForm (s M Lam mu gam K : ℝ) (W F dF dW : ℝ → ℝ) (e : Fin 4 → X → ℝ) (SolvesA : Prop) : Prop :=
  (∀ x ∈ D (US M Lam), (∀ b c, Eg (vS s M Lam) Lam mu gam K W F b c x = 0) ∧ ET (vS s M Lam) mu K x = 0 ∧
    (∀ m, EP (vS s M Lam) gam K dF dW e m x = 0) ∧ Elam (vS s M Lam) x = 0) → SolvesA

/-- Under the named premise, the PG SdS stealth hole solves (A) on the whole chart domain. -/
theorem stealth_solves_A_covariant (hs : s ^ 2 = 1) (mu gam K : ℝ) (_hK : K ≠ 0) (W F dF dW : ℝ → ℝ)
    (hW0 : W 0 = 0) (hF0 : F 0 = 0) (hdW0 : dW 0 = 0) (e : Fin 4 → X → ℝ) {SolvesA : Prop}
    (hprem : CovariantELForm s M Lam mu gam K W F dF dW e SolvesA) : SolvesA :=
  hprem fun _ hx =>
    let h := stealth_covariant hs mu gam K _hK W F dF dW hW0 hF0 hdW0 e hx
    ⟨h.1, h.2.1, h.2.2.1, h.2.2.2.1⟩

end sds

end

end BHS1H.A5
