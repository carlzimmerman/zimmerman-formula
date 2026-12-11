/-
HCK1 A1: the S12d fork. FROZEN_CRITERIA_A1.md section 2.
V: SPINE2's current-stress identity, checked independently in Minkowski signature, with the three conventions.
N: no-go in class Z (Einstein metric equation + conserved matter + the K(Q) Noether identity + zero holder stress).
C: the mirror-clock completion's conservation algebra.
Compile from fable_independent_2026/lean_2026:  lake env lean ../../closure_2026_12_10/HCK1_held_clock_p18/HCK1_A1.lean
Not in Lean: the metric variation of sqrt(-g) itself (delta sqrt(-g) = -(1/2) sqrt(-g) g_mn delta g^mn, standard),
and the field equations (sympy, hck1_a1.py / hck1_derive.py).
-/
import Mathlib.LinearAlgebra.Basis.Basic
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Tactic

namespace HCK1A1

open Finset

/-! ## V. Minkowski signature eta = diag(-1, 1, 1, 1) -/

def eta (i : Fin 4) : ℝ := if i = 0 then -1 else 1

/-- J . v = eta^{mn} J_m v_n for two lower-index vectors. -/
def dotM (J v : Fin 4 → ℝ) : ℝ := ∑ i, eta i * J i * v i

/-- v^n = eta^{nn} v_n. -/
def up (v : Fin 4 → ℝ) (n : Fin 4) : ℝ := eta n * v n

/-- The coupling L(g^{-1}) = g^{mn} J_m v_n is linear in the inverse metric: its derivative along any direction D is
sum D^{mn} J_m v_n, so dL/dg^{mn} = J_(m v_n) (symmetrised). -/
theorem lagr_linear (G D : Fin 4 → Fin 4 → ℝ) (J v : Fin 4 → ℝ) (s : ℝ) :
    (∑ m, ∑ n, (G m n + s * D m n) * J m * v n)
      = (∑ m, ∑ n, G m n * J m * v n) + s * ∑ m, ∑ n, D m n * J m * v n := by
  simp only [Finset.mul_sum]
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun m _ => ?_
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun n _ => ?_
  ring

/-- V1's stress tensor (lower-index current held fixed), T_mn = -2 dL/dg^mn + g_mn L at g = eta:
T_mn = eta_mn (J.v) - (J_m v_n + J_n v_m). -/
def stressLow (J v : Fin 4 → ℝ) (m n : Fin 4) : ℝ :=
  (if m = n then eta m else 0) * dotM J v - (J m * v n + J n * v m)

/-- V1: contraction with v^n: T_mn v^n = -J_m (v.v). SPINE2's `stress4_contract` up to its factor 1/2, here in
Minkowski signature. -/
theorem V1_contract (J v : Fin 4 → ℝ) (m : Fin 4) :
    ∑ n, stressLow J v m n * up v n = -(J m * dotM v v) := by
  fin_cases m <;>
    simp [stressLow, dotM, up, eta, Fin.sum_univ_four] <;> ring

/-- V2: zero stress and a non-null v (d tau is timelike) force J = 0. -/
theorem V2_no_stress_zero (J v : Fin 4 → ℝ) (hv : dotM v v ≠ 0)
    (h : ∀ m n, stressLow J v m n = 0) : J = 0 := by
  funext m
  have hc := V1_contract J v m
  rw [show (∑ n, stressLow J v m n * up v n) = 0 from
    Finset.sum_eq_zero fun n _ => by rw [h m n, zero_mul]] at hc
  have : J m * dotM v v = 0 := by linarith
  simpa using (mul_eq_zero.mp this).resolve_right hv

/-- V3's stress (upper-index current held fixed): only sqrt(-g) varies, T_mn = eta_mn (J.v). -/
def stressUp (J v : Fin 4 → ℝ) (m n : Fin 4) : ℝ := (if m = n then eta m else 0) * dotM J v

/-- V3: a nonzero upper-index current with zero stress tensor, for a timelike v. -/
theorem V3_counterexample :
    ∃ J v : Fin 4 → ℝ, J ≠ 0 ∧ dotM v v ≠ 0 ∧ ∀ m n, stressUp J v m n = 0 := by
  refine ⟨fun i => if i = 1 then 1 else 0, fun i => if i = 0 then 1 else 0, ?_, ?_, ?_⟩
  · intro h
    have := congrFun h 1
    simp at this
  · simp [dotM, eta]
  · intro m n
    simp [stressUp, dotM, eta]

/-- V4: a current density (no sqrt(-g), no metric) gives a Lagrangian independent of the metric, so its metric
variation, and hence its stress, vanish identically. -/
theorem V4_density_metric_free (Jd v : Fin 4 → ℝ) (G G' : Fin 4 → Fin 4 → ℝ) :
    (fun _ : Fin 4 → Fin 4 → ℝ => ∑ i, Jd i * v i) G = (fun _ : Fin 4 → Fin 4 → ℝ => ∑ i, Jd i * v i) G' := rfl

/-- V5: at the held configuration v = d chi = 0, V1's stress vanishes for every current. -/
theorem V5_held_state (J : Fin 4 → ℝ) (m n : Fin 4) : stressLow J 0 m n = 0 := by
  simp [stressLow, dotM]

/-! ## N. No-go in class Z (any holder; Einstein gravity; conserved matter; Noether identity of K(Q)) -/

/-- N1. `div` is the divergence (a linear map); Z1: the total source is conserved (contracted Bianchi);
Z2: matter is conserved; Z3: off the clock's shell div T^Q = -E dtau; Z4: the holder's stress vanishes.
Then the clock's own equation holds, E = 0. -/
theorem N1_no_go {V W : Type*} [AddCommGroup V] [Module ℝ V] [AddCommGroup W] [Module ℝ W]
    (div : V →ₗ[ℝ] W) (Tm TQ TH : V) (E : ℝ) (dtau : W) (hd : dtau ≠ 0)
    (Z1 : div (Tm + TQ + TH) = 0) (Z2 : div Tm = 0) (Z3 : div TQ = -(E • dtau)) (Z4 : TH = 0) : E = 0 := by
  subst Z4
  rw [add_zero, map_add, Z2, Z3, zero_add, neg_eq_zero] at Z1
  exact (smul_eq_zero.mp Z1).resolve_right hd

/-- N2. With D1's E_chi = 2 k m_K2 v_z A_h00 (k != 0, A_h00 != 0): a class-Z holder holds the clock against a moving
source only if m_K2 v_z = 0. -/
theorem N2_no_go_D1 {V W : Type*} [AddCommGroup V] [Module ℝ V] [AddCommGroup W] [Module ℝ W]
    (div : V →ₗ[ℝ] W) (Tm TQ TH : V) (dtau : W) (hd : dtau ≠ 0) (k m v A : ℝ) (hk : k ≠ 0) (hA : A ≠ 0)
    (Z1 : div (Tm + TQ + TH) = 0) (Z2 : div Tm = 0) (Z3 : div TQ = -((2 * k * m * v * A) • dtau))
    (Z4 : TH = 0) : m * v = 0 := by
  have hE := N1_no_go div Tm TQ TH (2 * k * m * v * A) dtau hd Z1 Z2 Z3 Z4
  have h' : (2 * k * A) * (m * v) = 0 := by linear_combination hE
  exact (mul_eq_zero.mp h').resolve_left (mul_ne_zero (mul_ne_zero two_ne_zero hk) hA)

/-! ## C. The mirror completion: T^M = -T^Q on shell (tau' = tau) -/

/-- C1. With T^M = -T^Q the total source's divergence is matter's, so Z1 holds for any E (the clock may be held),
and the holder carries exactly the force the hold needs: div T^M = E dtau. -/
theorem C1_mirror {V W : Type*} [AddCommGroup V] [Module ℝ V] [AddCommGroup W] [Module ℝ W]
    (div : V →ₗ[ℝ] W) (Tm TQ : V) (E : ℝ) (dtau : W) (Z2 : div Tm = 0) (Z3 : div TQ = -(E • dtau)) :
    div (Tm + TQ + -TQ) = 0 ∧ div (-TQ) = E • dtau := by
  refine ⟨by simp [Z2], by rw [map_neg, Z3, neg_neg]⟩

end HCK1A1

#print axioms HCK1A1.lagr_linear
#print axioms HCK1A1.V1_contract
#print axioms HCK1A1.V2_no_stress_zero
#print axioms HCK1A1.V3_counterexample
#print axioms HCK1A1.V4_density_metric_free
#print axioms HCK1A1.V5_held_state
#print axioms HCK1A1.N1_no_go
#print axioms HCK1A1.N2_no_go_D1
#print axioms HCK1A1.C1_mirror
