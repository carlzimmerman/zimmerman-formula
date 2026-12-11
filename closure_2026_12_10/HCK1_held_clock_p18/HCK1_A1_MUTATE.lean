/-
HCK1 A1 MUTATE twin: planted false claims; this file must FAIL to compile (exit 1), one error per mutant.
M1: V1's contraction with +J (v.v); M2: N1 without Z4 (holder stress arbitrary) still concluding E = 0;
M3: the upper-index stress (V3) claimed to force J = 0.
-/
import Mathlib.LinearAlgebra.Basis.Basic
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Tactic

namespace HCK1A1M

def eta (i : Fin 4) : ℝ := if i = 0 then -1 else 1
def dotM (J v : Fin 4 → ℝ) : ℝ := ∑ i, eta i * J i * v i
def up (v : Fin 4 → ℝ) (n : Fin 4) : ℝ := eta n * v n
def stressLow (J v : Fin 4 → ℝ) (m n : Fin 4) : ℝ :=
  (if m = n then eta m else 0) * dotM J v - (J m * v n + J n * v m)
def stressUp (J v : Fin 4 → ℝ) (m n : Fin 4) : ℝ := (if m = n then eta m else 0) * dotM J v

theorem M1_contract_sign (J v : Fin 4 → ℝ) (m : Fin 4) :
    ∑ n, stressLow J v m n * up v n = J m * dotM v v := by
  fin_cases m <;>
    simp [stressLow, dotM, up, eta, Fin.sum_univ_four] <;> ring

theorem M2_no_Z4 {V W : Type*} [AddCommGroup V] [Module ℝ V] [AddCommGroup W] [Module ℝ W]
    (div : V →ₗ[ℝ] W) (Tm TQ TH : V) (E : ℝ) (dtau : W) (hd : dtau ≠ 0)
    (Z1 : div (Tm + TQ + TH) = 0) (Z2 : div Tm = 0) (Z3 : div TQ = -(E • dtau)) : E = 0 := by
  rw [map_add, map_add, Z2, Z3, zero_add] at Z1
  exact (smul_eq_zero.mp (neg_eq_zero.mp Z1)).resolve_right hd

theorem M3_upper_forces_zero (J v : Fin 4 → ℝ) (hv : dotM v v ≠ 0)
    (h : ∀ m n, stressUp J v m n = 0) : J = 0 := by
  funext m
  have := h m m
  simp [stressUp] at this
  simp_all

end HCK1A1M
