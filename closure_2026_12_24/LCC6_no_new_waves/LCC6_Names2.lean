import LCC6_Names
/-! Names cost nothing, all plain equations. -/
open Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

section
variable {k : ℕ} {T : Opens ℝ} {u : Sky k T} (o : u.Ok) {X : Fin 3 → S T} {Z : S T} {g : Fin 3 → Fin 3 → S T} {r : Rip k T} (N : Named u X Z g r) (F : Flatw g)
include o N

/-- a stream that rides along with the names has the momentum -d_i Z -/
lemma n_fl {j : Fin k} {i : Fin 3} (hv : d 0 (r.v j i + X i) = 0) : r.fl u j i = -d i.succ Z := by
  have : d 0 (r.v j i) = -d 0 (X i) := by rw [map_add] at hv; exact eq_neg_of_add_eq_zero_left hv
  unfold Rip.fl; rw [N.dr, this]; ring

theorem names_eqs (F : Flatw g) (h : Even1 u Z) (W : ∀ i j, Rip.ch u (g i j) = 0) (ride : ∀ j i, d 0 (r.v j i + X i) = 0) (sheet : ∀ j, dv (r.v j) + dv X = 0)
    (ev1 : ∀ i : Fin 3, d i.succ r.n = 0 ∧ d i.succ r.m = 0) (hol : dv r.Z = 0 ∧ dv r.X = 0)
    (fP : dv r.P = r.n + (3 * ∑ j, u.c j) • (u.I ^ 3 * (u.H * Z))) (fQ : dv r.Q = r.m + (3 * ∑ j, u.c' j) • (u.I ^ 3 * (u.H * Z))) : r.Eqs u := by
  have sv : ∀ j, dv (r.v j) = -dv X := fun j => eq_neg_of_add_eq_zero_left (sheet j)
  have L := h.lap
  have fx : ∀ c : Fin k → ℝ, (3 * ∑ j, c j) • (u.I ^ 3 * r.sw) + ∑ j, c j • (u.I ^ 3 * dv (r.v j)) = (3 * ∑ j, c j) • (u.I ^ 3 * (u.H * Z)) := fun c => by
    simp only [sv, N.sw, ← Finset.sum_smul]
    refine S.ext' fun e he => ?_
    simp only [map_add, map_smul, map_mul, map_neg, smul_eq_mul]; ring
  refine ⟨?_, fun i => ?_, fun i j => ?_, fun j i => ?_, ev1, hol, by rw [fP, add_assoc, fx], by rw [fQ, add_assoc, fx]⟩
  · rw [n_ddr o N, n_dcb o N F, N.tk]
    simp only [sv, ← Finset.sum_smul]
    rw [N.sw]
    simp only [map_add, map_smul, lp_time o.sH, d_mul]
    refine S.ext' fun e he => ?_
    have q := congrArg (ev e he) o.AI
    have h1 := congrArg (ev e he) o.dH
    have l := congrArg (ev e he) L
    simp only [map_mul, map_one, map_smul, map_neg, smul_eq_mul, map_pow, map_zero] at q h1 l
    simp only [map_add, map_sub, map_smul, map_mul, map_pow, map_neg, map_zero, smul_eq_mul]
    linear_combination 3 * ev e he u.H * ev e he Z * h1 + 3 / 2 * ev e he u.H * ev e he u.I ^ 2 * l - (1 + 3 * u.lam / 2) * ev e he u.H * ev e he (d 0 (dv X)) * (ev e he u.A * ev e he u.I + 1) * q
  · have e1 : d 0 (r.cb i) = lp' (d 0 (X i)) + (1 / 3 : ℝ) • d i.succ (d 0 (dv X)) := by rw [n_cb o N F, map_add, map_smul, d_lp, d_comm 0 i.succ]
    have e2 : d i.succ (dv r.dr) = u.A ^ 2 * d i.succ (d 0 (dv X)) - lp' (d i.succ Z) := by rw [n_ddr o N, map_sub, d_time _ (d_pow (o.sA i) 2), d_lp]
    have e3 : lp' (r.dr i) = u.A ^ 2 * lp' (d 0 (X i)) - lp' (d i.succ Z) := by rw [N.dr, map_sub, lp_time fun i => d_pow (o.sA i) 2]
    have e4 : d i.succ (r.sp u) = (2 / 3 : ℝ) • d i.succ (d 0 (dv X)) + (2 + 3 * u.lam) • (d 0 u.H * d i.succ Z) := by
      rw [n_sp' o N h, map_add, map_smul, map_smul, d_time _ (by rw [d_comm, o.sH, map_zero])]
    simp only [n_fl o N (ride _ _), ← Finset.sum_smul, ← Finset.mul_sum]
    rw [e1, e2, e3, e4]
    refine S.ext' fun e he => ?_
    have q := congrArg (ev e he) o.AI
    have h1 := congrArg (ev e he) o.dH
    simp only [map_mul, map_one, map_smul, map_neg, smul_eq_mul, map_pow] at q h1
    simp only [map_add, map_sub, map_smul, map_mul, map_pow, map_neg, smul_eq_mul]
    linear_combination 2 * ev e he (d i.succ Z) * h1 + 1 / 2 * (ev e he (lp' (d 0 (X i))) - ev e he (d i.succ (d 0 (dv X)))) * (ev e he u.A * ev e he u.I + 1) * q
  · rw [n_space o N F h, W]; simp
  · rw [n_fl o N (ride _ _), map_neg, d_comm, N.tk]
end
end LCC6
