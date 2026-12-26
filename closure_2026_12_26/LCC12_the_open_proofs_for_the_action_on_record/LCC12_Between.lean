import LCC6_N3
/-! The equations of the clock, the shift and the space are not independent: a sum of their slopes says 12 pi G rho a^2 sigma - lap sigma = 12 pi G a^2 H (nu y + mu kap), sigma the helper's spreading. -/
open Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC12
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6

section
variable {k : ℕ} {T : Opens ℝ}

lemma lp_time {U : S T} (hU : ∀ i : Fin 3, d i.succ U = 0) (F : S T) : lp' (U * F) = U * lp' F := by
  rw [← lp_eq, ← lp_eq]; unfold LCC6.lp; rw [Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => by rw [d_time _ (hU i), d_time _ (hU i)]

/-- the identity between the equations -/
lemma between {u : Sky k T} (o : u.Ok) (l0 : u.lam = 0) {r : Rip k T} (h : Shape r) {s N F : S T} (hF : F = (2 : ℝ) • (d 0 r.sw - u.H * r.tk - s))
    (E1 : u.H * ((3 : ℝ) • (d 0 r.sw - u.H * r.tk - s) - u.I ^ 2 * LCC6.dv r.dr) - u.I ^ 2 * lp' r.sw + (1 / 4 : ℝ) • (u.I ^ 2 * LCC6.dv r.cb) + ∑ j, u.g j • (u.I ^ 3 * (LCC6.dv (r.v j) + (3 : ℝ) • r.sw)) = 0)
    (E2 : ∀ i : Fin 3, d i.succ F + (1 / 2 : ℝ) • (u.I ^ 2 * (lp' (r.dr i) - d i.succ (LCC6.dv r.dr))) - (1 / 2 : ℝ) • d 0 (r.cb i) = ∑ j, (2 * u.g j) • (u.I ^ 3 * r.fl u j i))
    (E3 : ∀ i : Fin 3, d i.succ (d i.succ (r.tk + r.sw)) + (1 / 2 : ℝ) • (d i.succ (r.hl u i) + d i.succ (r.hl u i)) - (1 / 2 : ℝ) • (u.A ^ 2 * Rip.ch u (r.sk i i)) - (1 / 2 : ℝ) • (d i.succ (r.cb i) + d i.succ (r.cb i))
      + (u.A ^ 2 * (d 0 F + (3 : ℝ) • (u.H * F) + (2 * ∑ j, u.g j) • (u.I ^ 3 * r.tk) + N) - lp' (r.tk + r.sw) - LCC6.dv (r.hl u) + (1 / 2 : ℝ) • LCC6.dv r.cb) = 0) :
    (3 * ∑ j, u.g j) • (u.I * s) - lp' s = (3 / 2 : ℝ) • (u.A ^ 2 * (u.H * N)) := by
  obtain ⟨G, hG⟩ : ∃ G : ℝ, G = ∑ j, u.g j := ⟨_, rfl⟩
  obtain ⟨V, hV⟩ : ∃ V : S T, V = ∑ j, u.g j • LCC6.dv (r.v j) := ⟨_, rfl⟩
  have dH : d 0 u.H = -(G • u.I ^ 3) := by have := o.dH; rw [l0] at this; simpa [hG] using this
  -- the clock's equation times a^2
  have s1 : ∑ j, u.g j • (u.I ^ 3 * (LCC6.dv (r.v j) + (3 : ℝ) • r.sw)) = u.I ^ 3 * V + (3 * G) • (u.I ^ 3 * r.sw) := by
    rw [hV, hG, Finset.mul_sum, Finset.mul_sum, Finset.sum_smul, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun j _ => S.ext' fun e he => by simp only [map_add, map_mul, map_smul, smul_eq_mul]; ring
  rw [s1] at E1
  have K1 : u.A ^ 2 * (u.H * ((3 : ℝ) • (d 0 r.sw - u.H * r.tk - s))) - u.H * LCC6.dv r.dr - lp' r.sw + (1 / 4 : ℝ) • LCC6.dv r.cb + u.I * V + (3 * G) • (u.I * r.sw) = 0 := S.ext' fun e he => by
    have q2 := AI2 o e he
    have z := congrArg (ev e he) E1
    simp only [map_add, map_sub, map_mul, map_smul, smul_eq_mul, map_pow, map_zero] at z ⊢
    linear_combination ev e he u.A ^ 2 * z + (ev e he u.H * ev e he (LCC6.dv r.dr) + ev e he (lp' r.sw) - 1 / 4 * ev e he (LCC6.dv r.cb) - ev e he u.I * ev e he V - 3 * G * ev e he u.I * ev e he r.sw) * q2
  -- how it changes
  have K2 := congrArg (d 0) K1
  simp only [map_add, map_sub, map_smul, map_zero, d_mul, dA2 o, o.dI, dH, d_lp] at K2
  -- the spreading of the shift's equation
  have f : ∀ j, LCC6.dv (r.fl u j) = LCC6.dv r.dr + u.A ^ 2 * d 0 (LCC6.dv (r.v j)) := fun j => by
    have : r.fl u j = fun i => r.dr i + u.A ^ 2 * d 0 (r.v j i) := rfl
    rw [this, dv_add, dv_time (fun i => d_pow (o.sA i) 2), ← d_dv]
  have K3 : lp' F - (1 / 2 : ℝ) • d 0 (LCC6.dv r.cb) = (2 * G) • (u.I ^ 3 * LCC6.dv r.dr) + (2 : ℝ) • (u.I ^ 3 * (u.A ^ 2 * d 0 V)) := by
    have z : LCC6.dv (fun i => d i.succ F + (1 / 2 : ℝ) • (u.I ^ 2 * (lp' (r.dr i) - d i.succ (LCC6.dv r.dr))) - (1 / 2 : ℝ) • d 0 (r.cb i)) = LCC6.dv (fun i => ∑ j, (2 * u.g j) • (u.I ^ 3 * r.fl u j i)) := congrArg LCC6.dv (funext E2)
    have R : LCC6.dv (fun i => ∑ j, (2 * u.g j) • (u.I ^ 3 * r.fl u j i)) = ∑ j, (2 * u.g j) • (u.I ^ 3 * LCC6.dv (r.fl u j)) := by
      unfold LCC6.dv; simp only [map_sum, map_smul, d_time _ (d_pow (o.sI _) 3)]
      rw [Finset.sum_comm]; simp only [Finset.mul_sum, Finset.smul_sum]
    rw [R, dv_sub, dv_add, dv_smul, dv_smul, dv_time (fun i => d_pow (o.sI i) 2), dv_sub, dv_grad, dv_grad, ← lp_dv, ← d_dv, sub_self, mul_zero, smul_zero, add_zero] at z
    rw [z, hV, map_sum, hG, Finset.mul_sum, Finset.sum_smul, Finset.mul_sum, Finset.mul_sum, Finset.smul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun j _ => S.ext' fun e he => by rw [f]; simp only [map_add, map_mul, map_smul, smul_eq_mul]; ring
  -- the trace of the space's equations
  have dh : LCC6.dv (r.hl u) = d 0 (LCC6.dv r.dr) + u.H * LCC6.dv r.dr := by
    have : r.hl u = fun i => d 0 (r.dr i) + u.H * r.dr i := rfl
    rw [this, dv_add, dv_time o.sH, ← d_dv]
  have K4 : lp' (r.tk + r.sw) + LCC6.dv (r.hl u) - LCC6.dv r.cb + (3 : ℝ) • (u.A ^ 2 * (d 0 F + (3 : ℝ) • (u.H * F) + (2 * G) • (u.I ^ 3 * r.tk) + N) - lp' (r.tk + r.sw) - LCC6.dv (r.hl u) + (1 / 2 : ℝ) • LCC6.dv r.cb) = 0 := by
    rw [hG]
    generalize hB : u.A ^ 2 * (d 0 F + (3 : ℝ) • (u.H * F) + (2 * ∑ j, u.g j) • (u.I ^ 3 * r.tk) + N) - lp' (r.tk + r.sw) - LCC6.dv (r.hl u) + (1 / 2 : ℝ) • LCC6.dv r.cb = B at E3 ⊢
    have t : Rip.ch u (r.sk 0 0) + Rip.ch u (r.sk 1 1) + Rip.ch u (r.sk 2 2) = 0 := by
      rw [← ch_add, ← ch_add, show r.sk 0 0 + r.sk 1 1 + r.sk 2 2 = 0 by rw [← h.trace, Fin.sum_univ_three], ch_zero]
    clear hB
    rw [← lp_eq]
    unfold LCC6.lp LCC6.dv
    simp only [Fin.sum_univ_three]
    refine S.ext' fun e he => ?_
    have z0 := congrArg (ev e he) (E3 0)
    have z1 := congrArg (ev e he) (E3 1)
    have z2 := congrArg (ev e he) (E3 2)
    have t' := congrArg (ev e he) t
    simp only [map_add, map_sub, map_smul, map_mul, map_zero, smul_eq_mul, map_pow] at z0 z1 z2 t' ⊢
    linear_combination z0 + z1 + z2 + 1 / 2 * ev e he u.A ^ 2 * t'
  rw [dh] at K4
  subst hF
  simp only [map_smul, map_sub, map_add, lp_time o.sH, d_mul, dH] at K3 K4
  rw [← hG]
  refine S.ext' fun e he => ?_
  have q2 := AI2 o e he
  have z1 := congrArg (ev e he) K1
  have z2 := congrArg (ev e he) K2
  have z3 := congrArg (ev e he) K3
  have z4 := congrArg (ev e he) K4
  simp only [map_add, map_sub, map_smul, map_mul, map_neg, map_zero, smul_eq_mul, map_pow] at z1 z2 z3 z4 ⊢
  linear_combination z2 + ev e he u.H * z1 + 1 / 2 * z3 - ev e he u.H / 2 * z4 - (3 * G * ev e he u.I * ev e he s - 3 * G * ev e he u.I * ev e he (d 0 r.sw) - ev e he u.I * ev e he (d 0 V)) * q2
end
end LCC12
