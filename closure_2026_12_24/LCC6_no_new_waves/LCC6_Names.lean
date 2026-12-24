import LCC6_Sky
/-! A gravity wave under other names, put into the plain equations: names cost nothing. -/
open Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

section
variable {T : Opens ℝ}
lemma dv_add (X Y : Fin 3 → S T) : dv (fun i => X i + Y i) = dv X + dv Y := by simp only [dv, map_add, Finset.sum_add_distrib]
lemma dv_sub (X Y : Fin 3 → S T) : dv (fun i => X i - Y i) = dv X - dv Y := by simp only [dv, map_sub, Finset.sum_sub_distrib]
lemma dv_smul (q : ℝ) (X : Fin 3 → S T) : dv (fun i => q • X i) = q • dv X := by simp only [dv, map_smul, Finset.smul_sum]
lemma dv_time {u : S T} (hu : ∀ i : Fin 3, d i.succ u = 0) (X : Fin 3 → S T) : dv (fun i => u * X i) = u * dv X := by
  simp only [dv, d_time _ (hu _), Finset.mul_sum]
lemma dv_grad (F : S T) : dv (fun i => d i.succ F) = lp' F := by rw [← lp_eq]; rfl
lemma lp_time {u : S T} (hu : ∀ i : Fin 3, d i.succ u = 0) (F : S T) : lp' (u * F) = u * lp' F := by
  rw [← lp_eq, ← lp_eq]; simp only [lp, d_time _ (hu _), Finset.mul_sum]
lemma d_pow {u : S T} {c : Fin 4} (hu : d c u = 0) (n : ℕ) : d c (u ^ n) = 0 := by
  induction n with
  | zero => 
    have : d c ((1 : S T) * 1) = d c 1 * 1 + 1 * d c 1 := d_mul c 1 1
    rw [mul_one, mul_one, one_mul] at this; rw [pow_zero]; exact left_eq_add.1 this
  | succ n ih => rw [pow_succ, d_mul, ih, hu]; simp
end

section
variable {k : ℕ} {T : Opens ℝ} {u : Sky k T} (o : u.Ok) (X : Fin 3 → S T) (Z : S T) (g : Fin 3 → Fin 3 → S T)

/-- a metric that is the wave g under the names X and Z -/
structure Named (u : Sky k T) (X : Fin 3 → S T) (Z : S T) (g : Fin 3 → Fin 3 → S T) (r : Rip k T) : Prop where
  tk : r.tk = d 0 Z
  dr : ∀ i : Fin 3, r.dr i = u.A ^ 2 * d 0 (X i) - d i.succ Z
  sw : r.sw = (1 / 3 : ℝ) • dv X + u.H * Z
  sk : ∀ i j : Fin 3, r.sk i j = g i j + d i.succ (X j) + d j.succ (X i) - if i = j then (2 / 3 : ℝ) • dv X else 0

/-- a wave's shape: no divergence -/
structure Flatw (g : Fin 3 → Fin 3 → S T) : Prop where
  symm : ∀ i j, g i j = g j i
  trace : ∑ i, g i i = 0
  even : ∀ j, dv (fun i => g i j) = 0

variable {X Z g} {r : Rip k T} (N : Named u X Z g r) (F : Flatw g)
include o N

lemma n_cb (F : Flatw g) (i : Fin 3) : r.cb i = lp' (X i) + (1 / 3 : ℝ) • d i.succ (dv X) := by
  unfold Rip.cb
  have e : (fun l => r.sk l i) = fun l => ((g l i + d l.succ (X i)) + d i.succ (X l)) - if l = i then (2 / 3 : ℝ) • dv X else 0 := funext fun l => by rw [N.sk]
  have t : dv (fun l : Fin 3 => if l = i then (2 / 3 : ℝ) • dv X else 0) = (2 / 3 : ℝ) • d i.succ (dv X) := by
    unfold dv; simp only [apply_ite (d _), map_zero, Finset.sum_ite_eq', Finset.mem_univ, ite_true, map_smul]
  rw [e, dv_sub, dv_add, dv_add, F.even i, dv_grad, ← d_dv, t, zero_add]
  module
lemma n_dcb (F : Flatw g) : dv r.cb = (4 / 3 : ℝ) • lp' (dv X) := by
  have : r.cb = fun i => lp' (X i) + (1 / 3 : ℝ) • d i.succ (dv X) := funext (n_cb o N F)
  rw [this, dv_add, dv_smul, dv_grad, ← lp_dv]; module
lemma n_ddr : dv r.dr = u.A ^ 2 * d 0 (dv X) - lp' Z := by
  have : r.dr = fun i => u.A ^ 2 * d 0 (X i) - d i.succ Z := funext N.dr
  rw [this, dv_sub, dv_time (fun i => d_pow (o.sA i) 2), dv_grad, d_dv]
lemma n_hl (i : Fin 3) : r.hl u i = u.A ^ 2 * (d 0 (d 0 (X i)) + (3 : ℝ) • (u.H * d 0 (X i))) - d i.succ (d 0 Z) - u.H * d i.succ Z := by
  unfold Rip.hl
  rw [N.dr, map_sub, d_mul, d_comm 0 i.succ, pow_two, d_mul, o.dA]
  refine S.ext' fun e he => ?_
  simp only [map_add, map_sub, map_mul, map_smul, smul_eq_mul]; ring
lemma n_dhl : dv (r.hl u) = u.A ^ 2 * (d 0 (d 0 (dv X)) + (3 : ℝ) • (u.H * d 0 (dv X))) - lp' (d 0 Z) - u.H * lp' Z := by
  have : r.hl u = fun i => u.A ^ 2 * (d 0 (d 0 (X i)) + (3 : ℝ) • (u.H * d 0 (X i))) - d i.succ (d 0 Z) - u.H * d i.succ Z := funext (n_hl o N)
  rw [this, dv_sub, dv_sub, dv_time (fun i => d_pow (o.sA i) 2), dv_add, dv_smul, dv_time o.sH, dv_time o.sH, dv_grad, dv_grad]
  simp only [d_dv]
lemma n_sp : r.sp u = (2 / 3 : ℝ) • d 0 (dv X) + (2 + 3 * u.lam) • (d 0 u.H * Z) + u.lam • (u.I ^ 2 * lp' Z) := by
  unfold Rip.sp
  rw [n_ddr o N, N.sw, N.tk, map_add, map_smul, d_mul]
  refine S.ext' fun e he => ?_
  have q := congrArg (ev e he) o.AI
  simp only [map_mul, map_one] at q
  simp only [map_add, map_sub, map_mul, map_smul, smul_eq_mul, map_pow]
  linear_combination (-(u.lam * ev e he (d 0 (dv X)) * (ev e he u.A * ev e he u.I + 1))) * q

/-- with lam, the clock's name may not differ from place to place; then its slopes are gone -/
def Even1 (u : Sky k T) (Z : S T) : Prop := u.lam = 0 ∨ ∀ i : Fin 3, d i.succ Z = 0
omit o N in
lemma Even1.lap (h : Even1 u Z) : u.lam • lp' Z = 0 := by
  rcases h with h | h
  · rw [h, zero_smul]
  · rw [← lp_eq]; unfold lp; simp [h]
lemma n_sp' (h : Even1 u Z) : r.sp u = (2 / 3 : ℝ) • d 0 (dv X) + (2 + 3 * u.lam) • (d 0 u.H * Z) := by
  have : u.lam • (u.I ^ 2 * lp' Z) = 0 := by rw [← mul_smul_comm, h.lap, mul_zero]
  rw [n_sp o N, this, add_zero]

omit N in
/-- the second slope of H -/
lemma d2H : (1 + 3 * u.lam / 2) • d 0 (d 0 u.H) = (3 * ∑ j, u.g j) • (u.H * u.I ^ 3) := by
  rw [← map_smul, o.dH, map_neg, map_smul]
  have : d 0 (u.I ^ 3) = -((3 : ℝ) • (u.H * u.I ^ 3)) := by
    rw [show u.I ^ 3 = u.I * (u.I * u.I) by ring, d_mul, d_mul, o.dI]
    refine S.ext' fun e he => ?_
    simp only [map_add, map_mul, map_neg, map_smul, smul_eq_mul]; ring
  rw [this]; module

lemma n_bk (h : Even1 u Z) : r.bk u = (2 / 3 : ℝ) • (d 0 (d 0 (dv X)) + (3 : ℝ) • (u.H * d 0 (dv X))) := by
  unfold Rip.bk
  rw [n_sp' o N h, N.tk, map_add, map_smul, map_smul, d_mul]
  refine S.ext' fun e he => ?_
  have h1 := congrArg (ev e he) o.dH
  have h2 := congrArg (ev e he) (d2H o)
  simp only [map_mul, map_smul, map_neg, smul_eq_mul, map_pow] at h1 h2
  simp only [map_add, map_mul, map_smul, smul_eq_mul, map_pow]
  linear_combination 2 * ev e he Z * h2 + (2 * ev e he (d 0 Z) + 6 * ev e he u.H * ev e he Z) * h1

/-- what the space parts ask of a wave under other names: the wave equation, and no more -/
theorem n_space (F : Flatw g) (h : Even1 u Z) (i j : Fin 3) : r.spc u i j = -((1 / 2 : ℝ) • (u.A ^ 2 * Rip.ch u (g i j))) := by
  have T1 : r.tk + r.sw = d 0 Z + (1 / 3 : ℝ) • dv X + u.H * Z := by rw [N.tk, N.sw]; abel
  have c1 : ∀ i j : Fin 3, d i.succ (r.cb j) = lp' (d i.succ (X j)) + (1 / 3 : ℝ) • d i.succ (d j.succ (dv X)) := fun i j => by rw [n_cb o N F, map_add, map_smul, d_lp]
  have c2 : ∀ i j : Fin 3, d i.succ (r.hl u j) = u.A ^ 2 * (d 0 (d 0 (d i.succ (X j))) + (3 : ℝ) • (u.H * d 0 (d i.succ (X j)))) - d i.succ (d j.succ (d 0 Z)) - u.H * d i.succ (d j.succ Z) := fun i j => by
    rw [n_hl o N, map_sub, map_sub, d_time _ (d_pow (o.sA i) 2), map_add, map_smul, d_time _ (o.sH i), d_time _ (o.sH i), d_comm i.succ 0, d_comm i.succ 0]
  have c3 : d i.succ (d j.succ (r.tk + r.sw)) = d i.succ (d j.succ (d 0 Z)) + (1 / 3 : ℝ) • d i.succ (d j.succ (dv X)) + u.H * d i.succ (d j.succ Z) := by
    rw [T1]; simp only [map_add, map_smul, d_time _ (o.sH _)]
  have c4 : lp' (r.tk + r.sw) = lp' (d 0 Z) + (1 / 3 : ℝ) • lp' (dv X) + u.H * lp' Z := by rw [T1]; simp only [map_add, map_smul, lp_time o.sH]
  have c5 : ∀ F G : S T, Rip.ch u (F + G) = Rip.ch u F + Rip.ch u G := fun F G => by unfold Rip.ch; simp only [map_add]; refine S.ext' fun e he => ?_; simp only [map_add, map_sub, map_mul, map_smul, smul_eq_mul]; ring
  have c6 : Rip.ch u (r.sk i j) = Rip.ch u (g i j) + Rip.ch u (d i.succ (X j)) + Rip.ch u (d j.succ (X i)) - if i = j then (2 / 3 : ℝ) • Rip.ch u (dv X) else 0 := by
    rw [N.sk]; split_ifs
    · rw [sub_eq_add_neg, c5, c5, c5, ← neg_smul]
      have : Rip.ch u ((-(2 / 3) : ℝ) • dv X) = -((2 / 3 : ℝ) • Rip.ch u (dv X)) := by unfold Rip.ch; simp only [map_smul]; refine S.ext' fun e he => ?_; simp only [map_add, map_sub, map_mul, map_smul, map_neg, smul_eq_mul]; ring
      rw [this]; abel
    · rw [sub_zero, sub_zero, c5, c5]
  unfold Rip.spc
  rw [c1, c1, c2, c2, c3, c4, c6, n_bk o N h, n_dhl o N, n_dcb o N F, d_comm j.succ i.succ Z, d_comm j.succ i.succ (dv X), d_comm j.succ i.succ (d 0 Z)]
  unfold Rip.ch
  refine S.ext' fun e he => ?_
  have q := congrArg (ev e he) o.AI
  simp only [map_mul, map_one] at q
  have q2 : ev e he u.A ^ 2 * ev e he u.I ^ 2 = 1 := by rw [← mul_pow, q, one_pow]
  split_ifs
  · simp only [map_add, map_sub, map_mul, map_smul, map_neg, smul_eq_mul, map_pow]
    linear_combination (1 / 2 * (ev e he (lp' (d i.succ (X j))) + ev e he (lp' (d j.succ (X i)))) - 1 / 3 * ev e he (lp' (dv X))) * q2
  · simp only [map_add, map_sub, map_mul, map_smul, map_neg, smul_eq_mul, map_pow, map_zero]
    linear_combination (1 / 2 * (ev e he (lp' (d i.succ (X j))) + ev e he (lp' (d j.succ (X i))))) * q2
end
end LCC6
