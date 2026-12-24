import LCC6_Beat
/-! One wave number: what the equations say of the two potentials psi and sg, and of each stream's density and momentum. -/
open Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

section
variable {k : ℕ} {T : Opens ℝ}

/-- the bending of shape is symmetric with trace 0 -/
structure Shape (r : Rip k T) : Prop where
  symm : ∀ i j, r.sk i j = r.sk j i
  trace : ∑ i, r.sk i i = 0
/-- metric and paths have the one wave number q -/
structure Tone (q : Space) (r : Rip k T) : Prop where
  tk : Bt q r.tk
  dr : ∀ i, Bt q (r.dr i)
  sw : Bt q r.sw
  sk : ∀ i j, Bt q (r.sk i j)
  v : ∀ j i, Bt q (r.v j i)

namespace Rip
variable (u : Sky k T) (q : Space) (r : Rip k T)
noncomputable def psi : S T := r.sw + (1 / (4 * qq q)) • dv r.cb
noncomputable def sg : S T := -((1 / qq q) • dv r.dr) - (3 / (4 * qq q ^ 2)) • (u.A ^ 2 * d 0 (dv r.cb))
/-- how much denser the stream j is, volume counted -/
noncomputable def dl (j : Fin k) : S T := -(dv (r.v j) + (3 : ℝ) • r.sw)
/-- the potential of its momentum -/
noncomputable def U (j : Fin k) : S T := -((1 / qq q) • dv (r.fl u j))
end Rip

section
variable {u : Sky k T} {q : Space} {r : Rip k T}
lemma ch_dv (o : u.Ok) (Y : Fin 3 → S T) : dv (fun j => Rip.ch u (Y j)) = Rip.ch u (dv Y) := by
  unfold Rip.ch
  rw [dv_sub, dv_add, dv_smul, dv_time o.sH, dv_time fun i => d_pow (o.sI i) 2, d_dv, d_dv, lp_dv]
lemma ch_zero : Rip.ch u (0 : S T) = 0 := by unfold Rip.ch; simp
lemma ch_add (F G : S T) : Rip.ch u (F + G) = Rip.ch u F + Rip.ch u G := by unfold Rip.ch; simp only [map_add]; refine S.ext' fun e he => ?_; simp only [map_add, map_sub, map_mul, map_smul, smul_eq_mul]; ring

/-- the size's part of the space equations -/
noncomputable def big (u : Sky k T) (r : Rip k T) : S T := u.A ^ 2 * r.bk u - lp' (r.tk + r.sw) - dv (r.hl u) + (1 / 2 : ℝ) • dv r.cb

lemma space_trace (O : r.Eqs u) (h : Shape r) : lp' (r.tk + r.sw) + dv (r.hl u) - dv r.cb + (3 : ℝ) • big u r = 0 := by
  have z : r.spc u 0 0 + r.spc u 1 1 + r.spc u 2 2 = 0 := by rw [O.space, O.space, O.space]; simp
  have t : Rip.ch u (r.sk 0 0) + Rip.ch u (r.sk 1 1) + Rip.ch u (r.sk 2 2) = 0 := by
    rw [← ch_add, ← ch_add, show r.sk 0 0 + r.sk 1 1 + r.sk 2 2 = 0 by rw [← h.trace, Fin.sum_univ_three], ch_zero]
  rw [← lp_eq]
  unfold lp dv
  simp only [Fin.sum_univ_three]
  simp only [Rip.spc, ite_true] at z
  refine S.ext' fun e he => ?_
  have z' := congrArg (ev e he) z
  have t' := congrArg (ev e he) t
  simp only [map_add, map_sub, map_smul, map_mul, map_zero, smul_eq_mul, map_pow, big] at z' t' ⊢
  linear_combination z' + 1 / 2 * ev e he u.A ^ 2 * t'

lemma space_div (o : u.Ok) (O : r.Eqs u) (h : Shape r) : lp' (lp' (r.tk + r.sw)) + lp' (dv (r.hl u)) - (1 / 2 : ℝ) • (u.A ^ 2 * Rip.ch u (dv r.cb)) - lp' (dv r.cb) + lp' (big u r) = 0 := by
  have w : ∀ i : Fin 3, lp' (d i.succ (r.tk + r.sw)) + (1 / 2 : ℝ) • (d i.succ (dv (r.hl u)) + lp' (r.hl u i)) - (1 / 2 : ℝ) • (u.A ^ 2 * Rip.ch u (r.cb i)) - (1 / 2 : ℝ) • (d i.succ (dv r.cb) + lp' (r.cb i)) + d i.succ (big u r) = 0 := fun i => by
    have z : dv (fun j => r.spc u i j) = 0 := by simp only [O.space]; simp [dv]
    have e : (fun j => r.spc u i j) = fun j => d j.succ (d i.succ (r.tk + r.sw)) + (1 / 2 : ℝ) • (d i.succ (r.hl u j) + d j.succ (r.hl u i)) - (1 / 2 : ℝ) • (u.A ^ 2 * Rip.ch u (r.sk j i)) - (1 / 2 : ℝ) • (d i.succ (r.cb j) + d j.succ (r.cb i)) + if j = i then big u r else 0 := by
      funext j; unfold Rip.spc big
      rw [h.symm i j, d_comm i.succ j.succ]; simp only [eq_comm (a := i)]
    have t : dv (fun l : Fin 3 => if l = i then big u r else 0) = d i.succ (big u r) := by
      unfold dv; simp only [apply_ite (d _), map_zero, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
    rw [e, dv_add, dv_sub, dv_sub, dv_add, dv_smul, dv_smul, dv_smul, dv_add, dv_add, dv_time (fun i => d_pow (o.sA i) 2), dv_grad, dv_grad, dv_grad, ch_dv o, ← d_dv, ← d_dv, t] at z
    exact z
  have z : dv (fun i => lp' (d i.succ (r.tk + r.sw)) + (1 / 2 : ℝ) • (d i.succ (dv (r.hl u)) + lp' (r.hl u i)) - (1 / 2 : ℝ) • (u.A ^ 2 * Rip.ch u (r.cb i)) - (1 / 2 : ℝ) • (d i.succ (dv r.cb) + lp' (r.cb i)) + d i.succ (big u r)) = 0 := by simp only [w]; simp [dv]
  rw [dv_add, dv_sub, dv_sub, dv_add, dv_smul, dv_smul, dv_smul, dv_add, dv_add, dv_time (fun i => d_pow (o.sA i) 2), dv_grad, dv_grad, dv_grad, ← lp_dv, ← lp_dv, ← lp_dv, dv_grad, show dv (fun i => Rip.ch u (r.cb i)) = _ from ch_dv o r.cb] at z
  rw [← z]; module

/-! ### the facts of one wave number -/
variable (o : u.Ok) (O : r.Eqs u) (h : Shape r) (B : Tone q r) (hq : q ≠ 0)

lemma Tone.cb (B : Tone q r) (i : Fin 3) : Bt q (r.cb i) := Bt.dv fun l => B.sk l i
lemma Tone.dd (B : Tone q r) : Bt q (dv r.cb) := Bt.dv B.cb
lemma Tone.hl (B : Tone q r) (o : u.Ok) (i : Fin 3) : Bt q (r.hl u i) := ((B.dr i).d 0).add ((B.dr i).time o.sH)
lemma Tone.fl (B : Tone q r) (o : u.Ok) (j : Fin k) (i : Fin 3) : Bt q (r.fl u j i) := (B.dr i).add (((B.v j i).d 0).time fun i => d_pow (o.sA i) 2)
lemma Tone.sp (B : Tone q r) (o : u.Ok) : Bt q (r.sp u) := (((B.sw.d 0).sub (B.tk.time o.sH)).smul _).sub (((Bt.dv B.dr).time fun i => d_pow (o.sI i) 2).smul _)
lemma Tone.sg (B : Tone q r) (o : u.Ok) : Bt q (r.sg u q) := ((Bt.dv B.dr).smul _).neg.sub (((B.dd.d 0).time fun i => d_pow (o.sA i) 2).smul _)

include o O hq
omit O hq in
lemma AI2 (e : Event) (he : e 0 ∈ T) : ev e he u.A ^ 2 * ev e he u.I ^ 2 = 1 := by
  have := congrArg (ev e he) o.AI; simp only [map_mul, map_one] at this; rw [← mul_pow, this, one_pow]
omit O hq in
lemma dA2 : d 0 (u.A ^ 2) = (2 : ℝ) • (u.H * u.A ^ 2) := by
  rw [pow_two, d_mul, o.dA]; refine S.ext' fun e he => ?_; simp only [map_add, map_mul, map_smul, smul_eq_mul]; ring

include B in
/-- S1, the clock's equation -/
lemma S1 : (1 + 3 * u.lam / 2) • (u.H * ((3 : ℝ) • (d 0 (r.psi q) - u.H * r.tk) + qq q • (u.I ^ 2 * r.sg u q))) + qq q • (u.I ^ 2 * r.psi q) = ∑ j, u.g j • (u.I ^ 3 * r.dl j) := by
  have p := (qq_pos hq).ne'
  have s : ∑ j, u.g j • (u.I ^ 3 * r.dl j) = -∑ j, u.g j • (u.I ^ 3 * (dv (r.v j) + (3 : ℝ) • r.sw)) := by
    rw [← Finset.sum_neg_distrib]; exact Finset.sum_congr rfl fun j _ => by unfold Rip.dl; refine S.ext' fun e he => ?_; simp only [map_smul, map_mul, map_neg, smul_eq_mul]; ring
  have z := O.clock
  rw [s]
  rw [B.sw.lp] at z
  generalize ∑ j, u.g j • (u.I ^ 3 * (dv (r.v j) + (3 : ℝ) • r.sw)) = Y at z ⊢
  unfold Rip.sg Rip.psi
  refine S.ext' fun e he => ?_
  have q2 := AI2 o e he
  have z' := congrArg (ev e he) z
  simp only [map_add, map_sub, map_smul, map_mul, map_neg, map_zero, smul_eq_mul, map_pow] at z' ⊢
  linear_combination (norm := (field_simp; ring1)) z' - (1 + 3 * u.lam / 2) * ev e he u.H * (3 / (4 * qq q)) * ev e he (d 0 (dv r.cb)) * q2

omit hq in
/-- the shift's equation, its divergence -/
lemma shift_div : lp' (r.sp u) - (1 / 2 : ℝ) • d 0 (dv r.cb) = ∑ j, (2 * u.g j) • (u.I ^ 3 * dv (r.fl u j)) := by
  have z : dv (fun i => d i.succ (r.sp u) + (1 / 2 : ℝ) • (u.I ^ 2 * (lp' (r.dr i) - d i.succ (dv r.dr))) - (1 / 2 : ℝ) • d 0 (r.cb i)) = dv (fun i => ∑ j, (2 * u.g j) • (u.I ^ 3 * r.fl u j i)) := congrArg dv (funext O.shift)
  have R : dv (fun i => ∑ j, (2 * u.g j) • (u.I ^ 3 * r.fl u j i)) = ∑ j, (2 * u.g j) • (u.I ^ 3 * dv (r.fl u j)) := by
    unfold dv; simp only [map_sum, map_smul, d_time _ (d_pow (o.sI _) 3)]
    rw [Finset.sum_comm]; simp only [Finset.mul_sum, Finset.smul_sum]
  rw [R, dv_sub, dv_add, dv_smul, dv_smul, dv_time (fun i => d_pow (o.sI i) 2), dv_sub, dv_grad, dv_grad, ← lp_dv, ← d_dv, sub_self, mul_zero, smul_zero, add_zero] at z
  exact z

include B in
lemma S2raw : r.sp u + (1 / (2 * qq q)) • d 0 (dv r.cb) = ∑ j, (2 * u.g j) • (u.I ^ 3 * r.U u q j) := by
  have p := (qq_pos hq).ne'
  have z := shift_div o O
  rw [(B.sp o).lp] at z
  have s : ∑ j, (2 * u.g j) • (u.I ^ 3 * r.U u q j) = -((1 / qq q) • ∑ j, (2 * u.g j) • (u.I ^ 3 * dv (r.fl u j))) := by
    rw [Finset.smul_sum, ← Finset.sum_neg_distrib]
    exact Finset.sum_congr rfl fun j _ => by unfold Rip.U; refine S.ext' fun e he => ?_; simp only [map_smul, map_mul, map_neg, map_pow, smul_eq_mul]; ring
  rw [s, ← z]
  refine S.ext' fun e he => ?_
  simp only [map_add, map_sub, map_smul, map_neg, smul_eq_mul]; field_simp; ring

include B in
/-- S2, the shift's equation -/
lemma S2 : (2 + 3 * u.lam) • (d 0 (r.psi q) - u.H * r.tk) + (u.lam * qq q) • (u.I ^ 2 * r.sg u q) = ∑ j, (2 * u.g j) • (u.I ^ 3 * r.U u q j) := by
  have p := (qq_pos hq).ne'
  rw [← S2raw o O B hq]
  unfold Rip.sg Rip.psi Rip.sp
  refine S.ext' fun e he => ?_
  have q2 := AI2 o e he
  simp only [map_add, map_sub, map_smul, map_mul, map_neg, smul_eq_mul, map_pow]
  linear_combination (norm := (field_simp; ring1)) -(u.lam * (3 / (4 * qq q)) * ev e he (d 0 (dv r.cb))) * q2

include B h in
/-- S3, the difference of the potentials -/
lemma S3 : r.tk + r.psi q + d 0 (r.sg u q) + u.H * r.sg u q = 0 := by
  have p := (qq_pos hq).ne'
  have z1 := space_trace O h
  have z2 := space_div o O h
  have bF : Bt q (r.tk + r.sw) := B.tk.add B.sw
  have bh : Bt q (dv (r.hl u)) := Bt.dv (B.hl o)
  have t : big u r = (1 / 3 : ℝ) • (qq q • (r.tk + r.sw) - dv (r.hl u) + dv r.cb) := by
    rw [bF.lp] at z1
    refine S.ext' fun e he => ?_
    have z' := congrArg (ev e he) z1
    simp only [map_add, map_sub, map_smul, map_neg, map_zero, smul_eq_mul] at z' ⊢
    linear_combination 1 / 3 * z'
  have bT : Bt q (big u r) := by rw [t]; exact (((bF.smul _).sub bh).add B.dd).smul _
  have dh : dv (r.hl u) = d 0 (dv r.dr) + u.H * dv r.dr := by
    have : r.hl u = fun i => d 0 (r.dr i) + u.H * r.dr i := rfl
    rw [this, dv_add, dv_time o.sH, ← d_dv]
  rw [bF.lp, map_neg, map_smul, bF.lp, bh.lp, B.dd.lp, bT.lp, t, dh] at z2
  unfold Rip.ch at z2
  rw [B.dd.lp] at z2
  unfold Rip.sg Rip.psi
  rw [map_sub, map_neg, map_smul, map_smul, d_mul, dA2 o]
  refine S.ext' fun e he => ?_
  have q2 := AI2 o e he
  have z' := congrArg (ev e he) z2
  simp only [map_add, map_sub, map_smul, map_mul, map_neg, map_zero, smul_eq_mul, map_pow] at z' ⊢
  linear_combination (norm := (field_simp; ring1)) 3 / (2 * qq q ^ 2) * z' + 3 / (4 * qq q) * ev e he (dv r.cb) * q2

omit o in
include B in
/-- S4, how the momentum changes -/
lemma S4 (j : Fin k) : d 0 (r.U u q j) = -r.tk := by
  have p := (qq_pos hq).ne'
  unfold Rip.U
  rw [map_neg, map_smul, d_dv]
  have : (fun i => d 0 (r.fl u j i)) = fun i : Fin 3 => d i.succ (-r.tk) := funext fun i => by rw [O.bits, map_neg]
  rw [this, dv_grad, map_neg, B.tk.lp, neg_neg, smul_smul, one_div, inv_mul_cancel₀ p, one_smul]

omit O in
/-- S5, how the density changes -/
lemma S5 (j : Fin k) : d 0 (r.dl j) = qq q • (u.I ^ 2 * (r.U u q j - r.sg u q)) - (3 : ℝ) • d 0 (r.psi q) := by
  have p := (qq_pos hq).ne'
  have f : dv (r.fl u j) = dv r.dr + u.A ^ 2 * d 0 (dv (r.v j)) := by
    have : r.fl u j = fun i => r.dr i + u.A ^ 2 * d 0 (r.v j i) := rfl
    rw [this, dv_add, dv_time (fun i => d_pow (o.sA i) 2), ← d_dv]
  unfold Rip.dl Rip.U Rip.sg Rip.psi
  rw [f]
  simp only [map_neg, map_add, map_smul]
  refine S.ext' fun e he => ?_
  have q2 := AI2 o e he
  simp only [map_add, map_sub, map_smul, map_mul, map_neg, smul_eq_mul, map_pow]
  linear_combination (norm := (field_simp; ring1)) (ev e he (d 0 (dv (r.v j))) - 3 / (4 * qq q) * ev e he (d 0 (dv r.cb))) * q2
end
end
end LCC6
