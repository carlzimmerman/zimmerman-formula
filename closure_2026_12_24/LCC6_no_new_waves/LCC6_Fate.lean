import LCC6_Core
import LCC6_Names2
/-! One wave number: the sums over the streams obey a closed law of the first order, lam sg is fixed by them, and where nothing is left of them the ripple is a gravity wave under other names. -/
open Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

section
variable {k : ℕ} {T : Opens ℝ}
namespace Rip
variable (u : Sky k T) (q : Space) (r : Rip k T)
noncomputable def SU : S T := ∑ j, u.g j • r.U u q j
noncomputable def SY : S T := r.SU u q - (∑ j, u.g j) • r.sg u q
noncomputable def SD : S T := (∑ j, u.g j • r.dl j) - (3 : ℝ) • (u.H * r.SU u q)
/-- the other names: of the places, -/
noncomputable def xi (i : Fin 3) : S T := -((1 / qq q) • r.cb i) - (1 / (4 * qq q ^ 2)) • d i.succ (dv r.cb)
/-- and the wave that is left -/
noncomputable def gm (i j : Fin 3) : S T := r.sk i j - (if i = j then (1 / (2 * qq q)) • dv r.cb else 0) - d i.succ (r.xi q j) - d j.succ (r.xi q i)
end Rip

variable {u : Sky k T} {q : Space} {r : Rip k T}
lemma pull (c : Fin k → ℝ) (U : S T) (x : Fin k → S T) : ∑ j, c j • (U * x j) = U * ∑ j, c j • x j := by
  rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun j _ => S.ext' fun e he => by simp only [map_smul, map_mul, smul_eq_mul]; ring

variable (o : u.Ok) (O : r.Eqs u) (h : Shape r) (B : Tone q r) (hq : q ≠ 0)
include o O B hq

lemma s1 : (1 + 3 * u.lam / 2) • (u.H * ((3 : ℝ) • (d 0 (r.psi q) - u.H * r.tk) + qq q • (u.I ^ 2 * r.sg u q))) + qq q • (u.I ^ 2 * r.psi q) = u.I ^ 3 * ∑ j, u.g j • r.dl j := by rw [S1 o O B hq, pull]
lemma s2 : (2 + 3 * u.lam) • (d 0 (r.psi q) - u.H * r.tk) + (u.lam * qq q) • (u.I ^ 2 * r.sg u q) = (2 : ℝ) • (u.I ^ 3 * r.SU u q) := by
  rw [S2 o O B hq, pull]; unfold Rip.SU
  have : ∑ j, (2 * u.g j) • r.U u q j = (2 : ℝ) • ∑ j, u.g j • r.U u q j := by rw [Finset.smul_sum]; exact Finset.sum_congr rfl fun j _ => mul_smul _ _ _
  rw [this]; refine S.ext' fun e he => ?_; simp only [map_mul, map_smul, smul_eq_mul]; ring

lemma G1 : qq q • (r.psi q + u.H * r.sg u q) = u.I * r.SD u q := by
  refine S.ext' fun e he => ?_
  have z1 := congrArg (ev e he) (s1 o O B hq)
  have z2 := congrArg (ev e he) (s2 o O B hq)
  have q2 := AI2 o e he
  unfold Rip.SD
  generalize ∑ j, u.g j • r.dl j = Sd at z1 ⊢
  simp only [map_add, map_sub, map_mul, map_smul, map_pow, smul_eq_mul] at z1 z2 ⊢
  linear_combination ev e he u.A ^ 2 * z1 - 3 / 2 * ev e he u.H * ev e he u.A ^ 2 * z2
    - (qq q * (ev e he (r.psi q) + ev e he u.H * ev e he (r.sg u q)) - ev e he u.I * (ev e he Sd - 3 * (ev e he u.H * ev e he (r.SU u q)))) * q2

omit o in
lemma dSU : d 0 (r.SU u q) = -((∑ j, u.g j) • r.tk) := by
  unfold Rip.SU; rw [map_sum, Finset.sum_smul, ← Finset.sum_neg_distrib]
  exact Finset.sum_congr rfl fun j _ => by rw [map_smul, S4 O B hq, smul_neg]

include h in
lemma G2 : d 0 (r.SY u q) = (∑ j, u.g j) • (r.psi q + u.H * r.sg u q) := by
  unfold Rip.SY; rw [map_sub, map_smul, dSU O B hq]
  refine S.ext' fun e he => ?_
  have z := congrArg (ev e he) (S3 o O h B hq)
  simp only [map_add, map_sub, map_mul, map_smul, map_neg, map_zero, smul_eq_mul] at z ⊢
  linear_combination -(∑ j, u.g j) * z

lemma G3 : (1 + 3 * u.lam / 2) • d 0 (r.SD u q) = ((1 + 3 * u.lam / 2) * qq q) • (u.I ^ 2 * r.SY u q) + (3 / 2 * (∑ j, u.g j) * u.lam * qq q) • (u.I ^ 2 * r.sg u q) := by
  have dSd : d 0 (∑ j, u.g j • r.dl j) = qq q • (u.I ^ 2 * r.SY u q) - (3 * ∑ j, u.g j) • d 0 (r.psi q) := by
    have t : ∀ j, d 0 (u.g j • r.dl j) = qq q • (u.I ^ 2 * (u.g j • r.U u q j - u.g j • r.sg u q)) - u.g j • ((3 : ℝ) • d 0 (r.psi q)) := fun j => by
      rw [map_smul, S5 o hq]; refine S.ext' fun e he => ?_; simp only [map_sub, map_mul, map_smul, smul_eq_mul]; ring
    rw [map_sum, Finset.sum_congr rfl fun j _ => t j, Finset.sum_sub_distrib, ← Finset.smul_sum, ← Finset.mul_sum, Finset.sum_sub_distrib, ← Finset.sum_smul, ← Finset.sum_smul]
    unfold Rip.SY Rip.SU; rw [smul_smul, mul_comm (3 : ℝ)]
  unfold Rip.SD
  rw [map_sub, dSd, map_smul, d_mul, dSU O B hq]
  refine S.ext' fun e he => ?_
  have z2 := congrArg (ev e he) (s2 o O B hq)
  have h1 := congrArg (ev e he) o.dH
  simp only [map_add, map_sub, map_mul, map_smul, map_neg, map_pow, smul_eq_mul] at z2 h1 ⊢
  linear_combination -(3 / 2) * (∑ j, u.g j) * z2 - 3 * ev e he (r.SU u q) * h1

include h in
/-- with lam the clock's potential is fixed by the momentum of the matter -/
lemma lamG : u.lam • (qq q • r.sg u q + (3 : ℝ) • (u.I * r.SU u q)) = 0 := by
  have p := (qq_pos hq).ne'
  have E := congrArg (d 0) (G1 o O B hq)
  rw [map_smul, map_add, d_mul, d_mul, o.dI] at E
  refine S.ext' fun e he => ?_
  have z0 := congrArg (ev e he) E
  have z1 := congrArg (ev e he) (G1 o O B hq)
  have z2 := congrArg (ev e he) (s2 o O B hq)
  have z3 := congrArg (ev e he) (S3 o O h B hq)
  have g3 := congrArg (ev e he) (G3 o O B hq)
  have h1 := congrArg (ev e he) o.dH
  have q2 := AI2 o e he
  have hI : ev e he u.I ≠ 0 := fun h => by rw [h] at q2; norm_num at q2
  have sy : ev e he (r.SY u q) = ev e he (r.SU u q) - (∑ j, u.g j) * ev e he (r.sg u q) := by unfold Rip.SY; rw [map_sub, map_smul, smul_eq_mul]
  simp only [map_add, map_sub, map_mul, map_smul, map_neg, map_pow, map_zero, smul_eq_mul, sy] at z0 z1 z2 z3 g3 h1 ⊢
  have F : (-(1 / 2) * qq q * ev e he u.I ^ 2) * (u.lam * (qq q * ev e he (r.sg u q) + 3 * (ev e he u.I * ev e he (r.SU u q)))) = 0 := by
    linear_combination (1 + 3 * u.lam / 2) * z0 - qq q * (1 + 3 * u.lam / 2) * ev e he u.H * z3 + (1 + 3 * u.lam / 2) * ev e he u.H * z1 - qq q / 2 * z2 - qq q * ev e he (r.sg u q) * h1 + ev e he u.I * g3
  exact (mul_eq_zero.1 F).resolve_left (mul_ne_zero (mul_ne_zero (by norm_num) p) (pow_ne_zero 2 hI))

/-! ### where nothing is left -/

omit o O in
lemma dxi : dv (r.xi q) = -((3 / (4 * qq q)) • dv r.cb) := by
  have p := (qq_pos hq).ne'
  have : r.xi q = fun i => (-(1 / qq q)) • r.cb i - (1 / (4 * qq q ^ 2)) • d i.succ (dv r.cb) := by funext i; unfold Rip.xi; rw [neg_smul]
  rw [this, dv_sub, dv_smul, dv_smul, dv_grad, B.dd.lp]
  refine S.ext' fun e he => ?_
  simp only [map_sub, map_smul, map_neg, smul_eq_mul]; field_simp; ring

omit o O in
include h in
lemma gm_flat : Flatw (r.gm q) := by
  have p := (qq_pos hq).ne'
  have x := dxi B hq
  refine ⟨fun i j => ?_, ?_, fun i => ?_⟩
  · unfold Rip.gm; rw [h.symm i j]; simp only [eq_comm (a := i)]; abel
  · have t := h.trace
    rw [show dv (r.xi q) = d (0 : Fin 3).succ (r.xi q 0) + d (1 : Fin 3).succ (r.xi q 1) + d (2 : Fin 3).succ (r.xi q 2) from Fin.sum_univ_three _] at x
    rw [Fin.sum_univ_three] at t ⊢
    unfold Rip.gm
    simp only [ite_true]
    refine S.ext' fun e he => ?_
    have x' := congrArg (ev e he) x
    have t' := congrArg (ev e he) t
    simp only [map_add, map_sub, map_smul, map_neg, map_zero, smul_eq_mul] at x' t' ⊢
    linear_combination (norm := (field_simp; ring1)) t' - 2 * x'
  · have bx : Bt q (r.xi q i) := ((B.cb i).smul _).neg.sub ((B.dd.d _).smul _)
    have t : dv (fun l : Fin 3 => if l = i then (1 / (2 * qq q)) • dv r.cb else 0) = (1 / (2 * qq q)) • d i.succ (dv r.cb) := by
      unfold dv; simp only [apply_ite (d _), map_zero, Finset.sum_ite_eq', Finset.mem_univ, ite_true, map_smul]
    have e : (fun l => r.gm q l i) = fun l => ((r.sk l i - if l = i then (1 / (2 * qq q)) • dv r.cb else 0) - d l.succ (r.xi q i)) - d i.succ (r.xi q l) := rfl
    rw [e, dv_sub, dv_sub, dv_sub, t, dv_grad, ← d_dv, x, bx.lp, map_neg, map_smul, show dv (fun l => r.sk l i) = r.cb i from rfl]
    unfold Rip.xi
    refine S.ext' fun e he => ?_
    simp only [map_sub, map_smul, map_neg, map_zero, smul_eq_mul]; field_simp; ring

include h in
theorem finish (hs : u.lam • r.sg u q = 0) (hp : r.psi q + u.H * r.sg u q = 0) (hf : ∀ j i, r.fl u j i = d i.succ (r.sg u q)) (hd : ∀ j, r.dl j = (3 : ℝ) • (u.H * r.sg u q)) :
    Named u (r.xi q) (-r.sg u q) (r.gm q) r ∧ Even1 u (-r.sg u q) ∧ (∀ i j, Rip.ch u (r.gm q i j) = 0) ∧ (∀ j i, d 0 (r.v j i + r.xi q i) = 0) ∧ ∀ j, dv (r.v j) + dv (r.xi q) = 0 := by
  have p := (qq_pos hq).ne'
  have x := dxi B hq
  have F := gm_flat h B hq
  have Ev : Even1 u (-r.sg u q) := by
    rcases smul_eq_zero.1 hs with l | l
    · exact Or.inl l
    · right; intro i; rw [l]; simp
  -- the shift
  have hU : ∀ j, r.U u q j = r.sg u q := fun j => by
    unfold Rip.U
    have : r.fl u j = fun i : Fin 3 => d i.succ (r.sg u q) := funext (hf j)
    rw [this, dv_grad, (B.sg o).lp]; refine S.ext' fun e he => ?_; simp only [map_smul, map_neg, smul_eq_mul]; field_simp
  have sh : ∀ i : Fin 3, r.dr i = u.A ^ 2 * d 0 (r.xi q i) + d i.succ (r.sg u q) := fun i => by
    have z1 := O.shift i
    have z2 := congrArg (d i.succ) (S2raw o O B hq)
    simp only [hf, hU] at z1 z2
    rw [pull, ← Finset.sum_smul] at z1 z2
    rw [map_add, map_smul, d_time _ (d_pow (o.sI i) 3), map_smul, d_comm i.succ 0] at z2
    rw [(B.dr i).lp] at z1
    have xd : d 0 (r.xi q i) = -((1 / qq q) • d 0 (r.cb i)) - (1 / (4 * qq q ^ 2)) • d 0 (d i.succ (dv r.cb)) := by unfold Rip.xi; rw [map_sub, map_neg, map_smul, map_smul]
    have sd : d i.succ (r.sg u q) = -((1 / qq q) • d i.succ (dv r.dr)) - (3 / (4 * qq q ^ 2)) • (u.A ^ 2 * d 0 (d i.succ (dv r.cb))) := by
      unfold Rip.sg; rw [map_sub, map_neg, map_smul, map_smul, d_time _ (d_pow (o.sA i) 2), d_comm i.succ 0]
    rw [← z2] at z1
    rw [xd, sd]
    refine S.ext' fun e he => ?_
    have z := congrArg (ev e he) z1
    have q2 := AI2 o e he
    simp only [map_add, map_sub, map_smul, map_mul, map_neg, map_pow, smul_eq_mul] at z ⊢
    linear_combination (norm := (field_simp; ring1)) -(2 / qq q) * ev e he u.A ^ 2 * z - (ev e he (r.dr i) + 1 / qq q * ev e he (d i.succ (dv r.dr))) * q2
  have N : Named u (r.xi q) (-r.sg u q) (r.gm q) r := by
    refine ⟨?_, fun i => by rw [sh, map_neg]; ring, ?_, fun i j => ?_⟩
    · have z := S3 o O h B hq
      rw [map_neg]
      refine S.ext' fun e he => ?_
      have z' := congrArg (ev e he) z
      have p' := congrArg (ev e he) hp
      simp only [map_add, map_mul, map_neg, map_zero] at z' p' ⊢
      linear_combination z' - p'
    · rw [x]
      refine S.ext' fun e he => ?_
      have p' := congrArg (ev e he) hp
      unfold Rip.psi at p'
      simp only [map_add, map_mul, map_smul, map_neg, map_zero, smul_eq_mul] at p' ⊢
      linear_combination (norm := (field_simp; ring1)) p'
    · rw [x]; unfold Rip.gm
      refine S.ext' fun e he => ?_
      split_ifs
      · simp only [map_add, map_sub, map_smul, map_neg, smul_eq_mul]; field_simp; ring
      · simp only [map_add, map_sub, map_zero]; ring
  refine ⟨N, Ev, fun i j => ?_, fun j i => ?_, fun j => ?_⟩
  · have z := n_space o N F Ev i j
    rw [O.space] at z
    refine S.ext' fun e he => ?_
    have z' := congrArg (ev e he) z
    have q2 := AI2 o e he
    simp only [map_mul, map_smul, map_neg, map_zero, map_pow, smul_eq_mul] at z' ⊢
    linear_combination 2 * ev e he u.I ^ 2 * z' - ev e he (Rip.ch u (r.gm q i j)) * q2
  · have z := hf j i
    unfold Rip.fl at z
    rw [sh] at z
    refine S.ext' fun e he => ?_
    have z' := congrArg (ev e he) z
    have q2 := AI2 o e he
    simp only [map_add, map_mul, map_zero, map_pow] at z' ⊢
    linear_combination ev e he u.I ^ 2 * z' - (ev e he (d 0 (r.v j i)) + ev e he (d 0 (r.xi q i))) * q2
  · have z := hd j
    unfold Rip.dl at z
    rw [x]
    refine S.ext' fun e he => ?_
    have z' := congrArg (ev e he) z
    have p' := congrArg (ev e he) hp
    unfold Rip.psi at p'
    simp only [map_add, map_mul, map_smul, map_neg, map_zero, smul_eq_mul] at z' p' ⊢
    linear_combination (norm := (field_simp; ring1)) -z' - 3 * p'
end
end LCC6
