import LCC13_A2
/-! Two motions in one state: what the state tells at once; then the even numbers, the push's energy, its flux where it acts. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}

section same
variable (s : Same t S S')
include s
lemma s_root {e : Event} (he : e 0 = t) : S'.root e = S.root e := by unfold Story.root; rw [s.shape e he]
lemma s_q {e : Event} (he : e 0 = t) : S'.q e = S.q e := by unfold Story.q; rw [s.shape e he]
lemma s_mb {e : Event} (he : e 0 = t) : S'.mb e = S.mb e := by unfold Story.mb; rw [s_q s he, s.bend e he]
lemma s_grow {e : Event} (he : e 0 = t) : S'.grow e = S.grow e := by rw [grow_tr, grow_tr, s_mb s he]
lemma s_kk {e : Event} (he : e 0 = t) : S'.kk e = S.kk e := by unfold Story.kk; rw [s_mb s he]
lemma s_spot (j : Fin k) {e : Event} (he : e 0 = t) : spot (S'.F.v j) e = spot (S.F.v j) e := by unfold spot; rw [s.spots j e he]
lemma s_bulk : bulk A t S' = bulk A t S := Sum_congr fun _ he => s_root s he
lemma s_calm : calm K A t S' = calm K A t S := by unfold calm; rw [s_bulk s]
lemma s_charge : charge K A t S' = charge K A t S := by unfold charge; rw [s_bulk s]
lemma s_mass : mass K A t S' = mass K A t S := by unfold mass; rw [s_bulk s]
variable (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J)
include M M' ht
lemma s_sD {e : Event} (he : e 0 = t) (i : Fin 3) : sD S'.h e i.succ = sD S.h e i.succ := by
  funext a b
  exact D_slice (fun e he => (th M' ht a b).d he) (fun e he => (th M ht a b).d he) (fun e he => by rw [s.shape e he]) i he
lemma s_L3 {e : Event} (he : e 0 = t) : L3 (S'.q e) (sD S'.h e) = L3 (S.q e) (sD S.h e) := by
  rw [s_q s he, ← LCC11.L3_tail, ← LCC11.L3_tail (S.q e) (sD S.h e)]; simp only [s_sD s M M' ht he]
lemma s_Fl {e : Event} (he : e 0 = t) (i : Fin 3) : Fl (S'.q e) (sD S'.h e) i = Fl (S.q e) (sD S.h e) i := by
  rw [s_q s he, ← LCC11.Fl_tail, ← LCC11.Fl_tail (S.q e) (sD S.h e)]; simp only [s_sD s M M' ht he]
lemma s_gam (j : Fin k) {e : Event} (he : e 0 = t) : S'.gam j e = S.gam j e := by
  rw [gam_is M (by rwa [he]) j, gam_is M' (by rwa [he]) j, s_spot s j he, s.shape (spot (S.F.v j) e) he, s.speed j e he]
end same

section state
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J) (s : Same t S S')
include oJ hA hK M M' ht s
theorem s_nu {e : Event} (he : e 0 = t) : S'.F.nu e = S.F.nu e := by rw [nu_num oJ hA hK M ht he, nu_num oJ hA hK M' ht he, s_calm s]
theorem s_mu {e : Event} (he : e 0 = t) : S'.F.mu e = S.F.mu e := by rw [mu_num oJ hA hK M ht he, mu_num oJ hA hK M' ht he, s_charge s]
/-- the push's energy is told by the state -/
theorem s_W {e : Event} (he : e 0 = t) : S'.W w e = S.W w e := by
  have r := (troot M ht).fn; have W := fW M ht; have W' := fW M' ht
  have f : Fn A t fun e => S.root e * (S'.W w e - S.W w e) := by fn
  have z := quiet hA f.c f.g (fun φ hφ gφ => by
    have T : Test A t φ := .ofs hφ gφ
    have a := energy_eq oJ hA hK M ht T
    have b := energy_eq oJ hA hK M' ht T
    have l : Sum A t (fun e => S'.root e * (φ e * L3 (S'.q e) (sD S'.h e) - ∑ i : Fin 3, D i.succ φ e * Fl (S'.q e) (sD S'.h e) i)) = Sum A t (fun e => S.root e * (φ e * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ φ e * Fl (S.q e) (sD S.h e) i)) :=
      Sum_congr fun e he => by simp only [s_root s he, s_L3 s M M' ht he, s_Fl s M M' ht he]
    have m : ∀ j, Sum A t (fun e => (K j).M (place e) * S'.gam j e * φ (spot (S'.F.v j) e)) = Sum A t fun e => (K j).M (place e) * S.gam j e * φ (spot (S.F.v j) e) := fun j =>
      Sum_congr fun e he => by rw [s_gam s M M' ht j he, s_spot s j he]
    rw [l, a] at b; simp only [m] at b
    have q := (tkk M ht).fn; have g := (tgrow M ht).fn; have p := T.fn
    have c : Sum A t (fun e => S'.root e * φ e * (S'.kk e - S'.grow e ^ 2 + 2 * w.Lam + 16 * Real.pi * w.c.G * S'.W w e))
        = Sum A t (fun e => S.root e * φ e * (S.kk e - S.grow e ^ 2 + 2 * w.Lam + 16 * Real.pi * w.c.G * S.W w e)) + 16 * Real.pi * w.c.G * Sum A t fun e => S.root e * (S'.W w e - S.W w e) * φ e := by
      rw [← Sum_mul, ← SFadd (by fn) (by fn)]
      exact Sum_congr fun e he => by rw [s_root s he, s_kk s he, s_grow s he]; ring
    rw [c] at b
    have G0 := w.c.hG; have pi := Real.pi_pos
    have : 16 * Real.pi * w.c.G * Sum A t (fun e => S.root e * (S'.W w e - S.W w e) * φ e) = 0 := by linarith
    exact (mul_eq_zero.1 this).resolve_left (by positivity)) e he
  have := (mul_eq_zero.1 z).resolve_left (root_pos M (by rwa [he])).ne'
  linarith
/-- the flux's size is told where the push acts; if not told, the push does not act in either -/
theorem s_p {e : Event} (he : e 0 = t) : S'.p e = S.p e ∨ (S'.p e ≤ door (w.par (S.F.mu e)) ∧ S.p e ≤ door (w.par (S.F.mu e))) := by
  have a := s_W oJ hA hK M M' ht s he
  have b : S'.W w e = (w.par (S'.F.mu e)).W (S'.p e) := (Wr_eq w _ _).symm
  have c : S.W w e = (w.par (S.F.mu e)).W (S.p e) := (Wr_eq w _ _).symm
  rw [b, c, s_mu oJ hA hK M M' ht s he] at a
  exact W_inj _ p_nonneg' p_nonneg' a
theorem s_pull {e : Event} (he : e 0 = t) : S'.pull w e = S.pull w e := by
  unfold Story.pull; rw [s_mu oJ hA hK M M' ht s he]
  rcases s_p oJ hA hK M M' ht s he with h | ⟨h, h'⟩
  · rw [h]
  · rw [LCC9.slope_under _ h, LCC9.slope_under _ h']
theorem s_H {e : Event} (he : e 0 = t) : S'.H w e = S.H w e := by
  have a : S'.pull w e * S'.p e = S.pull w e * S.p e := by
    rcases s_p oJ hA hK M M' ht s he with h | ⟨_, h'⟩
    · rw [h, s_pull oJ hA hK M M' ht s he]
    · have z : S.pull w e = 0 := LCC9.slope_under _ h'
      rw [s_pull oJ hA hK M M' ht s he, z, zero_mul, zero_mul]
  unfold Story.H; rw [a, s_W oJ hA hK M M' ht s he]
/-- the flux is told where the push acts -/
theorem s_P {e : Event} (he : e 0 = t) (a : S.pull w e ≠ 0) : S'.F.P e = S.F.P e := by
  have r := (troot M ht).fn; have nu := (tnu M ht).fn; have P := fP M ht; have P' := fP M' ht; have Y' := (tY M' ht).fn; have dY := fun i : Fin 3 => (tY M' ht).dfn i.succ
  have c := charge_eq oJ hA hK M ht (tY M' ht)
  have c' := charge_eq oJ hA hK M' ht (tY M' ht)
  have m : ∀ j, Sum A t (fun e => (K j).m (place e) * (K j).f * S'.Y (spot (S'.F.v j) e)) = Sum A t fun e => (K j).m (place e) * (K j).f * S'.Y (spot (S.F.v j) e) := fun j =>
    Sum_congr fun e he => by rw [s_spot s j he]
  simp only [m] at c'
  rw [← c] at c'
  -- what the slopes of Y' make of it
  have key : ∀ e, e 0 = t → S'.root e * (∑ i, S'.F.P e i * D i.succ S'.Y e + S'.F.nu e * S'.Y e) - S.root e * (∑ i, S.F.P e i * D i.succ S'.Y e + S.F.nu e * S'.Y e)
      = S.root e * S'.N e * (S.pull w e / S'.p e) * (S'.p e ^ 2 - bil (S.h e) (S.F.P e) (S'.F.P e)) := fun e he => by
    have hJ : e 0 ∈ J := by rwa [he]
    have H := M.h.2 e hJ
    have l1 : ∑ i, S'.F.P e i * ∑ l, S.h e i l * S'.F.P e l = S'.p e ^ 2 := by
      rw [p_sq (M'.h.2 e hJ), s.shape e he, bil_low]; simp only [fun i l => M.symm hJ i l]
    have l2 : ∑ i, S.F.P e i * ∑ l, S.h e i l * S'.F.P e l = bil (S.h e) (S.F.P e) (S'.F.P e) := by
      rw [bil_comm (M.symm hJ), bil_low]; simp only [fun i l => M.symm hJ i l]
    have o : ∀ Q : Space, ∑ i, Q i * D i.succ S'.Y e = S'.N e * (S.pull w e / S'.p e) * ∑ i, Q i * ∑ l, S.h e i l * S'.F.P e l := fun Q => by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by
        rw [push_eq oJ hA hK M' hJ i, s_pull oJ hA hK M M' ht s he, s.shape e he]; ring
    rw [o, o, l1, l2, s_root s he, s_nu oJ hA hK M M' ht s he]; ring
  have z : Sum A t (fun e => S'.root e * (∑ i, S'.F.P e i * D i.succ S'.Y e + S'.F.nu e * S'.Y e) - S.root e * (∑ i, S.F.P e i * D i.succ S'.Y e + S.F.nu e * S'.Y e)) = 0 := by
    have r' := (troot M' ht).fn; have nu' := (tnu M' ht).fn
    rw [SFsub (by fn) (by fn), c', sub_self]
  -- never below zero
  have pp : ∀ e, e 0 = t → S.pull w e ≠ 0 → S'.p e = S.p e ∧ 0 < S.p e ∧ 0 < S.pull w e := fun e he a => by
    have a' := lt_of_le_of_ne pull_nonneg a.symm
    have q : ¬ S.p e ≤ door (w.par (S.F.mu e)) := fun h => a (LCC9.slope_under _ h)
    refine ⟨(s_p oJ hA hK M M' ht s he).resolve_right fun h => q h.2, (LCC9.door_pos _).trans (not_le.1 q), a'⟩
  have pos : ∀ e, e 0 = t → 0 ≤ S.root e * S'.N e * (S.pull w e / S'.p e) * (S'.p e ^ 2 - bil (S.h e) (S.F.P e) (S'.F.P e)) := fun e he => by
    have hJ : e 0 ∈ J := by rwa [he]
    by_cases a : S.pull w e = 0
    · rw [a]; simp
    · obtain ⟨u, v, x⟩ := pp e he a
      have H := M.h.2 e hJ
      have cs := bil_cs H (S.F.P e) (S'.F.P e)
      have e2 := p_sq (M'.h.2 e hJ); rw [s.shape e he] at e2
      rw [← p_sq H, ← e2, u] at cs
      have : bil (S.h e) (S.F.P e) (S'.F.P e) ≤ S.p e ^ 2 := by nlinarith [abs_le_of_sq_le_sq' (cs.trans_eq (by ring : _ = (S.p e ^ 2) ^ 2)) (sq_nonneg _)]
      have r0 := root_pos M hJ; have n0 := M'.N.2 e hJ
      rw [u]; exact mul_nonneg (by positivity) (by linarith)
  have f : Fn A t fun e => S'.root e * (∑ i, S'.F.P e i * D i.succ S'.Y e + S'.F.nu e * S'.Y e) - S.root e * (∑ i, S.F.P e i * D i.succ S'.Y e + S.F.nu e * S'.Y e) := by
    have r' := (troot M' ht).fn; have nu' := (tnu M' ht).fn
    fn
  have zz := Sum_zero hA f.c f.g (fun e he => by rw [key e he]; exact pos e he) z e he
  rw [key e he] at zz
  have hJ : e 0 ∈ J := by rwa [he]
  obtain ⟨u, v, x⟩ := pp e he a
  have r0 := root_pos M hJ; have n0 := M'.N.2 e hJ
  have H := M.h.2 e hJ
  have b := (mul_eq_zero.1 zz).resolve_left (by rw [u]; positivity)
  have d := bil_sub (real_symm H) (S'.F.P e) (S.F.P e)
  have e2 := p_sq (M'.h.2 e hJ); rw [s.shape e he] at e2
  rw [← p_sq H, ← e2, bil_comm (real_symm H) (S'.F.P e) (S.F.P e), u] at d
  rw [u] at b
  have d0 := bil_zero H (d.trans (by linarith))
  ext i; have := congrFun d0 i; simp only [Pi.zero_apply] at this; linarith
end state
end LCC13
