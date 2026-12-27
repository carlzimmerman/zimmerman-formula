import LCC13_A4
/-! The clock's rate again, for two motions of which less is known to be the same: shape, places, speeds, and of the bending only k_ij k^ij and k^2. The proofs are those of LCC13_A3 and LCC13_A4, word for word but for the two places where they read the bending. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump

/-- the same shape, places and speeds; nothing is said of the bending -/
structure Near {k : ℕ} (t : ℝ) (S S' : Story k) : Prop where
  shape : ∀ e, e 0 = t → S'.h e = S.h e
  spots : ∀ j e, e 0 = t → S'.F.v j e = S.F.v j e
  speed : ∀ j e, e 0 = t → S'.speed j e = S.speed j e
/-- all that the equations of energy, charge, push and clock read of a state -/
structure Alike {k : ℕ} (t : ℝ) (S S' : Story k) : Prop extends Near t S S' where
  kk : ∀ e, e 0 = t → S'.kk e = S.kk e
  sq : ∀ e, e 0 = t → S'.grow e ^ 2 = S.grow e ^ 2

namespace Alike
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}

section same
variable (s : Near t S S')
include s
lemma s_root {e : Event} (he : e 0 = t) : S'.root e = S.root e := by unfold Story.root; rw [s.shape e he]
lemma s_q {e : Event} (he : e 0 = t) : S'.q e = S.q e := by unfold Story.q; rw [s.shape e he]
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
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J) (s : Alike t S S')
include oJ hA hK M M' ht s
theorem s_nu {e : Event} (he : e 0 = t) : S'.F.nu e = S.F.nu e := by rw [nu_num oJ hA hK M ht he, nu_num oJ hA hK M' ht he, s_calm s.toNear]
theorem s_mu {e : Event} (he : e 0 = t) : S'.F.mu e = S.F.mu e := by rw [mu_num oJ hA hK M ht he, mu_num oJ hA hK M' ht he, s_charge s.toNear]
/-- the push's energy is told by the state -/
theorem s_W {e : Event} (he : e 0 = t) : S'.W w e = S.W w e := by
  have r := (troot M ht).fn; have W := fW M ht; have W' := fW M' ht
  have f : Fn A t fun e => S.root e * (S'.W w e - S.W w e) := by fn
  have z := quiet hA f.c f.g (fun φ hφ gφ => by
    have T : Test A t φ := .ofs hφ gφ
    have a := energy_eq oJ hA hK M ht T
    have b := energy_eq oJ hA hK M' ht T
    have l : Sum A t (fun e => S'.root e * (φ e * L3 (S'.q e) (sD S'.h e) - ∑ i : Fin 3, D i.succ φ e * Fl (S'.q e) (sD S'.h e) i)) = Sum A t (fun e => S.root e * (φ e * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ φ e * Fl (S.q e) (sD S.h e) i)) :=
      Sum_congr fun e he => by simp only [s_root s.toNear he, s_L3 s.toNear M M' ht he, s_Fl s.toNear M M' ht he]
    have m : ∀ j, Sum A t (fun e => (K j).M (place e) * S'.gam j e * φ (spot (S'.F.v j) e)) = Sum A t fun e => (K j).M (place e) * S.gam j e * φ (spot (S.F.v j) e) := fun j =>
      Sum_congr fun e he => by rw [s_gam s.toNear M M' ht j he, s_spot s.toNear j he]
    rw [l, a] at b; simp only [m] at b
    have q := (tkk M ht).fn; have g := (tgrow M ht).fn; have p := T.fn
    have c : Sum A t (fun e => S'.root e * φ e * (S'.kk e - S'.grow e ^ 2 + 2 * w.Lam + 16 * Real.pi * w.c.G * S'.W w e))
        = Sum A t (fun e => S.root e * φ e * (S.kk e - S.grow e ^ 2 + 2 * w.Lam + 16 * Real.pi * w.c.G * S.W w e)) + 16 * Real.pi * w.c.G * Sum A t fun e => S.root e * (S'.W w e - S.W w e) * φ e := by
      rw [← Sum_mul, ← SFadd (by fn) (by fn)]
      exact Sum_congr fun e he => by rw [s_root s.toNear he, s.kk e he, s.sq e he]; ring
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
    Sum_congr fun e he => by rw [s_spot s.toNear j he]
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
    rw [o, o, l1, l2, s_root s.toNear he, s_nu oJ hA hK M M' ht s he]; ring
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

section clock
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J) (s : Alike t S S')
include oJ hA hK M M' ht s
/-- the push's potentials slope alike, but for the clocks -/
theorem s_dY {e : Event} (he : e 0 = t) (i : Fin 3) : D i.succ S'.Y e = S'.N e / S.N e * D i.succ S.Y e := by
  have hJ : e 0 ∈ J := by rwa [he]
  have n0 := M.N.2 e hJ
  rw [push_eq oJ hA hK M hJ, push_eq oJ hA hK M' hJ, s_pull oJ hA hK M M' ht s he]
  by_cases a : S.pull w e = 0
  · rw [a]; simp
  · have P := s_P oJ hA hK M M' ht s he a
    have p : S'.p e = S.p e := by unfold Story.p; rw [P, s.shape e he]
    rw [P, p, s.shape e he]; field_simp

theorem s_clock {lo hi d C : ℝ} (pc : Pace A t S S') (R : Reach w K A t S lo hi d C) {e : Event} (he : e 0 = t) : S'.N e = S.N e := by
  obtain ⟨⟨l0, rate⟩, dep, grows, long, thin⟩ := R
  have G0 := w.c.hG; have pi := Real.pi_pos
  have inJ : ∀ {e : Event}, e 0 = t → e 0 ∈ J := fun h => by rwa [h]
  have r0 : ∀ e, e 0 = t → 0 < S.root e := fun e he => root_pos M (inJ he)
  have n0 : ∀ e, e 0 = t → 0 < S.N e := fun e he => M.N.2 e (inJ he)
  have r := (troot M ht).fn; have n := (tN M ht).fn; have n' := (tN M' ht).fn; have y := (tY M ht).fn; have y' := (tY M' ht).fn
  have nu := (tnu M ht).fn; have q := fun i j => (tq M ht i j).fn
  have b := bulk_pos hA M ht
  let g : Event → ℝ := fun e => S'.N e / S.N e
  have Tg : Test A t g := (tN M' ht).div (tN M ht) fun e he => (n0 e he).ne'
  have gN : ∀ e, e 0 = t → S'.N e = g e * S.N e := fun e he => (div_mul_cancel₀ _ (n0 e he).ne').symm
  let χ : Event → ℝ := fun e => S'.N e - S.N e
  have Tχ : Test A t χ := (tN M' ht).sub (tN M ht)
  let ψ : Event → ℝ := fun e => g e * χ e
  have Tψ : Test A t ψ := Tg.mul Tχ
  let f : Event → ℝ := fun e => g e * S.Y e - S'.Y e
  have Tf : Test A t f := (Tg.mul (tY M ht)).sub (tY M' ht)
  have fg := Tg.fn; have fχ := Tχ.fn; have fψ := Tψ.fn; have ff := Tf.fn; have dg := fun i : Fin 3 => Tg.dfn i.succ
  have dN := fun i : Fin 3 => (tN M ht).dfn i.succ; have dN' := fun i : Fin 3 => (tN M' ht).dfn i.succ
  have dχ := fun i : Fin 3 => Tχ.dfn i.succ; have dψ := fun i : Fin 3 => Tψ.dfn i.succ
  have DN' : ∀ e, e 0 = t → ∀ i : Fin 3, D i.succ S'.N e = D i.succ g e * S.N e + g e * D i.succ S.N e := fun e he i => by
    rw [D_slice (fun e he => (tN M' ht).d he) (fun e he => (Tg.mul (tN M ht)).d he) gN i he, Tg.D_mul (tN M ht) i.succ he]
  have Dχ : ∀ e, e 0 = t → ∀ i : Fin 3, D i.succ χ e = D i.succ S'.N e - D i.succ S.N e := fun e he i => (tN M' ht).D_sub (tN M ht) i.succ he
  have Dψ : ∀ e, e 0 = t → ∀ i : Fin 3, D i.succ ψ e = D i.succ g e * χ e + g e * D i.succ χ e := fun e he i => Tg.D_mul Tχ i.succ he
  have Df : ∀ e, e 0 = t → ∀ i : Fin 3, D i.succ f e = S.Y e * D i.succ g e := fun e he i => by
    have a := (Tg.mul (tY M ht)).D_sub (tY M' ht) i.succ he
    rw [Tg.D_mul (tY M ht) i.succ he, s_dY oJ hA hK M M' ht s he] at a
    refine a.trans ?_; ring
  -- the two equations of the clock's rate
  have E := clock_eq oJ hA hK M ht Tψ
  have E' := clock_eq oJ hA hK M' ht Tχ
  set X := Sum A t fun e => S.root e * ((g e - 1) ^ 2 * S.N e) with hX
  set V := Sum A t fun e => S.root e * (S.N e ^ 2 * bil (S.q e) (fun i => D i.succ g e) (fun i => D i.succ g e)) with hV
  set I := Sum A t fun e => S.root e * (χ e * f e) with hI
  have t0 : Sum A t (fun e => S.root e * χ e) = 0 := by
    have p : Sum A t (fun e => S'.root e * S'.N e) = Sum A t fun e => S.root e * S.N e := pc
    rw [Sum_congr (g := fun e => S.root e * S'.N e) fun e he => by rw [s_root s.toNear he]] at p
    rw [Sum_congr (g := fun e => S.root e * S'.N e - S.root e * S.N e) fun e _ => mul_sub _ _ _, SFsub (by fn) (by fn), p, sub_self]
  have t0' : Sum A t (fun e => S'.root e * χ e) = 0 := by rw [← t0]; exact Sum_congr fun e he => by rw [s_root s.toNear he]
  have t1 : Sum A t (fun e => S.root e * ψ e) = X := by
    rw [Sum_congr (g := fun e => S.root e * ((g e - 1) ^ 2 * S.N e) + S.root e * χ e) fun e he => by simp only [ψ, χ, gN e he]; ring, SFadd (by fn) (by fn), t0, add_zero]
  have t2 : Sum A t (fun e => S'.root e * ∑ i : Fin 3, ∑ j : Fin 3, S'.q e i j * D i.succ S'.N e * D j.succ χ e) = Sum A t (fun e => S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ ψ e) + V := by
    rw [hV, ← SFadd (by fn) (by unfold bil; fn)]
    refine Sum_congr fun e he => ?_
    have k := clock_alg (qi_symm (M.symm (inJ he))) (fun i => D i.succ S.N e) (fun i => D i.succ g e) (g e) (S.N e)
    rw [s_root s.toNear he, s_q s.toNear he, ← mul_add]; congr 1
    simp only [Dψ e he, Dχ e he, DN' e he]
    rw [show χ e = g e * S.N e - S.N e by simp only [χ, gN e he]]
    exact eq_add_of_sub_eq' k
  have t3 : Sum A t (fun e => S'.root e * S'.N e * χ e * (S'.kk e - w.Lam)) = Sum A t (fun e => S.root e * S.N e * ψ e * (S.kk e - w.Lam)) :=
    Sum_congr fun e he => by rw [s_root s.toNear he, s.kk e he, gN e he]; simp only [ψ]; ring
  have t4 : ∀ j, Sum A t (fun e => (K j).M (place e) * (2 * S'.gam j e - 1 / S'.gam j e) * (S'.N (spot (S'.F.v j) e) * χ (spot (S'.F.v j) e))) = Sum A t (fun e => (K j).M (place e) * (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * ψ (spot (S.F.v j) e))) := fun j =>
    Sum_congr fun e he => by rw [s_gam s.toNear M M' ht j he, s_spot s.toNear j he, gN (spot (S.F.v j) e) he]; simp only [ψ]; ring
  have t5 : Sum A t (fun e => S'.root e * S'.F.nu e * S'.Y e * χ e) = Sum A t (fun e => S.root e * S.F.nu e * S.Y e * ψ e) - calm K A t S * I := by
    rw [hI, ← Sum_mul, ← SFsub (by fn) (by fn)]
    refine Sum_congr fun e he => ?_
    rw [s_root s.toNear he, s_nu oJ hA hK M M' ht s he, nu_num oJ hA hK M ht he]; simp only [ψ, f]; ring
  have t6 : Sum A t (fun e => S'.root e * S'.N e * S'.H w e * χ e) = Sum A t (fun e => S.root e * S.N e * S.H w e * ψ e) :=
    Sum_congr fun e he => by rw [s_root s.toNear he, s_H oJ hA hK M M' ht s he, gN e he]; simp only [ψ]; ring
  rw [t0', t2, t3, t5, t6, Finset.sum_congr rfl fun j _ => t4 j] at E'
  rw [t1] at E
  have main : 2 * V + S.c1 w t * X = 24 * Real.pi * w.c.G * calm K A t S * I := by linarith
  -- the mean of f taken off
  let c : ℝ := Sum A t (fun e => S.root e * f e) / bulk A t S
  have hc : Sum A t (fun e => S.root e * (f e - c)) = 0 := by
    rw [Sum_congr (g := fun e => S.root e * f e - c * S.root e) fun e _ => by ring, SFsub (by fn) (by fn), Sum_mul]
    exact sub_eq_zero.2 (div_mul_cancel₀ _ b.ne').symm
  have hI' : I = Sum A t fun e => S.root e * (χ e * (f e - c)) := by
    rw [Sum_congr (g := fun e => S.root e * (χ e * f e) - c * (S.root e * χ e)) fun e _ => by ring, SFsub (by fn) (by fn), Sum_mul, t0, mul_zero, sub_zero]
  have L : Sum A t (fun e => S.root e * (f e - c) ^ 2) ≤ C ^ 2 * Sum A t fun e => S.root e * bil (S.q e) (fun i => D i.succ (fun e => f e - c) e) (fun i => D i.succ (fun e => f e - c) e) :=
    long (fun e => f e - c) (Tf.sub (Test.const c)).c1 (Tf.sub (Test.const c)).glue hc
  have d0 : 0 ≤ d := by have := dep (Fin.cons t 0) (Fin.cons t 0) rfl rfl; linarith
  have qpos : ∀ e, e 0 = t → ∀ u, 0 ≤ bil (S.q e) u u := fun e he u => bil_nonneg (real_qi (M.h.2 e (inJ he))) u
  have cs := Sum_cs r (fun e he => (r0 e he).le) fχ (ff.sub (Fn.const c))
  rw [← hI'] at cs
  have LV : lo ^ 2 * Sum A t (fun e => S.root e * bil (S.q e) (fun i => D i.succ (fun e => f e - c) e) (fun i => D i.succ (fun e => f e - c) e)) ≤ d ^ 2 * V := by
    rw [Sum_congr (g := fun e => S.root e * (S.Y e ^ 2 * bil (S.q e) (fun i => D i.succ g e) (fun i => D i.succ g e))) fun e he => by
      have a : ∀ i : Fin 3, D i.succ (fun e => f e - c) e = S.Y e * D i.succ g e := fun i => by rw [Tf.D_sub (Test.const c) i.succ he, D_num, sub_zero, Df e he]
      simp only [a]; congr 1; simp only [bil, Fin.sum_univ_three]; ring, hV, ← Sum_mul, ← Sum_mul]
    refine SFle (by unfold bil; fn) (by unfold bil; fn) fun e he => ?_
    have a := Y_le oJ hA hK M ht dep he
    have a2 : S.Y e ^ 2 ≤ d ^ 2 := by rw [← sq_abs]; gcongr
    have a3 : lo ^ 2 ≤ S.N e ^ 2 := by have := (rate e he).1; gcongr
    have a4 : lo ^ 2 * S.Y e ^ 2 ≤ d ^ 2 * S.N e ^ 2 := by nlinarith [mul_le_mul a3 a2 (sq_nonneg _) (sq_nonneg _)]
    have := mul_le_mul_of_nonneg_right a4 (mul_nonneg (r0 e he).le (qpos e he fun i => D i.succ g e))
    linarith
  have low := c1_low oJ hA hK M ht l0 (fun e he => (rate e he).1) grows
  have be := grows (Fin.cons t 0) rfl
  have m0 : 0 < mass K A t S := by
    have : 0 ≤ 9 * Real.pi * w.c.G * calm K A t S ^ 2 * hi * (C * d) ^ 2 := by
      have := l0.le.trans ((rate (Fin.cons t 0) rfl).1.trans (rate (Fin.cons t 0) rfl).2); positivity
    exact (pos_iff_pos_of_mul_pos (this.trans_lt thin)).1 (by positivity)
  have c1l : 8 * Real.pi * w.c.G * lo * mass K A t S ≤ S.c1 w t := by
    have := mul_nonneg l0.le (by linarith : 0 ≤ 2 * S.grow (Fin.cons t 0) ^ 2 / 3 - 2 * w.Lam); linarith
  have hi0 : 0 ≤ hi := l0.le.trans ((rate (Fin.cons t 0) rfl).1.trans (rate (Fin.cons t 0) rfl).2)
  have Xz : X = 0 := by
    refine last_step (F := Sum A t (fun e => S.root e * (f e - c) ^ 2)) (Z := Sum A t (fun e => S.root e * χ e ^ 2)) (C := C) (d := d) l0 ?_ ?_ hi0 ?_ ?_ ?_ cs main ?_ ?_
    · exact Sum_nonneg fun e he => mul_nonneg (r0 e he).le (mul_nonneg (sq_nonneg _) (qpos e he _))
    · exact Sum_nonneg fun e he => mul_nonneg (r0 e he).le (mul_nonneg (sq_nonneg _) (n0 e he).le)
    · have a := mul_le_mul_of_nonneg_left L (sq_nonneg lo)
      have a' := mul_le_mul_of_nonneg_left LV (sq_nonneg C)
      linarith
    · exact Sum_nonneg fun e he => mul_nonneg (r0 e he).le (sq_nonneg _)
    · rw [hX, ← Sum_mul]
      refine SFle (by fn) (by fn) fun e he => ?_
      have a : χ e = (g e - 1) * S.N e := by simp only [χ, gN e he]; ring
      rw [a]
      have := mul_le_mul_of_nonneg_left (rate e he).2 (mul_nonneg (r0 e he).le (mul_nonneg (sq_nonneg (g e - 1)) (n0 e he).le)); linarith
    · exact (by positivity : 0 < 8 * Real.pi * w.c.G * lo * mass K A t S).trans_le c1l
    · have a := mul_lt_mul_of_pos_left thin (by positivity : 0 < 64 * Real.pi * w.c.G)
      have a' := mul_le_mul_of_nonneg_left c1l (by positivity : 0 ≤ 8 * lo ^ 2)
      linarith
  have zz := Sum_zero (f := fun e => S.root e * ((g e - 1) ^ 2 * S.N e)) hA (Fn.c (A := A) (by fn)) (Fn.g (t := t) (by fn)) (fun e he => mul_nonneg (r0 e he).le (mul_nonneg (sq_nonneg _) (n0 e he).le)) Xz e he
  have u := (mul_eq_zero.1 ((mul_eq_zero.1 zz).resolve_left (r0 e he).ne')).resolve_right (n0 e he).ne'
  have u' := (pow_eq_zero_iff two_ne_zero).1 u
  rw [gN e he, show g e = 1 by linarith, one_mul]
end clock
end Alike
end LCC13
