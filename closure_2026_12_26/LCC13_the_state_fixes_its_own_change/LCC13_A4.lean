import LCC13_A3
/-! The clock's rate is told by the state. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}

/-- the slopes of two clocks, put together -/
lemma clock_alg {q : Shape} (s : ∀ i j, q i j = q j i) (n m : Fin 3 → ℝ) (g N : ℝ) :
    bil q (fun i => m i * N + g * n i) (fun i => (m i * N + g * n i) - n i) - bil q n (fun i => m i * (g * N - N) + g * ((m i * N + g * n i) - n i)) = N ^ 2 * bil q m m := by
  have c := bil_comm s m n
  have a : bil q (fun i => m i * N + g * n i) (fun i => (m i * N + g * n i) - n i) - bil q n (fun i => m i * (g * N - N) + g * ((m i * N + g * n i) - n i))
      = N ^ 2 * bil q m m + (g - 1) * N * (bil q m n - bil q n m) := by simp only [bil, Fin.sum_univ_three]; ring
  rw [a, c]; ring
/-- the last step: numbers only -/
lemma last_step {V X F I Z c1 κ lo hi C d : ℝ} (l0 : 0 < lo) (V0 : 0 ≤ V) (X0 : 0 ≤ X) (h0 : 0 ≤ hi) (hF : lo ^ 2 * F ≤ (C * d) ^ 2 * V) (F0 : 0 ≤ F) (hZ : Z ≤ hi * X)
    (hI : I ^ 2 ≤ Z * F) (e : 2 * V + c1 * X = κ * I) (c0 : 0 < c1) (thin : κ ^ 2 * hi * (C * d) ^ 2 < 8 * lo ^ 2 * c1) : X = 0 := by
  by_contra q
  have Xp : 0 < X := lt_of_le_of_ne X0 (Ne.symm q)
  have a : lo ^ 2 * (2 * V + c1 * X) ^ 2 ≤ κ ^ 2 * hi * (C * d) ^ 2 * (X * V) := by
    rw [e, mul_pow]
    have h1 : I ^ 2 ≤ hi * X * F := hI.trans (mul_le_mul_of_nonneg_right hZ F0)
    have h2 : lo ^ 2 * (κ ^ 2 * I ^ 2) ≤ lo ^ 2 * (κ ^ 2 * (hi * X * F)) := by gcongr
    have h3 : κ ^ 2 * (hi * X) * (lo ^ 2 * F) ≤ κ ^ 2 * (hi * X) * ((C * d) ^ 2 * V) := by gcongr
    linarith
  have b : κ ^ 2 * hi * (C * d) ^ 2 * (X * V) ≤ 8 * lo ^ 2 * c1 * (X * V) := mul_le_mul_of_nonneg_right thin.le (mul_nonneg X0 V0)
  have c : lo ^ 2 * (2 * V - c1 * X) ^ 2 ≤ 0 := by nlinarith
  have l2 : 0 < lo ^ 2 := by positivity
  have z : (2 * V - c1 * X) ^ 2 = 0 := le_antisymm (by by_contra h; push Not at h; nlinarith [mul_pos l2 h]) (sq_nonneg _)
  have z' : 2 * V = c1 * X := by have := pow_eq_zero_iff (two_ne_zero) |>.1 z; linarith
  have Vp : 0 < V := by have := mul_pos c0 Xp; linarith
  have b' : κ ^ 2 * hi * (C * d) ^ 2 * (X * V) < 8 * lo ^ 2 * c1 * (X * V) := mul_lt_mul_of_pos_right thin (mul_pos Xp Vp)
  have : 0 ≤ lo ^ 2 * (2 * V - c1 * X) ^ 2 := by positivity
  nlinarith

section state
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J) (s : Same t S S')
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
    rw [Sum_congr (g := fun e => S.root e * S'.N e) fun e he => by rw [s_root s he]] at p
    rw [Sum_congr (g := fun e => S.root e * S'.N e - S.root e * S.N e) fun e _ => mul_sub _ _ _, SFsub (by fn) (by fn), p, sub_self]
  have t0' : Sum A t (fun e => S'.root e * χ e) = 0 := by rw [← t0]; exact Sum_congr fun e he => by rw [s_root s he]
  have t1 : Sum A t (fun e => S.root e * ψ e) = X := by
    rw [Sum_congr (g := fun e => S.root e * ((g e - 1) ^ 2 * S.N e) + S.root e * χ e) fun e he => by simp only [ψ, χ, gN e he]; ring, SFadd (by fn) (by fn), t0, add_zero]
  have t2 : Sum A t (fun e => S'.root e * ∑ i : Fin 3, ∑ j : Fin 3, S'.q e i j * D i.succ S'.N e * D j.succ χ e) = Sum A t (fun e => S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ ψ e) + V := by
    rw [hV, ← SFadd (by fn) (by unfold bil; fn)]
    refine Sum_congr fun e he => ?_
    have k := clock_alg (qi_symm (M.symm (inJ he))) (fun i => D i.succ S.N e) (fun i => D i.succ g e) (g e) (S.N e)
    rw [s_root s he, s_q s he, ← mul_add]; congr 1
    simp only [Dψ e he, Dχ e he, DN' e he]
    rw [show χ e = g e * S.N e - S.N e by simp only [χ, gN e he]]
    exact eq_add_of_sub_eq' k
  have t3 : Sum A t (fun e => S'.root e * S'.N e * χ e * (S'.kk e - w.Lam)) = Sum A t (fun e => S.root e * S.N e * ψ e * (S.kk e - w.Lam)) :=
    Sum_congr fun e he => by rw [s_root s he, s_kk s he, gN e he]; simp only [ψ]; ring
  have t4 : ∀ j, Sum A t (fun e => (K j).M (place e) * (2 * S'.gam j e - 1 / S'.gam j e) * (S'.N (spot (S'.F.v j) e) * χ (spot (S'.F.v j) e))) = Sum A t (fun e => (K j).M (place e) * (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * ψ (spot (S.F.v j) e))) := fun j =>
    Sum_congr fun e he => by rw [s_gam s M M' ht j he, s_spot s j he, gN (spot (S.F.v j) e) he]; simp only [ψ]; ring
  have t5 : Sum A t (fun e => S'.root e * S'.F.nu e * S'.Y e * χ e) = Sum A t (fun e => S.root e * S.F.nu e * S.Y e * ψ e) - calm K A t S * I := by
    rw [hI, ← Sum_mul, ← SFsub (by fn) (by fn)]
    refine Sum_congr fun e he => ?_
    rw [s_root s he, s_nu oJ hA hK M M' ht s he, nu_num oJ hA hK M ht he]; simp only [ψ, f]; ring
  have t6 : Sum A t (fun e => S'.root e * S'.N e * S'.H w e * χ e) = Sum A t (fun e => S.root e * S.N e * S.H w e * ψ e) :=
    Sum_congr fun e he => by rw [s_root s he, s_H oJ hA hK M M' ht s he, gN e he]; simp only [ψ]; ring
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
end state
end LCC13
