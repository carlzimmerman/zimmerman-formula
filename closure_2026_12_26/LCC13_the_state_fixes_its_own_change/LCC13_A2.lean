import LCC13_A1
/-! One motion on its slice: what may be summed; numbers of the slice; the number c1 from below. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}

section atoms
variable (M : Motion w K J A S) (ht : t ∈ J)
include M ht
lemma tN : Test A t S.N := ⟨fun e he => (M.n2 (by rwa [he])).of_le (by norm_num), M.glued.1⟩
lemma th (i j : Fin 3) : Test A t fun e => S.h e i j := ⟨fun e he => (M.h2 (by rwa [he]) i j).of_le (by norm_num), M.glued.2.1.map fun h => h i j⟩
lemma troot : Test A t S.root := ⟨fun e he => (root_c2 M (by rwa [he])).of_le (by norm_num), glue_root M⟩
lemma tq (i j : Fin 3) : Test A t fun e => S.q e i j := ⟨fun e he => (q_c2 M (by rwa [he]) i j).of_le (by norm_num), (glue_q M).map fun h => h i j⟩
lemma tsig : Test A t S.sig := ⟨fun _ he => sig_c1 M (by rwa [he]), glue_sig M⟩
lemma tmb (i j : Fin 3) : Test A t fun e => S.mb e i j := ⟨fun _ he => mb_c1 M (by rwa [he]) i j, (glue_mb M).map fun h => h i j⟩
lemma tgrow : Test A t S.grow := ⟨fun _ he => grow_c1 M (by rwa [he]), glue_grow M⟩
lemma tkk : Test A t S.kk := ⟨fun _ he => kk_c1 M (by rwa [he]), glue_kk M⟩
lemma tY : Test A t S.Y := ⟨fun _ he => Y_c1 M (by rwa [he]), glue_Y M⟩
lemma ty : Test A t S.F.y := ⟨fun e he => M.y e (by rwa [he]), M.glued.2.2.2.1⟩
lemma tkp : Test A t S.kp := ⟨fun _ he => kp_c1 M (by rwa [he]), glue_kp M⟩
lemma tnu : Test A t S.F.nu := ⟨fun e he => M.even.1 e (by rwa [he]), M.glued.2.2.2.2.2.1⟩
lemma tmu : Test A t S.F.mu := ⟨fun e he => M.even.2.2 e (by rwa [he]), M.glued.2.2.2.2.2.2.2.1⟩
lemma fP (i : Fin 3) : Fn A t fun e => S.F.P e i := ⟨fun e he => (EuclideanSpace.proj (𝕜 := ℝ) i).continuous.continuousAt.comp (M.P e (by rwa [he])), M.glued.2.2.2.2.1.map fun P => P i⟩
lemma fp : Fn A t S.p := ⟨fun _ he => p_ca M (by rwa [he]), glue_p M⟩
lemma fW : Fn A t (S.W w) := ⟨fun _ he => W_ca M (by rwa [he]), glue_W M⟩
lemma fpull : Fn A t (S.pull w) := ⟨fun _ he => pull_ca M (by rwa [he]), glue_pull M⟩
lemma fH : Fn A t (S.H w) := ((fpull M ht).mul (fp M ht)).sub (fW M ht)
lemma fgam (j : Fin k) : Fn A t (S.gam j) := ⟨fun _ he => (gam_c1 M (by rwa [he]) j).continuousAt, glue_gam M j⟩
lemma fspot (j : Fin k) {f : Event → ℝ} (h : Fn A t f) : Fn A t fun e => f (spot (S.F.v j) e) := h.spot (fun _ he => M.spot_ca (by rwa [he]) j) (M.glue_v j)
end atoms
lemma place_cont' : Continuous place := (PiLp.continuous_toLp 2 _).comp (continuous_pi fun i => continuous_apply i.succ)
lemma fM (hK : Stuff K A) (t : ℝ) (j : Fin k) : Fn A t fun e => (K j).M (place e) := ⟨fun _ _ => ((hK.smooth j).1.comp place_cont').continuousAt, (hK.glued j).1⟩
lemma fm (hK : Stuff K A) (t : ℝ) (j : Fin k) : Fn A t fun e => (K j).m (place e) := ⟨fun _ _ => ((hK.smooth j).2.comp place_cont').continuousAt, (hK.glued j).2⟩

/-! ### at a point -/
section point
variable (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J)
include M he
omit M he in
lemma p_nonneg' : 0 ≤ S.p e := Real.sqrt_nonneg _
omit M he in
lemma p_sq (H : Real3 (S.h e)) : S.p e ^ 2 = bil (S.h e) (S.F.P e) (S.F.P e) := Real.sq_sqrt (bil_nonneg H _)
omit he in
lemma len_p : len (S.F.g e) (S.F.P e) = S.p e := by
  unfold len Story.p sq; simp only [M.gss]
lemma bend_symm (i j : Fin 3) (oJ : IsOpen J) : S.bend e i j = S.bend e j i := by
  have a : D 0 (fun z => S.h z i j) e = D 0 (fun z => S.h z j i) e := by
    unfold LCC2.D; rw [Filter.EventuallyEq.fderiv_eq]
    filter_upwards [(oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds he] with z hz using M.symm hz i j
  have b : ∀ (c : Fin 4) (l : Fin 3), D c (fun _ : Event => (0 : Space) l) e = 0 := fun c l => D_num _ c e
  unfold Story.bend LCC11.bowk LCC11.bow
  simp only [b, a, M.symm he i j]; simp
omit M he in
lemma grow_tr : S.grow e = ∑ i, S.mb e i i := rfl
lemma kk_third (oJ : IsOpen J) : S.grow e ^ 2 / 3 ≤ S.kk e := by rw [grow_tr]; exact third (M.h.2 e he) fun i j => bend_symm M he i j oJ
omit M he in
lemma H_nonneg : 0 ≤ S.H w e := by
  have := (w.par (S.F.mu e)).W_tangent (r := S.p e) (s := 0)
  rw [Par.W_zero] at this
  have q : S.W w e = (w.par (S.F.mu e)).W (S.p e) := (Wr_eq w _ _).symm
  unfold Story.H; rw [q]; unfold Story.pull; linarith
omit M he in
lemma H_le : S.H w e ≤ S.pull w e * S.p e := by
  have := LCC9.W_nonneg (w.par (S.F.mu e)) (S.p e)
  have q : S.W w e = (w.par (S.F.mu e)).W (S.p e) := (Wr_eq w _ _).symm
  unfold Story.H; rw [q]; linarith
omit M he in
lemma pull_nonneg : 0 ≤ S.pull w e := Par.slope_nonneg _ _
omit M he in
/-- dx/dt, by the clock's own time -/
lemma dash_speed (n : S.N (spot (S.F.v j) e) ≠ 0) (i : Fin 3) : dash (S.F.v j) e i = S.N (spot (S.F.v j) e) * S.speed j e i := by
  unfold Story.speed; rw [mul_div_cancel₀ _ n]; rfl
omit M he in
lemma sq_dash (n : S.N (spot (S.F.v j) e) ≠ 0) : sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e) = S.N (spot (S.F.v j) e) ^ 2 * bil (S.h (spot (S.F.v j) e)) (S.speed j e) (S.speed j e) := by
  unfold sq bil; simp only [dash_speed n, Finset.mul_sum]
  exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by ring
/-- gamma knows the speed alone -/
lemma own_is (j : Fin k) : S.own j e = S.N (spot (S.F.v j) e) * √(1 - bil (S.h (spot (S.F.v j) e)) (S.speed j e) (S.speed j e)) := by
  have n : 0 < S.N (spot (S.F.v j) e) := M.N.2 _ he
  unfold Story.own; rw [sq_dash n.ne', show ∀ a b : ℝ, a ^ 2 - a ^ 2 * b = a ^ 2 * (1 - b) from fun a b => by ring, Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq n.le]
lemma gam_is (j : Fin k) : S.gam j e = 1 / √(1 - bil (S.h (spot (S.F.v j) e)) (S.speed j e) (S.speed j e)) := by
  have n : 0 < S.N (spot (S.F.v j) e) := M.N.2 _ he
  have o := own_pos M he j
  unfold Story.gam; rw [own_is M he j] at o ⊢
  have := (pos_iff_pos_of_mul_pos o).1 n
  field_simp
lemma slow_is (j : Fin k) : 0 < 1 - bil (S.h (spot (S.F.v j) e)) (S.speed j e) (S.speed j e) := by
  have o := own_pos M he j
  rw [own_is M he j] at o
  exact Real.sqrt_pos.1 ((pos_iff_pos_of_mul_pos o).1 (M.N.2 _ he))
lemma gam_one (j : Fin k) : 1 ≤ S.gam j e := by
  have s := slow_is M he j
  rw [gam_is M he j, le_div_iff₀ (Real.sqrt_pos.2 s), one_mul]
  have := bil_nonneg (M.h.2 (spot (S.F.v j) e) he) (S.speed j e)
  exact Real.sqrt_le_one.2 (by linarith)
end point

/-! ### numbers of the slice -/
section nums
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (ht : t ∈ J)
include M ht hA
lemma bulk_pos : 0 < bulk A t S := Sum_pos hA (troot M ht).cs (troot M ht).glue fun _ he => root_pos M (by rwa [he])
include oJ hK
lemma nu_num {e : Event} (he : e 0 = t) : S.F.nu e = calm K A t S := by
  rw [one_number (fun e he => (tnu M ht).d he) (fun e he i => nu_even oJ hA hK M (by rwa [he]) i) he (show (Fin.cons t 0 : Event) 0 = t from rfl)]
  exact (eq_div_iff (bulk_pos hA M ht).ne').2 (nu_is oJ hA hK M ht)
lemma mu_num {e : Event} (he : e 0 = t) : S.F.mu e = charge K A t S := by
  rw [one_number (fun e he => (tmu M ht).d he) (fun e he i => mu_even oJ hA hK M (by rwa [he]) i) he (show (Fin.cons t 0 : Event) 0 = t from rfl)]
  exact (eq_div_iff (bulk_pos hA M ht).ne').2 (mu_is oJ hA hK M ht)
lemma grow_num {e : Event} (he : e 0 = t) : S.grow e = S.grow (Fin.cons t 0) :=
  one_number (fun e he => (tgrow M ht).d he) (fun e he i => grow_even oJ hA hK M (by rwa [he]) i) he rfl
lemma kp_num {e : Event} (he : e 0 = t) : S.kp e = S.kp (Fin.cons t 0) :=
  one_number (fun e he => (tkp M ht).d he) (fun e he i => kp_even oJ hA hK M (by rwa [he]) i) he rfl
omit oJ in
lemma calm_nonneg : 0 ≤ calm K A t S :=
  div_nonneg (Finset.sum_nonneg fun j _ => Sum_nonneg (f := fun e => (K j).m (place e) * (K j).f) fun _ _ => (hK.pos j _).2) (bulk_pos hA M ht).le
omit oJ in
lemma mass_nonneg : 0 ≤ mass K A t S :=
  div_nonneg (Finset.sum_nonneg fun j _ => Sum_nonneg (f := fun e => (K j).M (place e)) fun _ _ => (hK.pos j _).1) (bulk_pos hA M ht).le

/-- |Y| is at most the depth -/
lemma Y_le {d : ℝ} (dep : ∀ e e', e 0 = t → e' 0 = t → S.Y e - S.Y e' ≤ d) {e : Event} (he : e 0 = t) : |S.Y e| ≤ d := by
  have b := bulk_pos hA M ht
  have r := (troot M ht).fn; have y := (tY M ht).fn
  have m := Y_mean oJ hA hK M ht
  have r0 : ∀ e, e 0 = t → 0 ≤ S.root e := fun e he => (root_pos M (by rwa [he])).le
  have f : ∀ x : ℝ, Sum A t (fun z => S.root z * (x - S.Y z)) = x * bulk A t S := fun x => by
    rw [Sum_congr (g := fun z => x * S.root z - S.root z * S.Y z) fun z _ => by ring, SFsub (by fn) (by fn), Sum_mul, m, sub_zero]; rfl
  have dd : Sum A t (fun z => d * S.root z) = d * bulk A t S := Sum_mul _ _
  have u : S.Y e * bulk A t S ≤ d * bulk A t S := by
    rw [← f, ← dd]; exact SFle (by fn) (by fn) fun z hz => by nlinarith [mul_le_mul_of_nonneg_left (dep e z he hz) (r0 z hz)]
  have l : -d * bulk A t S ≤ S.Y e * bulk A t S := by
    rw [neg_mul, ← dd, ← Sum_neg, ← f]; exact SFle (by fn) (by fn) fun z hz => by nlinarith [mul_le_mul_of_nonneg_left (dep z e hz he) (r0 z hz)]
  exact abs_le.2 ⟨le_of_mul_le_mul_right l b, le_of_mul_le_mul_right u b⟩

/-- THE NUMBER c1 FROM BELOW -/
theorem c1_low {lo : ℝ} (l0 : 0 < lo) (rate : ∀ e, e 0 = t → lo ≤ S.N e) (grows : ∀ e, e 0 = t → 3 * w.Lam ≤ S.grow e ^ 2) :
    lo * (2 * S.grow (Fin.cons t 0) ^ 2 / 3 - 2 * w.Lam + 8 * Real.pi * w.c.G * mass K A t S) ≤ S.c1 w t := by
  have b := bulk_pos hA M ht
  have G0 := w.c.hG; have pi := Real.pi_pos
  have r := (troot M ht).fn; have n := (tN M ht).fn; have q := (tkk M ht).fn; have y := (tY M ht).fn; have nu := (tnu M ht).fn; have H := fH M ht
  have r0 : ∀ e, e 0 = t → 0 ≤ S.root e := fun e he => (root_pos M (by rwa [he])).le
  have eq := clock_eq oJ hA hK M ht (Test.const 1)
  have z1 : Sum A t (fun e => S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ (fun _ => (1 : ℝ)) e) = 0 := by
    rw [Sum_congr (g := fun _ => 0) fun e _ => by simp [D_num]]; exact integral_zero _ _
  have z2 : Sum A t (fun e => S.root e * S.F.nu e * S.Y e * 1) = 0 := by
    rw [Sum_congr (g := fun e => calm K A t S * (S.root e * S.Y e)) fun e he => by rw [nu_num oJ hA hK M ht he]; ring, Sum_mul, Y_mean oJ hA hK M ht, mul_zero]
  have z3 : Sum A t (fun e => S.root e * 1) = bulk A t S := Sum_congr fun e _ => mul_one _
  have z4 : 0 ≤ Sum A t (fun e => S.root e * S.N e * S.H w e * 1) := Sum_nonneg fun e he => by
    have := r0 e he; have := l0.le.trans (rate e he); have := H_nonneg (S := S) (w := w) (e := e); positivity
  set be := 2 * S.grow (Fin.cons t 0) ^ 2 / 3 - 2 * w.Lam with hbe
  have be0 : 0 ≤ be := by have := grows (Fin.cons t 0) rfl; linarith
  have z5 : lo * be * bulk A t S ≤ 2 * Sum A t (fun e => S.root e * S.N e * 1 * (S.kk e - w.Lam)) := by
    have : lo * be / 2 * bulk A t S ≤ Sum A t (fun e => S.root e * S.N e * 1 * (S.kk e - w.Lam)) := by
      refine (Sum_mul (A := A) (t := t) (lo * be / 2) S.root).symm.trans_le (SFle (by fn) (by fn) fun e he => ?_)
      have a := kk_third M (e := e) (by rwa [he]) oJ
      rw [grow_num oJ hA hK M ht he] at a
      have b1 : lo * (be / 2) ≤ S.N e * (S.kk e - w.Lam) := mul_le_mul (rate e he) (by linarith) (by linarith) (l0.le.trans (rate e he))
      have := mul_le_mul_of_nonneg_left b1 (r0 e he); linarith
    linarith
  have z6 : lo * (mass K A t S * bulk A t S) ≤ ∑ j, Sum A t (fun e => (K j).M (place e) * (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * 1)) := by
    have : mass K A t S * bulk A t S = ∑ j, Sum A t fun e => (K j).M (place e) := div_mul_cancel₀ _ b.ne'
    rw [this, Finset.mul_sum]
    refine Finset.sum_le_sum fun j _ => ?_
    have g := fgam M ht j; have m := fM hK t j; have ns := fspot M ht j n
    have gi : Fn A t fun e => 1 / S.gam j e := (Fn.const 1).div g fun e he => by have := gam_one M (e := e) (by rwa [he]) j; linarith
    rw [← Sum_mul]
    refine SFle (by fn) (by fn) fun e he => ?_
    have g1 := gam_one M (e := e) (by rwa [he]) j
    have g2 : 1 / S.gam j e ≤ 1 := by rw [div_le_one (by linarith)]; exact g1
    have m0 := (hK.pos j (place e)).1
    have : lo * 1 ≤ S.N (spot (S.F.v j) e) * (2 * S.gam j e - 1 / S.gam j e) := mul_le_mul (rate _ he) (by linarith) zero_le_one (l0.le.trans (rate _ he))
    have := mul_le_mul_of_nonneg_left this m0; linarith
  rw [z1, z2, z3] at eq
  refine le_of_mul_le_mul_right ?_ b
  have k1 := mul_le_mul_of_nonneg_left z6 (by positivity : 0 ≤ 8 * Real.pi * w.c.G)
  have k2 := mul_nonneg (by positivity : 0 ≤ 16 * Real.pi * w.c.G) z4
  linarith
end nums
end LCC13
