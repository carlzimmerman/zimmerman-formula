import LCC15_Near
import LCC15_Flat3
import LCC15_Rate2
/-! What is told by time and height, has no jumps and goes round is continuous in time alike at all heights, bounded, and nowhere steeper than one number. Helpers in the namespace LCC15.NearF. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC15.NearF
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued)
open _root_.LCC15.Rate (aa bb)

section gen
variable {A t : ℝ} {g g' : ℝ → ℝ → ℝ}
/-- no jumps in time and height together, and round the circle: continuous in time alike at all heights -/
lemma unif_of (hA : 0 < A) (p : ∀ᶠ s in 𝓝 t, Function.Periodic (g s) A) (c : ∀ x, ContinuousAt (fun q : ℝ × ℝ => g q.1 q.2) (t, x)) : Unif t g := fun ε hε => by
  have a : ∀ᶠ s in 𝓝 t, ∀ x ∈ Icc 0 A, |g s x - g t x| < ε :=
    isCompact_Icc.eventually_forall_of_forall_eventually fun x _ => by
      have c2 : ContinuousAt (fun q : ℝ × ℝ => g t q.2) (t, x) := ContinuousAt.comp (g := fun q : ℝ × ℝ => g q.1 q.2) (f := fun q : ℝ × ℝ => (t, q.2)) (c x) (by fun_prop)
      have c3 := ((c x).sub c2).abs
      exact c3.eventually_lt continuousAt_const (by simpa using hε)
  have pt := p.self_of_nhds
  filter_upwards [a, p] with s hs ps x
  have pd : Function.Periodic (fun x => g s x - g t x) A := fun x => by simp only [ps x, pt x]
  obtain ⟨y, hy, e⟩ := inbox hA pd x
  rw [e]; exact (hs y hy).le
/-- and bounded by one number for a while -/
lemma bdd_of (hA : 0 < A) (p : ∀ᶠ s in 𝓝 t, Function.Periodic (g s) A) (c : ∀ x, ContinuousAt (fun q : ℝ × ℝ => g q.1 q.2) (t, x)) : ∃ B, 0 ≤ B ∧ ∀ᶠ s in 𝓝 t, ∀ x, |g s x| ≤ B := by
  have ct : Continuous (g t) := continuous_iff_continuousAt.2 fun x => ContinuousAt.comp (g := fun q : ℝ × ℝ => g q.1 q.2) (f := fun x => (t, x)) (c x) (by fun_prop)
  obtain ⟨B, hB⟩ := isCompact_Icc.exists_bound_of_continuousOn (s := Icc 0 A) ct.continuousOn
  have b0 : 0 ≤ B := (norm_nonneg _).trans (hB 0 ⟨le_rfl, hA.le⟩)
  refine ⟨B + 1, by linarith, ?_⟩
  filter_upwards [unif_of hA p c 1 one_pos] with s hs x
  obtain ⟨y, hy, e⟩ := inbox hA p.self_of_nhds x
  have h1 := hB y hy; rw [Real.norm_eq_abs, ← e] at h1
  have h2 := hs x; have h3 := abs_sub_abs_le_abs_sub (g s x) (g t x); linarith
/-- slopes bounded by one number for a while -/
lemma steep_of (hA : 0 < A) (d : ∀ᶠ s in 𝓝 t, ∀ x, HasDerivAt (g s) (g' s x) x) (p : ∀ᶠ s in 𝓝 t, Function.Periodic (g' s) A) (c : ∀ x, ContinuousAt (fun q : ℝ × ℝ => g' q.1 q.2) (t, x)) : Steep t g := by
  obtain ⟨B, b0, hB⟩ := bdd_of hA p c
  refine ⟨B, b0, ?_⟩
  filter_upwards [hB, d] with s hs ds x y
  have := convex_univ.norm_image_sub_le_of_norm_hasDerivWithin_le (f := g s) (f' := g' s) (C := B) (fun z _ => (ds z).hasDerivWithinAt) (fun z _ => hs z) (mem_univ y) (mem_univ x)
  simpa [Real.norm_eq_abs] using this
lemma unif_congr {f : ℝ → ℝ → ℝ} (h : ∀ᶠ s in 𝓝 t, ∀ x, f s x = g s x) (u : Unif t g) : Unif t f := fun ε hε => by
  have h0 := h.self_of_nhds
  filter_upwards [u ε hε, h] with s a b x; rw [b, h0]; exact a x
lemma steep_congr {f : ℝ → ℝ → ℝ} (h : ∀ᶠ s in 𝓝 t, ∀ x, f s x = g s x) (u : Steep t g) : Steep t f := by
  obtain ⟨L, l, u⟩ := u
  refine ⟨L, l, ?_⟩
  filter_upwards [u, h] with s a b x y; rw [b, b]; exact a x y
end gen

/-! ### the same for what is told at events -/
section ev
variable {J : Set ℝ} {A t : ℝ} {f : Event → ℝ}
lemma joint {x : ℝ} (h : ContinuousAt f (pt t x)) : ContinuousAt (fun q : ℝ × ℝ => f (pt q.1 q.2)) (t, x) :=
  ContinuousAt.comp (g := f) (f := fun q : ℝ × ℝ => pt q.1 q.2) h pt_cd.continuous.continuousAt
lemma unif_ev (hA : 0 < A) (c : ∀ e, e 0 = t → ContinuousAt f e) (g : Glued A f) : Unif t fun s x => f (pt s x) :=
  unif_of hA (.of_forall fun s => go_round g s) fun _ => joint (c _ rfl)
lemma bdd_ev (hA : 0 < A) (c : ∀ e, e 0 = t → ContinuousAt f e) (g : Glued A f) : ∃ B, 0 ≤ B ∧ ∀ᶠ s in 𝓝 t, ∀ x, |f (pt s x)| ≤ B :=
  bdd_of (g := fun s x => f (pt s x)) hA (.of_forall fun s => go_round g s) fun _ => joint (c _ rfl)
variable (oJ : IsOpen J) (hA : 0 < A) (ht : t ∈ J) (c : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 f e) (g : Glued A f)
include c in
lemma der_ev (hs : t ∈ J) (x : ℝ) : HasDerivAt (fun x => f (pt t x)) (D 1 f (pt t x)) x := der_x ((c (pt t x) hs).differentiableAt (by simp))
include c g in
lemma tst_ev (ht : t ∈ J) : Tst A (fun x => f (pt t x)) fun x => D 1 f (pt t x) :=
  ⟨der_ev c ht, continuous_iff_continuousAt.2 fun _ => ContinuousAt.comp (g := D 1 f) (f := pt t) (D_ca (c _ ht) 1) (pt_cont t).continuousAt, go_round g t⟩
include oJ hA ht c g
lemma steep_ev : Steep t fun s x => f (pt s x) :=
  steep_of (g' := fun s x => D 1 f (pt s x)) hA (by filter_upwards [oJ.mem_nhds ht] with s hs x using der_ev c hs x) (.of_forall fun s => go_round (g.D 1) s) fun _ => joint (D_ca (c _ ht) 1)
lemma both_ev : (Unif t fun s x => f (pt s x)) ∧ Steep t fun s x => f (pt s x) := ⟨unif_ev hA (fun e he => (c e (by rwa [he])).continuousAt) g, steep_ev oJ hA ht c g⟩
/-- the same for a function that is this one at the times J -/
lemma both_as {h : ℝ → ℝ → ℝ} (q : ∀ s ∈ J, ∀ x, h s x = f (pt s x)) : Unif t h ∧ Steep t h := by
  have a : ∀ᶠ s in 𝓝 t, ∀ x, h s x = f (pt s x) := by filter_upwards [oJ.mem_nhds ht] with s hs using q s hs
  obtain ⟨u, v⟩ := both_ev oJ hA ht c g
  exact ⟨unif_congr a u, steep_congr a v⟩
end ev

/-! ### the fields -/
section fields
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
noncomputable def rr (S : Story k) (e : Event) : ℝ := aa S e / bb S e
noncomputable def lb (S : Story k) (e : Event) : ℝ := Real.log (bb S e)
noncomputable def qq (S : Story k) (e : Event) : ℝ := (S.mb e 0 0 - S.mb e 1 1) / 3 * bb S e ^ 3
noncomputable def pp (S : Story k) (e : Event) : ℝ := aa S e * bb S e ^ 2 * S.F.P e 0
/-- momentum over r, where the bit stands -/
noncomputable def ww (S : Story k) (j : Fin k) (e : Event) : ℝ := S.mom j e 0 / rr S (spot (S.F.v j) e)
variable (M : Motion w K J A S)
include M
lemma g_a : Glued A (aa S) := (glue_h M).map fun h => √(h 0 0)
lemma g_b : Glued A (bb S) := (glue_h M).map fun h => √(h 1 1)
lemma g_r : Glued A (rr S) := (g_a M).pair (g_b M) fun a b => a / b
lemma g_lb : Glued A (lb S) := (g_b M).map Real.log
lemma g_q : Glued A (qq S) := (glue_mb M).pair (g_b M) fun m b => (m 0 0 - m 1 1) / 3 * b ^ 3
lemma g_p : Glued A (pp S) := ((g_a M).pair (g_b M) fun a b => a * b ^ 2).pair M.glued.2.2.2.2.1 fun a P => a * P 0
lemma g_w (j : Fin k) : Glued A (ww S j) := (glue_mom M j).pair (Glued_spot (M.glue_v j) (g_r M)) fun m r => m 0 / r
lemma g_v (j : Fin k) : Glued A fun e => S.F.v j e 0 := (M.glue_v j).map fun v => v 0
variable {e : Event} (he : e 0 ∈ J)
include he
lemma r_pos : 0 < rr S e := div_pos (Rate.a0 M he) (Rate.b0 M he)
lemma r_c2 : ContDiffAt ℝ 2 (rr S) e := (Rate.a_c2 M he).div (Rate.b_c2 M he) (Rate.b0 M he).ne'
lemma r_c1 : ContDiffAt ℝ 1 (rr S) e := (r_c2 M he).of_le (by norm_num)
lemma b_c1 : ContDiffAt ℝ 1 (bb S) e := (Rate.b_c2 M he).of_le (by norm_num)
lemma lb_c2 : ContDiffAt ℝ 2 (lb S) e := (Rate.b_c2 M he).log (Rate.b0 M he).ne'
lemma lb_c1 : ContDiffAt ℝ 1 (lb S) e := (lb_c2 M he).of_le (by norm_num)
lemma q_c1 : ContDiffAt ℝ 1 (qq S) e := (((mb_c1 M he 0 0).sub (mb_c1 M he 1 1)).div_const 3).mul ((b_c1 M he).pow 3)
lemma pp_ca : ContinuousAt (pp S) e := ((Rate.a_c2 M he).continuousAt.mul ((Rate.b_c2 M he).continuousAt.pow 2)).mul ((PiLp.continuous_apply 2 _ 0).continuousAt.comp (M.P e he))
lemma w_ca (j : Fin k) : ContinuousAt (ww S j) e :=
  (mom_c1 M he j 0).continuousAt.div (at_spot M he j le_rfl fun _ h => r_c1 M h).continuousAt (r_pos M (e := spot (S.F.v j) e) he).ne'
omit he in
lemma v_ca (j : Fin k) (he : e 0 ∈ J) : ContinuousAt (fun e => S.F.v j e 0) e := (M.v1 he j 0).continuousAt
end fields
end LCC15.NearF
