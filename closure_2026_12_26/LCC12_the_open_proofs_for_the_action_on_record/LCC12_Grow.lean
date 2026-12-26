import LCC12_Waves
import LCC4_R2
import LCC4_R3
import LCC4_Text
/-! E12: how matter gathers. The textbook law of growth for waves of every length, and such waves exist, told by the even clock, with helper zero. -/
open MeasureTheory Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC12
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6

section
variable {k : ℕ} {w : Law} {M m f : Fin k → ℝ} {T : Set ℝ} {a nu mu al be ga : ℝ → ℝ} {G : Ripple k} {q : Space} {h : Fin k → ℝ → ℝ} {l : Event → Space}

/-- a ripple of density, read as a small ripple of any shape -/
noncomputable def asR (a : ℝ → ℝ) (G : Ripple k) : Small k := ⟨bend a G.A G.B G.C, G.y, G.nu, G.kap, G.mu, G.P, G.Q, G.Z, G.Xi, G.v⟩
lemma stir_lay (F : World k) : stir F a G = lay F (asR a G) := rfl
lemma as_kept (ca : ∀ t ∈ T, ContDiffAt ℝ ∞ a t) (hG : Smooth T G) : Kept T (asR a G) := by
  refine ⟨fun e _ i j => ?_, fun i j e he => bend_cd ca hG he i j, hG.y, hG.nu, hG.kap, hG.mu, hG.P, hG.Q, hG.Z, hG.Xi, hG.v, hG.bound⟩
  change bend a G.A G.B G.C e i j = bend a G.A G.B G.C e j i
  unfold bend
  by_cases hi : i = 0 <;> by_cases hj : j = 0 <;> simp [hi, hj, eq_comm (a := i)]

lemma as_tick : tick (asR a G) = G.A := funext fun e => by change -(-(2 * G.A e)) / 2 = _; ring
lemma as_drag : drag (asR a G) = fun i => D i.succ G.B := funext fun i => funext fun e => by change bend a G.A G.B G.C e 0 i.succ = _; simp [bend]
lemma as_swell {e : Event} (p : a (e 0) ≠ 0) : swell a (asR a G) e = G.C e := by
  have : ∀ i : Fin 3, (asR a G).h e i.succ i.succ = 2 * a (e 0) ^ 2 * G.C e := fun i => by change bend a G.A G.B G.C e i.succ i.succ = _; simp [bend]
  unfold swell; simp only [this, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]; push_cast; field_simp; ring

/-- theta's ripple in a wave of density -/
lemma wave_gain (H : Wv T q a al be ga h G) : Co T q (fun t => 3 * (deriv ga t - hub a t * al t) + ‖q‖ ^ 2 * be t / a t ^ 2) (gain a (asR a G)) := fun e he => by
  have s := on_D H.op (G := G.C) (fun e he => as_swell (H.pa _ he).ne') 0 e he
  have t : dive (fun i => D i.succ G.B) e = LCC4.lap G.B e := rfl
  unfold gain
  rw [as_tick, as_drag, s, t, H.wC.t H.op H.cC.sl e he, H.wA e he, H.wB.lap H.op H.cB.sl e he]; ring

lemma gain_cn (H : Wv T q a al be ga h G) : Cn T fun t => 3 * (deriv ga t - hub a t * al t) + ‖q‖ ^ 2 * be t / a t ^ 2 := fun t ht =>
  (contDiffAt_const.mul ((H.cC.d t ht).sub ((H.cH t ht).mul (H.cA t ht)))).add ((contDiffAt_const.mul (H.cB t ht)).div ((H.ca t ht).pow 2) (pow_ne_zero 2 (H.pa t ht).ne'))

/-- E12 (a) -/
lemma e12a (l0 : w.lam = 0) (hh : Home w M m f T a nu mu) (hk : 0 < k) (hG : Smooth T G) (hq : q ≠ 0) (W : Wave T q al be ga h G) (hl : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l e) (hb : ∀ i : Fin 3, Beat q T fun e => l e i)
    (A : LCC12.Allows w (spread M m f) T (stir (cosmos k a nu mu) a G) fun r e => r • l e) :
    let d := pull w.c.G (∑ j, M j) q a (mean M h)
    (∀ t ∈ T, al t + deriv be t = -(ga t + hub a t * be t)) ∧
    (∀ t ∈ T, -(‖q‖ ^ 2 * (al t + deriv be t)) = 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * a t ^ 2 * d t) ∧
    (∀ j, ∀ t ∈ T, deriv (deriv (h j)) t + 2 * hub a t * deriv (h j) t = 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * d t) ∧
    (∀ t ∈ T, deriv (deriv d) t + 2 * hub a t * deriv d t = 4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) * d t) ∧
    ∀ t ∈ T, 3 * (deriv ga t - hub a t * al t) + ‖q‖ ^ 2 * be t / a t ^ 2 = 0 := by
  obtain ⟨A1, L, -⟩ := (e10 k w M m f T a nu mu (asR a G) l l0 hh (as_kept hh.smooth hG) hl (Or.inr ⟨q, hq, hb⟩)).1 A
  have Ri : Rides w (spread M m f) T (cosmos k a nu mu) a G := ⟨A1.metric, A1.y, A1.nu, A1.kap, A1.mu, A1.P, A1.Q, A1.Z, A1.Xi, A1.v⟩
  have H := wv_of hh.op hh.smooth hh.pos hq hG W
  have A0 := sum_pos' hk hh.mass
  obtain ⟨x1, x2, x3, x4⟩ := r2 k w M m f T a nu mu G q al be ga h hh.op hh.smooth hh.pos hh.thr hk hh.mass hh.ex hG hq W Ri
  have cm : ∀ t ∈ T, ContDiffAt ℝ ∞ (mean M h) t := fun t ht => (ContDiffAt.sum fun j _ => contDiffAt_const.mul (H.ch j t ht)).div_const _
  refine ⟨x1, x2, x3, r4 w k M m f T a nu mu (mean M h) q l0 hh.op hh.smooth hh.pos hh.ex A0 hq cm x4, fun t ht => ?_⟩
  obtain ⟨i, qi, e, e0, s1⟩ := LCC4.half t ht H
  have he : e 0 ∈ T := by rw [e0]; exact ht
  have x := (wave_gain H).x H.op (gain_cn H).sl i e he
  rw [L e he i, s1, e0, mul_one] at x
  exact (mul_eq_zero.1 (neg_eq_zero.1 x.symm)).resolve_left qi

/-- any wave of density may be told by the even clock: the same heights of matter, other heights of the bending -/
lemma evened (l0 : w.lam = 0) (hh : Home w M m f T a nu mu) (hq : q ≠ 0) (cA : Cn T al) (cB : Cn T be) (cC : Cn T ga) (ch : ∀ j, Cn T (h j)) (X : Tones w M T q a al be ga h) :
    ∃ al' be' ga' : ℝ → ℝ, Cn T al' ∧ Cn T be' ∧ Cn T ga' ∧ Tones w M T q a al' be' ga' h ∧ ∀ t ∈ T, 3 * (deriv ga' t - hub a t * al' t) + ‖q‖ ^ 2 * be' t / a t ^ 2 = 0 := by
  have A0 : 0 ≤ ∑ j, M j := Finset.sum_nonneg fun j _ => (hh.mass j).le
  have g := w.c.hG
  have pi := Real.pi_pos
  have np := norm_pos_iff.2 hq
  have ca : Cn T a := hh.smooth
  have cH : Cn T (hub a) := fun t ht => (ca.d t ht).div (ca t ht) (hh.pos t ht).ne'
  have s0 : ∀ t ∈ T, 0 < ‖q‖ ^ 2 / a t ^ 2 + 12 * Real.pi * w.c.G * (∑ j, M j) / a t ^ 3 := fun t ht => by have := hh.pos t ht; positivity
  have cs : Cn T fun t => ‖q‖ ^ 2 / a t ^ 2 + 12 * Real.pi * w.c.G * (∑ j, M j) / a t ^ 3 := fun t ht =>
    (contDiffAt_const.div ((ca t ht).pow 2) (pow_ne_zero 2 (hh.pos t ht).ne')).add (contDiffAt_const.div ((ca t ht).pow 3) (pow_ne_zero 3 (hh.pos t ht).ne'))
  have cth : Cn T fun t => 3 * (deriv ga t - hub a t * al t) + ‖q‖ ^ 2 * be t / a t ^ 2 := fun t ht =>
    (contDiffAt_const.mul ((cC.d t ht).sub ((cH t ht).mul (cA t ht)))).add ((contDiffAt_const.mul (cB t ht)).div ((ca t ht).pow 2) (pow_ne_zero 2 (hh.pos t ht).ne'))
  obtain ⟨z, cz, ez⟩ : ∃ z : ℝ → ℝ, Cn T z ∧ ∀ t ∈ T, (‖q‖ ^ 2 / a t ^ 2 + 12 * Real.pi * w.c.G * (∑ j, M j) / a t ^ 3) * z t = 3 * (deriv ga t - hub a t * al t) + ‖q‖ ^ 2 * be t / a t ^ 2 :=
    ⟨fun t => (3 * (deriv ga t - hub a t * al t) + ‖q‖ ^ 2 * be t / a t ^ 2) / (‖q‖ ^ 2 / a t ^ 2 + 12 * Real.pi * w.c.G * (∑ j, M j) / a t ^ 3), fun t ht => (cth t ht).div (cs t ht) (s0 t ht).ne', fun t ht => mul_div_cancel₀ _ (s0 t ht).ne'⟩
  have H1 : ∀ t ∈ T, deriv (hub a) t = -(4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3)) := fun t ht => by
    have e := hh.ex.second t ht
    have r : rate (fun _ => 1) a = hub a := by funext t; simp [rate, hub]
    rw [r, div_one, l0] at e; linarith
  have d1 : ∀ t ∈ T, deriv (fun t => ga t + hub a t * z t) t = deriv ga t + (deriv (hub a) t * z t + hub a t * deriv z t) := fun t ht => ((cC.sl t ht).fun_add ((cH.sl t ht).fun_mul (cz.sl t ht))).deriv
  have d2 : ∀ t ∈ T, deriv (fun t => be t - z t) t = deriv be t - deriv z t := fun t ht => ((cB.sl t ht).fun_sub (cz.sl t ht)).deriv
  have d3 : ∀ j, flo q a (fun t => be t - z t) (h j) = fun t => flo q a be (h j) t - z t := fun j => by funext t; unfold flo; ring
  have cf : ∀ j, Cn T (flo q a be (h j)) := fun j t ht => (cB t ht).add ((((ca t ht).pow 2).mul ((ch j).d t ht)).div_const _)
  refine ⟨fun t => al t + deriv z t, fun t => be t - z t, fun t => ga t + hub a t * z t, fun t ht => (cA t ht).add (cz.d t ht), fun t ht => (cB t ht).sub (cz t ht), fun t ht => (cC t ht).add ((cH t ht).mul (cz t ht)), ⟨fun t ht => ?_, fun t ht => ?_, fun t ht => ?_, fun t ht j => ?_⟩, fun t ht => ?_⟩
  · have x := X.clock t ht
    rw [l0] at x ⊢; beta_reduce; rw [d1 t ht]
    linear_combination x + 3 * hub a t * z t * H1 t ht
  · have x := X.shift t ht
    have s : ∑ j, M j * flo q a (fun t => be t - z t) (h j) t = ∑ j, M j * flo q a be (h j) t - (∑ j, M j) * z t := by
      rw [Finset.sum_mul, ← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun j _ => by rw [d3]; ring
    rw [s]
    unfold theta at x ⊢
    rw [l0] at x ⊢; beta_reduce; rw [d1 t ht]
    linear_combination x + 2 * z t * H1 t ht
  · have x := X.slip t ht
    unfold LCC4.sig at x ⊢
    beta_reduce; rw [d2 t ht]; linear_combination x
  · have x := X.bits t ht j
    rw [d3, (((cf j).sl t ht).fun_sub (cz.sl t ht)).deriv, x]; ring
  · beta_reduce; rw [d1 t ht]
    linear_combination 3 * z t * H1 t ht - ez t ht

/-- E12 (b) -/
lemma e12b {h0 h1 : Fin k → ℝ} {t0 : ℝ} (l0 : w.lam = 0) (hh : Home w M m f T a nu mu) (hk : 0 < k) (hq : q ≠ 0) (ht : t0 ∈ T) :
    ∃ r > 0, Ioo (t0 - r) (t0 + r) ⊆ T ∧ ∃ (G : Ripple k) (al be ga : ℝ → ℝ) (h : Fin k → ℝ → ℝ), Smooth (Ioo (t0 - r) (t0 + r)) G ∧ Wave (Ioo (t0 - r) (t0 + r)) q al be ga h G ∧
      LCC12.Allows w (spread M m f) (Ioo (t0 - r) (t0 + r)) (stir (cosmos k a nu mu) a G) (fun _ _ => 0) ∧ ∀ j, h j t0 = h0 j ∧ deriv (h j) t0 = h1 j := by
  have A0 := sum_pos' hk hh.mass
  obtain ⟨r, r0, sub, h, ch, st, gr⟩ := heights w.c.hG A0 hq hh.op hh.smooth hh.pos h0 h1 ht
  have hh' : Home w M m f (Ioo (t0 - r) (t0 + r)) a nu mu := ⟨isOpen_Ioo, fun t h => hh.smooth t (sub h), fun t h => hh.pos t (sub h), hh.thr, hh.mass, ex_mono sub hh.ex⟩
  obtain ⟨al, be, ga, cA, cB, cC, X⟩ := made isOpen_Ioo hh'.smooth hh'.pos hq A0 hh'.ex ch gr
  obtain ⟨al', be', ga', cA', cB', cC', X', z⟩ := evened l0 hh' hq cA cB cC ch X
  have n := hh'.set1 (calm_smooth k _)
  have S : Smooth (Ioo (t0 - r) (t0 + r)) (song m f q a nu mu al' be' ga' h) := song_smooth hq hh'.smooth hh'.pos cA' cB' cC' ch n.cn n.cm
  have W : Wv (Ioo (t0 - r) (t0 + r)) q a al' be' ga' h (song m f q a nu mu al' be' ga' h) := ⟨isOpen_Ioo, hq, hh'.smooth, hh'.pos, cA', cB', cC', ch, song_wave⟩
  have R := (r1 k w M m f _ a nu mu _ isOpen_Ioo hh'.smooth hh'.pos hh.thr hh.mass hh'.ex S).2 (sings W X' n.cn n.cm)
  have A : LCC5.Allows w (spread M m f) (Ioo (t0 - r) (t0 + r)) (lay (cosmos k a nu mu) (asR a (song m f q a nu mu al' be' ga' h))) := ⟨R.metric, R.y, R.nu, R.kap, R.mu, R.P, R.Q, R.Z, R.Xi, R.v⟩
  have e2 : (fun (r : ℝ) (_ : Event) => r • (0 : Space)) = fun _ _ => 0 := by funext r e; exact smul_zero r
  have E := (e10 k w M m f _ a nu mu (asR a (song m f q a nu mu al' be' ga' h)) (fun _ => 0) l0 hh' (as_kept hh'.smooth S) (fun _ _ => contDiffAt_const) (Or.inr ⟨q, hq, fun i => ⟨fun _ => 0, fun _ => 0, fun e _ => by simp⟩⟩)).2
    ⟨A, fun e he i => ?_, fun e _ => div_zero' e⟩
  · rw [e2] at E
    exact ⟨r, r0, sub, _, al', be', ga', h, S, song_wave, E, st⟩
  · have g0 : ∀ e : Event, e 0 ∈ Ioo (t0 - r) (t0 + r) → gain a (asR a (song m f q a nu mu al' be' ga' h)) e = (fun _ => (0 : ℝ)) e := fun e he => by
      rw [wave_gain W e he]; exact (congrArg (· * Real.cos (phase q e)) (z _ he)).trans (zero_mul _)
    exact (on_D isOpen_Ioo g0 i.succ e he).trans (D0 _ _)
end

theorem e12 : E12 := ⟨fun _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ _ l0 hh hk hG hq W hl hb A => e12a l0 hh hk hG hq W hl hb A, fun _ _ _ _ _ _ _ _ _ _ _ _ _ l0 hh hk hq ht => e12b l0 hh hk hq ht⟩
end LCC12
