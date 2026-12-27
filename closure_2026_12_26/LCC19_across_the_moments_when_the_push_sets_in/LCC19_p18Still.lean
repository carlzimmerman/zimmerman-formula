import LCC18_Still
import LCC19_Statement
import LCC19_Grow
import LCC19_p15Ends1
import LCC19_p18Run
import LCC19_p18State
/-! For the wider class of motions: what LCC18_Still proves of a motion, changed in 12 places where the wider class asks for it. X4, LCC18's H4: THE WAVE DOES NOT START BY ITSELF. Where it is not at one moment, neither in the lengths nor in their rates, it is not shortly before and after; and so at no time of a connected stretch. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC18
open LCC2 hiding Still
open LCC15
open LCC1 LCC3
open LCC13
open LCC9 (Glued)
open LCC15.Rate (d_t d_x aa)
open LCC19.Rate
open LCC15.NearF (bdd_ev unif_ev joint)
open LCC19.NearF
open LCC18.Rate hiding Gd_h11 Gd_wave LQ_ss LZ_zs a_t b0 b_c2 b_d b_t dN_none force gam_L grow_flat h_t kk_mb logb_t mb0_ss mb1_ss mb2_ss mb_fl mb_flat mom0 on_c1 on_fl on_glue own_sq q_tri r_d r_dt root_ab root_sqrt sq_a ss_fl tw_dt tw_two upw_c1 upw_fl upw_glue wave_t wave_weak zs_fl
open LCC18.NearF (rr zz uf)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
namespace Still
open LCC18.Still hiding b2_c1 beat ever g_b2 g_nb g_nd k1_ca k1_g k2_ca k2_g k3_ca k3_g k4_ca k4_g k5_ca k5_g nb_c1 nd_c1 near slope
section one
variable (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J)
include M he
lemma nb_c1 : ContDiffAt ℝ 1 (fun z => S.N z * bb S z) e := (n1 M he).mul (b_c1 M he)
lemma nd_c1 : ContDiffAt ℝ 1 (fun z => S.N z / bb S z ^ 3) e := (n1 M he).div ((b_c1 M he).pow 3) (pow_pos (b0 M he) 3).ne'
lemma b2_c1 : ContDiffAt ℝ 1 (fun z => bb S z ^ 2) e := (b_c1 M he).pow 2
lemma k1_ca : ContinuousAt (k1 S) e := (D_ca (nb_c1 M he) 1).div ((r_c1 M he).continuousAt.mul ((b_c1 M he).continuousAt.pow 2)) (mul_pos (r_pos M he) (pow_pos (b0 M he) 2)).ne'
lemma k2_ca (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) : ContinuousAt (k2 S) e := (continuousAt_const.mul (n1 M he).continuousAt).mul ((((mb_c1 M he oJ hA hK 0 0).sub (((mb_c1 M he oJ hA hK 1 1).add (mb_c1 M he oJ hA hK 2 2)).div_const 2)).div_const 3).continuousAt)
lemma k3_ca : ContinuousAt (k3 S) e := (((b_c1 M he).continuousAt.pow 2).mul (D_ca (nd_c1 M he) 1)).div (r_c1 M he).continuousAt (r_pos M he).ne'
lemma k4_ca : ContinuousAt (k4 S) e := (D_ca (b2_c1 M he) 0).div ((b_c1 M he).continuousAt.pow 2) (pow_pos (b0 M he) 2).ne'
lemma k5_ca : ContinuousAt (k5 S) e :=
  (((n1 M he).continuousAt.div ((r_c1 M he).continuousAt.mul (b_c1 M he).continuousAt) (mul_pos (r_pos M he) (b0 M he)).ne').mul (D_ca (b2_c1 M he) 1)).div ((b_c1 M he).continuousAt.pow 2) (pow_pos (b0 M he) 2).ne'
omit he
omit he in
lemma g_nb : Glued A fun z => S.N z * bb S z := M.glued.1.pair (g_b M) fun a b => a * b
lemma g_nd : Glued A fun z => S.N z / bb S z ^ 3 := M.glued.1.pair (g_b M) fun a b => a / b ^ 3
lemma g_b2 : Glued A fun z => bb S z ^ 2 := (g_b M).map fun b => b ^ 2
lemma k1_g : Glued A (k1 S) := ((g_nb M).D 1).pair ((g_r M).pair (g_b M) fun r b => r * b ^ 2) fun a b => a / b
lemma k2_g : Glued A (k2 S) := M.glued.1.pair (glue_mb M) fun n m => 3 * n * ((m 0 0 - (m 1 1 + m 2 2) / 2) / 3)
lemma k3_g : Glued A (k3 S) := (((g_b M).pair ((g_nd M).D 1) fun b d => b ^ 2 * d).pair (g_r M) fun a r => a / r)
lemma k4_g : Glued A (k4 S) := ((g_b2 M).D 0).pair (g_b M) fun a b => a / b ^ 2
lemma k5_g : Glued A (k5 S) := ((M.glued.1.pair ((g_r M).pair (g_b M) fun r b => r * b) fun n r => n / r).pair ((g_b2 M).D 1) fun a d => a * d).pair (g_b M) fun a b => a / b ^ 2
end one
section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S)
include oJ hA hK M F
/-- the beat's rate, less what runs -/
lemma beat {e : Event} (he : e 0 ∈ J) : D 0 (zz S) e - S.N e / (rr S e * bb S e) * bb S e ^ 2 * D 1 (uf S) e = k1 S e * (bb S e ^ 2 * uf S e) - k2 S e * zz S e := by
  have r0 := (r_pos M he).ne'; have b0' := (b0 M he).ne'
  rw [beat_dt oJ hA hK M F he, D_mul (F := fun z => S.N z * bb S z) (G := uf S) ((nb_c1 M he).differentiableAt (by simp)) ((u_c1 M he oJ).differentiableAt (by simp)) 1]
  unfold k1 k2; field_simp; ring
lemma slope {e : Event} (he : e 0 ∈ J) : bb S e ^ 2 * D 0 (uf S) e - S.N e / (rr S e * bb S e) * D 1 (zz S) e = k3 S e * zz S e - k2 S e * (bb S e ^ 2 * uf S e) := by
  have r0 := (r_pos M he).ne'; have b0' := (b0 M he).ne'
  rw [slope_dt oJ M F he, show (fun z => S.N z * zz S z / bb S z ^ 3) = fun z => S.N z / bb S z ^ 3 * zz S z from funext fun z => by ring,
    D_mul (F := fun z => S.N z / bb S z ^ 3) (G := zz S) ((nd_c1 M he).differentiableAt (by simp)) ((z_c1 M he oJ hA hK).differentiableAt (by simp)) 1]
  unfold k3 k2; field_simp; ring
/-- none at t: none shortly before and after -/
theorem near (ht : t ∈ J) (q : ∀ x, zz S (pt t x) = 0 ∧ uf S (pt t x) = 0) : ∀ᶠ s in 𝓝 t, ∀ x, zz S (pt s x) = 0 ∧ uf S (pt s x) = 0 := by
  have J' : ∀ {e : Event}, e 0 = t → e 0 ∈ J := fun h => by rwa [h]
  obtain ⟨B1, p1, h1⟩ := bdd_ev (t := t) hA (fun e he => k1_ca M (J' he)) (k1_g M)
  obtain ⟨B2, p2, h2⟩ := bdd_ev (t := t) hA (fun e he => k2_ca M (J' he) oJ hA hK) (k2_g M)
  obtain ⟨B3, p3, h3⟩ := bdd_ev (t := t) hA (fun e he => k3_ca M (J' he)) (k3_g M)
  obtain ⟨B4, p4, h4⟩ := bdd_ev (t := t) hA (fun e he => k4_ca M (J' he)) (k4_g M)
  obtain ⟨B5, p5, h5⟩ := bdd_ev (t := t) hA (fun e he => k5_ca M (J' he)) (k5_g M)
  let sg : Bool → ℝ := fun b => cond b 1 (-1)
  let f : Bool × ℝ → ℝ → ℝ := fun m s => zz S (pt s m.2) + sg m.1 * (bb S (pt s m.2) ^ 2 * uf S (pt s m.2))
  obtain ⟨δ, δ0, nr⟩ := Metric.eventually_nhds_iff.1 ((oJ.eventually_mem ht).and (h1.and (h2.and (h3.and (h4.and h5)))))
  have u : ∀ ε : ℝ, 0 < ε → ∀ᶠ s in 𝓝 t, ∀ m, |f m s| ≤ ε := fun ε hε => by
    have a : ∀ b : Bool, ∀ᶠ s in 𝓝 t, ∀ x, |f (b, x) s| ≤ ε := fun b => by
      have v := unif_ev (t := t) (f := fun e => zz S e + sg b * (bb S e ^ 2 * uf S e)) hA
        (fun e he => (z_c1 M (J' he) oJ hA hK).continuousAt.add (continuousAt_const.mul (((b_c1 M (J' he)).continuousAt.pow 2).mul (u_c1 M (J' he) oJ).continuousAt)))
        ((g_z M).pair ((g_b M).pair (g_u M) fun b u => b ^ 2 * u) fun z u => z + sg b * u) ε hε
      filter_upwards [v] with s hs x
      have := hs x; simp only [(q x).1, (q x).2, mul_zero, add_zero, sub_zero] at this; exact this
    filter_upwards [a true, a false] with s a b m
    obtain ⟨m, x⟩ := m; cases m
    · exact b x
    · exact a x
  have z := Later.settle (f := f) (t := t) u ⟨(B1 + B2) + (B3 + B2) + (B4 + B5), by positivity, δ, δ0, fun m s1 y hs1 hy => by
    have ok : ∀ s, |s - t| ≤ |s1 - t| → s ∈ J ∧ (∀ x, |k1 S (pt s x)| ≤ B1) ∧ (∀ x, |k2 S (pt s x)| ≤ B2) ∧ (∀ x, |k3 S (pt s x)| ≤ B3) ∧ (∀ x, |k4 S (pt s x)| ≤ B4) ∧ ∀ x, |k5 S (pt s x)| ≤ B5 :=
      fun s hs => nr (hs.trans_lt hs1)
    have sm : ∀ s, |s - t| ≤ |s1 - t| → ∀ x, |zz S (pt s x)| ≤ y ∧ |bb S (pt s x) ^ 2 * uf S (pt s x)| ≤ y := fun s hs x => by
      have a := abs_le.1 (hy s hs (true, x)); have b := abs_le.1 (hy s hs (false, x))
      simp only [f, sg, cond_true, cond_false] at a b
      constructor <;> rw [abs_le] <;> constructor <;> linarith
    have y0 : 0 ≤ y := (abs_nonneg _).trans (sm t (by simp) 0).1
    have pr : ∀ {a b B : ℝ}, |a| ≤ B → |b| ≤ y → |a * b| ≤ B * y := fun {a b B} h h' => by rw [abs_mul]; exact mul_le_mul h h' (abs_nonneg _) ((abs_nonneg _).trans h)
    have key := run_two (P := fun s x => zz S (pt s x)) (V := fun s x => uf S (pt s x)) (β := fun s x => bb S (pt s x) ^ 2) (Pt := fun s x => D 0 (zz S) (pt s x)) (Vt := fun s x => D 0 (uf S) (pt s x))
      (Px := fun s x => D 1 (zz S) (pt s x)) (Vx := fun s x => D 1 (uf S) (pt s x)) (βt := fun s x => D 0 (fun z => bb S z ^ 2) (pt s x)) (βx := fun s x => D 1 (fun z => bb S z ^ 2) (pt s x))
      (c := fun s x => S.N (pt s x) / (rr S (pt s x) * bb S (pt s x))) (A := A) (t := t) (s1 := s1) (G1 := (B1 + B2) * y) (G2 := (B3 + B2) * y) (G3 := (B4 + B5) * y) hA (sg m.1) (by cases m.1 <;> simp [sg])
      (fun s hs x => joint (z_c1 M (ok s hs).1 oJ hA hK).continuousAt) (fun s hs x => joint (u_c1 M (ok s hs).1 oJ).continuousAt) (fun s hs x => joint ((b_c1 M (ok s hs).1).continuousAt.pow 2))
      (fun s hs => go_round (g_z M) s) (fun s hs => go_round (g_u M) s) (fun s hs => go_round (g_b2 M) s)
      (fun s hs x => d_t ((z_c1 M (ok s hs).1 oJ hA hK).differentiableAt (by simp))) (fun s hs x => d_t ((u_c1 M (ok s hs).1 oJ).differentiableAt (by simp))) (fun s hs x => d_t (f := fun z => bb S z ^ 2) ((b2_c1 M (ok s hs).1).differentiableAt (by simp)))
      (fun s hs x => d_x ((z_c1 M (ok s hs).1 oJ hA hK).differentiableAt (by simp))) (fun s hs x => d_x ((u_c1 M (ok s hs).1 oJ).differentiableAt (by simp))) (fun s hs x => d_x (f := fun z => bb S z ^ 2) ((b2_c1 M (ok s hs).1).differentiableAt (by simp)))
      (fun s hs x => by
        obtain ⟨sJ, b1, b2, b3, b4, b5⟩ := ok s hs; obtain ⟨y1, y2⟩ := sm s hs x
        rw [beat oJ hA hK M F (e := pt s x) sJ]; refine (abs_sub _ _).trans ?_; have := pr (b1 x) y2; have := pr (b2 x) y1; linarith)
      (fun s hs x => by
        obtain ⟨sJ, b1, b2, b3, b4, b5⟩ := ok s hs; obtain ⟨y1, y2⟩ := sm s hs x
        rw [slope oJ hA hK M F (e := pt s x) sJ]; refine (abs_sub _ _).trans ?_; have := pr (b3 x) y1; have := pr (b2 x) y2; linarith)
      (fun s hs x => by
        obtain ⟨sJ, b1, b2, b3, b4, b5⟩ := ok s hs; obtain ⟨y1, y2⟩ := sm s hs x
        have b0' := (b0 M (e := pt s x) sJ).ne'
        have e1 : D 0 (fun z => bb S z ^ 2) (pt s x) * uf S (pt s x) = k4 S (pt s x) * (bb S (pt s x) ^ 2 * uf S (pt s x)) := by unfold k4; field_simp
        have e2 : S.N (pt s x) / (rr S (pt s x) * bb S (pt s x)) * D 1 (fun z => bb S z ^ 2) (pt s x) * uf S (pt s x) = k5 S (pt s x) * (bb S (pt s x) ^ 2 * uf S (pt s x)) := by unfold k5; field_simp
        rw [e1, e2]; have := pr (b4 x) y2; have := pr (b5 x) y2; linarith)
      (fun x => (q x).1) (fun x => (q x).2) m.2
    exact key.trans_eq (by ring)⟩
  filter_upwards [z, oJ.mem_nhds ht] with s hs sJ x
  have a := hs (true, x); have b := hs (false, x)
  simp only [f, sg, cond_true, cond_false] at a b
  have c : bb S (pt s x) ^ 2 * uf S (pt s x) = 0 := by linarith
  exact ⟨by linarith, (mul_eq_zero.1 c).resolve_left (pow_pos (b0 M (e := pt s x) sJ) 2).ne'⟩
/-- none at one moment: none at all -/
theorem ever (cJ : IsPreconnected J) (ht : t ∈ J) (q : ∀ x, zz S (pt t x) = 0 ∧ uf S (pt t x) = 0) : ∀ s ∈ J, ∀ x, zz S (pt s x) = 0 ∧ uf S (pt s x) = 0 := by
  let T : Set ℝ := {s | ∀ x, zz S (pt s x) = 0 ∧ uf S (pt s x) = 0}
  have W : interior T ⊆ T := interior_subset
  have a : J ⊆ interior T := by
    refine cJ.subset_of_closure_inter_subset isOpen_interior ⟨t, ht, mem_interior_iff_mem_nhds.2 (near oJ hA hK M F ht q)⟩ ?_
    rintro s ⟨c, hs⟩
    have at_pt : ∀ r x, Ends.at_time (pt s x) r = pt r x := fun r x => by funext i; fin_cases i <;> rfl
    refine mem_interior_iff_mem_nhds.2 (near oJ hA hK M F hs fun x => ⟨?_, ?_⟩)
    · exact Ends.pass (f := zz S) (g := fun _ => 0) (e := pt s x) c (z_c1 M (e := pt s x) hs oJ hA hK).continuousAt continuousAt_const fun r hr => by rw [at_pt]; exact (W hr x).1
    · exact Ends.pass (f := uf S) (g := fun _ => 0) (e := pt s x) c (u_c1 M (e := pt s x) hs oJ).continuousAt continuousAt_const fun r hr => by rw [at_pt]; exact (W hr x).2
  exact fun s hs => W (a hs)
end eqs
end Still
/-- H4: IT DOES NOT START BY ITSELF -/
theorem h4 : LCC19.X4 := fun k w K J A t c S oJ cJ ht hA hK M F h0 => by
  have dw : ∀ {e : Event}, e 0 ∈ J → DifferentiableAt ℝ (wave S) e := fun he => (log_c2 oJ M he).2.differentiableAt (by simp)
  have p1 := h_pos M (e := pt t 0) ht 1; have p2 := h_pos M (e := pt t 0) ht 2
  have c0 : 0 < c := by
    have := (h0 (pt t 0) rfl).1; rw [this] at p1; exact (pos_iff_pos_of_mul_pos p1).2 p2
  have w0 : ∀ x, wave S (pt t x) = Real.log c / 4 := fun x => by
    have p := (h_pos M (e := pt t x) ht 2).ne'
    unfold wave; rw [(h0 (pt t x) rfl).1, mul_div_assoc, div_self p, mul_one]
  have q : ∀ x, zz S (pt t x) = 0 ∧ uf S (pt t x) = 0 := fun x => by
    constructor
    · have a := State.stretch_mb oJ M F (e := pt t x) ht 1 2
      rw [(h0 (pt t x) rfl).2, sub_self] at a
      unfold zz; rw [← a]; ring
    · have a := d_x (dw (e := pt t x) ht)
      rw [show (fun y => wave S (pt t y)) = fun _ => Real.log c / 4 from funext w0] at a
      unfold uf; rw [a.unique (hasDerivAt_const _ _), zero_div]
  have z := Still.ever oJ hA hK M F cJ ht q
  have dt : ∀ s ∈ J, ∀ x, D 0 (wave S) (pt s x) = 0 := fun s hs x => by
    have a := (z s hs x).1
    have b := (pow_pos (Rate.b0 M (e := pt s x) hs) 3).ne'
    unfold zz at a
    rw [Rate.wave_t oJ M F (e := pt s x) hs]; unfold Rate.zs; rw [(mul_eq_zero.1 a).resolve_right b, mul_zero]
  have dx : ∀ s ∈ J, ∀ x, D 1 (wave S) (pt s x) = 0 := fun s hs x => by
    have a := (z s hs x).2
    unfold uf at a; exact (div_eq_zero_iff.1 a).resolve_right (r_pos M (e := pt s x) hs).ne'
  have ws : ∀ s ∈ J, ∀ x, wave S (pt s x) = Real.log c / 4 := fun s hs x => by
    have a : wave S (pt s x) = wave S (pt s 0) := is_const_of_deriv_eq_zero (f := fun y => wave S (pt s y)) (fun y => (d_x (dw (e := pt s y) hs)).differentiableAt) (fun y => by rw [(d_x (dw (e := pt s y) hs)).deriv, dx s hs]) x 0
    have b : wave S (pt s 0) = wave S (pt t 0) := oJ.is_const_of_deriv_eq_zero cJ (f := fun r => wave S (pt r 0)) (fun r hr => (d_t (dw (e := pt r 0) hr)).differentiableAt.differentiableWithinAt)
      (fun r hr => by show deriv _ r = 0; rw [(d_t (dw (e := pt r 0) hr)).deriv, dt r hr]) hs ht
    rw [a, b, w0]
  have all : ∀ e, e 0 ∈ J → S.h e 1 1 = c * S.h e 2 2 := fun e he => by
    have p := h_pos M he 1; have p' := h_pos M he 2
    have a := ws (e 0) he (e 1)
    rw [← lane_pt, ← Rate.z_fl F e he] at a
    unfold wave at a
    have b := Real.log_injOn_pos (div_pos p p') c0 (by linarith)
    exact (div_eq_iff p'.ne').1 b
  exact ⟨all, fun c1 => { stuff := F.stuff, clock := F.clock, shape := F.shape, round := fun e he => ⟨by rw [all e he, c1, one_mul], F.straight e he⟩, push := F.push, places := F.places }⟩
end LCC19
