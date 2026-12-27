import LCC18_Later
import LCC19_Statement
import LCC19_p13Motion
import LCC19_p13Slip
import LCC19_p18DuoLater
import LCC19_p18Later5
/-! For the wider class of motions: what LCC18_Later proves of a motion, changed in 11 places where the wider class asks for it. ONE STATE AT ONE MOMENT, ONE STATE SHORTLY BEFORE AND AFTER, a wave let in. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC18
open LCC2 hiding Still
open LCC15 hiding Fm LQ LV Lr Lr_pos Lw Mov duo_later flat_drift mov_of_look ofJ one_of_even slc
open LCC1 LCC3
open LCC13
open LCC15.Rate (d_t d_x)
open LCC19.Rate
open LCC15.NearF (bdd_ev joint unif_ev)
open LCC19.NearF
open LCC18.Rate (bb)
open LCC18.NearF (rr zz uf qq)
namespace Later
open LCC18.Later hiding Q_is U_is V_is V_pos X_is Y_is b_is ga_is k_is mq_u mr_e mu_near mu_to mv_d mv_u p_is r_is sl_nb stp two_zero uf_fam v_is w_is z_is zz_fam
open LCC15.Later (top top0 le_top top_to)
open LCC19.Later
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S S' : Story k}
section two
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (F : Sheets K J S) (F' : Sheets K J S')
include oJ hA hK M M' F F'
/-- the same moving data at t: beat and slope are the same there -/
lemma two_zero (ht : t ∈ J) (m : Mov K A t S S') (x : ℝ) : zz S' (pt t x) - zz S (pt t x) = 0 ∧ uf S' (pt t x) - uf S (pt t x) = 0 := by
  refine ⟨sub_eq_zero.2 (m.Z x), sub_eq_zero.2 ?_⟩
  rw [← U_is (w := w) oJ hA hK M' F' ⟨t, ht⟩ x, ← U_is (w := w) oJ hA hK M F ⟨t, ht⟩ x]
  show LU S' t x = LU S t x
  unfold LU; rw [m.r, show Lz S' t = Lz S t from funext m.z]
/-- all as near as one likes, near t -/
lemma mq_u (ht : t ∈ J) (m : Mov K A t S S') (ε : ℝ) (hε : 0 < ε) : ∀ᶠ s in 𝓝 t, ∀ n : Ax K, |mq A S S' n s| ≤ ε := by
  have J' : ∀ {e : Event}, e 0 = t → e 0 ∈ J := fun h => by rwa [h]
  have a : ∀ b : Bool, ∀ᶠ s in 𝓝 t, ∀ x, |(zz S' (pt s x) - zz S (pt s x)) + sg b * (bb S' (pt s x) ^ 2 * (uf S' (pt s x) - uf S (pt s x)))| ≤ ε := fun b => by
    have v := unif_ev (t := t) (f := fun e => (zz S' e - zz S e) + sg b * (bb S' e ^ 2 * (uf S' e - uf S e))) hA
      (fun e he => ((z_c1 M' (J' he) oJ hA hK).continuousAt.sub (z_c1 M (J' he) oJ hA hK).continuousAt).add (continuousAt_const.mul (((b_c1 M' (J' he)).continuousAt.pow 2).mul ((u_c1 M' (J' he) oJ).continuousAt.sub (u_c1 M (J' he) oJ).continuousAt))))
      (((g_z M').pair (g_z M) fun a b => a - b).pair ((g_b M').pair ((g_u M').pair (g_u M) fun a b => a - b) fun b u => b ^ 2 * u) fun z u => z + sg b * u) ε hε
    filter_upwards [v] with s hs x
    have := hs x; obtain ⟨z1, z2⟩ := two_zero oJ hA hK M M' F F' ht m x
    simp only [z1, z2, mul_zero, add_zero, sub_zero] at this; exact this
  filter_upwards [mv_u oJ hA hK M M' F F' ht m ε hε, a true, a false] with s h a b n
  rcases n with n | ⟨c, x⟩
  · exact h n
  · cases c
    · exact b x
    · exact a x
end two
end Later
open LCC18.Later hiding Q_is U_is V_is V_pos X_is Y_is b_is ga_is k_is mq_u mr_e mu_near mu_to mv_d mv_u p_is r_is sl_nb stp two_zero uf_fam v_is w_is z_is zz_fam in
open LCC19.Later in
open LCC15.Later (top top0 le_top top_to) in
/-- ONE STATE AT ONE MOMENT, ONE STATE SHORTLY BEFORE AND AFTER -/
theorem later {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S S' : Story k} (oJ : IsOpen J) (ht : t ∈ J) (hA : 0 < A) (hK : Stuff K A) (hC : Carried K B)
    (hthr : ∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) (M : Motion w K J A S) (M' : Motion w K J A S') (F : Sheets K J S) (F' : Sheets K J S')
    (L : Look K t S S') (pc : ∀ s ∈ J, Pace A s S S') (W : ∀ s ∈ J, Within w K A s S) : ∀ᶠ s in 𝓝 t, Look K s S S' := by
  have m := (mov_of_look oJ hA hK hC M M' F F' ht (pc t ht) (W t ht) L).1
  have u := mq_u oJ hA hK M M' F F' ht m
  have : Nonempty (Ax K) := ⟨.inl (.inl 0)⟩
  -- the largest difference of the moving data
  let e : J → ℝ := fun i => top (mq (K := K) A S S') i
  have e0 : ∀ i, 0 ≤ e i := fun i => top0 _ _
  have et : Tendsto e (nearJ J t) (𝓝 0) := (top_to u).comp tendsto_comap
  have e1 : On (nearJ J t) (fun _ => 1) e := .one et (.self e)
  have le : ∀ᶠ i : J in nearJ J t, ∀ n : Ax K, |mq A S S' n i| ≤ 1 * |e i| := by
    have a : ∀ᶠ i : J in nearJ J t, ∀ n : Ax K, |mq A S S' n i| ≤ top (mq A S S') i := tendsto_comap.eventually (le_top u)
    filter_upwards [a] with i h n
    rw [one_mul, abs_of_nonneg (e0 i)]; exact h n
  have le' := le.mono fun (i : J) h => (mv_all (P := fun y => |y| ≤ 1 * |e i|)).1 fun n => h (.inl n)
  have hr : Od (nearJ J t) e fun i x => (ofJ w J S').r i x - (ofJ w J S).r i x := ⟨1, zero_le_one, le'.mono fun i h => h.1⟩
  have hX : Od (nearJ J t) e fun i (p : Bit (Km K)) => (ofJ w J S').X i p.1.1 p.1.2 - (ofJ w J S).X i p.1.1 p.1.2 := ⟨1, zero_le_one, le'.mono fun i h => h.2.2.1⟩
  have hw : Od (nearJ J t) e fun i (p : Bit (Km K)) => (ofJ w J S').w i p.1.1 p.1.2 - (ofJ w J S).w i p.1.1 p.1.2 := ⟨1, zero_le_one, le'.mono fun i h => h.2.2.2.1⟩
  have hk : On (nearJ J t) e fun i => Lk S' i - Lk S i := ⟨1, zero_le_one, le'.mono fun i h => h.2.2.2.2.1⟩
  have hV : On (nearJ J t) e fun i => LV S' A i - LV S A i := ⟨1, zero_le_one, le'.mono fun i h => h.2.2.2.2.2.1⟩
  have hI : On (nearJ J t) e fun i => Rd A (LQ S' i) - Rd A (LQ S i) := ⟨1, zero_le_one, le'.mono fun i h => h.2.2.2.2.2.2⟩
  -- the beat, and the slope of psi
  obtain ⟨o1, p1, D1⟩ := DuoL.exNr oJ hA hK M F ht
  obtain ⟨o2, p2, D2⟩ := DuoL.exNr oJ hA hK M' F' ht
  have hZ : Od (nearJ J t) e fun i x => LZ S' i x - LZ S i x := ⟨1, zero_le_one, le.mono fun i h x => (two_of h x).1⟩
  have hU : Od (nearJ J t) e fun i x => (ofJ w J S').U i x - (ofJ w J S).U i x := by
    have a : Od (nearJ J t) e fun i x => (ofJ w J S').b i x ^ 2 * (uf S' (pt i x) - uf S (pt i x)) := ⟨1, zero_le_one, le.mono fun i h x => by
      have := (two_of h x).2; show |(ofJ w J S').b i x ^ 2 * (uf S' (pt i x) - uf S (pt i x))| ≤ _; rw [show (ofJ w J S').b i x = bb S' (pt i x) from b_is oJ hA hK M' F' i x]; exact this⟩
    refine (Od.bd_mul (D2.lb.pow 2).inv a).congr fun i x => ?_
    have := (LCC18.Fm.b0 (ofJ w J S') i x).ne'
    rw [show (ofJ w J S').U i x = uf S' (pt i x) from U_is oJ hA hK M' F' i x, show (ofJ w J S).U i x = uf S (pt i x) from U_is oJ hA hK M F i x]
    field_simp
  have tz : Tw (nearJ J t) e (Gz J S') (Gz J S) := .of (bdJ (f := zz S) hA ht (fun e he => (z_c1 M he oJ hA hK).continuousAt) (g_z M)) hZ e1
  have hg : Od (nearJ J t) e fun i x => LZ S' i x * deriv (Lz S' i) x - LZ S i x * deriv (Lz S i) x := by
    have a := (tz.mul ((Tw.of D1.tU.bl hU e1).mul (Tw.of D1.tr.bl hr e1))).d
    refine a.congr fun i x => ?_
    have c : ∀ {T : Story k}, Motion w K J A T → LU T i x * Lr T i x = deriv (Lz T i) x := fun N => by unfold LU; exact div_mul_cancel₀ _ (Lr_pos N i.2 x).ne'
    show LZ S' i x * (LU S' i x * Lr S' i x) - LZ S i x * (LU S i x * Lr S i x) = _
    rw [c M, c M']
  -- so the uneven growth is near too
  have st := stuff_flat hK
  have sl := fun i : J => slc oJ hA hK M F i.2
  have sl' := fun i : J => slc oJ hA hK M' F' i.2
  have hQ : Od (nearJ J t) e fun i x => LQ S' i x - LQ S i x := tell (c := 4 * Real.pi * w.c.G) hA (m := Km K) (X1 := fun (i : J) j => LX S j i) (X2 := fun (i : J) j => LX S' j i) (w1 := fun (i : J) j => Lw S j i) (w2 := fun (i : J) j => Lw S' j i)
    (g1 := fun (i : J) x => LZ S i x * deriv (Lz S i) x) (g2 := fun (i : J) x => LZ S' i x * deriv (Lz S' i) x) (fun j => (st j).2.2.1) (fun j => (st j).1)
    (fun i j => ((sl i).X j).1) (fun i j => ((sl' i).X j).1) (fun i j => ((sl i).w j).1) (fun i j => ((sl' i).w j).1) (fun i => (sl i).Q.1) (fun i => (sl' i).Q.1) (fun i => (sl i).Q.2) (fun i => (sl' i).Q.2) (fun i => (sl i).Z.1.mul (sl i).z.c) (fun i => (sl' i).Z.1.mul (sl' i).z.c)
    (fun i φ φ' T => flat_drift oJ hA hK M F i.2 T) (fun i φ φ' T => flat_drift oJ hA hK M' F' i.2 T) (DuoL.bwJ oJ hA hK M F ht) hX hw hg (DuoL.densJ oJ hA hK M F ht) hI
  have tq : Tw (nearJ J t) e (Gq J S') (Gq J S) := .of (bdJ (f := qq S) hA ht (fun e he => (q_c1 M he oJ hA hK).continuousAt) (g_q M)) hQ e1
  -- two families
  obtain ⟨o, Du⟩ := duo_later oJ ht hA hK hC hthr M M' F F' L pc W e0 et hr hX hw hk hV (od_eff hQ hZ) hU
  have H := Du.close
  obtain ⟨C, C0, r⟩ := mr_e oJ hA hK M M' F F' ht (hthr _ ht) m.V Du H hk hV tq tz
  obtain ⟨C1, q1, h1⟩ := dZ Du H tq tz (bdJ (f := D 1 (uf S)) hA ht (fun e he => D_ca (u_c1 M he oJ) 1) ((g_u M).D 1))
  obtain ⟨C2, q2, h2⟩ := dU Du H tq tz (bdJ (f := D 1 (zz S)) hA ht (fun e he => D_ca (z_c1 M he oJ hA hK) 1) ((g_z M).D 1))
  obtain ⟨B4, q4, h4⟩ := bdd_ev (t := t) hA (fun e he => Still.k4_ca M' (by rwa [he])) (Still.k4_g M')
  obtain ⟨B5, q5, h5⟩ := bdd_ev (t := t) hA (fun e he => Still.k5_ca M' (by rwa [he])) (Still.k5_g M')
  obtain ⟨δ, δ0, nr⟩ := Metric.eventually_nhds_iff.1 ((oJ.eventually_mem ht).and ((eventually_comap.1 r).and ((eventually_comap.1 h1).and ((eventually_comap.1 h2).and (h4.and h5)))))
  -- so they stay zero for a while
  classical
  have z := settle (f := mq (K := K) A S S') (t := t) u ⟨C + C1 + C2 + (B4 + B5), by positivity, δ, δ0, fun n => by
    rcases n with n | ⟨b, x⟩
    · refine (step_rate (f := mq (K := K) A S S') (m := .inl n) (f' := fun s => if h : s ∈ J then mr w J A S S' n ⟨s, h⟩ else 0) C0 ?_ (fun s hs => ?_) fun s hs => ?_).wider (by linarith) le_rfl
      · have h0 : ∀ n : Ix K, mv A S S' n t = 0 := (mv_all (P := fun y => y = 0)).2 ⟨fun x => sub_eq_zero.2 (m.r x), fun x => sub_eq_zero.2 (m.z x), fun p => sub_eq_zero.2 (m.X _ _ p.2), fun p => sub_eq_zero.2 (m.w _ _ p.2), sub_eq_zero.2 m.k, sub_eq_zero.2 m.V, sub_eq_zero.2 m.Q⟩
        exact h0 n
      · have sJ := (nr hs).1
        simp only [sJ, dite_true]; exact mv_d oJ hA hK M M' F F' n ⟨s, sJ⟩
      · have sJ := (nr hs).1
        simp only [sJ, dite_true]
        exact ((nr hs).2.1 ⟨s, sJ⟩ rfl n).trans_eq (by rw [abs_of_nonneg (e0 _)])
    · intro s1 y hs1 hy
      have y0 : 0 ≤ y := (abs_nonneg _).trans (hy t (by simp) (.inr (b, x)))
      have ey : ∀ s, |s - t| ≤ |s1 - t| → ∀ sJ : s ∈ J, |e ⟨s, sJ⟩| ≤ y := fun s hs sJ => by rw [abs_of_nonneg (e0 _)]; exact ciSup_le (hy s hs)
      have near : ∀ s, |s - t| ≤ |s1 - t| → s ∈ J := fun s hs => (nr (hs.trans_lt hs1)).1
      have key := run_two (P := fun s x => zz S' (pt s x) - zz S (pt s x)) (V := fun s x => uf S' (pt s x) - uf S (pt s x)) (β := fun s x => bb S' (pt s x) ^ 2)
        (Pt := fun s x => D 0 (zz S') (pt s x) - D 0 (zz S) (pt s x)) (Vt := fun s x => D 0 (uf S') (pt s x) - D 0 (uf S) (pt s x)) (Px := fun s x => D 1 (zz S') (pt s x) - D 1 (zz S) (pt s x)) (Vx := fun s x => D 1 (uf S') (pt s x) - D 1 (uf S) (pt s x))
        (βt := fun s x => D 0 (fun z => bb S' z ^ 2) (pt s x)) (βx := fun s x => D 1 (fun z => bb S' z ^ 2) (pt s x)) (c := fun s x => S'.N (pt s x) / (rr S' (pt s x) * bb S' (pt s x))) (A := A) (t := t) (s1 := s1)
        (G1 := C1 * y) (G2 := C2 * y) (G3 := (B4 + B5) * y) hA (LCC18.Later.sg b) (by cases b <;> simp [LCC18.Later.sg])
        (fun s hs x => joint ((z_c1 M' (near s hs) oJ hA hK).continuousAt.sub (z_c1 M (near s hs) oJ hA hK).continuousAt)) (fun s hs x => joint ((u_c1 M' (near s hs) oJ).continuousAt.sub (u_c1 M (near s hs) oJ).continuousAt)) (fun s hs x => joint ((b_c1 M' (near s hs)).continuousAt.pow 2))
        (fun s hs x => by simp only [go_round (g_z M') s x, go_round (g_z M) s x]) (fun s hs x => by simp only [go_round (g_u M') s x, go_round (g_u M) s x]) (fun s hs => go_round (Still.g_b2 M') s)
        (fun s hs x => (d_t ((z_c1 M' (near s hs) oJ hA hK).differentiableAt (by simp))).sub (d_t ((z_c1 M (near s hs) oJ hA hK).differentiableAt (by simp))))
        (fun s hs x => (d_t ((u_c1 M' (near s hs) oJ).differentiableAt (by simp))).sub (d_t ((u_c1 M (near s hs) oJ).differentiableAt (by simp))))
        (fun s hs x => d_t (f := fun z => bb S' z ^ 2) ((Still.b2_c1 M' (near s hs)).differentiableAt (by simp)))
        (fun s hs x => (d_x ((z_c1 M' (near s hs) oJ hA hK).differentiableAt (by simp))).sub (d_x ((z_c1 M (near s hs) oJ hA hK).differentiableAt (by simp))))
        (fun s hs x => (d_x ((u_c1 M' (near s hs) oJ).differentiableAt (by simp))).sub (d_x ((u_c1 M (near s hs) oJ).differentiableAt (by simp))))
        (fun s hs x => d_x (f := fun z => bb S' z ^ 2) ((Still.b2_c1 M' (near s hs)).differentiableAt (by simp)))
        (fun s hs x => by
          obtain ⟨sJ, -, h1, h2, h4, h5⟩ := nr (hs.trans_lt hs1)
          have a := (h1 ⟨s, sJ⟩ rfl x).trans (mul_le_mul_of_nonneg_left (ey s hs sJ) q1)
          have r0 := (r_pos M' (e := pt s x) sJ).ne'; have b0' := (b0 M' (e := pt s x) sJ).ne'
          have al : Al (G w J S') ⟨s, sJ⟩ x = S'.N (pt s x) / (rr S' (pt s x) * bb S' (pt s x)) * bb S' (pt s x) ^ 2 := by
            unfold Al; rw [b_is oJ hA hK M' F']; show S'.N (pt s x) * bb S' (pt s x) / rr S' (pt s x) = _; field_simp
          refine le_of_eq_of_le (congrArg _ ?_) a
          rw [zz_fam oJ hA hK M' F' ⟨s, sJ⟩ x, zz_fam oJ hA hK M F ⟨s, sJ⟩ x, ← al]
          show _ = (Al (G w J S') ⟨s, sJ⟩ x - Al (G w J S) ⟨s, sJ⟩ x) * D 1 (uf S) (pt s x) + (Zl (G w J S') (Gq J S') (Gz J S') ⟨s, sJ⟩ x - Zl (G w J S) (Gq J S) (Gz J S) ⟨s, sJ⟩ x)
          ring)
        (fun s hs x => by
          obtain ⟨sJ, -, h1, h2, h4, h5⟩ := nr (hs.trans_lt hs1)
          have a := (h2 ⟨s, sJ⟩ rfl x).trans (mul_le_mul_of_nonneg_left (ey s hs sJ) q2)
          have r0 := (r_pos M' (e := pt s x) sJ).ne'; have b0' := (b0 M' (e := pt s x) sJ).ne'
          have bi : (G w J S').b ⟨s, sJ⟩ x = bb S' (pt s x) := b_is oJ hA hK M' F' ⟨s, sJ⟩ x
          have gm : S'.N (pt s x) / (rr S' (pt s x) * bb S' (pt s x)) = bb S' (pt s x) ^ 2 * Gm (G w J S') ⟨s, sJ⟩ x := by
            unfold Gm; rw [bi]; show _ = bb S' (pt s x) ^ 2 * (S'.N (pt s x) / (bb S' (pt s x) ^ 3 * rr S' (pt s x))); field_simp
          refine le_of_eq_of_le (congrArg _ ?_) a
          rw [uf_fam oJ hA hK M' F' ⟨s, sJ⟩ x, uf_fam oJ hA hK M F ⟨s, sJ⟩ x, gm]
          show _ = (G w J S').b ⟨s, sJ⟩ x ^ 2 * ((Gm (G w J S') ⟨s, sJ⟩ x - Gm (G w J S) ⟨s, sJ⟩ x) * D 1 (zz S) (pt s x) + (Ul (G w J S') (Gq J S') (Gz J S') ⟨s, sJ⟩ x - Ul (G w J S) (Gq J S) (Gz J S) ⟨s, sJ⟩ x))
          rw [bi]; ring)
        (fun s hs x => by
          obtain ⟨sJ, -, h1, h2, h4, h5⟩ := nr (hs.trans_lt hs1)
          have b0' := (b0 M' (e := pt s x) sJ).ne'
          have v := (two_of (hy s hs) x).2
          have pr : ∀ {a B : ℝ}, |a| ≤ B → |a * (bb S' (pt s x) ^ 2 * (uf S' (pt s x) - uf S (pt s x)))| ≤ B * y := fun {a B} h => by rw [abs_mul]; exact mul_le_mul h v (abs_nonneg _) ((abs_nonneg _).trans h)
          have e1 : D 0 (fun z => bb S' z ^ 2) (pt s x) * (uf S' (pt s x) - uf S (pt s x)) = Still.k4 S' (pt s x) * (bb S' (pt s x) ^ 2 * (uf S' (pt s x) - uf S (pt s x))) := by unfold Still.k4; field_simp
          have e2 : S'.N (pt s x) / (rr S' (pt s x) * bb S' (pt s x)) * D 1 (fun z => bb S' z ^ 2) (pt s x) * (uf S' (pt s x) - uf S (pt s x)) = Still.k5 S' (pt s x) * (bb S' (pt s x) ^ 2 * (uf S' (pt s x) - uf S (pt s x))) := by unfold Still.k5; field_simp
          rw [e1, e2]; have := pr (h4 x); have := pr (h5 x); linarith)
        (fun x => (two_zero oJ hA hK M M' F F' ht m x).1) (fun x => (two_zero oJ hA hK M M' F F' ht m x).2) x
      refine key.trans ?_
      have : 0 ≤ C * y * |s1 - t| := by positivity
      linarith [show (C + C1 + C2 + (B4 + B5)) * y * |s1 - t| = C * y * |s1 - t| + (C1 * y + C2 * y + (B4 + B5) * y) * |s1 - t| by ring]⟩
  -- and with them all the rest
  obtain ⟨⟨C5, _, h5'⟩, _⟩ := H.1
  obtain ⟨⟨C6, _, h6'⟩, _⟩ := H.2.1
  obtain ⟨C7, _, h7'⟩ := hQ
  have allB : ∀ᶠ s in 𝓝 t, ∀ x, LCC18.LB S' s x = LCC18.LB S s x := by
    filter_upwards [z, eventually_comap.1 h5', oJ.mem_nhds ht] with s z h1 hs x
    have ez : e ⟨s, hs⟩ = 0 := le_antisymm (ciSup_le fun n => by rw [z n, abs_zero]) (e0 _)
    exact sub_eq_zero.1 (abs_nonpos_iff.1 (by have := h1 ⟨s, hs⟩ rfl x; rwa [ez, abs_zero, mul_zero] at this))
  filter_upwards [z, eventually_comap.1 h5', eventually_comap.1 h6', eventually_comap.1 h7', oJ.mem_nhds ht, allB.eventually_nhds] with s z h1 h2 h3 hs nB
  have ez : e ⟨s, hs⟩ = 0 := le_antisymm (ciSup_le fun n => by rw [z n, abs_zero]) (e0 _)
  have zero : ∀ {C y : ℝ}, |y| ≤ C * |e ⟨s, hs⟩| → y = 0 := fun h => abs_nonpos_iff.1 (by rwa [ez, abs_zero, mul_zero] at h)
  obtain ⟨a, zz0, b, c, d, f, g⟩ := (mv_all (P := fun y => y = 0)).1 fun n => z (.inl n)
  have Z0 : ∀ x, LZ S' s x - LZ S s x = 0 := fun x => abs_nonpos_iff.1 (two_of (y := 0) (fun n => by rw [z n, abs_zero]) x).1
  have m' : Mov K A s S S' := ⟨fun x => sub_eq_zero.1 (a x), fun x => sub_eq_zero.1 (zz0 x), fun x => sub_eq_zero.1 (Z0 x), fun j q h => sub_eq_zero.1 (b ⟨(j, q), h⟩), fun j q h => sub_eq_zero.1 (c ⟨(j, q), h⟩), sub_eq_zero.1 d, sub_eq_zero.1 f, sub_eq_zero.1 g⟩
  exact (one_of_even oJ hA hK hC M M' F F' hs (pc s hs) (W s hs) m' (fun x => sub_eq_zero.1 (zero (h1 ⟨s, hs⟩ rfl x))) (fun x => sub_eq_zero.1 (zero (h2 ⟨s, hs⟩ rfl x))) (fun x => sub_eq_zero.1 (zero (h3 ⟨s, hs⟩ rfl x))) fun x => Filter.EventuallyEq.deriv_eq (nB.mono fun _ h => h x)).look
end LCC19
