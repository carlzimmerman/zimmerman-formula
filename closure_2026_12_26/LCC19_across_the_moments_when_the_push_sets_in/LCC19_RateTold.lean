import LCC19_DuoLate
import LCC19_Slow
import LCC19_p18Later
/-! HOW FAST THE LENGTHS GROW IS TOLD BY THE ONE SLICE. Two motions with the same matter, lengths, clock and push at the time t: all their moving data change at the same rates there, so shortly before and after these data differ by less than any share of the time gone by; lengths are at most a fixed number of times as far apart as these data; so they grow at the same rate at t. No slope in time of the flux is asked for, which is why t may be a moment at which the push sets in. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC18
open LCC2 hiding Still
open LCC15 hiding Fm LB LQ LV Lr Lr_pos Lw Mov duo_later flat_drift mov_of_look ofJ one_of_even slc
open LCC1 LCC3
open LCC13
open LCC15.Rate (d_t d_x)
open LCC19.Rate
open LCC15.NearF (bdd_ev joint unif_ev)
open LCC19.NearF
open LCC18.Rate (bb)
open LCC18.NearF (rr zz uf qq lb ww g_r g_z g_u g_b g_wave g_lb g_w g_v g_q r_c1 b_c1 u_c1 lb_c1 r_pos)
open LCC18.Later hiding Q_is U_is V_is V_pos X_is Y_is b_is ga_is k_is mq_u mr_e mu_near mu_to mv_d mv_u p_is r_is sl_nb stp two_zero uf_fam v_is w_is z_is zz_fam
open LCC15.Later (top top0 le_top top_to bd_num Mu Th)
open LCC19.Later
open LCC19.Scale (sc eqv)
open LCC19.Slow (slow slow_num slope_same)

theorem rate_told {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t : ℝ} {S S' : Story k} (oJ : IsOpen J) (ht : t ∈ J) (hA : 0 < A) (hK : Stuff K A) (hC : Carried K B)
    (hthr : ContDiffAt ℝ 2 w.thr (S.F.mu (pt t 0))) (M : Motion w K J A S) (M' : Motion w K J A S') (F : Sheets K J S) (F' : Sheets K J S') (W : Within w K A t S)
    (m : Mov K A t S S') (eB : ∀ x, LB S' t x = LB S t x) (eN : ∀ x, LN S' t x = LN S t x) (eY : ∀ x, LY S' t x = LY S t x) : ∀ x, deriv (fun s => LB S' s x) t = deriv (fun s => LB S s x) t := by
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
  have stf := stuff_flat hK
  have sl := fun i : J => slc oJ hA hK M F i.2
  have sl' := fun i : J => slc oJ hA hK M' F' i.2
  have hQ : Od (nearJ J t) e fun i x => LQ S' i x - LQ S i x := tell (c := 4 * Real.pi * w.c.G) hA (m := Km K) (X1 := fun (i : J) j => LX S j i) (X2 := fun (i : J) j => LX S' j i) (w1 := fun (i : J) j => Lw S j i) (w2 := fun (i : J) j => Lw S' j i)
    (g1 := fun (i : J) x => LZ S i x * deriv (Lz S i) x) (g2 := fun (i : J) x => LZ S' i x * deriv (Lz S' i) x) (fun j => (stf j).2.2.1) (fun j => (stf j).1)
    (fun i j => ((sl i).X j).1) (fun i j => ((sl' i).X j).1) (fun i j => ((sl i).w j).1) (fun i j => ((sl' i).w j).1) (fun i => (sl i).Q.1) (fun i => (sl' i).Q.1) (fun i => (sl i).Q.2) (fun i => (sl' i).Q.2) (fun i => (sl i).Z.1.mul (sl i).z.c) (fun i => (sl' i).Z.1.mul (sl' i).z.c)
    (fun i φ φ' T => flat_drift oJ hA hK M F i.2 T) (fun i φ φ' T => flat_drift oJ hA hK M' F' i.2 T) (DuoL.bwJ oJ hA hK M F ht) hX hw hg (DuoL.densJ oJ hA hK M F ht) hI
  have tq : Tw (nearJ J t) e (Gq J S') (Gq J S) := .of (bdJ (f := qq S) hA ht (fun e he => (q_c1 M he oJ hA hK).continuousAt) (g_q M)) hQ e1
  -- two families, the clock of the second read at the pace of the first
  obtain ⟨s, st, o, Du⟩ := duo_late oJ ht hA hK hC M M' F F' W m eB eN eY e0 et hr hX hw hk hV (od_eff hQ hZ) hU
  have H := Du.close
  -- at t itself nothing differs
  have m0 : ∀ n : Ax K, mq A S S' n t = 0 := fun n => abs_nonpos_iff.1 (le_of_forall_pos_le_add fun ε hε => by rw [zero_add]; exact (u ε hε).self_of_nhds n)
  have et0 : e ⟨t, ht⟩ = 0 := le_antisymm (ciSup_le fun n => by rw [m0 n, abs_zero]) (e0 _)
  have at0 : ∀ {α : Type} {f : J → α → ℝ}, Od (nearJ J t) e f → ∀ x, f ⟨t, ht⟩ x = 0 := fun {α f} ⟨C, _, h⟩ x => by
    have := (eventually_comap.1 h).self_of_nhds ⟨t, ht⟩ rfl x
    rw [et0, abs_zero, mul_zero] at this; exact abs_nonpos_iff.1 this
  -- so all rates agree there
  have P := stp oJ hA hK M F ht Du
  obtain ⟨tm, tT⟩ := mu_near oJ hA hK M M' F F' ht hthr m.V Du.e1 hV
  have tk : Tw (nearJ J t) e (fun i (_ : ℝ) => Lk S' i) fun i _ => Lk S i := .of (bd_num (k_is (w := w) oJ hA hK M F ⟨t, ht⟩).continuousAt) hk.fn Du.e1
  have E := eqv (ofJ w J S') st
  have R1 : ∀ x, Rr (G w J S') (Gq J S') ⟨t, ht⟩ x = Rr (G w J S) (Gq J S) ⟨t, ht⟩ x := fun x => (E.Rr _ x).symm.trans (sub_eq_zero.1 (at0 (dRr Du H tq) x))
  have R2 : ∀ x, Rz (G w J S') (Gz J S') ⟨t, ht⟩ x = Rz (G w J S) (Gz J S) ⟨t, ht⟩ x := fun x => (E.Rz _ x).symm.trans (sub_eq_zero.1 (at0 (dRz Du H tz) x))
  have R3 : ∀ j q, Km K j q ≠ 0 → RX (G w J S') ⟨t, ht⟩ j q = RX (G w J S) ⟨t, ht⟩ j q := fun j q h => (E.RX j q).symm.trans (sub_eq_zero.1 (at0 (dRX Du H P) ⟨(j, q), h⟩))
  have R4 : ∀ j q, Km K j q ≠ 0 → Rw w.c (Km K) (Kh K) (G w J S') (Gq J S') ⟨t, ht⟩ j q = Rw w.c (Km K) (Kh K) (G w J S) (Gq J S) ⟨t, ht⟩ j q := fun j q h =>
    (E.Rw _ j q).symm.trans (sub_eq_zero.1 (at0 (dRw Du H tq P) ⟨(j, q), h⟩))
  have R5 : Rk A w.c (G w J S') (Th w J S') (Mu J S') ⟨t, ht⟩ = Rk A w.c (G w J S) (Th w J S) (Mu J S) ⟨t, ht⟩ := (E.Rk _ _).symm.trans (sub_eq_zero.1 (at0 (α := Unit) (dRk Du H tT tm).fn ()))
  have R6 : RV A (G w J S') (fun i => Lk S' i) ⟨t, ht⟩ = RV A (G w J S) (fun i => Lk S i) ⟨t, ht⟩ := (E.RV _).symm.trans (sub_eq_zero.1 (at0 (α := Unit) (dRV Du H tk).fn ()))
  have R7 : RQ A w.c (Km K) (G w J S') (Gq J S') (Gz J S') ⟨t, ht⟩ = RQ A w.c (Km K) (G w J S) (Gq J S) (Gz J S) ⟨t, ht⟩ :=
    (E.RQ _ _).symm.trans (sub_eq_zero.1 (at0 (α := Unit) (dRQ Du H tq tz P (fun i => (sl i).Q.1) (fun i => (sl' i).Q.1) (fun i => (sl i).Z.1) (fun i => (sl' i).Z.1)).fn ()))
  -- beat and slope of psi
  have eQ : ∀ x, LQ S' t x = LQ S t x := fun x => sub_eq_zero.1 (at0 hQ x)
  have eU : ∀ x, LU S' t x = LU S t x := fun x => sub_eq_zero.1 (at0 hU x)
  have eB' : ∀ x, deriv (LB S' t) x = deriv (LB S t) x := fun x => by rw [show LB S' t = LB S t from funext eB]
  have eN' : ∀ x, deriv (LN S' t) x = deriv (LN S t) x := fun x => by rw [show LN S' t = LN S t from funext eN]
  have ez : ∀ x, zz S' (pt t x) = zz S (pt t x) := m.Z
  have eu : ∀ x, uf S' (pt t x) = uf S (pt t x) := fun x => sub_eq_zero.1 (two_zero oJ hA hK M M' F F' ht m x).2
  have R8 : ∀ x, D 0 (zz S') (pt t x) = D 0 (zz S) (pt t x) := fun x => by
    have a : D 1 (uf S') (pt t x) = D 1 (uf S) (pt t x) := (d_x ((u_c1 M' (e := pt t x) ht oJ).differentiableAt (by simp))).unique
      ((d_x ((u_c1 M (e := pt t x) ht oJ).differentiableAt (by simp))).congr_of_eventuallyEq (.of_forall eu))
    rw [show pt t x = pt (⟨t, ht⟩ : J) x from rfl, zz_fam oJ hA hK M' F' ⟨t, ht⟩ x, zz_fam oJ hA hK M F ⟨t, ht⟩ x]
    show Al _ _ x * D 1 (uf S') (pt t x) + _ = Al _ _ x * D 1 (uf S) (pt t x) + _
    rw [a]
    show LN S' t x * Real.exp (LB S' t x) / Lr S' t x * _ + ((deriv (LN S' t) x + LN S' t x * deriv (LB S' t) x) * Real.exp (LB S' t x) / Lr S' t x * LU S' t x - 3 * LN S' t x * (LQ S' t x / Real.exp (LB S' t x) ^ 3) * LZ S' t x)
      = LN S t x * Real.exp (LB S t x) / Lr S t x * _ + ((deriv (LN S t) x + LN S t x * deriv (LB S t) x) * Real.exp (LB S t x) / Lr S t x * LU S t x - 3 * LN S t x * (LQ S t x / Real.exp (LB S t x) ^ 3) * LZ S t x)
    rw [eN, eB, m.r, eN', eB', eU, eQ, m.Z]
  have R9 : ∀ x, D 0 (uf S') (pt t x) = D 0 (uf S) (pt t x) := fun x => by
    have a : D 1 (zz S') (pt t x) = D 1 (zz S) (pt t x) := (d_x ((z_c1 M' (e := pt t x) ht oJ hA hK).differentiableAt (by simp))).unique
      ((d_x ((z_c1 M (e := pt t x) ht oJ hA hK).differentiableAt (by simp))).congr_of_eventuallyEq (.of_forall ez))
    rw [show pt t x = pt (⟨t, ht⟩ : J) x from rfl, uf_fam oJ hA hK M' F' ⟨t, ht⟩ x, uf_fam oJ hA hK M F ⟨t, ht⟩ x]
    show Gm _ _ x * D 1 (zz S') (pt t x) + _ = Gm _ _ x * D 1 (zz S) (pt t x) + _
    rw [a]
    show LN S' t x / (Real.exp (LB S' t x) ^ 3 * Lr S' t x) * _ + ((deriv (LN S' t) x - 3 * LN S' t x * deriv (LB S' t) x) / (Real.exp (LB S' t x) ^ 3 * Lr S' t x) * LZ S' t x - 3 * LN S' t x * (LQ S' t x / Real.exp (LB S' t x) ^ 3) * LU S' t x)
      = LN S t x / (Real.exp (LB S t x) ^ 3 * Lr S t x) * _ + ((deriv (LN S t) x - 3 * LN S t x * deriv (LB S t) x) / (Real.exp (LB S t x) ^ 3 * Lr S t x) * LZ S t x - 3 * LN S t x * (LQ S t x / Real.exp (LB S t x) ^ 3) * LU S t x)
    rw [eN, eB, m.r, eN', eB', eU, eQ, m.Z]
  -- so near t the moving data differ by less than any share of the time gone by
  have w1 : ∀ {T : Story k}, Motion w K J A T → ∀ j e, e 0 ∈ J → ContDiffAt ℝ 1 (ww T j) e := fun {T} N j e he =>
    (mom_c1 N he j 0).div (at_spot N he j le_rfl fun _ h => r_c1 N h) (r_pos N (e := spot (T.F.v j) e) he).ne'
  have wv : ∀ {T : Story k}, Sheets K J T → ∀ j q, (fun s => Lw T j s q) =ᶠ[𝓝 t] fun s => ww T j (pt s q) := fun {T} G j q => by
    filter_upwards [oJ.mem_nhds ht] with s hs using LCC18.NearF.w_is G hs j q
  have slowly : ∀ ε : ℝ, 0 < ε → ∀ᶠ s in 𝓝 t, ∀ n : Ax K, |mq A S S' n s| ≤ ε * |s - t| := fun ε hε => by
    obtain ⟨Bb, b0, hBb⟩ := bdd_ev (t := t) (f := fun z => bb S' z ^ 2) hA (fun e he => (b_c1 M' (by rwa [he])).continuousAt.pow 2) ((g_b M').map fun b => b ^ 2)
    have a1 := slow (f := rr S) (f' := rr S') (P := fun _ => True) oJ ht hA (fun _ h => r_c1 M h) (fun _ h => r_c1 M' h) (g_r M) (g_r M') (fun x _ => m.r x) (r := fun x => Rr (G w J S) (Gq J S) ⟨t, ht⟩ x)
      (fun x _ => r_is oJ hA hK M F ⟨t, ht⟩ x) (fun x _ => (r_is oJ hA hK M' F' ⟨t, ht⟩ x).congr_deriv (R1 x)) ε hε
    have a2 := slow (f := wave S) (f' := wave S') (P := fun _ => True) oJ ht hA (fun _ h => (log_c2 oJ M h).2.of_le (by norm_num)) (fun _ h => (log_c2 oJ M' h).2.of_le (by norm_num)) (g_wave M) (g_wave M') (fun x _ => m.z x)
      (r := fun x => Rz (G w J S) (Gz J S) ⟨t, ht⟩ x) (fun x _ => z_is oJ hA hK M F ⟨t, ht⟩ x) (fun x _ => (z_is oJ hA hK M' F' ⟨t, ht⟩ x).congr_deriv (R2 x)) ε hε
    have a3 := eventually_all.2 fun j => slow (f := fun e => S.F.v j e 0) (f' := fun e => S'.F.v j e 0) (P := fun q => Km K j q ≠ 0) oJ ht hA (fun _ h => M.v1 h j 0) (fun _ h => M'.v1 h j 0) (g_v M j) (g_v M' j)
      (fun q h => by have := m.X j q h; unfold LX at this; linarith) (r := fun q => RX (G w J S) ⟨t, ht⟩ j q)
      (fun q _ => by simpa [LX] using (X_is oJ hA hK M F ⟨t, ht⟩ j q).sub_const q) (fun q h => by simpa [LX] using ((X_is oJ hA hK M' F' ⟨t, ht⟩ j q).congr_deriv (R3 j q h)).sub_const q) ε hε
    have a4 := eventually_all.2 fun j => slow (f := ww S j) (f' := ww S' j) (P := fun q => Km K j q ≠ 0) oJ ht hA (w1 M j) (w1 M' j) (g_w M j) (g_w M' j)
      (fun q h => by rw [← LCC18.NearF.w_is F ht j q, ← LCC18.NearF.w_is F' ht j q]; exact m.w j q h) (r := fun q => Rw w.c (Km K) (Kh K) (G w J S) (Gq J S) ⟨t, ht⟩ j q)
      (fun q h => (LCC19.Later.w_is oJ hA hK M F ⟨t, ht⟩ j q h).congr_of_eventuallyEq (wv F j q).symm) (fun q h => ((LCC19.Later.w_is oJ hA hK M' F' ⟨t, ht⟩ j q h).congr_deriv (R4 j q h)).congr_of_eventuallyEq (wv F' j q).symm) ε hε
    have a5 := slow_num (f := Lk S) (f' := Lk S') m.k (k_is oJ hA hK M F ⟨t, ht⟩) ((k_is oJ hA hK M' F' ⟨t, ht⟩).congr_deriv R5) ε hε
    have a6 := slow_num (f := LV S A) (f' := LV S' A) m.V (V_is (w := w) oJ hA hK M F ⟨t, ht⟩) ((V_is (w := w) oJ hA hK M' F' ⟨t, ht⟩).congr_deriv R6) ε hε
    have a7 := slow_num (f := fun s => Rd A (LQ S s)) (f' := fun s => Rd A (LQ S' s)) m.Q (Q_is oJ hA hK M F ⟨t, ht⟩) ((Q_is oJ hA hK M' F' ⟨t, ht⟩).congr_deriv R7) ε hε
    have a8 := slow (f := zz S) (f' := zz S') (P := fun _ => True) oJ ht hA (fun _ h => z_c1 M h oJ hA hK) (fun _ h => z_c1 M' h oJ hA hK) (g_z M) (g_z M') (fun x _ => ez x) (r := fun x => D 0 (zz S) (pt t x))
      (fun x _ => d_t ((z_c1 M (e := pt t x) ht oJ hA hK).differentiableAt (by simp))) (fun x _ => (d_t ((z_c1 M' (e := pt t x) ht oJ hA hK).differentiableAt (by simp))).congr_deriv (R8 x)) (ε / 2) (half_pos hε)
    have a9 := slow (f := uf S) (f' := uf S') (P := fun _ => True) oJ ht hA (fun _ h => u_c1 M h oJ) (fun _ h => u_c1 M' h oJ) (g_u M) (g_u M') (fun x _ => eu x) (r := fun x => D 0 (uf S) (pt t x))
      (fun x _ => d_t ((u_c1 M (e := pt t x) ht oJ).differentiableAt (by simp))) (fun x _ => (d_t ((u_c1 M' (e := pt t x) ht oJ).differentiableAt (by simp))).congr_deriv (R9 x)) (ε / 2 / (Bb + 1)) (by positivity)
    filter_upwards [a1, a2, a3, a4, a5, a6, a7, a8, a9, hBb, oJ.mem_nhds ht] with s a1 a2 a3 a4 a5 a6 a7 a8 a9 hb hs n
    rcases n with n | ⟨c, x⟩
    · refine (mv_all (P := fun y => |y| ≤ ε * |s - t|)).2 ⟨fun x => a1 x trivial, fun x => a2 x trivial, fun p => ?_, fun p => ?_, a5, a6, a7⟩ n
      · have := a3 p.1.1 p.1.2 p.2; unfold LX; rwa [add_sub_add_left_eq_sub]
      · have := a4 p.1.1 p.1.2 p.2; rw [LCC18.NearF.w_is F hs, LCC18.NearF.w_is F' hs]; exact this
    · have z1 := a8 x trivial; have z2 := a9 x trivial; have z3 := hb x
      have s1 : |LCC18.Later.sg c| = 1 := by cases c <;> simp [LCC18.Later.sg]
      have z4 : |bb S' (pt s x) ^ 2 * (uf S' (pt s x) - uf S (pt s x))| ≤ ε / 2 * |s - t| := by
        rw [abs_mul]
        refine (mul_le_mul z3 z2 (abs_nonneg _) b0).trans ?_
        have q : Bb / (Bb + 1) ≤ 1 := (div_le_one (by positivity)).2 (by linarith)
        have r : 0 ≤ ε / 2 * |s - t| := by positivity
        calc Bb * (ε / 2 / (Bb + 1) * |s - t|) = Bb / (Bb + 1) * (ε / 2 * |s - t|) := by ring
          _ ≤ 1 * (ε / 2 * |s - t|) := mul_le_mul_of_nonneg_right q r
          _ = _ := one_mul _
      show |(zz S' (pt s x) - zz S (pt s x)) + LCC18.Later.sg c * (bb S' (pt s x) ^ 2 * (uf S' (pt s x) - uf S (pt s x)))| ≤ _
      refine (abs_add_le _ _).trans ?_
      rw [abs_mul, s1, one_mul]; linarith
  -- lengths are at most a fixed number of times as far apart
  obtain ⟨⟨C, C0, hC'⟩, _⟩ := H.1
  intro x
  have db : ∀ {T : Story k}, Motion w K J A T → HasDerivAt (fun s => LB T s x) (D 0 (lb T) (pt t x)) t := fun N => d_t (f := lb _) ((lb_c1 N (e := pt t x) ht).differentiableAt (by simp))
  rw [(db M).deriv, (db M').deriv]
  refine slope_same (db M) (db M') (eB x) fun ε hε => ?_
  filter_upwards [slowly (ε / (C + 1)) (by positivity), eventually_comap.1 hC', oJ.mem_nhds ht] with s h1 h2 hs
  have es : |e ⟨s, hs⟩| ≤ ε / (C + 1) * |s - t| := by rw [abs_of_nonneg (e0 _)]; exact ciSup_le h1
  refine (h2 ⟨s, hs⟩ rfl x).trans ((mul_le_mul_of_nonneg_left es C0).trans ?_)
  have q : C / (C + 1) ≤ 1 := (div_le_one (by positivity)).2 (by linarith)
  calc C * (ε / (C + 1) * |s - t|) = C / (C + 1) * (ε * |s - t|) := by ring
    _ ≤ 1 * (ε * |s - t|) := mul_le_mul_of_nonneg_right q (by positivity)
    _ = _ := one_mul _
end LCC19
