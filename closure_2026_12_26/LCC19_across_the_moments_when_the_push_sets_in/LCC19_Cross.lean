import LCC19_ShutMov
/-! ACROSS A MOMENT OF Z. Two worlds of flat sheets that pass this moment and are in one state at times as near to it as one likes are in one state at all times near it, before and after. The action is not asked to be stationary at the moment itself; the shape's rate of change and the usual bending may jump there. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC1 LCC3 LCC13
open LCC2 hiding Still
open LCC15 (pt Rd Rd_congr Tst Bd Lo Od On Tw Bit nearJ Km Kc Kh Within LX LN LY Lk stuff_flat Carried Look go_round)
open LCC15.Rate (d_t d_x)
open LCC15.NearF (joint)
open LCC15.Later (top top0 le_top top_to)
open LCC18 (Sheets Lb Lr LB LP Lw LV LQ LZ LU Lz side wave Mov tell od_eff)
open LCC18.Rate (bb)
open LCC18.NearF (rr lb uf pp qq zz)
open LCC18.Later (Ax Ix mv mq mr sg G Gq Gz Cl mv_all two_of settle dZ dU Al Zl Gm Ul)
namespace Shut
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z : Set ℝ} {A B z : ℝ} {S S' : Story k}
set_option maxHeartbeats 1000000 in
/-- ONE STATE AGAIN AND AGAIN NEAR A MOMENT OF Z, ONE STATE ALL AROUND IT -/
theorem Flat.cross (H : Flat w K J Z A S) (H' : Flat w K J Z A S') (hz : z ∈ J ∩ Z) (hC : Carried K B) (hthr : ContDiffAt ℝ 2 w.thr (S.F.mu (pt z 0))) (fr : ∃ᶠ s in 𝓝[≠] z, Look K s S S')
    (pc : ∀ s ∈ J \ Z, Pace A s S S') (W : ∀ s ∈ J \ Z, Within w K A s S) (I : Inside w K A z S) : ∀ᶠ s in 𝓝[≠] z, Look K s S S' := by
  have f1 := H.mov_again H' hz hC fr pc W
  have u := H.mq_small H' hz f1
  have hA := H.hA
  have : Nonempty (Ax K) := ⟨.inl (.inl 0)⟩
  have uF := fill0_u (g := mq (K := K) A S S') u
  -- the largest difference of the moving data
  let e : ↥(J \ Z) → ℝ := fun i => top (mq (K := K) A S S') i
  have nz : ∀ i : ↥(J \ Z), (i : ℝ) ≠ z := fun i q => i.2.2 (by rw [q]; exact hz.2)
  have e0 : ∀ i, 0 ≤ e i := fun i => top0 _ _
  have et : Tendsto e (nearJ (J \ Z) z) (𝓝 0) := ((top_to uF).comp tendsto_comap).congr fun i => top_fill (nz i)
  have e1 : On (nearJ (J \ Z) z) (fun _ => 1) e := .one et (.self e)
  have le : ∀ᶠ i : ↥(J \ Z) in nearJ (J \ Z) z, ∀ n : Ax K, |mq A S S' n i| ≤ 1 * |e i| := by
    have a : ∀ᶠ i : ↥(J \ Z) in nearJ (J \ Z) z, ∀ n : Ax K, |fill0 (mq (K := K) A S S') z n i| ≤ top (fill0 (mq (K := K) A S S') z) i := tendsto_comap.eventually (le_top uF)
    filter_upwards [a] with i h n
    have := h n; rw [fill0_ne (nz i), top_fill (nz i)] at this
    rw [one_mul, abs_of_nonneg (e0 i)]; exact this
  have le' := le.mono fun (i : ↥(J \ Z)) h => (mv_all (P := fun y => |y| ≤ 1 * |e i|)).1 fun n => h (.inl n)
  have hr : Od (nearJ (J \ Z) z) e fun i x => (LCC18.ofJ w (J \ Z) S').r i x - (LCC18.ofJ w (J \ Z) S).r i x := ⟨1, zero_le_one, le'.mono fun i h => h.1⟩
  have hX : Od (nearJ (J \ Z) z) e fun i (p : Bit (Km K)) => (LCC18.ofJ w (J \ Z) S').X i p.1.1 p.1.2 - (LCC18.ofJ w (J \ Z) S).X i p.1.1 p.1.2 := ⟨1, zero_le_one, le'.mono fun i h => h.2.2.1⟩
  have hw : Od (nearJ (J \ Z) z) e fun i (p : Bit (Km K)) => (LCC18.ofJ w (J \ Z) S').w i p.1.1 p.1.2 - (LCC18.ofJ w (J \ Z) S).w i p.1.1 p.1.2 := ⟨1, zero_le_one, le'.mono fun i h => h.2.2.2.1⟩
  have hk : On (nearJ (J \ Z) z) e fun i => Lk S' i - Lk S i := ⟨1, zero_le_one, le'.mono fun i h => h.2.2.2.2.1⟩
  have hV : On (nearJ (J \ Z) z) e fun i => LV S' A i - LV S A i := ⟨1, zero_le_one, le'.mono fun i h => h.2.2.2.2.2.1⟩
  have hI : On (nearJ (J \ Z) z) e fun i => Rd A (LQ S' i) - Rd A (LQ S i) := ⟨1, zero_le_one, le'.mono fun i h => h.2.2.2.2.2.2⟩
  -- the beat, and the slope of psi
  have hZ : Od (nearJ (J \ Z) z) e fun i x => LZ S' i x - LZ S i x := ⟨1, zero_le_one, le.mono fun i h x => (two_of h x).1⟩
  have hU : Od (nearJ (J \ Z) z) e fun i x => (LCC18.ofJ w (J \ Z) S').U i x - (LCC18.ofJ w (J \ Z) S).U i x := by
    have a : Od (nearJ (J \ Z) z) e fun i x => (LCC18.ofJ w (J \ Z) S').b i x ^ 2 * (uf S' (pt i x) - uf S (pt i x)) := ⟨1, zero_le_one, le.mono fun i h x => by
      have := (two_of h x).2; show |(LCC18.ofJ w (J \ Z) S').b i x ^ 2 * (uf S' (pt i x) - uf S (pt i x))| ≤ _; rw [H'.b_eq]; exact this⟩
    refine (Od.bd_mul ((H'.lb' hz).pow 2).inv a).congr fun i x => ?_
    have := (LCC18.Fm.b0 (LCC18.ofJ w (J \ Z) S') i x).ne'
    rw [show (LCC18.ofJ w (J \ Z) S').U i x = uf S' (pt i x) from Later.U_is H.U hA H.hK H'.M H'.F' i x, show (LCC18.ofJ w (J \ Z) S).U i x = uf S (pt i x) from Later.U_is H.U hA H.hK H.M H.F' i x]
    field_simp
  have tz : Tw (nearJ (J \ Z) z) e (Gz (J \ Z) S') (Gz (J \ Z) S) := .of (H.bzz hz) hZ e1
  have hg : Od (nearJ (J \ Z) z) e fun i x => LZ S' i x * deriv (Lz S' i) x - LZ S i x * deriv (Lz S i) x := by
    have a := (tz.mul ((Tw.of (H.bU (w := w) hz) hU e1).mul (Tw.of (H.br (w := w) hz) hr e1))).d
    refine a.congr fun i x => ?_
    have c : ∀ {T : Story k}, Motion w K (J \ Z) A T → LU T i x * Lr T i x = deriv (Lz T i) x := fun N => by unfold LCC18.LU; exact div_mul_cancel₀ _ (Lr_pos N i.2 x).ne'
    show LZ S' i x * (LU S' i x * Lr S' i x) - LZ S i x * (LU S i x * Lr S i x) = _
    rw [c H.M, c H'.M]
  -- so the uneven growth is near too
  have st := stuff_flat H.hK
  have sl := fun i : ↥(J \ Z) => slc H.U hA H.hK H.M H.F' i.2
  have sl' := fun i : ↥(J \ Z) => slc H.U hA H.hK H'.M H'.F' i.2
  have hQ : Od (nearJ (J \ Z) z) e fun i x => LQ S' i x - LQ S i x := tell (c := 4 * Real.pi * w.c.G) hA (m := Km K) (X1 := fun (i : ↥(J \ Z)) j => LX S j i) (X2 := fun (i : ↥(J \ Z)) j => LX S' j i) (w1 := fun (i : ↥(J \ Z)) j => Lw S j i) (w2 := fun (i : ↥(J \ Z)) j => Lw S' j i)
    (g1 := fun (i : ↥(J \ Z)) x => LZ S i x * deriv (Lz S i) x) (g2 := fun (i : ↥(J \ Z)) x => LZ S' i x * deriv (Lz S' i) x) (fun j => (st j).2.2.1) (fun j => (st j).1)
    (fun i j => ((sl i).X j).1) (fun i j => ((sl' i).X j).1) (fun i j => ((sl i).w j).1) (fun i j => ((sl' i).w j).1) (fun i => (sl i).Q.1) (fun i => (sl' i).Q.1) (fun i => (sl i).Q.2) (fun i => (sl' i).Q.2) (fun i => (sl i).Z.1.mul (sl i).z.c) (fun i => (sl' i).Z.1.mul (sl' i).z.c)
    (fun i φ φ' T => flat_drift H.U hA H.hK H.M H.F' i.2 T) (fun i φ φ' T => flat_drift H.U hA H.hK H'.M H'.F' i.2 T) ((H.bw (w := w) hz).at fun _ (p : Bit (Km K)) => p.1) hX hw hg (H.dens (w := w) hz) hI
  have tq : Tw (nearJ (J \ Z) z) e (Gq (J \ Z) S') (Gq (J \ Z) S) := .of (H.bqq hz) hQ e1
  -- two families
  obtain ⟨o, Du⟩ := H.duo H' hz hC (hthr.of_le (by norm_num)) fr pc W I e0 et hr hX hw hk hV (od_eff hQ hZ) hU
  have Hc := Du.close
  obtain ⟨C, C0, r⟩ := H.mr_off H' hz f1 hthr Du Hc hk hV tq tz
  obtain ⟨C1, q1, h1⟩ := dZ Du Hc tq tz (H.bd H.s_uf.s hz)
  obtain ⟨C2, q2, h2⟩ := dU Du Hc tq tz (H.bd H.s_zz.s hz)
  obtain ⟨B4, q4, h4⟩ := H'.k4_bdd hz
  obtain ⟨B5, q5, h5⟩ := H'.f_k5.bdd H.oJ H.ap hA hz.1
  obtain ⟨δ, δ0, nr⟩ := Metric.eventually_nhds_iff.1 (eventually_nhdsWithin_iff.1 ((near_off H.oJ H.ap hz.1).and ((back H.oJ H.ap hz.1 r).and ((back H.oJ H.ap hz.1 h1).and ((back H.oJ H.ap hz.1 h2).and (h4.and h5))))))
  -- so they stay zero for a while
  classical
  have zF := settle (f := fill0 (mq (K := K) A S S') z) (t := z) uF ⟨C + C1 + C2 + (B4 + B5), by positivity, δ, δ0, fun n => by
    rcases n with n | ⟨b, x⟩
    · refine (step_off (g := mq (K := K) A S S') (m := .inl n) (f' := fun s => if h : s ∈ J \ Z then mr w (J \ Z) A S S' n ⟨s, h⟩ else 0) C0 ?_ (fun s sn hs => ?_) fun s sn hs => ?_).wider (by linarith) le_rfl
      · refine Metric.tendsto_nhds.2 fun ε hε => (u (ε / 2) (half_pos hε)).mono fun s h => ?_
        rw [Real.dist_eq, sub_zero]; exact (h (.inl n)).trans_lt (half_lt_self hε)
      · have sJ := (nr hs sn).1
        simp only [sJ, dite_true]; exact Later.mv_d H.U hA H.hK H.M H'.M H.F' H'.F' n ⟨s, sJ⟩
      · have sJ := (nr hs sn).1
        simp only [sJ, dite_true]
        obtain ⟨sJ', a⟩ := (nr hs sn).2.1
        exact (a n).trans_eq (by rw [abs_of_nonneg (e0 _)])
    · intro s1 y hs1 hy
      by_cases n1 : s1 = z
      · rw [n1, fill0_at]; simp
      rw [fill0_ne n1]
      have y0 : 0 ≤ y := (abs_nonneg _).trans (hy z (by simp) (.inr (b, x)))
      have hy' : ∀ s, s ≠ z → |s - z| ≤ |s1 - z| → ∀ n, |mq (K := K) A S S' n s| ≤ y := fun s sn hs n => by have := hy s hs n; rwa [fill0_ne sn] at this
      have ey : ∀ s, s ≠ z → |s - z| ≤ |s1 - z| → ∀ sJ : s ∈ J \ Z, |e ⟨s, sJ⟩| ≤ y := fun s sn hs sJ => by rw [abs_of_nonneg (e0 _)]; exact ciSup_le (hy' s sn hs)
      have near : ∀ s, s ≠ z → |s - z| ≤ |s1 - z| → s ∈ J \ Z := fun s sn hs => (nr (hs.trans_lt hs1) sn).1
      have M := H.M; have M' := H'.M; have oU := H.U; have hK := H.hK; have F := H.F'; have F' := H'.F'
      have key := run_off (P := fun s x => zz S' (pt s x) - zz S (pt s x)) (V := fun s x => uf S' (pt s x) - uf S (pt s x)) (β := fun s x => bb S' (pt s x) ^ 2)
        (Pt := fun s x => D 0 (zz S') (pt s x) - D 0 (zz S) (pt s x)) (Vt := fun s x => D 0 (uf S') (pt s x) - D 0 (uf S) (pt s x)) (Px := fun s x => D 1 (zz S') (pt s x) - D 1 (zz S) (pt s x)) (Vx := fun s x => D 1 (uf S') (pt s x) - D 1 (uf S) (pt s x))
        (βt := fun s x => D 0 (fun z => bb S' z ^ 2) (pt s x)) (βx := fun s x => D 1 (fun z => bb S' z ^ 2) (pt s x)) (c := fun s x => S'.N (pt s x) / (rr S' (pt s x) * bb S' (pt s x))) (A := A) (t := z) (s1 := s1)
        (G1 := C1 * y) (G2 := C2 * y) (G3 := (B4 + B5) * y) hA n1 (sg b) (by cases b <;> simp [LCC18.Later.sg])
        (fun s sn hs x => joint ((NearF.z_c1 M' (near s sn hs) oU hA hK).continuousAt.sub (NearF.z_c1 M (near s sn hs) oU hA hK).continuousAt)) (fun s sn hs x => joint ((NearF.u_c1 M' (near s sn hs) oU).continuousAt.sub (NearF.u_c1 M (near s sn hs) oU).continuousAt)) (fun s sn hs x => joint ((NearF.b_c1 M' (near s sn hs)).continuousAt.pow 2))
        (fun s sn hs x => by simp only [go_round (NearF.g_z M') s x, go_round (NearF.g_z M) s x]) (fun s sn hs x => by simp only [go_round (NearF.g_u M') s x, go_round (NearF.g_u M) s x]) (fun s sn hs => go_round (Still.g_b2 M') s)
        (fun s sn hs x => (d_t ((NearF.z_c1 M' (near s sn hs) oU hA hK).differentiableAt (by simp))).sub (d_t ((NearF.z_c1 M (near s sn hs) oU hA hK).differentiableAt (by simp))))
        (fun s sn hs x => (d_t ((NearF.u_c1 M' (near s sn hs) oU).differentiableAt (by simp))).sub (d_t ((NearF.u_c1 M (near s sn hs) oU).differentiableAt (by simp))))
        (fun s sn hs x => d_t (f := fun z => bb S' z ^ 2) ((Still.b2_c1 M' (near s sn hs)).differentiableAt (by simp)))
        (fun s sn hs x => (d_x ((NearF.z_c1 M' (near s sn hs) oU hA hK).differentiableAt (by simp))).sub (d_x ((NearF.z_c1 M (near s sn hs) oU hA hK).differentiableAt (by simp))))
        (fun s sn hs x => (d_x ((NearF.u_c1 M' (near s sn hs) oU).differentiableAt (by simp))).sub (d_x ((NearF.u_c1 M (near s sn hs) oU).differentiableAt (by simp))))
        (fun s sn hs x => d_x (f := fun z => bb S' z ^ 2) ((Still.b2_c1 M' (near s sn hs)).differentiableAt (by simp)))
        (fun s sn hs x => by
          obtain ⟨sJ, -, ⟨_, h1⟩, ⟨_, h2⟩, h4, h5⟩ := nr (hs.trans_lt hs1) sn
          have a := (h1 x).trans (mul_le_mul_of_nonneg_left (ey s sn hs sJ) q1)
          have r0 := H'.r0 (pt s x) sJ.1; have b0' := H'.b0 (pt s x) sJ.1
          have al : Al (G w (J \ Z) S') ⟨s, sJ⟩ x = S'.N (pt s x) / (rr S' (pt s x) * bb S' (pt s x)) * bb S' (pt s x) ^ 2 := by
            unfold LCC18.Later.Al; rw [show (G w (J \ Z) S').b ⟨s, sJ⟩ x = bb S' (pt s x) from H'.b_eq ⟨s, sJ⟩ x]; show S'.N (pt s x) * bb S' (pt s x) / rr S' (pt s x) = _; field_simp
          refine le_of_eq_of_le (congrArg _ ?_) a
          rw [Later.zz_fam oU hA hK M' F' ⟨s, sJ⟩ x, Later.zz_fam oU hA hK M F ⟨s, sJ⟩ x, ← al]
          show _ = (Al (G w (J \ Z) S') ⟨s, sJ⟩ x - Al (G w (J \ Z) S) ⟨s, sJ⟩ x) * D 1 (uf S) (pt s x) + (Zl (G w (J \ Z) S') (Gq (J \ Z) S') (Gz (J \ Z) S') ⟨s, sJ⟩ x - Zl (G w (J \ Z) S) (Gq (J \ Z) S) (Gz (J \ Z) S) ⟨s, sJ⟩ x)
          ring)
        (fun s sn hs x => by
          obtain ⟨sJ, -, ⟨_, h1⟩, ⟨_, h2⟩, h4, h5⟩ := nr (hs.trans_lt hs1) sn
          have a := (h2 x).trans (mul_le_mul_of_nonneg_left (ey s sn hs sJ) q2)
          have r0 := H'.r0 (pt s x) sJ.1; have b0' := H'.b0 (pt s x) sJ.1
          have bi : (G w (J \ Z) S').b ⟨s, sJ⟩ x = bb S' (pt s x) := H'.b_eq ⟨s, sJ⟩ x
          have gm : S'.N (pt s x) / (rr S' (pt s x) * bb S' (pt s x)) = bb S' (pt s x) ^ 2 * Gm (G w (J \ Z) S') ⟨s, sJ⟩ x := by
            unfold LCC18.Later.Gm; rw [bi]; show _ = bb S' (pt s x) ^ 2 * (S'.N (pt s x) / (bb S' (pt s x) ^ 3 * rr S' (pt s x))); field_simp
          refine le_of_eq_of_le (congrArg _ ?_) a
          rw [Later.uf_fam oU hA hK M' F' ⟨s, sJ⟩ x, Later.uf_fam oU hA hK M F ⟨s, sJ⟩ x, gm]
          show _ = (G w (J \ Z) S').b ⟨s, sJ⟩ x ^ 2 * ((Gm (G w (J \ Z) S') ⟨s, sJ⟩ x - Gm (G w (J \ Z) S) ⟨s, sJ⟩ x) * D 1 (zz S) (pt s x) + (Ul (G w (J \ Z) S') (Gq (J \ Z) S') (Gz (J \ Z) S') ⟨s, sJ⟩ x - Ul (G w (J \ Z) S) (Gq (J \ Z) S) (Gz (J \ Z) S) ⟨s, sJ⟩ x))
          rw [bi]; ring)
        (fun s sn hs x => by
          obtain ⟨sJ, -, ⟨_, h1⟩, ⟨_, h2⟩, h4, h5⟩ := nr (hs.trans_lt hs1) sn
          have b0' := H'.b0 (pt s x) sJ.1
          have v := (two_of (hy' s sn hs) x).2
          have pr : ∀ {a B : ℝ}, |a| ≤ B → |a * (bb S' (pt s x) ^ 2 * (uf S' (pt s x) - uf S (pt s x)))| ≤ B * y := fun {a B} h => by rw [abs_mul]; exact mul_le_mul h v (abs_nonneg _) ((abs_nonneg _).trans h)
          have e1 : D 0 (fun z => bb S' z ^ 2) (pt s x) * (uf S' (pt s x) - uf S (pt s x)) = LCC18.Still.k4 S' (pt s x) * (bb S' (pt s x) ^ 2 * (uf S' (pt s x) - uf S (pt s x))) := by unfold LCC18.Still.k4; field_simp
          have e2 : S'.N (pt s x) / (rr S' (pt s x) * bb S' (pt s x)) * D 1 (fun z => bb S' z ^ 2) (pt s x) * (uf S' (pt s x) - uf S (pt s x)) = LCC18.Still.k5 S' (pt s x) * (bb S' (pt s x) ^ 2 * (uf S' (pt s x) - uf S (pt s x))) := by unfold LCC18.Still.k5; field_simp
          rw [e1, e2]; have := pr (h4 x); have := pr (h5 x); linarith)
        (fun ε hε => (u ε hε).mono fun s h x => h (.inr (b, x))) x
      refine key.trans ?_
      have : 0 ≤ C * y * |s1 - z| := by positivity
      linarith [show (C + C1 + C2 + (B4 + B5)) * y * |s1 - z| = C * y * |s1 - z| + (C1 * y + C2 * y + (B4 + B5) * y) * |s1 - z| by ring]⟩
  -- and with them all the rest
  have zM : ∀ᶠ s in 𝓝[≠] z, ∀ n, mq (K := K) A S S' n s = 0 := eventually_nhdsWithin_iff.2 (zF.mono fun s h sn n => by have := h n; rwa [fill0_ne sn] at this)
  obtain ⟨⟨C5, _, h5'⟩, _⟩ := Hc.1
  obtain ⟨⟨C6, _, h6'⟩, _⟩ := Hc.2.1
  obtain ⟨C7, _, h7'⟩ := hQ
  have ez : ∀ {s : ℝ} (hs : s ∈ J \ Z), (∀ n, mq (K := K) A S S' n s = 0) → e ⟨s, hs⟩ = 0 := fun hs h => le_antisymm (ciSup_le fun n => by rw [h n, abs_zero]) (e0 _)
  have allB : ∀ᶠ s in 𝓝[≠] z, ∀ x, LB S' s x = LB S s x := by
    filter_upwards [zM, back H.oJ H.ap hz.1 h5'] with s z0 h1 x
    obtain ⟨hs, h1⟩ := h1
    exact sub_eq_zero.1 (abs_nonpos_iff.1 (by have := h1 x; rwa [ez hs z0, abs_zero, mul_zero] at this))
  filter_upwards [zM, back H.oJ H.ap hz.1 h5', back H.oJ H.ap hz.1 h6', back H.oJ H.ap hz.1 h7', eventually_eventually_nhdsWithin.2 allB, self_mem_nhdsWithin] with s z0 h1 h2 h3 nB sn
  obtain ⟨hs, h1⟩ := h1; obtain ⟨_, h2⟩ := h2; obtain ⟨_, h3⟩ := h3
  rw [isOpen_compl_singleton.nhdsWithin_eq sn] at nB
  have zero : ∀ {C y : ℝ}, |y| ≤ C * |e ⟨s, hs⟩| → y = 0 := fun h => abs_nonpos_iff.1 (by rwa [ez hs z0, abs_zero, mul_zero] at h)
  obtain ⟨a, zz0, b, c, d, f, g⟩ := (mv_all (P := fun y => y = 0)).1 fun n => z0 (.inl n)
  have Z0 : ∀ x, LZ S' s x - LZ S s x = 0 := fun x => abs_nonpos_iff.1 (two_of (y := 0) (fun n => by rw [z0 n, abs_zero]) x).1
  have m' : Mov K A s S S' := ⟨fun x => sub_eq_zero.1 (a x), fun x => sub_eq_zero.1 (zz0 x), fun x => sub_eq_zero.1 (Z0 x), fun j q h => sub_eq_zero.1 (b ⟨(j, q), h⟩), fun j q h => sub_eq_zero.1 (c ⟨(j, q), h⟩), sub_eq_zero.1 d, sub_eq_zero.1 f, sub_eq_zero.1 g⟩
  exact (one_of_even H.U hA H.hK hC H.M H'.M H.F' H'.F' hs (pc s hs) (W s hs) m' (fun x => sub_eq_zero.1 (zero (h1 x))) (fun x => sub_eq_zero.1 (zero (h2 x))) (fun x => sub_eq_zero.1 (zero (h3 x))) fun x => Filter.EventuallyEq.deriv_eq (nB.mono fun _ h => h x)).look
end Shut
end LCC19
