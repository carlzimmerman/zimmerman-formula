import LCC18_Rate5
import LCC19_Statement
import LCC19_Grow
import LCC19_p18Rate3
import LCC19_p18Rate4
/-! For the wider class of motions: what LCC18_Rate5 proves of a motion, changed in 13 places where the wider class asks for it. How the unequal growth of the box, summed round it, changes in time: the wave adds its own share. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC18
open LCC15 hiding LB LB_der LP LQ Lb Lg Lr Lr_pos W_lane flat_W grow_one spot_pt
open LCC1 LCC2 LCC3
open LCC13
open LCC9 (Glued cube)
open LCC10 (Shape Real3 up)
open LCC15.Rate (pt_t pt_x d_t d_x Fl' stay aa sum_flat Rd_ddt go uu)
open LCC19.Rate
open LCC18.Rate hiding Gd_h11 Gd_wave LQ_ss LZ_zs QQ_dt a_t at_lane at_wave b0 b_c2 b_d b_t dN_none force gam_L grow_flat h_t kk_mb logb_t mb0_ss mb1_ss mb2_ss mb_fl mb_flat mom0 mt_flat own_sq q_tri r_d r_dt root_ab root_sqrt sq_a ss_c1 ss_fl tw_flat wave_t zs_fl
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J)
include oJ hA hK M F
/-- the twist for the change of the length across the sheets alone -/
lemma Rate.tw_flat {e : Event} (he : e 0 ∈ J) : S.tw (tri 1 0 0) e * (aa S e * bb S e / 2) = -((S.mb e 1 1 + S.mb e 2 2) / 2 * bb S e ^ 3) := by
  have a := (a0 M he).ne'; have b := (b0 M he).ne'
  have u : ∀ i j, up (S.q e) (tri 1 0 0) i j = if i = 0 ∧ j = 0 then 1 / aa S e ^ 2 else 0 := fun i j => by
    rw [q_tri M F he, a_sq M he]; unfold up; rw [Fin.sum_univ_three]
    fin_cases i <;> fin_cases j <;> simp [tri]
  unfold Story.tw; simp only [u, Fin.sum_univ_three, grow_flat oJ M F he, root_ab M F he]; simp; field_simp; ring
lemma Rate.ss_c1 {e : Event} (he : e 0 ∈ J) : ContDiffAt ℝ 1 (ss S) e := ((mb_c1 M he oJ hA hK 0 0).sub (((mb_c1 M he oJ hA hK 1 1).add (mb_c1 M he oJ hA hK 2 2)).div_const 2)).div_const 3
lemma Rate.QQ_dt {e : Event} (he : e 0 ∈ J) : D 0 (QQ S) e = D 0 (S.tw (tri 1 0 0)) e * (aa S e * bb S e / 2) + D 0 S.grow e * bb S e ^ 3 / 3 + S.N e * bb S e ^ 3 * ((S.mb e 1 1 + S.mb e 2 2) / 2) ^ 2 + bb S e ^ 3 * S.sig e * S.mb e 0 0 := by
  have a := (a0 M he).ne'; have b := (b0 M he).ne'
  have lq := D_line ((((ss_c1 oJ hA hK M F he).mul (((b_c2 M he).of_le (by norm_num)).pow 3))).differentiableAt (by simp)) 0
  have la := D_line (a_d M he) 0; have lb := D_line (b_d M he) 0
  have lt := D_line ((tw_c1 M (tri 1 0 0) he oJ hA hK).differentiableAt (by simp)) 0
  have lg := D_line ((grow_c1 M he oJ hA hK).differentiableAt (by simp)) 0
  have l := ((lg.fun_mul (lb.fun_pow 3)).div_const 3).fun_add (lt.fun_mul ((la.fun_mul lb).div_const 2))
  have u := lq.unique (l.congr_of_eventuallyEq ((stay oJ he 0).mono fun r hr => by
    show ss S _ * bb S _ ^ 3 = _
    beta_reduce; rw [tw_flat oJ hA hK M F hr]; have := grow_flat oJ M F hr; rw [this]; unfold ss; ring))
  refine Eq.trans u ?_
  simp only [zero_smul, add_zero]
  have T := tw_flat oJ hA hK M F he
  rw [a_t oJ M F he, b_t oJ M F he]
  have g := grow_flat oJ M F he
  rw [g]
  push_cast
  linear_combination (S.N e * S.mb e 0 0 + S.N e * (S.mb e 1 1 + S.mb e 2 2) / 2 + 2 * S.sig e) * T
include ht
/-- the flat world's names at an event of the slice -/
lemma Rate.at_lane {e : Event} (he : e 0 = t) : aa S e = La S t (e 1) ∧ bb S e = Lb S t (e 1) ∧ S.N e = LN S t (e 1) ∧ S.Y e = LY S t (e 1) ∧ ss S e * Lb S t (e 1) ^ 3 = LQ S t (e 1)
    ∧ D 1 S.N e = deriv (LN S t) (e 1) ∧ S.W w e = Ws w.c (w.thr (S.F.mu (pt t 0))) (LP S t (e 1) / Lb S t (e 1) ^ 2) := by
  have he' : e 0 ∈ J := by rwa [he]
  have l : lane e = pt t (e 1) := by rw [lane_pt, he]
  have hz : (pt t (e 1)) 0 ∈ J := ht
  have b := (b0 M hz).ne'
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · rw [a_fl F e he', l]; rfl
  · rw [b_fl F e he', l]; rfl
  · rw [F.clock e he', l]; rfl
  · rw [y_fl F e he', l]; rfl
  · rw [ss_fl oJ M F e he', l]; exact ((div_eq_iff (pow_ne_zero 3 b)).1 (LQ_ss M t (e 1) ht)).symm
  · rw [(n_fl F).D1 oJ (fun _ h => (n1 M h).differentiableAt (by simp)) e he', l]; exact (d_x ((n1 M hz).differentiableAt (by simp))).deriv.symm
  · rw [W_lane oJ hA hK M F ht he, l, flat_W oJ hA hK M F ht]
/-- the same for the slopes of log b and of psi, and for the wave's beat -/
lemma Rate.at_wave {e : Event} (he : e 0 = t) : D 1 (fun z => Real.log (side S z)) e = deriv (LB S t) (e 1) ∧ D 1 (wave S) e = Lr S t (e 1) * LU S t (e 1) ∧ zs S e * Lb S t (e 1) ^ 3 = LZ S t (e 1) := by
  have he' : e 0 ∈ J := by rwa [he]
  have l : lane e = pt t (e 1) := by rw [lane_pt, he]
  have hz : (pt t (e 1)) 0 ∈ J := ht
  have b := (b0 M hz).ne'; have r := (Lr_pos M ht (e 1)).ne'
  have bf : Fl' J fun z => Real.log (side S z) := fun z hz => by show Real.log (side S z) = Real.log (side S (lane z)); unfold side; rw [← F.shape z hz]
  refine ⟨?_, ?_, ?_⟩
  · rw [bf.D1 oJ (fun _ h => (log_c2 oJ M h).1.differentiableAt (by simp)) e he', l]; exact (LB_der oJ M ht (e 1)).deriv.symm
  · rw [(z_fl F).D1 oJ (fun _ h => (log_c2 oJ M h).2.differentiableAt (by simp)) e he', l, ← (Lz_der oJ M ht (e 1)).deriv]; unfold LU; field_simp
  · rw [zs_fl oJ M F e he', l]; exact ((div_eq_iff (pow_ne_zero 3 b)).1 (LZ_zs M t (e 1) ht)).symm
/-- what the bits of matter say of that change -/
lemma Rate.mt_flat (j : Fin k) {e : Event} (he : e 0 = t) {ψ : Event → ℝ} (hψ : ∀ z, z 0 = t → ψ z = aa S z * bb S z / 2) :
    -(4 * (4 * Real.pi * w.c.G)) * Mt K S j (cH fun z i j => ψ z * tri 1 0 0 i j) e = 4 * Real.pi * w.c.G * (Km K j (e 1) * (LN S t (LX S j t (e 1)) / Lr S t (LX S j t (e 1))) * (Lg S j t (e 1) - 1 / Lg S j t (e 1))) := by
  have he' : e 0 ∈ J := by rwa [he]
  have l : lane e = pt t (e 1) := by rw [lane_pt, he]
  have hp : (pt t (e 1)) 0 ∈ J := ht
  have hz : (pt t (LX S j t (e 1))) 0 ∈ J := ht
  have hs : (spot (S.F.v j) e) 0 = t := he
  have ls : lane (spot (S.F.v j) e) = pt t (LX S j t (e 1)) := by
    rw [lane_pt, hs]; congr 1
    show e 1 + S.F.v j e 0 = e 1 + S.F.v j (pt t (e 1)) 0; rw [(F.places j e he').1, l]
  have a := a0 M hz; have b := b0 M hz; have n := M.N.2 _ hz
  have o := own_pos M he' j; have o' := own_pos M hp j
  have d := dash_none oJ F he' j
  have ea : aa S (spot (S.F.v j) e) = aa S (pt t (LX S j t (e 1))) := by rw [a_fl F (spot (S.F.v j) e) he', ls]
  have eb : bb S (spot (S.F.v j) e) = bb S (pt t (LX S j t (e 1))) := by rw [b_fl F (spot (S.F.v j) e) he', ls]
  have en : S.N (spot (S.F.v j) e) = S.N (pt t (LX S j t (e 1))) := by rw [F.clock (spot (S.F.v j) e) he', ls]
  have eu : uu S j e = uu S j (pt t (e 1)) := by
    have fl : Fl' J fun z => S.F.v j z 0 := fun z hz => by show S.F.v j z 0 = S.F.v j (lane z) 0; rw [(F.places j z hz).1]
    have := fl.D0 oJ (fun z hz => (M.v1 hz j 0).differentiableAt (by simp)) e he'
    rw [l] at this; exact this
  have o2 := own_sq oJ M F he' j; have o2' := own_sq oJ M F hp j
  rw [ea, en, eu] at o2; rw [spot_pt F ht] at o2'
  have eo : S.own j e = S.own j (pt t (e 1)) := (pow_left_inj₀ o.le o'.le two_ne_zero).1 (o2.trans o2'.symm)
  have em : (K j).M (place e) = Km K j (e 1) := (F.stuff j e).1
  have s : LCC13.sq (fun i m => ψ (spot (S.F.v j) e) * tri 1 0 0 i m) (dash (S.F.v j) e) = aa S (pt t (LX S j t (e 1))) * bb S (pt t (LX S j t (e 1))) / 2 * uu S j (pt t (e 1)) ^ 2 := by
    rw [hψ _ hs, ea, eb, ← eu]; unfold LCC13.sq; simp [tri, uu, Fin.sum_univ_three]; ring
  unfold Mt
  show _ * (_ * ((S.N (spot (S.F.v j) e) * 0 - LCC13.sq (fun i m => ψ (spot (S.F.v j) e) * tri 1 0 0 i m) (dash (S.F.v j) e) / 2) / S.own j e) + (K j).m (place e) * ((K j).f * 0 + 0)) = _
  rw [s, eo, em, (gam_L oJ hA hK M F ht j (e 1)).1]
  unfold Story.gam; rw [spot_pt F ht]
  show _ = _ * (_ * (S.N (pt t (LX S j t (e 1))) / (aa S (pt t (LX S j t (e 1))) / bb S (pt t (LX S j t (e 1))))) * _)
  generalize S.own j (pt t (e 1)) = O at *; generalize uu S j (pt t (e 1)) = u at *
  generalize S.N (pt t (LX S j t (e 1))) = N at *; generalize aa S (pt t (LX S j t (e 1))) = α at *; generalize bb S (pt t (LX S j t (e 1))) = β at *
  field_simp
  linear_combination (4 * w.c.G * Km K j (e 1) * β) * o2'
theorem rate_Q : HasDerivAt (fun s => Rd A (LQ S s))
    (Rd A (fun x => -(S.c1 w t) / 6 * Lb S t x ^ 3 + (Lk S t ^ 2 / 3 - w.Lam) / 2 * LN S t x * Lb S t x ^ 3 - 3 / 2 * LN S t x * LQ S t x ^ 2 / Lb S t x ^ 3
          - Lb S t x / (2 * Lr S t x ^ 2) * (LN S t x * deriv (LB S t) x ^ 2 + 2 * deriv (LN S t) x * deriv (LB S t) x)
          + 4 * Real.pi * w.c.G * Lb S t x ^ 3 * (S.F.nu (pt t 0) * LY S t x - LN S t x * Ws w.c (w.thr (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2))
          + LN S t x / 2 * (LZ S t x ^ 2 / Lb S t x ^ 3 + Lb S t x * LU S t x ^ 2))
      + 4 * Real.pi * w.c.G * ∑ j, Rd A fun q => Km K j q * (LN S t (LX S j t q) / Lr S t (LX S j t q)) * (Lg S j t q - 1 / Lg S j t q)) t := by
  have G := w.c.hG.ne'; have pi := Real.pi_ne_zero
  have J' : ∀ {z : Event}, z 0 = t → z 0 ∈ J := fun h => by rwa [h]
  have gb : Glued A (bb S) := (glue_h M).map fun h => √(√(h 1 1 * h 2 2))
  have ga' : Glued A (aa S) := (glue_h M).map fun h => √(h 0 0)
  have gs' : Glued A (ss S) := (glue_mb M).map fun m => (m 0 0 - (m 1 1 + m 2 2) / 2) / 3
  have Qf : Fl' J (QQ S) := fun e he => by unfold QQ; rw [ss_fl oJ M F e he, b_fl F e he]
  have Qc : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 (QQ S) e := fun e he => (ss_c1 oJ hA hK M F he).mul (((b_c2 M he).of_le (by norm_num)).pow 3)
  have Qg : Glued A (QQ S) := fun e i => by unfold QQ; rw [gs' e i, gb e i]
  have r := Rd_ddt oJ hA ht Qf Qc Qg
  have near : (fun s => Rd A (LQ S s)) =ᶠ[𝓝 t] fun s => Rd A fun x => QQ S (pt s x) := by
    filter_upwards [oJ.mem_nhds ht] with s hs
    exact Rd_congr fun x => (div_eq_iff (pow_ne_zero 3 (b0 M (e := pt s x) hs).ne')).1 (LQ_ss M s x hs)
  refine (r.congr_of_eventuallyEq near).congr_deriv ?_
  have z : (A ^ 2) ≠ 0 := by positivity
  refine mul_left_cancel₀ z ?_
  rw [← sum_flat hA fun e he => Qf.D0 oJ (fun e he => (Qc e he).differentiableAt (by simp)) e (J' he)]
  set I : ℝ → ℝ := fun x => -(S.c1 w t) / 6 * Lb S t x ^ 3 + (Lk S t ^ 2 / 3 - w.Lam) / 2 * LN S t x * Lb S t x ^ 3 - 3 / 2 * LN S t x * LQ S t x ^ 2 / Lb S t x ^ 3
          - Lb S t x / (2 * Lr S t x ^ 2) * (LN S t x * deriv (LB S t) x ^ 2 + 2 * deriv (LN S t) x * deriv (LB S t) x)
          + 4 * Real.pi * w.c.G * Lb S t x ^ 3 * (S.F.nu (pt t 0) * LY S t x - LN S t x * Ws w.c (w.thr (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2))
          + LN S t x / 2 * (LZ S t x ^ 2 / Lb S t x ^ 3 + Lb S t x * LU S t x ^ 2) with hI
  -- the test
  set ψ : Event → ℝ := fun e => aa S e * bb S e / 2 with hψ
  have tψ : Test A t ψ := ⟨fun e he => (((a_c2 M (J' he)).of_le (by norm_num)).mul ((b_c2 M (J' he)).of_le (by norm_num))).div_const 2, fun e i => by simp only [hψ]; rw [ga' e i, gb e i]⟩
  have sy : ∀ i j, tri 1 0 0 i j = tri 1 0 0 j i := fun i j => by
    unfold tri; by_cases h : i = j
    · rw [h]
    · rw [ite_eq_right h, ite_eq_right (Ne.symm h)]
  have law := tw_law oJ hA hK M ht tψ sy
  have son : ∀ e, e 0 = t → still t ψ e = ψ e := fun e he => still_on he
  -- matter
  have mt : ∑ j, LCC13.Sum A t (Mt K S j (cH fun z i j => still t ψ z * tri 1 0 0 i j)) * -(4 * (4 * Real.pi * w.c.G)) = A ^ 2 * (4 * Real.pi * w.c.G * ∑ j, Rd A fun q => Km K j q * (LN S t (LX S j t q) / Lr S t (LX S j t q)) * (Lg S j t q - 1 / Lg S j t q)) := by
    rw [Finset.mul_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [mul_comm, ← Sum_mul, Sum_congr fun e he => mt_flat oJ hA hK M F ht j he son, sum_flat (f := fun e => 4 * Real.pi * w.c.G * (Km K j (e 1) * (LN S t (LX S j t (e 1)) / Lr S t (LX S j t (e 1))) * (Lg S j t (e 1) - 1 / Lg S j t (e 1)))) hA fun e _ => rfl]
    simp only [pt1]; rw [Rd_mul]
  -- the slice's part
  set g : Event → ℝ := fun e => Gd w S e (turn (fun i j => still t ψ e * tri 1 0 0 i j) fun c => fun i j => D c (still t ψ) e * tri 1 0 0 i j) with hg
  set R : Event → ℝ := fun e => D 0 S.grow e * bb S e ^ 3 / 3 + S.N e * bb S e ^ 3 * ((S.mb e 1 1 + S.mb e 2 2) / 2) ^ 2 + bb S e ^ 3 * S.sig e * S.mb e 0 0 with hR
  have pw : ∀ e, e 0 = t → 16 * Real.pi * w.c.G * g e + R e = I (e 1) := fun e he => by
    have he' := J' he
    have fl : Fl' J fun z => aa S z * bb S z / 2 := fun z hz => by show aa S z * bb S z / 2 = aa S (lane z) * bb S (lane z) / 2; rw [a_fl F z hz, b_fl F z hz]
    have dd : ∀ z, z 0 ∈ J → DifferentiableAt ℝ (fun z => aa S z * bb S z / 2) z := fun z hz => ((((a_c2 M hz).of_le (by norm_num)).mul ((b_c2 M hz).of_le (by norm_num))).div_const 2 : ContDiffAt ℝ 1 _ z).differentiableAt (by simp)
    have h := Gd_h11 oJ hA hK M F he' (still t ψ e) (fun c => D c (still t ψ) e) (still_rate tψ e)
      ((still_D tψ he 1).trans (fl.D2 oJ dd (by decide) he')) ((still_D tψ he 2).trans (fl.D2 oJ dd (by decide) he'))
    obtain ⟨e1, e2, e3, e4, e5, e7, e8⟩ := at_lane oJ hA hK M F ht he
    obtain ⟨f1, f2, f3⟩ := at_wave oJ hA hK M F ht he
    have a := (a0 M he').ne'; have b := (b0 M he').ne'
    have gr := grow_rate oJ hA hK M he'
    have c1 : D 0 S.grow (Fin.cons (e 0) 0) = -(S.c1 w t) / 2 - 12 * Real.pi * w.c.G * S.kp (pt t 0) * S.F.mu (pt t 0) := by unfold Story.c1; rw [he, ← pt_zero]; ring
    have k0 : S.kp e = S.kp (pt t 0) := by rw [pt_zero]; exact one_place (fun z hz => (kp_c1 M (J' hz)).differentiableAt (by simp)) (fun z hz i => kp_even oJ hA hK M (J' hz) i) he
    have k1 : S.F.mu e = S.F.mu (pt t 0) := by rw [pt_zero]; exact one_place (fun z hz => (M.even.2.2 z (J' hz)).differentiableAt (by simp)) (fun z hz i => mu_even oJ hA hK M (J' hz) i) he
    have k2 : S.F.nu e = S.F.nu (pt t 0) := by rw [pt_zero]; exact one_place (fun z hz => (M.even.1 z (J' hz)).differentiableAt (by simp)) (fun z hz i => nu_even oJ hA hK M (J' hz) i) he
    show 16 * Real.pi * w.c.G * Gd w S e _ + _ = _
    rw [h, son e he]
    simp only [hR, hI, hψ]
    rw [gr, c1, mb0_ss oJ M F he', mb1_ss oJ M F he', mb2_ss oJ M F he', grow_one oJ hA hK M ht he, k0, k1, k2, e8, e4, f1, f2, e7, ← e5, ← f3]
    unfold Lr
    rw [e1, e2, e3] at *
    generalize Ws w.c (w.thr (S.F.mu (pt t 0))) (LP S t (e 1) / Lb S t (e 1) ^ 2) = W0
    generalize deriv (LB S t) (e 1) = B1; generalize deriv (LN S t) (e 1) = N1; generalize LU S t (e 1) = U0
    generalize La S t (e 1) = α at *; generalize Lb S t (e 1) = β at *
    field_simp; ring
  -- summed
  have c := still_c1 tψ
  have gφ : Glued A (still t ψ) := still_glue tψ.glue
  have tc : ∀ e, ContinuousAt (fun e => turn (fun i j => still t ψ e * tri 1 0 0 i j) fun c => fun i j => D c (still t ψ) e * tri 1 0 0 i j) e := fun e =>
    continuousAt_const.prodMk (((continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => (c e).continuousAt.mul continuousAt_const).prodMk
      (continuousAt_pi.2 fun a => continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => (D_ca (c e) a).mul continuousAt_const)).prodMk continuousAt_const)
  have tg : Glued A (fun e => turn (fun i j => still t ψ e * tri 1 0 0 i j) fun c => fun i j => D c (still t ψ) e * tri 1 0 0 i j) := fun e m => by
    have q : ∀ c, D c (still t ψ) (e + A • Pi.single m.succ 1) = D c (still t ψ) e := fun c => gφ.D c e m
    simp only [q, gφ e m]
  have fg : Fn A t g := ⟨fun e he => (Gd_ca M (J' he)).clm_apply (tc e), fun e m => by show Gd w S _ _ = Gd w S e _; rw [glue_Gd M e m]; exact congrArg (Gd w S e) (tg e m)⟩
  have fb : Fn A t (bb S) := ⟨fun e he => (b_d M (J' he)).continuousAt, gb⟩
  have fN : Fn A t S.N := ⟨fun e he => (n1 M (J' he)).continuousAt, M.glued.1⟩
  have fs : Fn A t S.sig := ⟨fun e he => (sig_c1 M (J' he) oJ hA hK).continuousAt, glue_sig M⟩
  have fm : ∀ i j, Fn A t fun e => S.mb e i j := fun i j => ⟨fun e he => (mb_c1 M (J' he) oJ hA hK i j).continuousAt, (glue_mb M).map fun h => h i j⟩
  have fgr : Fn A t (D 0 S.grow) := ⟨fun e he => D_ca (grow_c1 M (J' he) oJ hA hK) 0, (glue_grow M).D 0⟩
  have fR : Fn A t R := (((fgr.mul (fb.pow 3)).div (Fn.const 3) (by simp)).add ((fN.mul (fb.pow 3)).mul ((((fm 1 1).add (fm 2 2)).div (Fn.const 2) (by simp)).pow 2))).add (((fb.pow 3).mul fs).mul (fm 0 0))
  have ft : Fn A t fun e => D 0 (S.tw (tri 1 0 0)) e * ψ e := (Fn.mk (fun e he => D_ca (tw_c1 M (tri 1 0 0) (J' he) oJ hA hK) 0) ((tw_glue M (tri 1 0 0)).D 0)).mul tψ.fn
  have t1 : LCC13.Sum A t (D 0 (QQ S)) = LCC13.Sum A t (fun e => D 0 (S.tw (tri 1 0 0)) e * ψ e) + LCC13.Sum A t R := by
    rw [← SFadd ft fR]; exact Sum_congr fun e he => by rw [QQ_dt oJ hA hK M F (J' he)]; simp only [hψ, hR]; ring
  have t2 : 16 * Real.pi * w.c.G * LCC13.Sum A t g + LCC13.Sum A t R = A ^ 2 * Rd A I := by
    have := sum_flat (t := t) hA (f := fun e => I (e 1)) fun e _ => rfl
    simp only [pt1] at this
    rw [← this, ← Sum_mul, ← SFadd ((Fn.const _).mul fg) fR]; exact Sum_congr pw
  have t3 : LCC13.Sum A t (fun e => D 0 (S.tw (tri 1 0 0)) e * ψ e) = 16 * Real.pi * w.c.G * (LCC13.Sum A t g - ∑ j, LCC13.Sum A t (Mt K S j (cH fun z i j => still t ψ z * tri 1 0 0 i j))) := by
    rw [← law]; field_simp
  rw [← Finset.sum_mul] at mt
  rw [t1, t3, mul_add, ← mt, ← t2]; ring
end eqs
end LCC19
