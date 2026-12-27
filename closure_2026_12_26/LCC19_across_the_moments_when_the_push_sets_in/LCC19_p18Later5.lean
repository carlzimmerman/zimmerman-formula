import LCC18_Later5
import LCC19_Statement
import LCC19_p18Later4
import LCC19_p18Still
/-! For the wider class of motions: what LCC18_Later5 proves of a motion, changed in 2 places where the wider class asks for it. WHAT RUNS, FOR TWO WORLDS: the differences of the beat and of psi's slope feed each other as in one world, and all else in their equations is at most a fixed number times the largest difference of the moving data. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
set_option linter.unusedSectionVars false
namespace LCC19.Later
open LCC18
open LCC18.Later hiding Q_is U_is V_is V_pos X_is Y_is b_is ga_is k_is mr_e mu_near mu_to mv_d mv_u p_is r_is sl_nb stp uf_fam v_is w_is z_is zz_fam
open LCC2 hiding Still
open LCC15 hiding LB LQ Lb Lr
open LCC1 LCC3 LCC18
open LCC13
open LCC18.Fm
open LCC15.Rate (d_t d_x aa)
open LCC19.Rate
open LCC15.NearF (bdd_ev)
open LCC19.NearF
open LCC18.Rate hiding Gd_h11 Gd_wave LQ_ss LZ_zs QQ_dt a_t at_lane at_wave b0 b_c2 b_d b_t dN_none force gam_L grow_flat h_t kk_mb logb_t mb0_ss mb1_ss mb2_ss mb_fl mb_flat mom0 mt_flat on_c1 on_fl on_glue own_sq q_tri r_d r_dt root_ab root_sqrt sq_a ss_c1 ss_fl tw_dt tw_flat tw_two upw_c1 upw_fl upw_glue wave_t wave_weak zs_fl
open LCC18.NearF (rr zz uf lb)
/-! ### in the names of the families -/
/-! ### one motion in these names -/
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S S' : Story k}
section one
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S)
include M in
/-- slopes along the height of the clock's rate times b and over b^3 -/
lemma sl_nb {s : ℝ} (hs : s ∈ J) (x : ℝ) : D 1 (fun z => S.N z * bb S z) (pt s x) = (D 1 S.N (pt s x) + S.N (pt s x) * D 1 (lb S) (pt s x)) * bb S (pt s x) ∧
    D 1 (fun z => S.N z / bb S z ^ 3) (pt s x) = (D 1 S.N (pt s x) - 3 * S.N (pt s x) * D 1 (lb S) (pt s x)) / bb S (pt s x) ^ 3 := by
  have he : (pt s x) 0 ∈ J := hs
  have b := (b0 M he).ne'
  have n := d_x (f := S.N) ((n1 M he).differentiableAt (by simp))
  have db := d_x (f := bb S) ((b_c1 M he).differentiableAt (by simp))
  have l : D 1 (lb S) (pt s x) = D 1 (bb S) (pt s x) / bb S (pt s x) := (d_x (f := lb S) ((lb_c1 M he).differentiableAt (by simp))).unique (db.log b)
  have u := (d_x (f := fun z => S.N z * bb S z) ((Still.nb_c1 M he).differentiableAt (by simp))).unique (n.mul db)
  have v := (d_x (f := fun z => S.N z / bb S z ^ 3) ((Still.nd_c1 M he).differentiableAt (by simp))).unique (n.div (db.pow 3) (pow_ne_zero 3 b))
  rw [u, v, l]
  constructor
  · field_simp
  · field_simp; ring
include oJ hA hK M F
lemma U_is (i : J) (x : ℝ) : (G w J S).U i x = uf S (pt i x) := by show LU S i x = _; unfold LU uf; rw [dz M i.2 oJ]; rfl
/-- the beat's rate -/
lemma zz_fam (i : J) (x : ℝ) : D 0 (zz S) (pt i x) = Al (G w J S) i x * D 1 (uf S) (pt i x) + Zl (G w J S) (Gq J S) (Gz J S) i x := by
  have he : (pt (i : ℝ) x) 0 ∈ J := i.2
  have r0 := (r_pos M he).ne'; have b0' := (b0 M he).ne'
  have a := Still.beat oJ hA hK M F he
  unfold Still.k1 Still.k2 at a
  rw [(sl_nb M i.2 x).1, ← LQ_ss M i x i.2] at a
  unfold Al Zl
  rw [U_is oJ hA hK M F, b_is oJ hA hK M F]
  show _ = LN S i x * Lb S i x / Lr S i x * _ + ((deriv (LN S i) x + LN S i x * deriv (LB S i) x) * Lb S i x / Lr S i x * _ - 3 * LN S i x * (LQ S i x / Lb S i x ^ 3) * LZ S i x)
  rw [dN M i.2, dB M i.2]
  have e1 : Lb S i x = bb S (pt i x) := rfl
  have e2 : Lr S i x = rr S (pt i x) := rfl
  have e3 : LN S i x = S.N (pt i x) := rfl
  have e4 : LZ S i x = zz S (pt i x) := rfl
  rw [e1] at a
  rw [e1, e2, e3, e4]
  rw [sub_eq_iff_eq_add] at a
  rw [a]; field_simp; ring
/-- the rate of psi's slope over r -/
lemma uf_fam (i : J) (x : ℝ) : D 0 (uf S) (pt i x) = Gm (G w J S) i x * D 1 (zz S) (pt i x) + Ul (G w J S) (Gq J S) (Gz J S) i x := by
  have he : (pt (i : ℝ) x) 0 ∈ J := i.2
  have r0 := (r_pos M he).ne'; have b0' := (b0 M he).ne'
  have a := Still.slope oJ hA hK M F he
  unfold Still.k3 Still.k2 at a
  rw [(sl_nb M i.2 x).2, ← LQ_ss M i x i.2] at a
  unfold Gm Ul
  rw [U_is oJ hA hK M F, b_is oJ hA hK M F]
  show _ = LN S i x / (Lb S i x ^ 3 * Lr S i x) * _ + ((deriv (LN S i) x - 3 * LN S i x * deriv (LB S i) x) / (Lb S i x ^ 3 * Lr S i x) * LZ S i x - 3 * LN S i x * (LQ S i x / Lb S i x ^ 3) * _)
  rw [dN M i.2, dB M i.2]
  have e1 : Lb S i x = bb S (pt i x) := rfl
  have e2 : Lr S i x = rr S (pt i x) := rfl
  have e3 : LN S i x = S.N (pt i x) := rfl
  have e4 : LZ S i x = zz S (pt i x) := rfl
  rw [e1] at a
  rw [e1, e2, e3, e4]
  rw [sub_eq_iff_eq_add] at a
  have q : bb S (pt i x) ^ 2 ≠ 0 := pow_ne_zero 2 b0'
  refine mul_left_cancel₀ q (a.trans ?_)
  field_simp; ring
end one
end LCC19.Later
