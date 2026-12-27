import LCC18_Run
import LCC19_Statement
import LCC19_p18NearFacts2
import LCC19_p18Wave2
/-! For the wider class of motions: what LCC18_Run proves of a motion, changed in 1 place where the wider class asks for it. THE WAVE'S EQUATION AS TWO THAT RUN: with P the beat times b^3 and V = psi'/r, P + b^2 V is carried one way and P - b^2 V the other, both at the pace of light; all else in their equations holds no slope of theirs. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC18
open LCC1 LCC2 LCC3 LCC15
open LCC13
open LCC15.Rate (pt_t pt_x d_t d_x Fl' stay aa)
open LCC19.Rate
open LCC18.Rate hiding Gd_h11 Gd_wave LQ_ss LZ_zs a_t b0 b_c2 b_d b_t dN_none force gam_L grow_flat h_t kk_mb logb_t mb0_ss mb1_ss mb2_ss mb_fl mb_flat mom0 on_c1 on_fl on_glue own_sq q_tri r_d r_dt root_ab root_sqrt sq_a ss_fl tw_dt tw_two upw_c1 upw_fl upw_glue wave_t wave_weak zs_fl
open LCC18.NearF (rr zz uf)
open LCC19.NearF
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S)
include oJ hA hK M F
/-- the beat's rate -/
theorem beat_dt {e : Event} (he : e 0 ∈ J) : D 0 (zz S) e = D 1 (fun z => S.N z * bb S z * uf S z) e / rr S e - 3 * S.N e * ss S e * zz S e := by
  have r0 := (r_pos M he).ne'
  have near : ∀ {z : Event}, z 0 ∈ J → on S z = rr S z * zz S z ∧ upw S z = S.N z * bb S z * uf S z := fun {z} hz => by
    have a := (a0 M hz).ne'; have b := (b0 M hz).ne'
    have q := a_sq M hz
    constructor
    · unfold on zz rr zs; rw [root_ab M F hz]; field_simp
    · unfold upw uf rr; rw [root_ab M F hz, q]; field_simp
  have ev : ∀ᶠ z in 𝓝 e, z 0 ∈ J := (oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds he
  have h := (h3 k w K J A S oJ hA hK M F e he).2.2
  have pd : (fun z => S.root z / S.N z * D 0 (wave S) z) =ᶠ[𝓝 e] fun z => rr S z * zz S z := by
    filter_upwards [ev] with z hz
    rw [← (near hz).1, wave_t oJ M F hz]; unfold on; have := (M.N.2 z hz).ne'; field_simp
  have ud : (fun z => S.N z * S.root z / S.h z 0 0 * D 1 (wave S) z) =ᶠ[𝓝 e] fun z => S.N z * bb S z * uf S z := by
    filter_upwards [ev] with z hz using (near hz).2
  have h' : D 0 (fun z => rr S z * zz S z) e = D 1 (fun z => S.N z * bb S z * uf S z) e := by
    have a : D 0 (fun z => S.root z / S.N z * D 0 (wave S) z) e = D 0 (fun z => rr S z * zz S z) e := congrArg (fun L : Event →L[ℝ] ℝ => L (Pi.single 0 1)) pd.fderiv_eq
    have b : D 1 (fun z => S.N z * S.root z / S.h z 0 0 * D 1 (wave S) z) e = D 1 (fun z => S.N z * bb S z * uf S z) e := congrArg (fun L : Event →L[ℝ] ℝ => L (Pi.single 1 1)) ud.fderiv_eq
    rw [← a, ← b]; exact h
  have r := r_dt oJ M F he
  rw [D_mul ((r_c1 M he).differentiableAt (by simp)) ((z_c1 M he oJ hA hK).differentiableAt (by simp)) 0, show D 0 (rr S) e = 3 * S.N e * ss S e * rr S e from r] at h'
  rw [← h']; field_simp; ring
omit hA hK in
/-- the rate of psi's slope over r -/
theorem slope_dt {e : Event} (he : e 0 ∈ J) : D 0 (uf S) e = D 1 (fun z => S.N z * zz S z / bb S z ^ 3) e / rr S e - 3 * S.N e * ss S e * uf S e := by
  have r0 := (r_pos M he).ne'
  have ev : ∀ᶠ z in 𝓝 e, z 0 ∈ J := (oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds he
  have a : D 1 (wave S) =ᶠ[𝓝 e] fun z => rr S z * uf S z := by
    filter_upwards [ev] with z hz; have := (r_pos M hz).ne'; unfold uf; field_simp
  have b : D 0 (wave S) =ᶠ[𝓝 e] fun z => S.N z * zz S z / bb S z ^ 3 := by
    filter_upwards [ev] with z hz; have := (b0 M hz).ne'; rw [wave_t oJ M F hz]; unfold zz zs; field_simp
  have s := Run.swap (log_c2 oJ M he).2
  have a' : D 0 (D 1 (wave S)) e = D 0 (fun z => rr S z * uf S z) e := congrArg (fun L : Event →L[ℝ] ℝ => L (Pi.single 0 1)) a.fderiv_eq
  have b' : D 1 (D 0 (wave S)) e = D 1 (fun z => S.N z * zz S z / bb S z ^ 3) e := congrArg (fun L : Event →L[ℝ] ℝ => L (Pi.single 1 1)) b.fderiv_eq
  rw [a', b', D_mul ((r_c1 M he).differentiableAt (by simp)) ((u_c1 M he oJ).differentiableAt (by simp)) 0, show D 0 (rr S) e = 3 * S.N e * ss S e * rr S e from r_dt oJ M F he] at s
  rw [← s]; field_simp; ring
end eqs
/-! ### two functions of time and height that feed each other through their slopes -/
end LCC19
