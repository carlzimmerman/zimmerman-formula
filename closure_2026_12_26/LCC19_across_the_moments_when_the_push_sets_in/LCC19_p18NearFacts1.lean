import LCC18_NearFacts1
import LCC19_Statement
import LCC19_Grow
import LCC19_p13Motion
import LCC19_p13Seen
import LCC19_p13Slip
import LCC19_p15Flat1
import LCC19_p15Rate1
import LCC19_p18Rate3
/-! For the wider class of motions: what LCC18_NearFacts1 proves of a motion, changed in 3 places where the wider class asks for it. The fields of a world made of flat sheets with straight axes: smooth, and they go round the box. Helpers in the namespace LCC18.NearF. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19.NearF
open LCC18
open LCC18.NearF hiding b_c1 g_a g_b g_lb g_p g_q g_r g_u g_v g_w g_wave g_z lb_c1 lb_c2 pp_ca q_c1 r_c1 r_c2 r_pos u_c1 v_ca w_ca z_c1
open LCC15
open LCC1 LCC2 LCC3 LCC18
open LCC13
open LCC9 (Glued)
open LCC15.NearF (unif_of bdd_of steep_of unif_congr steep_congr joint unif_ev bdd_ev der_ev tst_ev steep_ev both_ev both_as along Rd_by Ws_nonneg)
open LCC19.NearF
open LCC15.Rate (aa)
open LCC19.Rate
open LCC18.Rate (bb)
/-! ### the fields -/
section fields
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
variable (M : Motion w K J A S)
include M
lemma g_a : Glued A (aa S) := (glue_h M).map fun h => √(h 0 0)
lemma g_b : Glued A (bb S) := (glue_h M).map fun h => √(√(h 1 1 * h 2 2))
lemma g_r : Glued A (rr S) := (g_a M).pair (g_b M) fun a b => a / b
lemma g_lb : Glued A (lb S) := (g_b M).map Real.log
lemma g_q : Glued A (qq S) := (glue_mb M).pair (g_b M) fun m b => (m 0 0 - (m 1 1 + m 2 2) / 2) / 3 * b ^ 3
lemma g_z : Glued A (zz S) := (glue_mb M).pair (g_b M) fun m b => (m 1 1 - m 2 2) / 2 * b ^ 3
lemma g_wave : Glued A (wave S) := (glue_h M).map fun h => Real.log (h 1 1 / h 2 2) / 4
lemma g_u : Glued A (uf S) := ((g_wave M).D 1).pair (g_r M) fun a b => a / b
lemma g_p : Glued A (pp S) := ((g_a M).pair (g_b M) fun a b => a * b ^ 2).pair M.glued.2.2.2.2.1 fun a P => a * P 0
lemma g_w (j : Fin k) : Glued A (ww S j) := (glue_mom M j).pair (Glued_spot (M.glue_v j) (g_r M)) fun m r => m 0 / r
lemma g_v (j : Fin k) : Glued A fun e => S.F.v j e 0 := (M.glue_v j).map fun v => v 0
variable {e : Event} (he : e 0 ∈ J)
include he
lemma r_pos : 0 < rr S e := div_pos (a0 M he) (b0 M he)
lemma r_c2 : ContDiffAt ℝ 2 (rr S) e := (a_c2 M he).div (b_c2 M he) (b0 M he).ne'
lemma r_c1 : ContDiffAt ℝ 1 (rr S) e := (r_c2 M he).of_le (by norm_num)
lemma b_c1 : ContDiffAt ℝ 1 (bb S) e := (b_c2 M he).of_le (by norm_num)
lemma lb_c2 : ContDiffAt ℝ 2 (lb S) e := (b_c2 M he).log (b0 M he).ne'
lemma lb_c1 : ContDiffAt ℝ 1 (lb S) e := (lb_c2 M he).of_le (by norm_num)
lemma q_c1 (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) : ContDiffAt ℝ 1 (qq S) e := (((mb_c1 M he oJ hA hK 0 0).sub (((mb_c1 M he oJ hA hK 1 1).add (mb_c1 M he oJ hA hK 2 2)).div_const 2)).div_const 3).mul ((b_c1 M he).pow 3)
lemma z_c1 (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) : ContDiffAt ℝ 1 (zz S) e := (((mb_c1 M he oJ hA hK 1 1).sub (mb_c1 M he oJ hA hK 2 2)).div_const 2).mul ((b_c1 M he).pow 3)
lemma u_c1 (oJ : IsOpen J) : ContDiffAt ℝ 1 (uf S) e := (D_c1 (log_c2 oJ M he).2 1).div (r_c1 M he) (r_pos M he).ne'
lemma pp_ca : ContinuousAt (pp S) e := ((a_c2 M he).continuousAt.mul ((b_c2 M he).continuousAt.pow 2)).mul ((PiLp.continuous_apply 2 _ 0).continuousAt.comp (M.P e he))
lemma w_ca (j : Fin k) : ContinuousAt (ww S j) e :=
  (mom_c1 M he j 0).continuousAt.div (at_spot M he j le_rfl fun _ h => r_c1 M h).continuousAt (r_pos M (e := spot (S.F.v j) e) he).ne'
omit he in
lemma v_ca (j : Fin k) (he : e 0 ∈ J) : ContinuousAt (fun e => S.F.v j e 0) e := (M.v1 he j 0).continuousAt
end fields
end LCC19.NearF
