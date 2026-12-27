import LCC18_NearFacts2
import LCC19_Statement
import LCC19_p18NearFacts1
/-! For the wider class of motions: what LCC18_NearFacts2 proves of a motion, changed in 6 places where the wider class asks for it. A world made of flat sheets with straight axes on one slice and near one moment: what is smooth, what fits the box, what is continuous in time alike at all heights. One half of `near_N'` is left out: that the slope of the clock's rate changes in time at a bounded pace is not said, since this class does not ask that this slope have one in time. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC18
open LCC15 hiding LB LN_pos LP LQ Lb_pos Lr Lr_pos Lw Slc near_B near_B' near_N near_N' near_P near_Q near_X near_Y near_r near_w slc
open LCC1 LCC2 LCC3
open LCC13
open LCC9 (Glued)
open LCC15.NearF (unif_of bdd_of steep_of unif_congr steep_congr joint unif_ev bdd_ev der_ev tst_ev steep_ev both_ev both_as along Rd_by Ws_nonneg)
open LCC19.NearF
open LCC18.NearF hiding b_c1 dB dN dz g_a g_b g_lb g_p g_q g_r g_u g_v g_w g_wave g_z lb_c1 lb_c2 pp_ca q_c1 r_c1 r_c2 r_pos u_c1 v_ca w_ca z_c1
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
set_option linter.unusedSectionVars false
namespace NearF
open LCC18.NearF hiding b_c1 dB dN dz g_a g_b g_lb g_p g_q g_r g_u g_v g_w g_wave g_z lb_c1 lb_c2 pp_ca q_c1 r_c1 r_c2 r_pos u_c1 v_ca w_ca z_c1
section
variable (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J)
include M ht
lemma dB (x : ℝ) : deriv (LB S t) x = D 1 (lb S) (pt t x) := (der_ev (f := lb S) (fun _ h => lb_c1 M h) ht x).deriv
lemma dN (x : ℝ) : deriv (LN S t) x = D 1 S.N (pt t x) := (der_ev (f := S.N) (fun _ h => n1 M h) ht x).deriv
lemma dz (oJ : IsOpen J) (x : ℝ) : deriv (Lz S t) x = D 1 (wave S) (pt t x) := (Lz_der oJ M ht x).deriv
end
end NearF
section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J)
include oJ hA hK M F ht
theorem slc : Slc A t S where
  B := (tst_ev (f := lb S) (fun _ h => lb_c1 M h) (g_lb M) ht).congr' (dB M ht)
  N := (tst_ev (f := S.N) (fun _ h => n1 M h) M.glued.1 ht).congr' (dN M ht)
  Y := (tst_ev (f := S.Y) (fun _ h => Y_c1 M h) (glue_Y M) ht).congr' fun x => (der_ev (f := S.Y) (fun _ h => Y_c1 M h) ht x).deriv
  r := ⟨along (f := rr S) fun _ => (r_c1 M ht).continuousAt, go_round (g_r M) t, Lr_pos M ht⟩
  b := ⟨Lb_pos M ht, fun x => Real.exp_log (Lb_pos M ht x)⟩
  N0 := LN_pos M ht
  Q := ⟨along (f := qq S) fun _ => (q_c1 M ht oJ hA hK).continuousAt, go_round (g_q M) t⟩
  z := (tst_ev (f := wave S) (fun _ h => (log_c2 oJ M h).2.of_le (by norm_num)) (g_wave M) ht).congr' (dz M ht oJ)
  Z := ⟨along (f := zz S) fun _ => (z_c1 M ht oJ hA hK).continuousAt, go_round (g_z M) t⟩
  U := by
    rw [show LU S t = fun x => uf S (pt t x) from funext fun x => by unfold LU uf; rw [dz M ht oJ]; rfl]
    exact ⟨along (f := uf S) fun _ => (u_c1 M ht oJ).continuousAt, go_round (g_u M) t⟩
  P := ⟨along (f := pp S) fun _ => pp_ca M ht, go_round (g_p M) t⟩
  X j := ⟨continuous_id.add (along (f := fun e => S.F.v j e 0) fun _ => v_ca M j ht), fun q => by
    have : S.F.v j (pt t (q + A)) 0 = S.F.v j (pt t q) 0 := go_round (g_v M j) t q
    unfold LX; rw [this]; ring⟩
  w j := by
    rw [show Lw S j t = fun q => ww S j (pt t q) from funext (w_is F ht j)]
    exact ⟨along (f := ww S j) fun _ => w_ca M ht j, go_round (g_w M j) t⟩
theorem near_r : Unif t (Lr S) ∧ Steep t (Lr S) := both_ev (f := rr S) oJ hA ht (fun _ h => r_c1 M h) (g_r M)
theorem near_B : Unif t (LB S) ∧ Steep t (LB S) := both_ev (f := lb S) oJ hA ht (fun _ h => lb_c1 M h) (g_lb M)
theorem near_B' : Unif t (fun s => deriv (LB S s)) ∧ Steep t (fun s => deriv (LB S s)) :=
  both_as (f := D 1 (lb S)) oJ hA ht (fun _ h => D_c1 (lb_c2 M h) 1) ((g_lb M).D 1) fun _ hs => dB M hs
theorem near_N : Unif t (LN S) ∧ Steep t (LN S) := both_ev (f := S.N) oJ hA ht (fun _ h => n1 M h) M.glued.1
theorem near_N' : Unif t (fun s => deriv (LN S s)) :=
  unif_congr (by filter_upwards [oJ.mem_nhds ht] with s hs using dN M hs) (unif_ev (f := D 1 S.N) hA (fun e he => D_ca (M.n1 (by rwa [he])) 1) (M.glued.1.D 1))
theorem near_Y : Unif t (LY S) := (both_ev (f := S.Y) oJ hA ht (fun _ h => Y_c1 M h) (glue_Y M)).1
theorem near_P : Unif t (LP S) := unif_ev (f := pp S) hA (fun e he => pp_ca M (by rwa [he])) (g_p M)
theorem near_Q : Unif t (LQ S) ∧ Steep t (LQ S) := both_ev (f := qq S) oJ hA ht (fun _ h => q_c1 M h oJ hA hK) (g_q M)
theorem near_z : Unif t (Lz S) ∧ Steep t (Lz S) := both_ev (f := wave S) oJ hA ht (fun _ h => (log_c2 oJ M h).2.of_le (by norm_num)) (g_wave M)
theorem near_Z : Unif t (LZ S) ∧ Steep t (LZ S) := both_ev (f := zz S) oJ hA ht (fun _ h => z_c1 M h oJ hA hK) (g_z M)
theorem near_U : Unif t (LU S) ∧ Steep t (LU S) :=
  both_as (f := uf S) oJ hA ht (fun _ h => u_c1 M h oJ) (g_u M) fun _ hs x => by unfold LU uf; rw [dz M hs oJ]; rfl
theorem near_X (j : Fin k) : Unif t (LX S j) := fun ε hε => by
  filter_upwards [unif_ev (f := fun e => S.F.v j e 0) (t := t) hA (fun e he => v_ca M j (by rwa [he])) (g_v M j) ε hε] with s hs x
  have := hs x
  unfold LX; rwa [add_sub_add_left_eq_sub]
theorem near_w (j : Fin k) : Unif t (Lw S j) :=
  unif_congr (by filter_upwards [oJ.mem_nhds ht] with s hs using w_is F hs j) (unif_ev (f := ww S j) hA (fun e he => w_ca M (by rwa [he]) j) (g_w M j))
end eqs
end LCC19
