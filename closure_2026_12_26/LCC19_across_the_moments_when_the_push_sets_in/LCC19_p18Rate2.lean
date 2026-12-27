import LCC18_Rate2
import LCC19_Statement
import LCC19_Grow
import LCC19_p18Flat2
import LCC19_p18Rate1
/-! For the wider class of motions: what LCC18_Rate2 proves of a motion, changed in 4 places where the wider class asks for it. The rates in a world made of flat sheets with straight axes: of the lengths' ratio, of psi, of k, of the volume. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC18
open LCC15 hiding LQ LV Lb Lr grow_one rate_V rate_k rate_r root_flat
open LCC1 LCC2 LCC3
open LCC13
open LCC9 (Glued cube)
open LCC15.Rate (pt_t pt_x d_t d_x Fl' stay aa sum_flat Rd_ddt)
open LCC19.Rate
open LCC18.Rate hiding LQ_ss LZ_zs a_t b0 b_c2 b_d b_t grow_flat h_t logb_t mb0_ss mb1_ss mb2_ss mb_fl mb_flat q_tri r_d r_dt root_ab ss_fl wave_t zs_fl
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
lemma Rate.r_d (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J) : DifferentiableAt ℝ (fun z => aa S z / bb S z) e := ((a_c2 M he).div (b_c2 M he) (b0 M he).ne').differentiableAt (by simp)
section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J)
include oJ M F in
lemma Rate.r_dt {e : Event} (he : e 0 ∈ J) : D 0 (fun z => aa S z / bb S z) e = 3 * S.N e * ss S e * (aa S e / bb S e) := by
  have a := (a0 M he).ne'; have b := (b0 M he).ne'
  have x := (D_line (a_d M he) 0).fun_div (D_line (b_d M he) 0) (by simpa using b)
  have y := D_line (r_d M he) 0
  rw [y.unique x, a_t oJ M F he, b_t oJ M F he, mb0_ss oJ M F he, mb1_ss oJ M F he, mb2_ss oJ M F he]
  simp only [zero_smul, add_zero]; field_simp; ring
include M in
lemma Rate.LQ_ss (s x : ℝ) (hs : s ∈ J) : LQ S s x / Lb S s x ^ 3 = ss S (pt s x) := by
  have : 0 < Lb S s x := b0 M (e := pt s x) hs
  unfold LQ ss; field_simp
include M in
lemma Rate.LZ_zs (s x : ℝ) (hs : s ∈ J) : LZ S s x / Lb S s x ^ 3 = zs S (pt s x) := by
  have : 0 < Lb S s x := b0 M (e := pt s x) hs
  unfold LZ zs; field_simp
include oJ hA hK M F ht
/-- the lengths' ratio -/
theorem rate_r (x : ℝ) : HasDerivAt (fun s => Lr S s x) (3 * LN S t x * (LQ S t x / Lb S t x ^ 3) * Lr S t x) t := by
  have he : (pt t x) 0 ∈ J := ht
  have a := d_t (f := fun z => aa S z / bb S z) (r_d M he)
  rw [r_dt oJ M F he] at a
  rw [LQ_ss M t x ht]; exact a
/-- psi -/
theorem rate_z (x : ℝ) : HasDerivAt (fun s => Lz S s x) (LN S t x * (LZ S t x / Lb S t x ^ 3)) t := by
  have he : (pt t x) 0 ∈ J := ht
  have a := d_t (f := wave S) ((log_c2 oJ M he).2.differentiableAt (by simp))
  rw [wave_t oJ M F he] at a
  rw [LZ_zs M t x ht]; exact a
/-- the bending's trace -/
theorem rate_k : HasDerivAt (Lk S) (-(S.c1 w t) / 2 - 12 * Real.pi * w.c.G * S.kp (pt t 0) * S.F.mu (pt t 0)) t := by
  have he : (pt t 0) 0 ∈ J := ht
  have a := d_t (f := S.grow) ((grow_c1 M he oJ hA hK).differentiableAt (by simp))
  refine a.congr_deriv ?_
  unfold Story.c1; rw [← LCC15.pt_zero]; ring
/-- the volume -/
theorem rate_V : HasDerivAt (LV S A) (Lk S t * Rd A fun x => Lr S t x * Lb S t x ^ 3 * LN S t x) t := by
  have J' : ∀ {z : Event}, z 0 = t → z 0 ∈ J := fun h => by rwa [h]
  have fl := root_fl F
  have a := Rd_ddt oJ hA ht fl (fun e he => (root_c2 M he).of_le (by norm_num)) (glue_root M)
  have b : LV S A =ᶠ[𝓝 t] fun s => Rd A fun x => S.root (pt s x) := by
    filter_upwards [oJ.mem_nhds ht] with s hs
    exact Rd_congr fun x => (root_flat M F hs x).symm
  refine (a.congr_of_eventuallyEq b).congr_deriv ?_
  have z : (A ^ 2) ≠ 0 := by positivity
  refine mul_left_cancel₀ z ?_
  have f0 := fl.D0 oJ fun e he => (root_c2 M he).differentiableAt (by simp)
  rw [← sum_flat hA fun e he => f0 e (J' he)]
  have fr : Fn A t S.root := ⟨fun e he => (root_c2 M (J' he)).continuousAt, glue_root M⟩
  have fN : Fn A t S.N := ⟨fun e he => (n1 M (J' he)).continuousAt, M.glued.1⟩
  have fs : Fn A t (LCC9.spread S.l) := ⟨fun e he => (spread_c1 M (J' he) oJ hA hK).continuousAt, glue_spread M⟩
  have c : LCC13.Sum A t (D 0 S.root) = LCC13.Sum A t fun e => Lk S t * (S.root e * S.N e) + 3 * LCC9.spread S.l e := Sum_congr fun e he => by
    have g := grow_eq M (J' he)
    rw [root_rate M (J' he), sig_root M (J' he), ← grow_one oJ hA hK M ht he, show S.θ e = S.N e * S.grow e + 3 * S.sig e by linarith]; ring
  rw [c, SFadd (by fn) (by fn), Sum_mul, Sum_mul, helper_none hA M ht, sum_flat hA fun e he => by rw [fl e (J' he), F.clock e (J' he)]]
  rw [Rd_congr (g := fun x => Lr S t x * Lb S t x ^ 3 * LN S t x) fun x => by rw [root_flat M F ht x]; rfl]
  ring
end eqs
end LCC19
