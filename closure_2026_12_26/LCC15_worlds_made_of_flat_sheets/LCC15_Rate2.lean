import LCC15_Rate1
import LCC15_Pull
import LCC13_Seen
/-! The rates in a world made of flat sheets: of the lengths' ratio, of k, of the volume, of the places of matter. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC15
namespace Rate
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued cube)
open LCC10 (Shape Real3 up L3 Fl ga qi sD)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}

/-- a sum over the box of what is told by time and height alone -/
lemma sum_flat (hA : 0 < A) {f : Event → ℝ} (h : ∀ e, e 0 = t → f e = f (lane e)) : LCC13.Sum A t f = A ^ 2 * Rd A fun x => f (pt t x) := by
  have a : Sum A t f = ∫ x : Fin 3 → ℝ, ∏ i : Fin 3, (if i = 0 then (Icc 0 A).indicator (fun x => f (pt t x)) (x i) else (Icc 0 A).indicator (fun _ => (1 : ℝ)) (x i)) := by
    unfold LCC13.Sum
    rw [← integral_indicator (LCC9.cube_compact A).measurableSet]
    refine integral_congr_ae (ae_of_all _ fun x => ?_)
    simp only [Fin.prod_univ_three, ite_true, one_ne_zero, ite_false, show (2 : Fin 3) ≠ 0 by decide]
    by_cases hx : x ∈ cube A
    · have m : ∀ i, x i ∈ Icc 0 A := fun i => ⟨hx.1 i, hx.2 i⟩
      rw [indicator_of_mem hx, indicator_of_mem (m 0), indicator_of_mem (m 1), indicator_of_mem (m 2), mul_one, mul_one, h (Fin.cons t x) rfl]; rfl
    · rw [indicator_of_notMem hx]
      have : ∃ i, x i ∉ Icc 0 A := by
        by_contra q; push Not at q; exact hx ⟨fun i => (q i).1, fun i => (q i).2⟩
      obtain ⟨i, hi⟩ := this
      fin_cases i
      · rw [indicator_of_notMem (show x 0 ∉ _ from hi)]; ring
      · rw [indicator_of_notMem (show x 1 ∉ _ from hi)]; ring
      · rw [indicator_of_notMem (show x 2 ∉ _ from hi)]; ring
  rw [a, integral_fintype_prod_volume_eq_prod (fun (i : Fin 3) (y : ℝ) => if i = 0 then (Icc 0 A).indicator (fun x => f (pt t x)) y else (Icc 0 A).indicator (fun _ => (1 : ℝ)) y)]
  simp only [Fin.prod_univ_three, ite_true, one_ne_zero, ite_false, show (2 : Fin 3) ≠ 0 by decide]
  rw [integral_indicator measurableSet_Icc, integral_indicator measurableSet_Icc, integral_Icc_eq_integral_Ioc, Rd, intervalIntegral.integral_of_le hA.le]
  simp [hA.le]; ring

lemma r_d (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J) : DifferentiableAt ℝ (fun z => aa S z / bb S z) e := ((a_c2 M he).div (b_c2 M he) (b0 M he).ne').differentiableAt (by simp)

/-- how a sum round the box changes in time -/
lemma Rd_ddt (oJ : IsOpen J) (hA : 0 < A) (ht : t ∈ J) {f : Event → ℝ} (h : Fl' J f) (c : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 f e) (g : Glued A f) :
    HasDerivAt (fun s => Rd A fun x => f (pt s x)) (Rd A fun x => D 0 f (pt t x)) t := by
  have a := (Sum_ddt oJ hA ht c g).const_mul ((A ^ 2)⁻¹)
  have z : (A ^ 2) ≠ 0 := by positivity
  have h0 := h.D0 oJ fun e he => (c e he).differentiableAt (by simp)
  rw [sum_flat hA fun e he => h0 e (by rwa [he]), inv_mul_cancel_left₀ z] at a
  refine a.congr_of_eventuallyEq ?_
  filter_upwards [oJ.mem_nhds ht] with s hs
  rw [sum_flat hA fun e he => h e (by rwa [he]), inv_mul_cancel_left₀ z]
end Rate
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued cube)
open Rate

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Flat K J S) (ht : t ∈ J)
include oJ hA hK M F ht

omit hA hK in
lemma Rate.r_dt {e : Event} (he : e 0 ∈ J) : D 0 (fun z => aa S z / bb S z) e = 3 * S.N e * ss S e * (aa S e / bb S e) := by
  have a := (a0 M he).ne'; have b := (b0 M he).ne'
  have x := (D_line (a_d M he) 0).fun_div (D_line (b_d M he) 0) (by simpa using b)
  have y := D_line (r_d M he) 0
  rw [y.unique x, a_t oJ M F he, b_t oJ M F he, mb0_ss oJ M F he, mb1_ss oJ M F he]
  simp only [zero_smul, add_zero]; field_simp; ring
omit oJ hA hK F ht in
lemma Rate.LQ_ss (s x : ℝ) (hs : s ∈ J) : LQ S s x / Lb S s x ^ 3 = ss S (pt s x) := by
  have : 0 < Lb S s x := b0 M (e := pt s x) hs
  unfold LQ ss; field_simp
/-- the lengths' ratio -/
theorem rate_r (x : ℝ) : HasDerivAt (fun s => Lr S s x) (3 * LN S t x * (LQ S t x / Lb S t x ^ 3) * Lr S t x) t := by
  have he : (pt t x) 0 ∈ J := ht
  have a := d_t (f := fun z => aa S z / bb S z) (r_d M he)
  rw [r_dt oJ M F ht he] at a
  rw [LQ_ss M t x ht]; exact a
/-- the bending's trace -/
theorem rate_k : HasDerivAt (Lk S) (-(S.c1 w t) / 2 - 12 * Real.pi * w.c.G * S.kp (pt t 0) * S.F.mu (pt t 0)) t := by
  have he : (pt t 0) 0 ∈ J := ht
  have a := d_t (f := S.grow) ((grow_c1 M he).differentiableAt (by simp))
  refine a.congr_deriv ?_
  unfold Story.c1; rw [← pt_zero]; ring
omit oJ hA hK in
lemma Rate.root_L (x : ℝ) : S.root (pt t x) = Lr S t x * Lb S t x ^ 3 := by
  have he : (pt t x) 0 ∈ J := ht
  have : Lb S t x ≠ 0 := (b0 M he).ne'
  rw [root_flat M F he]; show La S t x * Lb S t x ^ 2 = La S t x / Lb S t x * _; field_simp
omit oJ hA hK M F ht in
lemma Rate.root_fl (F : Flat K J S) : Fl' J S.root := fun e he => by unfold Story.root; rw [F.shape e he]
omit F in
/-- k is one number of the slice -/
lemma Rate.grow_one {e : Event} (he : e 0 = t) : S.grow e = Lk S t := by
  rw [Lk, pt_zero]
  exact one_place (fun y hy => (grow_c1 M (by rwa [hy])).differentiableAt (by simp)) (fun y hy i => grow_even oJ hA hK M (by rwa [hy]) i) he
/-- the volume -/
theorem rate_V : HasDerivAt (LV S A) (Lk S t * Rd A fun x => Lr S t x * Lb S t x ^ 3 * LN S t x) t := by
  have J' : ∀ {z : Event}, z 0 = t → z 0 ∈ J := fun h => by rwa [h]
  have fl := root_fl F
  have a := Rd_ddt oJ hA ht fl (fun e he => (root_c2 M he).of_le (by norm_num)) (glue_root M)
  have b : LV S A =ᶠ[𝓝 t] fun s => Rd A fun x => S.root (pt s x) := by
    filter_upwards [oJ.mem_nhds ht] with s hs
    exact Rd_congr fun x => (root_L M F hs x).symm
  refine (a.congr_of_eventuallyEq b).congr_deriv ?_
  have z : (A ^ 2) ≠ 0 := by positivity
  refine mul_left_cancel₀ z ?_
  have f0 := fl.D0 oJ fun e he => (root_c2 M he).differentiableAt (by simp)
  rw [← sum_flat hA fun e he => f0 e (J' he)]
  have fr : Fn A t S.root := ⟨fun e he => (root_c2 M (J' he)).continuousAt, glue_root M⟩
  have fN : Fn A t S.N := ⟨fun e he => (n1 M (J' he)).continuousAt, M.glued.1⟩
  have fs : Fn A t (LCC9.spread S.l) := ⟨fun e he => (spread_c1 M (J' he)).continuousAt, glue_spread M⟩
  have c : Sum A t (D 0 S.root) = Sum A t fun e => Lk S t * (S.root e * S.N e) + 3 * LCC9.spread S.l e := Sum_congr fun e he => by
    have g := grow_eq M (J' he)
    rw [root_rate M (J' he), sig_root M (J' he), ← grow_one oJ hA hK M ht he, show S.θ e = S.N e * S.grow e + 3 * S.sig e by linarith]; ring
  rw [c, SFadd (by fn) (by fn), Sum_mul, Sum_mul, helper_none hA M ht, sum_flat hA fun e he => by rw [fl e (J' he), F.clock e (J' he)]]
  rw [Rd_congr (g := fun x => Lr S t x * Lb S t x ^ 3 * LN S t x) fun x => by rw [root_L M F ht x]; rfl]
  ring
end eqs
end LCC15
