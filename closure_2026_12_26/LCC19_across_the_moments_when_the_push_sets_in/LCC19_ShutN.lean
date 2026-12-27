import LCC19_ShutG
import LCC19_Grow
import LCC19_p18Coer
import LCC19_p18DuoLater4
/-! NUMBERS OF A SLICE AT AND NEAR A MOMENT OF Z: volume, mean mass, calm charge and charge have no jump there; and the length of that slice in the sense of `Long`, told by the height. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued cube)
open LCC10 (Real3 sD Shape)
open LCC15 (pt pt1 pt_cont go_round Rd Rd_congr Tst lift_test Sum_flat Fn_rd lane lane_pt)
open LCC15.Coer (slope_sq)
open LCC15.Rate (aa)
open LCC18 (Sheets wave side)
open LCC18.Rate (bb)
open LCC18.NearF (rr lb qq zz uf pp ww bend1 pull1)
namespace Shut
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z : Set ℝ} {A z : ℝ} {S : Story k}
/-- what is the same off the moments Z and has no jump is the same at them -/
lemma same_on (oJ : IsOpen J) (ap : Apart J Z) {f g : Event → ℝ} (hf : ∀ e, e 0 ∈ J → ContinuousAt f e) (hg : ∀ e, e 0 ∈ J → ContinuousAt g e) (h : ∀ e, e 0 ∈ J \ Z → f e = g e) {e : Event} (he : e 0 ∈ J) : f e = g e := by
  have : (𝓝[{u : Event | u 0 ∉ Z}] e).NeBot := mem_closure_iff_nhdsWithin_neBot.1 (in_closure ap he)
  exact tendsto_nhds_unique ((hf e he).tendsto.mono_left nhdsWithin_le_nhds) (((hg e he).tendsto.mono_left nhdsWithin_le_nhds).congr' ((off_mem oJ he).mono fun u hu => (h u hu).symm))
namespace Flat
variable (H : Flat w K J Z A S)
include H
lemma c_root : Cont J A S.root := by
  refine ⟨fun e he => ?_, (glue_root H.M)⟩
  have c : Continuous fun h : Shape => √(Matrix.of h).det := (Continuous.matrix_det (A := fun h : Shape => Matrix.of h) (continuous_id)).sqrt
  exact c.continuousAt.comp (ch_all H.j he)
lemma root_p {e : Event} (he : e 0 ∈ J) : 0 < S.root e := Real.sqrt_pos.2 (real H.j he).det_pos
lemma c_bulk (hz : z ∈ J) : ContinuousAt (fun s => bulk A s S) z := Sum_ca H.oJ H.hA hz H.c_root.ca H.c_root.gl
lemma bulk_p (hz : z ∈ J) : 0 < bulk A z S := Sum_pos H.hA (fun e he => H.c_root.ca e (by rwa [he])) H.c_root.gl fun e he => H.root_p (by rwa [he])
lemma c_mass (hz : z ∈ J) : ContinuousAt (fun s => mass K A s S) z :=
  (continuousAt_const (y := ∑ j, ∫ x in cube A, (K j).M (place (Fin.cons 0 x)))).div (H.c_bulk hz) (H.bulk_p hz).ne'
lemma c_calm (hz : z ∈ J) : ContinuousAt (fun s => calm K A s S) z :=
  (continuousAt_const (y := ∑ j, ∫ x in cube A, (K j).m (place (Fin.cons 0 x)) * (K j).f)).div (H.c_bulk hz) (H.bulk_p hz).ne'
lemma c_charge (hz : z ∈ J) : ContinuousAt (fun s => charge K A s S) z :=
  (continuousAt_const (y := ∑ j, ∫ x in cube A, (K j).m (place (Fin.cons 0 x)))).div (H.c_bulk hz) (H.bulk_p hz).ne'
/-- the even numbers are the slice's mean charges, at the moments Z too -/
lemma mu_all {e : Event} (he : e 0 ∈ J) : S.F.mu e = charge K A (e 0) S :=
  same_on H.oJ H.ap (cmu H.j).ca (fun e he => ContinuousAt.comp (g := fun s => charge K A s S) (f := fun e : Event => e 0) (H.c_charge he) (continuous_apply (0 : Fin 4)).continuousAt) (fun _ he => mu_num H.U H.hA H.hK H.M he rfl) he
lemma nu_all {e : Event} (he : e 0 ∈ J) : S.F.nu e = calm K A (e 0) S :=
  same_on H.oJ H.ap (cnu H.j).ca (fun e he => ContinuousAt.comp (g := fun s => calm K A s S) (f := fun e : Event => e 0) (H.c_calm he) (continuous_apply (0 : Fin 4)).continuousAt) (fun _ he => nu_num H.U H.hA H.hK H.M he rfl) he
lemma calm_p (hz : z ∈ J) : 0 ≤ calm K A z S :=
  div_nonneg (Finset.sum_nonneg fun j _ => Sum_nonneg (f := fun e => (K j).m (place e) * (K j).f) fun _ _ => (H.hK.pos j _).2) (H.bulk_p hz).le
/-- near a moment, alike at all heights -/
lemma close {f : Event → ℝ} (hf : Cont J A f) (hz : z ∈ J) {ε : ℝ} (hε : 0 < ε) : ∀ᶠ s in 𝓝 z, ∀ x, |f (pt s x) - f (pt z x)| ≤ ε :=
  LCC15.NearF.unif_ev (t := z) H.hA (fun e he => hf.ca e (by rwa [he])) hf.gl ε hε
lemma N_lane {e : Event} (he : e 0 ∈ J) : S.N e = S.N (pt (e 0) (e 1)) := H.F.clock e he
lemma Y_lane {e : Event} (he : e 0 ∈ J) : S.Y e = S.Y (pt (e 0) (e 1)) := by
  show S.N e * S.F.y e = S.N (pt (e 0) (e 1)) * S.F.y (pt (e 0) (e 1)); rw [H.N_lane he, (H.F.push e he).1]; rfl
/-- the clock's rate and the depth of the push, a little later or earlier -/
lemma rate_near (hz : z ∈ J) {lo hi : ℝ} (r : ∀ e, e 0 = z → lo ≤ S.N e ∧ S.N e ≤ hi) {ε : ℝ} (hε : 0 < ε) : ∀ᶠ s in 𝓝 z, ∀ e, e 0 = s → lo - ε ≤ S.N e ∧ S.N e ≤ hi + ε := by
  filter_upwards [H.close (cN H.j) hz hε, H.oJ.mem_nhds hz] with s h hs e he
  have a := abs_le.1 (h (e 1)); have b := r (pt z (e 1)) rfl
  rw [H.N_lane (e := e) (by rwa [he]), he]; constructor <;> linarith [a.1, a.2, b.1, b.2]
lemma dep_near (hz : z ∈ J) {d : ℝ} (r : ∀ e e', e 0 = z → e' 0 = z → S.Y e - S.Y e' ≤ d) {ε : ℝ} (hε : 0 < ε) : ∀ᶠ s in 𝓝 z, ∀ e e', e 0 = s → e' 0 = s → S.Y e - S.Y e' ≤ d + ε := by
  filter_upwards [H.close (cY H.j) hz (half_pos hε), H.oJ.mem_nhds hz] with s h hs e e' he he'
  have a := abs_le.1 (h (e 1)); have a' := abs_le.1 (h (e' 1)); have b := r (pt z (e 1)) (pt z (e' 1)) rfl rfl
  rw [H.Y_lane (e := e) (by rwa [he]), H.Y_lane (e := e') (by rwa [he']), he, he']; linarith [a.1, a.2, a'.1, a'.2]
/-- the slice's volume by the height -/
lemma root_is {e : Event} (he : e 0 ∈ J) : S.root e = rr S e * bb S e ^ 3 := by
  have a := a_pos H.j he; have b := b_pos H.j he
  have p := mul_pos (hii H.j he 1) (hii H.j he 2)
  have a2 : aa S e ^ 2 = S.h e 0 0 := Real.sq_sqrt (hii H.j he 0).le
  have b4 : bb S e ^ 4 = S.h e 1 1 * S.h e 2 2 := by
    show side S e ^ 4 = _
    unfold side; rw [show ∀ y : ℝ, y ^ 4 = (y ^ 2) ^ 2 from fun y => by ring, Real.sq_sqrt (Real.sqrt_nonneg _), Real.sq_sqrt p.le]
  unfold Story.root rr; rw [LCC18.det_diag H.F he, ← a2, ← b4, show aa S e ^ 2 * bb S e ^ 4 = (aa S e * bb S e ^ 2) ^ 2 by ring, Real.sqrt_sq (by positivity)]; field_simp
lemma q0_is {e : Event} (he : e 0 ∈ J) : S.q e 0 0 = 1 / S.h e 0 0 := by
  have p0 := (hii H.j he 0).ne'; have p1 := (hii H.j he 1).ne'; have p2 := (hii H.j he 2).ne'
  have i1 : (Matrix.of (S.h e))⁻¹ = Matrix.of fun i j => if i = j then ![1 / S.h e 0 0, 1 / S.h e 1 1, 1 / S.h e 2 2] i else 0 := by
    refine Matrix.inv_eq_right_inv ?_
    have b := H.F.straight e he
    ext i j
    rw [Matrix.mul_apply]
    simp only [Matrix.of_apply, Fin.sum_univ_three]
    fin_cases i <;> fin_cases j <;> simp [p0, p1, p2, b 0 1 (by decide), b 0 2 (by decide), b 1 0 (by decide), b 1 2 (by decide), b 2 0 (by decide), b 2 1 (by decide)]
  unfold Story.q LCC10.qi; rw [i1]; rfl
lemma root_lane {e : Event} (he : e 0 ∈ J) : S.root e = S.root (lane e) := by unfold Story.root; rw [H.F.shape e he]
lemma q_lane {e : Event} (he : e 0 ∈ J) (i j : Fin 3) : S.q e i j = S.q (lane e) i j := by unfold Story.q; rw [H.F.shape e he]
/-- the length of the slice at a moment of Z, by the height -/
theorem long_z (hz : z ∈ J) {C : ℝ} (L : Long A z C S) {f f' : ℝ → ℝ} (h : Tst A f f') (m : Rd A (fun x => rr S (pt z x) * bb S (pt z x) ^ 3 * f x) = 0) :
    Rd A (fun x => rr S (pt z x) * bb S (pt z x) ^ 3 * f x ^ 2) ≤ C ^ 2 * Rd A fun x => bb S (pt z x) / rr S (pt z x) * f' x ^ 2 := by
  obtain ⟨h1, h2, _⟩ := lift_test (t := z) h
  have J' : ∀ {e : Event}, e 0 = z → e 0 ∈ J := fun h => by rwa [h]
  have fr : Fn A z S.root := ⟨fun e he => H.c_root.ca e (J' he), H.c_root.gl⟩
  have a1 : LCC13.Sum A z (fun e => S.root e * f (e 1)) = A ^ 2 * Rd A fun x => rr S (pt z x) * bb S (pt z x) ^ 3 * f x := by
    rw [Sum_flat H.hA (fun e he => by rw [H.root_lane (J' he)]; rfl) (fr.mul h1.fn).c]
    congr 1; exact Rd_congr fun x => by rw [H.root_is (e := pt z x) hz]; rfl
  have a2 : LCC13.Sum A z (fun e => S.root e * f (e 1) ^ 2) = A ^ 2 * Rd A fun x => rr S (pt z x) * bb S (pt z x) ^ 3 * f x ^ 2 := by
    rw [Sum_flat H.hA (fun e he => by rw [H.root_lane (J' he)]; rfl) (fr.mul (h1.fn.pow 2)).c]
    congr 1; exact Rd_congr fun x => by rw [H.root_is (e := pt z x) hz]; rfl
  have q0 : ∀ e : Event, e 0 = z → S.root e * bil (S.q e) (fun i => D i.succ (fun e => f (e 1)) e) (fun i => D i.succ (fun e => f (e 1)) e) = S.root e * (1 / S.h e 0 0 * f' (e 1) ^ 2) := fun e he => by
    rw [slope_sq h e, H.q0_is (J' he)]
  have c : Fn A z fun e : Event => f' (e 1) := by have := h1.dfn 1; rwa [funext h2] at this
  have ci : Fn A z fun e : Event => 1 / S.h e 0 0 := ⟨fun e he => continuousAt_const.div ((ch H.j 0 0).ca e (J' he)) (hii H.j (J' he) 0).ne', (ch H.j 0 0).gl.map fun h => 1 / h⟩
  have a3 : LCC13.Sum A z (fun e => S.root e * bil (S.q e) (fun i => D i.succ (fun e => f (e 1)) e) (fun i => D i.succ (fun e => f (e 1)) e)) = A ^ 2 * Rd A fun x => bb S (pt z x) / rr S (pt z x) * f' x ^ 2 := by
    rw [Sum_congr q0, Sum_flat H.hA (fun e he => by rw [H.root_lane (J' he), H.F.shape e (J' he)]; rfl) (fr.mul (ci.mul (c.pow 2))).c]
    congr 1; refine Rd_congr fun x => ?_
    have a0 := a_pos H.j (e := pt z x) hz; have b0 := b_pos H.j (e := pt z x) hz
    rw [H.root_is (e := pt z x) hz, ← show aa S (pt z x) ^ 2 = S.h (pt z x) 0 0 from Real.sq_sqrt (hii H.j (e := pt z x) hz 0).le]
    unfold rr; simp only [pt1]; field_simp
  have l : LCC13.Sum A z (fun e => S.root e * f (e 1) ^ 2) ≤ C ^ 2 * LCC13.Sum A z fun e => S.root e * bil (S.q e) (fun i => D i.succ (fun e => f (e 1)) e) (fun i => D i.succ (fun e => f (e 1)) e) :=
    L (fun e => f (e 1)) h1.c1 h1.glue (a1.trans (by rw [m, mul_zero]))
  rw [a2, a3] at l
  exact le_of_mul_le_mul_left (by linarith) (by have := H.hA; positivity : 0 < A ^ 2)
end Flat
end Shut
end LCC19
