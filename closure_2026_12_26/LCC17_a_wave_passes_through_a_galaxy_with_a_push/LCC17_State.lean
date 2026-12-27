import LCC17_Turned
import LCC17_Alg
/-! The wave's own functions of u, the distance squared, for all swings at once: six functions that solve one linear law of slopes, smooth off the edges. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
/-! ### together in r and w -/
def Jc (f : ℝ → Iw → ℝ) : Prop := ∀ r w, 0 < r → ContinuousAt (fun p : ℝ × Iw => f p.1 p.2) (r, w)
section
variable {f : ℝ → Iw → ℝ} (hf : Jc f)
lemma Jc.sl (hf : Jc f) {r : ℝ} (h : 0 < r) : Continuous (f r) := continuous_iff_continuousAt.2 fun w => ContinuousAt.comp (f := fun w : Iw => (r, w)) (x := w) (hf r w h) (by fun_prop)
open Classical in
/-- as one quantity for all w -/
noncomputable def mk (hf : Jc f) (r : ℝ) : Al := if h : 0 < r then ⟨f r, hf.sl h⟩ else 0
lemma mk_e {r : ℝ} (h : 0 < r) (w : Iw) : mk hf r w = f r w := by unfold mk; rw [dite_eq_left h]; rfl
lemma mk_ct : ContinuousOn (mk hf) (Ioi 0) := by
  rw [continuousOn_iff_continuous_restrict]
  have c : Continuous fun p : Ioi (0 : ℝ) × Iw => f p.1 p.2 := continuous_iff_continuousAt.2 fun p => ContinuousAt.comp (f := fun p : Ioi (0 : ℝ) × Iw => ((p.1 : ℝ), p.2)) (x := p) (hf p.1 p.2 p.1.2) (by fun_prop)
  have := jct (f := fun (r : Ioi (0 : ℝ)) w => f r w) c fun r => hf.sl r.2
  refine this.congr fun r => ?_
  ext w; exact (mk_e hf r.2 w).symm
end
section
variable {r : ℝ} (w : Iw) (h : 0 < r)
include h
lemma Fs_j (i : Fin 6) : ContinuousAt (fun p : ℝ × Iw => Fs p.2 p.1 i) (r, w) := by
  have a : ContinuousAt (fun p : ℝ × Iw => Fs w p.1 i) (r, w) := ContinuousAt.comp (g := fun r => Fs w r i) (f := fun p : ℝ × Iw => p.1) (x := (r, w)) (continuousAt_pi.1 ((Fs_ct w).continuousAt (Ioi_mem_nhds h)) i) continuousAt_fst
  have b : Tendsto (fun p : ℝ × Iw => Fs p.2 p.1 i - Fs w p.1 i) (𝓝 (r, w)) (𝓝 0) := by
    have c : ContinuousAt (fun p : ℝ × Iw => 6 * |(p.2 : ℝ) - w| * pp6 i p.1) (r, w) := by
      have : ContinuousAt (fun p : ℝ × Iw => pp6 i p.1) (r, w) := ContinuousAt.comp (g := pp6 i) (f := fun p : ℝ × Iw => p.1) (x := (r, w)) ((p6_c i).continuousAt (Ioi_mem_nhds h)) continuousAt_fst
      exact (by fun_prop : ContinuousAt (fun p : ℝ × Iw => 6 * |(p.2 : ℝ) - w|) (r, w)).mul this
    have c0 : Tendsto (fun p : ℝ × Iw => 6 * |(p.2 : ℝ) - w| * pp6 i p.1) (𝓝 (r, w)) (𝓝 0) := by have := c.tendsto; simpa using this
    refine squeeze_zero_norm' ?_ c0
    filter_upwards [continuousAt_fst.preimage_mem_nhds (Ioi_mem_nhds h)] with p hp; exact Fs_l p.2 w hp i
  have := a.tendsto.add b
  rw [show (fun p : ℝ × Iw => Fs w p.1 i + (Fs p.2 p.1 i - Fs w p.1 i)) = fun p => Fs p.2 p.1 i from funext fun p => by ring, add_zero] at this
  exact this
lemma sr_j {g : ℝ → ℝ} (c : ContinuousAt g r) : ContinuousAt (fun p : ℝ × Iw => g p.1) (r, w) := ContinuousAt.comp (g := g) (f := fun p : ℝ × Iw => p.1) (x := (r, w)) c continuousAt_fst
lemma sg_j {G G' : ℝ → ℝ} (g : ∀ z, z ≠ 0 → HasDerivAt G (G' z) z) : ContinuousAt (fun p : ℝ × Iw => G (p.2 * xx p.1)) (r, w) :=
  ContinuousAt.comp (g := G) (f := fun p : ℝ × Iw => (p.2 : ℝ) * xx p.1) (x := (r, w)) (g _ (lz w.2 h).1.ne').continuousAt ((by fun_prop : ContinuousAt (fun p : ℝ × Iw => (p.2 : ℝ)) (r, w)).mul (sr_j w h (xx_d r).continuousAt))
lemma w_j : ContinuousAt (fun p : ℝ × Iw => (p.2 : ℝ)) (r, w) := by fun_prop
lemma id_j : ContinuousAt (fun p : ℝ × Iw => p.1) (r, w) := continuousAt_fst
lemma Rr_c : ContinuousAt Rr r := continuousAt_id.mul ((rcp ff_cont.continuousAt).pow 2)
lemma qa_c : ContinuousAt qa r := ((rcp ff_cont.continuousAt).pow 7).div (rcp nn_cont.continuousAt) (np r).ne'
lemma q0 : qa r ≠ 0 := by have := qa_b h; linarith
lemma hp_j : ContinuousAt (fun p : ℝ × Iw => hp p.2 p.1 (Fs p.2 p.1)) (r, w) := ((Fs_j w h 0).mul (sg_j w h fun z hz => Sz_d hz)).add ((Fs_j w h 1).mul (sg_j w h fun z hz => Cz_d hz))
lemma hz_j : ContinuousAt (fun p : ℝ × Iw => hz p.2 p.1 (Fs p.2 p.1)) (r, w) := (w_j w h).mul (((Fs_j w h 0).mul (sg_j (G' := fun z => (6 / z ^ 2 - 1) * Sz z) w h fun z hz => Sd_d hz)).add ((Fs_j w h 1).mul (sg_j (G' := fun z => (6 / z ^ 2 - 1) * Cz z) w h fun z hz => Cd_d hz)))
lemma Yt_j : ContinuousAt (fun p : ℝ × Iw => Yt p.2 p.1 (Fs p.2 p.1)) (r, w) := by
  have w0 : (w : ℝ) ^ 2 ≠ 0 := pow_ne_zero _ (by linarith [w.2.1])
  refine (sr_j w h (g := fun r => 2 / (qa r * r ^ 4)) (continuousAt_const.div ((qa_c h).mul (continuousAt_id.pow 4)) (mul_ne_zero (q0 h) (by simp; positivity)))).mul ?_
  exact ((sr_j w h (Rr_c h)).mul (hp_j w h)).add (((Fs_j w h 5).mul (sr_j w h (Er_d h.le).continuousAt)).mul (((w_j w h).pow 2).inv₀ w0))
lemma Xt_j : ContinuousAt (fun p : ℝ × Iw => Xt p.2 p.1 (Fs p.2 p.1)) (r, w) := by
  have R0 : Rr r ≠ 0 := by have := (R_b h).1; linarith
  by_cases hr : r ^ 2 = rr
  · -- at the galaxy's edge ww is still even
    have cw : ContinuousAt ww r := (continuousAt_const.div continuousAt_id h.ne').sub (((continuousAt_const.mul continuousAt_id).mul (rcp psi_ct.continuousAt)).div (rcp ff_cont.continuousAt) (fp r).ne')
    exact (sr_j w h (g := fun r => 1 / (2 * Rr r * r)) (continuousAt_const.div ((continuousAt_const.mul (Rr_c h)).mul continuousAt_id) (mul_ne_zero (mul_ne_zero two_ne_zero R0) h.ne'))).mul ((hz_j w h).add ((sr_j w h (g := fun r => vv r * ww r) (vv_ct.mul cw)).mul (hp_j w h)))
  · exact (sr_j w h (g := fun r => 1 / (2 * Rr r * r)) (continuousAt_const.div ((continuousAt_const.mul (Rr_c h)).mul continuousAt_id) (mul_ne_zero (mul_ne_zero two_ne_zero R0) h.ne'))).mul ((hz_j w h).add ((sr_j w h (g := fun r => vv r * ww r) (vv_ct.mul (ww_d h hr).continuousAt)).mul (hp_j w h)))
lemma ta_j : ContinuousAt (fun p : ℝ × Iw => ta p.2 p.1 (Fs p.2 p.1)) (r, w) := (Yt_j w h).add ((Fs_j w h 2).add ((Fs_j w h 3).div ((id_j w h).pow 5) (by simp; positivity)))
lemma al_j : ContinuousAt (fun p : ℝ × Iw => al p.2 p.1 (Fs p.2 p.1)) (r, w) := (Xt_j w h).add (Fs_j w h 2)
end
/-- the six at the distance squared u: the shape across, how it differs along, the drift, its fall, and what is not balanced -/
noncomputable def sxf (w : ℝ) (r : ℝ) (F : Fin 6 → ℝ) : Fin 6 → ℝ := ![al w r F, ka' w r F, F 2, F 3 / (2 * r ^ 7), F 5 / r ^ 5, F 4]
lemma sxf_j (i : Fin 6) : Jc fun u w => sxf w √u (Fs w √u) i := fun u w h => by
  have s := Real.sqrt_pos.2 h
  have go : ∀ {g : ℝ × Iw → ℝ}, ContinuousAt g (√u, w) → ContinuousAt (fun p : ℝ × Iw => g (√p.1, p.2)) (u, w) := fun {g} c =>
    ContinuousAt.comp (g := g) (f := fun p : ℝ × Iw => (√p.1, p.2)) (x := (u, w)) c (by fun_prop)
  refine go (g := fun p => sxf p.2 p.1 (Fs p.2 p.1) i) ?_
  fin_cases i
  · exact al_j w s
  · exact ((ta_j w s).sub (al_j w s)).div ((id_j w s).pow 2) (by simp; positivity)
  · exact Fs_j w s 2
  · exact (Fs_j w s 3).div (continuousAt_const.mul ((id_j w s).pow 7)) (by simp; positivity)
  · exact (Fs_j w s 5).div ((id_j w s).pow 5) (by simp; positivity)
  · exact Fs_j w s 4
/-- the wave, for all w at once -/
noncomputable def Vv (u : ℝ) (i : Fin 6) : Al := mk (sxf_j i) u
lemma Vv_e {u : ℝ} (h : 0 < u) (i : Fin 6) (w : Iw) : Vv u i w = sxf w √u (Fs w √u) i := mk_e _ h w
lemma Vv_ct (i : Fin 6) : ContinuousOn (fun u => Vv u i) (Ioi 0) := mk_ct _
end LCC17
