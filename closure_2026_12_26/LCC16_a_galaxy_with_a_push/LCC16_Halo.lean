import LCC16_Turn
/-! The ripple around the galaxy: calm charge in the shell turns about the third axis and drags the slices' drift along. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC16
open LCC1 LCC2 LCC3 LCC14
open LCC4 (HasD D_near D_comm)
open LCC9 (stiff door carry dir lap grad spread)
open LCC10 (hmul one Shape)
set_option linter.unusedSectionVars false
variable {u : ℝ} {e : Event} {F F1 : ℝ → ℝ}

/-- how fast the slices drift, as a function of u: even around u = 5/2, nothing near the shell's edges -/
noncomputable def knob2 : ContDiffBump (5 / 2 : ℝ) := ⟨1 / 2, 1, by norm_num, by norm_num⟩
noncomputable def w0 (u : ℝ) : ℝ := knob2 u
noncomputable def w1 : ℝ → ℝ := deriv w0
noncomputable def qq (u : ℝ) : ℝ := -2 * w1 u * (ff u ^ 7 / (2 * nn u) / 4)
noncomputable def qq1 : ℝ → ℝ := deriv qq
/-- how fast matter turns -/
noncomputable def th (u : ℝ) : ℝ := -w0 u - (mo u * w0 u + 2 * (5 * qq u + 2 * u * qq1 u) * (nn u / ff u ^ 5)) / mc u
lemma w0_cd : ContDiff ℝ ∞ w0 := knob2.contDiff
lemma w1_cd : ContDiff ℝ ∞ w1 := (contDiff_infty_iff_deriv.1 w0_cd).2
lemma w0_d (u : ℝ) : HasDerivAt w0 (w1 u) u := (w0_cd.differentiable (by simp) u).hasDerivAt
lemma w0_off (h : u ∉ Icc (3 / 2 : ℝ) (7 / 2)) : w0 u = 0 := knob2.zero_of_le_dist (by
  rw [Real.dist_eq]; change (1 : ℝ) ≤ _
  by_contra q; obtain ⟨a, b⟩ := abs_lt.1 (not_le.1 q); exact h ⟨by linarith, by linarith⟩)
lemma off_near {P : ℝ → Prop} (h : ∀ u ∉ Icc (3 / 2 : ℝ) (7 / 2), P u) (hu : u ∉ Icc (3 / 2 : ℝ) (7 / 2)) : ∀ᶠ v in 𝓝 u, P v := by
  filter_upwards [isClosed_Icc.isOpen_compl.mem_nhds hu] with v hv; exact h v hv
lemma d_off (h : ∀ u ∉ Icc (3 / 2 : ℝ) (7 / 2), F u = 0) (hu : u ∉ Icc (3 / 2 : ℝ) (7 / 2)) : deriv F u = 0 := by
  rw [(show F =ᶠ[𝓝 u] fun _ => 0 from off_near h hu).deriv_eq]; simp
lemma w1_off (h : u ∉ Icc (3 / 2 : ℝ) (7 / 2)) : w1 u = 0 := d_off (fun _ => w0_off) h
lemma qq_off (h : u ∉ Icc (3 / 2 : ℝ) (7 / 2)) : qq u = 0 := by unfold qq; rw [w1_off h]; ring
lemma qq1_off (h : u ∉ Icc (3 / 2 : ℝ) (7 / 2)) : qq1 u = 0 := d_off (fun _ => qq_off) h
lemma th_off (h : u ∉ Icc (3 / 2 : ℝ) (7 / 2)) : th u = 0 := by unfold th; rw [w0_off h, qq_off h, qq1_off h]; simp
/-- smooth in the shell and nothing outside: smooth -/
lemma ring_cd (h : ∀ u ∈ Ioo (1 : ℝ) 4, ContDiffAt ℝ ∞ F u) (o : ∀ u ∉ Icc (3 / 2 : ℝ) (7 / 2), F u = 0) : ContDiff ℝ ∞ F := contDiff_iff_contDiffAt.2 fun u => by
  by_cases q : u ∈ Icc (3 / 2 : ℝ) (7 / 2)
  · exact h u ⟨by linarith [q.1], by linarith [q.2]⟩
  · exact contDiffAt_const.congr_of_eventuallyEq (f := fun _ => (0 : ℝ)) (off_near o q)
lemma in_r (h : u ∈ Ioo (1 : ℝ) 4) : u ≠ rr := (h.2.trans rr4).ne
lemma mo_sh (h : u ∈ Ioo (1 : ℝ) 4) : ContDiffAt ℝ ∞ mo u := mo_cd (shell_off h.1 h.2) (by linarith [h.1])
lemma mc_sh (h : u ∈ Ioo (1 : ℝ) 4) : ContDiffAt ℝ ∞ mc u := mc_cd h.1.ne' h.2.ne
lemma mc_p (h : u ∈ Ioo (1 : ℝ) 4) : 0 < mc u := ga0.trans_le (mc_shell h.1.le h.2)
lemma nn_p (h : u ∈ Ioo (1 : ℝ) 4) : 0 < nn u := nn_pos (by linarith [h.1])
lemma qq_cd : ContDiff ℝ ∞ qq := ring_cd (fun u h => (contDiffAt_const.mul w1_cd.contDiffAt).mul ((((ff_cd (in_r h)).pow 7).div (contDiffAt_const.mul (nn_cd (in_r h))) (by have := nn_p h; positivity)).div_const 4)) fun u => qq_off
lemma qq_d (u : ℝ) : HasDerivAt qq (qq1 u) u := (qq_cd.differentiable (by simp) u).hasDerivAt
lemma qq1_cd : ContDiff ℝ ∞ qq1 := (contDiff_infty_iff_deriv.1 qq_cd).2
lemma th_cd : ContDiff ℝ ∞ th := ring_cd (fun u h => w0_cd.contDiffAt.neg.sub ((((mo_sh h).mul w0_cd.contDiffAt).add ((contDiffAt_const.mul ((contDiffAt_const.mul qq_cd.contDiffAt).add ((contDiffAt_const.mul contDiffAt_id).mul qq1_cd.contDiffAt))).mul
    ((nn_cd (in_r h)).div ((ff_cd (in_r h)).pow 5) (pow_ne_zero _ (ff_pos u).ne')))).div (mc_sh h) (mc_p h).ne')) fun u => th_off
lemma th_eq (h : u ∈ Ioo (1 : ℝ) 4) : 2 * (5 * qq u + 2 * u * qq1 u) + (mo u * (ff u ^ 5 / nn u) * w0 u + mc u * (ff u ^ 5 / nn u) * (th u + w0 u)) = 0 := by
  have a := (mc_p h).ne'; have b := (nn_p h).ne'; have c := (ff_pos u).ne'
  unfold th; field_simp; ring

/-! ### turning about the third axis -/
/-- the way things turn, part l; and its slope along i -/
noncomputable def ax (l : Fin 3) (z : Event) : ℝ := ![-(z 2), z 1, 0] l
def Jx' (l i : Fin 3) : ℝ := ![![0, -1, 0], ![1, 0, 0], ![0, 0, 0]] l i
lemma ax_eq (l : Fin 3) (z : Event) : axle (place z) l = ax l z := by fin_cases l <;> rfl
lemma ax_x (l i : Fin 3) (e : Event) : HasD i.succ (ax l) (Jx' l i) e := by
  fin_cases l
  · have := (co i.succ 2 e).cmul (-1)
    refine ⟨?_, ?_⟩
    · exact (this.d.congr_of_eventuallyEq (.of_forall fun z => show -(z 2) = -1 * z 2 by ring))
    · refine Eq.trans ?_ (this.v.trans ?_)
      · exact D_near (.of_forall fun z => show -(z 2) = -1 * z 2 by ring) _
      · fin_cases i <;> simp [Jx', Fin.ext_iff]
  · have := co i.succ 1 e
    refine ⟨this.d, this.v.trans ?_⟩; fin_cases i <;> simp [Jx', Fin.ext_iff]
  · refine ⟨(HasD.const (c := i.succ) (e := e) 0).d, (HasD.const (c := i.succ) (e := e) 0).v.trans ?_⟩; fin_cases i <;> rfl
lemma ax_t (l : Fin 3) (e : Event) : HasD 0 (ax l) 0 e := by
  fin_cases l
  · have := (co 0 2 e).cmul (-1)
    refine ⟨this.d.congr_of_eventuallyEq (.of_forall fun z => show -(z 2) = -1 * z 2 by ring), ?_⟩
    refine Eq.trans (D_near (.of_forall fun z => show -(z 2) = -1 * z 2 by ring) _) (this.v.trans ?_); simp
  · have := co 0 1 e; refine ⟨this.d, this.v.trans ?_⟩; simp
  · exact HasD.const 0
lemma ax_cd (l : Fin 3) : ContDiff ℝ ∞ (ax l) := by
  fin_cases l
  · exact (by fun_prop : ContDiff ℝ ∞ fun z : Event => -(z 2))
  · exact (by fun_prop : ContDiff ℝ ∞ fun z : Event => z 1)
  · exact contDiff_const
/-- across: what turns runs across the way out -/
lemma ax_out (e : Event) : ∑ i : Fin 3, place e i * ax i e = 0 := by
  rw [Fin.sum_univ_three]; change e 1 * -(e 2) + e 2 * e 1 + e 3 * 0 = 0; ring
lemma sp_x (i l : Fin 3) (e : Event) : HasD i.succ (fun z => place z l) (if l = i then 1 else 0) e := by
  have := co i.succ l.succ e; simp only [Fin.succ_inj] at this; exact this
lemma sp_t (l : Fin 3) (e : Event) : HasD 0 (fun z => place z l) 0 e := by
  have := co 0 l.succ e; rw [ite_eq_right (Fin.succ_ne_zero l)] at this; exact this
lemma turn_x (h : HasDerivAt F (F1 (far2 e)) (far2 e)) (l i : Fin 3) : HasD i.succ (fun z => F (far2 z) * ax l z) (2 * F1 (far2 e) * place e i * ax l e + F (far2 e) * Jx' l i) e := by
  have := hmul (rnd_D h i) (ax_x l i e); refine ⟨this.d, this.v.trans ?_⟩; ring
lemma turn_div (h : HasDerivAt F (F1 (far2 e)) (far2 e)) : ∑ i : Fin 3, D i.succ (fun z => F (far2 z) * ax i z) e = 0 := by
  have k : ∑ i, (2 * F1 (far2 e) * place e i * ax i e + F (far2 e) * Jx' i i) = 2 * F1 (far2 e) * (∑ i, place e i * ax i e) + F (far2 e) * ∑ i, Jx' i i := by simp only [Finset.mul_sum, ← Finset.sum_add_distrib, mul_assoc]
  rw [Finset.sum_congr rfl fun i _ => (turn_x h i i).v, k, ax_out, Fin.sum_univ_three]; simp [Jx']
/-- the spread of a shear of this kind runs round again -/
lemma shear_div (h : HasDerivAt F (F1 (far2 e)) (far2 e)) (l : Fin 3) : ∑ i : Fin 3, D i.succ (fun z => F (far2 z) * (place z i * ax l z + place z l * ax i z)) e = (5 * F (far2 e) + 2 * far2 e * F1 (far2 e)) * ax l e := by
  have one : ∀ i : Fin 3, D i.succ (fun z => F (far2 z) * (place z i * ax l z + place z l * ax i z)) e
      = 2 * F1 (far2 e) * place e i * (place e i * ax l e + place e l * ax i e) + F (far2 e) * (ax l e + place e i * Jx' l i + ((if l = i then 1 else 0) * ax i e + place e l * Jx' i i)) := fun i => by
    have := hmul (rnd_D h i) ((hmul (sp_x i i e) (ax_x l i e)).add (hmul (sp_x i l e) (ax_x i i e)))
    rw [this.v, ite_eq_left rfl]; ring
  have o := ax_out e
  have n : far2 e = ∑ i, place e i * place e i := nsq _
  rw [Finset.sum_congr rfl fun i _ => one i]
  generalize F1 (far2 e) = p; generalize F (far2 e) = q; rw [n]
  rw [Fin.sum_univ_three] at o ⊢; rw [Fin.sum_univ_three]
  have r : place e 0 = e 1 ∧ place e 1 = e 2 ∧ place e 2 = e 3 := ⟨rfl, rfl, rfl⟩
  have a : ax 0 e = -(e 2) ∧ ax 1 e = e 1 ∧ ax 2 e = 0 := ⟨rfl, rfl, rfl⟩
  fin_cases l
  · simp [r, a, Jx']; ring
  · simp [r, a, Jx']; ring
  · simp [r, a, Jx']; ring

/-! ### the ripple -/
noncomputable def gr : Rip 2 where
  a _ := 0
  d _ := 0
  s _ := 0
  b e := w0 (far2 e) • axle (place e)
  l _ := 0
  u _ := 0
  p _ := 0
  x := ![fun _ => 0, fun e => (e 0 * th (far2 e)) • axle (place e)]
lemma gr_b (l : Fin 3) (z : Event) : gr.b z l = w0 (far2 z) * ax l z := by change w0 (far2 z) * axle (place z) l = _; rw [ax_eq]
lemma gr_x (l : Fin 3) (z : Event) : gr.x 1 z l = z 0 * th (far2 z) * ax l z := by change z 0 * th (far2 z) * axle (place z) l = _; rw [ax_eq]
lemma gr_x0 (z : Event) : gr.x 0 z = 0 := rfl
lemma gr_sb (e : Event) : spread gr.b e = 0 := by
  unfold LCC9.spread; simp only [gr_b]; exact turn_div (w0_d _)
lemma gr_tw (z : Event) (i l : Fin 3) : twist gr z i l = -2 * w1 (far2 z) * (place z i * ax l z + place z l * ax i z) := by
  have J : Jx' l i + Jx' i l = 0 := by fin_cases i <;> fin_cases l <;> simp [Jx']
  unfold twist; rw [gr_sb]; simp only [gr_b]
  rw [(turn_x (w0_d _) l i).v, (turn_x (w0_d _) i l).v, show D 0 (fun z => gr.s z i l) z = 0 from D00 0]
  have o : LCC10.one i l 0 = 0 := by unfold LCC10.one; simp
  rw [o]; linear_combination (-w0 (far2 z)) * J
lemma x1_t (l : Fin 3) (e : Event) : HasD 0 (fun z => z 0 * th (far2 z) * ax l z) (th (far2 e) * ax l e) e := by
  have a := HasD.fn (far2_D0 e) (th_cd.differentiable (by simp) (far2 e)).hasDerivAt
  have := hmul (hmul (co 0 0 e) a) (ax_t l e)
  refine ⟨this.d, this.v.trans ?_⟩; rw [ite_eq_left rfl]; ring
lemma gr_g1 (z : Event) (l : Fin 3) : gait gr 1 z l = (th (far2 z) + w0 (far2 z)) * ax l z := by
  change D 0 (fun z => gr.x 1 z l) z + gr.b z l = _
  simp only [gr_x, gr_b]; rw [(x1_t l z).v]; ring
lemma gr_g0 (z : Event) (l : Fin 3) : gait gr 0 z l = w0 (far2 z) * ax l z := by
  change D 0 (fun _ => (0 : ℝ)) z + gr.b z l = _
  rw [D00, gr_b, zero_add]
/-- what goes round does not change with time -/
lemma st_t (h : ContDiff ℝ ∞ F) {q : Event → ℝ} (hq : HasD 0 q 0 e) : D 0 (fun z => F (far2 z) * q z) e = 0 := by
  have := hmul (HasD.fn (far2_D0 e) (h.differentiable (by simp) (far2 e)).hasDerivAt) hq
  rw [this.v]; ring
lemma gr_far (h : place e ∉ {x : Space | ‖x‖ ^ 2 ∈ Icc (3 / 2 : ℝ) (7 / 2)}) : gr.b e = 0 ∧ ∀ j, gr.x j e = 0 := by
  have h' : far2 e ∉ Icc (3 / 2 : ℝ) (7 / 2) := h
  refine ⟨by change w0 (far2 e) • axle (place e) = 0; rw [w0_off h', zero_smul], fun j => ?_⟩
  fin_cases j
  · rfl
  · change (e 0 * th (far2 e)) • axle (place e) = 0; rw [th_off h', mul_zero, zero_smul]
lemma b_cd : ContDiff ℝ ∞ gr.b := sm_vec fun l => by simp only [gr_b]; exact (w0_cd.comp far2_cd).mul (ax_cd l)
lemma x_cd (j : Fin 2) : ContDiff ℝ ∞ (gr.x j) := by
  fin_cases j
  · exact contDiff_const
  · exact sm_vec fun l => by
      change ContDiff ℝ ∞ fun z => gr.x 1 z l
      simp only [gr_x]; exact ((by fun_prop : ContDiff ℝ ∞ fun z : Event => z 0).mul (th_cd.comp far2_cd)).mul (ax_cd l)
lemma vec_i {p : Event → Space} (h : ContDiff ℝ ∞ p) (i : Fin 3) : ContDiff ℝ ∞ fun e => p e i := (at3 i).contDiff.comp h
theorem gr_fair : Fair gz univ gr := by
  have o := isOpen_univ (X := ℝ)
  exact ⟨k00 o, k00 o, Soft.sm o contDiff_const, Soft.sm o b_cd, s00 o, k00 o, j00 o, fun j => jsm o (x_cd j), fun j => jsm o (sm_vec fun i => D_cd (vec_i (x_cd j) i) 0), fun _ _ _ _ => rfl, fun _ _ => Finset.sum_const_zero⟩
end LCC16
