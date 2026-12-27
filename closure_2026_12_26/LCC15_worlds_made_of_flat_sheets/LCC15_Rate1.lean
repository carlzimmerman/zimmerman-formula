import LCC15_Flat
import LCC13_Two6
/-! Tools for the rates in a world made of flat sheets: lines in time and height, lengths a and b as fields, the diagonal shape and what follows from it. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC15.Rate
open LCC1 LCC2 LCC3 LCC13 LCC15
open LCC9 (Glued cube)
open LCC10 (Shape Real3 up L3 Fl ga qi sD)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}

/-! ### lines -/
lemma pt_t (t x : ℝ) : HasDerivAt (fun s => pt s x) (Pi.single 0 1 : Event) t := by
  refine hasDerivAt_pi.2 fun c => ?_
  refine Fin.cases ?_ (fun i => ?_) c
  · simpa [pt] using hasDerivAt_id' t
  · simpa [pt] using hasDerivAt_const t (if i = 0 then x else 0)
lemma pt_x (t x : ℝ) : HasDerivAt (fun y => pt t y) (Pi.single 1 1 : Event) x := by
  refine hasDerivAt_pi.2 fun c => ?_
  refine Fin.cases ?_ (fun i => ?_) c
  · simpa [pt] using hasDerivAt_const x t
  · fin_cases i
    · exact hasDerivAt_id' x
    · exact hasDerivAt_const x 0
    · exact hasDerivAt_const x 0
lemma d_t {f : Event → ℝ} {t x : ℝ} (h : DifferentiableAt ℝ f (pt t x)) : HasDerivAt (fun s => f (pt s x)) (D 0 f (pt t x)) t := h.hasFDerivAt.comp_hasDerivAt t (pt_t t x)
lemma d_x {f : Event → ℝ} {t x : ℝ} (h : DifferentiableAt ℝ f (pt t x)) : HasDerivAt (fun y => f (pt t y)) (D 1 f (pt t x)) x := h.hasFDerivAt.comp_hasDerivAt x (pt_x t x)
lemma pt_cont (t : ℝ) : Continuous fun x => pt t x := continuous_iff_continuousAt.2 fun x => (pt_x t x).continuousAt
lemma pt_zero (s : ℝ) : pt s 0 = Fin.cons s 0 := by funext c; refine Fin.cases rfl (fun i => ?_) c; simp [pt]
lemma lane_c (e : Event) : lane (lane e) = lane e := rfl
lemma lane_pt' (s x : ℝ) : lane (pt s x) = pt s x := rfl
/-- lanes and lines -/
lemma la0 (e : Event) : lane e 0 = e 0 := rfl
lemma la1 (e : Event) : lane e 1 = e 1 := rfl
lemma la2 (e : Event) : lane e 2 = 0 := rfl
lemma la3 (e : Event) : lane e 3 = 0 := rfl
lemma lane0 (e : Event) (r : ℝ) : lane (e + r • (Pi.single 0 1 : Event)) = lane e + r • (Pi.single 0 1 : Event) := by
  funext c; fin_cases c <;> simp [la0, la1, la2, la3, Pi.single_apply]
lemma lane1 (e : Event) (r : ℝ) : lane (e + r • (Pi.single 1 1 : Event)) = lane e + r • (Pi.single 1 1 : Event) := by
  funext c; fin_cases c <;> simp [la0, la1, la2, la3, Pi.single_apply]
lemma lane2 (e : Event) (r : ℝ) {i : Fin 3} (h : i ≠ 0) : lane (e + r • (Pi.single i.succ 1 : Event)) = lane e := by
  have h1 : (1 : Fin 4) ≠ i.succ := fun q => h (Fin.succ_injective _ q.symm)
  funext c; fin_cases c <;> simp [la0, la1, la2, la3, h1]

/-- told by time and height alone, at the times J -/
def Fl' (J : Set ℝ) (f : Event → ℝ) : Prop := ∀ e, e 0 ∈ J → f e = f (lane e)
lemma stay {e : Event} (oJ : IsOpen J) (he : e 0 ∈ J) (c : Fin 4) : ∀ᶠ r in 𝓝 (0 : ℝ), (e + r • (Pi.single c 1 : Event)) 0 ∈ J := by
  have q : ContinuousAt (fun r : ℝ => (e + r • (Pi.single c 1 : Event)) 0) 0 := by fun_prop
  exact q.eventually (by simpa using oJ.mem_nhds he)
section
variable {f : Event → ℝ} (oJ : IsOpen J) (h : Fl' J f) (d : ∀ e, e 0 ∈ J → DifferentiableAt ℝ f e)
include oJ h d
lemma Fl'.D0 : Fl' J (D 0 f) := fun e he => (D_line (d e he) 0).unique ((D_line (e := lane e) (d (lane e) he) 0).congr_of_eventuallyEq ((stay oJ he 0).mono fun r hr => by show f _ = f _; rw [h _ hr, lane0]))
lemma Fl'.D1 : Fl' J (D 1 f) := fun e he => (D_line (d e he) 1).unique ((D_line (e := lane e) (d (lane e) he) 1).congr_of_eventuallyEq ((stay oJ he 1).mono fun r hr => by show f _ = f _; rw [h _ hr, lane1]))
lemma Fl'.D2 {i : Fin 3} (hi : i ≠ 0) {e : Event} (he : e 0 ∈ J) : D i.succ f e = 0 := (D_line (d e he) i.succ).unique ((hasDerivAt_const (0 : ℝ) (f (lane e))).congr_of_eventuallyEq ((stay oJ he i.succ).mono fun r hr => by show f _ = f _; rw [h _ hr, lane2 _ _ hi]))
end

/-! ### lengths as fields -/
noncomputable def aa (S : Story k) (e : Event) : ℝ := √(S.h e 0 0)
noncomputable def bb (S : Story k) (e : Event) : ℝ := √(S.h e 1 1)

section one
variable (M : Motion w K J A S) (F : Flat K J S) {e : Event} (he : e 0 ∈ J)
include M he
lemma hpos (i : Fin 3) : 0 < S.h e i i := by simpa using (M.h.2 e he).diag_pos (i := i)
lemma a0 : 0 < aa S e := Real.sqrt_pos.2 (hpos M he 0)
lemma b0 : 0 < bb S e := Real.sqrt_pos.2 (hpos M he 1)
lemma a_sq : S.h e 0 0 = aa S e ^ 2 := (Real.sq_sqrt (hpos M he 0).le).symm
lemma b_sq : S.h e 1 1 = bb S e ^ 2 := (Real.sq_sqrt (hpos M he 1).le).symm
lemma a_c2 : ContDiffAt ℝ 2 (aa S) e := (M.h2 he 0 0).sqrt (hpos M he 0).ne'
lemma b_c2 : ContDiffAt ℝ 2 (bb S) e := (M.h2 he 1 1).sqrt (hpos M he 1).ne'
lemma a_d : DifferentiableAt ℝ (aa S) e := (a_c2 M he).differentiableAt (by simp)
lemma b_d : DifferentiableAt ℝ (bb S) e := (b_c2 M he).differentiableAt (by simp)
include F
lemma h_diag : S.h e = fun i j => if i = j then (if i = 0 then aa S e ^ 2 else bb S e ^ 2) else 0 := by
  have r := F.round e he
  have a := a_sq M he; have b := b_sq M he
  funext i j
  by_cases h : i = j
  · subst h; fin_cases i
    · simpa using a
    · simpa using b
    · simpa using r.1.symm.trans b
  · rw [ite_eq_right h]; exact r.2 i j h
lemma q_diag : S.q e = fun i j => if i = j then (if i = 0 then 1 / aa S e ^ 2 else 1 / bb S e ^ 2) else 0 := by
  have a := (a0 M he).ne'; have b := (b0 M he).ne'
  have H := h_diag M F he
  funext i j
  have q := qh M he i j
  rw [H] at q; simp only [Fin.sum_univ_three] at q
  fin_cases i <;> fin_cases j <;> simp at q ⊢ <;> first | (field_simp; exact q) | simpa [a, b] using q
lemma root_flat : S.root e = aa S e * bb S e ^ 2 := by
  have a := a0 M he; have b := b0 M he
  unfold Story.root; rw [h_diag M F he, Matrix.det_fin_three]
  rw [show aa S e * bb S e ^ 2 = √((aa S e * bb S e ^ 2) ^ 2) from (Real.sqrt_sq (by positivity)).symm]
  congr 1; simp; ring
lemma sq_flat (u : Space) (u1 : u 1 = 0) (u2 : u 2 = 0) : LCC13.sq (S.h e) u = aa S e ^ 2 * u 0 ^ 2 := by
  rw [h_diag M F he]; unfold LCC13.sq; simp [Fin.sum_univ_three, u1, u2]; ring
end one

section jets
variable (oJ : IsOpen J) (M : Motion w K J A S) (F : Flat K J S) 
include F
omit F in
lemma fl_of {f : Event → ℝ} (g : Shape → ℝ) (h : ∀ e, e 0 ∈ J → S.h e = S.h (lane e)) (q : ∀ e, f e = g (S.h e)) : Fl' J f := fun e he => by rw [q, q, h e he]
lemma a_fl : Fl' J (aa S) := fun e he => by unfold aa; rw [F.shape e he]
lemma b_fl : Fl' J (bb S) := fun e he => by unfold bb; rw [F.shape e he]
lemma n_fl : Fl' J S.N := F.clock
lemma y_fl : Fl' J S.Y := fun e he => by unfold Story.Y; rw [F.clock e he, (F.push e he).1]
include oJ M
/-- the shape's slopes -/
lemma s_diag {e : Event} (he : e 0 ∈ J) (c : Fin 4) : sD S.h e c = fun i j => if i = j then (if i = 0 then 2 * aa S e * D c (aa S) e else 2 * bb S e * D c (bb S) e) else 0 := by
  have key : ∀ {f : Event → ℝ} (_ : DifferentiableAt ℝ f e), D c (fun z => f z ^ 2) e = 2 * f e * D c f e := fun {f} h => by
    rw [show (fun z => f z ^ 2) = fun z => f z * f z from funext fun z => by ring, D_mul h h]; ring
  funext i j
  have : sD S.h e c i j = D c (fun z => if i = j then (if i = 0 then aa S z ^ 2 else bb S z ^ 2) else 0) e := close oJ (fun z hz => by rw [h_diag M F hz]) he c
  rw [this]
  by_cases h : i = j
  · simp only [h, ite_true]
    by_cases h0 : j = 0
    · simp only [h0, ite_true]; exact key (a_d M he)
    · simp only [h0, ite_false]; exact key (b_d M he)
  · simp only [h, ite_false]; exact D_none _ _
/-- no slope along the sheets -/
lemma s_none {e : Event} (he : e 0 ∈ J) {i : Fin 3} (hi : i ≠ 0) : D i.succ (aa S) e = 0 ∧ D i.succ (bb S) e = 0 :=
  ⟨(a_fl F).D2 oJ (fun _ h => a_d M h) hi he, (b_fl F).D2 oJ (fun _ h => b_d M h) hi he⟩
/-- the bending -/
lemma mb_flat {e : Event} (he : e 0 ∈ J) : S.mb e = fun i j => if i = j then (if i = 0 then (D 0 (aa S) e / aa S e - S.sig e) / S.N e else (D 0 (bb S) e / bb S e - S.sig e) / S.N e) else 0 := by
  have a := (a0 M he).ne'; have b := (b0 M he).ne'; have n := (M.N.2 e he).ne'
  funext i j
  rw [mb_eq M he]; unfold Story.U up; rw [q_diag M F he, s_diag oJ M F he 0]
  simp only [Fin.sum_univ_three]
  fin_cases i <;> fin_cases j <;> simp <;> field_simp
lemma mb_off {e : Event} (he : e 0 ∈ J) {i j : Fin 3} (h : i ≠ j) : S.mb e i j = 0 := by rw [mb_flat oJ M F he]; simp [h]
lemma mb2 {e : Event} (he : e 0 ∈ J) : S.mb e 2 2 = S.mb e 1 1 := by rw [mb_flat oJ M F he]; simp
/-- how the lengths grow -/
lemma a_t {e : Event} (he : e 0 ∈ J) : D 0 (aa S) e = aa S e * (S.N e * S.mb e 0 0 + S.sig e) := by
  have a := (a0 M he).ne'; have n := (M.N.2 e he).ne'
  rw [mb_flat oJ M F he]; simp; field_simp; ring
lemma b_t {e : Event} (he : e 0 ∈ J) : D 0 (bb S) e = bb S e * (S.N e * S.mb e 1 1 + S.sig e) := by
  have a := (b0 M he).ne'; have n := (M.N.2 e he).ne'
  rw [mb_flat oJ M F he]; simp; field_simp; ring
lemma grow_flat {e : Event} (he : e 0 ∈ J) : S.grow e = S.mb e 0 0 + 2 * S.mb e 1 1 := by rw [grow_sum, Fin.sum_univ_three, mb2 oJ M F he]; ring
/-- how much faster across than along, a third of it; it is told by time and height -/
noncomputable def ss (S : Story k) (e : Event) : ℝ := (S.mb e 0 0 - S.mb e 1 1) / 3
lemma ss_fl : Fl' J (ss S) := fun e he => by
  have he' : (lane e) 0 ∈ J := he
  have d1 := (a_fl F).D0 oJ (fun _ h => a_d M h) e he; have d2 := (b_fl F).D0 oJ (fun _ h => b_d M h) e he
  have n := (M.N.2 e he).ne'
  unfold ss; rw [mb_flat oJ M F he, mb_flat oJ M F he']
  simp only [ite_true, one_ne_zero, ite_false]
  rw [← d1, ← d2, ← a_fl F e he, ← b_fl F e he, ← F.clock e he]; field_simp; ring
lemma mb0_ss {e : Event} (he : e 0 ∈ J) : S.mb e 0 0 = S.grow e / 3 + 2 * ss S e := by rw [grow_flat oJ M F he]; unfold ss; ring
lemma mb1_ss {e : Event} (he : e 0 ∈ J) : S.mb e 1 1 = S.grow e / 3 - ss S e := by rw [grow_flat oJ M F he]; unfold ss; ring
end jets
end LCC15.Rate
