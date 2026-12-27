import LCC18_Flat1
import LCC15_Rate2
/-! Tools for the rates in a world made of flat sheets with straight axes: the mean length along the sheets and psi as fields, how the lengths grow, and the slope of the bending's parts. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC18.Rate
open LCC1 LCC2 LCC3 LCC13 LCC15 LCC18
open LCC15.Rate (pt_t pt_x d_t d_x lane_pt' Fl' stay aa a0 a_sq a_c2 a_d hpos)
open LCC9 (Glued cube)
open LCC10 (Shape Real3 up L3 Fl ga qi sD)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
/-- a shape with straight axes -/
noncomputable def tri (x y z : ℝ) : Shape := fun i j => if i = j then ![x, y, z] i else 0
/-- the mean length along the sheets, as a field -/
noncomputable def bb (S : Story k) (e : Event) : ℝ := side S e
/-- how much faster it grows across than along on the mean, a third of it; half the difference of the two rates along the sheets -/
noncomputable def ss (S : Story k) (e : Event) : ℝ := (S.mb e 0 0 - (S.mb e 1 1 + S.mb e 2 2) / 2) / 3
noncomputable def zs (S : Story k) (e : Event) : ℝ := (S.mb e 1 1 - S.mb e 2 2) / 2

section one
variable (M : Motion w K J A S) (F : Sheets K J S) {e : Event} (he : e 0 ∈ J)
include M he
lemma b0 : 0 < bb S e := side_pos M he
lemma b_c2 : ContDiffAt ℝ 2 (bb S) e := by
  have p := mul_pos (h_pos M he 1) (h_pos M he 2)
  exact (((M.h2 he 1 1).mul (M.h2 he 2 2)).sqrt p.ne').sqrt (Real.sqrt_pos.2 p).ne'
lemma b_d : DifferentiableAt ℝ (bb S) e := (b_c2 M he).differentiableAt (by simp)
include F
omit M in
lemma h_tri : S.h e = tri (S.h e 0 0) (S.h e 1 1) (S.h e 2 2) := h_diag F he
lemma q_tri : S.q e = tri (1 / S.h e 0 0) (1 / S.h e 1 1) (1 / S.h e 2 2) := q_diag M F he
lemma root_ab : S.root e = aa S e * bb S e ^ 2 := by
  have a := a0 M he; have b := b0 M he
  unfold Story.root; rw [det_diag F he, a_sq M he, ← side_four M he, show aa S e ^ 2 * side S e ^ 4 = (aa S e * bb S e ^ 2) ^ 2 by unfold bb; ring, Real.sqrt_sq (by positivity)]
omit M in
lemma sq_side (u : Space) (u1 : u 1 = 0) (u2 : u 2 = 0) : LCC13.sq (S.h e) u = S.h e 0 0 * u 0 ^ 2 := by
  rw [h_tri F he]; unfold LCC13.sq; simp [Fin.sum_univ_three, u1, u2, tri]; ring
end one

section jets
variable (oJ : IsOpen J) (M : Motion w K J A S) (F : Sheets K J S)
include F
lemma a_fl : Fl' J (aa S) := fun e he => by unfold aa; rw [F.shape e he]
lemma b_fl : Fl' J (bb S) := fun e he => by unfold bb side; rw [F.shape e he]
lemma z_fl : Fl' J (wave S) := fun e he => by unfold wave; rw [F.shape e he]
lemma n_fl : Fl' J S.N := F.clock
lemma y_fl : Fl' J S.Y := fun e he => by unfold Story.Y; rw [F.clock e he, (F.push e he).1]
include oJ M
/-- the bending -/
lemma mb_flat {e : Event} (he : e 0 ∈ J) : (∀ i j, i ≠ j → S.mb e i j = 0) ∧ ∀ i, S.mb e i i = (sD S.h e 0 i i / (2 * S.h e i i) - S.sig e) / S.N e := by
  have n := (M.N.2 e he).ne'
  have u : ∀ i j, up (S.q e) (fun i j => sD S.h e 0 i j / 2) i j = ![1 / S.h e 0 0, 1 / S.h e 1 1, 1 / S.h e 2 2] i * (sD S.h e 0 i j / 2) := fun i j => by
    rw [q_diag M F he]; unfold up; simp
  have o := (sD_flat oJ F he).1 0
  have g : ∀ i, ![1 / S.h e 0 0, 1 / S.h e 1 1, 1 / S.h e 2 2] i = 1 / S.h e i i := fun i => by fin_cases i <;> rfl
  refine ⟨fun i j h => ?_, fun i => ?_⟩
  · rw [mb_eq M he]; unfold Story.U; rw [u, o i j h]; simp [h]
  · have p := (h_pos M he i).ne'
    rw [mb_eq M he]; unfold Story.U; rw [u, g]; simp; field_simp
/-- how each length squared grows -/
lemma h_t {e : Event} (he : e 0 ∈ J) (i : Fin 3) : sD S.h e 0 i i = 2 * S.h e i i * (S.N e * S.mb e i i + S.sig e) := by
  have p := (h_pos M he i).ne'; have n := (M.N.2 e he).ne'
  rw [(mb_flat oJ M F he).2 i]; field_simp; ring
lemma a_t {e : Event} (he : e 0 ∈ J) : D 0 (aa S) e = aa S e * (S.N e * S.mb e 0 0 + S.sig e) := by
  have a := a0 M he
  have l := (D_line ((M.h2 he 0 0).differentiableAt (by simp)) 0).sqrt (by simpa using (h_pos M he 0).ne')
  have u := (D_line (a_d M he) 0).unique l
  rw [u, show D 0 (fun z => S.h z 0 0) e = _ from h_t oJ M F he 0]
  simp only [zero_smul, add_zero]
  rw [show √(S.h e 0 0) = aa S e from rfl, a_sq M he]; field_simp
/-- log b and psi grow by the mean of the two rates along the sheets and by half their difference -/
lemma logb_t {e : Event} (he : e 0 ∈ J) : D 0 (fun z => Real.log (side S z)) e = S.N e * (S.mb e 1 1 + S.mb e 2 2) / 2 + S.sig e := by
  have p1 := (h_pos M he 1).ne'; have p2 := (h_pos M he 2).ne'
  rw [(log_D oJ M he 0).1, h_t oJ M F he, h_t oJ M F he]; field_simp; ring
lemma wave_t {e : Event} (he : e 0 ∈ J) : D 0 (wave S) e = S.N e * zs S e := by
  have p1 := (h_pos M he 1).ne'; have p2 := (h_pos M he 2).ne'
  unfold zs; rw [(log_D oJ M he 0).2, h_t oJ M F he, h_t oJ M F he]; field_simp; ring
lemma b_t {e : Event} (he : e 0 ∈ J) : D 0 (bb S) e = bb S e * (S.N e * (S.mb e 1 1 + S.mb e 2 2) / 2 + S.sig e) := by
  have b := (b0 M he).ne'
  have l := (D_line (b_d M he) 0).log (by simpa using b)
  have u := (D_line ((log_c2 oJ M he).1.differentiableAt (by simp)) 0).unique l
  rw [logb_t oJ M F he] at u
  simp only [zero_smul, add_zero] at u
  rw [u]; field_simp
lemma grow_flat {e : Event} (_ : e 0 ∈ J) : S.grow e = S.mb e 0 0 + S.mb e 1 1 + S.mb e 2 2 := by rw [grow_tr, Fin.sum_univ_three]
lemma mb0_ss {e : Event} (he : e 0 ∈ J) : S.mb e 0 0 = S.grow e / 3 + 2 * ss S e := by rw [grow_flat oJ M F he]; unfold ss; ring
lemma mb1_ss {e : Event} (he : e 0 ∈ J) : S.mb e 1 1 = S.grow e / 3 - ss S e + zs S e := by rw [grow_flat oJ M F he]; unfold ss zs; ring
lemma mb2_ss {e : Event} (he : e 0 ∈ J) : S.mb e 2 2 = S.grow e / 3 - ss S e - zs S e := by rw [grow_flat oJ M F he]; unfold ss zs; ring
/-- the uneven growths are told by time and height -/
lemma mb_fl {e : Event} (he : e 0 ∈ J) (i j : Fin 3) : S.mb e i i - S.mb e j j = S.mb (lane e) i i - S.mb (lane e) j j := by
  have he' : (lane e) 0 ∈ J := he
  have n := (M.N.2 e he).ne'
  rw [(mb_flat oJ M F he).2, (mb_flat oJ M F he).2, (mb_flat oJ M F he').2, (mb_flat oJ M F he').2, th_sD F oJ e he, ← F.shape e he, ← F.clock e he]; field_simp; ring
lemma ss_fl : Fl' J (ss S) := fun e he => by have a := mb_fl oJ M F he 0 1; have b := mb_fl oJ M F he 0 2; unfold ss; linarith
lemma zs_fl : Fl' J (zs S) := fun e he => by have a := mb_fl oJ M F he 1 2; unfold zs; linarith
end jets
end LCC18.Rate
