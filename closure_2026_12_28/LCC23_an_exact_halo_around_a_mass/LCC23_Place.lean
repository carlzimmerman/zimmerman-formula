import LCC22_Place
import LCC23_Fields
/-! MOVING THE MATTER of a round world: pull and push hold each other at every place, and the action does not change to first order. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC22
open LCC1 LCC3 LCC21
open LCC2 hiding far
open LCC13 hiding far
open LCC4 (HasD D_near spot_emb emb)
open LCC19.Whole (Big TT Chg Den Mat big there Runs dens_big)

/-- a function with a bounded slope off the centre changes no faster than that slope, the centre included -/
lemma lip {G G' : ℝ → ℝ} (cG : Continuous G) (cG' : Continuous G') (h : ∀ r, 0 < r → HasDerivAt G (G' r) r) (A : ℝ) : ∃ C : ℝ, 0 ≤ C ∧ ∀ p q, 0 ≤ p → p ≤ A → 0 ≤ q → q ≤ A → |G p - G q| ≤ C * |p - q| := by
  obtain ⟨C, C0, hC⟩ := flat cG' A
  refine ⟨C, C0, fun p q p0 pA q0 qA => ?_⟩
  have key : ∀ p q : ℝ, 0 ≤ p → q ≤ A → p < q → |G q - G p| ≤ C * |q - p| := fun p q p0 qA pq => by
    obtain ⟨c, hc, e⟩ := exists_hasDerivAt_eq_slope G G' pq cG.continuousOn fun r hr => h r (p0.trans_lt hr.1)
    have d : 0 < q - p := sub_pos.2 pq
    rw [eq_div_iff d.ne'] at e
    rw [← e, abs_mul]; exact mul_le_mul_of_nonneg_right (hC c (p0.trans_lt hc.1) (hc.2.le.trans qA)) (abs_nonneg _)
  rcases lt_trichotomy p q with l | l | l
  · rw [abs_sub_comm (G p), abs_sub_comm p]; exact key p q p0 qA l
  · subst l; simp
  · exact key q p q0 pA l
/-- where a bit of matter comes to stand -/
noncomputable def went (V : Event → Space) (s : ℝ) (e : Event) : ℝ := far (spot (fun e => s • V e) e)
noncomputable def spd (V : Event → Space) (e : Event) : ℝ := dash V e 0 ^ 2 + dash V e 1 ^ 2 + dash V e 2 ^ 2
lemma spd_nn (V : Event → Space) (e : Event) : 0 ≤ spd V e := by unfold spd; positivity
lemma went_place (V : Event → Space) (s : ℝ) (e : Event) : went V s e = ‖place e + s • V e‖ := by
  unfold went far; congr 1
lemma went0 (V : Event → Space) (e : Event) : went V 0 e = far e := by rw [went_place, zero_smul, add_zero]; rfl
lemma went_c {V : Event → Space} (hV : Continuous V) (s : ℝ) : Continuous (went V s) := by
  rw [show went V s = _ from funext (went_place V s)]; have := place_c; fun_prop
lemma went_le (V : Event → Space) (s : ℝ) (e : Event) : |went V s e - far e| ≤ |s| * ‖V e‖ := by
  rw [went_place, far]; refine (abs_norm_sub_norm_le _ _).trans ?_
  rw [add_sub_cancel_left, norm_smul, Real.norm_eq_abs]
lemma went_D (V : Event → Space) {e : Event} (h : 0 < far e) : HasDerivAt (fun s => went V s e) (out e 0 * V e 0 + out e 1 * V e 1 + out e 2 * V e 2) 0 := by
  have f : (fun s => went V s e) = fun s : ℝ => √((e 1 + s * V e 0) ^ 2 + (e 2 + s * V e 1) ^ 2 + (e 3 + s * V e 2) ^ 2) := funext fun s => by
    unfold went; rw [far_eq]; rfl
  have l : ∀ a v : ℝ, HasDerivAt (fun s : ℝ => (a + s * v) ^ 2) (2 * a * v) 0 := fun a v => by
    have := (((hasDerivAt_id (0 : ℝ)).mul_const v).const_add a).fun_pow 2
    refine HasDerivAt.congr_deriv (f := fun s : ℝ => (a + s * v) ^ 2) this ?_
    simp
  have k := ((l (e 1) (V e 0)).fun_add (l (e 2) (V e 1))).fun_add (l (e 3) (V e 2))
  have v0 : (e 1 + 0 * V e 0) ^ 2 + (e 2 + 0 * V e 1) ^ 2 + (e 3 + 0 * V e 2) ^ 2 = far e ^ 2 := by rw [far_sq]; ring
  rw [f]
  refine (k.sqrt (by rw [v0]; positivity)).congr_deriv ?_
  rw [v0, Real.sqrt_sq h.le]
  simp only [out_at]
  show _ = (far e)⁻¹ * e 1 * V e 0 + (far e)⁻¹ * e 2 * V e 1 + (far e)⁻¹ * e 3 * V e 2
  have := h.ne'
  field_simp
lemma Mat_val {n X : ℝ} (hn : 0 < n) (hX : 0 < X) (M m y : ℝ) (v : Space) : Mat 1 ((M, m, v), ((fun i j => sg n X X i j), y, 0)) = M * √(n ^ 2 - X * (v 0 ^ 2 + v 1 ^ 2 + v 2 ^ 2)) + m * (n * y) := by
  have a : Mat 1 ((M, m, v), ((fun i j => sg n X X i j), y, 0)) = M * √(-pair (sg n X X) (Fin.cons 1 fun i : Fin 3 => v i) (Fin.cons 1 fun i : Fin 3 => v i)) + m * (1 * y + 0) * lapse (sg n X X) := rfl
  rw [a, pair_sg, sg_lapse hn hX hX, neg_neg, show X * v 0 ^ 2 + X * v 1 ^ 2 + X * v 2 ^ 2 = X * (v 0 ^ 2 + v 1 ^ 2 + v 2 ^ 2) by ring]; ring
lemma dash_smul {V : Event → Space} (hV : ContDiff ℝ ∞ V) (s : ℝ) (e : Event) : dash (fun e => s • V e) e = s • dash V e := by
  have d := hV.differentiable (by simp) e
  have k : (fun e => s • V e) = s • V := rfl
  rw [k, dash_eq (d.const_smul s), dash_eq d, fderiv_const_smul d]; rfl

variable {w : Law} {b : Body} {tau : ℝ} {T : Set ℝ} {x u z F dx du dF : ℝ → ℝ}
/-- the change of the density when the matter is moved by s V -/
noncomputable def mov (b : Body) (V : Event → Space) (s : ℝ) (e : Event) : ℝ :=
  -(b.M (far e) * (√(b.N (went V s e) ^ 2 - b.B (went V s e) ^ 2 * (s ^ 2 * spd V e)) - b.N (far e)) + b.m (far e) * (b.N (went V s e) * b.y (went V s e) - b.N (far e) * b.y (far e)))
section
variable (E : Eqs w b tau T x u z F dx du dF)
include E
lemma dens_v {V : Event → Space} (hV : ContDiff ℝ ∞ V) {e : Event} (h : 0 < far e) (s : ℝ) :
    LCC11.dens w b.stuff { b.story.F with v := Function.update b.story.F.v 0 fun e => b.story.F.v 0 e + s • V e } b.story.l e - LCC11.dens w b.stuff b.story.F b.story.l e = mov b V s e := by
  have q : (fun e => b.story.F.v 0 e + s • V e) = fun e => s • V e := funext fun e => by show (0 : Space) + s • V e = s • V e; rw [zero_add]
  rw [q, dens0 E h, dens_big w b.stuff { b.story.F with v := Function.update b.story.F.v 0 fun e => s • V e } b.story.l (g_cd E h) (runs0 E e), Fin.sum_univ_one]
  show Den w (big b.story.F b.story.l e) - Mat 1 ((b.M (far e), b.m (far e), dash (fun e => s • V e) e), there b.story.F (spot (fun e => s • V e) e)) - (Den w (big b.story.F b.story.l e) - Mat 1 ((b.M (far e), b.m (far e), (0 : Space)), there b.story.F e)) = _
  rw [story_there, story_there, Mat_val (pos2 E _).1 (pos2 E _).2, Mat_val (pos2 E _).1 (pos2 E _).2, dash_smul hV]
  have n0 : √(b.N (far e) ^ 2 - b.B (far e) ^ 2 * ((0 : Space) 0 ^ 2 + (0 : Space) 1 ^ 2 + (0 : Space) 2 ^ 2)) = b.N (far e) := by
    simp only [PiLp.zero_apply]; rw [show b.N (far e) ^ 2 - b.B (far e) ^ 2 * (0 ^ 2 + 0 ^ 2 + 0 ^ 2) = b.N (far e) ^ 2 by ring, Real.sqrt_sq (E.pos _).1.le]
  have sp : (s • dash V e) 0 ^ 2 + (s • dash V e) 1 ^ 2 + (s • dash V e) 2 ^ 2 = s ^ 2 * spd V e := by
    simp only [PiLp.smul_apply, smul_eq_mul]; unfold spd; ring
  rw [n0, sp]; unfold mov went; ring
/-- pull and push hold each other -/
lemma mov_D (V : Event → Space) {e : Event} (h : 0 < far e) : HasDerivAt (fun s => mov b V s e) 0 0 := by
  have r := went_D V h
  have r0 := went0 V e
  have n := HasDerivAt.comp (h₂ := b.N) (h := fun s => went V s e) (0 : ℝ) (by rw [r0]; exact E.dN _ h) r
  have B := HasDerivAt.comp (h₂ := b.B) (h := fun s => went V s e) (0 : ℝ) (by rw [r0]; exact E.dB _ h) r
  have y := HasDerivAt.comp (h₂ := b.y) (h := fun s => went V s e) (0 : ℝ) (by rw [r0]; exact E.dy _ h) r
  have N0 := (E.pos (far e)).1
  have q := (n.fun_pow 2).fun_sub ((B.fun_pow 2).fun_mul (((hasDerivAt_id (0 : ℝ)).fun_pow 2).mul_const (spd V e)))
  have q0 : b.N (went V 0 e) ^ 2 - b.B (went V 0 e) ^ 2 * ((0 : ℝ) ^ 2 * spd V e) = b.N (far e) ^ 2 := by rw [r0]; ring
  have sq := q.sqrt (by show b.N (went V 0 e) ^ 2 - b.B (went V 0 e) ^ 2 * ((0 : ℝ) ^ 2 * spd V e) ≠ 0; rw [q0]; positivity)
  have a := (((sq.sub_const (b.N (far e))).const_mul (b.M (far e))).fun_add (((n.fun_mul y).sub_const (b.N (far e) * b.y (far e))).const_mul (b.m (far e)))).fun_neg
  refine HasDerivAt.congr_deriv (f := fun s => mov b V s e) a ?_
  simp only [Function.comp_apply, id_eq]
  rw [q0, Real.sqrt_sq N0.le, r0]
  have R := E.rest _ h
  field_simp
  linear_combination (-(2 : ℝ) * b.N (far e) ^ 2 * (out e 0 * V e 0 + out e 1 * V e 1 + out e 2 * V e 2)) * R
end
end LCC23
