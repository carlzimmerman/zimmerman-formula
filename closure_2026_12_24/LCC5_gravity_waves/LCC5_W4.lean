import LCC5_Pass
import LCC5_Homes
/-! W4. Exactly light's speed: packets of any shape in three universes. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2
open LCC3 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5
open LCC4 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5

lemma w4_still {w : Law} (M m f : Fin 0 → ℝ) (thr : Continuous w.thr) (hL : w.Lam = 0) (F : ℝ → ℝ) (n : Space) (E : Fin 3 → Fin 3 → ℝ) (s : ℝ) (hF : ContDiff ℝ ∞ F) (hn : ‖n‖ = 1) (hE : Plain n E) :
    Cross univ (fun (e : Event) i j => F (phase n e - s * e 0) * E i j) ∧
    (Allows w (spread M m f) univ (sway (cosmos 0 (fun _ => 1) (fun _ => 0) (fun _ => 0)) (fun _ => 1) (calm 0) fun (e : Event) i j => F (phase n e - s * e 0) * E i j) ↔ s ^ 2 = 1 ∨ E = 0 ∨ ∀ x, deriv (deriv F) x = 0) := by
  have H := still_home M m f thr hL
  have eq : (fun (e : Event) i j => F (phase n e - s * e 0) * E i j) = fun e i j => pair2 n (fun t => s * t) (fun _ => 1) (fun _ => 0) F e * E i j := by funext e i j; simp [pair2, pk, spotc]
  rw [eq]
  have cc : Cn univ fun t : ℝ => s * t := fun _ _ => contDiffAt_const.mul contDiffAt_id
  have c0 : Cn univ fun _ : ℝ => (1 : ℝ) := fun _ _ => contDiffAt_const
  have c1 : Cn univ fun _ : ℝ => (0 : ℝ) := fun _ _ => contDiffAt_const
  have C := pair2_cross (n := n) (E := E) cc c0 c1 hF hE
  refine ⟨C, (solo H C).trans ((plain_waves H.op fun _ he => pair2_cd cc c0 c1 hF he).trans ?_)⟩
  have R : ∀ e : Event, D 0 (D 0 (pair2 n (fun t => s * t) (fun _ => 1) (fun _ => 0) F)) e + 3 * hub (fun _ => 1) (e 0) * D 0 (pair2 n (fun t => s * t) (fun _ => 1) (fun _ => 0) F) e - lap (pair2 n (fun t => s * t) (fun _ => 1) (fun _ => 0) F) e / 1 ^ 2 =
      (s ^ 2 - 1) * deriv (deriv F) (phase n e - s * e 0) := fun e => by
    have := pair2_ring (n := n) (T := univ) (a := fun _ => 1) (c := fun t => s * t) (v := fun _ => s) (p0 := fun _ => 1) (p1 := fun _ => 0) (P0 := fun _ => 0) (P1 := fun _ => -s) (P2 := fun _ => 0) (R0 := fun _ => 0) (R1 := fun _ => 0) (R2 := fun _ => 0) (F := F)
      isOpen_univ hn cc c0 c1 hF (fun t _ => by simpa using (hasDerivAt_id t).const_mul s) (fun t _ => hasDerivAt_const _ _) (fun t _ => (hasDerivAt_const t (0 : ℝ)).congr_deriv (by ring)) (fun _ _ => by ring) (fun _ _ => hasDerivAt_const _ _) (fun _ _ => hasDerivAt_const _ _) (fun _ _ => hasDerivAt_const _ _) (mem_univ (e 0))
    refine this.trans ?_
    have h0 : hub (fun _ => (1 : ℝ)) (e 0) = 0 := by simp [hub]
    rw [h0]; simp only [spotc]; ring
  simp only [R]
  constructor
  · intro h
    by_cases s1 : s ^ 2 = 1
    · exact Or.inl s1
    by_cases e0 : E = 0
    · exact Or.inr (Or.inl e0)
    refine Or.inr (Or.inr fun x => ?_)
    obtain ⟨i, j, ne⟩ : ∃ i j, E i j ≠ 0 := by
      by_contra n; push Not at n; exact e0 (by funext i j; exact n i j)
    have n0 : n ≠ 0 := norm_ne_zero_iff.1 (by rw [hn]; exact one_ne_zero)
    have := (mul_eq_zero.1 (h (pt n x 0) (mem_univ _) i j)).resolve_right ne
    rw [pt_ph n0, pt0, mul_zero, sub_zero] at this
    exact (mul_eq_zero.1 this).resolve_left (sub_ne_zero.2 s1)
  · rintro (h | h | h) e _ i j
    · rw [h]; ring
    · rw [h]; simp
    · rw [h]; ring

lemma w4_lam {w : Law} (M m f : Fin 0 → ℝ) (thr : Continuous w.thr) (hk : 0 < 1 + 3 * w.lam / 2) (hL : 0 < w.Lam) :
    (∀ t, HasDerivAt (fun t => -Real.exp (-(pulse w * t)) / pulse w) (Real.exp (pulse w * t))⁻¹ t) ∧ ∀ (F : ℝ → ℝ) (n : Space) (E : Fin 3 → Fin 3 → ℝ), ContDiff ℝ ∞ F → ‖n‖ = 1 → Plain n E →
      let c := fun t => -Real.exp (-(pulse w * t)) / pulse w
      let gam := fun (e : Event) i j => (F (phase n e - c (e 0)) + c (e 0) * deriv F (phase n e - c (e 0))) * E i j
      Cross univ gam ∧ Allows w (spread M m f) univ (sway (cosmos 0 (fun t => Real.exp (pulse w * t)) (fun _ => 0) (fun _ => 0)) (fun t => Real.exp (pulse w * t)) (calm 0) gam) := by
  have P := pulse_pos hk hL
  have P' := P.ne'
  have ex : ∀ t, HasDerivAt (fun t => Real.exp (-(pulse w * t))) (-(pulse w) * Real.exp (-(pulse w * t))) t := fun t => (((hasDerivAt_id t).const_mul (pulse w)).fun_neg.exp).congr_deriv (by simp only [id]; ring)
  have dc : ∀ t, HasDerivAt (fun t => -Real.exp (-(pulse w * t)) / pulse w) (Real.exp (-(pulse w * t))) t := fun t => ((ex t).fun_neg.div_const _).congr_deriv (by field_simp)
  refine ⟨fun t => by rw [← Real.exp_neg]; exact dc t, fun F n E hF hn hE => ?_⟩
  intro c gam
  have cc : Cn univ c := fun _ _ => (show ContDiff ℝ ∞ fun t => -Real.exp (-(pulse w * t)) / pulse w by fun_prop).contDiffAt
  have eq : gam = fun e i j => pair2 n c (fun _ => 1) c F e * E i j := by funext e i j; simp only [gam, pair2, pk, spotc]; ring
  rw [eq]
  refine pair2_pass (lam_home hk M m f thr hL) (v := fun t => Real.exp (-(pulse w * t))) (P0 := fun _ => 0) (P1 := fun _ => 0) (P2 := fun t => Real.exp (-(pulse w * t)) ^ 2 / pulse w) (R0 := fun _ => 0) (R1 := fun _ => 0) (R2 := fun t => -(2 * Real.exp (-(pulse w * t)) ^ 2))
    hn hE cc (fun _ _ => contDiffAt_const) cc hF (fun t _ => dc t) (fun _ _ => hasDerivAt_const _ _) (fun t _ => (dc t).congr_deriv (by ring)) (fun t _ => by simp only [c]; ring) (fun _ _ => hasDerivAt_const _ _) (fun _ _ => hasDerivAt_const _ _)
    (fun t _ => (((ex t).fun_pow 2).div_const _).congr_deriv (by push_cast; field_simp)) fun t _ => ?_
  have h := lam_hub hk t
  have i : Real.exp (pulse w * t) = (Real.exp (-(pulse w * t)))⁻¹ := by rw [← Real.exp_neg, neg_neg]
  have q := (Real.exp_pos (-(pulse w * t))).ne'
  rw [h]; simp only [c]; rw [i]
  refine ⟨by ring, by ring, ?_, ?_⟩ <;> field_simp <;> ring

lemma w4_matter {k : ℕ} {w : Law} {M m f : Fin k → ℝ} (thr : Continuous w.thr) (hk : 0 < 1 + 3 * w.lam / 2) (hL : w.Lam = 0) (hM : ∀ j, 0 < M j) (hA : 0 < ∑ j, M j) (F : ℝ → ℝ) (n : Space) (E : Fin 3 → Fin 3 → ℝ) (hF : ContDiff ℝ ∞ F) (hn : ‖n‖ = 1) (hE : Plain n E) :
    let c := sight w (∑ j, M j)
    let gam := fun (e : Event) i j => (deriv F (phase n e - c (e 0)) / c (e 0) ^ 2 + F (phase n e - c (e 0)) / c (e 0) ^ 3) * E i j
    Cross (Ioi 0) gam ∧ Allows w (spread M m f) (Ioi 0) (sway (cosmos k (grown w (∑ j, M j)) (fun t => (∑ j, m j * f j) / grown w (∑ j, M j) t ^ 3) (fun t => (∑ j, m j) / grown w (∑ j, M j) t ^ 3)) (grown w (∑ j, M j)) (calm k) gam) := by
  intro c gam
  obtain ⟨a, ha⟩ : ∃ a, a = grown w (∑ j, M j) := ⟨_, rfl⟩
  have H := matter_home (m := m) (f := f) thr hk hL hM hA
  rw [← ha] at H ⊢
  have cc : Cn (Ioi 0) c := sight_cn hk hA
  have cp : ∀ t ∈ Ioi (0 : ℝ), 0 < c t := fun t ht => sight_pos hk hA ht
  have ap : ∀ t ∈ Ioi (0 : ℝ), 0 < a t := H.pos
  have hu : ∀ t ∈ Ioi (0 : ℝ), hub a t = 2 * (a t)⁻¹ / c t := fun t ht => by
    have h : (0 : ℝ) < t := ht
    have s : c t * a t = 3 * t := by rw [ha]; exact sight_grown hk hA h
    have x := cp t ht; have y := ap t ht
    have : hub a t = 2 / (3 * t) := by rw [ha]; exact grown_hub hk hA h
    rw [this, ← s]; field_simp
  have dc : Sl (Ioi 0) c fun t => (a t)⁻¹ := fun t ht => by rw [ha]; exact sight_slope hk hA ht
  have dv : Sl (Ioi 0) (fun t => (a t)⁻¹) fun t => -(2 * (a t)⁻¹ ^ 2 / c t) := fun t ht => by
    have y := ap t ht; have x := cp t ht
    have d := (((H.smooth t ht).differentiableAt (by simp)).hasDerivAt).fun_inv y.ne'
    have : deriv a t = 2 * (a t)⁻¹ / c t * a t := by rw [← hu t ht]; unfold hub; field_simp
    refine d.congr_deriv ?_
    rw [this]; field_simp
  have pw : ∀ N : ℕ, Sl (Ioi 0) (fun t => (c t ^ N)⁻¹) fun t => -(N * (a t)⁻¹ / c t ^ (N + 1)) := fun N t ht => by
    have x := cp t ht
    refine (((dc t ht).fun_pow N).fun_inv (pow_pos x N).ne').congr_deriv ?_
    cases N with
    | zero => simp
    | succ N => simp only [Nat.add_sub_cancel]; field_simp; ring
  have cN : ∀ N : ℕ, Cn (Ioi 0) fun t => (c t ^ N)⁻¹ := fun N t ht => ((cc t ht).pow N).inv (pow_pos (cp t ht) N).ne'
  have eq : gam = fun e i j => pair2 n c (fun t => (c t ^ 3)⁻¹) (fun t => (c t ^ 2)⁻¹) F e * E i j := by funext e i j; simp only [gam, pair2, pk, spotc, div_eq_mul_inv]; ring
  rw [eq]
  refine pair2_pass H (v := fun t => (a t)⁻¹) (P0 := fun t => -3 * ((a t)⁻¹ * (c t ^ 4)⁻¹)) (P1 := fun t => -3 * ((a t)⁻¹ * (c t ^ 3)⁻¹)) (P2 := fun t => -1 * ((a t)⁻¹ * (c t ^ 2)⁻¹))
    (R0 := fun t => 18 * (a t)⁻¹ ^ 2 / c t ^ 5) (R1 := fun t => 15 * (a t)⁻¹ ^ 2 / c t ^ 4) (R2 := fun t => 4 * (a t)⁻¹ ^ 2 / c t ^ 3)
    hn hE cc (cN 3) (cN 2) hF dc (fun t ht => (pw 3 t ht).congr_deriv (by push_cast; ring)) (fun t ht => (pw 2 t ht).congr_deriv (by push_cast; ring)) (fun t _ => by ring)
    (fun t ht => (((dv t ht).fun_mul (pw 4 t ht)).const_mul (-3)).congr_deriv ?_) (fun t ht => (((dv t ht).fun_mul (pw 3 t ht)).const_mul (-3)).congr_deriv ?_) (fun t ht => (((dv t ht).fun_mul (pw 2 t ht)).const_mul (-1)).congr_deriv ?_) fun t ht => ?_
  all_goals have x := cp t ht; have y := ap t ht
  · push_cast; field_simp; ring
  · push_cast; field_simp; ring
  · push_cast; field_simp; ring
  · rw [hu t ht]
    refine ⟨?_, ?_, ?_, ?_⟩ <;> field_simp <;> ring

theorem w4 : W4 := by
  refine ⟨fun w M m f thr hL => ⟨still_home M m f thr hL, fun F n E s hF hn hE => w4_still M m f thr hL F n E s hF hn hE⟩, fun w M m f thr hk hL => ?_, fun k w M m f thr hk hL hM h0 => ?_⟩
  · obtain ⟨d, h⟩ := w4_lam M m f thr hk hL
    exact ⟨lam_home hk M m f thr hL, d, h⟩
  · have hA := sum_pos' h0 hM
    exact ⟨matter_home thr hk hL hM hA, fun t ht => sight_slope hk hA ht, fun F n E hF hn hE => w4_matter thr hk hL hM hA F n E hF hn hE⟩
end LCC5
