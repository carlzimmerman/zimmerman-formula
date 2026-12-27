import LCC18_Uni4
/-! H5, part (a): the universe that parts is a motion, made of flat sheets with straight axes, within the limits at every time after its start. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC18.Uni
open LCC1 LCC2 LCC3 LCC13 LCC15 LCC18
open LCC9 (Glued cube)
open LCC10 (Shape mix Real3)
open LCC13.World (glued_time soft_time cube_vol space_div stuff)

variable {k : ℕ}

section
variable (w : Law) (M m f : Fin k → ℝ) (p q t0 : ℝ)

/-- its shape: straight axes, lengths squared XX -/
lemma cut_eq (D t : ℝ) (i j : Fin 3) : cut w D p q t0 t i j = if i = j then XX w D p q t0 i t else 0 := by
  unfold cut XX
  by_cases h : i = j
  · simp only [h, ite_true]; congr 1; fin_cases j <;> simp [sg]
  · simp only [h, ite_false]
lemma par_h (e : Event) (i j : Fin 3) : (parting w M m f p q t0).h e i j = if i = j then XX w (∑ j, M j) p q t0 i (e 0) else 0 := cut_eq w p q t0 _ _ i j

lemma mix_cut (D t : ℝ) : mix 1 0 (cut w D p q t0 t) = dg fun l => XX w D p q t0 l t := by
  refine LCC10.tab_ext ?_ (fun j => ?_) (fun i => ?_) fun i j => ?_
  · rw [LCC10.mix00, dg_apply]; simp
  · rw [LCC10.mix0s, dg_apply]; simp [(Fin.succ_ne_zero j).symm]
  · rw [LCC10.mixs0, dg_apply]; simp
  · rw [LCC10.mixss, dg_apply, cut_eq]; fin_cases i <;> fin_cases j <;> simp

/-- its fields are those of Uni2's world -/
lemma par_F : (parting w M m f p q t0).F = uw k (XX w (∑ j, M j) p q t0) (fun t => (∑ j, m j * f j) / room w (∑ j, M j) p t) fun t => (∑ j, m j) / room w (∑ j, M j) p t := by
  have : (fun e : Event => mix 1 0 (cut w (∑ j, M j) p q t0 (e 0))) = fun e : Event => dg fun l => XX w (∑ j, M j) p q t0 l (e 0) := funext fun e => mix_cut w p q t0 _ _
  unfold parting uw; simp only [this]

lemma par_mat (e : Event) : Matrix.of ((parting w M m f p q t0).h e) = Matrix.diagonal fun i => XX w (∑ j, M j) p q t0 i (e 0) := by
  ext i j; rw [Matrix.diagonal_apply]; exact par_h w M m f p q t0 e i j

lemma par_v0 (j : Fin k) (i : Fin 3) (e : Event) : D 0 (fun z => (parting w M m f p q t0).F.v j z i) e = 0 := dD_const 0 (fun _ _ => rfl) e

lemma par_speed (j : Fin k) (e : Event) : (parting w M m f p q t0).speed j e = 0 := by
  funext i; unfold Story.speed; rw [par_v0, zero_div]; rfl
end

section
variable {w : Law} {M m f : Fin k → ℝ} (p q : ℝ) {t0 : ℝ} (hL : 0 < w.Lam) (hD : 0 < ∑ j, M j) (h0 : 0 < t0)
include hL hD

lemma par_real {e : Event} (he : 0 < e 0) : Real3 ((parting w M m f p q t0).h e) := by
  unfold Real3; rw [par_mat]; exact Matrix.PosDef.diagonal fun i => XX_pos p q t0 hL hD i he

lemma par_root {e : Event} (he : 0 < e 0) : (parting w M m f p q t0).root e = room w (∑ j, M j) p (e 0) := by
  unfold Story.root; rw [par_mat, Matrix.det_diagonal, Fin.prod_univ_three, ← XX_sq p q t0 hL hD he]
  exact Real.sqrt_sq (room_pos p hL hD he).le

include h0
lemma par_usual {e : Event} (he : 0 < e 0) (i j : Fin 3) : (parting w M m f p q t0).usual e i j = if i = j then XX w (∑ j, M j) p q t0 i (e 0) * KK w (∑ j, M j) p i (e 0) else 0 := by
  have N : (parting w M m f p q t0).N e = 1 := rfl
  unfold Story.usual; rw [N]
  have d : D 0 (fun z => (parting w M m f p q t0).h z i j) e = if i = j then 2 * XX w (∑ j, M j) p q t0 i (e 0) * KK w (∑ j, M j) p i (e 0) else 0 := by
    simp only [par_h]
    by_cases h : i = j
    · simp only [h, ite_true]; exact timeD (XX_d p q t0 hL hD h0 j he)
    · simp only [h, ite_false]; exact dD_const 0 (fun _ _ => rfl) e
  rw [d]; split_ifs <;> ring

/-- lengths along the axis i grow at the rate KK i -/
lemma par_stretch {e : Event} (he : 0 < e 0) (i : Fin 3) : stretch (parting w M m f p q t0) e i = KK w (∑ j, M j) p i (e 0) := by
  have x := (XX_pos p q t0 hL hD i he).ne'
  unfold stretch; rw [par_usual p q hL hD h0 he, par_h]; simp only [ite_true]; field_simp

omit h0 in
lemma KK_part {t : ℝ} (ht : 0 < t) : KK w (∑ j, M j) p 1 t - KK w (∑ j, M j) p 2 t = 2 * p / room w (∑ j, M j) p t := by
  have := (room_pos p hL hD ht).ne'
  unfold KK; simp [sg]; field_simp; ring

lemma par_grow {e : Event} (he : 0 < e 0) : (parting w M m f p q t0).grow e = vd w (∑ j, M j) p (e 0) / room w (∑ j, M j) p (e 0) := by
  have x := fun i => (XX_pos p q t0 hL hD i he).ne'
  have s : (parting w M m f p q t0).sig e = 0 := by unfold Story.sig; rw [show LCC9.spread (parting w M m f p q t0).l e = 0 from space_div 0 e, zero_div]
  have b : Matrix.of ((parting w M m f p q t0).bend e) = Matrix.diagonal fun i => XX w (∑ j, M j) p q t0 i (e 0) * KK w (∑ j, M j) p i (e 0) := by
    ext i j
    rw [Matrix.diagonal_apply, Matrix.of_apply, bend_usual, s, zero_div, mul_zero, sub_zero]; exact par_usual p q hL hD h0 he i j
  have i : (Matrix.diagonal fun i => XX w (∑ j, M j) p q t0 i (e 0))⁻¹ = Matrix.diagonal fun i => (XX w (∑ j, M j) p q t0 i (e 0))⁻¹ := by
    refine Matrix.inv_eq_right_inv ?_
    rw [Matrix.diagonal_mul_diagonal, ← Matrix.diagonal_one]; congr 1; funext i; exact mul_inv_cancel₀ (x i)
  unfold Story.grow
  rw [par_mat, b, i, Matrix.diagonal_mul_diagonal, Fin.sum_univ_three]
  simp only [Matrix.diagonal_apply_eq, inv_mul_cancel_left₀ (x _)]
  unfold KK
  have := (room_pos p hL hD he).ne'
  field_simp; linear_combination 3 * p * sg_sum

/-- a motion that the action allows -/
theorem par_motion {A : ℝ} {J : Set ℝ} (hlam : w.lam = 0) (hthr : ContDiff ℝ 2 w.thr) (oJ : IsOpen J) (hJ : J ⊆ Ioi 0) :
    Motion w (LCC3.spread M m f) J A (parting w M m f p q t0) := by
  have r : ∀ (x : ℝ) t, t ∈ J → ContDiffAt ℝ 1 (fun t => x / room w (∑ j, M j) p t) t := fun x t ht => contDiffAt_const.div (room_c w _ p).contDiffAt (room_pos p hL hD (hJ ht)).ne'
  have cx := fun i t (ht : t ∈ J) => XX_c p q t0 hL hD h0 i (hJ ht)
  exact
  { told := fun e => rfl
    N := ⟨fun e _ => contDiffAt_const, fun e _ => one_pos⟩
    h := by
      refine ⟨fun e he => ?_, fun e he => par_real p q hL hD (hJ he)⟩
      refine contDiffAt_pi.2 fun i => contDiffAt_pi.2 fun j => ?_
      simp only [par_h]
      by_cases h : i = j
      · simp only [h, ite_true]; exact soft_time (cx j _ he)
      · simp only [h, ite_false]; exact contDiffAt_const
    l := fun e _ => contDiffAt_const
    y := fun e _ => contDiffAt_const
    P := fun e _ => continuousAt_const
    even := ⟨fun e he => by rw [Nat.cast_one]; exact soft_time (r (∑ j, m j * f j) _ he), fun e _ => contDiffAt_const, fun e he => by rw [Nat.cast_one]; exact soft_time (r (∑ j, m j) _ he)⟩
    keep := ⟨fun e _ => contDiffAt_const, fun e _ => contDiffAt_const, fun e _ => contDiffAt_const⟩
    v := fun j => ⟨fun e _ => contDiffAt_const, fun i e _ => by rw [funext (par_v0 w M m f p q t0 j i)]; exact contDiffAt_const⟩
    slow := fun j e _ => by simp only [par_v0, mul_zero, Finset.sum_const_zero]; exact pow_pos one_pos 2
    glued := ⟨fun _ _ => rfl, glued_time A fun t => cut w (∑ j, M j) p q t0 t, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, glued_time A fun t => (∑ j, m j * f j) / room w (∑ j, M j) p t, fun _ _ => rfl,
      glued_time A fun t => (∑ j, m j) / room w (∑ j, M j) p t, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ _ => rfl⟩
    thr := fun e _ => (hthr.of_le (by norm_num)).contDiffAt
    obeys := by
      rw [par_F]
      exact steady hlam ((grows p q t0 hL hD h0).sub hJ) (fun t ht => mul_div_cancel₀ _ (room_pos p hL hD (hJ ht)).ne') fun t ht => mul_div_cancel₀ _ (room_pos p hL hD (hJ ht)).ne' }

/-- within the limits of LCC13's two theorems -/
theorem par_within {A : ℝ} (heps : w.c.eps ≤ 1) (hA : 0 < A) {t : ℝ} (ht : 0 < t) : Within w (LCC3.spread M m f) A t (parting w M m f p q t0) := by
  obtain ⟨S, hS⟩ : ∃ S, S = parting w M m f p q t0 := ⟨_, rfl⟩
  have V := room_pos p hL hD ht
  have G := w.c.hG
  have pi := Real.pi_pos
  have hm : 0 < mass (LCC3.spread M m f) A t S := by
    have v : bulk A t S = A ^ 3 * room w (∑ j, M j) p t := by
      unfold bulk; rw [← cube_vol hA]; refine setIntegral_congr_fun measurableSet_Icc fun x _ => ?_
      rw [hS]; exact par_root p q hL hD ht
    unfold mass; rw [v]
    refine div_pos ?_ (by positivity)
    have : ∀ j, ∫ x in cube A, (LCC3.spread M m f j).M (place (Fin.cons t x)) = A ^ 3 * M j := fun j => cube_vol hA (M j)
    rw [Finset.sum_congr rfl fun j _ => this j, ← Finset.mul_sum]; positivity
  obtain ⟨L, hl⟩ : ∃ L, L = lean w (∑ j, M j) p q t0 t := ⟨_, rfl⟩
  obtain ⟨c, hc⟩ : ∃ c, c = room w (∑ j, M j) p t ^ (2 / 3 : ℝ) := ⟨_, rfl⟩
  have c0 : 0 < c := by rw [hc]; exact Real.rpow_pos_of_pos V _
  have b2 : (√c * Real.exp (-|L|)) ^ 2 = c * Real.exp (-(2 * |L|)) := by rw [mul_pow, Real.sq_sqrt c0.le, ← Real.exp_nat_mul]; congr 2; push_cast; ring
  have q2 : (Real.exp (2 * |L|) * (√c * Real.exp (-|L|))) ^ 2 = c * Real.exp (2 * |L|) := by
    rw [mul_pow, b2, ← Real.exp_nat_mul, mul_left_comm, ← Real.exp_add]; congr 2; push_cast; ring
  have sL : ∀ i, |2 * (sg i * L)| ≤ 2 * |L| := fun i => by
    have : |sg i| ≤ 1 := by fin_cases i <;> simp [sg]
    rw [abs_mul, abs_mul, abs_two]; nlinarith [abs_nonneg L]
  have long : Long A t √(3 / 2 * Real.exp (2 * |L|) ^ 5 * (√c * Real.exp (-|L|) * A) ^ 2) S := by
    refine g3.1 k A t (√c * Real.exp (-|L|)) (Real.exp (2 * |L|)) S hA (by positivity) (Real.one_le_exp (by positivity)) (fun e he => ?_) (fun e he => ?_) ?_ fun e he u => ?_
    · rw [hS]
      refine continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => ?_
      simp only [par_h]
      by_cases h : i = j
      · simp only [h, ite_true]; exact (soft_time (XX_c p q t0 hL hD h0 j (by rw [he]; exact ht))).continuousAt
      · simp only [h, ite_false]; exact continuousAt_const
    · rw [hS]; exact par_real p q hL hD (by rw [he]; exact ht)
    · rw [hS]; exact glued_time A fun t => cut w (∑ j, M j) p q t0 t
    · have s : ∑ i, ∑ j, S.h e i j * u i * u j = ∑ i, c * Real.exp (2 * (sg i * L)) * u i ^ 2 := by
        refine Finset.sum_congr rfl fun i _ => ?_
        simp only [hS, par_h, he]
        rw [Finset.sum_eq_single i (fun j _ h => by rw [ite_eq_right h.symm]; ring) (by simp), ite_eq_left rfl, XX, ← hc, ← hl]; ring
      rw [s, b2, q2, Finset.mul_sum, Finset.mul_sum]
      exact ⟨Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (abs_le.1 (sL i)).1) c0.le) (sq_nonneg _),
        Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (abs_le.1 (sL i)).2) c0.le) (sq_nonneg _)⟩
  rw [← hS]
  have Y0 : ∀ e, S.Y e = 0 := fun e => by rw [hS]; exact mul_zero _
  refine ⟨1, 1, 0, _, ⟨⟨one_pos, fun e he => by rw [hS]; exact ⟨le_rfl, le_rfl⟩⟩, fun e e' _ _ => by rw [Y0, Y0, sub_zero], fun e he => ?_, long, ?_⟩, heps, by norm_num, by norm_num, ?_⟩
  · have he' : 0 < e 0 := by rw [he]; exact ht
    rw [hS, par_grow p q hL hD h0 he', he, div_pow, le_div_iff₀ (by positivity), room_sq p hL]
    have : 0 < 24 * Real.pi * w.c.G * (∑ j, M j) * room w (∑ j, M j) p t := by positivity
    nlinarith [sq_nonneg p]
  · rw [mul_zero]; simpa using hm
  · simpa using hm
end

/-- made of flat sheets with straight axes -/
lemma par_sheets (w : Law) (M m f : Fin k → ℝ) (p q t0 : ℝ) (J : Set ℝ) : Sheets (LCC3.spread M m f) J (parting w M m f p q t0) where
  stuff _ _ := ⟨rfl, rfl⟩
  clock _ _ := rfl
  shape _ _ := rfl
  straight e _ i j h := by rw [par_h, ite_eq_right h]
  push _ _ := ⟨rfl, rfl, rfl, rfl⟩
  places _ _ _ := ⟨rfl, rfl, rfl⟩

/-- H5, PART (a), word for word -/
theorem _root_.LCC18.parting_in {k : ℕ} (w : Law) (M m f : Fin k → ℝ) (A B p q t0 : ℝ) (hlam : w.lam = 0) (hL : 0 < w.Lam) (heps : w.c.eps ≤ 1) (hthr : ContDiff ℝ 2 w.thr)
    (hK : ∀ j, 0 ≤ M j ∧ 0 ≤ m j * f j ∧ |m j| ≤ B * M j) (hD : 0 < ∑ j, M j) (hA : 0 < A) (h0 : 0 < t0) :
    let K := LCC3.spread M m f
    let U := parting w M m f p q t0
    Stuff K A ∧ Carried K B ∧ Motion w K (Ioi 0) A U ∧ Sheets K (Ioi 0) U ∧ (∀ t : ℝ, 0 < t → Within w K A t U) ∧ ∀ e, 0 < e 0 → stretch U e 1 - stretch U e 2 = 2 * p / room w (∑ j, M j) p (e 0) ∧ 0 < room w (∑ j, M j) p (e 0) :=
  ⟨stuff (fun j => ⟨(hK j).1, (hK j).2.1⟩) A, LCC15.Uni.carried fun j => (hK j).2.2, par_motion p q hL hD h0 hlam hthr isOpen_Ioi subset_rfl, par_sheets _ _ _ _ _ _ _ _,
    fun _ ht => par_within p q hL hD h0 heps hA ht, fun e he => ⟨by rw [par_stretch p q hL hD h0 he, par_stretch p q hL hD h0 he]; exact KK_part p hL hD he, room_pos p hL hD he⟩⟩
end LCC18.Uni
