import LCC17_Way
import LCC17_Fix
/-! The wave's equations for one swing of w radians per unit of time, as sums over the distance r. Six unknowns F: how much of the two swings of empty space there is at r (0, 1), the drift (2) and how it falls (3), what is not balanced in the galaxy (4), and what that adds up to (5). -/
open MeasureTheory Set Filter Topology
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
/-! ### bounds that hold for every w from 1 to 2, and evenly in w -/
/-- m is at most c, and over a step in w changes by no more than c (1 + r) times the step -/
def Bd (r c : ℝ) (m : ℝ → ℝ) : Prop := ∀ w ∈ Icc (1 : ℝ) 2, |m w| ≤ c ∧ ∀ w' ∈ Icc (1 : ℝ) 2, |m w - m w'| * Er r ≤ c * |w - w'|
namespace Bd
variable {r c c' a k : ℝ} {m m' : ℝ → ℝ} (h : 0 < r)
lemma pos (b : Bd r c m) : 0 ≤ c := (abs_nonneg _).trans (b 1 ⟨le_rfl, one_le_two⟩).1
lemma mono (b : Bd r c m) (l : c ≤ c') : Bd r c' m := fun w hw => ⟨(b w hw).1.trans l, fun w' hw' => ((b w hw).2 w' hw').trans (mul_le_mul_of_nonneg_right l (abs_nonneg _))⟩
lemma congr {m' : ℝ → ℝ} (b : Bd r c m) (e : ∀ w, m' w = m w) : Bd r c m' := by rw [show m' = m from funext e]; exact b
lemma const (l : |a| ≤ c) : Bd r c fun _ => a := fun w _ => ⟨l, fun w' _ => by rw [sub_self, abs_zero, zero_mul]; exact mul_nonneg ((abs_nonneg _).trans l) (abs_nonneg _)⟩
include h
lemma add (b : Bd r c m) (b' : Bd r c' m') : Bd r (c + c') fun w => m w + m' w := fun w hw => ⟨(abs_add_le _ _).trans (add_le_add (b w hw).1 (b' w hw).1), fun w' hw' => by
  have E := E0 h
  rw [show m w + m' w - (m w' + m' w') = (m w - m w') + (m' w - m' w') by ring, add_mul]
  refine (mul_le_mul_of_nonneg_right (abs_add_le _ _) E.le).trans ?_; rw [add_mul]; exact add_le_add ((b w hw).2 w' hw') ((b' w hw).2 w' hw')⟩
lemma smul (b : Bd r c m) (l : |a| ≤ k) : Bd r (k * c) fun w => a * m w := fun w hw => ⟨by rw [abs_mul]; exact mul_le_mul l (b w hw).1 (abs_nonneg _) ((abs_nonneg _).trans l), fun w' hw' => by
  have E := E0 h
  rw [← mul_sub, abs_mul, mul_assoc, mul_assoc]
  exact mul_le_mul l ((b w hw).2 w' hw') (by positivity) ((abs_nonneg _).trans l)⟩
lemma mul (b : Bd r c m) (b' : Bd r c' m') : Bd r (2 * (c * c')) fun w => m w * m' w := fun w hw => by
  have E := E0 h; have p := b.pos; have p' := b'.pos
  have s : |m w * m' w| ≤ c * c' := by rw [abs_mul]; exact mul_le_mul (b w hw).1 (b' w hw).1 (abs_nonneg _) p
  refine ⟨by linarith [mul_nonneg p p'], fun w' hw' => ?_⟩
  rw [show m w * m' w - m w' * m' w' = m w * (m' w - m' w') + (m w - m w') * m' w' by ring]
  have a1 : |m w * (m' w - m' w')| * Er r ≤ c * (c' * |w - w'|) := by rw [abs_mul, mul_assoc]; exact mul_le_mul (b w hw).1 ((b' w hw).2 w' hw') (by positivity) p
  have a2 : |(m w - m w') * m' w'| * Er r ≤ (c * |w - w'|) * c' := by rw [abs_mul, mul_right_comm]; exact mul_le_mul ((b w hw).2 w' hw') (b' w' hw').1 (abs_nonneg _) (by positivity)
  refine (mul_le_mul_of_nonneg_right (abs_add_le _ _) E.le).trans ?_; rw [add_mul]; linarith
lemma of_d (hd : ∀ w ∈ Icc (1 : ℝ) 2, HasDerivAt m (m' w) w) (b : ∀ w ∈ Icc (1 : ℝ) 2, |m w| ≤ c) (b' : ∀ w ∈ Icc (1 : ℝ) 2, |m' w| * Er r ≤ c) : Bd r c m := fun w hw => ⟨b w hw, fun w' hw' => by
  have E := E0 h
  have := (convex_Icc (1 : ℝ) 2).norm_image_sub_le_of_norm_hasDerivWithin_le (C := c / Er r) (fun x hx => (hd x hx).hasDerivWithinAt) (fun x hx => by rw [Real.norm_eq_abs, le_div_iff₀ E]; exact b' x hx) hw' hw
  rw [Real.norm_eq_abs, Real.norm_eq_abs] at this
  calc |m w - m w'| * Er r ≤ c / Er r * |w - w'| * Er r := mul_le_mul_of_nonneg_right this E.le
    _ = c * |w - w'| := by field_simp⟩
end Bd
section
variable {r : ℝ} (h : 0 < r)
include h
/-- powers of r and E: E is at most 1, r E too -/
lemma mn (a b k l : ℕ) : r ^ (a + k) * Er r ^ (b + k + l) ≤ r ^ a * Er r ^ b := by
  have E := E0 h
  have p : r * Er r ≤ 1 := by rw [rrh h]; exact rh1 h
  calc r ^ (a + k) * Er r ^ (b + k + l) = r ^ a * Er r ^ b * ((r * Er r) ^ k * Er r ^ l) := by ring
    _ ≤ r ^ a * Er r ^ b * (1 * 1) := by gcongr <;> first | exact pow_le_one₀ (by positivity) p | exact pow_le_one₀ E.le (E1 h)
    _ = _ := by ring
lemma rE1 : r * Er r + Er r = 1 := by rw [rrh h]; exact rhE h
lemma bw : Bd r 2 fun w => w := .of_d h (fun w _ => hasDerivAt_id' w) (fun w hw => by rw [abs_of_nonneg (by linarith [hw.1])]; exact hw.2) fun w _ => by have := E1 h; rw [abs_one]; linarith
lemma bwi : Bd r 1 fun w => w⁻¹ := .of_d h (fun w hw => hasDerivAt_inv (by linarith [hw.1] : w ≠ 0)) (fun w hw => by rw [abs_of_nonneg (inv_nonneg.2 (by linarith [hw.1]))]; exact inv_le_one_of_one_le₀ hw.1) fun w hw => by
  have : (w ^ 2)⁻¹ ≤ 1 := inv_le_one_of_one_le₀ (one_le_pow₀ hw.1)
  rw [abs_neg, abs_of_nonneg (by positivity)]; have := E1 h; have := E0 h; nlinarith
lemma bw2 : Bd r 4 fun w => w ^ 2 := .of_d h (fun w _ => sq_d w) (fun w hw => by rw [abs_of_nonneg (by positivity)]; nlinarith [hw.1, hw.2]) fun w hw => by
  have := E1 h; have := E0 h; rw [abs_of_nonneg (by linarith [hw.1])]; nlinarith [hw.1, hw.2]
lemma bwi2 : Bd r 2 fun w => (w ^ 2)⁻¹ := (((bwi h).mul h (bwi h)).mono (by norm_num)).congr fun w => by rw [sq, mul_inv]
omit h in
lemma lz {w : ℝ} (hw : w ∈ Icc (1 : ℝ) 2) (h : 0 < r) : 0 < w * xx r ∧ r ≤ w * xx r ∧ w * xx r ≤ 2.02 * r := by
  obtain ⟨a, b⟩ := xx_b h; have := hw.1; have := hw.2
  refine ⟨by nlinarith, by nlinarith, by nlinarith⟩
omit h in
lemma lz6 {w : ℝ} (hw : w ∈ Icc (1 : ℝ) 2) (h : 0 < r) : |6 / (w * xx r) ^ 2 - 1| ≤ 6 / r ^ 2 + 1 := by
  obtain ⟨a, b, _⟩ := lz hw h
  have := inv_l h b 2 6 (by norm_num); have k : 0 < 6 / (w * xx r) ^ 2 := by positivity
  rw [abs_le]; constructor <;> linarith
omit h in
lemma in_d {F F' : ℝ → ℝ} (hF : ∀ z, z ≠ 0 → HasDerivAt F (F' z) z) {w : ℝ} (hw : w ∈ Icc (1 : ℝ) 2) (h : 0 < r) : HasDerivAt (fun w => F (w * xx r)) (F' (w * xx r) * xx r) w := by
  have := HasDerivAt.comp (h₂ := F) (h := fun w : ℝ => w * xx r) w (hF _ (lz hw h).1.ne') ((hasDerivAt_id' w).mul_const (xx r))
  exact this.congr_deriv (by ring)
omit h in
lemma rhr : r / (1 + r) = r * Er r := by unfold Er; ring
lemma xE : xx r * Er r ≤ 1001 / 1000 * (r * Er r) := by have := (xx_b h).2; have := E0 h; have : xx r ≤ 1001 / 1000 * r := by linarith
                                                        nlinarith
lemma bS : Bd r (19 * (r ^ 3 * Er r ^ 3)) fun w => Sz (w * xx r) := .of_d h (fun w hw => in_d (fun z hz => Sz_d hz) hw h) (fun w hw => by
    obtain ⟨_, a, b⟩ := lz hw h; have := Sz_r h a b; rw [rhr, mul_pow] at this; have E := E0 h; have : 0 < r ^ 3 * Er r ^ 3 := by positivity
    linarith) fun w hw => by
  obtain ⟨_, a, b⟩ := lz hw h; have s := Sd_r h a b; rw [rhr, mul_pow] at s; have E := E0 h; have x := xE h; have x0 := xx_p h
  rw [abs_mul, abs_of_pos x0, mul_assoc]
  calc |Sd (w * xx r)| * (xx r * Er r) ≤ 18 * (r ^ 2 * Er r ^ 2) * (1001 / 1000 * (r * Er r)) := by gcongr
    _ = 18 * (1001 / 1000) * (r ^ 3 * Er r ^ 3) := by ring
    _ ≤ _ := by gcongr; norm_num
lemma six : (6 / r ^ 2 + 1) * (r ^ 2 * Er r ^ 2) ≤ 6 := by
  have E := E0 h; have e := rE1 h
  rw [show (6 / r ^ 2 + 1) * (r ^ 2 * Er r ^ 2) = 6 * Er r ^ 2 + (r * Er r) ^ 2 by field_simp]
  have : 0 < r * Er r := by positivity
  nlinarith
lemma bS' : Bd r (98 * (r ^ 2 * Er r ^ 2)) fun w => Sd (w * xx r) := .of_d h (fun w hw => in_d (F' := fun z => (6 / z ^ 2 - 1) * Sz z) (fun z hz => Sd_d hz) hw h) (fun w hw => by
    obtain ⟨_, a, b⟩ := lz hw h; have := Sd_r h a b; rw [rhr, mul_pow] at this; have E := E0 h; have : 0 < r ^ 2 * Er r ^ 2 := by positivity
    linarith) fun w hw => by
  obtain ⟨_, a, b⟩ := lz hw h; have s := Sz_r h a b; rw [rhr, mul_pow] at s; have E := E0 h; have x := xE h; have x0 := xx_p h; have y := lz6 hw h; have z := six h
  rw [abs_mul, abs_mul, abs_of_pos x0, mul_assoc]
  calc |6 / (w * xx r) ^ 2 - 1| * |Sz (w * xx r)| * (xx r * Er r) ≤ (6 / r ^ 2 + 1) * (16 * (r ^ 3 * Er r ^ 3)) * (1001 / 1000 * (r * Er r)) := by gcongr
    _ = 16 * (1001 / 1000) * ((6 / r ^ 2 + 1) * (r ^ 2 * Er r ^ 2)) * (r ^ 2 * Er r ^ 2) := by ring
    _ ≤ 16 * (1001 / 1000) * 6 * (r ^ 2 * Er r ^ 2) := by gcongr
    _ ≤ _ := by gcongr; norm_num
lemma bC : Bd r (7 / (r ^ 2 * Er r ^ 2)) fun w => Cz (w * xx r) := .of_d h (fun w hw => in_d (fun z hz => Cz_d hz) hw h) (fun w hw => by
    obtain ⟨_, a, _⟩ := lz hw h; have := Cz_r h a; rw [rhr, mul_pow] at this; have E := E0 h; exact this.trans (by gcongr; norm_num)) fun w hw => by
  obtain ⟨_, a, b⟩ := lz hw h; have s := Cd_r h a; rw [rhr, mul_pow] at s; have E := E0 h; have x := xE h; have x0 := xx_p h
  rw [abs_mul, abs_of_pos x0, mul_assoc]
  calc |Cd (w * xx r)| * (xx r * Er r) ≤ 6 / (r ^ 3 * Er r ^ 3) * (1001 / 1000 * (r * Er r)) := by gcongr
    _ = 6 * (1001 / 1000) / (r ^ 2 * Er r ^ 2) := by field_simp
    _ ≤ _ := by gcongr; norm_num
lemma bC' : Bd r (19 / (r ^ 3 * Er r ^ 3)) fun w => Cd (w * xx r) := .of_d h (fun w hw => in_d (F' := fun z => (6 / z ^ 2 - 1) * Cz z) (fun z hz => Cd_d hz) hw h) (fun w hw => by
    obtain ⟨_, a, _⟩ := lz hw h; have := Cd_r h a; rw [rhr, mul_pow] at this; have E := E0 h; exact this.trans (by gcongr; norm_num)) fun w hw => by
  obtain ⟨_, a, b⟩ := lz hw h; have s := Cz_r h a; rw [rhr, mul_pow] at s; have E := E0 h; have x := xE h; have x0 := xx_p h; have y := lz6 hw h; have z := six h
  rw [abs_mul, abs_mul, abs_of_pos x0, mul_assoc]
  calc |6 / (w * xx r) ^ 2 - 1| * |Cz (w * xx r)| * (xx r * Er r) ≤ (6 / r ^ 2 + 1) * (3 / (r ^ 2 * Er r ^ 2)) * (1001 / 1000 * (r * Er r)) := by gcongr
    _ = 3 * (1001 / 1000) * ((6 / r ^ 2 + 1) * (r ^ 2 * Er r ^ 2)) / (r ^ 3 * Er r ^ 3) := by field_simp
    _ ≤ 3 * (1001 / 1000) * 6 / (r ^ 3 * Er r ^ 3) := by gcongr
    _ ≤ _ := by gcongr; norm_num
lemma bt : Bd r (3 / 100000000 * Er r ^ 8) fun w => th w (r ^ 2) := fun w hw => ⟨th_E h hw, fun w' hw' => by
  have E := E0 h; have := th_L h hw hw'
  calc _ ≤ 3 / 100000000 * Er r ^ 8 * |w - w'| * Er r := by gcongr
    _ ≤ 3 / 100000000 * Er r ^ 8 * |w - w'| * 1 := by gcongr; exact E1 h
    _ = _ := by ring⟩
end
end LCC17
