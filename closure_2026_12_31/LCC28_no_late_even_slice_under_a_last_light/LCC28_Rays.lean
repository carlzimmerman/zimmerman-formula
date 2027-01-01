import LCC28_Cut

/-!
# LCC28, part 5: far out a slice is level, but for what its mass and an unsteady frame allow (second half of T1)

Go in along a ray from far away, where `q = 1`. What `q` loses on the way is paid for by the bending and by the unsteadiness of the frame.
The bending, summed over all rays with the weight r², is at most 16 pi E. So at the distance r the loss, squared and summed over all
directions, is at most a number times `E/r + J²`.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ENNReal

namespace LCC28

noncomputable section

variable {Z : Zone} {S : Slice}

/-- **The unsteadiness beyond `r` adds up to at most `J` along every ray,** counted only where `ga < 2`. The sum is taken from above (by a
function `M` that can be summed and lies above), so that nothing is asked of `N` itself. -/
def Unsteady (S : Slice) (r J : ℝ) : Prop :=
  ∀ w : Dir, ∃ M : ℝ → ℝ≥0∞, AEMeasurable M (volume.restrict (Ioi r)) ∧
    (∀ s, r < s → ENNReal.ofReal (leanN S w s) ≤ M s) ∧ ∫⁻ s in Ioi r, M s ≤ ENNReal.ofReal J

/-- if `N` can be summed along the rays, the sum from above is the sum -/
theorem unsteady_of_sum {r J : ℝ} (hm : ∀ w : Dir, AEMeasurable (leanN S w) (volume.restrict (Ioi r)))
    (h : ∀ w : Dir, ∫⁻ s in Ioi r, ENNReal.ofReal (leanN S w s) ≤ ENNReal.ofReal J) : Unsteady S r J :=
  fun w => ⟨fun s => ENNReal.ofReal (leanN S w s), (hm w).ennreal_ofReal, fun _ _ => le_rfl, h w⟩

/-- a bound beyond r is a bound beyond any place further out -/
theorem Unsteady.further {r r' J : ℝ} (h : Unsteady S r J) (hr : r ≤ r') : Unsteady S r' J := fun w => by
  obtain ⟨M, h1, h2, h3⟩ := h w
  exact ⟨M, h1.mono_set (Ioi_subset_Ioi hr), fun s hs => h2 s (hr.trans_lt hs),
    (lintegral_mono_set (Ioi_subset_Ioi hr)).trans h3⟩

/-- **From some place on it is steady.** From every place beyond `r0` one can go out along the ray to a place `a` where `q` is no higher, and
beyond `a` the unsteadiness adds up to at most `J`. This is all that T1 needs. -/
def Settles (S : Slice) (r0 J : ℝ) : Prop :=
  ∀ w : Dir, ∀ r, r0 ≤ r → ∃ a, r ≤ a ∧ q S (a • (w : Space)) ≤ q S (r • (w : Space)) ∧
    ∃ M : ℝ → ℝ≥0∞, AEMeasurable M (volume.restrict (Ioi a)) ∧
      (∀ s, a < s → ENNReal.ofReal (leanN S w s) ≤ M s) ∧ ∫⁻ s in Ioi a, M s ≤ ENNReal.ofReal J

/-- the same for `Settles` -/
theorem Settles.further {r r' J : ℝ} (h : Settles S r J) (hr : r ≤ r') : Settles S r' J := fun w s hs => h w s (hr.trans hs)

/-- what is bounded all the way is bounded from some place on -/
theorem Unsteady.settles {r J : ℝ} (h : Unsteady S r J) : Settles S r J := fun w s hs => ⟨s, le_rfl, le_rfl, h.further hs w⟩

/-- the cost that lies beyond `r` in the direction `w` -/
def beyond (S : Slice) (r : ℝ) (w : Space) : ℝ≥0∞ :=
  ∫⁻ s in Ioi r, ENNReal.ofReal (s ^ 2) * ENNReal.ofReal (cost S (s • w))

/-- the cost is nowhere negative -/
theorem cost_nonneg (h2 : H2 Z S) {x : Space} (hx : x ∈ far Z.R1) : 0 ≤ cost S x :=
  mul_nonneg (by positivity) (h2.m_nonneg x hx)

/-- **the whole cost, over all directions, is at most 16 pi E** -/
theorem all_cost (h2 : H2 Z S) {r : ℝ} (hr : Z.R1 ≤ r) : ∫⁻ w : Dir, beyond S r w ∂dirs ≤ ENNReal.ofReal (16 * Real.pi * Z.E) := by
  have hi : Integrable (cost S) (volume.restrict (far Z.R1)) := h2.finite
  calc ∫⁻ w : Dir, beyond S r w ∂dirs
      ≤ ∫⁻ w : Dir, (∫⁻ s in Ioi Z.R1, ENNReal.ofReal (s ^ 2) * ENNReal.ofReal (cost S (s • (w : Space)))) ∂dirs :=
        lintegral_mono fun w => lintegral_mono_set (Ioi_subset_Ioi hr)
    _ = ∫⁻ x in far Z.R1, ENNReal.ofReal (cost S x) :=
        (lintegral_polar Z.R1_pos.le (g := fun x => ENNReal.ofReal (cost S x)) hi.1.aemeasurable.ennreal_ofReal).symm
    _ = ENNReal.ofReal (∫ x in far Z.R1, cost S x) :=
        (ofReal_integral_eq_lintegral_ofReal hi
          ((ae_restrict_mem (isOpen_far _).measurableSet).mono fun x hx => cost_nonneg h2 hx)).symm
    _ ≤ _ := ENNReal.ofReal_le_ofReal h2.mass

/-- the slope of `q`, split with a free number `θ` between what the distance and what the cost pays -/
theorem slope_split (h2 : H2 Z S) (h3 : H3 Z S) {w : Space} (hw : ‖w‖ = 1) {s θ : ℝ} (hs : Z.R1 < s) (ho : Z.om s ≤ 1 / 2)
    (hθ : 0 < θ) : |deriv (ray (q S) w) s|
      ≤ 3 / 2 * θ / s ^ 2 + (21 * leanN S w s + 36 / θ * (s ^ 2 * cost S (s • w))) := by
  have hx := ray_mem Z.R1_pos.le hw hs
  have hs0 : 0 < s := Z.R1_pos.trans hs
  have hc := cost_nonneg h2 hx
  have hq := q_rate h2 h3 hw hs
  rcases lt_or_ge (S.ga (s • w)) 2 with hg | hg
  · have hn := ray_norm hw hs0.le
    have h4 := hq.1 hg
    have hA := A_cost h2 h3 hx (by rw [hn]; exact ho) hg
    set a := 2 * √3 * S.ka (s • w) * S.v (s • w) + S.nu (s • w) with ha
    have hN := h3.N_nonneg _ hx
    have ha0 : 0 ≤ a := by
      have := h2.v_pos _ hx; have := h2.ka_nonneg _ hx; have := h2.nu_nonneg _ hx; positivity
    have e1 : a ≤ θ / s ^ 2 + 24 / θ * (s ^ 2 * cost S (s • w)) := by
      have h5 : a ≤ θ / s ^ 2 + s ^ 2 / (4 * θ) * a ^ 2 := by
        have h6 : 0 ≤ (2 * θ - s ^ 2 * a) ^ 2 / (4 * θ * s ^ 2) := by positivity
        have h7 : (2 * θ - s ^ 2 * a) ^ 2 / (4 * θ * s ^ 2) = θ / s ^ 2 + s ^ 2 / (4 * θ) * a ^ 2 - a := by
          field_simp; ring
        linarith
      have h8 : s ^ 2 / (4 * θ) * a ^ 2 ≤ s ^ 2 / (4 * θ) * (96 * cost S (s • w)) :=
        mul_le_mul_of_nonneg_left hA (by positivity)
      have h9 : s ^ 2 / (4 * θ) * (96 * cost S (s • w)) = 24 / θ * (s ^ 2 * cost S (s • w)) := by field_simp; ring
      linarith
    rw [leanN, ite_eq_left hg]
    have ho0 := Z.om_nonneg s
    calc |deriv (ray (q S) w) s| ≤ (1 + Z.om s) * (a + 14 * S.N (s • w)) := h4
      _ ≤ 3 / 2 * (a + 14 * S.N (s • w)) := mul_le_mul_of_nonneg_right (by linarith) (by positivity)
      _ ≤ 3 / 2 * (θ / s ^ 2 + 24 / θ * (s ^ 2 * cost S (s • w)) + 14 * S.N (s • w)) := by linarith
      _ = _ := by ring
  · rw [hq.2 hg, abs_zero, leanN, ite_eq_right hg.not_gt]
    positivity

/-- **one ray:** what `q` has lost at the distance r, squared -/
theorem one_ray (h2 : H2 Z S) (h3 : H3 Z S) {r J : ℝ} (hr : Z.R1 < r) (ho : ∀ s, r ≤ s → Z.om s ≤ 1 / 2) (hJ0 : 0 ≤ J)
    (hJ : Settles S r J) (w : Dir) :
    ENNReal.ofReal ((1 - q S (r • (w : Space))) ^ 2)
      ≤ ENNReal.ofReal (432 / r) * beyond S r w + ENNReal.ofReal (882 * J ^ 2) := by
  have hw := dir_norm w
  have hr0 : 0 < r := Z.R1_pos.trans hr
  obtain ⟨a, hra, hqa, M, hM1, hM2, hM3⟩ := hJ w r le_rfl
  have ha1 : Z.R1 < a := hr.trans_le hra
  have ha0 : 0 < a := hr0.trans_le hra
  have hba : beyond S a w ≤ beyond S r w := lintegral_mono_set (Ioi_subset_Ioi hra)
  by_cases ht : beyond S r w = ∞
  · rw [ht, ENNReal.mul_top (by rw [Ne, ENNReal.ofReal_eq_zero, not_le]; positivity), top_add]; exact le_top
  obtain ⟨I, hI0, hI⟩ : ∃ I : ℝ, 0 ≤ I ∧ beyond S r w = ENNReal.ofReal I :=
    ⟨(beyond S r w).toReal, ENNReal.toReal_nonneg, (ENNReal.ofReal_toReal ht).symm⟩
  have hx := ray_mem Z.R1_pos.le hw hr
  have hq := q_range h2 h3 hx
  have key : ∀ θ : ℝ, 0 < θ → 1 - q S (r • (w : Space)) ≤ 3 / (2 * r) * θ + 36 * I / θ + 21 * J := fun θ hθ => by
    have h4 := rise_to (h := ray (q S) w) (a := a) (M := 1)
      (fun s hs => (q_slope h3 hw (ha1.trans_le hs)).differentiableAt) (ray_tendsto (q_far h2 h3) hw)
    have h5 : ∫⁻ s in Ioi a, ENNReal.ofReal |deriv (ray (q S) w) s|
        ≤ ∫⁻ s in Ioi a, (ENNReal.ofReal (3 / 2 * θ / s ^ 2) + (ENNReal.ofReal 21 * M s
          + ENNReal.ofReal (36 / θ) * (ENNReal.ofReal (s ^ 2) * ENNReal.ofReal (cost S (s • (w : Space)))))) := by
      refine setLIntegral_mono' measurableSet_Ioi fun s hs => ?_
      have hs1 : Z.R1 < s := ha1.trans hs
      have hs0 : 0 < s := Z.R1_pos.trans hs1
      have hc := cost_nonneg h2 (ray_mem Z.R1_pos.le hw hs1)
      have hl : 0 ≤ leanN S w s := by
        unfold leanN; split_ifs
        · exact h3.N_nonneg _ (ray_mem Z.R1_pos.le hw hs1)
        · exact le_rfl
      refine (ENNReal.ofReal_le_ofReal (slope_split h2 h3 hw hs1 (ho s (hra.trans (le_of_lt hs))) hθ)).trans ?_
      rw [ENNReal.ofReal_add (by positivity) (by positivity), ENNReal.ofReal_add (by positivity) (by positivity),
        ENNReal.ofReal_mul (by norm_num : (0 : ℝ) ≤ 21), ENNReal.ofReal_mul (by positivity : (0 : ℝ) ≤ 36 / θ),
        ENNReal.ofReal_mul (by positivity : (0 : ℝ) ≤ s ^ 2)]
      gcongr
      exact hM2 s hs
    rw [lintegral_add_left (by fun_prop), lintegral_add_left' (hM1.const_mul _), lintegral_const_mul'' _ hM1,
      lintegral_const_mul' _ _ ENNReal.ofReal_ne_top, sum_inv_sq ha0 (by positivity)] at h5
    have h6 := h4.trans h5
    rw [show (∫⁻ s in Ioi a, ENNReal.ofReal (s ^ 2) * ENNReal.ofReal (cost S (s • (w : Space)))) = beyond S a w from rfl] at h6
    have h7 : ENNReal.ofReal 21 * ∫⁻ s in Ioi a, M s ≤ ENNReal.ofReal (21 * J) := by
      rw [ENNReal.ofReal_mul (by norm_num)]; gcongr
    have h8 : ENNReal.ofReal (1 - q S (a • (w : Space)))
        ≤ ENNReal.ofReal (3 / 2 * θ / r + (21 * J + 36 / θ * I)) := by
      rw [ENNReal.ofReal_add (by positivity) (by positivity), ENNReal.ofReal_add (by positivity) (by positivity),
        ENNReal.ofReal_mul (by positivity : (0 : ℝ) ≤ 36 / θ), ← hI]
      exact h6.trans (by gcongr)
    have h9 := (ENNReal.ofReal_le_ofReal_iff (by positivity)).mp h8
    have h10 : 3 / 2 * θ / r + (21 * J + 36 / θ * I) = 3 / (2 * r) * θ + 36 * I / θ + 21 * J := by field_simp; ring
    linarith
  have h10 := best_split (by linarith [hq.2]) (by positivity) (by positivity) key
  rw [hI, ← ENNReal.ofReal_mul (by positivity), ← ENNReal.ofReal_add (by positivity) (by positivity)]
  refine ENNReal.ofReal_le_ofReal (h10.trans (le_of_eq ?_))
  field_simp; ring

/-- **T1, all directions.** At the distance r, `(1 - q)²` summed over all directions is at most `6912 pi (E/r + J²)`. Here `J` need bound
the unsteadiness only from some place on along each ray, as in `Settles`. -/
theorem sum_of_q (h2 : H2 Z S) (h3 : H3 Z S) {r J : ℝ} (hr : Z.R1 < r) (ho : ∀ s, r ≤ s → Z.om s ≤ 1 / 2) (hJ0 : 0 ≤ J)
    (hJ : Settles S r J) :
    ∫⁻ w : Dir, ENNReal.ofReal ((1 - q S (r • (w : Space))) ^ 2) ∂dirs
      ≤ ENNReal.ofReal (6912 * Real.pi * (Z.E / r + J ^ 2)) := by
  have hr0 : 0 < r := Z.R1_pos.trans hr
  have hE := Z.E_pos
  have hpi := Real.pi_pos
  calc _ ≤ ∫⁻ w : Dir, (ENNReal.ofReal (432 / r) * beyond S r w + ENNReal.ofReal (882 * J ^ 2)) ∂dirs :=
        lintegral_mono fun w => one_ray h2 h3 hr ho hJ0 hJ w
    _ = ENNReal.ofReal (432 / r) * ∫⁻ w : Dir, beyond S r w ∂dirs + ENNReal.ofReal (882 * J ^ 2) * ENNReal.ofReal (4 * Real.pi) := by
        rw [lintegral_add_right _ measurable_const, lintegral_const_mul' _ _ ENNReal.ofReal_ne_top, lintegral_const, dirs_univ]
    _ ≤ ENNReal.ofReal (432 / r) * ENNReal.ofReal (16 * Real.pi * Z.E)
          + ENNReal.ofReal (882 * J ^ 2) * ENNReal.ofReal (4 * Real.pi) := by
        gcongr; exact all_cost h2 hr.le
    _ = ENNReal.ofReal (432 / r * (16 * Real.pi * Z.E) + 882 * J ^ 2 * (4 * Real.pi)) := by
        rw [← ENNReal.ofReal_mul (by positivity), ← ENNReal.ofReal_mul (by positivity),
          ← ENNReal.ofReal_add (by positivity) (by positivity)]
    _ ≤ _ := by
        refine ENNReal.ofReal_le_ofReal ?_
        have e : 6912 * Real.pi * (Z.E / r + J ^ 2)
            = 432 / r * (16 * Real.pi * Z.E) + 882 * J ^ 2 * (4 * Real.pi) + 3384 * Real.pi * J ^ 2 := by
          field_simp; ring
        rw [e]; have : 0 ≤ 3384 * Real.pi * J ^ 2 := by positivity
        linarith

/-- **T1 as asked:** the same with `J` a bound, over all rays, for the whole unsteadiness beyond r where `ga < 2` -/
theorem sum_of_q_all (h2 : H2 Z S) (h3 : H3 Z S) {r J : ℝ} (hr : Z.R1 < r) (ho : ∀ s, r ≤ s → Z.om s ≤ 1 / 2) (hJ0 : 0 ≤ J)
    (hJ : Unsteady S r J) :
    ∫⁻ w : Dir, ENNReal.ofReal ((1 - q S (r • (w : Space))) ^ 2) ∂dirs
      ≤ ENNReal.ofReal (6912 * Real.pi * (Z.E / r + J ^ 2)) := sum_of_q h2 h3 hr ho hJ0 hJ.settles

end

end LCC28
