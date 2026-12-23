import GRD1_Statement
import SOB1.Flux
import SOB1.Renorm

/-! GRD1, part A, file 1. The integral functional F(G) = int K.Pf (G t) dmu on L^2(mu; E) for a finite measure mu:
convexity inequality with an exact gap (`Pf_gap`), quadratic upper bound (`Pf_upper`), coercivity, and "gap to zero implies norm to zero".
Everything later uses only the bundle `Nice`. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PA

/-- what the limit argument needs to know about F, its gradient D and the gap in the convexity inequality -/
structure Nice {H : Type*} [NormedAddCommGroup H] [InnerProductSpace ℝ H] (F : H → ℝ) (D : H → H) (gap : H → ℝ) : Prop where
  gap_nonneg : ∀ b, 0 ≤ gap b
  lower : ∀ y z, F y + inner ℝ (D y) (z - y) + gap (z - y) ≤ F z
  upper : ∃ C, 0 ≤ C ∧ ∀ y z, F z ≤ F y + inner ℝ (D y) (z - y) + C * ‖z - y‖ ^ 2
  coer : ∃ c₁ > 0, ∃ c₂, 0 ≤ c₂ ∧ ∀ y, c₁ * ‖y‖ ^ 2 - c₂ ≤ F y
  small : ∀ δ > 0, ∃ θ > 0, ∀ b, gap b < θ → ‖b‖ < δ

section Pointwise
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] (K : SOB1.Coef)

/-- the constant of the gap -/
def kgap : ℝ := 2 * K.c / K.a0 ^ 2 / 8 * min (1 / (16 * K.a0)) (1 / 2)

theorem kgap_pos : 0 < kgap K := by
  have := K.c_pos; have := K.a0_pos
  unfold kgap
  exact mul_pos (by positivity) (lt_min (by positivity) (by norm_num))

theorem Pf_gap (y z : E) :
    K.Pf y + inner ℝ (K.Df y) (z - y) + kgap K * (min ‖z - y‖ 1 * ‖z - y‖ ^ 2) ≤ K.Pf z := by
  have hc := K.c_pos; have ha := K.a0_pos
  set h : E := (1 / 2 : ℝ) • (z - y) with hh
  have hz : z - y = h + h := by rw [hh, ← add_smul]; norm_num
  have h1 := K.Pf_subgrad y (y + h)
  have h2 := K.Pf_subgrad (y + h) z
  rw [show y + h - y = h by abel] at h1
  rw [show z - (y + h) = h by rw [← sub_sub, hz]; abel] at h2
  have h3 := SOB1.RN.formB_lower ha y h
  have h4 : inner ℝ (K.Df (y + h)) h - inner ℝ (K.Df y) h =
      2 * K.c / K.a0 ^ 2 * inner ℝ (SOB1.gB K.a0 (y + h) - SOB1.gB K.a0 y) h := by
    rw [SOB1.Df_eq, SOB1.Df_eq, real_inner_smul_left, real_inner_smul_left, inner_sub_left]; ring
  have h5 : inner ℝ (K.Df y) (z - y) = inner ℝ (K.Df y) h + inner ℝ (K.Df y) h := by rw [hz, inner_add_right]
  have hn : ‖h‖ = ‖z - y‖ / 2 := by rw [hh, norm_smul]; norm_num; ring
  have hb := norm_nonneg (z - y)
  set q := min (1 / (16 * K.a0)) (1 / 2)
  have hq : 0 ≤ q := le_min (by positivity) (by norm_num)
  have h6 : q * min ‖z - y‖ 1 ≤ min ((‖y‖ + ‖h‖) / (8 * K.a0)) (1 / 2) := by
    refine le_min ?_ ?_
    · calc q * min ‖z - y‖ 1 ≤ 1 / (16 * K.a0) * ‖z - y‖ :=
            mul_le_mul (min_le_left _ _) (min_le_left _ _) (le_min hb zero_le_one) (by positivity)
        _ = ‖h‖ / (8 * K.a0) := by rw [hn]; field_simp; ring
        _ ≤ _ := div_le_div_of_nonneg_right (by linarith [norm_nonneg y]) (by positivity)
    · calc q * min ‖z - y‖ 1 ≤ 1 / 2 * 1 :=
            mul_le_mul (min_le_right _ _) (min_le_right _ _) (le_min hb zero_le_one) (by norm_num)
        _ = 1 / 2 := by norm_num
  have h7 : 1 / 2 * (q * min ‖z - y‖ 1) * ‖h‖ ^ 2 ≤ inner ℝ (SOB1.gB K.a0 (y + h) - SOB1.gB K.a0 y) h :=
    le_trans (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left h6 (by norm_num)) (sq_nonneg _)) h3
  have h8 := mul_le_mul_of_nonneg_left h7 (show 0 ≤ 2 * K.c / K.a0 ^ 2 by positivity)
  have h9 : 2 * K.c / K.a0 ^ 2 * (1 / 2 * (q * min ‖z - y‖ 1) * ‖h‖ ^ 2) =
      kgap K * (min ‖z - y‖ 1 * ‖z - y‖ ^ 2) := by
    rw [hn]; simp only [kgap, q]; ring
  linarith

theorem Pf_upper (y z : E) :
    K.Pf z ≤ K.Pf y + inner ℝ (K.Df y) (z - y) + 2 * K.c / K.a0 ^ 2 * 2 * ‖z - y‖ ^ 2 := by
  have hc := K.c_pos; have ha := K.a0_pos
  have h1 := K.Pf_subgrad z y
  rw [← neg_sub z y, inner_neg_right] at h1
  have h4 : inner ℝ (K.Df z) (z - y) - inner ℝ (K.Df y) (z - y) =
      2 * K.c / K.a0 ^ 2 * inner ℝ (SOB1.gB K.a0 z - SOB1.gB K.a0 y) (z - y) := by
    rw [SOB1.Df_eq, SOB1.Df_eq, real_inner_smul_left, real_inner_smul_left, inner_sub_left]; ring
  have h5 : inner ℝ (SOB1.gB K.a0 z - SOB1.gB K.a0 y) (z - y) ≤ 2 * ‖z - y‖ ^ 2 := by
    refine (real_inner_le_norm _ _).trans ?_
    have := mul_le_mul_of_nonneg_right (SOB1.gB_lip (E := E) ha z y) (norm_nonneg (z - y))
    linarith [this, sq (‖z - y‖)]
  have h6 := mul_le_mul_of_nonneg_left h5 (show 0 ≤ 2 * K.c / K.a0 ^ 2 by positivity)
  linarith

end Pointwise

section Integrated
variable {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] (K : SOB1.Coef)

/-- F(G) = int K.Pf (G t) dmu -/
def Fi (G : Lp E 2 μ) : ℝ := ∫ t, K.Pf (G t) ∂μ

/-- the gap, integrated -/
def gapi (b : Lp E 2 μ) : ℝ := kgap K * ∫ t, min ‖b t‖ 1 * ‖b t‖ ^ 2 ∂μ

variable {μ}

/-- K.Df of a field, as an element of L^2 -/
def Di (G : Lp E 2 μ) : Lp E 2 μ :=
  (MemLp.of_le_mul (Lp.memLp G) (K.Df_continuous.comp_aestronglyMeasurable (Lp.aestronglyMeasurable G))
    (Eventually.of_forall fun x => K.Df_bound (G x))).toLp _

theorem Di_ae (G : Lp E 2 μ) : Di K G =ᵐ[μ] fun t => K.Df (G t) := MemLp.coeFn_toLp _

theorem int_normsq (G : Lp E 2 μ) : Integrable (fun t => ‖G t‖ ^ 2) μ := by
  have h := L2.integrable_inner (𝕜 := ℝ) G G
  simpa using h

theorem normsq_eq (G : Lp E 2 μ) : ‖G‖ ^ 2 = ∫ t, ‖G t‖ ^ 2 ∂μ := by
  rw [← real_inner_self_eq_norm_sq, L2.inner_def]
  simp

theorem int_Pf (G : Lp E 2 μ) : Integrable (fun t => K.Pf (G t)) μ := by
  refine Integrable.mono' ((int_normsq G).const_mul (K.c / K.a0 ^ 2))
    (K.Pf_continuous.comp_aestronglyMeasurable (Lp.aestronglyMeasurable G)) ?_
  exact Eventually.of_forall fun x => by rw [Real.norm_eq_abs]; exact K.Pf_abs_le (G x)

theorem int_gap (b : Lp E 2 μ) : Integrable (fun t => min ‖b t‖ 1 * ‖b t‖ ^ 2) μ := by
  have hm := (Lp.aestronglyMeasurable b).norm
  refine Integrable.mono' (int_normsq b) ((hm.inf aestronglyMeasurable_const).mul (hm.pow 2)) ?_
  refine Eventually.of_forall fun x => ?_
  have h0 : 0 ≤ min ‖b x‖ 1 := le_min (norm_nonneg _) zero_le_one
  rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg h0 (sq_nonneg _))]
  exact mul_le_of_le_one_left (sq_nonneg _) (min_le_right _ _)

theorem Fi_lower (y z : Lp E 2 μ) : Fi μ K y + inner ℝ (Di K y) (z - y) + gapi μ K (z - y) ≤ Fi μ K z := by
  unfold Fi gapi
  have i1 := int_Pf K y
  have i2 := L2.integrable_inner (𝕜 := ℝ) (Di K y) (z - y)
  have i3 := (int_gap (z - y)).const_mul (kgap K)
  have i12 : Integrable (fun x => K.Pf (y x) + inner ℝ ((Di K y) x) ((z - y) x)) μ := i1.add i2
  rw [L2.inner_def, ← integral_const_mul, ← integral_add i1 i2, ← integral_add i12 i3]
  refine integral_mono_ae (i12.add i3) (int_Pf K z) ?_
  filter_upwards [Di_ae K y, Lp.coeFn_sub z y] with x h1 h2
  rw [h1, h2, Pi.sub_apply]
  exact Pf_gap K (y x) (z x)

theorem Fi_upper (y z : Lp E 2 μ) :
    Fi μ K z ≤ Fi μ K y + inner ℝ (Di K y) (z - y) + 2 * K.c / K.a0 ^ 2 * 2 * ‖z - y‖ ^ 2 := by
  unfold Fi
  have i1 := int_Pf K y
  have i2 := L2.integrable_inner (𝕜 := ℝ) (Di K y) (z - y)
  have i3 := (int_normsq (z - y)).const_mul (2 * K.c / K.a0 ^ 2 * 2)
  have i12 : Integrable (fun x => K.Pf (y x) + inner ℝ ((Di K y) x) ((z - y) x)) μ := i1.add i2
  rw [L2.inner_def, normsq_eq, ← integral_const_mul, ← integral_add i1 i2, ← integral_add i12 i3]
  refine integral_mono_ae (int_Pf K z) (i12.add i3) ?_
  filter_upwards [Di_ae K y, Lp.coeFn_sub z y] with x h1 h2
  rw [h1, h2, Pi.sub_apply]
  exact Pf_upper K (y x) (z x)

variable [IsFiniteMeasure μ]

theorem Fi_coer (y : Lp E 2 μ) : K.c / K.a0 ^ 2 / 2 * ‖y‖ ^ 2 - 2 * K.c * μ.real univ ≤ Fi μ K y := by
  unfold Fi
  have i1 := ((int_normsq y).const_mul (K.c / K.a0 ^ 2)).div_const 2
  have h := integral_mono (i1.sub (integrable_const (2 * K.c))) (int_Pf K y) fun x => K.Pf_ge (y x)
  simp only [Pi.sub_apply] at h
  rw [integral_sub i1 (integrable_const _), integral_div, integral_const_mul, ← normsq_eq, integral_const, smul_eq_mul] at h
  linarith

theorem normsq_le_gap (b : Lp E 2 μ) {t : ℝ} (h0 : 0 < t) (h1 : t ≤ 1) :
    ‖b‖ ^ 2 ≤ t ^ 2 * μ.real univ + 1 / t * ∫ x, min ‖b x‖ 1 * ‖b x‖ ^ 2 ∂μ := by
  have i3 := (int_gap b).const_mul (1 / t)
  have h := integral_mono (int_normsq b) ((integrable_const (t ^ 2)).add i3) fun x => by
    show ‖b x‖ ^ 2 ≤ t ^ 2 + 1 / t * (min ‖b x‖ 1 * ‖b x‖ ^ 2)
    have hb := norm_nonneg (b x)
    have hm : 0 ≤ min ‖b x‖ 1 := le_min hb zero_le_one
    rcases le_total ‖b x‖ t with hle | hle
    · have : ‖b x‖ ^ 2 ≤ t ^ 2 := pow_le_pow_left₀ hb hle 2
      have : 0 ≤ 1 / t * (min ‖b x‖ 1 * ‖b x‖ ^ 2) := by positivity
      linarith
    · have h2 : t ≤ min ‖b x‖ 1 := le_min hle h1
      have h3 : 1 ≤ 1 / t * min ‖b x‖ 1 := by rw [one_div, ← div_eq_inv_mul, le_div_iff₀ h0]; linarith
      have h4 := mul_le_mul_of_nonneg_right h3 (sq_nonneg ‖b x‖)
      nlinarith [sq_nonneg t]
  simp only [Pi.add_apply] at h
  rw [integral_add (integrable_const _) i3, integral_const_mul, ← normsq_eq, integral_const, smul_eq_mul] at h
  linarith

theorem nice : Nice (Fi (E := E) μ K) (Di K) (gapi μ K) where
  gap_nonneg b := mul_nonneg (kgap_pos K).le
    (integral_nonneg fun x => mul_nonneg (le_min (norm_nonneg _) zero_le_one) (sq_nonneg _))
  lower := Fi_lower K
  upper := ⟨_, by have := K.c_pos; have := K.a0_pos; positivity, Fi_upper K⟩
  coer := ⟨K.c / K.a0 ^ 2 / 2, by have := K.c_pos; have := K.a0_pos; positivity, 2 * K.c * μ.real univ,
    mul_nonneg (by have := K.c_pos; positivity) measureReal_nonneg, Fi_coer K⟩
  small := by
    intro δ hδ
    have hk := kgap_pos K
    have hM : 0 ≤ μ.real univ := measureReal_nonneg
    set M := μ.real univ
    set t := min 1 (δ ^ 2 / (2 * (M + 1)))
    have ht0 : 0 < t := lt_min one_pos (by positivity)
    have ht1 : t ≤ 1 := min_le_left _ _
    have ht2 : t * (2 * (M + 1)) ≤ δ ^ 2 := by
      rw [← le_div_iff₀ (by positivity)]; exact min_le_right _ _
    refine ⟨kgap K * (t * (δ ^ 2 / 4)), by positivity, fun b hb => ?_⟩
    have hb' : ∫ x, min ‖b x‖ 1 * ‖b x‖ ^ 2 ∂μ < t * (δ ^ 2 / 4) := lt_of_mul_lt_mul_left hb hk.le
    have h := normsq_le_gap b ht0 ht1
    have h2 : 1 / t * ∫ x, min ‖b x‖ 1 * ‖b x‖ ^ 2 ∂μ < δ ^ 2 / 4 := by
      rw [one_div, ← div_eq_inv_mul, div_lt_iff₀ ht0]; linarith
    have h3 : t ^ 2 * M ≤ δ ^ 2 / 2 := by nlinarith [mul_nonneg ht0.le hM, mul_nonneg (mul_nonneg ht0.le hM) (sub_nonneg.2 ht1)]
    refine lt_of_pow_lt_pow_left₀ 2 hδ.le ?_
    have : 0 < δ ^ 2 := by positivity
    linarith

end Integrated
end GRD1.PA
