import LCC28_Rays

/-!
# LCC28, part 6: the unsteadiness of the far frame along a ray is small (T2)

Three stretches of a ray. Where `f ≤ (1 - δ) r` the slice is far below the last light and the frame is steady like r^(-3/2). Where
`f > (1 - δ) r` but `u` is large, it is steady like the scale to the power -3/2, and this stretch is no longer than the scale. Where
`f > (1 - δ) r` and `u` is small, `u` only falls outward, and once it has left it does not come back; so this is one stretch, and the sum
of the unsteadiness over it is a logarithm over the root of the scale.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped ENNReal

namespace LCC28

noncomputable section

variable {Z : Zone} {S : Slice}

/-- the slice is well below the last light beyond `l`: there `f < r/2` -/
def LowBeyond (Z : Zone) (S : Slice) (l : ℝ) : Prop := ∀ x ∈ far Z.R1, l < ‖x‖ → S.f x < ‖x‖ / 2

/-- the slope of the slice along a ray exists -/
theorem ray_slope {T : ℝ} (h1 : H1 Z T S) {w : Space} (hw : ‖w‖ = 1) {r : ℝ} (hr : Z.R1 < r) :
    DifferentiableAt ℝ (ray S.f w) r := by
  have h := h1.slopes _ (ray_mem Z.R1_pos.le hw hr)
  exact h.comp r ((differentiableAt_id).smul_const w)

/-- **below the light:** where `f ≤ (1 - δ) r`, `u ≤ - (δ/2) r` -/
theorem u_low (h5 : H5 Z S) {w : Space} (hw : ‖w‖ = 1) {s : ℝ} (hs : Z.R1 < s) (h : S.f (s • w) ≤ (1 - Z.δ) * s) :
    S.u (s • w) ≤ -(Z.δ / 2 * s) := by
  have h1 := (abs_le.mp (h5.u_near _ (ray_mem Z.R1_pos.le hw hs))).2
  rw [ray_norm hw (Z.R1_pos.trans hs).le] at h1
  linarith

/-- **`u` falls at a rate of at least 1/10 where `ga < 2`** -/
theorem u_falls (h3 : H3 Z S) (h4 : H4' Z S) (h5 : H5' Z S) {w : Space} (hw : ‖w‖ = 1) {s : ℝ} (hs : Z.R1 < s)
    (ho : Z.om s ≤ 1 / 100) (hg : S.ga (s • w) < 2) : deriv (ray S.u w) s ≤ -(1 / 10) := by
  have h1 := h3.ga_ge _ (ray_mem Z.R1_pos.le hw hs)
  have h6 := h5.u_rate w hw s hs hg
  have h7 := (abs_le.mp (h4 w hw s hs hg)).2
  have h8 : √(1 - 1 / S.ga (s • w) ^ 2) ≤ 867 / 1000 := by
    rw [Real.sqrt_le_left (by norm_num)]
    have h9 : 1 / 4 ≤ 1 / S.ga (s • w) ^ 2 := by
      rw [div_le_div_iff₀ (by norm_num) (by positivity)]; nlinarith
    norm_num at h9 ⊢; linarith
  linarith

/-- **no way back:** once `u` is at or below `- δ r0/2` it stays there -/
theorem no_way_back (h5 : H5 Z S) (h7 : H7 Z S) {w : Space} (hw : ‖w‖ = 1) {r0 a b : ℝ} (hr0 : Z.R1 < r0) (ha : r0 ≤ a) (hab : a ≤ b)
    (hu : S.u (a • w) ≤ -(Z.δ / 2 * r0)) : S.u (b • w) ≤ -(Z.δ / 2 * r0) := by
  have hδ := Z.δ_pos
  have hd : ∀ s ∈ Icc a b, DifferentiableAt ℝ (ray S.u w) s := fun s hs => h5.u_slope w hw s (by linarith [hs.1])
  have hcont : ContinuousOn (ray S.u w) (Icc a b) := fun s hs => (hd s hs).continuousAt.continuousWithinAt
  set P : Set ℝ := {s ∈ Icc a b | ray S.u w s ≤ -(Z.δ / 2 * r0)} with hP
  have hPc : IsCompact P := by
    have : IsClosed P := hcont.preimage_isClosed_of_isClosed isClosed_Icc isClosed_Iic
    exact isCompact_Icc.of_isClosed_subset this fun s hs => hs.1
  obtain ⟨m, hm, hmax⟩ := hPc.exists_isGreatest ⟨a, left_mem_Icc.mpr hab, hu⟩
  by_contra hb
  have hmb : m < b := lt_of_le_of_ne hm.1.2 fun e => hb (e ▸ hm.2)
  have hanti : AntitoneOn (ray S.u w) (Icc m b) := by
    refine antitoneOn_of_deriv_nonpos (convex_Icc m b) (hcont.mono (Icc_subset_Icc_left hm.1.1)) ?_ ?_
    · rw [interior_Icc]
      exact fun s hs => (hd s ⟨hm.1.1.trans hs.1.le, hs.2.le⟩).differentiableWithinAt
    · rw [interior_Icc]
      intro s hs
      have hsr : Z.R1 < s := by linarith [hm.1.1, hs.1]
      refine h7 w hw s hsr ?_
      by_contra hf
      have h8 := u_low h5 hw hsr (not_lt.mp hf)
      have h9 : s ∈ P := by
        refine ⟨⟨hm.1.1.trans hs.1.le, hs.2.le⟩, h8.trans ?_⟩
        have : r0 ≤ s := by linarith [hm.1.1, hs.1]
        nlinarith
      exact absurd (hmax h9) (not_le.mpr hs.1)
  exact hb ((hanti (left_mem_Icc.mpr hmb.le) (right_mem_Icc.mpr hmb.le) hmb.le).trans hm.2)

/-- **One stretch.** On a stretch `P` of a line `U` only falls and stays between -c and c. Then the sum of its fall, weighed with
`1/√(1 + U²)`, is at most `2 arsinh c`, however long the stretch is. -/
theorem one_stretch {U : ℝ → ℝ} {r0 c l : ℝ} {P : Set ℝ} (hd : ∀ s, r0 ≤ s → DifferentiableAt ℝ U s) (hP0 : ∀ s ∈ P, r0 < s)
    (hPl : ∀ s ∈ P, s ≤ l) (hconv : ∀ s1 ∈ P, ∀ s2 ∈ P, ∀ s, s1 ≤ s → s ≤ s2 → s ∈ P) (hPc : ∀ s ∈ P, |U s| ≤ c)
    (hfall : ∀ s ∈ P, deriv U s ≤ 0) : ∃ M : ℝ → ℝ≥0∞, AEMeasurable M (volume.restrict (Ioi r0)) ∧
      (∀ s ∈ P, ENNReal.ofReal (-deriv U s / √(1 + U s ^ 2)) ≤ M s) ∧ ∫⁻ s in Ioi r0, M s ≤ ENNReal.ofReal (2 * Real.arsinh c) := by
  rcases P.eq_empty_or_nonempty with hPe | hPn
  · exact ⟨0, measurable_const.aemeasurable, by simp [hPe], by simp⟩
  have hUc : ContinuousOn U (Ici r0) := fun s hs => (hd s hs).continuousAt.continuousWithinAt
  have hbb : BddBelow P := ⟨r0, fun s hs => (hP0 s hs).le⟩
  have hba : BddAbove P := ⟨l, hPl⟩
  have hclos : P ⊆ {s ∈ Ici r0 | U s ∈ Icc (-c) c} := fun s hs => ⟨(hP0 s hs).le, abs_le.mp (hPc s hs)⟩
  have hcl : IsClosed {s ∈ Ici r0 | U s ∈ Icc (-c) c} := hUc.preimage_isClosed_of_isClosed isClosed_Ici isClosed_Icc
  have hia := closure_minimal hclos hcl (csInf_mem_closure hPn hbb)
  have hib := closure_minimal hclos hcl (csSup_mem_closure hPn hba)
  set a := sInf P
  set b := sSup P
  have hab : a ≤ b := csInf_le_csSup hPn hbb hba
  have hin : ∀ s ∈ Ioo a b, s ∈ P := fun s hs => by
    obtain ⟨s1, h1P, hs1⟩ := exists_lt_of_csInf_lt hPn hs.1
    obtain ⟨s2, h2P, hs2⟩ := exists_lt_of_lt_csSup hPn hs.2
    exact hconv s1 h1P s2 h2P s hs1.le hs2.le
  have hder : ∀ s, r0 ≤ s → HasDerivAt (fun s => -Real.arsinh (U s)) (-deriv U s / √(1 + U s ^ 2)) s := fun s hs => by
    refine ((Real.hasDerivAt_arsinh (U s)).comp s (hd s hs).hasDerivAt).neg.congr_deriv ?_
    rw [div_eq_mul_inv]; ring
  refine ⟨(Icc a b).indicator fun s => ENNReal.ofReal (-deriv U s / √(1 + U s ^ 2)), ?_, fun s hs => ?_, ?_⟩
  · refine AEMeasurable.indicator ?_ measurableSet_Icc
    have hUm : AEMeasurable U (volume.restrict (Ioi r0)) := (hUc.mono Ioi_subset_Ici_self).aemeasurable measurableSet_Ioi
    exact ((measurable_deriv U).neg.aemeasurable.div ((hUm.pow_const 2).const_add 1).sqrt).ennreal_ofReal
  · rw [indicator_of_mem (show s ∈ Icc a b from ⟨csInf_le hbb hs, le_csSup hba hs⟩)]
  · have h1 := sum_slope_between hab (fun s hs => (hder s (hia.1.trans hs.1)).continuousAt.continuousWithinAt)
      (fun s hs => hder s (hia.1.trans hs.1.le)) (fun s hs => div_nonneg (by linarith [hfall s (hin s hs)]) (Real.sqrt_nonneg _))
    calc ∫⁻ s in Ioi r0, (Icc a b).indicator (fun s => ENNReal.ofReal (-deriv U s / √(1 + U s ^ 2))) s
        ≤ ∫⁻ s, (Icc a b).indicator (fun s => ENNReal.ofReal (-deriv U s / √(1 + U s ^ 2))) s := setLIntegral_le_lintegral _ _
      _ = ∫⁻ s in Ioo a b, ENNReal.ofReal (-deriv U s / √(1 + U s ^ 2)) := by
          rw [lintegral_indicator measurableSet_Icc, setLIntegral_congr Ioo_ae_eq_Icc]
      _ = _ := h1
      _ ≤ _ := by
          refine ENNReal.ofReal_le_ofReal ?_
          have h2 := Real.arsinh_le_arsinh.mpr hia.2.2
          have h3 := Real.arsinh_le_arsinh.mpr hib.2.1
          rw [Real.arsinh_neg] at h3
          linarith

/-- the bound of T2 for a scale `l` and a start `r0` -/
def frameBound (Z : Zone) (l r0 : ℝ) : ℝ := Z.C / √r0 * (4 / Z.δ + 2 * l / (Z.δ * r0) + 20 * Real.arsinh (Z.δ / 2 * r0))

/-- this bound is not negative -/
theorem frameBound_nonneg (Z : Zone) {l r0 : ℝ} (hr0 : 0 < r0) (hl : 0 ≤ l) : 0 ≤ frameBound Z l r0 := by
  have h1 := Z.δ_pos; have h2 := Z.C_pos
  have h3 : 0 ≤ Real.arsinh (Z.δ / 2 * r0) := Real.arsinh_nonneg_iff.mpr (by positivity)
  unfold frameBound; positivity

/-- **T2, the unsteadiness along a ray.** If `f < r/2` beyond `l`, it adds up beyond `r0` to at most
`C/√r0 (4/δ + 2 l/(δ r0) + 20 arsinh(δ r0/2))` along every ray, counted where `ga < 2`. -/
theorem frame_sum (h3 : H3 Z S) (h4 : H4 Z S) (h5 : H5 Z S) (h7 : H7 Z S) {l r0 : ℝ} (hr0 : Z.R1 < r0)
    (hl : r0 ≤ l) (ho : ∀ s, r0 ≤ s → Z.om s ≤ 1 / 100) (hlow : LowBeyond Z S l) : Unsteady S r0 (frameBound Z l r0) := by
  intro w
  have hw := dir_norm w
  have hδ := Z.δ_pos
  have hδ2 := Z.δ_le
  have hC := Z.C_pos
  have hr : 0 < r0 := Z.R1_pos.trans hr0
  have hq0 := Real.sqrt_pos.mpr hr
  set U := ray S.u w with hU
  have hUd : ∀ s, r0 ≤ s → DifferentiableAt ℝ U s := fun s hs => h5.u_slope w hw s (hr0.trans_le hs)
  set c := Z.δ / 2 * r0 with hc
  have hc0 : 0 < c := by positivity
  -- the stretch near the light
  set P : Set ℝ := {s | r0 < s ∧ (1 - Z.δ) * s < S.f (s • (w : Space)) ∧ |U s| < c} with hP
  have hsl : ∀ s, r0 < s → (1 - Z.δ) * s < S.f (s • (w : Space)) → s ≤ l := fun s hs hf => by
    by_contra h
    have h8 := hlow _ (ray_mem Z.R1_pos.le hw (hr0.trans hs)) (by rw [ray_norm hw (hr.trans hs).le]; exact not_le.mp h)
    rw [ray_norm hw (hr.trans hs).le] at h8
    nlinarith [hr.trans hs]
  have hconv : ∀ s1 ∈ P, ∀ s2 ∈ P, ∀ s, s1 ≤ s → s ≤ s2 → s ∈ P := fun s1 h1P s2 h2P s hs1 hs2 => by
    have hsr : r0 < s := h1P.1.trans_le hs1
    have key : ∀ t, r0 ≤ t → t ≤ s2 → -c < U t := fun t ht1 ht2 => by
      by_contra h
      have h8 := no_way_back h5 h7 hw hr0 ht1 ht2 (not_lt.mp h)
      exact absurd h8 (not_le.mpr (abs_lt.mp h2P.2.2).1)
    have hf : ∀ t, r0 < t → t ≤ s2 → (1 - Z.δ) * t < S.f (t • (w : Space)) := fun t ht1 ht2 => by
      by_contra h
      have h8 := u_low h5 hw (hr0.trans ht1) (not_lt.mp h)
      have h9 := key t ht1.le ht2
      have : c ≤ Z.δ / 2 * t := by rw [hc]; exact mul_le_mul_of_nonneg_left ht1.le (by linarith)
      exact absurd h9 (not_lt.mpr (h8.trans (by linarith)))
    have hanti : AntitoneOn U (Icc s1 s2) := by
      refine antitoneOn_of_deriv_nonpos (convex_Icc s1 s2)
        (fun t ht => (hUd t (h1P.1.le.trans ht.1)).continuousAt.continuousWithinAt) ?_ ?_
      · rw [interior_Icc]; exact fun t ht => (hUd t (h1P.1.le.trans ht.1.le)).differentiableWithinAt
      · rw [interior_Icc]
        exact fun t ht => h7 w hw t (hr0.trans (h1P.1.trans ht.1)) (hf t (h1P.1.trans ht.1) ht.2.le)
    refine ⟨hsr, hf s hsr hs2, abs_lt.mpr ⟨key s hsr.le hs2, ?_⟩⟩
    exact (hanti ⟨le_rfl, hs1.trans hs2⟩ ⟨hs1, hs2⟩ hs1).trans_lt (abs_lt.mp h1P.2.2).2
  obtain ⟨M3, hM1, hM2, hM3⟩ := one_stretch hUd (fun s hs => hs.1) (fun s hs => hsl s hs.1 hs.2.1) hconv (fun s hs => hs.2.2.le)
    (fun s hs => h7 w hw s (hr0.trans hs.1) hs.2.1)
  refine ⟨fun s => ENNReal.ofReal (2 * Z.C / Z.δ / (s * √s)) + ((Ioc r0 l).indicator (fun _ => ENNReal.ofReal (Z.C / (√r0 * c))) s
      + ENNReal.ofReal (10 * Z.C / √r0) * M3 s), ?_, fun s hs => ?_, ?_⟩
  · refine (Measurable.aemeasurable (by fun_prop)).add (AEMeasurable.add ?_ (hM1.const_mul _))
    exact (measurable_const.indicator measurableSet_Ioc).aemeasurable
  · -- at each place one of the three stretches pays
    have hs1 := hr0.trans hs
    have hs0 := hr.trans hs
    have hx := ray_mem Z.R1_pos.le hw hs1
    have hqs := Real.sqrt_pos.mpr hs0
    have hqq : √r0 ≤ √s := Real.sqrt_le_sqrt hs.le
    unfold leanN
    split_ifs with hg
    swap
    · rw [ENNReal.ofReal_zero]; exact zero_le
    have hN := h5.steady _ hx
    rw [ray_norm hw hs0.le, pow_half hs0, ← div_eq_mul_inv, div_div] at hN
    have hUs : S.u (s • (w : Space)) = U s := rfl
    rw [hUs] at hN
    rcases le_or_gt (S.f (s • (w : Space))) ((1 - Z.δ) * s) with hf | hf
    · refine le_trans (ENNReal.ofReal_le_ofReal (hN.trans ?_)) le_self_add
      have h8 := u_low h5 hw hs1 hf
      have h9 : Z.δ / 2 * s ≤ 1 + |U s| := by
        have := neg_abs_le (U s); rw [hUs] at h8; linarith
      calc Z.C / (√s * (1 + |U s|)) ≤ Z.C / (√s * (Z.δ / 2 * s)) := by gcongr
        _ = _ := by field_simp
    · rcases lt_or_ge (|U s|) c with hu | hu
      · have hsP : s ∈ P := ⟨hs, hf, hu⟩
        refine le_trans ?_ (le_add_self.trans le_add_self)
        refine le_trans ?_ (mul_le_mul_right (hM2 s hsP) _)
        rw [← ENNReal.ofReal_mul (by positivity)]
        refine ENNReal.ofReal_le_ofReal (hN.trans ?_)
        have h8 := u_falls h3 h4.less h5.less hw hs1 (ho s hs.le) hg
        have h9 : √(1 + U s ^ 2) ≤ 1 + |U s| := by
          rw [Real.sqrt_le_left (by positivity)]
          nlinarith [sq_abs (U s), abs_nonneg (U s)]
        have h10 : 0 < √(1 + U s ^ 2) := Real.sqrt_pos.mpr (by positivity)
        calc Z.C / (√s * (1 + |U s|)) ≤ Z.C / (√r0 * √(1 + U s ^ 2)) := by gcongr
          _ = 10 * Z.C / √r0 * ((1 / 10) / √(1 + U s ^ 2)) := by field_simp
          _ ≤ _ := by gcongr; linarith
      · refine le_trans ?_ (le_self_add.trans le_add_self)
        rw [indicator_of_mem (show s ∈ Ioc r0 l from ⟨hs, hsl s hs hf⟩)]
        refine ENNReal.ofReal_le_ofReal (hN.trans ?_)
        gcongr
        linarith
  · rw [lintegral_add_left (by fun_prop), lintegral_add_left (measurable_const.indicator measurableSet_Ioc),
      lintegral_const_mul'' _ hM1, sum_three_half hr (by positivity)]
    have e1 : ∫⁻ s in Ioi r0, (Ioc r0 l).indicator (fun _ => ENNReal.ofReal (Z.C / (√r0 * c))) s ≤ ENNReal.ofReal (Z.C / (√r0 * c) * l) := by
      refine (setLIntegral_le_lintegral _ _).trans ?_
      rw [lintegral_indicator measurableSet_Ioc, setLIntegral_const, Real.volume_Ioc, ← ENNReal.ofReal_mul (by positivity)]
      exact ENNReal.ofReal_le_ofReal (mul_le_mul_of_nonneg_left (by linarith) (by positivity))
    have hl0 : 0 ≤ l := hr.le.trans hl
    have har : 0 ≤ Real.arsinh c := Real.arsinh_nonneg_iff.mpr hc0.le
    calc _ ≤ ENNReal.ofReal (2 * (2 * Z.C / Z.δ) / √r0) + (ENNReal.ofReal (Z.C / (√r0 * c) * l)
          + ENNReal.ofReal (10 * Z.C / √r0) * ENNReal.ofReal (2 * Real.arsinh c)) := by gcongr
      _ = ENNReal.ofReal (2 * (2 * Z.C / Z.δ) / √r0 + (Z.C / (√r0 * c) * l + 10 * Z.C / √r0 * (2 * Real.arsinh c))) := by
          rw [← ENNReal.ofReal_mul (by positivity), ← ENNReal.ofReal_add (by positivity) (by positivity),
            ← ENNReal.ofReal_add (by positivity) (by positivity)]
      _ = _ := by
          congr 1
          rw [frameBound, ← hc]
          have hcc : Z.δ * r0 = 2 * c := by rw [hc]; ring
          rw [hcc]; field_simp; ring

/-- the sum `arsinh` is at most a logarithm -/
theorem arsinh_le_log {x : ℝ} (hx : 0 ≤ x) : Real.arsinh x ≤ Real.log (1 + 2 * x) := by
  rw [Real.arsinh]
  refine Real.log_le_log (by positivity) ?_
  have : √(1 + x ^ 2) ≤ 1 + x := by rw [Real.sqrt_le_left (by positivity)]; nlinarith
  linarith

/-- a logarithm is at most four times the fourth root -/
theorem log_le_root {y : ℝ} (hy : 0 < y) : Real.log y ≤ 4 * √√y := by
  have h1 := Real.sqrt_pos.mpr hy
  have h2 := Real.sqrt_pos.mpr h1
  have h3 := Real.log_le_sub_one_of_pos h2
  rw [Real.log_sqrt h1.le, Real.log_sqrt hy.le] at h3
  linarith

/-- **T2, the bound in words:** a logarithm over the root of the scale -/
theorem frameBound_log (Z : Zone) {l r0 : ℝ} (hr0 : 0 < r0) :
    frameBound Z l r0 ≤ Z.C / √r0 * (4 / Z.δ + 2 * l / (Z.δ * r0) + 20 * Real.log (1 + Z.δ * r0)) := by
  have h1 := Z.δ_pos; have h2 := Z.C_pos
  have h3 := arsinh_le_log (x := Z.δ / 2 * r0) (by positivity)
  rw [show 2 * (Z.δ / 2 * r0) = Z.δ * r0 by ring] at h3
  unfold frameBound; gcongr

/-- the same without a logarithm, with the fourth root -/
theorem frameBound_root (Z : Zone) {l r0 : ℝ} (hr0 : 1 ≤ r0) (hl : 0 ≤ l) :
    frameBound Z l r0 ≤ Z.C * (84 + 2 * l / r0) / (Z.δ * √√r0) := by
  have h1 := Z.δ_pos; have h2 := Z.C_pos; have h4 := Z.δ_le
  have hr : 0 < r0 := one_pos.trans_le hr0
  have hq : 1 ≤ √r0 := Real.one_le_sqrt.mpr hr0
  have h6 : √√(1 + Z.δ * r0) ≤ 2 * √√r0 := by
    rw [show 2 * √√r0 = √√(16 * r0) by
      rw [Real.sqrt_mul (by norm_num), Real.sqrt_mul (Real.sqrt_nonneg _), show (16 : ℝ) = (2 ^ 2) ^ 2 by norm_num,
        Real.sqrt_sq (by norm_num), Real.sqrt_sq (by norm_num)]]
    exact Real.sqrt_le_sqrt (Real.sqrt_le_sqrt (by nlinarith))
  have h5 := (log_le_root (by positivity : 0 < 1 + Z.δ * r0)).trans (mul_le_mul_of_nonneg_left h6 (by norm_num))
  have h7 : √r0 = √√r0 * √√r0 := (Real.mul_self_sqrt (Real.sqrt_nonneg _)).symm
  have hy : 1 ≤ √√r0 := Real.one_le_sqrt.mpr hq
  have h8 := frameBound_log Z (l := l) hr
  set y := √√r0
  rw [h7] at h8
  have hlr : 0 ≤ l / r0 := by positivity
  calc frameBound Z l r0 ≤ Z.C / (y * y) * (4 / Z.δ + 2 * l / (Z.δ * r0) + 20 * Real.log (1 + Z.δ * r0)) := h8
    _ ≤ Z.C / (y * y) * (4 / Z.δ + 2 * l / (Z.δ * r0) + 20 * (4 * (2 * y))) := by gcongr
    _ = Z.C / (Z.δ * (y * y)) * (4 + 2 * (l / r0) + 160 * Z.δ * y) := by field_simp; ring
    _ ≤ Z.C / (Z.δ * (y * y)) * (4 * y + 2 * (l / r0) * y + 80 * y) := by
        refine mul_le_mul_of_nonneg_left ?_ (by positivity)
        nlinarith [mul_nonneg hlr (sub_nonneg.mpr hy), mul_nonneg (sub_nonneg.mpr h4) (one_pos.le.trans hy)]
    _ = _ := by field_simp; ring

/-- **T2, the limit.** At a fixed part `ρ` of the scale `l` the unsteadiness goes to nil as the scale grows. -/
theorem frameBound_zero (Z : Zone) {ρ : ℝ} (hρ : 0 < ρ) : Tendsto (fun l => frameBound Z l (ρ * l)) atTop (𝓝 0) := by
  have h1 := Z.δ_pos; have h2 := Z.C_pos
  have h3 : Tendsto (fun l : ℝ => Z.C * (84 + 2 / ρ) / Z.δ * (√√(ρ * l))⁻¹) atTop (𝓝 0) := by
    have h4 : Tendsto (fun l : ℝ => √√(ρ * l)) atTop atTop :=
      Real.tendsto_sqrt_atTop.comp (Real.tendsto_sqrt_atTop.comp (tendsto_id.const_mul_atTop hρ))
    have h5 := (tendsto_inv_atTop_zero.comp h4).const_mul (Z.C * (84 + 2 / ρ) / Z.δ)
    rwa [mul_zero] at h5
  refine squeeze_zero' ?_ ?_ h3
  · filter_upwards [eventually_gt_atTop 0] with l hl using frameBound_nonneg Z (mul_pos hρ hl) hl.le
  · filter_upwards [eventually_ge_atTop (1 / ρ), eventually_gt_atTop 0] with l hl hl0
    have h6 : 1 ≤ ρ * l := by rw [div_le_iff₀ hρ] at hl; linarith
    refine (frameBound_root Z h6 hl0.le).trans (le_of_eq ?_)
    have h7 : 0 < √√(ρ * l) := Real.sqrt_pos.mpr (Real.sqrt_pos.mpr (by positivity))
    field_simp

end

end LCC28
