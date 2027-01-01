import Mathlib

/-!
# LCC27, tools: functions that only jump up, and a length read backwards

Nothing here speaks of slices.
1. A function that may jump, but only upward, and that does not fall at any place outside a countable set, does not fall at all.
2. If w(r) is the length for each unit of r, then r is a function of the length, with the slope 1/w.
3. One function before a place, another one from it on.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology

namespace LCC27

noncomputable section

/-! ## 1. Functions that only jump up -/

/-- **A function that only jumps up and does not fall outside a countable set does not fall.** `rises` asks less than a slope >= 0. -/
theorem le_of_rises {h : ℝ → ℝ} {a b : ℝ} (hab : a ≤ b) {J : Set ℝ} (hJ : J.Countable)
    (left : ∀ x ∈ Ioc a b, ∃ L ≤ h x, Tendsto h (𝓝[<] x) (𝓝 L))
    (right : ∀ x ∈ Ico a b, ∃ L, h x ≤ L ∧ Tendsto h (𝓝[>] x) (𝓝 L))
    (rises : ∀ x ∈ Ioo a b, x ∉ J → ∀ ε > 0, ∀ᶠ y in 𝓝[>] x, h x ≤ h y + ε * (y - x)) : h a ≤ h b := by
  by_contra hcon
  push Not at hcon
  have hab' : a < b := lt_of_le_of_ne hab fun e => by rw [e] at hcon; exact lt_irrefl _ hcon
  have h1 : 0 < b - a := sub_pos.mpr hab'
  have h2 : 0 < h a - h b := sub_pos.mpr hcon
  obtain ⟨ε, hε, hεb⟩ : ∃ ε > 0, h b + ε * (b - a) < h a := by
    refine ⟨(h a - h b) / (2 * (b - a)), by positivity, ?_⟩
    have e : (h a - h b) / (2 * (b - a)) * (b - a) = (h a - h b) / 2 := by field_simp
    rw [e]; linarith
  set q : ℝ → ℝ := fun x => h x + ε * (x - a) with hq
  have hqx : ∀ x, q x = h x + ε * (x - a) := fun _ => rfl
  have qb : q b < q a := by rw [hqx, hqx, sub_self, mul_zero, add_zero]; exact hεb
  have hlin : ∀ c, Tendsto (fun x => ε * (x - a)) (𝓝 c) (𝓝 (ε * (c - a))) := fun c =>
    (((continuous_id.sub continuous_const).const_mul ε).tendsto c)
  obtain ⟨y, hy, hyJ⟩ : ∃ y ∈ Ioo (q b) (q a), y ∉ q '' J := by
    by_contra hno
    push Not at hno
    have h3 : (Ioo (q b) (q a)).Countable := (hJ.image q).mono hno
    rw [Cardinal.Real.Ioo_countable_iff] at h3
    exact absurd h3 (not_le.mpr qb)
  set E : Set ℝ := {x | x ∈ Icc a b ∧ y ≤ q x} with hE
  have hEa : a ∈ E := ⟨⟨le_rfl, hab⟩, hy.2.le⟩
  have hEb : BddAbove E := ⟨b, fun x hx => hx.1.2⟩
  set c := sSup E with hc
  have hca : a ≤ c := le_csSup hEb hEa
  have hcb : c ≤ b := csSup_le ⟨a, hEa⟩ fun x hx => hx.1.2
  have hcE : y ≤ q c := by
    by_contra hlt
    push Not at hlt
    have hac : a < c := lt_of_le_of_ne hca fun e => by rw [← e] at hlt; exact lt_asymm hlt hy.2
    obtain ⟨L, hL, hlim⟩ := left c ⟨hac, hcb⟩
    have h3 : Tendsto q (𝓝[<] c) (𝓝 (L + ε * (c - a))) := hlim.add ((hlin c).mono_left nhdsWithin_le_nhds)
    have h4 : L + ε * (c - a) < y := lt_of_le_of_lt (by rw [hqx]; linarith) hlt
    obtain ⟨l, hl, hsub⟩ := mem_nhdsLT_iff_exists_Ioo_subset.mp (h3.eventually_lt_const h4)
    obtain ⟨x, hxE, hxl⟩ := exists_lt_of_lt_csSup ⟨a, hEa⟩ (show l < sSup E from hl)
    rcases (le_csSup hEb hxE).eq_or_lt with e | h5
    · rw [e] at hxE; exact absurd hxE.2 (not_le.mpr hlt)
    · exact absurd (show q x < y from hsub ⟨hxl, h5⟩) (not_lt.mpr hxE.2)
  have hcb' : c < b := lt_of_le_of_ne hcb fun e => by rw [e] at hcE; exact absurd hcE (not_le.mpr hy.1)
  have after : ∀ x ∈ Ioc c b, q x < y := fun x hx => by
    by_contra hge
    push Not at hge
    exact absurd (le_csSup hEb ⟨⟨hca.trans hx.1.le, hx.2⟩, hge⟩) (not_le.mpr hx.1)
  have hqc : q c = y := by
    refine le_antisymm ?_ hcE
    obtain ⟨L, hL, hlim⟩ := right c ⟨hca, hcb'⟩
    have h3 : Tendsto q (𝓝[>] c) (𝓝 (L + ε * (c - a))) := hlim.add ((hlin c).mono_left nhdsWithin_le_nhds)
    have h4 : L + ε * (c - a) ≤ y := le_of_tendsto h3 (by
      filter_upwards [Ioc_mem_nhdsGT hcb'] with x hx using (after x hx).le)
    rw [hqx]; linarith
  have hac : a < c := lt_of_le_of_ne hca fun e => by rw [← e] at hqc; exact absurd hqc hy.2.ne'
  have hcJ : c ∉ J := fun h => hyJ ⟨c, h, hqc⟩
  obtain ⟨x, hx1, hx2⟩ := ((rises c ⟨hac, hcb'⟩ hcJ ε hε).and (Ioc_mem_nhdsGT hcb')).exists
  have h3 := after x hx2
  rw [← hqc, hqx, hqx] at h3
  nlinarith

/-- a slope >= 0 to the right is enough for `rises` -/
theorem rises_of_slope {h : ℝ → ℝ} {x d : ℝ} (hd : HasDerivWithinAt h d (Ioi x) x) (h0 : 0 ≤ d) :
    ∀ ε > 0, ∀ᶠ y in 𝓝[>] x, h x ≤ h y + ε * (y - x) := fun ε hε => by
  have h1 := (hasDerivWithinAt_iff_tendsto_slope' (by simp)).mp hd
  filter_upwards [h1.eventually_const_lt (show -ε < d by linarith), self_mem_nhdsWithin] with y h2 h3
  have h4 : 0 < y - x := sub_pos.mpr h3
  rw [slope_def_field, lt_div_iff₀ h4] at h2
  linarith

/-! ## 2. A length read backwards -/

/-- **A length read backwards.** w(r) >= 0 is the length for each unit of r; it is zero at r = 0 at most, and does not go to zero far out. Then r
is a function P of the length s, with P(s0) = r0 and the slope 1/w(P(s)). -/
theorem length_backwards {w : ℝ → ℝ} (hw : Continuous w) (h0 : ∀ r, r ≠ 0 → 0 < w r) {c : ℝ} (hc : 0 < c)
    (hcw : ∀ r, 1 ≤ |r| → c ≤ w r) (s₀ r₀ : ℝ) :
    ∃ P : ℝ → ℝ, Continuous P ∧ StrictMono P ∧ P s₀ = r₀ ∧ Tendsto P atTop atTop ∧
      ∀ s, w (P s) ≠ 0 → HasDerivAt P (w (P s))⁻¹ s := by
  set S : ℝ → ℝ := fun r => s₀ + ∫ x in r₀..r, w x with hS
  have hd : ∀ r, HasDerivAt S (w r) r := fun r => (hw.integral_hasStrictDerivAt r₀ r).hasDerivAt.const_add s₀
  have hcont : Continuous S := continuous_iff_continuousAt.mpr fun r => (hd r).continuousAt
  have hmono : StrictMono S := by
    refine StrictMonoOn.Iic_union_Ici (a := 0) ?_ ?_
    · refine strictMonoOn_of_deriv_pos (convex_Iic 0) hcont.continuousOn fun x hx => ?_
      rw [interior_Iic] at hx
      rw [(hd x).deriv]; exact h0 x (ne_of_lt hx)
    · refine strictMonoOn_of_deriv_pos (convex_Ici 0) hcont.continuousOn fun x hx => ?_
      rw [interior_Ici] at hx
      rw [(hd x).deriv]; exact h0 x (ne_of_gt hx)
  have hline : ∀ r, HasDerivAt (fun r => S r - c * r) (w r - c) r := fun r =>
    ((hd r).sub ((hasDerivAt_id r).const_mul c)).congr_deriv (by ring)
  have hcl : Continuous fun r => S r - c * r := hcont.sub (continuous_const.mul continuous_id)
  have htop : Tendsto S atTop atTop := by
    have h1 : MonotoneOn (fun r => S r - c * r) (Ici 1) := by
      refine monotoneOn_of_deriv_nonneg (convex_Ici 1) hcl.continuousOn (fun x _ => (hline x).differentiableAt.differentiableWithinAt)
        fun x hx => ?_
      rw [interior_Ici] at hx
      have hx1 : (1 : ℝ) < x := hx
      rw [(hline x).deriv]
      linarith [hcw x (by rw [abs_of_pos (by linarith)]; exact hx1.le)]
    refine tendsto_atTop_mono' atTop (f₁ := fun r => S 1 - c * 1 + c * r) ?_
      (tendsto_atTop_add_const_left _ _ (tendsto_id.const_mul_atTop hc))
    filter_upwards [Ici_mem_atTop 1] with r hr
    have := h1 (mem_Ici.mpr le_rfl) hr hr
    simp only at this; linarith
  have hbot : Tendsto S atBot atBot := by
    have h1 : MonotoneOn (fun r => S r - c * r) (Iic (-1)) := by
      refine monotoneOn_of_deriv_nonneg (convex_Iic (-1)) hcl.continuousOn
        (fun x _ => (hline x).differentiableAt.differentiableWithinAt) fun x hx => ?_
      rw [interior_Iic] at hx
      have hx1 : x < -1 := hx
      rw [(hline x).deriv]
      linarith [hcw x (by rw [abs_of_neg (by linarith)]; linarith)]
    refine tendsto_atBot_mono' atBot (f₁ := fun r => S (-1) - c * (-1) + c * r) ?_
      (tendsto_atBot_add_const_left _ _ (tendsto_id.const_mul_atBot hc))
    filter_upwards [Iic_mem_atBot (-1)] with r hr
    have := h1 hr (mem_Iic.mpr le_rfl) hr
    simp only at this; linarith
  have hsurj : Function.Surjective S := hcont.surjective htop hbot
  set e := hmono.orderIsoOfSurjective S hsurj with he
  have h1 : ∀ s, S (e.symm s) = s := fun s => hmono.orderIsoOfSurjective_self_symm_apply S hsurj s
  refine ⟨e.symm, e.symm.continuous, e.symm.strictMono, ?_, e.symm.tendsto_atTop, fun s hs => ?_⟩
  · have h2 : S r₀ = s₀ := by simp [hS]
    have h3 := hmono.orderIsoOfSurjective_symm_apply_self S hsurj r₀
    rw [h2] at h3; exact h3
  · exact HasDerivAt.of_local_left_inverse e.symm.continuous.continuousAt (hd _) hs (Eventually.of_forall h1)

/-! ## 3. Joining two functions -/

/-- u before the place c, v from it on -/
def join (c : ℝ) (u v : ℝ → ℝ) (x : ℝ) : ℝ := if x < c then u x else v x

section

variable {c x : ℝ} {u v : ℝ → ℝ}

theorem join_left (hx : x < c) : join c u v x = u x := ite_eq_left hx

theorem join_right (hx : c ≤ x) : join c u v x = v x := ite_eq_right (not_lt.mpr hx)

theorem join_near_left (hx : x < c) : join c u v =ᶠ[𝓝 x] u := by
  filter_upwards [gt_mem_nhds hx] with y hy using join_left hy

theorem join_near_right (hx : c < x) : join c u v =ᶠ[𝓝 x] v := by
  filter_upwards [lt_mem_nhds hx] with y hy using join_right (le_of_lt hy)

theorem join_from_left (hx : x ≤ c) : join c u v =ᶠ[𝓝[<] x] u := by
  filter_upwards [self_mem_nhdsWithin] with y hy using join_left (lt_of_lt_of_le hy hx)

theorem join_from_right (hx : c ≤ x) : join c u v =ᶠ[𝓝[>] x] v := by
  filter_upwards [self_mem_nhdsWithin] with y hy using join_right (hx.trans (le_of_lt hy))

/-- joined where the values agree, the function does not jump -/
theorem join_contAt (hu : ContinuousAt u c) (hv : ContinuousAt v c) (e : u c = v c) : ContinuousAt (join c u v) c := by
  refine continuousAt_iff_continuous_left'_right'.mpr ⟨?_, ?_⟩
  · refine (hu.tendsto.mono_left nhdsWithin_le_nhds).congr' (join_from_left le_rfl).symm |>.trans (le_of_eq ?_)
    rw [join_right le_rfl, e]
  · refine (hv.tendsto.mono_left nhdsWithin_le_nhds).congr' (join_from_right le_rfl).symm |>.trans (le_of_eq ?_)
    rw [join_right le_rfl]

end

/-! ## 4. The power 3/2 -/

theorem three_halves {x : ℝ} (hx : 0 ≤ x) : x ^ (3 / 2 : ℝ) = √x ^ 3 := by
  rw [Real.sqrt_eq_rpow, ← Real.rpow_natCast, ← Real.rpow_mul hx]; norm_num

end

end LCC27

#print axioms LCC27.le_of_rises
#print axioms LCC27.rises_of_slope
#print axioms LCC27.length_backwards
#print axioms LCC27.join_left
#print axioms LCC27.join_right
#print axioms LCC27.join_near_left
#print axioms LCC27.join_near_right
#print axioms LCC27.join_from_left
#print axioms LCC27.join_from_right
#print axioms LCC27.join_contAt
#print axioms LCC27.three_halves
