import LCC27_Examples

/-!
# LCC27, extra: a better bound if no stuff carries more momentum than energy

T1 to T4 ask nothing of the momentum. Here one thing more is asked: the momentum density is nowhere larger than the energy density. With Einstein's
second constraint, (k R^3)' = 4 pi j R^3, this gives R' + R |k| <= 1 all along the slice: while R' + R |k| is above 1 it does not rise. At the
surface it says |C| <= M R_b in place of C^2 <= 2 M R_b^3. So |T - t_b| <= M / (1 - 2M/R_b)^(3/2), and the corollary needs no largest radius.
A thin shell of light has |C| = M R_b.
Information only; adopts nothing; moves no gate word.
-/

open Set Filter Topology Real
open LCC24 (outα outβ pullS slopeS Outside outer)

namespace LCC27

noncomputable section

/-- **A function that only jumps down, starts at 1, and does not rise while it is at 1 or above, stays at 1 or below.** -/
theorem stays_below {m : ℝ → ℝ} {J : Set ℝ} (hJ : J.Countable) (start : Tendsto m (𝓝[>] 0) (𝓝 1))
    (left : ∀ s, 0 < s → ∃ L, m s ≤ L ∧ Tendsto m (𝓝[<] s) (𝓝 L)) (right : ∀ s, 0 < s → Tendsto m (𝓝[>] s) (𝓝 (m s)))
    (falls : ∀ s, 0 < s → s ∉ J → 1 ≤ m s → ∀ ε > 0, ∀ᶠ y in 𝓝[>] s, m y ≤ m s + ε * (y - s)) : ∀ s, 0 < s → m s ≤ 1 := by
  intro s₁ hs₁
  by_contra hcon
  push Not at hcon
  have down : ∀ a, 0 < a → a ≤ s₁ → (∀ s ∈ Icc a s₁, 1 ≤ m s) → m s₁ ≤ m a := fun a ha ha1 hab => by
    have h1 := le_of_rises (h := fun s => -m s) ha1 hJ
      (fun x hx => by obtain ⟨L, h2, h3⟩ := left x (ha.trans hx.1); exact ⟨-L, neg_le_neg h2, h3.neg⟩)
      (fun x hx => ⟨-m x, le_rfl, (right x (ha.trans_le hx.1)).neg⟩)
      fun x hx hxJ ε hε => by
        filter_upwards [falls x (ha.trans hx.1) hxJ (hab x ⟨hx.1.le, hx.2.le⟩) ε hε] with y hy using by linarith
    linarith
  by_cases hE : ∃ s ∈ Ioc 0 s₁, m s ≤ 1
  · -- the last place before s₁ where m <= 1
    set E : Set ℝ := {s | s ∈ Ioc 0 s₁ ∧ m s ≤ 1} with hEdef
    obtain ⟨s', hs', hs'1⟩ := hE
    have hne : E.Nonempty := ⟨s', hs', hs'1⟩
    have hb : BddAbove E := ⟨s₁, fun s hs => hs.1.2⟩
    set s₀ := sSup E with hs₀
    have h0 : 0 < s₀ := hs'.1.trans_le (le_csSup hb ⟨hs', hs'1⟩)
    have h01 : s₀ ≤ s₁ := csSup_le hne fun s hs => hs.1.2
    have hle : m s₀ ≤ 1 := by
      by_contra h1
      push Not at h1
      obtain ⟨L, h2, h3⟩ := left s₀ h0
      obtain ⟨l, hl, hsub⟩ := mem_nhdsLT_iff_exists_Ioo_subset.mp (h3.eventually_const_lt (h1.trans_le h2))
      obtain ⟨x, hxE, hxl⟩ := exists_lt_of_lt_csSup hne (show l < sSup E from hl)
      rcases (le_csSup hb hxE).eq_or_lt with e | h4
      · rw [e] at hxE; exact absurd hxE.2 (not_le.mpr h1)
      · exact absurd (show 1 < m x from hsub ⟨hxl, h4⟩) (not_lt.mpr hxE.2)
    have hlt : s₀ < s₁ := lt_of_le_of_ne h01 fun e => by rw [e] at hle; exact absurd hcon (not_lt.mpr hle)
    have hafter : ∀ s ∈ Ioc s₀ s₁, 1 < m s := fun s hs => by
      by_contra h1
      push Not at h1
      exact absurd (le_csSup hb ⟨⟨h0.trans hs.1, hs.2⟩, h1⟩) (not_le.mpr hs.1)
    have hge : 1 ≤ m s₀ := ge_of_tendsto (right s₀ h0) (by
      filter_upwards [Ioc_mem_nhdsGT hlt] with s hs using (hafter s hs).le)
    have h1 := down s₀ h0 h01 fun s hs => by
      rcases hs.1.eq_or_lt with e | h2
      · rw [← e]; exact hge
      · exact (hafter s ⟨h2, hs.2⟩).le
    linarith
  · push Not at hE
    have h2 : m s₁ ≤ 1 := ge_of_tendsto start (by
      filter_upwards [Ioc_mem_nhdsGT hs₁] with a ha
      exact down a ha.1 ha.2 fun s hs => (hE s ⟨ha.1.trans_le hs.1, hs.2⟩).le)
    linarith

/-- **The momentum along the slice, and it is held by the energy.**
* `j s`: the momentum density along the slice, with one of its two signs. `τ s`: the momentum of a thin shell at s for each unit of its area.
* `momentum`: Einstein's second constraint for the bending diag(-2k, k, k): k' + 3 k R'/R = 4 pi j, that is (k R^3)' = 4 pi j R^3.
* `left`, `right`: at a thin shell k jumps by 4 pi τ.
* `centre`: near the centre the bending grows more slowly than 1/R, if it grows at all.
* `held`, `heldShell`: no stuff carries more momentum than energy. -/
structure Held (R R' k j ρ τ σ : ℝ → ℝ) (J : Set ℝ) : Prop where
  momentum : ∀ s, 0 < s → s ∉ J → HasDerivAt k (4 * π * j s - 3 * k s * R' s / R s) s
  right : ∀ s, 0 < s → Tendsto k (𝓝[>] s) (𝓝 (k s))
  left : ∀ s, 0 < s → Tendsto k (𝓝[<] s) (𝓝 (k s - 4 * π * τ s))
  centre : Tendsto (fun s => R s * k s) (𝓝[>] 0) (𝓝 0)
  held : ∀ s, 0 < s → |j s| ≤ ρ s
  heldShell : ∀ s, 0 < s → |τ s| ≤ σ s

section

variable {M R_b t_b T s_b R₀ t₀ : ℝ} {R R' k j ρ τ σ f : ℝ → ℝ} {J : Set ℝ}

/-- (k R^3)' = 4 pi j R^3 -/
theorem Held.flux (m : Held R R' k j ρ τ σ J) (h : Shape R R' k ρ σ J) {s : ℝ} (hs : 0 < s) (hJ : s ∉ J) :
    HasDerivAt (fun s => k s * R s ^ 3) (4 * π * j s * R s ^ 3) s := by
  have hR := h.pos s hs
  refine ((m.momentum s hs hJ).fun_mul ((h.slope s hs hJ).fun_pow 3)).congr_deriv ?_
  push_cast; field_simp; ring

/-- the slope of R' + R k (e = 1) and of R' - R k (e = -1) -/
theorem sum_slope (h : Shape R R' k ρ σ J) (m : Held R R' k j ρ τ σ J) {s : ℝ} (hs : 0 < s) (hJ : s ∉ J) {e : ℝ} (he : e = 1 ∨ e = -1) :
    HasDerivAt (fun s => R' s + e * (R s * k s))
      ((1 - (R' s + e * (R s * k s)) ^ 2 - 2 * (e * (R s * k s)) * (R' s + e * (R s * k s))) / (2 * R s) - 4 * π * R s * (ρ s - e * j s)) s := by
  have hR := h.pos s hs
  have h1 := (h.bent s hs hJ).hasDerivAt.fun_add (((h.slope s hs hJ).fun_mul (m.momentum s hs hJ)).const_mul e)
  have h2 : deriv R' s = (1 - R' s ^ 2 - R s ^ 2 * (3 * k s ^ 2 + 8 * π * ρ s)) / (2 * R s) := by
    have h3 := h.constraint s hs hJ
    field_simp at h3 ⊢
    linarith
  refine h1.congr_deriv ?_
  rw [h2]
  rcases he with rfl | rfl <;> field_simp <;> ring

/-- **With the momentum held by the energy, R' + R |k| <= 1 all along the slice.** -/
theorem speed_le_one (h : EvenSlice R R' k ρ σ J) (m : Held R R' k j ρ τ σ J) : ∀ s, 0 < s → R' s + R s * |k s| ≤ 1 := by
  have hpi := pi_pos
  refine stays_below (m := fun s => R' s + R s * |k s|) h.breaks ?_ (fun s hs => ?_) (fun s hs => ?_) fun s hs hJ h1 ε hε => ?_
  · have h1 := h.smooth.add m.centre.abs
    rw [abs_zero, add_zero] at h1
    refine h1.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    rw [abs_mul, abs_of_pos (h.pos s hs)]
  · have hR := h.pos s hs
    refine ⟨R' s + 4 * π * σ s * R s + R s * |k s - 4 * π * τ s|, ?_,
      (h.left s hs).add (((h.cont s hs).tendsto.mono_left nhdsWithin_le_nhds).mul (m.left s hs).abs)⟩
    have h2 : |k s| ≤ |k s - 4 * π * τ s| + 4 * π * |τ s| := by
      have h3 := abs_add_le (k s - 4 * π * τ s) (4 * π * τ s)
      rw [sub_add_cancel, abs_mul (4 * π), abs_of_pos (by positivity : 0 < 4 * π)] at h3
      exact h3
    have h3 := mul_le_mul_of_nonneg_left (m.heldShell s hs) (by positivity : 0 ≤ 4 * π)
    have h4 := mul_le_mul_of_nonneg_left (h2.trans (add_le_add_right h3 _)) hR.le
    linarith
  · exact (h.right s hs).add (((h.cont s hs).tendsto.mono_left nhdsWithin_le_nhds).mul (m.right s hs).abs)
  · have hR := h.pos s hs
    have hj := abs_le.mp (m.held s hs)
    -- each of the two sums stays below
    have each : ∀ e : ℝ, e = 1 ∨ e = -1 → ∀ᶠ y in 𝓝[>] s, R' y + e * (R y * k y) ≤ R' s + R s * |k s| + ε * (y - s) := fun e he => by
      have h2 : e * (R s * k s) ≤ R s * |k s| := by
        have h3 := mul_le_mul_of_nonneg_left (le_abs_self (k s)) hR.le
        have h4 := mul_le_mul_of_nonneg_left (neg_le_abs (k s)) hR.le
        rcases he with rfl | rfl <;> linarith
      have h3 := sum_slope h.toShape m hs hJ he
      rcases h2.eq_or_lt with h4 | h4
      · have h5 : 0 ≤ e * (R s * k s) := by rw [h4]; positivity
        have h6 : 1 ≤ R' s + e * (R s * k s) := by rw [h4]; exact h1
        have h7 : 0 ≤ ρ s - e * j s := by rcases he with rfl | rfl <;> linarith [hj.1, hj.2]
        have h8 : (1 - (R' s + e * (R s * k s)) ^ 2 - 2 * (e * (R s * k s)) * (R' s + e * (R s * k s))) / (2 * R s)
            - 4 * π * R s * (ρ s - e * j s) ≤ 0 := by
          have h9 : (1 - (R' s + e * (R s * k s)) ^ 2 - 2 * (e * (R s * k s)) * (R' s + e * (R s * k s))) / (2 * R s) ≤ 0 :=
            div_nonpos_of_nonpos_of_nonneg (by nlinarith) (by positivity)
          have h10 : 0 ≤ 4 * π * R s * (ρ s - e * j s) := by positivity
          linarith
        filter_upwards [rises_of_slope h3.neg.hasDerivWithinAt (neg_nonneg.mpr h8) ε hε] with y hy
        simp only [Pi.neg_apply] at hy
        linarith
      · filter_upwards [(h3.continuousAt.tendsto.mono_left nhdsWithin_le_nhds).eventually_lt_const
          (show R' s + e * (R s * k s) < R' s + R s * |k s| by linarith), self_mem_nhdsWithin] with y hy1 hy2
        have h5 : 0 ≤ ε * (y - s) := mul_nonneg hε.le (sub_nonneg.mpr (le_of_lt hy2))
        linarith
    filter_upwards [each 1 (Or.inl rfl), each (-1) (Or.inr rfl)] with y h2 h3
    rcases abs_choice (k y) with h4 | h4 <;> rw [h4] <;> linarith

/-- **The pull with the momentum held by the energy: |C| <= M R_b.** -/
theorem pull_le_mass (h : EvenSlice R R' k ρ σ J) (m : Held R R' k j ρ τ σ J) (o : Leaves M R_b t_b T R R' ρ f s_b) (hb : 2 * M < R_b) {C : ℝ}
    (hC : ∀ r, R_b < r → pullS (outα M) (outβ M) f r = C) : |C| ≤ M * R_b := by
  have h0 := o.radius_pos h.toShape
  by_contra hcon
  push Not at hcon
  have h1 : Tendsto (fun s => M * R s) (𝓝[>] s_b) (𝓝 (M * R_b)) := by
    have := (h.cont s_b o.place).tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi s_b))
    rw [o.radius] at this
    exact this.const_mul M
  obtain ⟨b, hb1, hb2⟩ := mem_nhdsGT_iff_exists_Ioo_subset.mp (h1.eventually_lt_const hcon)
  obtain ⟨s, hsJ, hs1, hs2⟩ := (h.breaks.dense_compl ℝ).exists_between (show s_b < b from hb1)
  have h2 : M * R s < |C| := hb2 ⟨hs1, hs2⟩
  obtain ⟨h3, h4⟩ := o.slope_sq h0 hb hC hs1
  have h5 : 0 < R s := h0.trans (o.outward s hs1)
  have h6 := speed_le_one h m s (o.place.trans hs1)
  have h7 : R s * |k s| = |C| / R s ^ 2 := by
    rw [eq_div_iff (by positivity)]
    have h8 := bending_outside h o hb hC hs1 hsJ
    have h9 : (R s * |k s| * R s ^ 2) ^ 2 = |C| ^ 2 := by rw [sq_abs, ← h8]; ring_nf; rw [sq_abs]
    exact (pow_left_inj₀ (by positivity) (abs_nonneg C) two_ne_zero).mp h9
  rw [h7] at h6
  have h8 : R' s ^ 2 ≤ (1 - |C| / R s ^ 2) ^ 2 := pow_le_pow_left₀ h4.le (by linarith) 2
  rw [h3, steep, ← sq_abs C] at h8
  have h9 : 1 - 2 * M / R s + |C| ^ 2 / R s ^ 4 - (1 - |C| / R s ^ 2) ^ 2 = 2 * (|C| - M * R s) / R s ^ 2 := by field_simp; ring
  have h10 : 0 < 2 * (|C| - M * R s) / R s ^ 2 := div_pos (by linarith) (by positivity)
  linarith

/-- **The far time with the momentum held by the energy: |T - t_b| <= M / (1 - 2M/R_b)^(3/2).** -/
theorem far_time_mass (h : EvenSlice R R' k ρ σ J) (m : Held R R' k j ρ τ σ J) (o : Leaves M R_b t_b T R R' ρ f s_b) (hb : 2 * M < R_b) :
    |T - t_b| ≤ M / (1 - 2 * M / R_b) ^ (3 / 2 : ℝ) := by
  obtain ⟨C, hC, -⟩ := o.pull
  have hM := mass_nonneg h o hb
  have h0 := o.radius_pos h.toShape
  have hw := well_pos h0 hb
  have ha : 0 < outα M R_b := Real.sqrt_pos.mpr hw
  have h1 : |T - t_b| ≤ |C| / (outα M R_b ^ 3 * R_b) := by
    refine le_of_tendsto ((o.time.const_sub T).abs) ?_
    filter_upwards [self_mem_nhdsWithin] with r hr
    exact time_le hM hb o.even hC le_rfl (le_of_lt hr) hr
  refine h1.trans ?_
  rw [three_halves hw.le, show √(1 - 2 * M / R_b) = outα M R_b from rfl]
  calc |C| / (outα M R_b ^ 3 * R_b) ≤ M * R_b / (outα M R_b ^ 3 * R_b) := div_le_div_of_nonneg_right (pull_le_mass h m o hb hC) (by positivity)
    _ = _ := by field_simp

/-- **The corollary without a largest radius.** If every slice has to cross the surface no later than t0, at a radius of R0 > 2M or more, then no even
slice with a smooth centre and with its momentum held by its energy has a far time later than t0 + M / (1 - 2M/R0)^(3/2). -/
theorem far_time_le_mass (h : EvenSlice R R' k ρ σ J) (m : Held R R' k j ρ τ σ J) (o : Leaves M R_b t_b T R R' ρ f s_b) (h0 : 2 * M < R₀)
    (h1 : R₀ ≤ R_b) (h2 : t_b ≤ t₀) : T ≤ t₀ + M / (1 - 2 * M / R₀) ^ (3 / 2 : ℝ) := by
  have hb : 2 * M < R_b := h0.trans_le h1
  have hM := mass_nonneg h o hb
  have hR0 : 0 < R₀ := by linarith
  have h3 := (abs_le.mp (far_time_mass h m o hb)).2
  have hw := well_pos hR0 h0
  have h4 : 1 - 2 * M / R₀ ≤ 1 - 2 * M / R_b := by
    have : 2 * M / R_b ≤ 2 * M / R₀ := div_le_div_of_nonneg_left (by linarith) hR0 h1
    linarith
  have h5 : M / (1 - 2 * M / R_b) ^ (3 / 2 : ℝ) ≤ M / (1 - 2 * M / R₀) ^ (3 / 2 : ℝ) :=
    div_le_div_of_nonneg_left hM (Real.rpow_pos_of_pos hw _) (Real.rpow_le_rpow hw.le h4 (by norm_num))
  linarith

/-- the same with the surface and the first light written out: the surface need not have a largest radius -/
theorem visible_end_mass {X X' : ℝ → ℝ} (S : Surface M X X') (h0 : 2 * M < R₀) (range : ∀ t ≤ t₀, R₀ ≤ X t) (h : EvenSlice R R' k ρ σ J)
    (m : Held R R' k j ρ τ σ J) (o : Leaves M (X t_b) t_b T R R' ρ f s_b)
    (under : ∀ r, X t_b < r → X t₀ ≤ r → f r ≤ t₀ + lightTime M (X t₀) r) : T ≤ t₀ + M / (1 - 2 * M / R₀) ^ (3 / 2 : ℝ) := by
  have h1 := crosses_before_light (mass_nonneg h o (S.out t_b)) S o.even o.time under
  exact far_time_le_mass h m o h0 (range t_b h1) h1

end

/-! ## A shell of light -/

/-- **A thin shell of light, flat space inside.** Its energy and its momentum for each unit of area are equal in size, M / (4 pi R_b^2), and the slice has
|C| = M R_b, the largest pull that `pull_le_mass` allows. The shell may be inside 2M. -/
theorem light_shell {M R_b C : ℝ} (hM : 0 < M) (hR : M ≤ R_b) (hC : |C| = M * R_b) (hst : ∀ r, R_b ≤ r → 0 < steep M C r) :
    ∃ R R' k ρ : ℝ → ℝ, EvenSlice R R' k ρ (shellAt R_b (M / (4 * π * R_b ^ 2))) {R_b} ∧
      Held R R' k (fun _ => 0) ρ (shellAt R_b (C / (4 * π * R_b ^ 3))) (shellAt R_b (M / (4 * π * R_b ^ 2))) {R_b} ∧
      Fitted M R_b C R_b (fun s => s) (fun _ => 1) (fun _ => 0) (fun _ => 0) R R' k ρ := by
  have hpi := pi_pos
  have h0 : 0 < R_b := hM.trans_le hR
  have e : √(steep M C R_b) = 1 - M / R_b := by
    have h1 : 0 ≤ 1 - M / R_b := by rw [sub_nonneg, div_le_one h0]; exact hR
    rw [← Real.sqrt_sq h1, steep, ← sq_abs C, hC]
    congr 1; field_simp; ring
  obtain ⟨R, R', k, ρ, h, F⟩ := fit_even (M := M) (R_b := R_b) (C := C) (s_b := R_b) (σ₀ := M / (4 * π * R_b ^ 2)) hM.le h0 hst h0
    (u := fun s => s) (u' := fun _ => 1) (u'' := fun _ => 0) (k₀ := fun _ => 0) (ρ₀ := fun _ => 0) (fun s => hasDerivAt_id' s)
    (fun s => hasDerivAt_const s 1) (fun s h _ => h) (fun s _ _ => by simp) rfl (by rw [e]; field_simp; ring) rfl rfl (fun _ _ _ => le_rfl)
    (by positivity)
  have hin : ∀ s < R_b, k =ᶠ[𝓝 s] fun _ => 0 := fun s hs => by
    filter_upwards [gt_mem_nhds hs] with y hy using (F.inside y hy).2.2.1
  have hout : ∀ s, R_b < s → k =ᶠ[𝓝 s] fun y => C / R y ^ 3 := fun s hs => by
    filter_upwards [lt_mem_nhds hs] with y hy using F.bend y (le_of_lt hy)
  have hcont : ∀ s, R_b ≤ s → ContinuousAt (fun y => C / R y ^ 3) s := fun s hs => by
    have hs0 := h0.trans_le hs
    exact continuousAt_const.div ((h.cont s hs0).pow 3) (pow_pos (h.pos s hs0) 3).ne'
  have hzero : ∀ {x s : ℝ}, s ≠ R_b → shellAt R_b x s = 0 := fun hs => ite_eq_right hs
  refine ⟨R, R', k, ρ, h, ⟨fun s hs hJ => ?_, fun s hs => ?_, fun s hs => ?_, ?_, fun s hs => ?_, fun s hs => ?_⟩, F⟩
  · rcases lt_or_gt_of_ne (show s ≠ R_b from hJ) with h1 | h1
    · rw [(F.inside s h1).2.2.1]
      exact ((hasDerivAt_const s (0 : ℝ)).congr_of_eventuallyEq (hin s h1)).congr_deriv (by ring)
    · have hRs := h.pos s hs
      have h2 := (((h.slope s hs hJ).fun_pow 3).fun_inv (pow_pos hRs 3).ne').const_mul C
      refine (h2.congr_of_eventuallyEq ?_).congr_deriv ?_
      · filter_upwards [hout s h1] with y hy using by rw [hy, div_eq_mul_inv]
      · rw [F.bend s h1.le]; push_cast; field_simp; ring
  · rcases lt_or_ge s R_b with h1 | h1
    · rw [(F.inside s h1).2.2.1]
      exact (tendsto_const_nhds.congr' (hin s h1).symm).mono_left nhdsWithin_le_nhds
    · rw [F.bend s h1]
      refine ((hcont s h1).tendsto.mono_left nhdsWithin_le_nhds).congr' ?_
      filter_upwards [self_mem_nhdsWithin] with y hy using (F.bend y (h1.trans (le_of_lt hy))).symm
  · rcases lt_trichotomy s R_b with h1 | h1 | h1
    · rw [(F.inside s h1).2.2.1, hzero h1.ne, mul_zero, sub_zero]
      exact (tendsto_const_nhds.congr' (hin s h1).symm).mono_left nhdsWithin_le_nhds
    · rw [h1, F.bend R_b le_rfl, F.surface, shellAt, ite_eq_left rfl, show C / R_b ^ 3 - 4 * π * (C / (4 * π * R_b ^ 3)) = 0 by field_simp; ring]
      refine tendsto_const_nhds.congr' ?_
      filter_upwards [self_mem_nhdsWithin] with y hy using (F.inside y hy).2.2.1.symm
    · rw [hzero h1.ne', mul_zero, sub_zero, F.bend s h1.le]
      exact ((hcont s h1.le).tendsto.congr' (hout s h1).symm).mono_left nhdsWithin_le_nhds
  · refine tendsto_const_nhds.congr' ?_
    filter_upwards [Ioo_mem_nhdsGT h0] with s hs
    rw [(F.inside s hs.2).2.2.1, mul_zero]
  · rw [abs_zero]; exact h.density s hs
  · by_cases h1 : s = R_b
    · rw [h1, shellAt, shellAt, ite_eq_left rfl, ite_eq_left rfl, abs_div, hC, abs_of_pos (by positivity : 0 < 4 * π * R_b ^ 3)]
      exact le_of_eq (by field_simp)
    · rw [hzero h1, hzero h1, abs_zero]

/-- **`pull_le_mass` is met with equality:** outside 2M, a shell of light on an even slice with a smooth centre has |C| = M R_b. -/
theorem light_shell_outside {M R_b : ℝ} (hM : 0 < M) (hb : 2 * M < R_b) (T : ℝ) :
    ∃ (R R' k j ρ τ σ f : ℝ → ℝ) (J : Set ℝ) (t_b s_b : ℝ), EvenSlice R R' k ρ σ J ∧ Held R R' k j ρ τ σ J ∧
      Leaves M R_b t_b T R R' ρ f s_b ∧ ∀ r, R_b < r → pullS (outα M) (outβ M) f r = M * R_b := by
  have h0 : 0 < R_b := by linarith
  obtain ⟨R, R', k, ρ, h, m, F⟩ := light_shell (M := M) (R_b := R_b) (C := M * R_b) hM (by linarith) (abs_of_pos (by positivity))
    (steep_pos_from h0 hb _)
  exact ⟨R, R', k, _, ρ, _, _, _, _, _, _, h, m, F.leaves hM.le h0 hb h0 T, (LCC24.outer_outside hM.le hb T _).2⟩

end

end LCC27

#print axioms LCC27.stays_below
#print axioms LCC27.Held.flux
#print axioms LCC27.sum_slope
#print axioms LCC27.speed_le_one
#print axioms LCC27.pull_le_mass
#print axioms LCC27.far_time_mass
#print axioms LCC27.far_time_le_mass
#print axioms LCC27.visible_end_mass
#print axioms LCC27.light_shell
#print axioms LCC27.light_shell_outside
