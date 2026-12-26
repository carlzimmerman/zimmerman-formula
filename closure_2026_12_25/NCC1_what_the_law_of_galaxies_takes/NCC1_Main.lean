import NCC1_Weak
import NCC1_Small
import NCC1_Flat
import NCC1_Vary
import NCC1_Cloud
/-! Everything in one place, against the frozen statements, with the axioms each proof rests on; and six additions that are not in the frozen list, made from the targets after they were proved. -/
open Set Filter Topology
namespace NCC1

/-- the thirteen targets as frozen in NCC1_Statement.lean -/
theorem all_targets : G1 ∧ G2 ∧ G3 ∧ G4 ∧ G5 ∧ G6 ∧ G7 ∧ G8 ∧ G9 ∧ G10 ∧ G11 ∧ G12 ∧ G13 := ⟨g1, g2, g3, g4, g5, g6, g7, g8, g9, g10, g11, g12, g13⟩

/-- the four altered statements are false -/
theorem altered_false : ¬ A1 ∧ ¬ A2 ∧ ¬ A3 ∧ ¬ A4 := ⟨not_a1, not_a2, not_a3, not_a4⟩

/-! ## Additions -/

/-- **The law of galaxies with this a0,** word for word as G3 has it: in every exact galaxy with fluid from the centre out to r, v^4 = G M a0, M the ordinary matter inside r, as closely as one likes at weak pull and slow stars.
    Where no galaxy can be it is empty, and true for every a0: so for Q = 0, and for a Q above s at weak field, as with the threshold on record. For 0 < Q(s) < s there are galaxies at every pull (G7), and it is not empty -/
def Law (G a0 : ℝ) (Q : ℝ → ℝ) : Prop := ∀ err > 0, ∃ del > 0, ∀ (R : ℝ) (B : Body), Galaxy G Q R B → ∀ r ∈ Ioo 0 R, B.Filled r → ∀ w, B.Slow r w → B.pull r ≤ del * a0 →
  w ^ 2 * a0 ≤ del * B.pull r * B.v r ^ 2 → abs (B.v r ^ 4 - G * B.stars r * a0) ≤ err * B.v r ^ 4

lemma back_alg {r g q M a0 w A e : ℝ} (r0 : 0 < r) (g0 : 0 < g) (ha : 0 < a0) (e0 : 0 < e) (e1 : e ≤ 1 / 10) (hw : w = A * (r * g)) (A1 : 1 ≤ A) (A2 : A ≤ 1 + 9 / 8 * e) (ra : r * a0 ≤ e)
    (K : |w ^ 2 - M * a0| ≤ e * w ^ 2) (S : |M / r - r * q| ≤ 4 * w ^ 2) : |q * a0 / g ^ 2 - 1| ≤ 9 * e := by
  have P : 0 < (r * g) ^ 2 := by positivity
  -- the stars' mass is r^2 q, but for a little
  have S' : |M * a0 - r ^ 2 * q * a0| ≤ 4 * e * w ^ 2 := by
    have : M * a0 - r ^ 2 * q * a0 = (M / r - r * q) * (r * a0) := by field_simp
    rw [this, abs_mul, abs_of_pos (mul_pos r0 ha)]
    calc |M / r - r * q| * (r * a0) ≤ 4 * w ^ 2 * e := mul_le_mul S ra (by positivity) (by positivity)
      _ = _ := by ring
  have T : |w ^ 2 - r ^ 2 * q * a0| ≤ 5 * e * w ^ 2 := by
    calc |w ^ 2 - r ^ 2 * q * a0| = |(w ^ 2 - M * a0) + (M * a0 - r ^ 2 * q * a0)| := by ring_nf
      _ ≤ _ := abs_add_le _ _
      _ ≤ e * w ^ 2 + 4 * e * w ^ 2 := add_le_add K S'
      _ = _ := by ring
  have B1 : 1 ≤ A ^ 2 := one_le_pow₀ A1
  have B2 : A ^ 2 ≤ 1 + 5 / 2 * e := by
    calc A ^ 2 ≤ (1 + 9 / 8 * e) ^ 2 := pow_le_pow_left₀ (by linarith) A2 2
      _ = 1 + 9 / 4 * e + 81 / 64 * e * e := by ring
      _ ≤ 1 + 9 / 4 * e + 81 / 64 * e * (1 / 10) := by gcongr
      _ ≤ _ := by linarith
  have U : |A ^ 2 - q * a0 / g ^ 2| ≤ 5 * e * A ^ 2 := by
    have h1 : w ^ 2 - r ^ 2 * q * a0 = (A ^ 2 - q * a0 / g ^ 2) * (r * g) ^ 2 := by rw [hw]; field_simp
    have h2 : 5 * e * w ^ 2 = 5 * e * A ^ 2 * (r * g) ^ 2 := by rw [hw]; ring
    rw [h1, h2, abs_mul, abs_of_pos P] at T
    exact le_of_mul_le_mul_right T P
  have B3 : 5 * e * A ^ 2 ≤ 5 * e * (5 / 4) := mul_le_mul_of_nonneg_left (by linarith) (by positivity)
  obtain ⟨u1, u2⟩ := abs_le.1 U
  exact abs_le.2 ⟨by linarith, by linarith⟩

/-- **Addition 1. What the law takes, no less and no more.** In Einstein's gravity in full, for a fluid with 0 < Q(s) < s: the law of galaxies holds with this a0 exactly if the fluid has equal strength with this a0.
    `Equal` is a word on the fluid alone; no galaxy, mass or speed stands in it. But it is as strong as the law: whoever puts it in has put in the law, in other words -/
theorem law_iff_equal {G a0 : ℝ} {Q : ℝ → ℝ} (hG : 0 < G) (ha : 0 < a0) (hQ : Fluid Q) (less : ∀ s, 0 < s → 0 < Q s ∧ Q s < s) : Law G a0 Q ↔ Equal Q a0 := by
  refine ⟨fun H => ?_, g3 G a0 Q hG ha hQ fun s hs => (less s hs).2.le⟩
  rw [Equal, Metric.tendsto_nhdsWithin_nhds]
  intro ε ε0
  obtain ⟨e, e0, e1, e2⟩ : ∃ e, 0 < e ∧ e ≤ 1 / 10 ∧ 9 * e < ε * a0 := by
    have h : 0 < ε * a0 := by positivity
    exact ⟨min (1 / 10) (ε * a0 / 10), by positivity, min_le_left _ _, by linarith [min_le_right (1 / 10) (ε * a0 / 10)]⟩
  obtain ⟨del, d0, K⟩ := H e e0
  refine ⟨del * a0, by positivity, fun {g} (g0 : 0 < g) hg => ?_⟩
  have gd : g ≤ del * a0 := by rw [dist_zero_right, Real.norm_of_nonneg g0.le] at hg; exact hg.le
  -- an exact galaxy with the pull g everywhere, and stars as slow as we need
  obtain ⟨R, B, gal, r, hr, w, w0, wd, fil, slo, p, E, v, w1, w2, S⟩ := small hG hQ g0 (less g g0).2 (less g g0).1 (d := min (del * g / a0) (min e (e * g / a0))) (by positivity)
  have r0 := hr.1
  have wa : w ≤ del * g / a0 := wd.trans (min_le_left _ _)
  have we : w ≤ e := wd.trans ((min_le_right _ _).trans (min_le_left _ _))
  have wr : w ≤ e * g / a0 := wd.trans ((min_le_right _ _).trans (min_le_right _ _))
  have K' := K R B gal r hr fil w slo (by rw [p]; exact gd) (by
    rw [p, v]
    calc w ^ 2 * a0 = w * (w * a0) := by ring
      _ ≤ w * (del * g) := mul_le_mul_of_nonneg_left ((le_div_iff₀ ha).1 wa) w0.le
      _ = _ := by ring)
  have v4 : B.v r ^ 4 = w ^ 2 := by rw [← v]; ring
  rw [v4] at K'
  have pv := g1a hG gal hr
  rw [p, v] at pv
  obtain ⟨A1, A2, _⟩ := sizes hG hQ gal hr (fil r r0 le_rfl) (by rw [E]; exact (less g g0).2.le) (we.trans e1) (slo r r0 le_rfl).1 (slo r r0 le_rfl).2
  have ra : r * a0 ≤ e := by
    have h1 : r * g * a0 ≤ e * g := (le_div_iff₀ ha).1 (w1.trans wr)
    exact le_of_mul_le_mul_right (by linarith [h1] : r * a0 * g ≤ e * g) g0
  have L := back_alg r0 g0 ha e0 e1 (pv.trans (by ring)) A1 (A2.trans (by linarith)) ra K' S
  have : (g - Q g) / g ^ 2 - 1 / a0 = ((g - Q g) * a0 / g ^ 2 - 1) / a0 := by field_simp
  rw [Real.dist_eq, this, abs_div, abs_of_pos ha, div_lt_iff₀ ha]
  linarith

/-- **Addition 2. `Equal` in two halves** (G5, G6 and G3 put together). Put in: Einstein's equations (`Galaxy`); fluid from the centre out to r (`Filled`); one Q for all galaxies, smooth at 0, positive, below s, never falling;
    that at as weak a pull as one likes there are slow galaxies with as small a share of ordinary matter as one likes (`Fades`); and that Q''(0) = b is not 0. Here a0 goes in, as -2/b.
    Then b < 0, and the law holds with a0 = -2/b. The last two premises are no smaller premise than `Equal`: addition 3 -/
theorem law_from_dark_galaxies {G b : ℝ} {Q Q1 : ℝ → ℝ} (hG : 0 < G) (hQ : Fluid Q) (push_stronger : ∀ s, 0 < s → 0 < Q s ∧ Q s < s) (q0 : Q 0 = 0) (smooth : ∀ᶠ s in 𝓝 0, HasDerivAt Q (Q1 s) s)
    (second : HasDerivAt Q1 b 0) (b0 : b ≠ 0) (dark : Fades G Q) : b < 0 ∧ Law G (-2 / b) Q := by
  have t : Tendsto (fun s => Q s / s) (𝓝[>] 0) (𝓝 (Q1 0)) := by
    have t : Tendsto (slope Q 0) (𝓝[>] 0) (𝓝 (Q1 0)) := (hasDerivAt_iff_tendsto_slope.1 smooth.self_of_nhds).mono_left (nhdsWithin_mono _ fun x hx => (ne_of_gt hx : x ≠ 0))
    refine t.congr fun s => ?_
    rw [slope_def_field, q0, sub_zero, sub_zero]
  have k1 : Q1 0 = 1 := (g5 G (Q1 0) Q hG hQ push_stronger t).1 dark
  have b1 : b / 2 ≤ 0 := by
    refine le_of_tendsto (second_order q0 smooth k1 second) ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have : (0 : ℝ) < s := hs
    exact div_nonpos_of_nonpos_of_nonneg (by linarith [(push_stronger s this).2]) (sq_nonneg _)
  have b2 : b < 0 := lt_of_le_of_ne (by linarith) b0
  exact ⟨b2, g3 G (-2 / b) Q hG (div_pos_of_neg_of_neg (by norm_num) b2) hQ (fun s hs => (push_stronger s hs).2.le) ((g6 Q Q1 1 b q0 smooth k1 second).1 rfl b2)⟩

lemma equal_slopes {a0 b : ℝ} {Q Q1 : ℝ → ℝ} (q0 : Q 0 = 0) (smooth : ∀ᶠ s in 𝓝 0, HasDerivAt Q (Q1 s) s) (second : HasDerivAt Q1 b 0) (eq : Equal Q a0) :
    Tendsto (fun s => Q s / s) (𝓝[>] 0) (𝓝 (Q1 0)) ∧ Q1 0 = 1 ∧ b = -2 / a0 := by
  have t1 : Tendsto (fun s => Q s / s) (𝓝[>] 0) (𝓝 (Q1 0)) := by
    have t : Tendsto (slope Q 0) (𝓝[>] 0) (𝓝 (Q1 0)) := (hasDerivAt_iff_tendsto_slope.1 smooth.self_of_nhds).mono_left (nhdsWithin_mono _ fun x hx => (ne_of_gt hx : x ≠ 0))
    refine t.congr fun s => ?_
    rw [slope_def_field, q0, sub_zero, sub_zero]
  have t2 : Tendsto (fun s => Q s / s) (𝓝[>] 0) (𝓝 (1 - 0 * (1 / a0))) := by
    refine (tendsto_const_nhds.sub ((tendsto_id.mono_left nhdsWithin_le_nhds).mul eq)).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have : (s : ℝ) ≠ 0 := ne_of_gt hs
    simp only [id]; field_simp; ring
  have k1 : Q1 0 = 1 := by simpa using tendsto_nhds_unique t1 t2
  have t3 := (second_order q0 smooth k1 second).neg
  have t4 : Tendsto (fun s => (s - Q s) / s ^ 2) (𝓝[>] 0) (𝓝 (-(b / 2))) := t3.congr fun s => by ring
  have h := tendsto_nhds_unique eq t4
  refine ⟨t1, k1, ?_⟩
  have : b = -2 * (1 / a0) := by linarith
  rw [this]; ring

/-- **Addition 3. The two halves are `Equal`, no more and no less,** for a Q smooth at 0 with 0 < Q(s) < s. So addition 2 does not put in less than the law either -/
theorem equal_iff_halves {G a0 b : ℝ} {Q Q1 : ℝ → ℝ} (hG : 0 < G) (ha : 0 < a0) (hQ : Fluid Q) (push_stronger : ∀ s, 0 < s → 0 < Q s ∧ Q s < s) (q0 : Q 0 = 0) (smooth : ∀ᶠ s in 𝓝 0, HasDerivAt Q (Q1 s) s)
    (second : HasDerivAt Q1 b 0) : Equal Q a0 ↔ Fades G Q ∧ b ≠ 0 ∧ a0 = -2 / b := by
  refine ⟨fun eq => ?_, fun ⟨dark, b0, e⟩ => ?_⟩
  · obtain ⟨t, k1, hb⟩ := equal_slopes q0 smooth second eq
    have b0 : b ≠ 0 := by rw [hb]; exact div_ne_zero (by norm_num) ha.ne'
    exact ⟨(g5 G (Q1 0) Q hG hQ push_stronger t).2 k1, b0, by rw [hb]; field_simp⟩
  · have h := (law_from_dark_galaxies hG hQ push_stronger q0 smooth second b0 dark).2
    rw [← e] at h
    exact (law_iff_equal hG ha hQ push_stronger).1 h

lemma odd_second {b : ℝ} {Q Q1 : ℝ → ℝ} (odd : ∀ s, Q (-s) = -Q s) (smooth : ∀ᶠ s in 𝓝 0, HasDerivAt Q (Q1 s) s) (second : HasDerivAt Q1 b 0) : b = 0 := by
  have back : ∀ᶠ s in 𝓝 (0 : ℝ), HasDerivAt Q (Q1 (-s)) (-s) := by
    have : Tendsto (fun s : ℝ => -s) (𝓝 0) (𝓝 0) := by simpa using (continuous_neg (G := ℝ)).tendsto 0
    exact this.eventually smooth
  have even : (fun s => Q1 (-s)) =ᶠ[𝓝 0] Q1 := by
    filter_upwards [smooth, back] with s h1 h2
    have h3 : HasDerivAt (fun s => Q (-s)) (Q1 (-s) * -1) s := h2.comp s (hasDerivAt_neg s)
    have h4 : (fun s => Q (-s)) = fun s => -Q s := funext odd
    rw [h4] at h3
    have := h3.unique h1.fun_neg
    linarith
  have d : HasDerivAt (fun s => Q1 (-s)) (b * -1) 0 := (show HasDerivAt Q1 b (-0) by simpa using second).comp (0 : ℝ) (hasDerivAt_neg 0)
  have := (d.congr_of_eventuallyEq even.symm).unique second
  linarith

/-- **Addition 4. A limit of all this.** The second-order term is no matter of course. A Q that is odd in s and smooth at 0 (Q'' exists there) has Q''(0) = 0 and equal strength for no a0 at all; if it lies between 0 and s, it gives the law for no a0.
    (Without "smooth at 0" this is false: a0 s/(a0 + |s|). An action smooth in the SQUARE of the field makes Q odd and smooth at 0. That step is by hand) -/
theorem odd_push {b : ℝ} {Q Q1 : ℝ → ℝ} (odd : ∀ s, Q (-s) = -Q s) (smooth : ∀ᶠ s in 𝓝 0, HasDerivAt Q (Q1 s) s) (second : HasDerivAt Q1 b 0) :
    b = 0 ∧ (∀ a0 > 0, ¬ Equal Q a0) ∧ ∀ G > 0, Fluid Q → (∀ s, 0 < s → 0 < Q s ∧ Q s < s) → ∀ a0 > 0, ¬ Law G a0 Q := by
  have b0 : b = 0 := odd_second odd smooth second
  suffices H : ∀ a0 > 0, ¬ Equal Q a0 from ⟨b0, H, fun G hG hQ less a0 ha law => H a0 ha ((law_iff_equal hG ha hQ less).1 law)⟩
  intro a0 ha eq
  have q0 : Q 0 = 0 := by have := odd 0; rw [neg_zero] at this; linarith
  have h := (equal_slopes q0 smooth second eq).2.2
  rw [b0] at h
  exact div_ne_zero (by norm_num) ha.ne' h.symm

/-- **Addition 5. G3 is about something.** For Q = a0 s/(a0 + s) and every a0 there are exact galaxies, of as small a mass as one likes, that obey v^4 = G M a0 as closely as one likes -/
theorem law_is_met {G a0 err m : ℝ} (hG : 0 < G) (ha : 0 < a0) (he : 0 < err) (hm : 0 < m) : ∃ (R : ℝ) (B : Body), Galaxy G (fun s => a0 * s / (a0 + s)) R B ∧ ∃ r ∈ Ioo 0 R, B.Filled r ∧
    0 < G * B.stars r ∧ G * B.stars r < m ∧ abs (B.v r ^ 4 - G * B.stars r * a0) ≤ err * B.v r ^ 4 := by
  obtain ⟨del, d0, H⟩ := g3 G a0 _ hG ha (model_fluid ha) (fun s hs => (model_less ha hs).2.le) (model_equal ha) (min err (1 / 2)) (by positivity)
  have g0 : 0 < del * a0 := by positivity
  obtain ⟨R, B, gal, r, hr, w, w0, wd, fil, slo, p, e, v, _, _, _⟩ := small hG (model_fluid ha) g0 (model_less ha g0).2 (model_less ha g0).1 (d := min (del * del) (min 1 (m * a0 / 2))) (by positivity)
  have K := H R B gal r hr fil w slo (by rw [p]) (by
    rw [p, v]
    calc w ^ 2 * a0 = w * (w * a0) := by ring
      _ ≤ w * (del * del * a0) := by gcongr; exact wd.trans (min_le_left _ _)
      _ = del * (del * a0) * w := by ring)
  have v4 : B.v r ^ 4 = w ^ 2 := by rw [← v]; ring
  have w1 : w ≤ 1 := wd.trans ((min_le_right _ _).trans (min_le_left _ _))
  have w2 : w ≤ m * a0 / 2 := wd.trans ((min_le_right _ _).trans (min_le_right _ _))
  have w3 : 0 < w ^ 2 := by positivity
  have w4 : w ^ 2 ≤ w := by rw [pow_two]; exact mul_le_of_le_one_left w0.le w1
  have K' := K
  rw [v4] at K
  have h2 : min err (1 / 2) * w ^ 2 ≤ 1 / 2 * w ^ 2 := mul_le_mul_of_nonneg_right (min_le_right _ _) w3.le
  obtain ⟨k1, k2⟩ := abs_le.1 K
  refine ⟨R, B, gal, r, hr, fil, ?_, ?_, K'.trans (mul_le_mul_of_nonneg_right (min_le_left _ _) (by positivity))⟩
  · exact pos_of_mul_pos_of_pos_right (by linarith) ha
  · have : G * B.stars r * a0 < m * a0 := by have := mul_pos hm ha; linarith
    exact lt_of_mul_lt_mul_right this ha.le
where
  pos_of_mul_pos_of_pos_right {a b : ℝ} (h : 0 < a * b) (hb : 0 < b) : 0 < a := by
    by_contra k; have := mul_nonpos_of_nonpos_of_nonneg (not_lt.1 k) hb.le; linarith
/-- **Addition 6. Addition 2 is about something.** For every a0 there is a fluid that meets all its premises -/
theorem premises_met {G a0 : ℝ} (hG : 0 < G) (ha : 0 < a0) : ∃ (Q Q1 : ℝ → ℝ) (b : ℝ), Fluid Q ∧ (∀ s, 0 < s → 0 < Q s ∧ Q s < s) ∧ Q 0 = 0 ∧ (∀ᶠ s in 𝓝 0, HasDerivAt Q (Q1 s) s) ∧ HasDerivAt Q1 b 0 ∧
    b ≠ 0 ∧ Fades G Q ∧ -2 / b = a0 := by
  have near : ∀ᶠ s in 𝓝 (0 : ℝ), a0 + s ≠ 0 := by
    filter_upwards [Ioo_mem_nhds (neg_lt_zero.2 ha) ha] with s hs
    have := hs.1
    exact (by linarith : 0 < a0 + s).ne'
  refine ⟨fun s => a0 * s / (a0 + s), fun s => a0 ^ 2 / (a0 + s) ^ 2, -2 / a0, model_fluid ha, fun s hs => model_less ha hs, by simp, ?_, ?_, div_ne_zero (by norm_num) ha.ne', ?_, by field_simp⟩
  · filter_upwards [near] with s hs
    have h := ((hasDerivAt_id' s).const_mul a0).div ((hasDerivAt_id' s).const_add a0) hs
    refine h.congr_deriv ?_
    show (a0 * 1 * (a0 + s) - a0 * s * 1) / (a0 + s) ^ 2 = a0 ^ 2 / (a0 + s) ^ 2
    congr 1; ring
  · have h0 : (a0 + 0) ^ 2 ≠ 0 := by rw [add_zero]; positivity
    have h := (hasDerivAt_const (0 : ℝ) (a0 ^ 2)).div (((hasDerivAt_id' (0 : ℝ)).const_add a0).pow 2) h0
    refine h.congr_deriv ?_
    show (0 * (a0 + 0) ^ 2 - a0 ^ 2 * ((2 : ℕ) * (a0 + 0) ^ (2 - 1) * 1)) / ((a0 + 0) ^ 2) ^ 2 = -2 / a0
    rw [add_zero, div_eq_div_iff (by positivity) ha.ne']; push_cast; ring
  · refine (g5 G 1 _ hG (model_fluid ha) (fun s hs => model_less ha hs) ?_).2 rfl
    have h : Tendsto (fun s : ℝ => a0 / (a0 + s)) (𝓝[>] 0) (𝓝 (a0 / (a0 + 0))) := by
      refine Tendsto.mono_left ?_ nhdsWithin_le_nhds
      exact (continuousAt_const.div (continuousAt_const.add continuousAt_id) (by simpa using ha.ne')).tendsto
    rw [add_zero, div_self ha.ne'] at h
    refine h.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have : (0 : ℝ) < s := hs
    field_simp
end NCC1

#print axioms NCC1.g1
#print axioms NCC1.g2
#print axioms NCC1.g3
#print axioms NCC1.g4
#print axioms NCC1.g5
#print axioms NCC1.g6
#print axioms NCC1.g7
#print axioms NCC1.g8
#print axioms NCC1.g9
#print axioms NCC1.g10
#print axioms NCC1.g11
#print axioms NCC1.g12
#print axioms NCC1.g13
#print axioms NCC1.not_a1
#print axioms NCC1.not_a2
#print axioms NCC1.not_a3
#print axioms NCC1.not_a4
#print axioms NCC1.all_targets
#print axioms NCC1.altered_false
#print axioms NCC1.law_iff_equal
#print axioms NCC1.law_from_dark_galaxies
#print axioms NCC1.equal_iff_halves
#print axioms NCC1.odd_push
#print axioms NCC1.law_is_met
#print axioms NCC1.premises_met
