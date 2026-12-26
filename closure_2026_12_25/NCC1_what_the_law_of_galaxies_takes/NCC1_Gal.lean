import NCC1_Stars
/-! G3, the law of galaxies; G9, G10, G11 and the first half of G5: what follows from G2. -/
open MeasureTheory Set Filter Topology
namespace NCC1

section
variable {G R : ℝ} {Q : ℝ → ℝ} {B : Body} (hG : 0 < G) (hQ : Fluid Q) (h : Galaxy G Q R B)
include hG hQ h

lemma pull_pos {r : ℝ} (hr : r ∈ Ioo 0 R) (hc : 0 < B.rc r) : 0 < B.pull r := by
  have p := push_pull hG hQ h hr hc
  have e := (h.pos r hr).2.2.1
  have u := (h.pos r hr).2.2.2.1
  by_contra k
  have := mul_nonpos_of_nonneg_of_nonpos (by linarith : 0 ≤ 1 + B.u r) (not_lt.1 k)
  linarith
end

/-- the law in numbers: g the pull, P = Q(E) the fluid's own, m = G M, d how weak and slow, e how near to equal strength -/
lemma law_alg {r A g u w a0 P m d e : ℝ} (r0 : 0 < r) (g0 : 0 < g) (ha : 0 < a0) (d0 : 0 < d) (d1 : d ≤ 1 / 10) (e0 : 0 ≤ e) (A1 : 1 ≤ A) (A2 : A ≤ 1 + 9 / 8 * w) (u0 : 0 ≤ u) (uw : u ≤ w) (vw : r * A * g ≤ w)
    (weak : g ≤ d * a0) (slow : w ^ 2 * a0 ≤ d * g * (r * A * g)) (h1 : |m / r - r * (g - P)| ≤ 4 * w ^ 2) (h2 : |a0 * ((1 + u) * g - P) - ((1 + u) * g) ^ 2| ≤ e * ((1 + u) * g) ^ 2) :
    w ≤ d ∧ |(r * A * g) ^ 2 - m * a0| ≤ (15 / 2 * d + 121 / 100 * e) * (r * A * g) ^ 2 := by
  have v0 : 0 < r * A * g := by positivity
  have w0 : 0 < w := v0.trans_le vw
  have wa : w * a0 ≤ d * g := by
    have : w * (w * a0) ≤ w * (d * g) := by
      calc w * (w * a0) = w ^ 2 * a0 := by ring
        _ ≤ d * g * (r * A * g) := slow
        _ ≤ d * g * w := mul_le_mul_of_nonneg_left vw (by positivity)
        _ = w * (d * g) := by ring
    exact le_of_mul_le_mul_left this w0
  have wd : w ≤ d := by
    have : w * a0 ≤ d * a0 := by
      calc w * a0 ≤ d * g := wa
        _ ≤ d * (d * a0) := mul_le_mul_of_nonneg_left weak d0.le
        _ = d * (d * a0) := rfl
        _ ≤ 1 * (d * a0) := mul_le_mul_of_nonneg_right (by linarith) (by positivity)
        _ = d * a0 := one_mul _
    exact le_of_mul_le_mul_right this ha
  refine ⟨wd, ?_⟩
  have w1 : w ≤ 1 / 10 := wd.trans d1
  have ww : w ^ 2 ≤ w / 10 := by have := mul_nonneg w0.le (sub_nonneg.2 w1); nlinarith
  -- the square of r g is at most v^4
  have rg : (r * g) ^ 2 ≤ (r * A * g) ^ 2 := by
    refine pow_le_pow_left₀ (by positivity) ?_ 2
    calc r * g = r * 1 * g := by ring
      _ ≤ r * A * g := by gcongr
  have K0 : 0 ≤ (r * A * g) ^ 2 := sq_nonneg _
  have t1 : |a0 * r * (m / r - r * (g - P))| ≤ 4 * d * (r * A * g) ^ 2 := by
    rw [abs_mul, abs_of_pos (by positivity)]
    calc a0 * r * |m / r - r * (g - P)| ≤ a0 * r * (4 * w ^ 2) := mul_le_mul_of_nonneg_left h1 (by positivity)
      _ = 4 * r * (w ^ 2 * a0) := by ring
      _ ≤ 4 * r * (d * g * (r * A * g)) := mul_le_mul_of_nonneg_left slow (by positivity)
      _ = 4 * d * (r * 1 * g * (r * A * g)) := by ring
      _ ≤ 4 * d * (r * A * g * (r * A * g)) := by gcongr
      _ = _ := by ring
  have t2 : |r ^ 2 * (a0 * ((1 + u) * g - P) - ((1 + u) * g) ^ 2)| ≤ 121 / 100 * e * (r * A * g) ^ 2 := by
    rw [abs_mul, abs_of_pos (by positivity)]
    calc r ^ 2 * |a0 * ((1 + u) * g - P) - ((1 + u) * g) ^ 2| ≤ r ^ 2 * (e * ((1 + u) * g) ^ 2) := mul_le_mul_of_nonneg_left h2 (by positivity)
      _ = (1 + u) ^ 2 * (e * (r * g) ^ 2) := by ring
      _ ≤ (11 / 10) ^ 2 * (e * (r * A * g) ^ 2) := mul_le_mul (pow_le_pow_left₀ (by linarith) (by linarith) 2) (mul_le_mul_of_nonneg_left rg e0) (by positivity) (by positivity)
      _ = _ := by ring
  have t3 : 0 ≤ r ^ 2 * (a0 * u * g) ∧ r ^ 2 * (a0 * u * g) ≤ d * (r * A * g) ^ 2 := by
    refine ⟨by positivity, ?_⟩
    calc r ^ 2 * (a0 * u * g) ≤ r ^ 2 * (a0 * w * g) := by gcongr
      _ = r ^ 2 * g * (w * a0) := by ring
      _ ≤ r ^ 2 * g * (d * g) := mul_le_mul_of_nonneg_left wa (by positivity)
      _ = d * (r * g) ^ 2 := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_left rg d0.le
  have t4 : |(r * g) ^ 2 * (A ^ 2 - (1 + u) ^ 2)| ≤ 12 / 5 * d * (r * A * g) ^ 2 := by
    rw [abs_mul, abs_of_nonneg (sq_nonneg _)]
    have l1 : A ^ 2 ≤ 1 + 12 / 5 * w := by
      calc A ^ 2 ≤ (1 + 9 / 8 * w) ^ 2 := pow_le_pow_left₀ (by linarith) A2 2
        _ = 1 + 9 / 4 * w + 81 / 64 * w ^ 2 := by ring
        _ ≤ _ := by linarith
    have l2 : (1 + u) ^ 2 ≤ 1 + 12 / 5 * w := by
      calc (1 + u) ^ 2 ≤ (1 + w) ^ 2 := pow_le_pow_left₀ (by linarith) (by linarith) 2
        _ = 1 + 2 * w + w ^ 2 := by ring
        _ ≤ _ := by linarith
    have l3 : 1 ≤ A ^ 2 := one_le_pow₀ A1
    have l4 : 1 ≤ (1 + u) ^ 2 := one_le_pow₀ (by linarith)
    have l5 : |A ^ 2 - (1 + u) ^ 2| ≤ 12 / 5 * d := abs_le.2 ⟨by linarith, by linarith⟩
    calc (r * g) ^ 2 * |A ^ 2 - (1 + u) ^ 2| ≤ (r * A * g) ^ 2 * (12 / 5 * d) := mul_le_mul rg l5 (abs_nonneg _) K0
      _ = _ := by ring
  have split : (r * A * g) ^ 2 - m * a0 = -(a0 * r * (m / r - r * (g - P))) - r ^ 2 * (a0 * ((1 + u) * g - P) - ((1 + u) * g) ^ 2) + r ^ 2 * (a0 * u * g) + (r * g) ^ 2 * (A ^ 2 - (1 + u) ^ 2) := by
    field_simp; ring
  rw [split]
  obtain ⟨a1, a2⟩ := abs_le.1 t1
  obtain ⟨b1, b2⟩ := abs_le.1 t2
  obtain ⟨c1, c2⟩ := abs_le.1 t4
  obtain ⟨f1, f2⟩ := t3
  have K1 : 0 ≤ d * (r * A * g) ^ 2 := by positivity
  generalize (r * A * g) ^ 2 = K at *
  rw [abs_le]; constructor <;> linarith

theorem g3 : G3 := by
  intro G a0 Q hG ha hQ hle eq err he
  -- how near the strengths are at weak field
  have near : ∀ᶠ s in 𝓝[>] (0 : ℝ), |a0 * (s - Q s) - s ^ 2| ≤ err / 2 * s ^ 2 := by
    have : ∀ᶠ s in 𝓝[>] (0 : ℝ), |(s - Q s) / s ^ 2 - 1 / a0| < err / 2 / a0 := by
      have := (Metric.tendsto_nhds.1 eq) (err / 2 / a0) (by positivity)
      simpa only [Real.dist_eq] using this
    filter_upwards [this, self_mem_nhdsWithin] with s hs s0
    have s0' : (0 : ℝ) < s := s0
    have e : a0 * (s - Q s) - s ^ 2 = a0 * s ^ 2 * ((s - Q s) / s ^ 2 - 1 / a0) := by field_simp
    rw [e, abs_mul, abs_of_pos (by positivity)]
    calc a0 * s ^ 2 * |(s - Q s) / s ^ 2 - 1 / a0| ≤ a0 * s ^ 2 * (err / 2 / a0) := mul_le_mul_of_nonneg_left hs.le (by positivity)
      _ = err / 2 * s ^ 2 := by field_simp
  obtain ⟨b, b0, hb⟩ := (mem_nhdsGT_iff_exists_Ioo_subset).1 near
  have b0' : (0 : ℝ) < b := b0
  refine ⟨min (1 / 10) (min (err / 20) (b / (2 * a0))), by positivity, fun R B h r hr hf w hs weak slow => ?_⟩
  set d := min (1 / 10) (min (err / 20) (b / (2 * a0))) with hd
  have d0 : 0 < d := by positivity
  have d1 : d ≤ 1 / 10 := min_le_left _ _
  have d2 : d ≤ err / 20 := (min_le_right _ _).trans (min_le_left _ _)
  have d3 : d ≤ b / (2 * a0) := (min_le_right _ _).trans (min_le_right _ _)
  have r0 := hr.1
  obtain ⟨vw, uw⟩ := hs r r0 le_rfl
  have g0 := pull_pos hG hQ h hr (hf r r0 le_rfl)
  have pv := g1a hG h hr
  have pp := push_pull hG hQ h hr (hf r r0 le_rfl)
  have a0' := (h.pos r hr).2.1
  have u0 := (h.pos r hr).2.2.2.1
  have v0 : 0 < B.v r ^ 2 := by rw [pv]; positivity
  -- first: w is small
  have w0 : 0 < w := v0.trans_le vw
  have wd : w ≤ 1 / 10 := by
    have k1 : w * a0 ≤ d * B.pull r := by
      have : w * (w * a0) ≤ w * (d * B.pull r) := by
        calc w * (w * a0) = w ^ 2 * a0 := by ring
          _ ≤ d * B.pull r * B.v r ^ 2 := slow
          _ ≤ d * B.pull r * w := mul_le_mul_of_nonneg_left vw (by positivity)
          _ = w * (d * B.pull r) := by ring
      exact le_of_mul_le_mul_left this w0
    have k2 : w * a0 ≤ 1 / 10 * a0 := by
      calc w * a0 ≤ d * B.pull r := k1
        _ ≤ 1 * (d * a0) := mul_le_mul (by linarith) weak g0.le one_pos.le
        _ ≤ 1 * (1 / 10 * a0) := by gcongr
        _ = _ := one_mul _
    exact le_of_mul_le_mul_right k2 ha
  obtain ⟨A1, A2, _, _, _⟩ := sizes hG hQ h hr (hf r r0 le_rfl) (hle _ (h.pos r hr).2.2.1) wd vw uw
  have S := sum_rule hG hQ h hr hf (fun s h1 h2 => hle _ (h.pos s ⟨h1, h2.trans_lt hr.2⟩).2.2.1) wd hs
  have Eb : |a0 * (B.E r - Q (B.E r)) - B.E r ^ 2| ≤ err / 2 * B.E r ^ 2 := by
    refine hb ⟨(h.pos r hr).2.2.1, ?_⟩
    rw [← pp]
    calc (1 + B.u r) * B.pull r ≤ 11 / 10 * (d * a0) := mul_le_mul (by linarith) weak g0.le (by norm_num)
      _ ≤ 11 / 10 * (b / (2 * a0) * a0) := by gcongr
      _ = 11 / 20 * b := by field_simp; ring
      _ < b := by linarith
  rw [← pp] at Eb S
  rw [pv] at vw slow
  have L := (law_alg r0 g0 ha d0 d1 (by positivity) A1 A2 u0 uw vw weak slow S Eb).2
  have e4 : B.v r ^ 4 = (r * B.A r * B.pull r) ^ 2 := by rw [← pv]; ring
  rw [e4]
  refine L.trans (mul_le_mul_of_nonneg_right (by linarith) (sq_nonneg _))

theorem g9 : G9 := by
  intro G Q hG hQ hle lim err he
  obtain ⟨b, hb⟩ := (eventually_atTop.1 ((lim.eventually (gt_mem_nhds he))))
  refine ⟨max b 1, by positivity, fun R B h r hr hf w hw hs strong slow => ?_⟩
  have r0 := hr.1
  obtain ⟨vw, uw⟩ := hs r r0 le_rfl
  have g0 := pull_pos hG hQ h hr (hf r r0 le_rfl)
  have pp := push_pull hG hQ h hr (hf r r0 le_rfl)
  have u0 := (h.pos r hr).2.2.2.1
  have e0 := (h.pos r hr).2.2.1
  have S := sum_rule hG hQ h hr hf (fun s h1 h2 => hle _ (h.pos s ⟨h1, h2.trans_lt hr.2⟩).2.2.1) hw hs
  have q0 := hQ.nonneg _ e0
  have q1 : Q (B.E r) ≤ 11 / 10 * err * B.pull r := by
    have : Q (B.E r) / B.E r < err := hb _ (by
      rw [← pp]
      calc b ≤ max b 1 := le_max_left _ _
        _ ≤ B.pull r := strong
        _ ≤ (1 + B.u r) * B.pull r := le_mul_of_one_le_left g0.le (by linarith))
    rw [div_lt_iff₀ e0] at this
    calc Q (B.E r) ≤ err * B.E r := this.le
      _ = err * ((1 + B.u r) * B.pull r) := by rw [pp]
      _ ≤ err * (11 / 10 * B.pull r) := by gcongr; linarith
      _ = _ := by ring
  have e : G * B.stars r / r ^ 2 - B.pull r = (G * B.stars r / r - r * (B.pull r - Q (B.E r))) / r - Q (B.E r) := by field_simp; ring
  have S' : |(G * B.stars r / r - r * (B.pull r - Q (B.E r))) / r| ≤ 4 * err * B.pull r := by
    rw [abs_div, abs_of_pos r0, div_le_iff₀ r0]
    calc |G * B.stars r / r - r * (B.pull r - Q (B.E r))| ≤ 4 * w ^ 2 := S
      _ ≤ 4 * (err * (r * B.pull r)) := by gcongr
      _ = _ := by ring
  rw [e]
  refine (abs_sub _ _).trans ?_
  rw [abs_of_nonneg q0]
  have : 0 ≤ err * B.pull r := by positivity
  linarith

theorem g10 : G10 := by
  intro f fc f1 fm
  refine ⟨fun s => s - f s, ⟨continuousOn_id.sub fc, fm, fun s hs => sub_nonneg.2 (f1 s hs).2⟩, fun s hs => by linarith [(f1 s hs).1], ?_⟩
  intro G R B hG h r hr hf w hw hs hu
  have hQ : Fluid fun s => s - f s := ⟨continuousOn_id.sub fc, fm, fun s hs => sub_nonneg.2 (f1 s hs).2⟩
  have pp := push_pull hG hQ h hr (hf r hr.1 le_rfl)
  rw [hu, add_zero, one_mul] at pp
  have S := sum_rule hG hQ h hr hf (fun s h1 h2 => by have := (f1 _ (h.pos s ⟨h1, h2.trans_lt hr.2⟩).2.2.1).1; linarith) hw hs
  rw [← pp] at S
  simpa using S

theorem g11 : G11 := by
  intro G a0 D0 eps R B hG ha hD hD1 heps hed h r hr hf edge w hw hs
  have hQ : Fluid fun g => a0 * max D0 (g / (a0 + g)) + eps * g := by
    refine ⟨?_, ?_, ?_⟩
    · have c : ContinuousOn (fun g : ℝ => g / (a0 + g)) (Ioi 0) := continuousOn_id.div (continuousOn_const.add continuousOn_id) fun x hx => by have : (0 : ℝ) < x := hx; exact (by positivity : (0 : ℝ) < a0 + x).ne'
      exact (continuousOn_const.mul (ContinuousOn.sup continuousOn_const c)).add (continuousOn_const.mul continuousOn_id)
    · intro x hx y hy hxy
      have hx' : (0 : ℝ) < x := hx
      have hy' : (0 : ℝ) < y := hy
      have : x / (a0 + x) ≤ y / (a0 + y) := by rw [div_le_div_iff₀ (by positivity) (by positivity)]; nlinarith
      show a0 * max D0 (x / (a0 + x)) + eps * x ≤ a0 * max D0 (y / (a0 + y)) + eps * y
      gcongr
    · intro s hs; have : 0 ≤ max D0 (s / (a0 + s)) := hD.le.trans (le_max_left _ _); positivity
  have r0 := hr.1
  -- from the edge up the maximum is its second part
  have top : ∀ g, a0 * D0 / (1 - D0) ≤ g → 0 < g ∧ max D0 (g / (a0 + g)) = g / (a0 + g) ∧ D0 ≤ g / (a0 + g) := fun g hg => by
    have d1 : 0 < 1 - D0 := by linarith
    have g0 : 0 < g := lt_of_lt_of_le (by positivity) hg
    have : D0 ≤ g / (a0 + g) := by
      rw [le_div_iff₀ (by positivity)]
      have := (div_le_iff₀ d1).1 hg
      linarith
    exact ⟨g0, max_eq_right this, this⟩
  have inn : ∀ s, 0 < s → s ≤ r → s ∈ Ioo 0 R := fun s h1 h2 => ⟨h1, h2.trans_lt hr.2⟩
  have Eg : ∀ s, 0 < s → s ≤ r → a0 * D0 / (1 - D0) ≤ B.E s := fun s h1 h2 => by
    rw [← push_pull hG hQ h (inn s h1 h2) (hf s h1 h2)]
    have := (top _ (edge s h1 h2)).1
    have u0 := (h.pos s (inn s h1 h2)).2.2.2.1
    exact (edge s h1 h2).trans (le_mul_of_one_le_left this.le (by linarith))
  have S := sum_rule hG hQ h hr hf (fun s h1 h2 => by
    obtain ⟨g0, g1, g2⟩ := top _ (Eg s h1 h2)
    show a0 * max D0 (B.E s / (a0 + B.E s)) + eps * B.E s ≤ B.E s
    rw [g1]
    have k : eps * B.E s ≤ B.E s / (a0 + B.E s) * B.E s := mul_le_mul_of_nonneg_right (hed.trans g2) g0.le
    have : a0 * (B.E s / (a0 + B.E s)) + B.E s / (a0 + B.E s) * B.E s = B.E s := by field_simp
    linarith) hw hs
  obtain ⟨g0, g1, g2⟩ := top _ (edge r r0 le_rfl)
  obtain ⟨e0, e1, e2⟩ := top _ (Eg r r0 le_rfl)
  have pp := push_pull hG hQ h hr (hf r r0 le_rfl)
  have pv := g1a hG h hr
  obtain ⟨vw, uw⟩ := hs r r0 le_rfl
  have u0 := (h.pos r hr).2.2.2.1
  have a00 := (h.pos r hr).2.1
  have w0 : 0 ≤ w := u0.trans uw
  have A1 := (sizes hG hQ h hr (hf r r0 le_rfl) (by
    obtain ⟨g0, g1, g2⟩ := top _ (Eg r r0 le_rfl)
    show a0 * max D0 (B.E r / (a0 + B.E r)) + eps * B.E r ≤ B.E r
    rw [g1]
    have k : eps * B.E r ≤ B.E r / (a0 + B.E r) * B.E r := mul_le_mul_of_nonneg_right (hed.trans g2) g0.le
    have : a0 * (B.E r / (a0 + B.E r)) + B.E r / (a0 + B.E r) * B.E r = B.E r := by field_simp
    linarith) hw vw uw).1
  simp only [e1] at S
  -- the difference between Q(E) and Q(g)
  have dQ : 0 ≤ (a0 * (B.E r / (a0 + B.E r)) + eps * B.E r) - (a0 * (B.pull r / (a0 + B.pull r)) + eps * B.pull r) ∧ (a0 * (B.E r / (a0 + B.E r)) + eps * B.E r) - (a0 * (B.pull r / (a0 + B.pull r)) + eps * B.pull r) ≤ 2 * (B.u r * B.pull r) := by
    have E1 : B.E r - B.pull r = B.u r * B.pull r := by rw [← pp]; ring
    have ug : 0 ≤ B.u r * B.pull r := mul_nonneg u0 g0.le
    have e : a0 * (B.E r / (a0 + B.E r)) - a0 * (B.pull r / (a0 + B.pull r)) = (a0 / (a0 + B.E r)) * (a0 / (a0 + B.pull r)) * (B.E r - B.pull r) := by field_simp; ring
    have f1 : 0 ≤ a0 / (a0 + B.E r) ∧ a0 / (a0 + B.E r) ≤ 1 := ⟨by positivity, by rw [div_le_one (by positivity)]; linarith⟩
    have f2 : 0 ≤ a0 / (a0 + B.pull r) ∧ a0 / (a0 + B.pull r) ≤ 1 := ⟨by positivity, by rw [div_le_one (by positivity)]; linarith⟩
    have f3 : 0 ≤ (a0 / (a0 + B.E r)) * (a0 / (a0 + B.pull r)) ∧ (a0 / (a0 + B.E r)) * (a0 / (a0 + B.pull r)) ≤ 1 := ⟨mul_nonneg f1.1 f2.1, mul_le_one₀ f1.2 f2.1 f2.2⟩
    have e' : (a0 * (B.E r / (a0 + B.E r)) + eps * B.E r) - (a0 * (B.pull r / (a0 + B.pull r)) + eps * B.pull r) = ((a0 / (a0 + B.E r)) * (a0 / (a0 + B.pull r)) + eps) * (B.u r * B.pull r) := by
      rw [← E1]; linear_combination e
    rw [e']
    exact ⟨mul_nonneg (by linarith [f3.1]) ug, mul_le_mul_of_nonneg_right (by linarith [f3.2]) ug⟩
  have rg : r * B.pull r ≤ w := by
    calc r * B.pull r = r * 1 * B.pull r := by ring
      _ ≤ r * B.A r * B.pull r := by gcongr
      _ = B.v r ^ 2 := pv.symm
      _ ≤ w := vw
  have K : r * (2 * (B.u r * B.pull r)) ≤ 2 * w ^ 2 := by
    calc r * (2 * (B.u r * B.pull r)) = 2 * (B.u r * (r * B.pull r)) := by ring
      _ ≤ 2 * (w * w) := by gcongr
      _ = _ := by ring
  have T : G * B.stars r / r - r * (B.pull r ^ 2 / (a0 + B.pull r) - eps * B.pull r) = (G * B.stars r / r - r * (B.pull r - (a0 * (B.E r / (a0 + B.E r)) + eps * B.E r))) -
      r * ((a0 * (B.E r / (a0 + B.E r)) + eps * B.E r) - (a0 * (B.pull r / (a0 + B.pull r)) + eps * B.pull r)) := by
    have : B.pull r ^ 2 / (a0 + B.pull r) = B.pull r - a0 * (B.pull r / (a0 + B.pull r)) := by field_simp; ring
    rw [this]; ring
  rw [T]
  have M := mul_le_mul_of_nonneg_left dQ.2 r0.le
  have M0 := mul_nonneg r0.le dQ.1
  obtain ⟨s1, s2⟩ := abs_le.1 S
  rw [abs_le]; constructor <;> linarith [sq_nonneg w]
end NCC1
