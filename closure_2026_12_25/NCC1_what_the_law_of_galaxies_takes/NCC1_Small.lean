import NCC1_Plain
import NCC1_Gal
import NCC1_Model
/-! G5: equal strength to first order says that the share of ordinary matter can fade. A1, A3: the law fails without equal strength, and with all matter as M. -/
open MeasureTheory Set Filter Topology
namespace NCC1

/-- a small plain galaxy, measured at one place -/
lemma small {G g d : ℝ} {Q : ℝ → ℝ} (hG : 0 < G) (hQ : Fluid Q) (g0 : 0 < g) (q1 : Q g < g) (q0 : 0 < Q g) (d0 : 0 < d) : ∃ (R : ℝ) (B : Body), Galaxy G Q R B ∧ ∃ r ∈ Ioo 0 R, ∃ w, 0 < w ∧ w ≤ d ∧
    B.Filled r ∧ B.Slow r w ∧ B.pull r = g ∧ B.E r = g ∧ B.v r ^ 2 = w ∧ r * g ≤ w ∧ w ≤ 5 / 4 * (r * g) ∧ abs (G * B.stars r / r - r * (g - Q g)) ≤ 4 * w ^ 2 := by
  obtain ⟨R, B, R0, gal, f⟩ := g7 G g (min d (1 / 10)) Q hG hQ g0 q1 q0 (by positivity)
  have hr : R / 2 ∈ Ioo 0 R := ⟨by linarith, by linarith⟩
  generalize R / 2 = r at hr
  obtain ⟨f1, f2, f3, f4, f5, f6, f7, f8⟩ := f r hr
  have r0 := hr.1
  have inn : ∀ s, 0 < s → s ≤ r → s ∈ Ioo 0 R := fun s h1 h2 => ⟨h1, h2.trans_lt hr.2⟩
  have fil : B.Filled r := fun s h1 h2 => (f s (inn s h1 h2)).2.2.2.1
  have slo : B.Slow r (B.v r ^ 2) := fun s h1 h2 => ⟨pow_le_pow_left₀ (gal.pos s (inn s h1 h2)).2.2.2.2.2.2.1 (f8 s h1 h2) 2, by rw [(f s (inn s h1 h2)).2.2.1]; positivity⟩
  have w1 : B.v r ^ 2 ≤ 1 / 10 := f7.trans (min_le_right _ _)
  have qe : ∀ s, 0 < s → s ≤ r → Q (B.E s) ≤ B.E s := fun s h1 h2 => by rw [(f s (inn s h1 h2)).2.1]; exact q1.le
  obtain ⟨A1, A2, _⟩ := sizes hG hQ gal hr f4 (qe r r0 le_rfl) w1 le_rfl (by rw [f3]; positivity)
  have pv := g1a hG gal hr
  rw [f1] at pv
  have S := sum_rule hG hQ gal hr fil qe w1 slo
  rw [f1, f2] at S
  have rg : 0 < r * g := mul_pos r0 g0
  refine ⟨R, B, gal, r, hr, B.v r ^ 2, by positivity, f7.trans (min_le_left _ _), fil, slo, f1, f2, rfl, ?_, ?_, S⟩
  · rw [pv]
    calc r * g = 1 * (r * g) := (one_mul _).symm
      _ ≤ B.A r * (r * g) := mul_le_mul_of_nonneg_right A1 rg.le
      _ = _ := by ring
  · have k : B.A r * (r * g) ≤ (5 / 4) * (r * g) := mul_le_mul_of_nonneg_right (by linarith) rg.le
    have e : r * B.A r * g = B.A r * (r * g) := by ring
    rw [pv, e]; exact k

/-- the numbers against A1 and A3: with g and r at most 1/100, w^2 is far below r^2 g -/
lemma tiny {r g w : ℝ} (r0 : 0 < r) (g0 : 0 < g) (g1 : g ≤ 1 / 100) (w0 : 0 < w) (w1 : r * g ≤ w) (w2 : w ≤ 5 / 4 * (r * g)) (w3 : w ≤ g / 100) :
    0 < r ^ 2 * g ∧ w ^ 2 ≤ r ^ 2 * g / 64 ∧ r * w ^ 2 ≤ w ^ 2 / 100 := by
  have P : 0 < r ^ 2 * g := by positivity
  refine ⟨P, ?_, ?_⟩
  · calc w ^ 2 ≤ (5 / 4 * (r * g)) ^ 2 := pow_le_pow_left₀ w0.le w2 2
      _ = 25 / 16 * (r ^ 2 * g) * g := by ring
      _ ≤ 25 / 16 * (r ^ 2 * g) * (1 / 100) := mul_le_mul_of_nonneg_left g1 (by positivity)
      _ = _ := by ring
  · have r1 : r ≤ 1 / 100 := by
      have : r * g ≤ 1 / 100 * g := by linarith
      exact le_of_mul_le_mul_right this g0
    calc r * w ^ 2 ≤ 1 / 100 * w ^ 2 := mul_le_mul_of_nonneg_right r1 (sq_nonneg _)
      _ = _ := by ring

theorem not_a1 : ¬ A1 := fun a => by
  obtain ⟨del, d0, H⟩ := a 1 1 (fun s => s / 2) one_pos one_pos half_fluid (fun s hs => by show s / 2 ≤ s; linarith) (1 / 2) (by norm_num)
  obtain ⟨g, g0, gd, g1⟩ : ∃ g, 0 < g ∧ g ≤ del ∧ g ≤ 1 / 100 := ⟨min del (1 / 100), by positivity, min_le_left _ _, min_le_right _ _⟩
  obtain ⟨R, B, gal, r, hr, w, w0, wd, fil, slo, p, e, v, w1, w2, S⟩ := small (G := 1) one_pos half_fluid g0 (by show g / 2 < g; linarith) (by show 0 < g / 2; positivity) (d := min (del * g) (g / 100)) (by positivity)
  have r0 := hr.1
  have K := H R B gal r hr fil w slo (by rw [p, mul_one]; exact gd) (by
    rw [p, v, mul_one, pow_two]; exact mul_le_mul_of_nonneg_right (wd.trans (min_le_left _ _)) w0.le)
  have v4 : B.v r ^ 4 = w ^ 2 := by rw [← v]; ring
  rw [v4, mul_one, one_mul] at K
  rw [one_mul] at S
  obtain ⟨t1, t2, t3⟩ := tiny r0 g0 g1 w0 w1 w2 (wd.trans (min_le_right _ _))
  have k1 := (abs_le.1 K).1
  have s1 := mul_le_mul_of_nonneg_left (abs_le.1 S).1 r0.le
  have s2 : r * (B.stars r / r - r * (g - g / 2)) = B.stars r - r ^ 2 * g / 2 := by field_simp; ring
  rw [s2] at s1
  linarith

theorem not_a3 : ¬ A3 := fun a => by
  obtain ⟨del, d0, H⟩ := a 1 1 (fun s => 1 * s / (1 + s)) one_pos one_pos (model_fluid one_pos) (fun s hs => (model_less one_pos hs).2.le) (model_equal one_pos) 1 one_pos
  obtain ⟨g, g0, gd, g1⟩ : ∃ g, 0 < g ∧ g ≤ del ∧ g ≤ 1 / 100 := ⟨min del (1 / 100), by positivity, min_le_left _ _, min_le_right _ _⟩
  obtain ⟨R, B, gal, r, hr, w, w0, wd, fil, slo, p, e, v, w1, w2, S⟩ := small (G := 1) one_pos (model_fluid one_pos) g0 (model_less one_pos g0).2 (model_less one_pos g0).1 (d := min (del * g) (g / 100)) (by positivity)
  have r0 := hr.1
  have K := H R B gal r hr fil w slo (by rw [p, mul_one]; exact gd) (by
    rw [p, v, mul_one, pow_two]; exact mul_le_mul_of_nonneg_right (wd.trans (min_le_left _ _)) w0.le)
  have v4 : B.v r ^ 4 = w ^ 2 := by rw [← v]; ring
  rw [v4, mul_one, e] at K
  simp only [one_mul] at K S
  obtain ⟨t1, t2, t3⟩ := tiny r0 g0 g1 w0 w1 w2 (wd.trans (min_le_right _ _))
  generalize g / (1 + g) = q at *
  have k1 := (abs_le.1 K).1
  have s1 := mul_le_mul_of_nonneg_left (abs_le.1 S).1 r0.le
  have s2 : r * (B.stars r / r - r * (g - q)) = B.stars r + r ^ 2 * q - r ^ 2 * g := by field_simp; ring
  rw [s2] at s1
  linarith

theorem g5 : G5 := by
  intro G k Q hG hQ hlt lim
  have k1 : k ≤ 1 := by
    refine le_of_tendsto lim ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have : (0 : ℝ) < s := hs
    rw [div_le_one this]; exact (hlt s this).2.le
  constructor
  · intro fades
    by_contra hk
    have k2 : k < 1 := lt_of_le_of_ne k1 hk
    obtain ⟨b, b0, hb⟩ := (mem_nhdsGT_iff_exists_Ioo_subset).1 (lim.eventually (gt_mem_nhds (show k < (1 + k) / 2 by linarith)))
    have b0' : (0 : ℝ) < b := b0
    obtain ⟨err, e0, e1, e2, e3⟩ : ∃ err : ℝ, 0 < err ∧ err ≤ 1 / 10 ∧ err ≤ b / 2 ∧ err ≤ (1 - k) / 14 :=
      ⟨min (1 / 10) (min (b / 2) ((1 - k) / 14)), by have := sub_pos.2 k2; positivity, min_le_left _ _, (min_le_right _ _).trans (min_le_left _ _), (min_le_right _ _).trans (min_le_right _ _)⟩
    obtain ⟨R, B, gal, r, hr, w, w1, fil, slo, p1, w2, st⟩ := fades err e0
    have r0 := hr.1
    have g0 := pull_pos hG hQ gal hr (fil r r0 le_rfl)
    have pp := push_pull hG hQ gal hr (fil r r0 le_rfl)
    have E0 := (gal.pos r hr).2.2.1
    have u0 := (gal.pos r hr).2.2.2.1
    have uw := (slo r r0 le_rfl).2
    have E1 : B.E r ≤ (1 + err) * B.pull r := by rw [← pp]; exact mul_le_mul_of_nonneg_right (by linarith) g0.le
    have E2 : B.E r < b := by
      calc B.E r ≤ (1 + err) * B.pull r := E1
        _ ≤ 11 / 10 * (b / 2) := mul_le_mul (by linarith) (p1.trans e2) g0.le (by norm_num)
        _ < b := by linarith
    have qs : Q (B.E r) / B.E r < (1 + k) / 2 := hb ⟨E0, E2⟩
    rw [div_lt_iff₀ E0] at qs
    have S := (abs_le.1 (sum_rule hG hQ gal hr fil (fun s h1 h2 => (hlt _ (gal.pos s ⟨h1, h2.trans_lt hr.2⟩).2.2.1).2.le) (w1.trans e1) slo)).1
    have s1 : G * B.stars r / r ≤ r * (err * Q (B.E r)) := by rw [div_le_iff₀ r0]; linarith
    have s2 : r * (B.pull r - Q (B.E r)) ≤ r * (err * Q (B.E r) + 4 * err * B.pull r) := by
      have : r * (err * Q (B.E r) + 4 * err * B.pull r) = r * (err * Q (B.E r)) + 4 * (err * (r * B.pull r)) := by ring
      rw [this]; linarith
    have s3 := le_of_mul_le_mul_left s2 r0
    have m1 : (1 + k) / 2 * B.E r ≤ B.E r - (1 - k) / 2 * B.pull r := by
      have : (1 - k) / 2 * B.pull r ≤ (1 - k) / 2 * B.E r := by
        refine mul_le_mul_of_nonneg_left ?_ (by linarith)
        rw [← pp]; exact le_mul_of_one_le_left g0.le (by linarith)
      linarith
    have s4 : (1 + err) * Q (B.E r) ≤ (1 + err) * ((1 + err) * B.pull r - (1 - k) / 2 * B.pull r) := mul_le_mul_of_nonneg_left (by linarith) (by linarith)
    have s5 : B.pull r * (1 - 4 * err) ≤ B.pull r * ((1 + err) * (1 + err - (1 - k) / 2)) := by
      have : B.pull r * ((1 + err) * (1 + err - (1 - k) / 2)) = (1 + err) * ((1 + err) * B.pull r - (1 - k) / 2 * B.pull r) := by ring
      rw [this]; linarith
    have s6 := le_of_mul_le_mul_left s5 g0
    have ee : err ^ 2 ≤ err / 10 := by have := mul_nonneg e0.le (sub_nonneg.2 e1); nlinarith
    have ek : 0 ≤ err * ((1 - k) / 2) := mul_nonneg e0.le (by linarith)
    have s7 : (1 + err) * (1 + err - (1 - k) / 2) = 1 + 2 * err + err ^ 2 - (1 - k) / 2 - err * ((1 - k) / 2) := by ring
    rw [s7] at s6
    linarith
  · intro hk err he
    rw [hk] at lim
    obtain ⟨c, c0, c1, c2⟩ : ∃ c : ℝ, 0 < c ∧ c ≤ 1 / 2 ∧ c ≤ err / 4 := ⟨min (1 / 2) (err / 4), by positivity, min_le_left _ _, min_le_right _ _⟩
    obtain ⟨g, hg, hg2⟩ := ((lim.eventually (lt_mem_nhds (show 1 - c < 1 by linarith))).and (Ioo_mem_nhdsGT he)).exists
    have g0 : 0 < g := hg2.1
    rw [lt_div_iff₀ g0] at hg
    obtain ⟨R, B, gal, r, hr, w, w0, wd, fil, slo, p, e, v, w1, w2, S⟩ := small hG hQ g0 (hlt g g0).2 (hlt g g0).1 (d := err / 20) (by positivity)
    have r0 := hr.1
    have rg : 0 < r * g := mul_pos r0 g0
    have ww : w ^ 2 ≤ err / 16 * (r * g) := by
      calc w ^ 2 = w * w := pow_two w
        _ ≤ err / 20 * (5 / 4 * (r * g)) := mul_le_mul wd w2 w0.le (by positivity)
        _ = _ := by ring
    refine ⟨R, B, gal, r, hr, w, by linarith, fil, slo, by rw [p]; exact hg2.2.le, ?_, ?_⟩
    · rw [p]; have : 0 ≤ err * (r * g) := by positivity
      linarith
    · rw [e]
      have s1 := mul_le_mul_of_nonneg_left (abs_le.1 S).2 r0.le
      have s2 : r * (G * B.stars r / r - r * (g - Q g)) = G * B.stars r - r ^ 2 * (g - Q g) := by field_simp
      rw [s2] at s1
      have a1 : r ^ 2 * (g - Q g) ≤ r ^ 2 * (err / 4 * g) := by
        refine mul_le_mul_of_nonneg_left ?_ (sq_nonneg _)
        have : c * g ≤ err / 4 * g := mul_le_mul_of_nonneg_right c2 g0.le
        linarith
      have a2 := mul_le_mul_of_nonneg_left ww r0.le
      have a3 : r ^ 2 * (g / 2) ≤ r ^ 2 * Q g := by
        refine mul_le_mul_of_nonneg_left ?_ (sq_nonneg _)
        have : c * g ≤ 1 / 2 * g := mul_le_mul_of_nonneg_right c1 g0.le
        linarith
      have a4 := mul_le_mul_of_nonneg_left a3 he.le
      have e1 : r * (err / 16 * (r * g)) = err / 16 * (r ^ 2 * g) := by ring
      have e2 : r ^ 2 * (err / 4 * g) = err / 4 * (r ^ 2 * g) := by ring
      have e3 : err * (r ^ 2 * (g / 2)) = err / 2 * (r ^ 2 * g) := by ring
      rw [e1] at a2; rw [e2] at a1; rw [e3] at a4
      linarith
end NCC1
