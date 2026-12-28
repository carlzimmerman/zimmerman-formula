import LCC23_Mat
import LCC23_Size
/-! ALL THE PIECES EXIST AT ONCE: the core, the place in the gap where the halo starts, and the halo. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC1 LCC2 LCC3 LCC13 LCC21 LCC22
/-- what the balance says of the push's slope in matter of ratio L -/
def Bal (d e L : ℝ) (Z : ℝ → ℝ) (t : ℝ) : Prop := ∃ z', HasDerivAt Z z' t ∧ sl e L (Z t) * z' = Jz d e L (Z t) / Sz d e L t (Z t) - 2 * sg e L (Z t) / t
/-- the core with the push Zc out to c1, a gap out to t2, the halo with the push Zh out to c3 -/
structure Parts (d e c1 c3 : ℝ) (Zc Zh : ℝ → ℝ) (t2 : ℝ) : Prop where
  E : Edge d e c1 (Zc c1)
  c12 : c1 < t2
  t25 : t2 ≤ 5 / 4 * c1
  t23 : t2 < c3
  c3d : c3 ≤ d ^ 2 / 100
  c31 : d * c3 ≤ 4 / 5 * c1
  cZc : Continuous Zc
  Fc : ∀ t, Fine d e 2 (kept 0 c1 t) (Zc t)
  Zc3 : ∀ t, 2998 / 1000 ≤ Zc t
  Dc : ∀ t ∈ Ioo 0 c1, Bal d e 2 Zc t
  meets : Xu d e c1 (Sz d e 2 c1 (Zc c1)) (c1 ^ 2 * Op e (Zc c1)) t2 = push d e (c1 ^ 2 * Op e (Zc c1) / t2 ^ 2)
  low : 19 / 20 ≤ Zh t2
  O2 : c1 ^ 2 * Op e (Zc c1) / t2 ^ 2 = Op e (Zh t2)
  Zh2 : Zh t2 = push d e (c1 ^ 2 * Op e (Zc c1) / t2 ^ 2)
  cZh : Continuous Zh
  Fh : ∀ t, Fine d e 1 (kept t2 c3 t) (Zh t)
  Zh1 : ∀ t, Zh t ≤ 11 / 10
  Dh : ∀ t ∈ Ioo t2 c3, Bal d e 1 Zh t
  law : ∀ t ∈ Icc t2 c3, |t ^ 2 * sg e 1 (Zh t) - c1 ^ 2 * Op e (Zc c1)| ≤ 2 * t ^ 3
theorem parts_ex {d e : ℝ} (n : Nums e d) {c1 c3 : ℝ} (c0 : 0 < c1) (h1 : 5 / 4 * c1 < c3) (h2 : d * c3 ≤ 4 / 5 * c1) (h3 : c3 ≤ d ^ 2 / 100) : ∃ Zc Zh t2, Parts d e c1 c3 Zc Zh t2 := by
  have c6 := t_small n h3
  have c8 : c1 ≤ 1 / 8000 := by linarith
  obtain ⟨Zc, cZ, F, rg, b, D⟩ := matter n (L := 2) (a := 0) (b := c1) (p0 := 0) (s1 := -(1 / 4000)) (s2 := 1 / 4000) le_rfl c0 (by norm_num) two_pos (k2 n)
    (fun s hs => ⟨core_disk n hs.1, fun t ht => core_fine n ht.1 (ht.2.trans (by linarith)) hs.1 hs.2⟩)
    (fun t ht x hx => by
      have t0 := ht.1
      rw [sub_zero] at hx
      have q : |x / t ^ 2| ≤ 2 * t := by
        rw [abs_div, abs_of_nonneg (sq_nonneg t)]; exact div_le_of_le_mul₀ (sq_nonneg t) (by linarith) (by linarith)
      have := abs_le.1 (q.trans (by linarith [ht.2] : 2 * t ≤ 1 / 4000)); exact ⟨this.1, this.2⟩) (fun _ => rfl)
  have lohi : ∀ t, 2998 / 1000 ≤ Zc t ∧ Zc t ≤ 3003 / 1000 + 176 / 10 * e := fun t => by
    obtain ⟨s, hs, h⟩ := rg t; rw [h]; exact ⟨core_lo n hs.1, core_hi n hs.2⟩
  have E : Edge d e c1 (Zc c1) := by
    have f := F c1; rw [kept_id ⟨c0.le, le_rfl⟩] at f
    refine ⟨c0, c8, f, (lohi c1).1, (lohi c1).2, ?_⟩
    have q := b c1 ⟨c0.le, le_rfl⟩
    rw [sub_zero, abs_mul, abs_of_nonneg (sq_nonneg c1)] at q
    exact le_of_mul_le_mul_left (by linarith) (pow_pos c0 2)
  obtain ⟨t2, g1, g2, g3⟩ := gap_ex n E
  obtain ⟨m1, m2, m3, m4⟩ := meet n E g1 g2 g3
  have t20 := c0.trans g1; have t23 := g2.trans_lt h1
  set Y := push d e (c1 ^ 2 * Op e (Zc c1) / t2 ^ 2) with hY
  have sl0 := s_lo n
  have d1 := n.d1; have d0 := n.d0
  obtain ⟨Zh, cH, FH, rH, bH, DH⟩ := matter n (L := 1) (a := t2) (b := c3) (p0 := t2 ^ 2 * Y - c1 ^ 2 * Op e (Zc c1)) (s1 := d * (d - e) / (1 - d)) (s2 := 11 / 20) t20.le t23
    (by nlinarith [sl0.2]) one_pos (k1 n)
    (fun s hs => ⟨halo_disk n (sl0.1.trans_le hs.1), fun t ht => halo_fine n ht.1 (ht.2.trans h3) hs.1 hs.2⟩)
    (fun t ht x hx => halo_in n E g1 m2 m4 h2 h3 ht hx) (fun h => absurd h t20.ne')
  have e1 := e_small n
  have at2 : Zh t2 = Y := by
    obtain ⟨s, hs, h⟩ := rH t2
    have q := bH t2 ⟨le_rfl, t23.le⟩
    rw [sub_self, mul_zero] at q
    have q := sub_eq_zero.1 (abs_eq_zero.1 (le_antisymm q (abs_nonneg _)))
    have r : c1 ^ 2 * Op e (Zc c1) = t2 ^ 2 * Op e Y := by rw [← m3]; field_simp
    have q2 : sg e 1 (Zh t2) = sg e 1 Y := mul_left_cancel₀ (pow_ne_zero 2 t20.ne') (by rw [q, r]; unfold sg; ring)
    have p := halo_lo n hs.1
    have p0 : 0 ≤ Eo e 1 s := (div_pos d0 (d_1 n)).le.trans p
    rw [h, sg_Eo one_pos (k1 n) (halo_disk n (sl0.1.trans_le hs.1)).le p0] at q2
    rw [h, q2]; exact Eo_sg one_pos (k1 n) (by linarith) (by nlinarith [mul_self_nonneg Y, k1 n])
  refine ⟨Zc, Zh, t2, E, g1, g2, t23, h3, h2, cZ, F, fun t => (lohi t).1, D, g3, by rw [at2]; exact m1, by rw [at2]; exact m3, at2, cH, FH, fun t => ?_, DH, fun t ht => ?_⟩
  · obtain ⟨s, hs, h⟩ := rH t; rw [h]; exact halo_hi n hs.2
  · have q := abs_le.1 (bH t ht); have m := abs_le.1 m4
    rw [abs_le]; constructor <;> linarith [q.1, q.2, m.1, m.2]
end LCC23
