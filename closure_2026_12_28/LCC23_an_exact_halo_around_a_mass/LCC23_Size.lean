import LCC23_Void
/-! THE SIZES: how strong the push is in the core, in the gap and in the halo. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC1 LCC2 LCC3 LCC13 LCC21 LCC22
section
variable {e d : ℝ} (n : Nums e d)
include n
/-! ### the core -/
lemma k2 : 0 < 1 - (2 : ℝ) ^ 2 * e := by linarith [e_small n]
lemma core_lo {s : ℝ} (hs : -(1 / 4000) ≤ s) : 2998 / 1000 ≤ Eo e 2 s := by
  refine Eo_lo two_pos (k2 n) (by norm_num) ?_
  have h : sg e 2 (2998 / 1000) = 1499 / 1000 - 2998 / 1999 - 5996 / 1000 * e := by unfold sg Op; ring
  rw [h]; linarith [n.e0]
lemma core_hi {s : ℝ} (hs : s ≤ 1 / 4000) : Eo e 2 s ≤ 3003 / 1000 + 176 / 10 * e := by
  have e0 := n.e0; have h := sub_nonneg.2 (e_small n)
  have z0 : 0 ≤ 3003 / 1000 + 176 / 10 * e := by positivity
  refine Eo_hi two_pos (k2 n) z0 ?_ ?_
  · have q : (3003 / 1000 + 176 / 10 * e) / (1 + (3003 / 1000 + 176 / 10 * e)) ≤ (3003 / 1000 + 176 / 10 * e) / 4 - e * (3003 / 1000 + 176 / 10 * e) - 1 / 8000 := by
      rw [div_le_iff₀ (by positivity)]
      nlinarith [mul_nonneg e0.le h, mul_nonneg (mul_nonneg e0.le e0.le) h]
    unfold sg Op; linarith
  · have a : (15 / 16 : ℝ) ≤ 1 - 2 ^ 2 * e := by linarith
    have b : (16 : ℝ) ≤ (1 + (3003 / 1000 + 176 / 10 * e)) ^ 2 := by nlinarith
    linarith [mul_le_mul a b (by norm_num) (by linarith)]
lemma core_disk {s : ℝ} (hs : -(1 / 4000) ≤ s) : 0 < disk e 2 s := by
  have k := k2 n; have e0 := n.e0
  have a : 29 / 10 ≤ (2 : ℝ) ^ 2 - (1 - 2 ^ 2 * e) + 2 * s := by linarith
  have b := pow_le_pow_left₀ (by norm_num) a 2
  have c : 0 ≤ (1 - (2 : ℝ) ^ 2 * e) * (s + 1 / 4000) := mul_nonneg k.le (by linarith)
  unfold disk; linarith
lemma core_fine {t s : ℝ} (t0 : 0 ≤ t) (t1 : t ≤ d ^ 2 / 100) (h1 : -(1 / 4000) ≤ s) (h2 : s ≤ 1 / 4000) : Fine d e 2 t (Eo e 2 s) := by
  have a := core_lo n h1; have b := core_hi n h2; have e1 := e_small n; have d1 := n.d1; have d0 := n.d0; have k := k2 n
  generalize Eo e 2 s = Z at *
  refine ⟨t0, t1, two_pos, le_rfl, k, ?_, by linarith, by nlinarith, by linarith, by linarith⟩
  have a1 : (15 / 16 : ℝ) ≤ 1 - 2 ^ 2 * e := by linarith
  have a2 : (15 : ℝ) ≤ (1 + Z) ^ 2 := by nlinarith
  linarith [mul_le_mul a1 a2 (by norm_num) (by linarith)]
/-! ### the halo -/
lemma k1 : 0 < 1 - (1 : ℝ) ^ 2 * e := by linarith [e_small n]
lemma d_1 : 0 < 1 - d := by linarith [n.d1]
lemma sg_d : sg e 1 (d / (1 - d)) = d * (d - e) / (1 - d) := by
  have q := (d_1 n).ne'
  have h : 1 + d / (1 - d) = 1 / (1 - d) := by field_simp; ring
  unfold sg Op; rw [h, div_div_div_cancel_right₀ q]; field_simp; ring
lemma s_lo : 0 < d * (d - e) / (1 - d) ∧ d * (d - e) / (1 - d) ≤ 8 / 7 * d ^ 2 := by
  have d0 := n.d0; have e0 := n.e0; have q := d_1 n; have := n.ed
  refine ⟨div_pos (mul_pos d0 (by linarith)) q, ?_⟩
  rw [div_le_iff₀ q]; nlinarith [mul_nonneg (sq_nonneg d) (sub_nonneg.2 n.d1), mul_pos d0 e0]
lemma halo_lo {s : ℝ} (hs : d * (d - e) / (1 - d) ≤ s) : d / (1 - d) ≤ Eo e 1 s := Eo_lo one_pos (k1 n) (div_pos n.d0 (d_1 n)).le (by rw [sg_d n]; exact hs)
lemma halo_hi {s : ℝ} (hs : s ≤ 11 / 20) : Eo e 1 s ≤ 11 / 10 := by
  have e1 := e_small n
  refine Eo_hi one_pos (k1 n) (by norm_num) ?_ (by linarith)
  have h : sg e 1 (11 / 10) = 11 / 10 - 11 / 21 - 11 / 10 * e := by unfold sg Op; ring
  rw [h]; linarith
lemma halo_disk {s : ℝ} (hs : 0 < s) : 0 < disk e 1 s := by
  have a := mul_pos (k1 n) hs; have b := sq_nonneg ((1 : ℝ) ^ 2 - (1 - 1 ^ 2 * e) + 1 * s)
  unfold disk; linarith
lemma halo_fine {t s : ℝ} (t0 : 0 ≤ t) (t1 : t ≤ d ^ 2 / 100) (h1 : d * (d - e) / (1 - d) ≤ s) (h2 : s ≤ 11 / 20) : Fine d e 1 t (Eo e 1 s) := by
  have a := halo_lo n h1; have b := halo_hi n h2; have e1 := e_small n; have d1 := n.d1; have d0 := n.d0; have e0 := n.e0; have ed := n.ed; have k := k1 n; have q := d_1 n
  have Z0 := (div_pos d0 q).trans_le a
  have a' := (div_le_iff₀ q).1 a
  generalize Eo e 1 s = Z at *
  have Zd : d ≤ Z := by nlinarith [mul_pos Z0 d0]
  refine ⟨t0, t1, one_pos, by norm_num, k, ?_, Z0, by linarith, by linarith, by linarith⟩
  have a1 : 1 + 2 * d ≤ (1 + Z) ^ 2 := by nlinarith
  have a2 := mul_le_mul_of_nonneg_left a1 k.le
  nlinarith [mul_nonneg d0.le (sub_nonneg.2 e1)]
/-! ### the gap -/
/-- what is known at the core's edge -/
structure Edge (d e c Z : ℝ) : Prop where
  c0 : 0 < c
  c8 : c ≤ 1 / 8000
  f : Fine d e 2 c Z
  lo : 2998 / 1000 ≤ Z
  hi : Z ≤ 3003 / 1000 + 176 / 10 * e
  s : |sg e 2 Z| ≤ 2 * c
section
variable {c Z : ℝ} (E : Edge d e c Z)
include E
lemma O_bd : 749 / 1000 ≤ Op e Z ∧ Op e Z ≤ 751 / 1000 + 44 / 10 * e := by
  have e0 := n.e0; have h := sub_nonneg.2 (e_small n); have l := E.lo; have u := sub_nonneg.2 E.hi
  have z0 : 0 < 1 + Z := by linarith
  constructor
  · have : 749 / 1000 ≤ Z / (1 + Z) := by rw [le_div_iff₀ z0]; linarith
    have := mul_nonneg e0.le E.f.Z0.le
    unfold Op; linarith
  · have a : Z / (1 + Z) ≤ 751 / 1000 + 1122 / 1000 * e := by
      rw [div_le_iff₀ z0]; nlinarith [mul_nonneg u (by linarith : 0 ≤ 249 / 1000 - 1122 / 1000 * e), mul_nonneg e0.le e0.le]
    have b : e * Z ≤ 3278 / 1000 * e := by nlinarith [mul_nonneg e0.le u, mul_nonneg e0.le h]
    unfold Op; linarith
omit n in
lemma Phi_c : c ^ 2 * Op e Z / c ^ 2 = Op e Z := mul_div_cancel_left₀ _ (pow_ne_zero 2 E.c0.ne')
lemma gap_void : Void d e c (Sz d e 2 c Z) (c ^ 2 * Op e Z) := by
  have o := (O_bd n E).1; have c0 := E.c0; have c8 := E.c8
  refine ⟨c0, mul_pos (pow_pos c0 2) (by linarith), (S_bd n E.f).1, (S_bd n E.f).2, ?_⟩
  rw [Phi_c E, push_law n E.f.Z0.le E.f.law]
  have c2 : c ^ 2 ≤ 1 / 64000000 := by nlinarith
  calc c ^ 2 * Op e Z * Z = c ^ 2 * (Z * Op e Z) := by ring
    _ ≤ 1 / 64000000 * (2706 / 1000) := mul_le_mul c2 (ZO_bd n E.f) (mul_nonneg E.f.Z0.le (Op_pos n E.f.Z0.le)) (by norm_num)
    _ ≤ _ := by norm_num
lemma gap_one : Sz d e 2 c Z ^ 2 + 2 * Sz d e 2 c Z * c * (Z / 2) + 2 * c ^ 2 * st d e (c ^ 2 * Op e Z / c ^ 2) = 1 := by rw [Phi_c E]; exact one_z n E.f
lemma gap_pull {t : ℝ} (ht : c ≤ t) : |t ^ 2 * Xu d e c (Sz d e 2 c Z) (c ^ 2 * Op e Z) t - 2 * (c ^ 2 * Op e Z)| ≤ 2 * t ^ 3 := by
  have a := pull_v n (gap_void n E) (gap_one n E) (by linarith [E.lo]) E.f.X2 (by linarith [E.c8]) (by rw [Phi_c E]; exact Op_le n E.f.Z0.le E.f.Z3) (by rw [Phi_c E, push_law n E.f.Z0.le E.f.law]; exact E.f.Z3) ht
  have b := abs_le.1 E.s; have c2 := pow_pos E.c0 2
  have q : c ^ 2 * (Z / 2) = 2 * (c ^ 2 * Op e Z) + c ^ 2 * sg e 2 Z := by unfold sg; ring
  rw [q] at a
  have b1 := mul_le_mul_of_nonneg_left b.1 c2.le; have b2 := mul_le_mul_of_nonneg_left b.2 c2.le
  rw [abs_le] at a ⊢; constructor <;> linarith [a.1, a.2]
/-- SOMEWHERE IN THE GAP pull and push are equal -/
theorem gap_ex : ∃ t, c < t ∧ t ≤ 5 / 4 * c ∧ Xu d e c (Sz d e 2 c Z) (c ^ 2 * Op e Z) t = push d e (c ^ 2 * Op e Z / t ^ 2) := by
  have V := gap_void n E; have c0 := E.c0; have c8 := E.c8
  obtain ⟨o1, o2⟩ := O_bd n E
  have e0 := n.e0; have e1 := sub_nonneg.2 (e_small n); have d0 := n.d0; have d1 := n.d1
  have le : c ≤ 5 / 4 * c := by linarith
  have cf : ContinuousOn (fun t => push d e (c ^ 2 * Op e Z / t ^ 2) - Xu d e c (Sz d e 2 c Z) (c ^ 2 * Op e Z) t) (Icc c (5 / 4 * c)) := fun t ht => by
    obtain ⟨X', hX⟩ := Xu_D n V ht.1
    have p : ContinuousAt (fun t => push d e (c ^ 2 * Op e Z / t ^ 2)) t := ContinuousAt.comp (g := push d e) (pushc n).continuousAt (Ov_D V ht.1).continuousAt
    exact (p.sub hX.continuousAt).continuousWithinAt
  have s : push d e (c ^ 2 * Op e Z / c ^ 2) - Xu d e c (Sz d e 2 c Z) (c ^ 2 * Op e Z) c = Z / 2 := by
    rw [(at_a V (gap_one n E)).2, Phi_c E, push_law n E.f.Z0.le E.f.law]; ring
  have f : push d e (c ^ 2 * Op e Z / (5 / 4 * c) ^ 2) - Xu d e c (Sz d e 2 c Z) (c ^ 2 * Op e Z) (5 / 4 * c) ≤ 0 := by
    have p := (abs_le.1 (gap_pull n E le)).1
    have y : c ^ 2 * Op e Z / (5 / 4 * c) ^ 2 = 16 / 25 * Op e Z := by rw [div_eq_iff (by positivity)]; ring
    rw [y]
    generalize Xu d e c (Sz d e 2 c Z) (c ^ 2 * Op e Z) (5 / 4 * c) = X at *
    generalize Op e Z = O at *
    have x : 32 / 25 * O - 3 * c ≤ X := by
      refine le_of_mul_le_mul_left ?_ (by positivity : 0 < (5 / 4 * c) ^ 2)
      linarith [pow_pos c0 3]
    obtain ⟨Zs, hz⟩ : ∃ Zs, Zs = 32 / 25 * O - 3 * c := ⟨_, rfl⟩
    have z1 : 958 / 1000 ≤ Zs := by linarith
    have z2 : 0 ≤ 9613 / 10000 + 5632 / 1000 * e - Zs := by linarith
    have z0 : 0 ≤ Zs := by linarith
    have q : 16 / 25 * O ≤ Op e Zs := by
      have h : (Zs + 3 * c) / 2 - e * Zs ≤ Zs / (1 + Zs) := by
        rw [le_div_iff₀ (by linarith)]
        nlinarith [mul_nonneg z0 z2, mul_nonneg e0.le (mul_nonneg z0 (sub_nonneg.2 z1)), mul_nonneg z0 e1, mul_nonneg c0.le (by linarith : 0 ≤ 11 / 10 - Zs)]
      unfold Op; linarith
    have m := push_mono n q
    rw [push_law n z0 (by nlinarith)] at m
    linarith
  obtain ⟨t, ht, h0⟩ := intermediate_value_Icc' le cf ⟨f, by beta_reduce; rw [s]; linarith [E.lo]⟩
  have h0 : push d e (c ^ 2 * Op e Z / t ^ 2) - Xu d e c (Sz d e 2 c Z) (c ^ 2 * Op e Z) t = 0 := h0
  rcases ht.1.eq_or_lt with q | q
  · rw [← q, s] at h0; linarith [E.lo]
  · exact ⟨t, q, ht.2, (sub_eq_zero.1 h0).symm⟩
/-- the push where they meet is about a0 -/
lemma meet {t : ℝ} (h1 : c < t) (h2 : t ≤ 5 / 4 * c) (h : Xu d e c (Sz d e 2 c Z) (c ^ 2 * Op e Z) t = push d e (c ^ 2 * Op e Z / t ^ 2)) :
    19 / 20 ≤ push d e (c ^ 2 * Op e Z / t ^ 2) ∧ push d e (c ^ 2 * Op e Z / t ^ 2) ≤ 107 / 100 ∧ c ^ 2 * Op e Z / t ^ 2 = Op e (push d e (c ^ 2 * Op e Z / t ^ 2)) ∧ |t ^ 2 * push d e (c ^ 2 * Op e Z / t ^ 2) - 2 * (c ^ 2 * Op e Z)| ≤ 2 * t ^ 3 := by
  have p := gap_pull n E h1.le; rw [h] at p
  have t0 := E.c0.trans h1; have c0 := E.c0; have c8 := E.c8; have o1 := (O_bd n E).1
  have t2 := pow_pos t0 2
  have l : 479 / 1000 ≤ c ^ 2 * Op e Z / t ^ 2 := by
    rw [le_div_iff₀ t2]
    have a := pow_le_pow_left₀ t0.le h2 2
    have b := mul_le_mul_of_nonneg_left o1 (pow_pos c0 2).le
    nlinarith [pow_pos c0 2]
  have pt : c ^ 2 * Op e Z = t ^ 2 * (c ^ 2 * Op e Z / t ^ 2) := by field_simp
  have p' := p; nth_rw 2 [pt] at p'
  have w := @push_cases e d n (c ^ 2 * Op e Z / t ^ 2)
  have z := (push_spec n.d0 n.e0 (c ^ 2 * Op e Z / t ^ 2)).2.1
  have nn := push_nn n (c ^ 2 * Op e Z / t ^ 2)
  generalize push d e (c ^ 2 * Op e Z / t ^ 2) = Y at *
  generalize c ^ 2 * Op e Z / t ^ 2 = O at *
  obtain ⟨p1, p2⟩ := abs_le.1 p'
  have a1 : -(2 * t) ≤ Y - 2 * O := le_of_mul_le_mul_left (by linarith) t2
  have a2 : Y - 2 * O ≤ 2 * t := le_of_mul_le_mul_left (by linarith) t2
  have lo : 19 / 20 ≤ Y := by linarith
  have d1 := n.d1; have e1 := e_small n
  rcases w (by linarith) with ⟨-, o⟩ | ⟨q, -⟩
  · refine ⟨lo, ?_, o, p⟩
    by_contra bad; push Not at bad
    have u : Y / (1 + Y) < (Y - 1 / 3200) / 2 - Y / 64 := by rw [div_lt_iff₀ (by linarith)]; nlinarith [sq_nonneg (Y - 107 / 100)]
    have v : e * Y ≤ 1 / 64 * Y := mul_le_mul_of_nonneg_right e1 nn
    unfold Op at o; linarith
  · exfalso; nlinarith
omit E in
/-- THE HALO KEEPS WITHIN ITS BOUNDS, out to where the push would leave the law's stretch -/
lemma halo_in (E : Edge d e c Z) {t2 c3 t x Y : ℝ} (h1 : c < t2) (y1 : Y ≤ 107 / 100) (m : |t2 ^ 2 * Y - 2 * (c ^ 2 * Op e Z)| ≤ 2 * t2 ^ 3) (h3 : d * c3 ≤ 4 / 5 * c) (h4 : c3 ≤ d ^ 2 / 100) (ht : t ∈ Icc t2 c3)
    (hx : |x - (t2 ^ 2 * Y - c ^ 2 * Op e Z)| ≤ 2 * (t ^ 3 - t2 ^ 3)) : x / t ^ 2 ∈ Icc (d * (d - e) / (1 - d)) (11 / 20) := by
  have c0 := E.c0; have t20 := c0.trans h1; have t0 := t20.trans_le ht.1; have o1 := (O_bd n E).1; have d0 := n.d0
  have tq := pow_pos t0 2; have t6 := t_small n (ht.2.trans h4)
  obtain ⟨m1, m2⟩ := abs_le.1 m; obtain ⟨x1, x2⟩ := abs_le.1 hx
  constructor
  · rw [le_div_iff₀ tq]
    have a := mul_le_mul_of_nonneg_right (s_lo n).2 tq.le
    have b : (d * t) ^ 2 ≤ (4 / 5 * c) ^ 2 := pow_le_pow_left₀ (by positivity) ((mul_le_mul_of_nonneg_left ht.2 d0.le).trans h3) 2
    have b1 := mul_le_mul_of_nonneg_left (ht.2.trans h4) tq.le
    have b2 := mul_le_mul_of_nonneg_left o1 (pow_pos c0 2).le
    nlinarith [pow_pos c0 2]
  · rw [div_le_iff₀ tq]
    have a := pow_le_pow_left₀ t20.le ht.1 2
    have b := mul_le_mul_of_nonneg_left t6 tq.le
    have b1 := mul_le_mul_of_nonneg_left y1 (pow_pos t20 2).le
    linarith [pow_pos t20 3]
end
end
end LCC23
