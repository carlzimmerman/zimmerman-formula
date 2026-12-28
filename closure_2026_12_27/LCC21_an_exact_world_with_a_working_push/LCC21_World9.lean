import LCC21_World7
import LCC21_Allow
/-! THE WORLD, written out: how much rest mass and calm charge lies at each height. -/
set_option linter.unusedSectionVars false
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21.World
open LCC1 LCC3
open Real (sin cos exp)

lemma T1_o (x : ℝ) : |T1 x| ≤ 95 := by
  have f := FF_ge x; have s := sc x
  have B : |BB x| ≤ 3 := ab (BB_nn x) (max_le (by linarith [s.2.2.2]) (by norm_num))
  have r : 7 / 10 ≤ √(FF x) := by rw [Real.le_sqrt' (by norm_num)]; linarith
  have d : 7 / 20 ≤ FF x * √(FF x) := by nlinarith [Real.sqrt_nonneg (FF x)]
  have a : |BB x + 8 * sin x ^ 2| ≤ 11 := by have := abs_le.1 B; rw [abs_le]; constructor <;> nlinarith [sq_nonneg (sin x), s.2.2.1]
  exact (d2 (m2 (m2 s.2.1 B) a) (by norm_num) d).trans (by norm_num)

section
variable {c : Par} {om : ℝ} (h0 : 0 < om) (h1 : om ≤ 1 / 1000)
include h0 h1
lemma w1_o (x : ℝ) : |w1 om x| ≤ 33 * om := w1_bd h0 x
lemma qh_o (x : ℝ) : |qh om x| ≤ 101 / 100 * om := by
  have a := abs_le.1 (m2 (w0_o h0 x) (ph_bd h0 x).1); have b := abs_le.1 (d2 (w0_o h0 x) one_pos (NN_bd h0 x).1)
  unfold qh; rw [abs_le]; constructor <;> nlinarith [a.1, a.2, b.1, b.2]
lemma qh1_o (x : ℝ) : |qh1 om x| ≤ 34 * om := by
  have p := ph_bd h0 x; have n := (NN_bd h0 x).1
  have a := abs_le.1 (m2 (w1_o h0 h1 x) p.1); have b := abs_le.1 (m2 (w0_o h0 x) p.2); have d := abs_le.1 (d2 (w1_o h0 h1 x) one_pos n)
  have e := abs_le.1 (d2 (p2 (w0_o h0 x)) one_pos (show 1 ≤ NN om x ^ 2 by nlinarith))
  unfold qh1; rw [abs_le]; constructor <;> nlinarith [a.1, a.2, b.1, b.2, d.1, d.2, e.1, e.2]
/-- eps r0 times the push, and r0 times the push -/
lemma ej_o (x : ℝ) : |c.eps * r0 c * jj c om x| ≤ 1 / 12 * om ∧ |r0 c * jj c om x| ≤ 1 / 12 * om := by
  have l := ll_bd c h0 h1 x; have n := NN_bd h0 x; obtain ⟨r1, r2, _, _⟩ := r0_bd c
  have g : 9 / 10 ≤ ll c om x * NN om x := by nlinarith [l.1, n.1]
  have a := d2 (m2 (m2 (eta_o (c := c) h0 h1) (w0_o h0 x)) (s_o h0 h1 x)) (by norm_num) g
  have b := d2 (m2 (m2 (ab (sq_nonneg (r0 c)) (by nlinarith : r0 c ^ 2 ≤ 1 / 16)) (w0_o h0 x)) (s_o h0 h1 x)) (by norm_num) g
  constructor
  · rw [show c.eps * r0 c * jj c om x = c.eps * r0 c ^ 2 * w0 om x * (1 + 2 * w1 om x) / (ll c om x * NN om x) by unfold jj R1; ring]; exact a.trans (by linarith)
  · rw [show r0 c * jj c om x = r0 c ^ 2 * w0 om x * (1 + 2 * w1 om x) / (ll c om x * NN om x) by unfold jj R1; ring]; exact b.trans (by linarith)
lemma E12_o (x : ℝ) : |E1 c om x / (2 * EE c om x) + w0 om x / NN om x| ≤ 1 / 5 := by
  have a := abs_le.1 (d2 (E1_bd (c := c) h0 h1 x) (by norm_num : (0 : ℝ) < 9 / 5) (show 9 / 5 ≤ 2 * EE c om x by linarith [(EE_bd c h0 h1 x).1]))
  have b := abs_le.1 (d2 (w0_o h0 x) one_pos (NN_bd h0 x).1)
  rw [abs_le]; constructor <;> linarith [a.1, a.2, b.1, b.2]
lemma J1_o (x : ℝ) : |r0 c * J1 c om x| ≤ 16 * om := by
  have l := ll_bd c h0 h1 x; have n := NN_bd h0 x; obtain ⟨r1, r2, _, _⟩ := r0_bd c
  have g : 9 / 10 ≤ ll c om x * NN om x := by nlinarith [l.1, n.1]
  have rr : r0 c ^ 2 ≤ 1 / 16 := by nlinarith
  have rm := mul_le_mul_of_nonneg_right rr h0.le
  have rd : |r0 c * dl c om| ≤ om / 8 := ab (mul_nonneg r1.le (dl_pos h0).le) (by unfold dl; linarith)
  have ej := (ej_o (c := c) h0 h1 x).1
  have k : |r0 c * kf c om x| ≤ om := by
    have a := abs_le.1 (m2 rd (TT_le x)); have b := abs_le.1 ej
    rw [show r0 c * kf c om x = r0 c * dl c om * TT x + c.eps * r0 c * jj c om x by unfold kf; ring, abs_le]; constructor <;> linarith [a.1, a.2, b.1, b.2]
  have e : r0 c * J1 c om x = 2 * bb om x ^ 2 * qh om x * (r0 c * kf c om x) + bb om x ^ 2 * (r0 c * dl c om * T1 x + (c.eps * r0 c ^ 2 * (w1 om x * (1 + 2 * w1 om x) + 2 * w0 om x * w2 om x) / (ll c om x * NN om x) - c.eps * r0 c * jj c om x * (E1 c om x / (2 * EE c om x) + w0 om x / NN om x))) := by
    unfold J1 j1; ring
  have a1 := abs_le.1 (m2 (m2 (m2 (ab (by norm_num) le_rfl : |(2 : ℝ)| ≤ 2) (b_o h0 h1 x)) (qh_o h0 h1 x)) k)
  have b1 := abs_le.1 (m2 (w1_o h0 h1 x) (s_o h0 h1 x)); have b2 := abs_le.1 (m2 (m2 (ab (by norm_num) le_rfl : |(2 : ℝ)| ≤ 2) (w0_o h0 x)) (w2_o h0 x))
  have o2 : om * om ≤ om / 1000 := by nlinarith
  have b3 : |w1 om x * (1 + 2 * w1 om x) + 2 * w0 om x * w2 om x| ≤ 38 * om := by rw [abs_le]; constructor <;> linarith [b1.1, b1.2, b2.1, b2.2]
  have b4 := abs_le.1 (d2 (m2 (eta_o (c := c) h0 h1) b3) (by norm_num) g)
  have b5 := abs_le.1 (m2 ej (E12_o (c := c) h0 h1 x)); have b6 := abs_le.1 (m2 rd (T1_o x))
  have b7 : |r0 c * dl c om * T1 x + (c.eps * r0 c ^ 2 * (w1 om x * (1 + 2 * w1 om x) + 2 * w0 om x * w2 om x) / (ll c om x * NN om x) - c.eps * r0 c * jj c om x * (E1 c om x / (2 * EE c om x) + w0 om x / NN om x))| ≤ 159 / 10 * om := by
    rw [abs_le]; constructor <;> linarith [b4.1, b4.2, b5.1, b5.2, b6.1, b6.2]
  have b8 := abs_le.1 (m2 (b_o h0 h1 x) b7)
  rw [e, abs_le]; constructor <;> linarith [a1.1, a1.2, b8.1, b8.2]
lemma rh_ge (x : ℝ) : 9 / 10 ≤ rh c om x := by
  have E := EE_bd c h0 h1 x
  have a := abs_le.1 (d2 (qh1_o h0 h1 x) (by norm_num) E.1)
  have b := abs_le.1 (d2 (m2 (qh_o h0 h1 x) (E1_bd (c := c) h0 h1 x)) (by norm_num : (0 : ℝ) < 81 / 50) (show 81 / 50 ≤ 2 * EE c om x ^ 2 by nlinarith [E.1]))
  have d := abs_le.1 (d2 (m2 (ab (by norm_num) le_rfl : |(3 : ℝ)| ≤ 3) (p2 (qh_o h0 h1 x))) (by norm_num) E.1)
  have o2 : om * om ≤ om / 1000 := by nlinarith
  have e : c.eps * jj c om x ^ 2 ≤ om := by
    have := ej_o (c := c) h0 h1 x; have j := jj_bd (c := c) h0 h1 x; obtain ⟨r1, r2, _, _⟩ := r0_bd c
    have h : c.eps * jj c om x ^ 2 = c.eps * |jj c om x| * |jj c om x| := by rw [mul_assoc, ← sq, sq_abs]
    have h' : c.eps * |jj c om x| * |jj c om x| ≤ c.eps * |jj c om x| * (3 / 5 * (2 * r0 c * om)) := mul_le_mul_of_nonneg_left j (mul_nonneg c.he.le (abs_nonneg _))
    have h'' : c.eps * r0 c * |jj c om x| ≤ 1 / 12 * om := by have := this.1; rwa [abs_mul, abs_of_pos (mul_pos c.he r1)] at this
    rw [h]; nlinarith
  unfold rh; nlinarith [a.1, a.2, b.1, b.2, d.1, d.2]

/-! ### the masses -/
lemma lb_bd (x : ℝ) : 89 / 100 ≤ ll c om x * bb om x ^ 2 ∧ ll c om x * bb om x ^ 2 ≤ 1003 / 1000 := by
  have l := ll_bd c h0 h1 x; have b := bb_bd h0 h1 x; have b0 := bb_pos h0 x
  have b2 : 998 / 1000 ≤ bb om x ^ 2 ∧ bb om x ^ 2 ≤ 1003 / 1000 := by constructor <;> nlinarith [b.1, b.2]
  constructor <;> nlinarith [l.1, l.2, b2.1, b2.2]
lemma lNp (x : ℝ) : 0 ≤ ll c om x * NN om x * py c om x ∧ ll c om x * NN om x * py c om x ≤ 14 * om ^ 2 := by
  have l := ll_bd c h0 h1 x; have n := NN_bd h0 x; have p := py_nn (c := c) h0 h1 x
  have a : ll c om x * NN om x ≤ 1001 / 1000 := by nlinarith [l.1, l.2, n.1, n.2]
  have a0 : 0 < ll c om x * NN om x := mul_pos (ll_pos c h0 h1 x) (NN_pos h0 x)
  exact ⟨mul_nonneg a0.le p.1, by nlinarith [mul_le_mul a p.2.1 p.1 (by norm_num : (0 : ℝ) ≤ 1001 / 1000), sq_nonneg om]⟩
lemma M0_ge (x : ℝ) : UU c om * (7 / 10) ≤ M0 c om x := by
  have a := lb_bd (c := c) h0 h1 x; have b := rh_ge (c := c) h0 h1 x; have d := lNp (c := c) h0 h1 x; have n := NN_bd h0 x
  refine mul_le_mul_of_nonneg_left ?_ (UU_pos h0).le
  have e : 8 * ll c om x * NN om x ^ 2 * py c om x = 8 * NN om x * (ll c om x * NN om x * py c om x) := by ring
  have f : 8 * NN om x * (ll c om x * NN om x * py c om x) ≤ 9 * (14 * om ^ 2) := mul_le_mul (by linarith [n.2]) d.2 d.1 (by norm_num)
  have g : 89 / 100 * (9 / 10) ≤ ll c om x * bb om x ^ 2 * rh c om x := mul_le_mul a.1 b (by norm_num) (by linarith [a.1])
  rw [e]; nlinarith
lemma ms_bd (x : ℝ) : 0 ≤ ms c om x ∧ ms c om x ≤ UU c om * (40 * om ^ 2 / r0 c) := by
  have U := UU_pos (c := c) h0; have r := (r0_bd c).1; have s := s1_bd h0 h1 x; have d := lNp (c := c) h0 h1 x; have n := NN_bd h0 x; have N0 := NN_pos h0 x
  have p := abs_le.1 (ph_bd h0 x).1; have b := (abs_le.1 (b_o h0 h1 x)).2
  have i0 : 0 ≤ 1 / NN om x - ph om x := by have : 9 / 10 ≤ 1 / NN om x := by rw [le_div_iff₀ N0]; linarith [n.2]
                                            linarith [p.2]
  have i1 : 1 / NN om x - ph om x ≤ 101 / 100 := by have : 1 / NN om x ≤ 1 := by rw [div_le_one N0]; exact n.1
                                                    linarith [p.1]
  have k0 : 0 ≤ NN om x + bb om x ^ 2 * (1 / NN om x - ph om x) / 4 := by positivity
  have k1 : NN om x + bb om x ^ 2 * (1 / NN om x - ph om x) / 4 ≤ 13 / 10 := by have := mul_le_mul b i1 i0 (by norm_num); linarith [n.2]
  have e : ms c om x = UU c om * (2 * (ll c om x * NN om x * py c om x) * (NN om x + bb om x ^ 2 * (1 / NN om x - ph om x) / 4) / (1 + 2 * w1 om x) / r0 c) := by unfold ms; field_simp
  have s0 : 0 < 1 + 2 * w1 om x := by linarith [s.1]
  rw [e]; refine ⟨mul_nonneg U.le (div_nonneg (div_nonneg (mul_nonneg (by linarith [d.1]) k0) s0.le) r.le), mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right ?_ r.le) U.le⟩
  rw [div_le_iff₀ s0]
  have := mul_le_mul (show 2 * (ll c om x * NN om x * py c om x) ≤ 28 * om ^ 2 by linarith [d.2]) k1 k0 (by positivity)
  nlinarith [sq_nonneg om, s.1]
lemma m0_ge (x : ℝ) : UU c om * (7 / 10 / r0 c) ≤ m0 c om x := by
  have U := UU_pos (c := c) h0; have r := (r0_bd c).1; have a := lb_bd (c := c) h0 h1 x; have b := (abs_le.1 (J1_o (c := c) h0 h1 x)).1; have d := (ms_bd (c := c) h0 h1 x).2
  have e : UU c om * (ll c om x * bb om x ^ 2 / r0 c + 2 * J1 c om x) = UU c om * ((ll c om x * bb om x ^ 2 + 2 * (r0 c * J1 c om x)) / r0 c) := by field_simp
  have f : UU c om * (7 / 10 / r0 c) + 4 * (UU c om * (40 * om ^ 2 / r0 c)) ≤ UU c om * ((ll c om x * bb om x ^ 2 + 2 * (r0 c * J1 c om x)) / r0 c) := by
    rw [show UU c om * (7 / 10 / r0 c) + 4 * (UU c om * (40 * om ^ 2 / r0 c)) = UU c om * ((7 / 10 + 160 * om ^ 2) / r0 c) by ring]
    exact mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right (by nlinarith [a.1]) r.le) U.le
  unfold m0; rw [e]; linarith
lemma Ms_bd (x : ℝ) : 0 ≤ Ms c om x ∧ Ms c om x ≤ UU c om * (30 * om ^ 2) ∧ (0 < qq x → 0 < Ms c om x) ∧ (qq x = 0 → Ms c om x = 0 ∧ ms c om x = 0) := by
  have U := UU_pos (c := c) h0; have d := lNp (c := c) h0 h1 x; have n := NN_bd h0 x; have N0 := NN_pos h0 x; have l := ll_pos c h0 h1 x; have p := py_nn (c := c) h0 h1 x
  have s : √(NN om x ^ 2 - bb om x ^ 2 / 4) ≤ NN om x := by rw [Real.sqrt_le_left N0.le]; nlinarith [sq_nonneg (bb om x)]
  have s0 := Real.sqrt_pos.2 (root_pos h0 h1 x)
  have e : Ms c om x = UU c om * (2 * (ll c om x * NN om x * py c om x) * √(NN om x ^ 2 - bb om x ^ 2 / 4)) := by unfold Ms; ring
  refine ⟨?_, ?_, fun h => ?_, fun h => ?_⟩
  · rw [e]; exact mul_nonneg U.le (mul_nonneg (by linarith [d.1]) s0.le)
  · rw [e]; refine mul_le_mul_of_nonneg_left ?_ U.le
    have := mul_le_mul (show 2 * (ll c om x * NN om x * py c om x) ≤ 28 * om ^ 2 by linarith [d.2]) (s.trans (by linarith [n.2] : NN om x ≤ 1001 / 1000)) s0.le (by positivity)
    nlinarith [sq_nonneg om]
  · have := p.2.2.1 h; unfold Ms; positivity
  · have := p.2.2.2 h; unfold Ms ms; rw [this]; constructor <;> ring
end
end LCC21.World
