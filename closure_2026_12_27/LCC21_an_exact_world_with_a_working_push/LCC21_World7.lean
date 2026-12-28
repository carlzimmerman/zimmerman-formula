import LCC21_World6
/-! THE WORLD, written out: the matter in it. Its rest mass and calm charge are above zero where they should be, and the streams are thin. -/
set_option linter.unusedSectionVars false
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21.World
open LCC1 LCC3
open Real (sin cos exp)

lemma m2 {a b A B : ℝ} (ha : |a| ≤ A) (hb : |b| ≤ B) : |a * b| ≤ A * B := by rw [abs_mul]; exact mul_le_mul ha hb (abs_nonneg _) ((abs_nonneg _).trans ha)
lemma d2 {a b A B : ℝ} (ha : |a| ≤ A) (h : 0 < B) (hb : B ≤ b) : |a / b| ≤ A / B := by rw [abs_div, abs_of_pos (h.trans_le hb)]; exact div_le_div₀ ((abs_nonneg _).trans ha) ha h hb
lemma p2 {a A : ℝ} (ha : |a| ≤ A) : |a ^ 2| ≤ A ^ 2 := by rw [abs_pow]; exact pow_le_pow_left₀ (abs_nonneg _) ha 2
lemma ab {a A : ℝ} (h : 0 ≤ a) (h' : a ≤ A) : |a| ≤ A := by rwa [abs_of_nonneg h]
/-- the polynomial behind the sign of the streams' rest mass -/
lemma poly {t A : ℝ} (h0 : 0 ≤ t) (h1 : t ≤ 1 / 4) (hA : 91 / 50 ≤ A) : 2 / 5 ≤ t * (1 - 4 * t) + 32 * t * (1 - t) - (1 - t) * (1 - 4 * t) + (1 - t) * (1 - 4 * t) ^ 5 * A - 41 / 100 * (1 - 4 * t) := by
  have b : 1 - 20 * t ≤ (1 - 4 * t) ^ 5 := by have := one_add_mul_le_pow (a := -4 * t) (by linarith) 5; push_cast at this; rw [show 1 - 4 * t = 1 + -4 * t by ring]; linarith
  have q : 0 ≤ (1 - 4 * t) ^ 5 := pow_nonneg (by linarith) 5
  have a : (1 - t) * (1 - 4 * t) ^ 5 * (91 / 50) ≤ (1 - t) * (1 - 4 * t) ^ 5 * A := mul_le_mul_of_nonneg_left hA (mul_nonneg (by linarith) q)
  have d : (1 - t) * (1 - 20 * t) ≤ (1 - t) * (1 - 4 * t) ^ 5 := mul_le_mul_of_nonneg_left b (by linarith)
  nlinarith [mul_nonneg h0 (sub_nonneg.2 h1)]

section
variable {c : Par} {om : ℝ} (h0 : 0 < om) (h1 : om ≤ 1 / 1000)
include h0
lemma w0_o (x : ℝ) : |w0 om x| ≤ om := (w0_bd h0 x).trans (by nlinarith [(qp x 4).1, (qp x 4).2])
lemma w2_o (x : ℝ) : |w2 om x| ≤ 897 * om := (w2_bd h0 x).trans (by nlinarith [(qp x 2).1, (qp x 2).2])
include h1
lemma N_o (x : ℝ) : |NN om x| ≤ 1001 / 1000 := by have := NN_bd h0 x; exact ab (NN_pos h0 x).le (by linarith [this.2])
lemma s_o (x : ℝ) : |1 + 2 * w1 om x| ≤ 533 / 500 := by have := s1_bd h0 h1 x; exact ab (by linarith [this.1]) this.2
lemma eta_o : |c.eps * r0 c ^ 2| ≤ 1 / 16 := ab (r0_bd c).2.2.1.le (r0_bd c).2.2.2
lemma b_o (x : ℝ) : |bb om x ^ 2| ≤ 1003 / 1000 := by have a := bb_bd h0 h1 x; have b := bb_pos h0 x; exact ab (sq_nonneg _) (by nlinarith [a.2])
lemma E1_bd (x : ℝ) : |E1 c om x| ≤ 242 * om := by
  have n := NN_bd h0 x; have p := ph_bd h0 x; have w := w0_o h0 x; have No := N_o h0 h1 x
  have E : |EE c om x| ≤ 1 := ab (EE_pos c h0 h1 x).le (EE_bd c h0 h1 x).2
  have a1 := abs_le.1 (m2 (m2 (m2 (ab (by norm_num) le_rfl : |(4 : ℝ)| ≤ 4) (eta_o (c := c) h0 h1)) (s_o h0 h1 x)) (w2_o h0 x))
  have a2 := abs_le.1 (m2 (m2 (m2 (ab (by norm_num) le_rfl : |(2 : ℝ)| ≤ 2) No) w) (p2 p.1))
  have a3 := abs_le.1 (m2 (m2 (m2 (ab (by norm_num) le_rfl : |(2 : ℝ)| ≤ 2) (p2 No)) p.1) p.2)
  have a4 := abs_le.1 (m2 E w)
  have o2 : om * om ≤ om / 1000 := by nlinarith
  have o3 : om * om ^ 2 ≤ om / 1000 := by nlinarith [mul_pos h0 h0]
  have u : 242 * om ≤ 242 * om * NN om x := le_mul_of_one_le_right (by linarith) n.1
  unfold E1; rw [abs_div, abs_of_pos (NN_pos h0 x), div_le_iff₀ (NN_pos h0 x), abs_le]
  constructor <;> linarith [a1.1, a1.2, a2.1, a2.2, a3.1, a3.2, a4.1, a4.2]

lemma rem_bd (x : ℝ) : |w0 om x * (w0 om x * ph om x / NN om x - w0 om x * ph om x ^ 2 + ph om x * E1 c om x / (2 * EE c om x))| ≤ om ^ 2 * qq x ^ 3 * (273 / 2000 * qq x) := by
  have p := ph_bd h0 x; have w := w0_o h0 x
  have a := abs_le.1 (d2 (m2 w p.1) one_pos (NN_bd h0 x).1)
  have b := abs_le.1 (m2 w (p2 p.1))
  have d := abs_le.1 (d2 (m2 p.1 (E1_bd (c := c) h0 h1 x)) (by norm_num : (0 : ℝ) < 9 / 5) (show 9 / 5 ≤ 2 * EE c om x by linarith [(EE_bd c h0 h1 x).1]))
  have o2 : om * om ≤ om / 1000 := by nlinarith
  have o3 : om * om ^ 2 ≤ om / 1000 := by nlinarith [mul_pos h0 h0]
  have o4 : om * (242 * om) / (9 / 5) ≤ om * (269 / 2000) := by nlinarith
  have i : |w0 om x * ph om x / NN om x - w0 om x * ph om x ^ 2 + ph om x * E1 c om x / (2 * EE c om x)| ≤ om * (273 / 2000) := by
    rw [abs_le]; constructor <;> linarith [a.1, a.2, b.1, b.2, d.1, d.2]
  exact (m2 (w0_bd h0 x) i).trans (le_of_eq (by ring))
lemma push_bd (x : ℝ) : 0 ≤ EE c om x * (TT x * jj c om x) ∧ EE c om x * (TT x * jj c om x) ≤ 1 / 4 * (om * qq x ^ 4) * (533 / 500) := by
  have l0 := ll_pos c h0 h1 x; have N0 := NN_pos h0 x; obtain ⟨r1, r2, _, _⟩ := r0_bd c
  have T : TT x * jj c om x = |jj c om x| := by
    rcases lay (c := c) h0 h1 x with ⟨_, j⟩ | ⟨_, T, j⟩
    · rw [j]; simp
    · nth_rewrite 1 [j]; rw [← mul_assoc, ← sq, T, one_mul]
  have R : EE c om x * (TT x * jj c om x) = ll c om x * (|R1 c om x| / NN om x) := by
    rw [T, ← ll_sq c h0 h1 x]; unfold jj; rw [abs_div, abs_of_pos (mul_pos l0 N0)]; field_simp
  have Rb : |R1 c om x| ≤ 1 / 4 * (om * qq x ^ 4) * (533 / 500) := by unfold R1; exact m2 (m2 (ab r1.le r2.le) (w0_bd h0 x)) (s_o h0 h1 x)
  have a : |R1 c om x| / NN om x ≤ |R1 c om x| := div_le_self (abs_nonneg _) (NN_bd h0 x).1
  have a0 : 0 ≤ |R1 c om x| / NN om x := by positivity
  rw [R]; exact ⟨mul_nonneg l0.le a0, (mul_le_of_le_one_left a0 (ll_bd c h0 h1 x).2).trans (a.trans Rb)⟩
variable (c om) in
noncomputable def Aa (x : ℝ) : ℝ := (2 - 2 * (c.eps * r0 c ^ 2) * (1 + 2 * w1 om x) ^ 2 - NN om x ^ 2 * ph om x ^ 2) / NN om x ^ 2
lemma Aa_bd (x : ℝ) : 91 / 50 ≤ Aa c om x ∧ Aa c om x ≤ 2 := by
  have n := NN_bd h0 x; have N0 := NN_pos h0 x; have NE := NE_bd c h0 h1 x
  have nA : 2 - 2 * (c.eps * r0 c ^ 2) * (1 + 2 * w1 om x) ^ 2 - NN om x ^ 2 * ph om x ^ 2 = 2 * (NN om x * EE c om x) + NN om x ^ 2 * ph om x ^ 2 := by rw [NE.2.2]; ring
  have t0 : 0 ≤ NN om x ^ 2 * ph om x ^ 2 := by positivity
  have t1 : 0 ≤ c.eps * r0 c ^ 2 * (1 + 2 * w1 om x) ^ 2 := mul_nonneg (r0_bd c).2.2.1.le (sq_nonneg _)
  have N2 : 1 ≤ NN om x ^ 2 ∧ NN om x ^ 2 ≤ 1001 / 1000 := by constructor <;> nlinarith [n.1, n.2]
  unfold Aa; constructor
  · rw [le_div_iff₀ (by positivity), nA]; linarith [NE.1, N2.2]
  · rw [div_le_iff₀ (by positivity)]; linarith [N2.1]
lemma py_id (x : ℝ) : EE c om x * py c om x = om ^ 2 * qq x ^ 3 * (cos x ^ 2 * qq x + 32 * cos x ^ 2 * sin x ^ 2 - sin x ^ 2 * qq x + sin x ^ 2 * qq x ^ 5 * Aa c om x)
    - w0 om x * (w0 om x * ph om x / NN om x - w0 om x * ph om x ^ 2 + ph om x * E1 c om x / (2 * EE c om x)) - 2 * dl c om * (EE c om x * (TT x * jj c om x)) := by
  have E0 := EE_pos c h0 h1 x; have N0 := NN_pos h0 x; have jl' := jl (c := c) h0 h1 x
  have e : EE c om x * py c om x = _ := mul_div_cancel₀ _ E0.ne'
  have Ej : EE c om x * jj c om x ^ 2 = (R1 c om x / NN om x) ^ 2 := by rw [← jl', ← ll_sq c h0 h1 x]; ring
  have hA : w0 om x ^ 2 * Aa c om x = w0 om x ^ 2 / NN om x ^ 2 + EE c om x * (w0 om x ^ 2 / NN om x) - c.eps * (EE c om x * jj c om x ^ 2) := by
    rw [Ej]; unfold Aa EE R1; field_simp; ring
  have ws : w0 om x ^ 2 = om ^ 2 * qq x ^ 3 * (sin x ^ 2 * qq x ^ 5) := by unfold w0; ring
  have f1 : w1 om x * ph om x + w0 om x * ph1 om x = om ^ 2 * qq x ^ 3 * (cos x ^ 2 * qq x + 32 * cos x ^ 2 * sin x ^ 2 - sin x ^ 2 * qq x) := by unfold w1 w0 ph ph1; ring
  rw [e]; unfold qh; linear_combination f1 - hA + Aa c om x * ws
omit h0 h1 in
/-- the same between plain numbers -/
lemma signs {t q o A K R : ℝ} (t0 : 0 ≤ t) (q0 : 0 ≤ q) (hq : q = 1 - 4 * t) (o0 : 0 ≤ o) (A1 : 91 / 50 ≤ A) (A2 : A ≤ 2) (K0 : 0 ≤ K) (K1 : K ≤ o * (533 / 2000 * q)) (R0 : |R| ≤ o * (273 / 2000 * q)) :
    2 / 5 * o ≤ o * (t * q + 32 * t * (1 - t) - (1 - t) * q + (1 - t) * q ^ 5 * A) - R - K ∧ o * (t * q + 32 * t * (1 - t) - (1 - t) * q + (1 - t) * q ^ 5 * A) - R - K ≤ 11 * o := by
  have r := abs_le.1 R0
  have t1 : t ≤ 1 / 4 := by linarith
  have q1 : q ≤ 1 := by linarith
  constructor
  · have P := mul_le_mul_of_nonneg_left (poly t0 t1 A1) o0
    rw [← hq] at P; nlinarith [mul_nonneg o0 q0]
  · have q5 : 0 ≤ q ^ 5 ∧ q ^ 5 ≤ 1 := ⟨pow_nonneg q0 5, pow_le_one₀ q0 q1⟩
    have a : (1 - t) * q ^ 5 * A ≤ 2 := by
      have a1 : (1 - t) * q ^ 5 ≤ 1 := mul_le_one₀ (by linarith) q5.1 q5.2
      have a2 : 0 ≤ (1 - t) * q ^ 5 := mul_nonneg (by linarith) q5.1
      nlinarith
    have b : t * q ≤ 1 / 4 := by nlinarith
    have d : 32 * t * (1 - t) ≤ 8 := by nlinarith
    have f : 0 ≤ (1 - t) * q := mul_nonneg (by linarith) q0
    have P := mul_le_mul_of_nonneg_left (show t * q + 32 * t * (1 - t) - (1 - t) * q + (1 - t) * q ^ 5 * A + 273 / 2000 * q ≤ 11 by linarith) o0
    nlinarith
/-- the streams' rest mass, up to a factor, lies between two multiples of om^2 q^3 -/
lemma py_bd (x : ℝ) : 2 / 5 * (om ^ 2 * qq x ^ 3) ≤ EE c om x * py c om x ∧ EE c om x * py c om x ≤ 11 * (om ^ 2 * qq x ^ 3) := by
  have k := push_bd (c := c) h0 h1 x; have A := Aa_bd (c := c) h0 h1 x; have q0 := qq_nn x
  have dd : 0 < dl c om ∧ 2 * dl c om ≤ om := ⟨dl_pos h0, by obtain ⟨r1, r2, _, _⟩ := r0_bd c; unfold dl; nlinarith⟩
  have o : 0 ≤ om ^ 2 * qq x ^ 3 := by positivity
  have K1 : 2 * dl c om * (EE c om x * (TT x * jj c om x)) ≤ om ^ 2 * qq x ^ 3 * (533 / 2000 * qq x) := (mul_le_mul dd.2 k.2 k.1 h0.le).trans (le_of_eq (by ring))
  rw [py_id h0 h1 x]
  rcases q0.eq_or_lt with q | q
  · have R := rem_bd (c := c) h0 h1 x
    have K0 := mul_nonneg (by linarith [dd.1] : 0 ≤ 2 * dl c om) k.1
    rw [← q] at K1 R ⊢
    norm_num at K1 R ⊢
    have : 2 * dl c om * (EE c om x * (TT x * jj c om x)) = 0 := le_antisymm K1 K0
    rw [this]
    have z : w0 om x = 0 := by unfold w0; rw [← q]; ring
    rw [z]; norm_num
  · have hq : qq x = 1 - 4 * cos x ^ 2 := by unfold qq at q ⊢; exact max_eq_left (by rcases lt_max_iff.1 q with h | h; exact h.le; exact absurd h (lt_irrefl _))
    have s2 : sin x ^ 2 = 1 - cos x ^ 2 := by linarith [Real.sin_sq_add_cos_sq x]
    rw [s2]
    exact signs (sq_nonneg _) q.le hq o A.1 A.2 (mul_nonneg (by linarith [dd.1]) k.1) K1 (rem_bd h0 h1 x)
lemma py_nn (x : ℝ) : 0 ≤ py c om x ∧ py c om x ≤ 13 * om ^ 2 ∧ (0 < qq x → 0 < py c om x) ∧ (qq x = 0 → py c om x = 0) := by
  have E := EE_bd c h0 h1 x; have E0 := EE_pos c h0 h1 x; obtain ⟨a, b⟩ := py_bd (c := c) h0 h1 x; have q := qp x 3
  have a0 : 0 ≤ om ^ 2 * qq x ^ 3 := by have := q.1; positivity
  have p : 0 ≤ py c om x := by by_contra h; have := mul_neg_of_pos_of_neg E0 (not_le.1 h); linarith
  refine ⟨p, ?_, fun h => ?_, fun h => ?_⟩
  · have : om ^ 2 * qq x ^ 3 ≤ om ^ 2 := mul_le_of_le_one_right (by positivity) q.2
    nlinarith [sq_nonneg om]
  · have : 0 < om ^ 2 * qq x ^ 3 := by positivity
    rcases p.eq_or_lt with h' | h'
    · rw [← h', mul_zero] at a; linarith
    · exact h'
  · rw [h] at b; norm_num at b
    exact le_antisymm (by by_contra h'; have := mul_pos E0 (not_le.1 h'); linarith) p
end
end LCC21.World
