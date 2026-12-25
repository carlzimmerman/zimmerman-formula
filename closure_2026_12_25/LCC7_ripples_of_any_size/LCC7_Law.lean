import LCC7_Statement
import LCC1_Push
/-! The push's rule on record, read along the ripple. -/
open Set Filter Topology
open scoped RealInnerProductSpace
namespace LCC7
open LCC1

lemma up_norm : ‖up‖ = 1 := by simp [up]
lemma up_coord (i : Fin 3) : up i = if i = 2 then 1 else 0 := by simp [up]
lemma inner_up (P : Space) : ⟪P, up⟫ = P 2 := by simp [PiLp.inner_apply, Fin.sum_univ_three, up_coord]
lemma add_up_coord {b : Space} (hb : b 2 = 0) (x : ℝ) : (b + x • up) 2 = x := by simp [up_coord, hb]

lemma inner_b_up {b : Space} (hb : b 2 = 0) : ⟪b, up⟫ = 0 := by rw [inner_up, hb]

lemma norm_add_up {b : Space} (hb : b 2 = 0) (x : ℝ) : ‖b + x • up‖ = √(‖b‖ ^ 2 + x ^ 2) := by
  rw [eq_comm, Real.sqrt_eq_iff_mul_self_eq (by positivity) (norm_nonneg _), ← sq, norm_add_sq_real, inner_smul_right, inner_b_up hb, norm_smul, up_norm]
  simp

section
variable (c : Par)

lemma four_pos : 0 < 4 * Real.pi * c.G := by have := c.hG; have := Real.pi_pos; positivity

lemma flux_mono {a b : ℝ} (ha : 0 ≤ a) (h : a ≤ b) : flux c.D0 c.eps a ≤ flux c.D0 c.eps b := by
  have := flux_gap (D0 := c.D0) (eps := c.eps) ha h; nlinarith [c.he]

lemma flux_pos {a : ℝ} (ha : 0 ≤ a) : 0 < flux c.D0 c.eps a := by
  unfold flux; have := le_max_left c.D0 (a / (1 + a)); nlinarith [c.he, c.h0, mul_nonneg c.he.le ha]

lemma most_mono {a b : ℝ} (ha : 0 ≤ a) (h : a ≤ b) : most c a ≤ most c b := by
  unfold most
  exact mul_le_mul_of_nonneg_left (flux_mono c (div_nonneg ha c.ha.le) (div_le_div_of_nonneg_right h c.ha.le)) (div_pos c.ha (four_pos c)).le

lemma most_pos {a : ℝ} (ha : 0 ≤ a) : 0 < most c a := mul_pos (div_pos c.ha (four_pos c)) (flux_pos c (div_nonneg ha c.ha.le))

/-- the size of the flux that belongs to a slope -/
lemma norm_flux {P : Space} (h : c.w P ≠ 0) : ‖P‖ = most c ‖c.w P‖ := by
  rw [c.norm_w]
  have hs : 0 < c.slope ‖P‖ := by rw [← c.norm_w]; exact norm_pos_iff.2 h
  have := (c.spec ‖P‖).2.2 (div_pos hs c.ha)
  unfold most
  rw [← this]; unfold Par.k
  have f0 := (four_pos c).ne'; have a0 := c.ha.ne'
  rw [← mul_assoc, div_mul_div_comm, mul_comm (c.a0), div_self (mul_ne_zero f0 a0), one_mul]

/-- flux and slope point the same way -/
lemma along_eq {b P : Space} {x : ℝ} (hb : b 2 = 0) (hx : 0 < x) (h : b + x • up = c.w P) : P 2 = along c b x := by
  have n0 : c.w P ≠ 0 := fun e => by
    have := add_up_coord hb x; rw [h, e] at this; simp at this; linarith
  have r0 : 0 < ‖c.w P‖ := norm_pos_iff.2 n0
  have P0 : 0 < ‖P‖ := norm_pos_iff.2 fun e => n0 (by rw [e, c.w_zero])
  have nn := norm_flux c n0
  have r : √(‖b‖ ^ 2 + x ^ 2) = ‖c.w P‖ := by rw [← norm_add_up hb, h]
  unfold along; rw [r, ← nn]
  have s0 : c.slope ‖P‖ = ‖c.w P‖ := (c.norm_w P).symm
  have e : x = ‖c.w P‖ / ‖P‖ * P 2 := by
    have := add_up_coord hb x
    rw [h] at this; rw [← this, ← s0]; simp [Par.w]
  rw [e]; field_simp

lemma along_form {b : Space} {x : ℝ} (hx : 0 < x) :
    along c b x = c.a0 / (4 * Real.pi * c.G) * (max (c.D0 * (x / √(‖b‖ ^ 2 + x ^ 2))) (x / (c.a0 + √(‖b‖ ^ 2 + x ^ 2))) + c.eps / c.a0 * x) := by
  have r0 : 0 < √(‖b‖ ^ 2 + x ^ 2) := Real.sqrt_pos.2 (by positivity)
  set r := √(‖b‖ ^ 2 + x ^ 2) with hr
  have := c.ha
  unfold along most flux
  rw [← hr]
  have e : max c.D0 (r / c.a0 / (1 + r / c.a0)) * (x / r) = max (c.D0 * (x / r)) (x / (c.a0 + r)) := by
    rw [max_mul_of_nonneg _ _ (by positivity)]
    congr 1; field_simp
  rw [← e]; field_simp

lemma frac_mono {B : ℝ} {x y : ℝ} (hx : 0 < x) (h : x ≤ y) : x / √(B ^ 2 + x ^ 2) ≤ y / √(B ^ 2 + y ^ 2) := by
  have hy := hx.trans_le h
  rw [div_le_div_iff₀ (Real.sqrt_pos.2 (by positivity)) (Real.sqrt_pos.2 (by positivity)), ← Real.sqrt_sq hx.le, ← Real.sqrt_sq hy.le, ← Real.sqrt_mul (by positivity), ← Real.sqrt_mul (by positivity),
    Real.sqrt_sq hx.le, Real.sqrt_sq hy.le]
  refine Real.sqrt_le_sqrt ?_
  have : x ^ 2 ≤ y ^ 2 := pow_le_pow_left₀ hx.le h 2
  nlinarith [mul_le_mul_of_nonneg_right this (sq_nonneg B)]

lemma frac_mono' {B a : ℝ} (ha : 0 < a) {x y : ℝ} (hx : 0 < x) (h : x ≤ y) : x / (a + √(B ^ 2 + x ^ 2)) ≤ y / (a + √(B ^ 2 + y ^ 2)) := by
  have hy := hx.trans_le h
  have rx : 0 < √(B ^ 2 + x ^ 2) := Real.sqrt_pos.2 (by positivity)
  have ry : 0 < √(B ^ 2 + y ^ 2) := Real.sqrt_pos.2 (by positivity)
  have := frac_mono (B := B) hx h
  rw [div_le_div_iff₀ rx ry] at this
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_right h ha.le]

theorem rule_along (b : Space) : Rule (along c b) where
  pos x hx := by
    unfold along
    have : 0 < √(‖b‖ ^ 2 + x ^ 2) := Real.sqrt_pos.2 (by positivity)
    exact mul_pos (div_pos (most_pos c this.le) this) hx
  up x hx y hy h := by
    have hx : 0 < x := hx
    rw [along_form c hx, along_form c hy]
    have k : 0 < c.a0 / (4 * Real.pi * c.G) := div_pos c.ha (four_pos c)
    refine mul_lt_mul_of_pos_left ?_ k
    refine add_lt_add_of_le_of_lt (max_le_max ?_ (frac_mono' c.ha hx h.le)) (mul_lt_mul_of_pos_left h (div_pos c.he c.ha))
    exact mul_le_mul_of_nonneg_left (frac_mono hx h.le) c.h0.le
  lip := by
    intro x hx
    have hx : 0 < x := hx
    have r0 : ‖b‖ ^ 2 + x ^ 2 ≠ 0 := by positivity
    have sq : ContDiffAt ℝ 1 (fun x : ℝ => √(‖b‖ ^ 2 + x ^ 2)) x := ContDiffAt.sqrt (by fun_prop) r0
    have q0 : √(‖b‖ ^ 2 + x ^ 2) ≠ 0 := (Real.sqrt_pos.2 (by positivity)).ne'
    have q1 : c.a0 + √(‖b‖ ^ 2 + x ^ 2) ≠ 0 := by have := c.ha; positivity
    obtain ⟨K1, s1, h1, l1⟩ := (contDiffAt_const.mul (contDiffAt_id.div sq q0) : ContDiffAt ℝ 1 (fun x : ℝ => c.D0 * (x / √(‖b‖ ^ 2 + x ^ 2))) x).exists_lipschitzOnWith
    obtain ⟨K2, s2, h2, l2⟩ := (contDiffAt_id.div (contDiffAt_const.add sq) q1 : ContDiffAt ℝ 1 (fun x : ℝ => x / (c.a0 + √(‖b‖ ^ 2 + x ^ 2))) x).exists_lipschitzOnWith
    refine ⟨Real.toNNReal (c.a0 / (4 * Real.pi * c.G) * (max K1 K2 + c.eps / c.a0)), s1 ∩ s2 ∩ Ioi 0, inter_mem (inter_mem (nhdsWithin_le_nhds h1) (nhdsWithin_le_nhds h2)) self_mem_nhdsWithin, ?_⟩
    have k : 0 < c.a0 / (4 * Real.pi * c.G) := div_pos c.ha (four_pos c)
    have e : 0 < c.eps / c.a0 := div_pos c.he c.ha
    refine LipschitzOnWith.of_dist_le_mul fun u hu v hv => ?_
    rw [Real.coe_toNNReal _ (by positivity), along_form c hu.2, along_form c hv.2, Real.dist_eq, Real.dist_eq, ← mul_sub, abs_mul, abs_of_pos k, mul_assoc (c.a0 / (4 * Real.pi * c.G))]
    refine mul_le_mul_of_nonneg_left ?_ k.le
    have a1 := l1.dist_le_mul u hu.1.1 v hv.1.1
    have a2 := l2.dist_le_mul u hu.1.2 v hv.1.2
    rw [Real.dist_eq, Real.dist_eq] at a1 a2
    have m := abs_max_sub_max_le_max (c.D0 * (u / √(‖b‖ ^ 2 + u ^ 2))) (u / (c.a0 + √(‖b‖ ^ 2 + u ^ 2))) (c.D0 * (v / √(‖b‖ ^ 2 + v ^ 2))) (v / (c.a0 + √(‖b‖ ^ 2 + v ^ 2)))
    have m' := m.trans (max_le (a1.trans (mul_le_mul_of_nonneg_right (le_max_left (K1 : ℝ) K2) (abs_nonneg _))) (a2.trans (mul_le_mul_of_nonneg_right (le_max_right (K1 : ℝ) K2) (abs_nonneg _))))
    calc _ = |(max (c.D0 * (u / √(‖b‖ ^ 2 + u ^ 2))) (u / (c.a0 + √(‖b‖ ^ 2 + u ^ 2))) - max (c.D0 * (v / √(‖b‖ ^ 2 + v ^ 2))) (v / (c.a0 + √(‖b‖ ^ 2 + v ^ 2)))) + c.eps / c.a0 * (u - v)| := by congr 1; ring
      _ ≤ _ := (abs_add_le _ _).trans (by rw [abs_mul, abs_of_pos e, add_mul]; exact add_le_add m' le_rfl)

end
end LCC7
