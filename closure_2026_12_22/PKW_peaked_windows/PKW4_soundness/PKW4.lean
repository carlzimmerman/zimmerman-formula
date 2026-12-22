import Mathlib

/-!
# PKW4: logic of the peaked window law, m = 3
Lean certifies that conclusions follow from premises, not the premises. In one window: `e`, `e1`, `e2` are e(u) and its first two derivatives in
ln u, `c` the weight's argument; the second derivatives of W = rho^2 e(u) c^3 in (rho, p) are `A`, `B`, `C` below (checked in `pkw4.py` by a grid).
-/
namespace PKW4

def A (e e1 e2 c : ℝ) : ℝ := (2 * e - 3 * e1 + e2) * c ^ 3
def B (e e1 c : ℝ) : ℝ := 3 * (e1 - e) * c ^ 2
def C (e c : ℝ) : ℝ := 6 * e * c
/-- the convexity test, written with f1 = e1/e and f'' = e2/e - f1^2 -/
noncomputable def Q (e e1 e2 : ℝ) : ℝ := e2 / e - (e1 / e) ^ 2 + (1 - e1 / e) * (1 + e1 / e) / 2

theorem det_eq (e e1 e2 c : ℝ) (he : 0 < e) : A e e1 e2 c * C e c - B e e1 c ^ 2 = 6 * e ^ 2 * c ^ 4 * Q e e1 e2 := by
  have := he.ne'; unfold A B C Q; field_simp; ring

/-- The form is never below e c^3 Q dr^2: the bound used for every background. -/
theorem form_bound (e e1 e2 c x y : ℝ) (he : 0 < e) (hc : 0 < c) :
    e * c ^ 3 * Q e e1 e2 * x ^ 2 ≤ A e e1 e2 c * x ^ 2 + 2 * B e e1 c * x * y + C e c * y ^ 2 := by
  have hC : 0 < C e c := by unfold C; positivity
  have hd := det_eq e e1 e2 c he
  have key : C e c * (A e e1 e2 c * x ^ 2 + 2 * B e e1 c * x * y + C e c * y ^ 2 - e * c ^ 3 * Q e e1 e2 * x ^ 2) = (C e c * y + B e e1 c * x) ^ 2 := by
    have h2 : C e c * (e * c ^ 3 * Q e e1 e2) = 6 * e ^ 2 * c ^ 4 * Q e e1 e2 := by unfold C; ring
    linear_combination x ^ 2 * hd - x ^ 2 * h2
  have : 0 ≤ A e e1 e2 c * x ^ 2 + 2 * B e e1 c * x * y + C e c * y ^ 2 - e * c ^ 3 * Q e e1 e2 * x ^ 2 := by
    by_contra h; push Not at h; nlinarith [sq_nonneg (C e c * y + B e e1 c * x), mul_pos hC (neg_pos.mpr h)]
  linarith

/-- Newton (2 dr^2) plus the extra part, summed over any windows, stays positive if each e Q >= -b with b <= 2 and c <= 1. -/
theorem total_positive {ι : Type*} (s : Finset ι) (e e1 e2 c x y : ι → ℝ) (b : ℝ) (hb : 0 ≤ b) (hb2 : b ≤ 2) (he : ∀ i ∈ s, 0 < e i) (hc : ∀ i ∈ s, 0 < c i)
    (hc1 : ∀ i ∈ s, c i ≤ 1) (hQ : ∀ i ∈ s, -b ≤ e i * Q (e i) (e1 i) (e2 i)) :
    0 ≤ ∑ i ∈ s, (2 * x i ^ 2 + (A (e i) (e1 i) (e2 i) (c i) * x i ^ 2 + 2 * B (e i) (e1 i) (c i) * x i * y i + C (e i) (c i) * y i ^ 2)) := by
  apply Finset.sum_nonneg; intro i hi
  have h := form_bound (e i) (e1 i) (e2 i) (c i) (x i) (y i) (he i hi) (hc i hi)
  have c3 : c i ^ 3 ≤ 1 := pow_le_one₀ (hc i hi).le (hc1 i hi)
  have c0 : 0 < c i ^ 3 := pow_pos (hc i hi) 3
  have h1 : -b ≤ e i * c i ^ 3 * Q (e i) (e1 i) (e2 i) := by nlinarith [mul_le_mul_of_nonneg_left (hQ i hi) c0.le, mul_le_mul_of_nonneg_left c3 hb]
  nlinarith [mul_le_mul_of_nonneg_right h1 (sq_nonneg (x i)), mul_le_mul_of_nonneg_right hb2 (sq_nonneg (x i))]

/-- Where Q < 0 the extra part alone has a negative direction in that window. -/
theorem negative_direction (e e1 e2 c : ℝ) (he : 0 < e) (hc : 0 < c) (hQ : Q e e1 e2 < 0) :
    ∃ x y : ℝ, A e e1 e2 c * x ^ 2 + 2 * B e e1 c * x * y + C e c * y ^ 2 < 0 := by
  have hC : 0 < C e c := by unfold C; positivity
  refine ⟨C e c, -B e e1 c, ?_⟩
  have hd := det_eq e e1 e2 c he
  have : A e e1 e2 c * C e c ^ 2 + 2 * B e e1 c * C e c * -B e e1 c + C e c * (-B e e1 c) ^ 2 = C e c * (6 * e ^ 2 * c ^ 4 * Q e e1 e2) := by rw [← hd]; ring
  rw [this]; exact mul_neg_of_pos_of_neg hC (mul_neg_of_pos_of_neg (by positivity) hQ)

/-- c <= 1 for positive matter: weights `w` of the Gaussians at a point, `q2` their squared distances over s. -/
theorem c_le_one {ι : Type*} (s : Finset ι) (w q2 : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i) (hq : ∀ i ∈ s, 0 ≤ q2 i) (hp : 0 < ∑ i ∈ s, w i) :
    (∑ i ∈ s, w i * (1 - q2 i / 3)) / ∑ i ∈ s, w i ≤ 1 := by
  rw [div_le_one hp]; exact Finset.sum_le_sum fun i hi => by nlinarith [mul_nonneg (hw i hi) (hq i hi)]

/-- An even medium (c = 0) feels nothing at second order. -/
theorem even_medium (e e1 e2 x y : ℝ) : A e e1 e2 0 * x ^ 2 + 2 * B e e1 0 * x * y + C e 0 * y ^ 2 = 0 := by unfold A B C; ring
end PKW4
#print axioms PKW4.form_bound
#print axioms PKW4.total_positive
#print axioms PKW4.negative_direction
#print axioms PKW4.c_le_one
