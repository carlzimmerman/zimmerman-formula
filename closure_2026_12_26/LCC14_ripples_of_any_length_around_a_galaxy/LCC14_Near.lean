import LCC14_Point
import LCC14_Keep
/-! The store, and two of the laws, place by place, as sums of squares and small terms. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix)
set_option linter.unusedSectionVars false
variable {k : ℕ}

section
variable (c : Par) (K : Fin k → Kind) (S : Rest) (x : Space) (h : Space → ℝ) (lam : ℝ) (j : Jt k)
/-! squares -/
noncomputable def mT : ℝ := ∑ i, ∑ l, jtw j i l * jtw j i l
noncomputable def mS : ℝ := ∑ m, ∑ i, ∑ l, Jds j m i l * Jds j m i l
noncomputable def ms : ℝ := h x ^ 2 * ∑ i, ∑ l, Js j i l * Js j i l
noncomputable def md : ℝ := h x ^ 2 * (Jd j * Jd j)
noncomputable def ma : ℝ := h x ^ 2 * (Ja j * Ja j)
noncomputable def mD : ℝ := ∑ i, Jdd j i * Jdd j i
noncomputable def mA : ℝ := ∑ i, Jda j i * Jda j i
noncomputable def mZ : ℝ := kpi c * (rise c S x * (pz S x j * pz S x j))
noncomputable def mY : ℝ := kpi c * (c.slope (load S x) / load S x * ∑ i, py S x j i * py S x j i)
noncomputable def mg : ℝ := kpi c * ∑ g, (K g).M x * ∑ i, jga j g i * jga j g i
noncomputable def mX : ℝ := kpi c * ∑ g, (K g).M x * (lam ^ 2 * ∑ i, Jx j g i * Jx j g i)
/-- the slopes of n f, the shape and its slopes, and the slopes against each other: together a slope of one arrow -/
noncomputable def dF : ℝ := ∑ i, (sl S.n x i * S.f x + S.n x * sl S.f x i) * ∑ m, ∑ l, Js j m l * Jds j m i l + S.n x * S.f x * ∑ m, ∑ i, ∑ l, Jds j m i l * Jds j i m l
/-- the store, with what sums to nothing added -/
noncomputable def rest : ℝ := kpi c * (stock c K S x j + La c K S x j (Ja j) (Jda j) + (∑ i, Jp j i * Jdu j i - ∑ g, (K g).m x * (K g).f * ∑ i, Jx j g i * Jdu j i)) + 1 / 2 * dF S x j

/-- what is asked of the galaxy at x -/
abbrev Wx : Prop := Wk (S.n x) (S.f x) (h x) lam (kpi c) (c.W (load S x)) (c.slope (load S x)) (load S x) (rise c S x) (sl S.n x) (sl S.f x) (fun i => dir (S.P x) i) fun g => (K g).M x
variable {c K S x h lam j} (H : Wx c K S x h lam)
include H
lemma xp {p : ℝ} (hp : p ≠ 0) (u v : ℝ) : p * (u / p * v) = u * v := by field_simp
omit H in
lemma fac {A q b C : ℝ} (h0 : 0 ≤ A) (h1 : A ≤ C) (h2 : |q| ≤ b) : |A * q| ≤ C * b := by rw [abs_mul, abs_of_nonneg h0]; exact mul_le_mul h1 h2 (abs_nonneg _) (h0.trans h1)
omit H in
lemma com8 {a b e g s d r : ℝ} (h1 : |a| ≤ 10011 / 10000 * (201 / 10 ^ 8 * (d + r))) (h2 : |b| ≤ 201 / 10 ^ 8 * (r + r)) (h3 : 0 ≤ e ∧ e ≤ 402 / 10 ^ 8 * s) (h4 : |g| ≤ 10021 / 10000 * (201 / 10 ^ 8 * (d + d))) (h5 : r ≤ s) (d0 : 0 ≤ d) (s0 : 0 ≤ s) :
    |2 * a - 3 / 8 * b + 1 / 4 * e - 6 * g| ≤ 1 / 10 ^ 5 * s + 4 / 10 ^ 5 * d := by
  have a1 := abs_le.1 h1; have a3 := abs_le.1 h2; have a4 := abs_le.1 h4
  rw [abs_le]; constructor <;> linarith [a1.1, a1.2, a3.1, a3.2, a4.1, a4.2, h3.1, h3.2]
omit H in
lemma com {T S g Z Y s d D X A1 A2 A3 A4 t1 t2 t3 t3' t4 t4' t5 t6 t7 t8 t9 t10 t11 t12 : ℝ} (T0 : 0 ≤ T) (S0 : 0 ≤ S) (g0 : 0 ≤ g) (Z0 : 0 ≤ Z) (Y0 : 0 ≤ Y) (s0 : 0 ≤ s) (d0 : 0 ≤ d) (D0 : 0 ≤ D) (X0 : 0 ≤ X)
    (a1 : 2479 / 10000 * T ≤ A1 ∧ A1 ≤ 2521 / 10000 * T) (a2 : 496 / 1000 * g ≤ A2 ∧ A2 ≤ 5041 / 10000 * g) (a3 : 2494 / 10000 * S ≤ A3 ∧ A3 ≤ 2506 / 10000 * S) (a4 : 9940 / 20000 * (Z + Y) ≤ A4 ∧ A4 ≤ 10061 / 20000 * (Z + Y))
    (h1 : |t1| ≤ 1 / 16000 * s + 4 / 1000 * D) (h2 : |t2| ≤ 1 / 10 ^ 5 * s) (h3 : |t3| ≤ 2002 / 10 ^ 6 * (1 / 4 * s + S)) (h3' : |t3'| ≤ 2002 / 10 ^ 6 * (1 / 4 * s + S)) (h4 : |t4| ≤ 10061 / 10000 * (10 * (201 / 10 ^ 8 * (d + d)))) (h4' : |t4'| ≤ 10061 / 10000 * (1 / 4 * (402 / 10 ^ 8 * s)))
    (h5 : |t5| ≤ 10061 / 10000 * (1003 / 10 ^ 6 * (Y + s))) (h6 : |t6| ≤ 10061 / 10000 * (1 / 2 * (1415 / 10 ^ 6 * (Z + s)))) (h7 : |t7| ≤ 10061 / 10000 * (1415 / 10 ^ 6 * (Z + d))) (h8 : |t8| ≤ 10061 / 10000 * (1 / 10 ^ 5 * s + 4 / 10 ^ 5 * d)) (h9 : |t9| ≤ X)
    (h10 : |t10| ≤ 10031 / 10000 * (1 / 4 * X + 4 * D)) (h11 : |t11| ≤ 3011 / 10 ^ 6 * (X + d)) (h12 : |t12| ≤ 10042 / 10000 * (2 / 1000 * (d + d))) :
    |A1 + A2 + A3 + A4 + 8 * t1 + t2 - 1 / 2 * t3 + t3' + t4 - t4' + t5 + t6 + t7 + t8 + 1 / 2 * t9 - t10 - t11 + t12 - (1 / 4 * (T + S) + 1 / 2 * (g + Z + Y))| ≤ 21 / 10000 * T + 37 / 10000 * S + 7 / 1000 * g + 6 / 1000 * Z + 5 / 1000 * Y + 3 / 1000 * s + 9 / 1000 * d + 4046 / 1000 * D + 755 / 1000 * X := by
  have v1 := abs_le.1 h1; have v2 := abs_le.1 h2; have v3 := abs_le.1 h3; have v3' := abs_le.1 h3'; have v4 := abs_le.1 h4; have v4' := abs_le.1 h4'; have v5 := abs_le.1 h5; have v6 := abs_le.1 h6; have v7 := abs_le.1 h7; have v8 := abs_le.1 h8; have v9 := abs_le.1 h9; have v10 := abs_le.1 h10; have v11 := abs_le.1 h11; have v12 := abs_le.1 h12
  rw [abs_le]
  constructor
  · linarith [v1.1, v2.1, v3.2, v3'.1, v4.1, v4'.2, v5.1, v6.1, v7.1, v8.1, v9.1, v10.2, v11.2, v12.1, a1.1, a2.1, a3.1, a4.1]
  · linarith [v1.2, v2.2, v3.1, v3'.2, v4.2, v4'.1, v5.2, v6.2, v7.2, v8.2, v9.2, v10.1, v11.1, v12.2, a1.2, a2.2, a3.2, a4.2]
/-- the store as squares and small terms -/
theorem rest_eq (dv0 : ∀ m, dv j m = 0) : rest c K S x j = S.f x ^ 7 / (4 * S.n x) * mT j + S.f x ^ 5 / (2 * S.n x) * mg c K x j + S.n x * S.f x / 4 * mS j + S.f x ^ 5 * S.n x / 2 * (mZ c S x j + mY c S x j)
    + 8 * (∑ i, ∑ l, sl S.n x i * (Js j i l * Jdd j l))
    + (-8 * (∑ i, ∑ l, sl S.n x i * sl S.f x l * ∑ m, Js j i m * Js j m l) + 2 * (∑ i, sl S.n x i * sl S.f x i) * ∑ i, ∑ l, Js j i l * Js j i l)
    - 1 / 2 * (∑ i, (sl S.n x i * S.f x + S.n x * sl S.f x i) * ∑ m, ∑ l, Js j m l * Jds j m i l) + (∑ i, (sl S.n x i * S.f x + S.n x * sl S.f x i) * ∑ m, ∑ l, Js j m l * Jds j i m l)
    + S.f x ^ 3 * S.n x * (10 * (kpi c * c.W (load S x) * (Jd j * Jd j))) - S.f x ^ 5 * S.n x * (1 / 4 * (kpi c * c.W (load S x) * ∑ i, ∑ l, Js j i l * Js j i l))
    + S.f x ^ 5 * S.n x * (kpi c * c.slope (load S x) * ∑ i, ∑ l, dir (S.P x) i * (Js j i l * py S x j l))
    + S.f x ^ 5 * S.n x * (1 / 2 * (kpi c * c.slope (load S x) * (sa S x j * pz S x j))) + S.f x ^ 4 * S.n x * (kpi c * c.slope (load S x) * (Jd j * pz S x j))
    + S.f x ^ 5 * S.n x * (2 * (S.f x)⁻¹ * (kpi c * (c.slope (load S x) * load S x) * (Jd j * sa S x j)) - 3 / 8 * (kpi c * (c.slope (load S x) * load S x) * (sa S x j * sa S x j)) + 1 / 4 * (kpi c * (c.slope (load S x) * load S x) * ∑ i, ∑ l, Js j i l * Js j i l)
        - 6 * (S.f x ^ 2)⁻¹ * (kpi c * (c.slope (load S x) * load S x) * (Jd j * Jd j)))
    + 1 / 2 * (kpi c * ∑ g, ((K g).M x * twice (fun x => S.n x / S.f x) x (Jx j g) + (K g).m x * (K g).f * twice S.Y x (Jx j g)))
    - S.n x / S.f x ^ 2 * (kpi c * ∑ g, (K g).M x * ∑ i, Jx j g i * Jdd j i) - kpi c * (∑ g, (K g).M x * ∑ i, Jx j g i * ((sl S.n x i / S.f x ^ 2 - 2 * S.n x * sl S.f x i / S.f x ^ 3) * Jd j))
    + S.n x / S.f x ^ 3 * (kpi c * (∑ g, (K g).M x) * (Jd j * Jd j)) := by
  have k0 := H.k0.ne'; have n0 := H.n0.ne'; have f0 := H.f0.ne'
  -- part by part
  have e1 : kpi c * q1 c S x j = S.f x ^ 7 / (4 * S.n x) * mT j := by unfold q1 mT; field_simp
  have e2 : kpi c * q2 K S x j = S.f x ^ 5 / (2 * S.n x) * mg c K x j := by
    unfold q2 mg; simp only [Finset.mul_sum]; exact Finset.sum_congr rfl fun g _ => Finset.sum_congr rfl fun i _ => by ring
  have e4 : kpi c * (q4 c S x j - ∑ i, ∑ l, 8 / kpi c * sl S.f x l * (Js j i l * Jda j i)) = 8 * ∑ i, ∑ l, sl S.n x i * (Js j i l * Jdd j l) := by
    unfold q4; rw [← Finset.sum_sub_distrib, Finset.mul_sum, Finset.mul_sum]; refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_sub_distrib, Finset.mul_sum, Finset.mul_sum]; exact Finset.sum_congr rfl fun l _ => by field_simp; ring
  have e5 : kpi c * q5 c S x j = 8 * (∑ i, ∑ l, sl S.n x i * sl S.f x l * ∑ m, Js j i m * Js j m l) - 2 * (∑ i, sl S.n x i * sl S.f x i) * ∑ i, ∑ l, Js j i l * Js j i l := by
    unfold q5; rw [mul_sub]; congr 1
    · rw [Finset.mul_sum, Finset.mul_sum]; refine Finset.sum_congr rfl fun i _ => ?_
      rw [Finset.mul_sum, Finset.mul_sum]; exact Finset.sum_congr rfl fun l _ => by field_simp
    · field_simp
  have e6 : kpi c * q6 c S x j = -(S.n x * S.f x / 4 * mS j) + S.n x * S.f x / 2 * ∑ m, ∑ i, ∑ l, Jds j m i l * Jds j i m l := by
    unfold q6 mS; simp only [Finset.sum_add_distrib, ← Finset.mul_sum]; field_simp
  have e7 : q7 c S x j = 0 := by unfold q7; simp only [dv0, mul_zero, add_zero, Finset.sum_const_zero]
  have e8 : kpi c * q8 c S x j = (∑ i, (sl S.n x i * S.f x + S.n x * sl S.f x i) * ∑ m, ∑ l, Js j m l * Jds j m i l) - ∑ i, (sl S.n x i * S.f x + S.n x * sl S.f x i) * ∑ m, ∑ l, Js j m l * Jds j i m l := by
    unfold q8; rw [← mul_assoc, mul_inv_cancel₀ k0, one_mul, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun m _ => ?_
    have z : ∑ i, ∑ l, Js j m i * Jds j l l i = 0 := Finset.sum_eq_zero fun i _ => by rw [← Finset.mul_sum]; have := dv0 i; unfold dv at this; rw [this, mul_zero]
    simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib]; rw [z]; ring
  have e10 : kpi c * (q10 c S x j - S.f x ^ 5 * (5 * c.W (load S x) / S.f x * (Ja j * Jd j) + c.slope (load S x) * (Ja j * pz S x j))) = S.f x ^ 5 * S.n x / 2 * (mZ c S x j + mY c S x j)
    + S.f x ^ 3 * S.n x * (10 * (kpi c * c.W (load S x) * (Jd j * Jd j))) - S.f x ^ 5 * S.n x * (1 / 4 * (kpi c * c.W (load S x) * ∑ i, ∑ l, Js j i l * Js j i l))
    + S.f x ^ 5 * S.n x * (kpi c * c.slope (load S x) * ∑ i, ∑ l, dir (S.P x) i * (Js j i l * py S x j l))
    + S.f x ^ 5 * S.n x * (1 / 2 * (kpi c * c.slope (load S x) * (sa S x j * pz S x j))) + S.f x ^ 4 * S.n x * (kpi c * c.slope (load S x) * (Jd j * pz S x j))
    + S.f x ^ 5 * S.n x * (2 * (S.f x)⁻¹ * (kpi c * (c.slope (load S x) * load S x) * (Jd j * sa S x j)) - 3 / 8 * (kpi c * (c.slope (load S x) * load S x) * (sa S x j * sa S x j)) + 1 / 4 * (kpi c * (c.slope (load S x) * load S x) * ∑ i, ∑ l, Js j i l * Js j i l)
        - 6 * (S.f x ^ 2)⁻¹ * (kpi c * (c.slope (load S x) * load S x) * (Jd j * Jd j))) := by
    unfold q10 mZ mY
    have q : c.slope (load S x) / (2 * load S x) = 1 / 2 * (c.slope (load S x) / load S x) := by rw [mul_comm 2, ← div_div]; ring
    rw [q]; field_simp; ring
  have e11 : kpi c * (q11 K S x j - (∑ g, (K g).m x * (K g).f * ∑ i, Jx j g i * Jdu j i) - ∑ g, (K g).M x * ((∑ i, Jx j g i * ((S.f x)⁻¹ * Jda j i - sl S.f x i / S.f x ^ 2 * Ja j)) - (S.f x)⁻¹ * (Jd j * ((S.f x)⁻¹ * Ja j))))
      = 1 / 2 * (kpi c * ∑ g, ((K g).M x * twice (fun x => S.n x / S.f x) x (Jx j g) + (K g).m x * (K g).f * twice S.Y x (Jx j g)))
    - S.n x / S.f x ^ 2 * (kpi c * ∑ g, (K g).M x * ∑ i, Jx j g i * Jdd j i) - kpi c * (∑ g, (K g).M x * ∑ i, Jx j g i * ((sl S.n x i / S.f x ^ 2 - 2 * S.n x * sl S.f x i / S.f x ^ 3) * Jd j))
    + S.n x / S.f x ^ 3 * (kpi c * (∑ g, (K g).M x) * (Jd j * Jd j)) := by
    have inner : q11 K S x j - (∑ g, (K g).m x * (K g).f * ∑ i, Jx j g i * Jdu j i) - ∑ g, (K g).M x * ((∑ i, Jx j g i * ((S.f x)⁻¹ * Jda j i - sl S.f x i / S.f x ^ 2 * Ja j)) - (S.f x)⁻¹ * (Jd j * ((S.f x)⁻¹ * Ja j)))
        = 1 / 2 * (∑ g, ((K g).M x * twice (fun x => S.n x / S.f x) x (Jx j g) + (K g).m x * (K g).f * twice S.Y x (Jx j g)))
        - S.n x / S.f x ^ 2 * (∑ g, (K g).M x * ∑ i, Jx j g i * Jdd j i) - (∑ g, (K g).M x * ∑ i, Jx j g i * ((sl S.n x i / S.f x ^ 2 - 2 * S.n x * sl S.f x i / S.f x ^ 3) * Jd j))
        + S.n x / S.f x ^ 3 * (∑ g, (K g).M x * (Jd j * Jd j)) := by
      unfold q11
      rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun g _ => ?_
      have s : ∑ i, Jx j g i * dbt S x j i = ∑ i, Jx j g i * ((S.f x)⁻¹ * Jda j i - sl S.f x i / S.f x ^ 2 * Ja j) - S.n x / S.f x ^ 2 * (∑ i, Jx j g i * Jdd j i) - ∑ i, Jx j g i * ((sl S.n x i / S.f x ^ 2 - 2 * S.n x * sl S.f x i / S.f x ^ 3) * Jd j) := by
        rw [Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => by unfold dbt; ring
      rw [s]; unfold bt
      generalize ∑ i, Jx j g i * ((S.f x)⁻¹ * Jda j i - sl S.f x i / S.f x ^ 2 * Ja j) = s1
      generalize ∑ i, Jx j g i * ((sl S.n x i / S.f x ^ 2 - 2 * S.n x * sl S.f x i / S.f x ^ 3) * Jd j) = s2
      field_simp; ring
    rw [inner, ← Finset.sum_mul]; ring
  have l7 : (kpi c)⁻¹ * (∑ m, (sl S.f x m * Ja j + S.f x * Jda j m) * dv j m) = 0 := by simp only [dv0, mul_zero, Finset.sum_const_zero]
  unfold rest stock QQ La dF q3 q9; rw [e7, l7]
  linear_combination e1 + e2 + e4 - e5 - e6 - e8 + e10 + e11

/-- the store is nearly a sum of squares -/
theorem rest_bd (dv0 : ∀ m, dv j m = 0) (tide : ∀ g, |(K g).M x * twice (fun x => S.n x / S.f x) x (Jx j g) + (K g).m x * (K g).f * twice S.Y x (Jx j g)| ≤ (K g).M x * (lam ^ 2 * ∑ i, Jx j g i * Jx j g i)) :
    |rest c K S x j - (1 / 4 * (mT j + mS j) + 1 / 2 * (mg c K x j + mZ c S x j + mY c S x j))| ≤ 21 / 10000 * mT j + 37 / 10000 * mS j + 7 / 1000 * mg c K x j + 6 / 1000 * mZ c S x j + 5 / 1000 * mY c S x j + 3 / 1000 * ms x h j + 9 / 1000 * md x h j + 4046 / 1000 * mD j + 755 / 1000 * mX c K x lam j := by
  have T0 : 0 ≤ mT j := ss00 _
  have S0 : 0 ≤ mS j := Finset.sum_nonneg fun i _ => ss00 _
  have k0 := H.k0; have w2 := H.w2
  have g0 : 0 ≤ mg c K x j := mul_nonneg k0.le (Finset.sum_nonneg fun g _ => mul_nonneg (H.hM g) (ss0 _ _))
  have Z0 : 0 ≤ mZ c S x j := mul_nonneg k0.le (mul_nonneg H.hr (mul_self_nonneg _))
  have Y0 : 0 ≤ mY c S x j := mul_nonneg k0.le (mul_nonneg (div_nonneg H.hW H.hP) (ss0 _ _))
  have s0 : 0 ≤ ms x h j := mul_nonneg w2.le (ss00 _)
  have d0 : 0 ≤ md x h j := mul_nonneg w2.le (mul_self_nonneg _)
  have D0 : 0 ≤ mD j := ss0 _ _
  have X0 : 0 ≤ mX c K x lam j := H.X0 _
  have p1 := H.p1; have p2 := H.p2; have p3 := H.p3; have p5 := H.fn 5 le_rfl; have p4 := H.fn 4 (by norm_num); have p33 := H.fn 3 (by norm_num)
  have u1 := H.u1; have u2 := H.u2; have u3 := H.u3; have u4 := H.u4
  have b1 := H.t1 (fun i l => Js j i l) (Jdd j) (sl S.n x) H.hdn
  have b2 := H.t2 fun i l => Js j i l
  have b3 := H.t3 (fun i l => Js j i l) fun i m l => Jds j m i l
  have b3' := H.t3 (fun i l => Js j i l) fun i m l => Jds j i m l
  have sw : ∑ i, ∑ m, ∑ l, Jds j m i l * Jds j m i l = mS j := Finset.sum_comm
  rw [sw] at b3
  have sw' : ∑ i, ∑ m, ∑ l, Jds j i m l * Jds j i m l = mS j := rfl
  rw [sw'] at b3'
  have b5 := H.t5 (fun i l => Js j i l) (py S x j)
  have sa2 : sa S x j * sa S x j ≤ ∑ i, ∑ l, Js j i l * Js j i l := by rw [← sq]; exact H.s1b fun i l => Js j i l
  have msa : h x ^ 2 * (sa S x j * sa S x j) ≤ ms x h j := mul_le_mul_of_nonneg_left sa2 w2.le
  have b6 := H.t6 (pz S x j) (sa S x j)
  have b7 := H.t6 (pz S x j) (Jd j)
  have b10 := H.t10 (Jx j · ·) (Jdd j)
  have b11 := H.t11 (Jx j · ·) (Jd j) (by norm_num : (0 : ℝ) ≤ 3011 / 10 ^ 6) _ H.cd
  have b12 := H.km (Jd j) (Jd j)
  have c1 := H.kp (Jd j) (Jd j) H.W0 H.kW
  have c1' : 0 ≤ kpi c * c.W (load S x) * ∑ i, ∑ l, Js j i l * Js j i l ∧ kpi c * c.W (load S x) * ∑ i, ∑ l, Js j i l * Js j i l ≤ 402 / 10 ^ 8 * ms x h j := ⟨mul_nonneg H.kW0 (ss00 _), (mul_le_mul_of_nonneg_right H.kW (ss00 _)).trans (le_of_eq (by unfold ms; ring))⟩
  have c2 := H.kp (Jd j) (sa S x j) (mul_nonneg H.hW H.hP) H.a1
  have c3 := H.kp (sa S x j) (sa S x j) (mul_nonneg H.hW H.hP) H.a1
  have c4 := H.kp (Jd j) (Jd j) (mul_nonneg H.hW H.hP) H.a1
  have c5 : 0 ≤ kpi c * (c.slope (load S x) * load S x) * ∑ i, ∑ l, Js j i l * Js j i l ∧ kpi c * (c.slope (load S x) * load S x) * ∑ i, ∑ l, Js j i l * Js j i l ≤ 402 / 10 ^ 8 * ms x h j := ⟨mul_nonneg H.kWP0 (ss00 _), (mul_le_mul_of_nonneg_right H.a1 (ss00 _)).trans (le_of_eq (by unfold ms; ring))⟩
  have b9 : |kpi c * ∑ g, ((K g).M x * twice (fun x => S.n x / S.f x) x (Jx j g) + (K g).m x * (K g).f * twice S.Y x (Jx j g))| ≤ mX c K x lam j := by
    rw [abs_mul, abs_of_pos k0]; exact mul_le_mul_of_nonneg_left ((Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun g _ => tide g)) k0.le
  -- each in its short name
  have md' : h x ^ 2 * (Jd j * Jd j) = md x h j := rfl
  have ms' : h x ^ 2 * ∑ i, ∑ l, Js j i l * Js j i l = ms x h j := rfl
  have mD' : ∑ i, Jdd j i * Jdd j i = mD j := rfl
  have mZ' : kpi c * (rise c S x * (pz S x j * pz S x j)) = mZ c S x j := rfl
  have mY' : kpi c * (c.slope (load S x) / load S x * ∑ i, py S x j i * py S x j i) = mY c S x j := rfl
  have mX' : kpi c * ∑ g, (K g).M x * (lam ^ 2 * ∑ i, Jx j g i * Jx j g i) = mX c K x lam j := rfl
  rw [ms', mD'] at b1; rw [ms'] at b2 b3 b3'; rw [ms', mY'] at b5; rw [mZ'] at b6; rw [mZ', md'] at b7; rw [mX', mD'] at b10; rw [mX', md'] at b11; rw [md'] at b12 c1 c2 c4
  have B6 : |1 / 2 * (kpi c * c.slope (load S x) * (sa S x j * pz S x j))| ≤ 1 / 2 * (1415 / 10 ^ 6 * (mZ c S x j + ms x h j)) := by
    rw [abs_mul, abs_of_nonneg (by norm_num : (0 : ℝ) ≤ 1 / 2)]; exact mul_le_mul_of_nonneg_left (b6.trans (by gcongr)) (by norm_num)
  have B1 : |10 * (kpi c * c.W (load S x) * (Jd j * Jd j))| ≤ 10 * (201 / 10 ^ 8 * (md x h j + md x h j)) := by rw [abs_mul, abs_of_nonneg (by norm_num : (0 : ℝ) ≤ 10)]; exact mul_le_mul_of_nonneg_left c1 (by norm_num)
  have B2 : |1 / 4 * (kpi c * c.W (load S x) * ∑ i, ∑ l, Js j i l * Js j i l)| ≤ 1 / 4 * (402 / 10 ^ 8 * ms x h j) := by rw [abs_mul, abs_of_nonneg (by norm_num : (0 : ℝ) ≤ 1 / 4), abs_of_nonneg c1'.1]; exact mul_le_mul_of_nonneg_left c1'.2 (by norm_num)
  have f8 := com8 (fac u1.1.le u1.2 c2) c3 c5 (fac u2.1.le u2.2 c4) msa d0 s0
  rw [← mul_assoc 2, ← mul_assoc 6] at f8
  rw [rest_eq H dv0]
  have ZY := add_nonneg Z0 Y0
  refine com T0 S0 g0 Z0 Y0 s0 d0 D0 X0 ⟨mul_le_mul_of_nonneg_right p1.1 T0, mul_le_mul_of_nonneg_right p1.2 T0⟩ ⟨mul_le_mul_of_nonneg_right p2.1 g0, mul_le_mul_of_nonneg_right p2.2 g0⟩ ⟨mul_le_mul_of_nonneg_right p3.1 S0, mul_le_mul_of_nonneg_right p3.2 S0⟩
    ⟨mul_le_mul_of_nonneg_right (by linarith [p5.1]) ZY, mul_le_mul_of_nonneg_right (by linarith [p5.2]) ZY⟩ b1 b2 b3 b3' (fac (by linarith [p33.1]) p33.2 B1) (fac (by linarith [p5.1]) p5.2 B2) (fac (by linarith [p5.1]) p5.2 b5) (fac (by linarith [p5.1]) p5.2 B6) (fac (by linarith [p4.1]) p4.2 b7) (fac (by linarith [p5.1]) p5.2 f8) b9
    (fac u3.1.le u3.2 b10) b11 (fac u4.1.le u4.2 b12)
/-! ### the law of n's ripple, tested with d -/
omit H in
lemma comd {s d D X Z t1 t2 t3 t4 t5 t6 : ℝ} (s0 : 0 ≤ s) (d0 : 0 ≤ d) (D0 : 0 ≤ D) (X0 : 0 ≤ X) (Z0 : 0 ≤ Z) (h1 : |t1| ≤ 1 / 16000 * s + 4 / 1000 * D) (h2 : |t2| ≤ 10051 / 10000 * (5 * (201 / 10 ^ 8 * (d + d)))) (h3 : |t3| ≤ 10051 / 10000 * (1415 / 10 ^ 6 * (Z + d)))
    (h4 : |t4| ≤ 10011 / 10000 * (1 / 4 * X + 4 * D)) (h5 : |t5| ≤ 1003 / 10 ^ 6 * (X + d)) (h6 : 0 ≤ t6) : 39 / 10 * D ≤ 8 * D - 8 * t1 - t2 - t3 - t4 + t5 + t6 + (1 / 1000 * s + 4 / 1000 * d + 2 / 1000 * Z + 252 / 1000 * X) := by
  have v1 := abs_le.1 h1; have v2 := abs_le.1 h2; have v3 := abs_le.1 h3; have v4 := abs_le.1 h4; have v5 := abs_le.1 h5
  linarith [v1.2, v2.2, v3.2, v4.2, v5.1]
omit H in
lemma sym_sum (dv0 : ∀ i l, Js j i l = Js j l i) (F : Fin 3 → Fin 3 → ℝ) : ∑ i, ∑ l, F l i * Js j i l = ∑ i, ∑ l, F i l * Js j i l := by
  rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by rw [dv0 l i]
theorem La_d (dv0 : ∀ m, dv j m = 0) (sy : ∀ i l, Js j i l = Js j l i) : 39 / 10 * mD j ≤ kpi c * La c K S x j (Jd j) (Jdd j) + (1 / 1000 * ms x h j + 4 / 1000 * md x h j + 2 / 1000 * mZ c S x j + 252 / 1000 * mX c K x lam j) := by
  have k0 := H.k0.ne'; have f0 := H.f0.ne'; have kp0 := H.k0; have w2 := H.w2
  have m0 : 0 ≤ ∑ g, (K g).M x := Finset.sum_nonneg fun g _ => H.hM g
  have e : kpi c * La c K S x j (Jd j) (Jdd j) = 8 * mD j - 8 * (∑ i, ∑ l, sl S.f x i * (Js j i l * Jdd j l)) - S.f x ^ 4 * (5 * (kpi c * c.W (load S x) * (Jd j * Jd j))) - S.f x ^ 5 * (kpi c * c.slope (load S x) * (Jd j * pz S x j))
      - (S.f x)⁻¹ * (kpi c * ∑ g, (K g).M x * ∑ i, Jx j g i * Jdd j i) + kpi c * (∑ g, (K g).M x * ∑ i, Jx j g i * (sl S.f x i / S.f x ^ 2 * Jd j)) + (S.f x)⁻¹ ^ 2 * (kpi c * (∑ g, (K g).M x) * (Jd j * Jd j)) := by
    have l7 : (kpi c)⁻¹ * (∑ m, (sl S.f x m * Jd j + S.f x * Jdd j m) * dv j m) = 0 := by simp only [dv0, mul_zero, Finset.sum_const_zero]
    have a1 : ∑ i, ∑ l, 8 / kpi c * sl S.f x l * (Js j i l * Jdd j i) = 8 / kpi c * ∑ i, ∑ l, sl S.f x i * (Js j i l * Jdd j l) := by
      have := sym_sum sy fun i l => sl S.f x i * Jdd j l
      rw [Finset.mul_sum]; simp only [Finset.mul_sum]
      calc _ = 8 / kpi c * ∑ i, ∑ l, sl S.f x l * Jdd j i * Js j i l := by simp only [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by ring
        _ = 8 / kpi c * ∑ i, ∑ l, sl S.f x i * Jdd j l * Js j i l := by rw [this]
        _ = _ := by simp only [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by ring
    have inner : ∑ g, (K g).M x * ((∑ i, Jx j g i * ((S.f x)⁻¹ * Jdd j i - sl S.f x i / S.f x ^ 2 * Jd j)) - (S.f x)⁻¹ * (Jd j * ((S.f x)⁻¹ * Jd j)))
        = (S.f x)⁻¹ * (∑ g, (K g).M x * ∑ i, Jx j g i * Jdd j i) - (∑ g, (K g).M x * ∑ i, Jx j g i * (sl S.f x i / S.f x ^ 2 * Jd j)) - (S.f x)⁻¹ ^ 2 * ((∑ g, (K g).M x) * (Jd j * Jd j)) := by
      rw [Finset.mul_sum, Finset.sum_mul, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl fun g _ => ?_
      have : ∑ i, Jx j g i * ((S.f x)⁻¹ * Jdd j i - sl S.f x i / S.f x ^ 2 * Jd j) = (S.f x)⁻¹ * (∑ i, Jx j g i * Jdd j i) - ∑ i, Jx j g i * (sl S.f x i / S.f x ^ 2 * Jd j) := by
        rw [Finset.mul_sum, ← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => by ring
      rw [this]; ring
    unfold La; rw [l7, a1, inner]; unfold mD
    generalize ∑ i, ∑ l, sl S.f x i * (Js j i l * Jdd j l) = z1
    generalize ∑ g, (K g).M x * ∑ i, Jx j g i * Jdd j i = z2
    generalize ∑ g, (K g).M x * ∑ i, Jx j g i * (sl S.f x i / S.f x ^ 2 * Jd j) = z3
    generalize ∑ g, (K g).M x = z4
    field_simp; ring
  have X0 : 0 ≤ mX c K x lam j := H.X0 _
  have b1 := H.t1 (fun i l => Js j i l) (Jdd j) (sl S.f x) H.hdf
  have c1 := H.kp (Jd j) (Jd j) H.W0 H.kW
  have B1 : |5 * (kpi c * c.W (load S x) * (Jd j * Jd j))| ≤ 5 * (201 / 10 ^ 8 * (md x h j + md x h j)) := by rw [abs_mul, abs_of_nonneg (by norm_num : (0 : ℝ) ≤ 5)]; exact mul_le_mul_of_nonneg_left c1 (by norm_num)
  have b7 := H.t6 (pz S x j) (Jd j)
  have b10 := H.t10 (Jx j · ·) (Jdd j)
  have u2 := H.u2
  have cf : ∑ i, sl S.f x i / S.f x ^ 2 * (sl S.f x i / S.f x ^ 2) ≤ (1003 / 10 ^ 6 * h x) ^ 2 := by
    have : ∑ i, sl S.f x i / S.f x ^ 2 * (sl S.f x i / S.f x ^ 2) = (S.f x ^ 2)⁻¹ ^ 2 * ∑ i, sl S.f x i * sl S.f x i := by rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
    rw [this]
    calc _ ≤ (10021 / 10000 : ℝ) ^ 2 * (h x / 1000) ^ 2 := mul_le_mul (pow_le_pow_left₀ u2.1.le u2.2 2) H.hdf (ss0 _ _) (by norm_num)
      _ ≤ _ := by nlinarith [w2]
  have b11 := H.t11 (Jx j · ·) (Jd j) (by norm_num : (0 : ℝ) ≤ 1003 / 10 ^ 6) _ cf
  rw [e]
  exact comd (mul_nonneg w2.le (ss00 _)) (mul_nonneg w2.le (mul_self_nonneg _)) (ss0 _ _) X0 (mul_nonneg kp0.le (mul_nonneg H.hr (mul_self_nonneg _))) b1 (fac (H.fm 4 (by norm_num)).1.le (H.fm 4 (by norm_num)).2 B1) (fac (H.fm 5 le_rfl).1.le (H.fm 5 le_rfl).2 b7) (fac H.u1.1.le H.u1.2 b10) b11 (mul_nonneg (sq_nonneg _) (mul_nonneg (mul_nonneg kp0.le m0) (mul_self_nonneg _)))

/-! ### the law of the size's ripple, tested with a -/
omit H in
lemma coma {s d a A X Z t1 t2 t3 t4 t5 t6 t7 t8 t9 : ℝ} (s0 : 0 ≤ s) (d0 : 0 ≤ d) (a0 : 0 ≤ a) (A0 : 0 ≤ A) (X0 : 0 ≤ X) (Z0 : 0 ≤ Z) (h1 : |t1| ≤ 1 / 16000 * s + 4 / 1000 * A) (h2 : |t2| ≤ 10051 / 10000 * (9 * (201 / 10 ^ 8 * (a + a)))) (h3 : |t3| ≤ 10061 / 10000 * (36 * (201 / 10 ^ 8 * (d + a))))
    (h4 : |t4| ≤ 10061 / 10000 * (4 * (32 / 1000 * (Z + a)))) (h5 : |t5| ≤ 10061 / 10000 * (1415 / 10 ^ 6 * (Z + a))) (h6 : |t6| ≤ 10031 / 10000 * (1 / 4 * X + 4 * A)) (h7 : |t7| ≤ 3011 / 10 ^ 6 * (X + a)) (h8 : |t8| ≤ 10042 / 10000 * (2 / 1000 * (d + a))) (h9 : 0 ≤ t9) :
    39 / 10 * A ≤ 8 * A - 8 * t1 - t2 - t3 + t4 - t5 + t6 + t7 - 2 * t8 + t9 + (1 / 1000 * s + 5 / 1000 * d + 138 / 1000 * a + 131 / 1000 * Z + 255 / 1000 * X) := by
  have v1 := abs_le.1 h1; have v2 := abs_le.1 h2; have v3 := abs_le.1 h3; have v4 := abs_le.1 h4; have v5 := abs_le.1 h5; have v6 := abs_le.1 h6; have v7 := abs_le.1 h7; have v8 := abs_le.1 h8
  linarith [v1.2, v2.2, v3.2, v4.1, v5.2, v6.1, v7.1, v8.2]
theorem Ld_eq (dv0 : ∀ m, dv j m = 0) : kpi c * Ld c K S x j (Ja j) (Jda j) = 8 * mA j - 8 * (∑ i, ∑ l, sl S.n x i * (Js j i l * Jda j l)) - S.f x ^ 4 * (kpi c * (5 * c.W (load S x) - 4 * (c.slope (load S x) * load S x)) * (Ja j * Ja j)) - S.f x ^ 3 * S.n x * (kpi c * (20 * c.W (load S x) - 16 * (c.slope (load S x) * load S x)) * (Jd j * Ja j))
      + S.f x ^ 4 * S.n x * (4 * (kpi c * (rise c S x * load S x) * (pz S x j * Ja j))) - S.f x ^ 4 * S.n x * (kpi c * c.slope (load S x) * (Ja j * pz S x j))
      + S.n x / S.f x ^ 2 * (kpi c * ∑ g, (K g).M x * ∑ i, Jx j g i * Jda j i) + kpi c * (∑ g, (K g).M x * ∑ i, Jx j g i * ((sl S.n x i / S.f x ^ 2 - 2 * S.n x * sl S.f x i / S.f x ^ 3) * Ja j)) - 2 * (S.n x / S.f x ^ 3 * (kpi c * (∑ g, (K g).M x) * (Jd j * Ja j)))
      + (S.f x)⁻¹ ^ 2 * (kpi c * (∑ g, (K g).M x) * (Ja j * Ja j)) := by
  have k0 := H.k0.ne'; have f0 := H.f0.ne'
  have l7 : (kpi c)⁻¹ * (∑ m, (sl S.n x m * Ja j + S.n x * Jda j m) * dv j m) = 0 := by simp only [dv0, mul_zero, Finset.sum_const_zero]
  have a1 : ∑ i, ∑ l, 8 / kpi c * sl S.n x i * (Js j i l * Jda j l) = 8 / kpi c * ∑ i, ∑ l, sl S.n x i * (Js j i l * Jda j l) := by
    simp only [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by ring
  have inner : ∑ g, (K g).M x * ((∑ i, Jx j g i * (-(S.n x / S.f x ^ 2 * Jda j i) - (sl S.n x i / S.f x ^ 2 - 2 * S.n x * sl S.f x i / S.f x ^ 3) * Ja j)) - (S.f x)⁻¹ * (Ja j * bt S x j + Jd j * (-(S.n x / S.f x ^ 2 * Ja j))))
      = -(S.n x / S.f x ^ 2 * (∑ g, (K g).M x * ∑ i, Jx j g i * Jda j i)) - (∑ g, (K g).M x * ∑ i, Jx j g i * ((sl S.n x i / S.f x ^ 2 - 2 * S.n x * sl S.f x i / S.f x ^ 3) * Ja j)) + 2 * (S.n x / S.f x ^ 3 * ((∑ g, (K g).M x) * (Jd j * Ja j))) - (S.f x)⁻¹ ^ 2 * ((∑ g, (K g).M x) * (Ja j * Ja j)) := by
    rw [Finset.mul_sum, Finset.sum_mul, Finset.sum_mul, Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_neg_distrib, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun g _ => ?_
    have : ∑ i, Jx j g i * (-(S.n x / S.f x ^ 2 * Jda j i) - (sl S.n x i / S.f x ^ 2 - 2 * S.n x * sl S.f x i / S.f x ^ 3) * Ja j) = -(S.n x / S.f x ^ 2 * (∑ i, Jx j g i * Jda j i)) - ∑ i, Jx j g i * ((sl S.n x i / S.f x ^ 2 - 2 * S.n x * sl S.f x i / S.f x ^ 3) * Ja j) := by
      rw [Finset.mul_sum, ← Finset.sum_neg_distrib, ← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => by ring
    rw [this]; unfold bt
    generalize ∑ i, Jx j g i * Jda j i = z1
    generalize ∑ i, Jx j g i * ((sl S.n x i / S.f x ^ 2 - 2 * S.n x * sl S.f x i / S.f x ^ 3) * Ja j) = z2
    field_simp; ring
  unfold Ld; rw [l7, a1, inner]; unfold mA
  generalize ∑ i, ∑ l, sl S.n x i * (Js j i l * Jda j l) = z1
  generalize ∑ g, (K g).M x * ∑ i, Jx j g i * Jda j i = z2
  generalize ∑ g, (K g).M x * ∑ i, Jx j g i * ((sl S.n x i / S.f x ^ 2 - 2 * S.n x * sl S.f x i / S.f x ^ 3) * Ja j) = z3
  generalize ∑ g, (K g).M x = z4
  field_simp; ring
lemma push4 : |kpi c * (rise c S x * load S x) * (pz S x j * Ja j)| ≤ 32 / 1000 * (mZ c S x j + ma x h j) := by
  have Z0 : 0 ≤ mZ c S x j := mul_nonneg H.k0.le (mul_nonneg H.hr (mul_self_nonneg _))
  have a0 : 0 ≤ ma x h j := mul_nonneg H.w2.le (mul_self_nonneg _)
  have hh : (kpi c * (rise c S x * load S x) * (pz S x j * Ja j)) ^ 2 ≤ (64 / 1000) ^ 2 * (mZ c S x j * ma x h j) := by
    calc _ = (kpi c * (rise c S x * load S x ^ 2)) * (kpi c * (rise c S x * (pz S x j * pz S x j))) * (Ja j * Ja j) := by ring
      _ ≤ (405 / 10 ^ 5 * h x ^ 2) * (kpi c * (rise c S x * (pz S x j * pz S x j))) * (Ja j * Ja j) := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right H.a3 Z0) (mul_self_nonneg _)
      _ = 405 / 10 ^ 5 * (mZ c S x j * ma x h j) := by unfold mZ ma; ring
      _ ≤ _ := mul_le_mul_of_nonneg_right (by norm_num) (mul_nonneg Z0 a0)
  have := yg 1 hh Z0 a0 (by norm_num) one_pos; linarith
theorem Ld_a (dv0 : ∀ m, dv j m = 0) : 39 / 10 * mA j ≤ kpi c * Ld c K S x j (Ja j) (Jda j) + (1 / 1000 * ms x h j + 5 / 1000 * md x h j + 138 / 1000 * ma x h j + 131 / 1000 * mZ c S x j + 255 / 1000 * mX c K x lam j) := by
  have kp0 := H.k0; have w2 := H.w2; have n0 := H.n0
  have m0 : 0 ≤ ∑ g, (K g).M x := Finset.sum_nonneg fun g _ => H.hM g
  have X0 : 0 ≤ mX c K x lam j := H.X0 _
  have Z0 : 0 ≤ mZ c S x j := mul_nonneg kp0.le (mul_nonneg H.hr (mul_self_nonneg _))
  have a0 : 0 ≤ ma x h j := mul_nonneg w2.le (mul_self_nonneg _)
  have b1 := H.t1 (fun i l => Js j i l) (Jda j) (sl S.n x) H.hdn
  have w1 := H.W1; have wp0 := mul_nonneg H.hW H.hP; have ww := H.W0
  have k1 := H.kW; have k2 := H.a1
  -- the push's terms, with either sign
  have ge : ∀ {u : ℝ} (g g' : ℝ) (m : ℝ), 0 ≤ m → |kpi c * u| ≤ m * (402 / 10 ^ 8 * h x ^ 2) → |kpi c * u * (g * g')| ≤ m * (201 / 10 ^ 8 * (h x ^ 2 * (g * g) + h x ^ 2 * (g' * g'))) := fun {u} g g' m hm hu => by
    have a : |g * g'| ≤ (g * g + g' * g') / 2 := by rw [abs_le]; constructor <;> nlinarith [sq_nonneg (g + g'), sq_nonneg (g - g')]
    rw [abs_mul]
    calc _ ≤ m * (402 / 10 ^ 8 * h x ^ 2) * ((g * g + g' * g') / 2) := mul_le_mul hu a (abs_nonneg _) (by positivity)
      _ = _ := by ring
  have q0 := H.kW0; have q1 := H.kWP0
  have c1 := ge (Ja j) (Ja j) 9 (by norm_num) (u := 5 * c.W (load S x) - 4 * (c.slope (load S x) * load S x)) (by rw [abs_le]; constructor <;> nlinarith)
  have c2 := ge (Jd j) (Ja j) 36 (by norm_num) (u := 20 * c.W (load S x) - 16 * (c.slope (load S x) * load S x)) (by rw [abs_le]; constructor <;> nlinarith)
  have b4 := push4 (j := j) H
  have B4 : |4 * (kpi c * (rise c S x * load S x) * (pz S x j * Ja j))| ≤ 4 * (32 / 1000 * (mZ c S x j + ma x h j)) := by rw [abs_mul, abs_of_nonneg (by norm_num : (0 : ℝ) ≤ 4)]; exact mul_le_mul_of_nonneg_left b4 (by norm_num)
  have b7 := H.t6 (pz S x j) (Ja j)
  have b10 := H.t10 (Jx j · ·) (Jda j)
  have b11 := H.t11 (Jx j · ·) (Ja j) (by norm_num : (0 : ℝ) ≤ 3011 / 10 ^ 6) _ H.cd
  have b12 := H.km (Jd j) (Ja j)
  have p4 := H.fn 4 (by norm_num); have p3 := H.fn 3 (by norm_num)
  rw [Ld_eq H dv0]
  exact coma (mul_nonneg w2.le (ss00 _)) (mul_nonneg w2.le (mul_self_nonneg _)) a0 (ss0 _ _) X0 Z0 b1 (fac (H.fm 4 (by norm_num)).1.le (H.fm 4 (by norm_num)).2 c1) (fac (by linarith [p3.1]) p3.2 c2) (fac (by linarith [p4.1]) p4.2 B4) (fac (by linarith [p4.1]) p4.2 b7) (fac H.u3.1.le H.u3.2 b10) b11 (fac H.u4.1.le H.u4.2 b12) (mul_nonneg (sq_nonneg _) (mul_nonneg (mul_nonneg kp0.le m0) (mul_self_nonneg _)))
end
end LCC14
