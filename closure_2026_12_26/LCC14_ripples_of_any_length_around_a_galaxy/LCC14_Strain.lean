import LCC14_Bow
import LCC14_Curve
/-! The push's part of the action to second order in the ripple's height, at one event: flux times slope, and the push's energy. -/
open MeasureTheory Set Filter Topology
open scoped RealInnerProductSpace
namespace LCC14
open LCC1 LCC2 LCC3
open LCC9 (stiff door dir)
open LCC10
variable (c : Par)

/-- the statement's `strain`, by bare values -/
noncomputable def strainR (c : Par) (n a f d : ℝ) (s : Shape) (P0 p : Space) : ℝ :=
  let v := dir P0; let P := ‖P0‖ / f ^ 4; let q := d / f
  let z := ⟪v, p⟫ / f ^ 4 + P * ((∑ i, ∑ j, s i j * v i * v j) / 2 - 4 * d / f); let y := (f ^ 4)⁻¹ • (p - ⟪v, p⟫ • v)
  let s1 := ∑ i, ∑ j, s i j * v i * v j; let s2 := ∑ i, ∑ j, s i j ^ 2
  f ^ 5 * (a * (5 * c.W P * q + c.slope P * z)
    + n * (10 * c.W P * q ^ 2 - c.W P * s2 / 4 + risen c P * z ^ 2 / 2
      + c.slope P * (‖y‖ ^ 2 / (2 * P) + (∑ i, ∑ j, s i j * v i * y j) + s1 * z / 2 + q * z + P * (2 * q * s1 - 3 / 8 * s1 ^ 2 + s2 / 4 - 6 * q ^ 2))))
/-- the flux's size squared in the shape 1 + r s -/
noncomputable def fs (s : Shape) (P0 p : Space) (r : ℝ) : ℝ := ∑ i, ∑ j, sheet s r i j * (P0 i + r * p i) * (P0 j + r * p j)
/-- the push's energy: N sqrt(h) W -/
noncomputable def bowed (c : Par) (n a f d : ℝ) (s : Shape) (P0 p : Space) (r : ℝ) : ℝ :=
  (f + r * d) ^ 5 * (n + r * a) * √(Matrix.of (sheet s r)).det * c.W (√(fs s P0 p r) / ((f + r * d) ^ 4 * √(Matrix.of (sheet s r)).det))

variable {ι : Type*} {A : Set ι} {n a f d : ι → ℝ} {s : ι → Shape} {P0 p : ι → Space} {B m : ℝ}
/-- evenly bounded, n and f evenly above zero, the shape symmetric without trace -/
structure Mild (A : Set ι) (n a f d : ι → ℝ) (s : ι → Shape) (P0 p : ι → Space) (B m : ℝ) : Prop where
  m0 : 0 < m
  bn : ∀ i ∈ A, |n i| ≤ B ∧ |a i| ≤ B ∧ |f i| ≤ B ∧ |d i| ≤ B
  low : ∀ i ∈ A, m ≤ n i ∧ m ≤ f i
  bs : ∀ i ∈ A, ‖s i‖ ≤ B
  sy : ∀ i ∈ A, ∀ a b, s i a b = s i b a
  tr : ∀ i ∈ A, ∑ a, s i a a = 0
  bP : ∀ i ∈ A, ‖P0 i‖ ≤ B ∧ ‖p i‖ ≤ B
lemma two_lin {u v : ι → ℝ} (hu : ∃ B, ∀ i ∈ A, |u i| ≤ B) (hv : ∃ B, ∀ i ∈ A, |v i| ≤ B) : Two A (fun i r => u i + r * v i) u v fun _ => 0 :=
  ((Two.const hu).add (Two.lin hv)).congr one_pos (fun _ _ _ _ => rfl) (fun _ _ => by ring) (fun _ _ => by ring) fun _ _ => by ring
lemma vabs (v : Space) (i : Fin 3) : |v i| ≤ ‖v‖ := by have := PiLp.norm_apply_le v i; simpa using this
lemma nsq (v : Space) : v 0 ^ 2 + v 1 ^ 2 + v 2 ^ 2 = ‖v‖ ^ 2 := by rw [EuclideanSpace.norm_sq_eq, Fin.sum_univ_three]; simp
lemma ip (v w : Space) : ⟪v, w⟫ = v 0 * w 0 + v 1 * w 1 + v 2 * w 2 := by rw [PiLp.inner_apply, Fin.sum_univ_three]; simp; ring

section
variable (T : Mild A n a f d s P0 p B m)
include T
lemma two_fs : Two A (fun i r => fs (s i) (P0 i) (p i) r) (fun i => ‖P0 i‖ ^ 2) (fun i => 2 * ⟪P0 i, p i⟫ + ∑ a, ∑ b, s i a b * P0 i a * P0 i b) fun i => ‖p i‖ ^ 2 + 2 * ∑ a, ∑ b, s i a b * P0 i a * p i b := by
  have sh : ∀ a b, Two A (fun i r => sheet (s i) r a b) (fun _ => if a = b then 1 else 0) (fun i => s i a b) fun _ => 0 := fun a b =>
    two_lin (u := fun _ => if a = b then 1 else 0) ⟨1, fun _ _ => by split_ifs <;> simp⟩ ⟨B, fun i hi => ent T.bs hi a b⟩
  have pp : ∀ a, Two A (fun i r => P0 i a + r * p i a) (fun i => P0 i a) (fun i => p i a) fun _ => 0 := fun a => two_lin ⟨B, fun i hi => (vabs _ a).trans (T.bP i hi).1⟩ ⟨B, fun i hi => (vabs _ a).trans (T.bP i hi).2⟩
  refine (Two.sum Finset.univ fun a _ => Two.sum Finset.univ fun b _ => ((sh a b).mul (pp a)).mul (pp b)).congr one_pos (fun _ _ _ _ => rfl) (fun i hi => ?_) (fun i hi => ?_) fun i hi => ?_
  · rw [← nsq]; simp [Fin.sum_univ_three]; ring
  · rw [ip]; simp only [Fin.sum_univ_three, Fin.isValue, reduceIte, Fin.reduceEq]; ring
  · rw [← nsq]; have z1 := T.sy i hi 1 0; have z2 := T.sy i hi 2 0; have z3 := T.sy i hi 2 1
    simp only [Fin.sum_univ_three, Fin.isValue, reduceIte, Fin.reduceEq, z1, z2, z3]; ring
lemma two_x : Two A (fun i r => f i + r * d i) f d fun _ => 0 := two_lin ⟨B, fun i hi => (T.bn i hi).2.2.1⟩ ⟨B, fun i hi => (T.bn i hi).2.2.2⟩
lemma two_m : Two A (fun i r => n i + r * a i) n a fun _ => 0 := two_lin ⟨B, fun i hi => (T.bn i hi).1⟩ ⟨B, fun i hi => (T.bn i hi).2.1⟩
lemma two_x4i : Two A (fun i r => ((f i + r * d i) ^ 4)⁻¹) (fun i => (f i ^ 4)⁻¹) (fun i => -(4 * d i / f i ^ 5)) fun i => 10 * d i ^ 2 / f i ^ 6 := by
  have x := two_x T
  have k := (((x.mul x).mul (x.mul x)).inv (m := m ^ 4) (pow_pos T.m0 4) fun i hi => by
    have := pow_le_pow_left₀ T.m0.le (T.low i hi).2 4; calc _ ≤ _ := this
      _ = _ := by ring)
  refine k.congr one_pos (fun i _ r _ => by ring) (fun i hi => by ring) (fun i hi => ?_) fun i hi => ?_ <;>
  · have := (T.m0.trans_le (T.low i hi).2).ne'; field_simp; ring
lemma two_ri : Two A (fun i r => (√(Matrix.of (sheet (s i) r)).det)⁻¹) (fun _ => 1) (fun _ => 0) fun i => sq2 (s i) / 4 :=
  ((two_root T.bs T.sy T.tr).inv one_pos fun _ _ => le_rfl).congr one_pos (fun _ _ _ _ => rfl) (fun _ _ => by simp) (fun _ _ => by simp) fun _ _ => by ring

/-- with no push for small heights the energy is nothing -/
lemma bowed_low {q : ℝ} (hq : q < door c) (hA : ∀ i ∈ A, ‖P0 i‖ / f i ^ 4 ≤ q) : Two A (fun i r => bowed c (n i) (a i) (f i) (d i) (s i) (P0 i) (p i) r) (fun i => f i ^ 5 * n i * c.W (‖P0 i‖ / f i ^ 4)) (fun i => 0) fun i => strainR c (n i) (a i) (f i) (d i) (s i) (P0 i) (p i) := by
  have x4 := two_x4i T; have ri := two_ri T
  -- the flux's size squared
  have k := (two_fs T).mul ((x4.mul x4).mul (ri.mul ri))
  obtain ⟨K, δ, K0, δ0, δ1, h⟩ := k.near
  obtain ⟨δ2, e0, hd⟩ := sheet_pos T.bs
  by_cases hne : A.Nonempty
  swap
  · rw [Set.not_nonempty_iff_eq_empty] at hne; subst hne; exact ⟨⟨0, 1, le_rfl, one_pos, le_rfl, by simp⟩, by simp⟩
  have q0 : 0 ≤ q := by obtain ⟨i, hi⟩ := hne; exact le_trans (div_nonneg (norm_nonneg _) (pow_nonneg (T.m0.le.trans (T.low i hi).2) 4)) (hA i hi)
  have gap : 0 < door c ^ 2 - q ^ 2 := by nlinarith
  have W0 : ∀ i ∈ A, c.W (‖P0 i‖ / f i ^ 4) = 0 ∧ c.slope (‖P0 i‖ / f i ^ 4) = 0 := fun i hi => ⟨LCC9.W_flat c ((hA i hi).trans hq.le), LCC9.slope_under c ((hA i hi).trans hq.le)⟩
  have z := Two.const (A := A) (a := fun _ => (0 : ℝ)) ⟨0, by simp⟩
  refine z.congr (d := min (min δ δ2) ((door c ^ 2 - q ^ 2) / (K + 1))) (lt_min (lt_min δ0 e0) (by positivity)) (fun i hi r hr => ?_) (fun i hi => by rw [(W0 i hi).1]; ring) (fun _ _ => rfl) fun i hi => ?_
  · have r1 : |r| ≤ δ := hr.trans ((min_le_left _ _).trans (min_le_left _ _)); have r2 : |r| ≤ δ2 := hr.trans ((min_le_left _ _).trans (min_le_right _ _)); have r3 := hr.trans (min_le_right _ _)
    have t := ((h i hi).2.2 r r1).2.1
    have b1 : K * |r| ≤ door c ^ 2 - q ^ 2 := by
      calc _ ≤ (K + 1) * ((door c ^ 2 - q ^ 2) / (K + 1)) := mul_le_mul (by linarith) r3 (abs_nonneg _) (by positivity)
        _ = _ := by field_simp
    have b2 : ‖P0 i‖ ^ 2 * ((f i ^ 4)⁻¹ * (f i ^ 4)⁻¹ * (1 * 1)) ≤ q ^ 2 := by
      calc _ = (‖P0 i‖ / f i ^ 4) ^ 2 := by ring
        _ ≤ _ := pow_le_pow_left₀ (div_nonneg (norm_nonneg _) (pow_nonneg (T.m0.le.trans (T.low i hi).2) 4)) (hA i hi) 2
    have t2 := (le_abs_self _).trans t
    set D := (Matrix.of (sheet (s i) r)).det with hD
    have D0 := hd i hi r r2
    have X0 : 0 < (f i + r * d i) ^ 4 * √D ∨ (f i + r * d i) ^ 4 * √D = 0 := by
      rcases (by positivity : 0 ≤ (f i + r * d i) ^ 4 * √D).lt_or_eq with h | h
      · exact .inl h
      · exact .inr h.symm
    have small : √(fs (s i) (P0 i) (p i) r) / ((f i + r * d i) ^ 4 * √D) ≤ door c := by
      rcases X0 with X0 | X0
      · refine (le_abs_self _).trans (abs_le_of_sq_le_sq ?_ (LCC9.door_pos c).le)
        rcases le_total 0 (fs (s i) (P0 i) (p i) r) with g | g
        · rw [div_pow, Real.sq_sqrt g]
          calc _ = fs (s i) (P0 i) (p i) r * (((f i + r * d i) ^ 4)⁻¹ * ((f i + r * d i) ^ 4)⁻¹ * ((√D)⁻¹ * (√D)⁻¹)) := by rw [div_eq_mul_inv]; congr 1; generalize (f i + r * d i) ^ 4 = X4; generalize √D = X5; rw [mul_pow, mul_inv]; ring
            _ ≤ _ := by linarith
        · rw [Real.sqrt_eq_zero_of_nonpos g]; simp only [zero_div]; nlinarith [sq_nonneg (door c)]
      · rw [X0, div_zero]; exact (LCC9.door_pos c).le
    unfold bowed; rw [← hD, LCC9.W_flat c small, mul_zero]
  · obtain ⟨w0, w1⟩ := W0 i hi
    unfold strainR risen; simp only [w0, w1, reduceIte]; ring
/-- where the flux is no less than q the push is smooth enough -/
lemma bowed_high (h1 : c.D0 < 1) {q : ℝ} (hq : 0 < q) (hA : ∀ i ∈ A, q ≤ ‖P0 i‖ / f i ^ 4) (hd : ∀ i ∈ A, ‖P0 i‖ / f i ^ 4 ≠ door c) (he : ∀ i ∈ A, c.slope (‖P0 i‖ / f i ^ 4) ≠ c.edge) :
    ∃ b, Two A (fun i r => bowed c (n i) (a i) (f i) (d i) (s i) (P0 i) (p i) r) (fun i => f i ^ 5 * n i * c.W (‖P0 i‖ / f i ^ 4)) b fun i => strainR c (n i) (a i) (f i) (d i) (s i) (P0 i) (p i) := by
  have x := two_x T; have m1 := two_m T; have x4 := two_x4i T; have ri := two_ri T; have ro := two_root T.bs T.sy T.tr
  have k := ((two_fs T).mul ((x4.mul x4).mul (ri.mul ri))).sqrt (m := q ^ 2) (pow_pos hq 2) fun i hi => by
    calc _ ≤ (‖P0 i‖ / f i ^ 4) ^ 2 := pow_le_pow_left₀ hq.le (hA i hi) 2
      _ = _ := by ring
  have f0 : ∀ i ∈ A, 0 < f i := fun i hi => T.m0.trans_le (T.low i hi).2
  have P1 : ∀ i ∈ A, √(‖P0 i‖ ^ 2 * ((f i ^ 4)⁻¹ * (f i ^ 4)⁻¹ * (1 * 1))) = ‖P0 i‖ / f i ^ 4 := fun i hi => by
    rw [show ‖P0 i‖ ^ 2 * ((f i ^ 4)⁻¹ * (f i ^ 4)⁻¹ * (1 * 1)) = (‖P0 i‖ / f i ^ 4) ^ 2 by ring]; exact Real.sqrt_sq (div_nonneg (norm_nonneg _) (pow_nonneg (f0 i hi).le 4))
  have w := k.W c h1 (fun i hi => by rw [P1 i hi]; exact hd i hi) fun i hi => by rw [P1 i hi]; exact he i hi
  have x5 := (x.mul x).mul ((x.mul x).mul x)
  obtain ⟨δ2, e0, hD⟩ := sheet_pos T.bs
  obtain ⟨K, δ, K0, δ0, δ1, h⟩ := x.near
  refine ⟨_, (((x5.mul m1).mul ro).mul w).congr (d := min δ2 (min δ (m / (K + 1)))) (lt_min e0 (lt_min δ0 (div_pos T.m0 (by positivity)))) (fun i hi r hr => ?_) (fun i hi => ?_) (fun _ _ => rfl) fun i hi => ?_⟩
  · have r2 := hr.trans (min_le_left _ _)
    have D0 := hD i hi r r2
    have xp : 0 ≤ f i + r * d i := by
      have t := ((h i hi).2.2 r (hr.trans ((min_le_right _ _).trans (min_le_left _ _)))).2.1
      have r3 := hr.trans ((min_le_right _ _).trans (min_le_right _ _))
      have : K * |r| ≤ m := by
        calc _ ≤ (K + 1) * (m / (K + 1)) := mul_le_mul (by linarith) r3 (abs_nonneg _) (by positivity)
          _ = m := by field_simp
      have t1 := (abs_le.1 t).1; have := (T.low i hi).2; linarith
    unfold bowed
    have e : √(fs (s i) (P0 i) (p i) r) / ((f i + r * d i) ^ 4 * √(Matrix.of (sheet (s i) r)).det) = √(fs (s i) (P0 i) (p i) r * (((f i + r * d i) ^ 4)⁻¹ * ((f i + r * d i) ^ 4)⁻¹ * ((√(Matrix.of (sheet (s i) r)).det)⁻¹ * (√(Matrix.of (sheet (s i) r)).det)⁻¹))) := by
      set X := (f i + r * d i) ^ 4 * √(Matrix.of (sheet (s i) r)).det
      have X0 : 0 ≤ X := mul_nonneg (pow_nonneg xp 4) (Real.sqrt_nonneg _)
      rw [show ((f i + r * d i) ^ 4)⁻¹ * ((f i + r * d i) ^ 4)⁻¹ * ((√(Matrix.of (sheet (s i) r)).det)⁻¹ * (√(Matrix.of (sheet (s i) r)).det)⁻¹) = (X⁻¹) ^ 2 by simp only [X, mul_inv]; ring]
      rw [Real.sqrt_mul' _ (sq_nonneg _), Real.sqrt_sq (inv_nonneg.2 X0), div_eq_mul_inv]
    rw [e]; ring
  · rw [P1 i hi]; ring
  · -- the second order, told along the flux
    have fi := f0 i hi
    have P0' : 0 < ‖P0 i‖ := by
      have := hq.trans_le (hA i hi); by_contra h; rw [le_antisymm (not_lt.1 h) (norm_nonneg _), zero_div] at this; exact lt_irrefl _ this
    rw [P1 i hi]
    set ρ := ‖P0 i‖ with hρ
    have v1 : P0 i = ρ • dir (P0 i) := by unfold dir; rw [smul_smul, mul_inv_cancel₀ P0'.ne', one_smul]
    have u1 : ‖dir (P0 i)‖ = 1 := by unfold dir; rw [norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ P0'.ne']
    unfold strainR
    generalize dir (P0 i) = v at v1 u1 ⊢
    have i1 : ⟪P0 i, p i⟫ = ρ * ⟪v, p i⟫ := (congrArg (fun z : Space => ⟪z, p i⟫) v1).trans (real_inner_smul_left _ _ _)
    have cf : ∀ a, P0 i a = ρ * v a := fun a => by have := congrArg (fun z : Space => z a) v1; simpa using this
    have i2 : ∑ a, ∑ b, s i a b * P0 i a * P0 i b = ρ ^ 2 * ∑ a, ∑ b, s i a b * v a * v b := by simp only [cf, Finset.mul_sum]; exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
    have i3 : ∑ a, ∑ b, s i a b * P0 i a * p i b = ρ * ∑ a, ∑ b, s i a b * v a * p i b := by simp only [cf, Finset.mul_sum]; exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
    have i4 : ‖(f i ^ 4)⁻¹ • (p i - ⟪v, p i⟫ • v)‖ ^ 2 = (f i ^ 4)⁻¹ ^ 2 * (‖p i‖ ^ 2 - ⟪v, p i⟫ ^ 2) := by
      rw [norm_smul, mul_pow, norm_sub_sq_real, norm_smul, u1, real_inner_smul_right, real_inner_comm, Real.norm_eq_abs, Real.norm_eq_abs, sq_abs, mul_one, sq_abs]; ring
    have i5 : ∑ a, ∑ b, s i a b * v a * ((f i ^ 4)⁻¹ • (p i - ⟪v, p i⟫ • v)) b = (f i ^ 4)⁻¹ * (∑ a, ∑ b, s i a b * v a * p i b - ⟪v, p i⟫ * ∑ a, ∑ b, s i a b * v a * v b) := by
      simp only [PiLp.smul_apply, PiLp.sub_apply, smul_eq_mul, Finset.mul_sum, ← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
    simp only [i1, i2, i3, i4, i5]
    have e2 : ∑ a, ∑ b, s i a b ^ 2 = sq2 (s i) := rfl
    simp only [e2, ← hρ]
    generalize ⟪v, p i⟫ = π; generalize ∑ a, ∑ b, s i a b * v a * v b = s1; generalize ∑ a, ∑ b, s i a b * v a * p i b = sp; generalize sq2 (s i) = s2; generalize ‖p i‖ = pp
    generalize c.W (ρ / f i ^ 4) = W0; generalize c.slope (ρ / f i ^ 4) = W1; generalize risen c (ρ / f i ^ 4) = W2
    generalize n i = n; generalize a i = a; generalize d i = d; generalize f i = f at fi ⊢
    have := fi.ne'; have := P0'.ne'
    field_simp; ring
/-- THE PUSH'S PART TO SECOND ORDER -/
theorem two_bowed (h1 : c.D0 < 1) (hd : ∀ i ∈ A, ‖P0 i‖ / f i ^ 4 ≠ door c) (he : ∀ i ∈ A, c.slope (‖P0 i‖ / f i ^ 4) ≠ c.edge) :
    ∃ b, Two A (fun i r => bowed c (n i) (a i) (f i) (d i) (s i) (P0 i) (p i) r) (fun i => f i ^ 5 * n i * c.W (‖P0 i‖ / f i ^ 4)) b fun i => strainR c (n i) (a i) (f i) (d i) (s i) (P0 i) (p i) := by
  classical
  have dp := LCC9.door_pos c
  have sub : ∀ A' ⊆ A, Mild A' n a f d s P0 p B m := fun A' h => ⟨T.m0, fun i hi => T.bn i (h hi), fun i hi => T.low i (h hi), fun i hi => T.bs i (h hi), fun i hi => T.sy i (h hi), fun i hi => T.tr i (h hi), fun i hi => T.bP i (h hi)⟩
  set A1 := {i ∈ A | ‖P0 i‖ / f i ^ 4 < door c / 2} with hA1; set A2 := {i ∈ A | ¬ ‖P0 i‖ / f i ^ 4 < door c / 2} with hA2
  have k1 := bowed_low c (sub A1 (sep_subset _ _)) (q := door c / 2) (by linarith) fun i hi => hi.2.le
  obtain ⟨b, k2⟩ := bowed_high c (sub A2 (sep_subset _ _)) h1 (q := door c / 2) (by linarith) (fun i hi => not_lt.1 hi.2) (fun i hi => hd i hi.1) fun i hi => he i hi.1
  refine ⟨fun i => if ‖P0 i‖ / f i ^ 4 < door c / 2 then 0 else b i, ?_⟩
  have u : A = A1 ∪ A2 := by ext i; simp only [hA1, hA2, mem_union, mem_ofPred_eq]; tauto
  rw [u]
  exact (k1.congr one_pos (fun _ _ _ _ => rfl) (fun _ _ => rfl) (fun i hi => (ite_eq_left hi.2).symm) fun _ _ => rfl).union (k2.congr one_pos (fun _ _ _ _ => rfl) (fun _ _ => rfl) (fun i hi => (ite_eq_right hi.2).symm) fun _ _ => rfl)
end
end LCC14
