import LCC14_Conf
import LCC11_Point
/-! Gravity's part at one event, to second order in the ripple's height, for a shape x^4 (1 + r s): curvature with the clock's slope, and the bending. Here every field is told by its bare values and slopes at the event. -/
open MeasureTheory Set Filter Topology
namespace LCC14
open LCC1 LCC2 LCC3
open LCC10

/-- r^2 times a function that is continuous at r = 0 wherever the event's values can be -/
lemma Two.cont {ι P : Type*} [TopologicalSpace P] {A : Set ι} {K : Set P} (hK : IsCompact K) {Φ : P × ℝ → ℝ} (h : ∀ p ∈ K, ContinuousAt Φ (p, 0)) {j : ι → P} (hj : ∀ i ∈ A, j i ∈ K) :
    Two A (fun i r => r ^ 2 * Φ (j i, r)) (fun _ => 0) (fun _ => 0) fun i => Φ (j i, 0) := by
  refine Two.sq ?_ fun i hi => ?_
  · -- one bound for all, near r = 0
    have b : ∀ p ∈ K, ∃ t ∈ 𝓝[K] p, ∃ M δ : ℝ, 0 < δ ∧ ∀ q ∈ t, ∀ r, |r| ≤ δ → |Φ (q, r)| ≤ M := fun p hp => by
      have k := (h p hp).abs.eventually (gt_mem_nhds (lt_add_one |Φ (p, 0)|))
      rw [nhds_prod_eq, eventually_prod_iff] at k
      obtain ⟨pa, ha, pb, hb, k⟩ := k
      obtain ⟨δ, d0, hδ⟩ := Metric.eventually_nhds_iff.1 hb
      refine ⟨{q | pa q}, mem_nhdsWithin_of_mem_nhds ha, |Φ (p, 0)| + 1, δ / 2, by positivity, fun q hq r hr => le_of_lt (k hq (hδ ?_))⟩
      rw [Real.dist_eq, sub_zero]; linarith
    obtain ⟨M, δ, d0, k⟩ : ∃ M δ : ℝ, 0 < δ ∧ ∀ q ∈ K, ∀ r, |r| ≤ δ → |Φ (q, r)| ≤ M := by
      refine hK.induction_on (p := fun t => ∃ M δ : ℝ, 0 < δ ∧ ∀ q ∈ t, ∀ r, |r| ≤ δ → |Φ (q, r)| ≤ M) ⟨0, 1, one_pos, by simp⟩ (fun s t st ⟨M, δ, d, k⟩ => ⟨M, δ, d, fun q hq => k q (st hq)⟩) (fun s t ⟨M, δ, d, k⟩ ⟨M', δ', d', k'⟩ => ⟨max M M', min δ δ', lt_min d d', fun q hq r hr => ?_⟩) b
      rcases hq with hq | hq
      · exact (k q hq r (hr.trans (min_le_left _ _))).trans (le_max_left _ _)
      · exact (k' q hq r (hr.trans (min_le_right _ _))).trans (le_max_right _ _)
    exact ⟨M, δ, d0, fun i hi r hr => k _ (hj i hi) r hr⟩
  · have k := (h _ (hj i hi)).comp (x := (0 : ℝ)) (f := fun r : ℝ => (j i, r)) (by fun_prop)
    exact k.tendsto.mono_left nhdsWithin_le_nhds

/-! ### the shape 1 + r s -/
/-- 1 on the diagonal, and r s -/
def sheet (s : Shape) (r : ℝ) : Shape := fun i j => (if i = j then 1 else 0) + r * s i j
section
variable {s : Shape} {r : ℝ}
lemma sheet_det (s : Shape) (r : ℝ) : (Matrix.of (sheet s r)).det = 1 + r * (∑ i, s i i) + r ^ 2 * (s 0 0 * s 1 1 + s 0 0 * s 2 2 + s 1 1 * s 2 2 - s 0 1 * s 1 0 - s 0 2 * s 2 0 - s 1 2 * s 2 1) + r ^ 3 * (Matrix.of s).det := by
  simp only [Matrix.det_fin_three, Matrix.of_apply, sheet, Fin.sum_univ_three]; simp; ring
lemma sheet_det_cont : Continuous fun p : Shape × ℝ => (Matrix.of (sheet p.1 p.2)).det := by
  simp only [Matrix.det_fin_three, Matrix.of_apply, sheet]; fun_prop
lemma sheet_zero (s : Shape) : sheet s 0 = fun i j => if i = j then 1 else 0 := by funext i j; simp [sheet]
lemma sheet_det0 (s : Shape) : (Matrix.of (sheet s 0)).det = 1 := by rw [sheet_det]; simp
lemma sheet_symm (hs : ∀ i j, s i j = s j i) (i j : Fin 3) : sheet s r i j = sheet s r j i := by unfold sheet; rw [hs i j]; simp only [eq_comm]
/-- its inverse is continuous -/
lemma qi_cont {X : Type*} [TopologicalSpace X] {h : X → Shape} {x : X} (hh : ContinuousAt h x) (hd : (Matrix.of (h x)).det ≠ 0) : ContinuousAt (fun x => qi (h x)) x := by
  have c1 : ContinuousAt (fun x => Matrix.of (h x)) x := hh
  have k : ContinuousAt (fun x => (Matrix.of (h x))⁻¹) x := by
    simp only [Matrix.inv_def]
    have c2 : ContinuousAt (fun x => (Matrix.of (h x)).det) x := (Continuous.matrix_det continuous_id).continuousAt.comp c1
    have c3 : ContinuousAt (fun x => (Matrix.of (h x)).adjugate) x := (Continuous.matrix_adjugate continuous_id).continuousAt.comp c1
    have c4 : ContinuousAt (fun x => Ring.inverse (Matrix.of (h x)).det) x := by simp only [Ring.inverse_eq_inv']; exact c2.inv₀ hd
    exact c4.smul c3
  exact k
lemma sheet_cont : Continuous fun p : Shape × ℝ => sheet p.1 p.2 := by unfold sheet; fun_prop
lemma qsheet_cont (s : Shape) : ContinuousAt (fun p : Shape × ℝ => qi (sheet p.1 p.2)) (s, 0) := qi_cont sheet_cont.continuousAt (by rw [sheet_det0]; exact one_ne_zero)
lemma qi_one : qi (fun i j => if i = j then 1 else 0) = fun i j => if i = j then 1 else 0 := by
  funext i j; unfold qi
  have : (Matrix.of fun i j : Fin 3 => if i = j then (1 : ℝ) else 0) = 1 := by ext i j; rw [Matrix.of_apply, Matrix.one_apply]
  rw [this, inv_one, Matrix.one_apply]
/-- the inverse, two steps on -/
lemma qsheet (hs : ∀ i j, s i j = s j i) (hd : 0 < (Matrix.of (sheet s r)).det) (i j : Fin 3) :
    qi (sheet s r) i j = (if i = j then 1 else 0) + r * -s i j + r ^ 2 * ∑ m, ∑ n, s i m * s m n * qi (sheet s r) n j := by
  have H := qi_inv hd
  have k : ∀ i j, qi (sheet s r) i j = (if i = j then 1 else 0) - r * ∑ n, s i n * qi (sheet s r) n j := fun i j => by
    have := H.at i j
    rw [← this]; unfold sheet; simp only [Fin.sum_univ_three]; fin_cases i <;> simp <;> ring
  have k1 : ∑ m, s i m * qi (sheet s r) m j = s i j - r * ∑ m, ∑ n, s i m * s m n * qi (sheet s r) n j := by
    have : ∀ m, s i m * qi (sheet s r) m j = s i m * (if m = j then 1 else 0) - r * ∑ n, s i m * s m n * qi (sheet s r) n j := fun m => by
      conv_lhs => rw [k m j]
      rw [mul_sub, Finset.mul_sum, Finset.mul_sum, Finset.mul_sum]; congr 1; exact Finset.sum_congr rfl fun n _ => by ring
    simp only [this, Finset.sum_sub_distrib, ← Finset.mul_sum]; simp
  rw [k i j, k1]; ring
end

variable {ι : Type*} {A : Set ι}
section
variable {s : ι → Shape} {B : ℝ} (hB : ∀ i ∈ A, ‖s i‖ ≤ B) (hs : ∀ i ∈ A, ∀ a b, s i a b = s i b a) (ht : ∀ i ∈ A, ∑ a, s i a a = 0)
include hB
lemma ball_c : IsCompact (Metric.closedBall (0 : Shape) B) ∧ ∀ i ∈ A, s i ∈ Metric.closedBall (0 : Shape) B := ⟨isCompact_closedBall _ _, fun i hi => by simpa using hB i hi⟩
lemma ent {i : ι} (hi : i ∈ A) (a b : Fin 3) : |s i a b| ≤ B := ((norm_le_pi_norm (s i a) b).trans (norm_le_pi_norm (s i) a)).trans (hB i hi)
/-- its volume stays above zero, evenly -/
lemma sheet_pos : ∃ δ, 0 < δ ∧ ∀ i ∈ A, ∀ r, |r| ≤ δ → 0 < (Matrix.of (sheet (s i) r)).det := by
  have k := (ball_c hB).1.mem_prod_nhdsSet_of_forall (l := 𝓝 (0 : ℝ)) (s := {q : ℝ × Shape | 0 < (Matrix.of (sheet q.2 q.1)).det}) fun s _ => by
    have c := (sheet_det_cont.comp (continuous_swap (X := ℝ) (Y := Shape))).continuousAt (x := ((0 : ℝ), s))
    have := c.eventually (lt_mem_nhds (show (0 : ℝ) < _ from by simp only [Function.comp_apply, Prod.swap_prod_mk]; rw [sheet_det0]; exact one_pos))
    rw [← nhds_prod_eq]; exact this
  have k' : ∀ᶠ r in 𝓝 (0 : ℝ), ∀ᶠ s in 𝓝ˢ (Metric.closedBall (0 : Shape) B), 0 < (Matrix.of (sheet s r)).det := (Filter.eventually_iff.2 k).curry
  obtain ⟨δ, d0, hδ⟩ := Metric.eventually_nhds_iff.1 k'
  exact ⟨δ / 2, by positivity, fun i hi r hr => (hδ (by rw [Real.dist_eq, sub_zero]; linarith)).self_of_nhdsSet _ ((ball_c hB).2 i hi)⟩
include hs
/-- sizes squared -/
def sq2 (s : Shape) : ℝ := ∑ i, ∑ j, s i j ^ 2
lemma two_q (a b : Fin 3) : Two A (fun i r => qi (sheet (s i) r) a b) (fun _ => if a = b then 1 else 0) (fun i => -s i a b) fun i => ∑ m, s i a m * s i m b := by
  obtain ⟨δ, d0, hδ⟩ := sheet_pos hB
  have c := Two.cont (Φ := fun p : Shape × ℝ => ∑ m, ∑ n, p.1 a m * p.1 m n * qi (sheet p.1 p.2) n b) (ball_c hB).1 (fun p _ => by
    have q := fun n => (continuousAt_pi.1 (continuousAt_pi.1 (qsheet_cont p) n) b)
    refine tendsto_finsetSum _ fun m _ => tendsto_finsetSum _ fun n _ => ContinuousAt.mul (f := fun p : Shape × ℝ => p.1 a m * p.1 m n) (by fun_prop) (q n)) (ball_c hB).2
  have k := ((Two.const (A := A) (a := fun _ => if a = b then (1 : ℝ) else 0) ⟨1, fun _ _ => by split_ifs <;> simp⟩).add (Two.lin (b := fun i => -s i a b) ⟨B, fun i hi => by rw [abs_neg]; exact ent hB hi a b⟩)).add c
  refine k.congr d0 (fun i hi r hr => qsheet (hs i hi) (hδ i hi r hr) a b) (fun _ _ => by ring) (fun _ _ => by ring) fun i _ => ?_
  simp only [sheet_zero, qi_one]; simp
include ht
lemma two_root : Two A (fun i r => √(Matrix.of (sheet (s i) r)).det) (fun _ => 1) (fun _ => 0) fun i => -sq2 (s i) / 4 := by
  have c := Two.cont (Φ := fun p : Shape × ℝ => (p.1 0 0 * p.1 1 1 + p.1 0 0 * p.1 2 2 + p.1 1 1 * p.1 2 2 - p.1 0 1 * p.1 1 0 - p.1 0 2 * p.1 2 0 - p.1 1 2 * p.1 2 1) + p.2 * (Matrix.of p.1).det)
    (ball_c hB).1 (fun p _ => by simp only [Matrix.det_fin_three, Matrix.of_apply]; fun_prop) (ball_c hB).2
  have d : Two A (fun i r => (Matrix.of (sheet (s i) r)).det) (fun _ => 1) (fun _ => 0) fun i => -sq2 (s i) / 2 := by
    refine ((Two.const (A := A) (a := fun _ => (1 : ℝ)) ⟨1, by simp⟩).add c).congr one_pos (fun i hi r _ => ?_) (fun _ _ => by ring) (fun _ _ => by ring) fun i hi => ?_
    · rw [sheet_det, ht i hi]; ring
    · have t := ht i hi
      have e1 := hs i hi 1 0; have e2 := hs i hi 2 0; have e3 := hs i hi 2 1
      rw [Fin.sum_univ_three] at t
      have : s i 2 2 = -s i 0 0 - s i 1 1 := by linarith
      simp only [zero_mul, add_zero, zero_add, sq2, Fin.sum_univ_three, e1, e2, e3, this]; ring
  refine (d.sqrt one_pos fun _ _ => le_rfl).congr one_pos (fun _ _ _ _ => rfl) (fun _ _ => Real.sqrt_one) (fun _ _ => by simp) fun i _ => by rw [Real.sqrt_one]; ring
end

/-! ### curvature and the clock's slope -/
/-- the values the curvature reads: clock's rate times size and its ripple; the size and its ripple; their slopes; the shape's ripple and its slopes -/
structure Jet where
  (n a f d : ℝ)
  (dn da df dd : Fin 3 → ℝ)
  s : Shape
  ds : Fin 3 → Shape
/-- the second order, as in the statement -/
noncomputable def bentR (j : Jet) : ℝ :=
  8 * ∑ i, j.dd i * j.da i - 8 * ∑ i, ∑ k, j.s i k * (j.dn i * j.dd k + j.da i * j.df k)
  + 8 * ∑ i, ∑ k, ((∑ m, j.s i m * j.s m k) - one i k (∑ m, ∑ q, j.s m q ^ 2) / 4) * j.dn i * j.df k
  + j.n * j.f * ∑ m, ∑ i, ∑ k, (-(j.ds m i k ^ 2) / 4 + j.ds m i k * j.ds i m k / 2)
  - ∑ m, (j.dn m * j.d + j.n * j.dd m + j.df m * j.a + j.f * j.da m) * ∑ i, j.ds i i m
  + ∑ m, (j.dn m * j.f + j.n * j.df m) * ∑ i, ∑ k, (j.s i k * j.ds i m k - j.s i k * j.ds m i k + j.s m i * j.ds k k i)
/-- evenly bounded, shapes symmetric without trace -/
structure Tame (A : Set ι) (j : ι → Jet) (B : ℝ) : Prop where
  n : ∀ i ∈ A, |(j i).n| ≤ B ∧ |(j i).a| ≤ B ∧ |(j i).f| ≤ B ∧ |(j i).d| ≤ B
  dn : ∀ i ∈ A, ∀ m, |(j i).dn m| ≤ B ∧ |(j i).da m| ≤ B ∧ |(j i).df m| ≤ B ∧ |(j i).dd m| ≤ B
  s : ∀ i ∈ A, ‖(j i).s‖ ≤ B
  ds : ∀ i ∈ A, ‖(j i).ds‖ ≤ B
  sy : ∀ i ∈ A, ∀ a b, (j i).s a b = (j i).s b a
  dsy : ∀ i ∈ A, ∀ m a b, (j i).ds m a b = (j i).ds m b a
  tr : ∀ i ∈ A, ∑ a, (j i).s a a = 0
  dtr : ∀ i ∈ A, ∀ m, ∑ a, (j i).ds m a a = 0

/-- one half of three slopes -/
noncomputable def tri (ds : Fin 3 → Shape) (l a b : Fin 3) : ℝ := 1 / 2 * (ds a l b + ds b l a - ds l a b)
lemma ga_tri (q : Shape) (ds : Fin 3 → Shape) (r : ℝ) (k a b : Fin 3) : ga q (Fin.cons 0 fun m => r • ds m) k a b = ∑ l, q k l * (r * tri ds l a b) := by
  unfold ga tri; simp only [Fin.cons_succ, Pi.smul_apply, smul_eq_mul, Finset.mul_sum]; exact Finset.sum_congr rfl fun l _ => by ring
lemma L3_pull (q : Shape) (ds : Fin 3 → Shape) (r : ℝ) : L3 q (Fin.cons 0 fun m => r • ds m) = r ^ 2 * L3 q (Fin.cons 0 ds) := by
  have e : ∀ k a b, ga q (Fin.cons 0 fun m => r • ds m) k a b = r * ga q (Fin.cons 0 ds) k a b := fun k a b => by
    have := ga_tri q ds 1 k a b; simp only [one_smul, one_mul] at this; rw [ga_tri, show (Fin.cons 0 ds : Fin 4 → Shape) = Fin.cons 0 fun m => ds m from rfl, this, Finset.mul_sum]; exact Finset.sum_congr rfl fun l _ => by ring
  unfold L3; simp only [e, Finset.mul_sum]
  exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
lemma ds_ent {ds : Fin 3 → Shape} {B : ℝ} (h : ‖ds‖ ≤ B) (m a b : Fin 3) : |ds m a b| ≤ B := (((norm_le_pi_norm (ds m a) b).trans (norm_le_pi_norm (ds m) a)).trans (norm_le_pi_norm ds m)).trans h
lemma tri_ent {ds : Fin 3 → Shape} {B : ℝ} (h : ‖ds‖ ≤ B) (l a b : Fin 3) : |tri ds l a b| ≤ 2 * B := by
  have h1 := abs_le.1 (ds_ent h a l b); have h2 := abs_le.1 (ds_ent h b l a); have h3 := abs_le.1 (ds_ent h l a b)
  unfold tri; rw [abs_le]; constructor <;> linarith

section
variable {j : ι → Jet} {B : ℝ} (T : Tame A j B)
include T
/-- the shape's own curvature by first slopes -/
lemma two_L3 : Two A (fun i r => L3 (qi (sheet (j i).s r)) (Fin.cons 0 fun m => r • (j i).ds m)) (fun _ => 0) (fun _ => 0) fun i => ∑ m, ∑ a, ∑ b, (-((j i).ds m a b ^ 2) / 4 + (j i).ds m a b * (j i).ds a m b / 2) := by
  have hc : IsCompact (Metric.closedBall (0 : Shape × (Fin 3 → Shape)) B) := isCompact_closedBall _ _
  have k := Two.cont (A := A) (Φ := fun p : (Shape × (Fin 3 → Shape)) × ℝ => L3 (qi (sheet p.1.1 p.2)) (Fin.cons 0 p.1.2)) (j := fun i => ((j i).s, (j i).ds)) hc (fun p _ => by
    have q : ∀ a b, ContinuousAt (fun p : (Shape × (Fin 3 → Shape)) × ℝ => qi (sheet p.1.1 p.2) a b) (p, 0) := fun a b => by
      have := ContinuousAt.comp (g := fun p : Shape × ℝ => qi (sheet p.1 p.2)) (f := fun p : (Shape × (Fin 3 → Shape)) × ℝ => (p.1.1, p.2)) (x := (p, 0)) (qsheet_cont p.1) (by fun_prop)
      exact continuousAt_pi.1 (continuousAt_pi.1 this a) b
    have g : ∀ k a b, ContinuousAt (fun p : (Shape × (Fin 3 → Shape)) × ℝ => ga (qi (sheet p.1.1 p.2)) (Fin.cons 0 p.1.2) k a b) (p, 0) := fun k a b => by
      unfold ga; simp only [Fin.cons_succ]
      exact continuousAt_const.mul (tendsto_finsetSum _ fun l _ => (q k l).mul (by fun_prop))
    unfold L3
    exact tendsto_finsetSum _ fun a _ => tendsto_finsetSum _ fun b _ => tendsto_finsetSum _ fun c _ => tendsto_finsetSum _ fun d _ => (q a b).mul (((g c a d).mul (g d b c)).sub ((g c a b).mul (g d c d)))) (fun i hi => by
      rw [mem_closedBall_zero_iff, Prod.norm_def]; exact max_le (T.s i hi) (T.ds i hi))
  refine k.congr one_pos (fun i _ r _ => L3_pull _ _ r) (fun _ _ => rfl) (fun _ _ => rfl) fun i hi => ?_
  simp only [sheet_zero, qi_one]
  have e := LCC11.L3_id (T.dsy i hi)
  have t := T.dtr i hi
  have h1 : (id3 : Shape) = fun i j => if i = j then 1 else 0 := rfl
  rw [← h1, e]; unfold LCC11.warpS
  have t' : ∀ m, (j i).ds m 2 2 = -(j i).ds m 0 0 - (j i).ds m 1 1 := fun m => by have := t m; rw [Fin.sum_univ_three] at this; linarith
  have y := T.dsy i hi
  have y1 := fun m => y m 1 0; have y2 := fun m => y m 2 0; have y3 := fun m => y m 2 1
  simp only [Fin.sum_univ_three, y1, y2, y3, t']; ring
/-- what the clock's slope meets -/
lemma two_Fl (k : Fin 3) : Two A (fun i r => Fl (qi (sheet (j i).s r)) (Fin.cons 0 fun m => r • (j i).ds m) k) (fun _ => 0) (fun i => ∑ a, (j i).ds a a k)
    fun i => -∑ a, ∑ b, ((j i).s a b * (j i).ds a k b - (j i).s a b * (j i).ds k a b + (j i).s k a * (j i).ds b b a) := by
  have q := fun a b => two_q T.s T.sy a b
  have g : ∀ k a b, Two A (fun i r => ga (qi (sheet (j i).s r)) (Fin.cons 0 fun m => r • (j i).ds m) k a b) _ _ _ := fun k a b =>
    (Two.sum Finset.univ fun l _ => (q k l).mul (Two.lin (A := A) (b := fun i => tri (j i).ds l a b) ⟨2 * B, fun i hi => tri_ent (T.ds i hi) l a b⟩)).congr one_pos (fun i _ r _ => ga_tri _ _ r k a b) (fun _ _ => rfl) (fun _ _ => rfl) fun _ _ => rfl
  have t := (Two.sum Finset.univ fun a _ => Two.sum Finset.univ fun b _ => (q a b).mul (g k a b)).sub (Two.sum Finset.univ fun b _ => (q k b).mul (Two.sum Finset.univ fun l _ => g l b l))
  refine t.congr one_pos (fun _ _ _ _ => rfl) (fun i hi => by simp) (fun i hi => ?_) fun i hi => ?_ <;>
  · have t' : ∀ m, (j i).ds m 2 2 = -(j i).ds m 0 0 - (j i).ds m 1 1 := fun m => by have := T.dtr i hi m; rw [Fin.sum_univ_three] at this; linarith
    have y1 := fun m => T.dsy i hi m 1 0; have y2 := fun m => T.dsy i hi m 2 0; have y3 := fun m => T.dsy i hi m 2 1
    have z1 := T.sy i hi 1 0; have z2 := T.sy i hi 2 0; have z3 := T.sy i hi 2 1
    have z4 : (j i).s 2 2 = -(j i).s 0 0 - (j i).s 1 1 := by have := T.tr i hi; rw [Fin.sum_univ_three] at this; linarith
    fin_cases k <;> simp [Fin.sum_univ_three, tri, y1, y2, y3, t', z1, z2, z3, z4] <;> ring

/-- the slices' curvature and the clock's slope for the shape x^4 (1 + r s) and the clock's rate m/x, x = f + r d, m = n + r a -/
noncomputable def curved (j : Jet) (r : ℝ) : ℝ :=
  √(Matrix.of (sheet j.s r)).det * (8 * (∑ i, ∑ k, qi (sheet j.s r) i k * (j.df i + r * j.dd i) * (j.dn k + r * j.da k)) + (j.n + r * j.a) * (j.f + r * j.d) * L3 (qi (sheet j.s r)) (Fin.cons 0 fun m => r • j.ds m)
    - ∑ i, ((j.n + r * j.a) * (j.df i + r * j.dd i) + (j.f + r * j.d) * (j.dn i + r * j.da i)) * Fl (qi (sheet j.s r)) (Fin.cons 0 fun m => r • j.ds m) i)
theorem two_curved : ∃ a b, Two A (fun i r => curved (j i) r) a b fun i => bentR (j i) := by
  have li : ∀ {u v : ι → ℝ}, (∀ i ∈ A, |u i| ≤ B) → (∀ i ∈ A, |v i| ≤ B) → Two A (fun i r => u i + r * v i) u v fun _ => 0 := fun hu hv =>
    ((Two.const ⟨B, hu⟩).add (Two.lin ⟨B, hv⟩)).congr one_pos (fun _ _ _ _ => rfl) (fun _ _ => by ring) (fun _ _ => by ring) fun _ _ => by ring
  have tm := li (fun i hi => (T.n i hi).1) (fun i hi => (T.n i hi).2.1)
  have tx := li (fun i hi => (T.n i hi).2.2.1) (fun i hi => (T.n i hi).2.2.2)
  have tdm := fun m => li (fun i hi => (T.dn i hi m).1) (fun i hi => (T.dn i hi m).2.1)
  have tdx := fun m => li (fun i hi => (T.dn i hi m).2.2.1) (fun i hi => (T.dn i hi m).2.2.2)
  have q := fun a b => two_q T.s T.sy a b
  have k := (two_root T.s T.sy T.tr).mul ((((Two.sum Finset.univ fun a _ => Two.sum Finset.univ fun b _ => ((q a b).mul (tdx a)).mul (tdm b)).cmul 8).add ((tm.mul tx).mul (two_L3 T))).sub (Two.sum Finset.univ fun a _ => ((tm.mul (tdx a)).add (tx.mul (tdm a))).mul (two_Fl T a)))
  refine ⟨_, _, k.congr one_pos (fun _ _ _ _ => rfl) (fun _ _ => rfl) (fun _ _ => rfl) fun i hi => ?_⟩
  have z1 := T.sy i hi 1 0; have z2 := T.sy i hi 2 0; have z3 := T.sy i hi 2 1
  unfold bentR
  generalize (∑ m, ∑ a, ∑ b, (-((j i).ds m a b ^ 2) / 4 + (j i).ds m a b * (j i).ds a m b / 2)) = L
  generalize hF : (fun k => ∑ a, (j i).ds a a k) = F
  generalize hE : (fun k => ∑ a, ∑ b, ((j i).s a b * (j i).ds a k b - (j i).s a b * (j i).ds k a b + (j i).s k a * (j i).ds b b a)) = E
  have hF' : ∀ k, ∑ a, (j i).ds a a k = F k := fun k => congrFun hF k
  have hE' : ∀ k, ∑ a, ∑ b, ((j i).s a b * (j i).ds a k b - (j i).s a b * (j i).ds k a b + (j i).s k a * (j i).ds b b a) = E k := fun k => congrFun hE k
  simp only [hF', hE', sq2, LCC10.one]
  have fac : ∑ m, (((j i).n * (j i).dd m + (j i).a * (j i).df m + ((j i).f * (j i).da m + (j i).d * (j i).dn m)) * F m) = ∑ m, ((j i).dn m * (j i).d + (j i).n * (j i).dd m + (j i).df m * (j i).a + (j i).f * (j i).da m) * F m := Finset.sum_congr rfl fun m _ => by ring
  simp only [Fin.sum_univ_three, z1, z2, z3, Fin.isValue, reduceIte, Fin.reduceEq]; ring
end
end LCC14
