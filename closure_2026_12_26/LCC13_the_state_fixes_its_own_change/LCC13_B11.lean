import LCC13_B10
/-! Tools for what is lost: sizes of vectors under two shapes; a function's change with one of its two arguments. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13.Lim
set_option linter.unusedVariables false
open LCC1 LCC2 LCC3
open LCC4 (D_near emb along_emb spot_emb emb_norm)
open LCC9 (Glued cube cube_compact door)
open LCC10 hiding Same Bump
open LCC11 (hold hold_self hold_cd hold_s hold_0)

lemma form_nonneg {h : Shape} (H : Real3 h) (x : Fin 3 → ℝ) : 0 ≤ ∑ a, ∑ b, h a b * x a * x b := by
  have := H.posSemidef.dotProduct_mulVec_nonneg x
  refine this.trans_eq ?_
  simp only [dotProduct, Matrix.mulVec, Pi.star_apply, star_trivial, Finset.mul_sum, Matrix.of_apply]
  exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by ring
lemma sq_nn {h : Shape} (H : Real3 h) (P : Space) : 0 ≤ LCC13.sq h P := form_nonneg H fun i => P i
/-- a vector's part is no longer than the vector -/
lemma coord {h : Shape} (H : Real3 h) (P : Space) (i : Fin 3) : P i ^ 2 ≤ qi h i i * LCC13.sq h P := by
  have hs := real_symm H
  have hq : ∀ l m, ∑ j, h l j * qi h j m = if l = m then 1 else 0 := fun l m => by
    have := congrFun (congrFun (qi_inv (real_det H)) l) m; rwa [Matrix.mul_apply, Matrix.one_apply] at this
  have k : ∀ r : ℝ, 0 ≤ qi h i i * (r * r) + (-2 * P i) * r + LCC13.sq h P := fun r => by
    refine (form_nonneg H fun a => P a - r * qi h a i).trans_eq ?_
    have e1 : ∑ a, ∑ b, h a b * qi h a i * P b = P i := by
      rw [Finset.sum_comm]
      have : ∀ b, ∑ a, h a b * qi h a i * P b = (if b = i then 1 else 0) * P b := fun b => by rw [← hq b i, Finset.sum_mul]; exact Finset.sum_congr rfl fun a _ => by rw [hs a b]
      simp [this]
    have e2 : ∑ a, ∑ b, h a b * P a * qi h b i = P i := by
      have : ∀ a, ∑ b, h a b * P a * qi h b i = (if a = i then 1 else 0) * P a := fun a => by rw [← hq a i, Finset.sum_mul]; exact Finset.sum_congr rfl fun b _ => by ring
      simp [this]
    have e3 : ∑ a, ∑ b, h a b * qi h a i * qi h b i = qi h i i := by
      have : ∀ a, ∑ b, h a b * qi h a i * qi h b i = (if a = i then 1 else 0) * qi h a i := fun a => by rw [← hq a i, Finset.sum_mul]; exact Finset.sum_congr rfl fun b _ => by ring
      simp [this]
    have e : ∑ a, ∑ b, h a b * (P a - r * qi h a i) * (P b - r * qi h b i) = LCC13.sq h P - r * (∑ a, ∑ b, h a b * qi h a i * P b) - r * (∑ a, ∑ b, h a b * P a * qi h b i) + r ^ 2 * ∑ a, ∑ b, h a b * qi h a i * qi h b i := by
      unfold LCC13.sq; simp only [Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => by ring
    rw [e, e1, e2, e3]; ring
  have d := discrim_le_zero k; unfold discrim at d; nlinarith
/-- two numbers whose squares are near are near -/
lemma gap {x y K : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) (hK : 0 ≤ K) (h : |x ^ 2 - y ^ 2| ≤ K * y ^ 2) : |x - y| ≤ K * y := by
  rcases hy.eq_or_lt with z | z
  · subst z; have : x ^ 2 ≤ 0 := by have := le_abs_self (x ^ 2 - 0 ^ 2); nlinarith
    have : x = 0 := by nlinarith
    simp [this]
  · have e : |x ^ 2 - y ^ 2| = |x - y| * (x + y) := by rw [← abs_of_pos (by linarith : 0 < x + y), ← abs_mul]; congr 1; ring
    rw [e] at h
    refine le_of_mul_le_mul_right (h.trans ?_) (by linarith : 0 < x + y)
    nlinarith [mul_nonneg (mul_nonneg hK hy) hx]
/-- a small change B of the shape, against the size under another shape -/
lemma small_form {h B : Shape} (H : Real3 h) (P : Space) {b q : ℝ} (hB : ∀ i j, |B i j| ≤ b) (hq : ∀ i, qi h i i ≤ q) : |LCC13.sq B P| ≤ 9 * b * q * LCC13.sq h P := by
  have s0 := sq_nn H P
  have b0 : 0 ≤ b := (abs_nonneg _).trans (hB 0 0)
  have c : ∀ i, P i ^ 2 ≤ q * LCC13.sq h P := fun i => (coord H P i).trans (mul_le_mul_of_nonneg_right (hq i) s0)
  have t : ∀ i j, |B i j * P i * P j| ≤ b * (q * LCC13.sq h P) := fun i j => by
    rw [mul_assoc, abs_mul]
    refine mul_le_mul (hB i j) ?_ (abs_nonneg _) b0
    rw [abs_le]; constructor <;> nlinarith [c i, c j, sq_nonneg (P i - P j), sq_nonneg (P i + P j)]
  have u : |LCC13.sq B P| ≤ ∑ i : Fin 3, ∑ j : Fin 3, b * (q * LCC13.sq h P) := (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun i _ => (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j _ => t i j))
  refine u.trans_eq ?_; simp; ring
lemma ord_fst {Φ : ℝ × ℝ → ℝ} {a a' b : Event → ℝ} {a0 b0 κ : ℝ} {n : ℕ} {e : Event} (h : ContDiffAt ℝ 1 Φ (a0, b0)) (ha : Tendsto a (nr e) (𝓝 a0)) (ha' : Tendsto a' (nr e) (𝓝 a0)) (hb : Tendsto b (nr e) (𝓝 b0)) (k : Ord n e (fun z => a' z - a z) κ) :
    Ord n e (fun z => Φ (a' z, b z) - Φ (a z, b z)) (κ * fderiv ℝ Φ (a0, b0) (1, 0)) := by
  have s : HasStrictFDerivAt Φ (fderiv ℝ Φ (a0, b0)) (a0, b0) := h.hasStrictFDerivAt (by simp)
  have l := s.isLittleO.comp_tendsto (((ha'.prodMk_nhds hb)).prodMk_nhds (ha.prodMk_nhds hb))
  have l2 : (fun z => Φ (a' z, b z) - Φ (a z, b z) - (a' z - a z) * fderiv ℝ Φ (a0, b0) (1, 0)) =o[nr e] fun z => (z 0 - e 0) ^ n := by
    refine (l.congr_left fun z => ?_).trans_isBigO (Asymptotics.IsBigO.of_bound (|κ| + 1) (k.bound.mono fun z hz => ?_))
    · have q : ((a' z, b z) - (a z, b z) : ℝ × ℝ) = (a' z - a z) • ((1 : ℝ), (0 : ℝ)) := by simp
      simp only [Function.comp_apply]; rw [q, map_smul]; rfl
    · have q : ((a' z, b z) - (a z, b z) : ℝ × ℝ) = (a' z - a z, 0) := by simp
      simp only [Function.comp_apply]; rw [q, Prod.norm_def, norm_zero, max_eq_left (norm_nonneg _), Real.norm_eq_abs, norm_pow, Real.norm_eq_abs]; exact hz
  have o : Ord n e (fun z => Φ (a' z, b z) - Φ (a z, b z) - (a' z - a z) * fderiv ℝ Φ (a0, b0) (1, 0)) 0 := ⟨l2.tendsto_div_nhds_zero⟩
  exact ((o.add (k.mul (ord_const (fderiv ℝ Φ (a0, b0) (1, 0)) e) (l := n) (by omega))).eq fun z => by ring).val (by ring)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ} {e : Event}
lemma slope_pos (c : Par) {p : ℝ} (h : door c < p) : 0 < c.slope p := by
  have := LCC9.steep c le_rfl h.le; rw [LCC9.slope_door, sub_zero] at this
  obtain ⟨hG, ha, h0, he, hpi⟩ := LCC9.pars c
  exact lt_of_lt_of_le (mul_pos (by positivity) (sub_pos.2 h)) this
namespace Pr
variable (P : Pr w K J A t S S') (he : e 0 = t)
include P
/-- the shapes, less lam^2, part to the second order only -/
lemma oB (he : e 0 = t) (i j : Fin 3) : ∃ b, Ord 2 e (fun z => S'.h z i j - lam S S' t z ^ 2 * S.h z i j) b := by
  have o := ord2 ((P.M'.h2 (P.mem he) i j).sub (P.M.h2 (P.mem he) i j))
  have hh : ContDiffAt ℝ 1 (fun z => S.h (hold t z) i j) e := (up1 (P.M.h2 (e := hold t e) P.ht i j)).comp e (((hold_cd t).contDiffAt).of_le (by simp))
  have o1 := ord1 ((up1 (P.M.h2 (P.mem he) i j)).sub hh) fun z hz => by
    show S.h z i j - S.h (hold t z) i j = 0
    rw [show hold t z = z by rw [← he, ← hz, hold_self], sub_self]
  have T := ord0 (P.tau_c1 e).continuousAt
  have h := ord0 (P.M.h2 (P.mem he) i j).continuousAt
  have s := ord_s e
  refine ⟨_, ((o.sub (((s.mul T (l := 1)).con 2).mul o1 (l := 2))).sub (((s.mul T (l := 1)).mul (s.mul T (l := 1)) (l := 2)).mul h (l := 2))).congr (.of_forall fun z => ?_)⟩
  have h0 : hold (e 0) z 0 = t := he
  have a : D 0 (fun x => S'.h x i j - S.h x i j) (hold (e 0) z) = 2 * tau S S' t z * S.h (hold t z) i j := by
    refine (D_sub ((P.M'.h2 (P.mem h0) i j).differentiableAt (by simp)) ((P.M.h2 (P.mem h0) i j).differentiableAt (by simp)) 0).trans ?_
    rw [shape_change P.M P.M' P.ht P.s P.T h0 i j, ← tau_at h0, tau_hold he, he]
  rw [a, P.eh h0]; unfold lam; rw [he]; ring
omit P in
lemma len_p {S : Story k} (M : Motion w K J A S) (z : Event) : len (S.F.g z) (S.F.P z) = S.p z := by unfold len Story.p LCC13.sq; simp only [M.gss]
/-- where the one push pulls, the fluxes are one -/
lemma flux_same (he : e 0 = t) (h : S.pull w e ≠ 0) : S'.F.P e = S.F.P e ∧ door (w.par (S.F.mu e)) < S.p e := by
  have d : door (w.par (S.F.mu e)) < S.p e := by
    by_contra x; exact h (LCC9.slope_under _ (not_lt.1 x))
  exact ⟨P.T.flux e he (by rw [len_p P.M]; exact d), d⟩
/-- where it does not, the other does not either -/
lemma pull_none (he : e 0 = t) (h : S.pull w e = 0) : S'.pull w e = 0 := by
  by_contra x
  have p0 : 0 < S'.p e := by
    by_contra y; exact x (LCC9.slope_under _ ((not_lt.1 y).trans (LCC9.door_pos _).le))
  have a : ∀ i : Fin 3, ∑ l, S'.h e i l * S'.F.P e l = 0 := fun i => by
    have q := push_eq P.oJ P.hA P.hK P.M (P.mem he) i
    have q' := push_eq P.oJ P.hA P.hK P.M' (P.mem he) i
    rw [h, zero_div, zero_mul, mul_zero] at q
    rw [P.edY he, q] at q'
    have n := (P.M'.N.2 e (P.mem he)).ne'
    rcases mul_eq_zero.1 q'.symm with u | u
    · exact absurd u n
    · exact (mul_eq_zero.1 u).resolve_left (div_ne_zero x p0.ne')
  have b : LCC13.sq (S'.h e) (S'.F.P e) = 0 := by
    have : LCC13.sq (S'.h e) (S'.F.P e) = ∑ i, S'.F.P e i * ∑ l, S'.h e i l * S'.F.P e l := by
      unfold LCC13.sq; simp only [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
    rw [this]; simp only [a]; simp
  have : S'.p e = 0 := by unfold Story.p; rw [b, Real.sqrt_zero]
  linarith
lemma par_mu (he : e 0 = t) : S'.F.mu e = S.F.mu e := P.emu he
end Pr
end LCC13.Lim
