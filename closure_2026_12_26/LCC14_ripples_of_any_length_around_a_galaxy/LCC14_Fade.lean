import LCC14_Vary
import LCC14_Slice
/-! Around a weak galaxy the ripple's action fades as 1/r^4. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix)
set_option linter.unusedSectionVars false
variable {k : ℕ} {c : Par} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G X : Rip k} {e : Event} {t ep la : ℝ} {h : Space → ℝ} {m : ℕ}

/-! ### the galaxy's own fields -/
lemma De.plc' {F : Space → ℝ} (hm : Measurable fun x : (Zᶜ : Set Space) => F x) {B : ℝ} (h : ∀ x ∉ Z, |F x| ≤ B / (1 + ‖x‖) ^ m) : De Z J m fun e => F (place e) where
  meas := by
    have φ : Measurable fun e : {e : Event // e 0 ∈ J ∧ place e ∉ Z} => (⟨place e, e.2.2⟩ : (Zᶜ : Set Space)) := (place_cd.continuous.measurable.comp measurable_subtype_coe).subtype_mk
    exact hm.comp φ
  time x _ := by simp only [place_pt]; exact continuousOn_const
  bd _ _ _ := ⟨|B|, abs_nonneg _, fun p _ hz => (h _ hz).trans (by have := one_far (place p); gcongr; exact le_abs_self B)⟩
/-- zero outside a bounded piece, bounded there: fades as fast as one likes -/
lemma De.lump {F : Space → ℝ} (hm : Measurable fun x : (Zᶜ : Set Space) => F x) {R B : ℝ} (z : ∀ x, R ≤ ‖x‖ → F x = 0) (b : ∀ x ∉ Z, ‖x‖ < R → |F x| ≤ B) (m : ℕ) : De Z J m fun e => F (place e) := by
  refine De.plc' hm (B := |B| * (1 + |R|) ^ m) fun x hx => ?_
  have p := one_far x
  by_cases hR : R ≤ ‖x‖
  · rw [z x hR, abs_zero]; positivity
  · rw [le_div_iff₀ (by positivity)]
    exact mul_le_mul ((b x hx (not_le.1 hR)).trans (le_abs_self B)) (pow_le_pow_left₀ p.le (by linarith [le_abs_self R, not_le.1 hR]) m) (by positivity) (abs_nonneg _)

structure Env (c : Par) (K : Fin k → Kind) (S : Rest) (Z : Set Space) : Prop where
  home : Home c K S Z
  n1 : ∀ x, 1 / 2 ≤ S.n x ∧ S.n x ≤ 2
  f1 : ∀ x, 1 / 2 ≤ S.f x ∧ S.f x ≤ 2
  far : ∃ B : ℝ, ∀ x, ‖gradient S.n x‖ ≤ B / (1 + ‖x‖) ^ 2 ∧ ‖gradient S.f x‖ ≤ B / (1 + ‖x‖) ^ 2 ∧ ‖S.P x‖ ≤ B / (1 + ‖x‖) ^ 2
lemma Weak.env (W : Weak c K S Z h ep la) : Env c K S Z where
  home := W.home
  n1 x := by have := abs_le.1 (W.n x).1; have := W.ep1; constructor <;> linarith [(abs_le.1 (W.n x).1).1, (abs_le.1 (W.n x).1).2]
  f1 x := by have := W.ep1; constructor <;> linarith [(abs_le.1 (W.f x).1).1, (abs_le.1 (W.f x).1).2]
  far := W.far

lemma sl_le (F : Space → ℝ) (x : Space) (i : Fin 3) : |sl F x i| ≤ ‖gradient F x‖ := by
  rw [grad_norm]; have := (fderiv ℝ F x).le_opNorm (EuclideanSpace.single i 1); simpa [sl] using this
lemma grad_norm_eq (F : Space → ℝ) (x : Space) : ‖gradient F x‖ = ‖fderiv ℝ F x‖ := grad_norm F x

namespace Env
variable (E : Env c K S Z)
include E
lemma cn : Continuous S.n := continuous_iff_continuousAt.2 fun x => (E.home.n.at_rest x).1.diff.continuousAt
lemma cf : Continuous S.f := continuous_iff_continuousAt.2 fun x => (E.home.f.at_rest x).1.diff.continuousAt
lemma n0 (x) : 0 < S.n x := E.home.n0 x
lemma f0 (x) : 0 < S.f x := E.home.f0 x
lemma dn : De Z J 0 fun e => S.n (place e) := De.plc E.cn.measurable (B := 2) fun x _ => by rw [abs_of_pos (E.n0 x)]; simpa using (E.n1 x).2
lemma df : De Z J 0 fun e => S.f (place e) := De.plc E.cf.measurable (B := 2) fun x _ => by rw [abs_of_pos (E.f0 x)]; simpa using (E.f1 x).2
lemma dni : De Z J 0 fun e => (S.n (place e))⁻¹ := De.plc (F := fun x => (S.n x)⁻¹) E.cn.measurable.inv (B := 2) fun x _ => by
  rw [abs_of_pos (inv_pos.2 (E.n0 x)), pow_zero, div_one]; exact inv_le_of_inv_le₀ two_pos (by linarith [(E.n1 x).1])
lemma dfi : De Z J 0 fun e => (S.f (place e))⁻¹ := De.plc (F := fun x => (S.f x)⁻¹) E.cf.measurable.inv (B := 2) fun x _ => by
  rw [abs_of_pos (inv_pos.2 (E.f0 x)), pow_zero, div_one]; exact inv_le_of_inv_le₀ two_pos (by linarith [(E.f1 x).1])
lemma dsn (i) : De Z J 2 fun e => sl S.n (place e) i := by
  obtain ⟨B, b⟩ := E.far; exact De.plc (F := fun x => sl S.n x i) (measurable_fderiv_apply_const ℝ _ _) fun x _ => (sl_le _ _ _).trans (b x).1
lemma dsf (i) : De Z J 2 fun e => sl S.f (place e) i := by
  obtain ⟨B, b⟩ := E.far; exact De.plc (F := fun x => sl S.f x i) (measurable_fderiv_apply_const ℝ _ _) fun x _ => (sl_le _ _ _).trans (b x).2.1
/-- jumps at Z are no matter -/
lemma mjump {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] [MeasurableSpace F] [BorelSpace F] {V : Space → F} (hV : Jump Z univ fun e => V (place e)) : Measurable fun x : (Zᶜ : Set Space) => V x := by
  refine (continuous_iff_continuousAt.2 fun x => ?_).measurable
  have a := (hV.1 (emb x.1) trivial (by rw [place_emb]; exact x.2)).continuousAt
  have b : ContinuousAt (fun x : (Zᶜ : Set Space) => emb x.1) x := (emb.continuous.comp continuous_subtype_val).continuousAt
  have := ContinuousAt.comp (f := fun x : (Zᶜ : Set Space) => emb x.1) (g := fun e => V (place e)) a b
  exact this.congr (.of_forall fun y => by simp only [Function.comp, place_emb])
lemma mP : Measurable fun x : (Zᶜ : Set Space) => S.P x := E.mjump E.home.P
lemma dP (i) : De Z J 2 fun e => S.P (place e) i := by
  obtain ⟨B, b⟩ := E.far; exact De.plc' (F := fun x => S.P x i) ((at3 i).continuous.measurable.comp E.mP) fun x _ => (vabs _ i).trans (b x).2.2
lemma ddir (i) : De Z J 0 fun e => dir (S.P (place e)) i := by
  have : Measurable fun x : (Zᶜ : Set Space) => dir (S.P x) := by unfold LCC9.dir; exact E.mP.norm.inv.smul E.mP
  refine De.plc' (F := fun x => dir (S.P x) i) ((at3 i).continuous.measurable.comp this) (B := 1) fun x _ => (vabs _ i).trans ?_
  unfold LCC9.dir; rw [norm_smul, norm_inv, norm_norm]; simpa using inv_mul_le_one
lemma mload : Measurable fun x : (Zᶜ : Set Space) => load S x := by unfold load; exact E.mP.norm.div ((E.cf.measurable.comp measurable_subtype_coe).pow_const 4)
lemma load0 (x) : 0 ≤ load S x := div_nonneg (norm_nonneg _) (by have := E.f0 x; positivity)
lemma load_far : ∃ B, 0 ≤ B ∧ ∀ x, load S x ≤ B / (1 + ‖x‖) ^ 2 := by
  obtain ⟨B, b⟩ := E.far
  have B0 : 0 ≤ B := by have := (norm_nonneg _).trans (b 0).2.2; simpa using this
  refine ⟨16 * B, by positivity, fun x => ?_⟩
  have p := one_far x; have f := E.f0 x
  unfold load; rw [div_le_iff₀ (by positivity)]
  have : (1 / 2 : ℝ) ^ 4 ≤ S.f x ^ 4 := pow_le_pow_left₀ (by norm_num) (E.f1 x).1 4
  calc _ ≤ B / (1 + ‖x‖) ^ 2 := (b x).2.2
    _ = 16 * B / (1 + ‖x‖) ^ 2 * (1 / 2) ^ 4 := by ring
    _ ≤ _ := by gcongr
/-- what depends on the flux alone and is nothing below the threshold -/
lemma dpush {φ : ℝ → ℝ} (mφ : Measurable φ) (z : ∀ p ≤ door c, φ p = 0) (b : ∀ B, ∃ M, ∀ p, 0 ≤ p → p ≤ B → |φ p| ≤ M) (m : ℕ) : De Z J m fun e => φ (load S (place e)) := by
  obtain ⟨B, B0, l⟩ := E.load_far
  obtain ⟨M, hM⟩ := b B
  have d0 : 0 < door c := by have := c.ha; have := c.h0; have := c.hG; unfold LCC9.door; positivity
  refine De.lump (F := fun x => φ (load S x)) (mφ.comp E.mload) (R := B / door c) (B := M) (fun x hx => z _ ((l x).trans ?_)) (fun x _ _ => hM _ (E.load0 x) ((l x).trans ?_)) m
  · have p := one_far x
    rw [div_le_iff₀ (by positivity)]
    rw [div_le_iff₀ d0] at hx
    have : ‖x‖ ≤ (1 + ‖x‖) ^ 2 := by nlinarith [norm_nonneg x]
    calc _ ≤ ‖x‖ * door c := hx
      _ ≤ (1 + ‖x‖) ^ 2 * door c := by gcongr
      _ = _ := mul_comm _ _
  · exact div_le_self B0 (one_le_pow₀ (by linarith [norm_nonneg x]))
lemma slope_door {p : ℝ} (hp : p ≤ door c) : c.slope p = 0 := c.slope_low (by
  have := c.hG; have := c.ha; have := Real.pi_pos
  unfold LCC9.door at hp; unfold Par.k; rw [le_div_iff₀ (by positivity)] at hp
  rw [div_mul_eq_mul_div, div_le_iff₀ c.ha]; linarith)
lemma slope_big (B : ℝ) : ∃ M, ∀ p, 0 ≤ p → p ≤ B → |c.slope p| ≤ M := ⟨c.slope B, fun p _ hp => by rw [abs_of_nonneg (c.slope_nonneg p)]; exact c.slope_mono hp⟩
lemma dslope (m) : De Z J m fun e => c.slope (load S (place e)) := E.dpush c.slope_cont.measurable (fun p hp => E.slope_door hp) E.slope_big m
lemma W_low {p : ℝ} (h0 : 0 ≤ p) (hp : p ≤ door c) : c.W p = 0 := by
  unfold Par.W; refine intervalIntegral.integral_zero_ae (.of_forall fun s hs => E.slope_door ?_)
  rw [uIoc_of_le h0] at hs; exact hs.2.trans hp
lemma dW (m) : De Z J m fun e => c.W (load S (place e)) := by
  have cW : Continuous c.W := continuous_iff_continuousAt.2 fun p => (c.W_deriv p).continuousAt
  have := E.dpush (J := J) (φ := fun p => c.W (max p 0)) (cW.comp (continuous_id.max continuous_const)).measurable (fun p hp => E.W_low (le_max_right _ _) (max_le hp (by have := c.ha; have := c.h0; have := c.hG; unfold LCC9.door; positivity))) (fun B => by
    obtain ⟨M, hM⟩ := (isCompact_Icc (a := (0 : ℝ)) (b := B)).exists_bound_of_continuousOn cW.continuousOn
    exact ⟨M, fun p h0 hB => by rw [max_eq_left h0]; exact hM p ⟨h0, hB⟩⟩) m
  exact this.congr fun e _ _ => by rw [max_eq_left (E.load0 _)]
lemma stiff_le (s : ℝ) : 0 < stiff c s ∧ stiff c s ≤ 4 * Real.pi * c.G / c.eps := by
  have := c.hG; have := c.he; have := Real.pi_pos
  have q : 0 ≤ (if c.edge < s then (c.a0 / (c.a0 + s)) ^ 2 else 0) := by split_ifs <;> positivity
  unfold LCC9.stiff
  exact ⟨by positivity, div_le_div_of_nonneg_left (by positivity) c.he (by linarith)⟩
lemma drise (m) : De Z J m fun e => rise c S (place e) := by
  refine E.dpush (φ := fun p => if c.slope p = 0 then 0 else stiff c (c.slope p)) ?_ (fun p hp => by rw [E.slope_door hp]; simp) (fun B => ⟨4 * Real.pi * c.G / c.eps, fun p _ _ => ?_⟩) m
  · have ms := c.slope_cont.measurable
    refine Measurable.ite (ms (measurableSet_singleton 0)) measurable_const ?_
    unfold LCC9.stiff
    exact measurable_const.div ((Measurable.ite (measurableSet_lt measurable_const ms) ((measurable_const.div (measurable_const.add ms)).pow_const 2) measurable_const).add measurable_const)
  · split_ifs
    · have := c.hG; have := c.he; rw [abs_zero]; positivity
    · rw [abs_of_pos (E.stiff_le _).1]; exact (E.stiff_le _).2
lemma dsol (m) : De Z J m fun e => c.slope (load S (place e)) / (2 * load S (place e)) := by
  have d0 : 0 < door c := by have := c.ha; have := c.h0; have := c.hG; unfold LCC9.door; positivity
  refine E.dpush (φ := fun p => c.slope p / (2 * p)) (c.slope_cont.measurable.div (measurable_const.mul measurable_id)) (fun p hp => by rw [E.slope_door hp, zero_div]) (fun B => ?_) m
  obtain ⟨M, hM⟩ := E.slope_big B
  refine ⟨|M| / (2 * door c), fun p h0 hB => ?_⟩
  by_cases hp : p ≤ door c
  · rw [E.slope_door hp]; simp; positivity
  · have p0 := d0.trans (not_le.1 hp)
    rw [abs_div, abs_of_pos (by linarith : 0 < 2 * p)]
    exact div_le_div₀ (abs_nonneg _) ((hM p h0 hB).trans (le_abs_self M)) (by positivity) (by linarith [not_le.1 hp])
lemma dload : De Z J 2 fun e => load S (place e) := by
  obtain ⟨B, _, b⟩ := E.load_far; exact De.plc' E.mload fun x _ => by rw [abs_of_nonneg (E.load0 x)]; exact b x
/-- matter -/
lemma lumpy {F : Space → ℝ} (hF : Jump Z univ fun e => F (place e)) {R : ℝ} (z : ∀ x, R ≤ ‖x‖ → F x = 0) (m) : De Z J m fun e => F (place e) := by
  obtain ⟨B, b⟩ := hF.2 (emb '' Metric.closedBall 0 R) (fun _ _ => trivial) ((isCompact_closedBall _ _).image emb.continuous)
  refine De.lump (E.mjump hF) z (B := B) (fun x _ hx => ?_) m
  have : ‖F (place (emb x))‖ ≤ B := b (emb x) ⟨x, by simpa using hx.le, rfl⟩
  rwa [place_emb] at this
lemma dM (j m) : De Z J m fun e => (K j).M (place e) := by obtain ⟨R, hR⟩ := E.home.ends; exact E.lumpy (E.home.M j) (fun x hx => (hR j x hx).1) m
lemma dm (j m) : De Z J m fun e => (K j).m (place e) := by obtain ⟨R, hR⟩ := E.home.ends; exact E.lumpy (E.home.m j) (fun x hx => (hR j x hx).2) m
end Env
end LCC14
