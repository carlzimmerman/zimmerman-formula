import LCC2_Near
import LCC2_Weak
/-! U4: the slow limit of the relativistic action. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC2
open LCC1

/-! ### scaling -/
lemma slope_far (c : Par) {s : ℝ} (hs : 0 < s) (p : ℝ) : (LCC2.far c s hs).slope (s * p) = s * c.slope p := by
  have := c.ha
  change s * c.a0 * push c.D0 c.eps (4 * Real.pi * c.G * (s * p) / (s * c.a0)) = _
  rw [show 4 * Real.pi * c.G * (s * p) / (s * c.a0) = 4 * Real.pi * c.G * p / c.a0 by field_simp]
  unfold Par.slope; ring

lemma W_far (c : Par) {s : ℝ} (hs : 0 < s) (p : ℝ) : (LCC2.far c s hs).W (s * p) = s ^ 2 * c.W p := by
  unfold Par.W
  have := intervalIntegral.smul_integral_comp_mul_left (a := 0) (b := p) (f := (LCC2.far c s hs).slope) s
  rw [mul_zero] at this
  rw [← this]; simp only [slope_far, intervalIntegral.integral_const_mul, smul_eq_mul]; ring

lemma len_smul (g : Tab) {s : ℝ} (hs : 0 < s) (P : Space) : len g (s • P) = s * len g P := by
  have : ∑ i : Fin 3, ∑ j : Fin 3, g i.succ j.succ * (s • P) i * (s • P) j = s ^ 2 * ∑ i : Fin 3, ∑ j : Fin 3, g i.succ j.succ * P i * P j := by
    simp only [Finset.mul_sum, PiLp.smul_apply, smul_eq_mul]
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
  rw [len, this, Real.sqrt_mul (sq_nonneg s), Real.sqrt_sq hs.le]; rfl

lemma still_far (h : Space → Tab) (s : ℝ) (x : Space) : still (fun z => eta + s • h z) x = s • still h x := by
  rw [← still_smul]
  funext c a b
  refine Fin.cases rfl (fun i => ?_) c
  change fderiv ℝ (fun z => eta a b + (s • h z) a b) x _ = fderiv ℝ (fun z => (s • h z) a b) x _
  rw [fderiv_const_add]

lemma grad_far (y : Space → ℝ) (s : ℝ) (x : Space) : gradient (fun z => s * y z) x = s • gradient y x := by
  have := fd_smul s y x
  simp only [smul_eq_mul] at this
  simp only [gradient, this, map_smul]

variable (c : Par) (n : Num) (rb rc u : Space → ℝ)

lemma relAt_eq {s : ℝ} (hs : 0 < s) (F : Fields) (x : Space) : relAt c n rb rc u s hs F x =
    (s ^ 2 * Lag (eta + s • F.h x) (still F.h x) - n.lam * (s ^ 2 * (vol (eta + s • F.h x) * Theta (eta + s • F.h x) (still F.h x) ^ 2)) - 2 * (s * n.Lam) * vol (eta + s • F.h x)) / (16 * Real.pi * c.G)
    + s ^ 2 * (vol (eta + s • F.h x) * (⟪F.P x, gradient F.y x⟫ - c.W (len (eta + s • F.h x) (F.P x)) + n.nu * F.y x))
    - s * rb x * √(-((eta + s • F.h x) 0 0)) - s * rc x * ((1 + s * u x) * √(-((eta + s • F.h (F.X x)) 0 0)) + (s * F.y (F.X x) + s * n.kap) * lapse (eta + s • F.h (F.X x))) := by
  simp only [relAt, rel, Fields.far, Num.far, still_far, lag_smul, theta_smul, grad_far, len_smul _ hs, W_far c hs, real_inner_smul_left, real_inner_smul_right]
  change _ / (16 * Real.pi * c.G) + _ - _ - _ = _
  ring

/-- what does not depend on the fields -/
noncomputable def cst (s : ℝ) (x : Space) : ℝ := -(2 * s * n.Lam) / (16 * Real.pi * c.G) - s * rb x - s * rc x - s ^ 2 * (rc x * u x) - s ^ 2 * (rc x * n.kap)

/-- the size of what is there -/
def bd (x : Space) : ℝ := 1 + |rb x| + |rc x| + |rc x * u x|

/-- fields bounded by B at x -/
structure Good (B : ℝ) (F : Fields) (x : Space) : Prop where
  h : F.h x ∈ Box B
  hX : F.h (F.X x) ∈ Box B
  k : still F.h x ∈ Box3 B
  P : F.P x ∈ Metric.closedBall (0 : Space) B
  V : gradient F.y x ∈ Metric.closedBall (0 : Space) B
  y : F.y x ∈ Icc (-B) B
  yX : |F.y (F.X x)| ≤ B

noncomputable def c0 (B : ℝ) : ℝ := (1 + |n.lam| + 2 * |n.Lam|) / (16 * Real.pi * c.G) + 3 + B + |n.kap|

section arith
variable {q e s B lam Lam kap L L0 T T0 p p0 v m b r f a U r' f' l Y : ℝ}

lemma near_id (q0 : q ≠ 0) :
    (s ^ 2 * L - lam * (s ^ 2 * T) - 2 * (s * Lam) * v) / q + s ^ 2 * p - s * b * r - s * a * ((1 + s * U) * r' + (s * Y + s * kap) * l) -
      (-(2 * s * Lam) / q - s * b - s * a - s ^ 2 * (a * U) - s ^ 2 * (a * kap)) - s ^ 2 * ((L0 - lam * T0 - Lam * m) / q + p0 - b * f - a * (f' + Y)) =
      s ^ 2 * (((L - L0) - lam * (T - T0)) / q + (p - p0)) - 2 * Lam * (s * (v - 1 - s * m / 2)) / q - b * (s * (r - 1 - s * f)) - a * (s * (r' - 1 - s * f'))
        - s ^ 2 * (a * U * (r' - 1) + a * ((Y + kap) * (l - 1))) := by field_simp; ring

lemma near_bound (q0 : 0 < q) (hs : 0 < s) (hB : 0 ≤ B) (he : 0 < e) (b1 : |L - L0| ≤ e) (b2 : |T - T0| ≤ e) (b3 : |l - 1| ≤ e) (b4 : |p - p0| ≤ e)
    (b5 : |r - 1 - s * f| ≤ e * s) (b6 : |r' - 1 - s * f'| ≤ e * s) (b6' : |r' - 1| ≤ e) (b7 : |v - 1 - s * m / 2| ≤ e * s) (b8 : |Y| ≤ B) :
    |s ^ 2 * (((L - L0) - lam * (T - T0)) / q + (p - p0)) - 2 * Lam * (s * (v - 1 - s * m / 2)) / q - b * (s * (r - 1 - s * f)) - a * (s * (r' - 1 - s * f'))
        - s ^ 2 * (a * U * (r' - 1) + a * ((Y + kap) * (l - 1)))| ≤
      s ^ 2 * (e * (((1 + |lam| + 2 * |Lam|) / q + 3 + B + |kap|) * (1 + |b| + |a| + |a * U|))) := by
  generalize a * U = k
  have s2 : 0 < s ^ 2 := by positivity
  have d1 : |s ^ 2 * (((L - L0) - lam * (T - T0)) / q + (p - p0))| ≤ s ^ 2 * ((e + |lam| * e) / q + e) := by
    rw [abs_mul, abs_of_pos s2]
    refine mul_le_mul_of_nonneg_left ((abs_add_le _ _).trans (add_le_add ?_ b4)) s2.le
    rw [abs_div, abs_of_pos q0]
    refine div_le_div_of_nonneg_right ((abs_sub _ _).trans (add_le_add b1 ?_)) q0.le
    rw [abs_mul]; exact mul_le_mul_of_nonneg_left b2 (abs_nonneg _)
  have sm : ∀ {A : ℝ}, |A| ≤ e * s → |s * A| ≤ s ^ 2 * e := fun {A} h => by
    rw [abs_mul, abs_of_pos hs]; nlinarith
  have d2 : |2 * Lam * (s * (v - 1 - s * m / 2)) / q| ≤ s ^ 2 * (2 * |Lam| * e / q) := by
    rw [abs_div, abs_of_pos q0, abs_mul, abs_mul, abs_two, ← mul_div_assoc]
    refine div_le_div_of_nonneg_right ?_ q0.le
    calc _ ≤ 2 * |Lam| * (s ^ 2 * e) := mul_le_mul_of_nonneg_left (sm b7) (by positivity)
      _ = _ := by ring
  have d3 : |b * (s * (r - 1 - s * f))| ≤ s ^ 2 * (|b| * e) := by
    rw [abs_mul]; calc _ ≤ |b| * (s ^ 2 * e) := mul_le_mul_of_nonneg_left (sm b5) (abs_nonneg _)
      _ = _ := by ring
  have d4 : |a * (s * (r' - 1 - s * f'))| ≤ s ^ 2 * (|a| * e) := by
    rw [abs_mul]; calc _ ≤ |a| * (s ^ 2 * e) := mul_le_mul_of_nonneg_left (sm b6) (abs_nonneg _)
      _ = _ := by ring
  have d5 : |s ^ 2 * (k * (r' - 1) + a * ((Y + kap) * (l - 1)))| ≤ s ^ 2 * (|k| * e + |a| * ((B + |kap|) * e)) := by
    rw [abs_mul, abs_of_pos s2]
    refine mul_le_mul_of_nonneg_left ((abs_add_le _ _).trans (add_le_add ?_ ?_)) s2.le
    · rw [abs_mul]; exact mul_le_mul_of_nonneg_left b6' (abs_nonneg _)
    · rw [abs_mul, abs_mul]
      exact mul_le_mul_of_nonneg_left (mul_le_mul ((abs_add_le _ _).trans (add_le_add b8 le_rfl)) b3 (abs_nonneg _) (by positivity)) (abs_nonneg _)
  refine (abs_sub _ _).trans ((add_le_add ((abs_sub _ _).trans (add_le_add ((abs_sub _ _).trans (add_le_add ((abs_sub _ _).trans (add_le_add d1 d2)) d3)) d4)) d5).trans ?_)
  have e2 : s ^ 2 * ((e + |lam| * e) / q + e) + s ^ 2 * (2 * |Lam| * e / q) + s ^ 2 * (|b| * e) + s ^ 2 * (|a| * e) + s ^ 2 * (|k| * e + |a| * ((B + |kap|) * e)) =
      s ^ 2 * (e * ((1 + |lam| + 2 * |Lam|) / q + 1 + |b| + |k| + |a| * (1 + B + |kap|))) := by field_simp; ring
  rw [e2]
  refine mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left ?_ he.le) s2.le
  have w1 : 0 ≤ (1 + |lam| + 2 * |Lam|) / q := by positivity
  generalize (1 + |lam| + 2 * |Lam|) / q = w at *
  have hb := abs_nonneg b; have ha := abs_nonneg a; have hk := abs_nonneg k; have hq := abs_nonneg kap
  generalize |b| = b' at *; generalize |a| = a' at *; generalize |k| = k' at *; generalize |kap| = q' at *
  have : (w + 3 + B + q') * (1 + b' + a' + k') - (w + 1 + b' + k' + a' * (1 + B + q')) =
      w * (b' + a' + k') + 2 + 2 * b' + 2 * a' + 2 * k' + (B + q') * (1 + b' + k') := by ring
  have : 0 ≤ w * (b' + a' + k') + 2 + 2 * b' + 2 * a' + 2 * k' + (B + q') * (1 + b' + k') := by positivity
  linarith
end arith

lemma rel_near {B e : ℝ} (hB : 0 ≤ B) (he : 0 < e) : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ (hs : 0 < s) (F : Fields) (x : Space), Good B F x →
    |relAt c n rb rc u s hs F x - cst c n rb rc u s x - s ^ 2 * slow c n rb rc F x| ≤ s ^ 2 * (e * (c0 c n B * bd rb rc u x)) := by
  filter_upwards [near_lag B he, near_theta B he, near_lapse B he, near_push B he c n.nu, near_root B he, near_vol B he] with s a1 a2 a3 a4 a5 a6 hs F x g
  have b1 := a1 (F.h x, still F.h x) ⟨g.h, g.k⟩
  have b2 := a2 (F.h x, still F.h x) ⟨g.h, g.k⟩
  have b4 := a4 (F.h x, F.P x, gradient F.y x, F.y x) ⟨g.h, g.P, g.V, g.y⟩
  have b5 := (a5 _ g.h).1
  have b6 := a5 _ g.hX
  have b7 := a6 _ g.h
  rw [abs_of_pos hs] at b5 b6 b7
  have q0 : 0 < 16 * Real.pi * c.G := by have := c.hG; positivity
  have sl : slow c n rb rc F x = (Lag eta (still F.h x) - n.lam * Theta eta (still F.h x) ^ 2 - n.Lam * tr (F.h x)) / (16 * Real.pi * c.G)
      + (⟪F.P x, gradient F.y x⟫ - c.W ‖F.P x‖ + n.nu * F.y x) - rb x * pot (F.h x) - rc x * (pot (F.h (F.X x)) + F.y (F.X x)) := by
    simp only [slow, tr]; ring
  rw [relAt_eq, sl, cst, near_id q0.ne', c0, bd]
  exact near_bound q0 hs hB he b1 b2 (a3 _ g.hX) b4 b5 b6.1 b6.2 b7 g.yX

lemma pot_bound {B : ℝ} {m : Tab} (h : m ∈ Box B) : |pot m| ≤ B := by
  unfold pot; rw [abs_div, abs_neg, abs_two]; linarith [h 0 0, abs_nonneg (m 0 0)]

lemma slow_bound {B : ℝ} (hB : 0 ≤ B) : ∃ C, 0 ≤ C ∧ ∀ F x, Good B F x → |slow c n rb rc F x| ≤ C * bd rb rc u x := by
  let K := Box B ×ˢ (Box3 B ×ˢ (Metric.closedBall (0 : Space) B ×ˢ (Metric.closedBall (0 : Space) B ×ˢ Icc (-B) B)))
  have hK : IsCompact K := (box_compact B).prod ((box3_compact B).prod ((isCompact_closedBall _ _).prod ((isCompact_closedBall _ _).prod isCompact_Icc)))
  let E : Tab × (Slopes × (Space × (Space × ℝ))) → ℝ := fun z =>
    (Lag eta z.2.1 - n.lam * Theta eta z.2.1 ^ 2 - n.Lam * (-(z.1 0 0) + z.1 1 1 + z.1 2 2 + z.1 3 3)) / (16 * Real.pi * c.G) + ⟪z.2.2.1, z.2.2.2.1⟫ - c.W ‖z.2.2.1‖ + n.nu * z.2.2.2.2
  have hE : Continuous E := by
    have hk : ∀ c a b, Continuous fun z : Tab × (Slopes × (Space × (Space × ℝ))) => z.2.1 c a b := fun c a b =>
      ((continuous_apply c).comp (continuous_fst.comp continuous_snd)).matrix_elem a b
    have hm : ∀ a b, Continuous fun z : Tab × (Slopes × (Space × (Space × ℝ))) => z.1 a b := fun a b => continuous_fst.matrix_elem a b
    have h1 : Continuous fun z : Tab × (Slopes × (Space × (Space × ℝ))) => Lag eta z.2.1 := continuous_iff_continuousAt.2 fun z =>
      ca_lag continuousAt_const eta_ne fun c a b => (hk c a b).continuousAt
    have h2 : Continuous fun z : Tab × (Slopes × (Space × (Space × ℝ))) => Theta eta z.2.1 := continuous_iff_continuousAt.2 fun z =>
      ca_theta continuousAt_const eta_ne eta_neg fun c a b => (hk c a b).continuousAt
    have h3 : Continuous fun z : Tab × (Slopes × (Space × (Space × ℝ))) => c.W ‖z.2.2.1‖ := c.W_cont.comp (by fun_prop)
    have h4 : Continuous fun z : Tab × (Slopes × (Space × (Space × ℝ))) => ⟪z.2.2.1, z.2.2.2.1⟫ := by fun_prop
    fun_prop
  obtain ⟨C, hC⟩ := hK.exists_bound_of_continuousOn hE.continuousOn
  refine ⟨|C| + 2 * B, by positivity, fun F x g => ?_⟩
  have h1 := (hC (F.h x, still F.h x, F.P x, gradient F.y x, F.y x) ⟨g.h, g.k, g.P, g.V, g.y⟩).trans (le_abs_self C)
  have e : slow c n rb rc F x = E (F.h x, still F.h x, F.P x, gradient F.y x, F.y x) - rb x * pot (F.h x) - rc x * (pot (F.h (F.X x)) + F.y (F.X x)) := rfl
  rw [e]; rw [Real.norm_eq_abs] at h1
  have h2 : |rb x * pot (F.h x)| ≤ |rb x| * B := by rw [abs_mul]; exact mul_le_mul_of_nonneg_left (pot_bound g.h) (abs_nonneg _)
  have h3 : |rc x * (pot (F.h (F.X x)) + F.y (F.X x))| ≤ |rc x| * (B + B) := by
    rw [abs_mul]; exact mul_le_mul_of_nonneg_left ((abs_add_le _ _).trans (add_le_add (pot_bound g.hX) g.yX)) (abs_nonneg _)
  refine (abs_sub _ _).trans ((add_le_add ((abs_sub _ _).trans (add_le_add h1 h2)) h3).trans ?_)
  unfold bd
  have := abs_nonneg C
  have p1 := mul_nonneg this (abs_nonneg (rb x)); have p2 := mul_nonneg this (abs_nonneg (rc x)); have p3 := mul_nonneg this (abs_nonneg (rc x * u x))
  have p4 := mul_nonneg hB (abs_nonneg (rb x)); have p5 := mul_nonneg hB (abs_nonneg (rc x * u x))
  nlinarith

/-! ### measurability -/
section meas
variable {T : Type*} [MeasurableSpace T] {g : T → Tab} {k : T → Slopes}

lemma me_det (hg : ∀ a b, Measurable fun z => g z a b) : Measurable fun z => (g z).det := by
  simp only [Matrix.det_apply']
  exact Finset.measurable_sum _ fun s _ => measurable_const.mul (Finset.measurable_prod _ fun i _ => hg _ _)

lemma me_inv (hg : ∀ a b, Measurable fun z => g z a b) (a b : Fin 4) : Measurable fun z => (g z)⁻¹ a b := by
  simp only [inv_entry]
  refine (me_det hg).inv.mul (me_det fun i j => ?_)
  by_cases e : i = b
  · subst e; simp only [Matrix.updateRow_self]; exact measurable_const
  · simp only [Matrix.updateRow_ne e]; exact hg i j

lemma me_vol (hg : ∀ a b, Measurable fun z => g z a b) : Measurable fun z => vol (g z) := (me_det hg).neg.sqrt
lemma me_lapse (hg : ∀ a b, Measurable fun z => g z a b) : Measurable fun z => lapse (g z) := measurable_const.div (me_inv hg 0 0).neg.sqrt

lemma me_gam (hg : ∀ a b, Measurable fun z => g z a b) (hk : ∀ c a b, Measurable fun z => k z c a b) (c a b : Fin 4) : Measurable fun z => Gam (g z) (k z) c a b := by
  unfold Gam
  exact measurable_const.mul (Finset.measurable_sum _ fun d _ => (me_inv hg c d).mul (((hk a d b).add (hk b d a)).sub (hk d a b)))

lemma me_lag (hg : ∀ a b, Measurable fun z => g z a b) (hk : ∀ c a b, Measurable fun z => k z c a b) : Measurable fun z => Lag (g z) (k z) := by
  have G := me_gam hg hk
  unfold Lag
  exact (me_vol hg).mul (Finset.measurable_sum _ fun a _ => Finset.measurable_sum _ fun b _ => Finset.measurable_sum _ fun c _ => Finset.measurable_sum _ fun d _ =>
    (me_inv hg a b).mul (((G c a d).mul (G d b c)).sub ((G c a b).mul (G d c d))))

lemma me_theta (hg : ∀ a b, Measurable fun z => g z a b) (hk : ∀ c a b, Measurable fun z => k z c a b) : Measurable fun z => Theta (g z) (k z) := by
  have G := me_gam hg hk
  have I := me_inv hg
  have l := me_lapse hg
  have J : ∀ c a b, Measurable fun z => dinv (g z) (k z) c a b := fun c a b => by
    unfold dinv
    exact (Finset.measurable_sum _ fun d _ => Finset.measurable_sum _ fun e _ => ((I a d).mul (hk c d e)).mul (I e b)).neg
  unfold Theta clock
  exact (Finset.measurable_sum _ fun a _ => (((((l.pow_const 3).div_const 2).mul (J a 0 0)).neg.mul (I a 0)).sub (l.mul (J a a 0)))).add
    (Finset.measurable_sum _ fun a _ => Finset.measurable_sum _ fun b _ => (G a a b).mul (l.mul (I b 0)).neg)

lemma me_len {P : T → Space} (hg : ∀ a b, Measurable fun z => g z a b) (hP : Measurable P) : Measurable fun z => len (g z) (P z) := by
  have p : ∀ i : Fin 3, Measurable fun z => P z i := fun i => (EuclideanSpace.proj i : Space →L[ℝ] ℝ).continuous.measurable.comp hP
  unfold len
  exact (Finset.measurable_sum _ fun i _ => Finset.measurable_sum _ fun j _ => ((hg _ _).mul (p i)).mul (p j)).sqrt
end meas

lemma still_meas (h : Space → Tab) (c a b : Fin 4) : Measurable fun x => still h x c a b := by
  refine Fin.cases (measurable_const (a := (0 : ℝ))) (fun i => ?_) c
  exact measurable_fderiv_apply_const ℝ _ _

section fair
variable {F : Fields} (hF : Fair F)
include hF
lemma Fair.h_cont (a b : Fin 4) : Continuous fun x => F.h x a b := by obtain ⟨K, hK⟩ := hF.h a b; exact hK.continuous
lemma Fair.y_cont : Continuous F.y := by obtain ⟨K, hK⟩ := hF.y; exact hK.continuous

lemma slow_meas (hb : LocallyIntegrable rb) (hc : LocallyIntegrable rc) : AEStronglyMeasurable (slow c n rb rc F) volume := by
  have h := fun a b => (hF.h_cont a b).measurable
  have hX := fun a b => ((hF.h_cont a b).comp hF.X).measurable
  have hy := hF.y_cont.measurable
  have hyX := (hF.y_cont.comp hF.X).measurable
  have h0 : ∀ a b, Measurable fun _ : Space => eta a b := fun a b => measurable_const
  have L := me_lag h0 (still_meas F.h)
  have T := me_theta h0 (still_meas F.h)
  have p1 : Measurable fun x => (Lag eta (still F.h x) - n.lam * Theta eta (still F.h x) ^ 2 - n.Lam * (-(F.h x 0 0) + F.h x 1 1 + F.h x 2 2 + F.h x 3 3)) / (16 * Real.pi * c.G)
      + ⟪F.P x, gradient F.y x⟫ - c.W ‖F.P x‖ + n.nu * F.y x :=
    ((((L.sub ((T.pow_const 2).const_mul _)).sub (((((h 0 0).neg.add (h 1 1)).add (h 2 2)).add (h 3 3)).const_mul _)).div_const _).add
      (hF.P_meas.inner (grad_meas F.y))).sub (c.W_cont.measurable.comp hF.P_meas.norm) |>.add (hy.const_mul _)
  have p2 : Measurable fun x => pot (F.h x) := (h 0 0).neg.div_const 2
  have p3 : Measurable fun x => pot (F.h (F.X x)) + F.y (F.X x) := ((hX 0 0).neg.div_const 2).add hyX
  exact (p1.aestronglyMeasurable.sub (hb.aestronglyMeasurable.mul p2.aestronglyMeasurable)).sub (hc.aestronglyMeasurable.mul p3.aestronglyMeasurable)

lemma relAt_meas (hb : LocallyIntegrable rb) (hc : LocallyIntegrable rc) (hu : LocallyIntegrable fun x => rc x * u x) {s : ℝ} (hs : 0 < s) :
    AEStronglyMeasurable (relAt c n rb rc u s hs F) volume := by
  have h : ∀ a b, Measurable fun x => (eta + s • F.h x) a b := fun a b => measurable_const.add ((hF.h_cont a b).measurable.const_mul s)
  have hX : ∀ a b, Measurable fun x => (eta + s • F.h (F.X x)) a b := fun a b => measurable_const.add (((hF.h_cont a b).comp hF.X).measurable.const_mul s)
  have hy := hF.y_cont.measurable
  have hyX := (hF.y_cont.comp hF.X).measurable
  have L := me_lag h (still_meas F.h)
  have T := me_theta h (still_meas F.h)
  have v := me_vol h
  have p1 : Measurable fun x => (s ^ 2 * Lag (eta + s • F.h x) (still F.h x) - n.lam * (s ^ 2 * (vol (eta + s • F.h x) * Theta (eta + s • F.h x) (still F.h x) ^ 2))
      - 2 * (s * n.Lam) * vol (eta + s • F.h x)) / (16 * Real.pi * c.G)
      + s ^ 2 * (vol (eta + s • F.h x) * (⟪F.P x, gradient F.y x⟫ - c.W (len (eta + s • F.h x) (F.P x)) + n.nu * F.y x)) :=
    ((((L.const_mul _).sub (((v.mul (T.pow_const 2)).const_mul _).const_mul _)).sub (v.const_mul _)).div_const _).add
      ((v.mul (((hF.P_meas.inner (grad_meas F.y)).sub (c.W_cont.measurable.comp (me_len h hF.P_meas))).add (hy.const_mul _))).const_mul _)
  have p2 : Measurable fun x => s * √(-((eta + s • F.h x) 0 0)) := (h 0 0).neg.sqrt.const_mul _
  have p3 : Measurable fun x => s * (√(-((eta + s • F.h (F.X x)) 0 0)) + (s * F.y (F.X x) + s * n.kap) * lapse (eta + s • F.h (F.X x))) :=
    ((hX 0 0).neg.sqrt.add (((hyX.const_mul _).add_const _).mul (me_lapse hX))).const_mul _
  have p4 : Measurable fun x => s * (s * √(-((eta + s • F.h (F.X x)) 0 0))) := ((hX 0 0).neg.sqrt.const_mul _).const_mul _
  have := ((p1.aestronglyMeasurable (μ := volume).sub (hb.aestronglyMeasurable.mul p2.aestronglyMeasurable)).sub (hc.aestronglyMeasurable.mul p3.aestronglyMeasurable)).sub
    (hu.aestronglyMeasurable.mul p4.aestronglyMeasurable)
  refine this.congr (ae_of_all _ fun x => ?_)
  rw [relAt_eq]; simp only [Pi.sub_apply, Pi.mul_apply]; ring

lemma good_eventually (R : ℝ) : ∀ᶠ B in atTop, ∀ x ∈ Metric.closedBall (0 : Space) R, Good B F x := by
  have K1 := isCompact_closedBall (0 : Space) R
  have K2 := K1.image hF.X
  have up : ∀ {f : Space → ℝ}, Continuous f → ∀ {K : Set Space}, IsCompact K → ∀ᶠ B in atTop, ∀ x ∈ K, |f x| ≤ B := fun {f} hf {K} hK => by
    obtain ⟨C, hC⟩ := hK.exists_bound_of_continuousOn hf.continuousOn
    filter_upwards [eventually_ge_atTop C] with B hB x hx; exact (hC x hx).trans hB
  have a1 : ∀ᶠ B in atTop, ∀ a b, ∀ x ∈ Metric.closedBall (0 : Space) R, |F.h x a b| ≤ B := eventually_all.2 fun a => eventually_all.2 fun b => up (hF.h_cont a b) K1
  have a2 : ∀ᶠ B in atTop, ∀ a b, ∀ x ∈ F.X '' Metric.closedBall (0 : Space) R, |F.h x a b| ≤ B := eventually_all.2 fun a => eventually_all.2 fun b => up (hF.h_cont a b) K2
  have a3 : ∀ᶠ B in atTop, ∀ a b, ∀ (i : Fin 3) (x : Space), |fderiv ℝ (fun z => F.h z a b) x (EuclideanSpace.single i 1)| ≤ B := eventually_all.2 fun a => eventually_all.2 fun b => by
    obtain ⟨K, hK⟩ := hF.h a b
    filter_upwards [eventually_ge_atTop (K : ℝ)] with B hB i x
    have := (fderiv ℝ (fun z => F.h z a b) x).le_opNorm (EuclideanSpace.single i 1)
    rw [PiLp.norm_single, norm_one, mul_one] at this
    exact this.trans ((norm_fderiv_le_of_lipschitz ℝ hK).trans hB)
  obtain ⟨Ky, hKy⟩ := hF.y
  obtain ⟨BP, hBP⟩ := hF.P_bound
  filter_upwards [a1, a2, a3, up hF.y_cont K1, up hF.y_cont K2, eventually_ge_atTop (Ky : ℝ), eventually_ge_atTop BP, eventually_ge_atTop (0 : ℝ)] with B b1 b2 b3 b4 b5 b6 b7 b8 x hx
  refine ⟨fun a b => b1 a b x hx, fun a b => b2 a b _ (mem_image_of_mem _ hx), fun c a b => ?_, ?_, ?_, abs_le.1 (b4 x hx), b5 _ (mem_image_of_mem _ hx)⟩
  · refine Fin.cases (by change |(0 : ℝ)| ≤ B; simpa using b8) (fun i => b3 a b i x) c
  · rw [mem_closedBall_zero_iff]; exact (hBP x).trans b7
  · rw [mem_closedBall_zero_iff]; exact (grad_bound hKy x).trans b6
end fair

theorem u4 : U4 := by
  intro c n rb rc u hb hc hu F F' hF hF' R hR err herr
  obtain ⟨B, g, g', hB⟩ := ((good_eventually hF R).and ((good_eventually hF' R).and (eventually_ge_atTop (0 : ℝ)))).exists
  obtain ⟨C1, C1p, hC1⟩ := slow_bound c n rb rc u hB
  set K := Metric.closedBall (0 : Space) R with hKdef
  have hK : IsCompact K := isCompact_closedBall _ _
  have mK : MeasurableSet K := hK.isClosed.measurableSet
  have la : ∀ {r : Space → ℝ}, LocallyIntegrable r → LocallyIntegrable fun x => |r x| := fun h => by simpa using loc_abs h 1
  have ibd : IntegrableOn (bd rb rc u) K := by
    have h1 : IntegrableOn (fun _ : Space => (1 : ℝ)) K := integrableOn_const hK.measure_lt_top.ne
    exact ((h1.add ((la hb).integrableOn_isCompact hK)).add ((la hc).integrableOn_isCompact hK)).add ((la hu).integrableOn_isCompact hK)
  have bd0 : ∀ x, 0 ≤ bd rb rc u x := fun x => by unfold bd; positivity
  have J0 : 0 ≤ ∫ x in K, bd rb rc u x := integral_nonneg bd0
  have C0p : 0 ≤ c0 c n B := by have := c.hG; unfold c0; positivity
  set J := ∫ x in K, bd rb rc u x
  let e := err / (2 * c0 c n B * J + 1)
  have he : 0 < e := by positivity
  obtain ⟨del, d0, hdel⟩ := Metric.eventually_nhds_iff.1 (rel_near c n rb rc u hB he)
  refine ⟨del, d0, fun s hs hsd => ?_⟩
  have near := hdel (y := s) (by rw [Real.dist_eq, sub_zero, abs_of_pos hs]; exact hsd) hs
  let d : Space → ℝ := fun x => relAt c n rb rc u s hs F' x - relAt c n rb rc u s hs F x
  let q : Space → ℝ := fun x => slow c n rb rc F' x - slow c n rb rc F x
  have s2 : 0 < s ^ 2 := by positivity
  -- outside the ball nothing changes
  have out : ∀ x, x ∉ K → d x = 0 ∧ q x = 0 := fun x hx => by
    have hx' : R < ‖x‖ := by simpa [hKdef] using hx
    obtain ⟨o1, o2, o3, o4, o5⟩ := hR x hx'
    have op : ∀ᶠ z in 𝓝 x, R < ‖z‖ := (isOpen_lt continuous_const continuous_norm).mem_nhds hx'
    have k : still F'.h x = still F.h x := by
      funext c a b
      refine Fin.cases rfl (fun i => ?_) c
      have : (fun z => F'.h z a b) =ᶠ[𝓝 x] fun z => F.h z a b := op.mono fun z hz => by simp only [(hR z hz).1]
      rw [still_succ, still_succ, this.fderiv_eq]
    have gy : gradient F'.y x = gradient F.y x := by
      have : F'.y =ᶠ[𝓝 x] F.y := op.mono fun z hz => (hR z hz).2.1
      unfold gradient; rw [this.fderiv_eq]
    constructor
    · simp only [d, relAt_eq, o1, o2, o3, o4, o5, k, gy, sub_self]
    · simp only [q, slow, o1, o2, o3, o4, o5, k, gy, sub_self]
  have q1 : ∀ x ∈ K, |q x| ≤ 2 * C1 * bd rb rc u x := fun x hx => by
    refine (abs_sub _ _).trans ?_
    linarith [hC1 F' x (g' x hx), hC1 F x (g x hx)]
  have d1 : ∀ x ∈ K, |d x / s ^ 2 - q x| ≤ 2 * e * c0 c n B * bd rb rc u x := fun x hx => by
    have h1 := near F' x (g' x hx)
    have h2 := near F x (g x hx)
    have : d x / s ^ 2 - q x = ((relAt c n rb rc u s hs F' x - cst c n rb rc u s x - s ^ 2 * slow c n rb rc F' x) -
        (relAt c n rb rc u s hs F x - cst c n rb rc u s x - s ^ 2 * slow c n rb rc F x)) / s ^ 2 := by simp only [d, q]; field_simp; ring
    rw [this, abs_div, abs_of_pos s2, div_le_iff₀ s2]
    refine (abs_sub _ _).trans ((add_le_add h1 h2).trans (le_of_eq (by ring)))
  have mq : AEStronglyMeasurable q volume := (slow_meas c n rb rc hF' hb hc).sub (slow_meas c n rb rc hF hb hc)
  have md : AEStronglyMeasurable d volume := (relAt_meas c n rb rc u hF' hb hc hu hs).sub (relAt_meas c n rb rc u hF hb hc hu hs)
  have dom : ∀ {f : Space → ℝ} {A : ℝ}, AEStronglyMeasurable f volume → (∀ x ∈ K, |f x| ≤ A * bd rb rc u x) → (∀ x, x ∉ K → f x = 0) →
      Integrable f ∧ |∫ x, f x| ≤ A * J := fun {f A} mf h1 h2 => by
    have i1 : Integrable (K.indicator fun x => A * bd rb rc u x) := (integrable_indicator_iff mK).2 (ibd.const_mul A)
    have b1 : ∀ x, |f x| ≤ K.indicator (fun x => A * bd rb rc u x) x := fun x => by
      by_cases hx : x ∈ K
      · rw [indicator_of_mem hx]; exact h1 x hx
      · rw [indicator_of_notMem hx, h2 x hx, abs_zero]
    have i2 : Integrable f := i1.mono' mf (ae_of_all _ b1)
    refine ⟨i2, abs_integral_le_integral_abs.trans ((integral_mono i2.abs i1 b1).trans (le_of_eq ?_))⟩
    rw [integral_indicator mK, integral_const_mul]
  have iq := (dom mq q1 fun x hx => (out x hx).2).1
  have r := dom (f := fun x => d x / s ^ 2 - q x) (A := 2 * e * c0 c n B) ((by simpa only [div_eq_mul_inv] using AEStronglyMeasurable.mul_const md (s ^ 2)⁻¹ : AEStronglyMeasurable (fun x => d x / s ^ 2) volume).sub mq) d1 fun x hx => by simp only [(out x hx).1, (out x hx).2]; simp
  have id : Integrable fun x => d x / s ^ 2 := by
    have := r.1.add iq
    exact this.congr (ae_of_all _ fun x => by simp only [Pi.add_apply]; ring)
  have fin : (∫ x, d x) / s ^ 2 - ∫ x, q x = ∫ x, (d x / s ^ 2 - q x) := by rw [integral_sub id iq, integral_div]
  change |(∫ x, d x) / s ^ 2 - ∫ x, q x| < err
  rw [fin]
  refine r.2.trans_lt ?_
  have : e * (2 * c0 c n B * J + 1) = err := by simp only [e]; field_simp
  nlinarith

end LCC2
