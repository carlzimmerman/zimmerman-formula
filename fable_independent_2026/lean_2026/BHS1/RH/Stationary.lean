import BHS1.H.Variations
/- BHS1 A11 repaired copy (criteria FROZEN_CRITERIA_A11.md): the variation class at ContDiff ℝ ∞ (smooth) in place of
   ContDiff ℝ ⊤ (analytic in the pinned Mathlib, which made the class the zero variation). Record file not edited. -/

/-!
# BHS1 A7: D41 on the PG-SdS chart (stationarity of action (A) at the stealth hole)

Frozen criteria: closure_2026_12_10/BHS1_black_hole_solution/FROZEN_CRITERIA_A7.md.

* (a) `first_var_line`: the combined-line first variation of the matter density of (A) at P = dP = 0,
  all slots varied at once.
* (b) `chart_identity`: on the chart, d/d eps L_m = EL_g . dG + EL_P . dP + EL_lam . d lam + sum_b pd_b J_b with
  the explicit flux J_b = -gam F'(0) sqrt(-g) g^bc dP_c.
* (c) `div_integral_zero`, `matter_first_variation_zero`: int pd_b J_b = 0 for compactly supported smooth
  variations (Mathlib line-derivative integration by parts), so int (d/d eps L_m) = 0.
* (d) `action_hasDeriv`: d/d eps int L_m = int d/d eps L_m at eps = 0 (dominated differentiation with a
  base-point Lipschitz bound on the compact support), and `stealth_action_stationary`.

The gravity part enters only through `HilbertIntegrated`: Carroll, arXiv:gr-qc/9712019v1, eqs. (4.56), (4.61),
(4.65)-(4.66), pp. 114-116 (BHS1 A8); Hilbert 1915. Symmetric metric variations, as in the source.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
-/

noncomputable section
namespace BHS1RH.A7
open Real BHS1H.A5 BHS1H.A6
open scoped ContDiff

lemma cfs {Y : Type*} [TopologicalSpace Y] {y0 : Y} {f : Fin 4 → Y → ℝ}
    (h : ∀ i ∈ (Finset.univ : Finset (Fin 4)), ContinuousAt (f i) y0) :
    ContinuousAt (fun ε => ∑ i, f i ε) y0 := tendsto_finsetSum _ h

section cont
variable {Y : Type*} [TopologicalSpace Y] (J : Y → Jet) (y0 : Y)
variable (hG : ∀ a b, ContinuousAt (fun ε => (J ε).G a b) y0)
  (hdG : ∀ c a b, ContinuousAt (fun ε => (J ε).dG c a b) y0)
  (hT1 : ∀ a, ContinuousAt (fun ε => (J ε).T1 a) y0) (hT2 : ∀ a b, ContinuousAt (fun ε => (J ε).T2 a b) y0)
  (hd : det4 (J y0).G ≠ 0) (hQ : (J y0).Q ≠ 0)
include hG

lemma cont_det : ContinuousAt (fun ε => det4 (J ε).G) y0 := by
  simp only [det4]; fun_prop

include hd in
lemma cont_gl (a b : Fin 4) : ContinuousAt (fun ε => gl (J ε).G a b) y0 := by
  unfold gl
  apply ContinuousAt.div
  · simp only [cof]; fin_cases a <;> fin_cases b <;> simp [Matrix.cons_val] <;> fun_prop
  · exact cont_det J y0 hG
  · exact hd

include hdG hd in
lemma cont_dgl (c a b : Fin 4) : ContinuousAt (fun ε => (J ε).dgl c a b) y0 := by
  have hgl := cont_gl J y0 hG hd
  unfold Jet.dgl
  exact (cfs fun d _ => cfs fun e _ =>
    ((hgl a d).mul (hdG c d e)).mul (hgl e b)).neg

include hdG hd in
lemma cont_Gm (a b c : Fin 4) : ContinuousAt (fun ε => (J ε).Gm a b c) y0 := by
  have h := cont_dgl J y0 hG hdG hd
  unfold Jet.Gm
  exact cfs fun d _ => ((hG a d).mul (((h b d c).add (h c d b)).sub (h d b c))).div_const 2

include hT1 in
lemma cont_Q : ContinuousAt (fun ε => (J ε).Q) y0 := by
  unfold Jet.Q Qf
  exact (cfs fun a _ => cfs fun b _ =>
    ((hG a b).mul (hT1 a)).mul (hT1 b)).neg.sqrt

include hT1 hQ in
lemma cont_nl (a : Fin 4) : ContinuousAt (fun ε => (J ε).nl a) y0 := by
  unfold Jet.nl
  exact ((hT1 a).neg).div (cont_Q J y0 hG hT1) hQ

include hT1 hQ in
lemma cont_nu (a : Fin 4) : ContinuousAt (fun ε => (J ε).nu a) y0 := by
  unfold Jet.nu
  exact cfs fun b _ => (hG a b).mul (cont_nl J y0 hG hT1 hQ b)

include hdG hT1 hT2 hQ in
lemma cont_dQ (a : Fin 4) : ContinuousAt (fun ε => (J ε).dQ a) y0 := by
  unfold Jet.dQ
  refine ContinuousAt.div ?_ (continuousAt_const.mul (cont_Q J y0 hG hT1)) (mul_ne_zero two_ne_zero hQ)
  exact ((cfs fun c _ => cfs fun d _ =>
    ((hdG a c d).mul (hT1 c)).mul (hT1 d)).add (cfs fun c _ => cfs
      fun d _ => (hG c d).mul (((hT2 a c).mul (hT1 d)).add ((hT1 c).mul (hT2 a d))))).neg

include hdG hT1 hT2 hQ in
lemma cont_dnl (a b : Fin 4) : ContinuousAt (fun ε => (J ε).dnl a b) y0 := by
  unfold Jet.dnl
  have hq := cont_Q J y0 hG hT1
  exact ((hT2 a b).neg.div hq hQ).add (((hT1 b).mul (cont_dQ J y0 hG hdG hT1 hT2 hQ a)).div (hq.pow 2)
    (pow_ne_zero 2 hQ))

include hdG hT1 hT2 hd hQ in
lemma cont_A (m : Fin 4) : ContinuousAt (fun ε => (J ε).A m) y0 := by
  unfold Jet.A
  exact cfs fun a _ => (cont_nu J y0 hG hT1 hQ a).mul ((cont_dnl J y0 hG hdG hT1 hT2 hQ a m).sub
    (cfs fun c _ => (cont_Gm J y0 hG hdG hd c a m).mul (cont_nl J y0 hG hT1 hQ c)))

include hdG hT1 hT2 hd hQ in
/-- the matter density is continuous in the jet where det G < 0 and Q != 0 (W, F continuous). -/
lemma cont_Ldens (mu gam K : ℝ) {W F : ℝ → ℝ} (hW : Continuous W) (hF : Continuous F)
    (hP : ∀ a, ContinuousAt (fun ε => (J ε).P a) y0) (hdP : ∀ a b, ContinuousAt (fun ε => (J ε).dP a b) y0)
    (hl : ContinuousAt (fun ε => (J ε).lam) y0) (hdn : det4 (J y0).G < 0) :
    ContinuousAt (fun ε => Ldens mu gam K W F (J ε)) y0 := by
  have cA := cont_A J y0 hG hdG hT1 hT2 hd hQ
  have cGm := cont_Gm J y0 hG hdG hd
  have cnu := cont_nu J y0 hG hT1 hQ
  have cQ := cont_Q J y0 hG hT1
  have hS : ContinuousAt (fun ε => Sg (J ε).G) y0 := by
    unfold Sg
    exact ((cont_det J y0 hG).neg.sqrt).inv₀ (Real.sqrt_pos.mpr (neg_pos.mpr hdn)).ne'
  unfold Ldens
  refine hS.mul ((((((continuousAt_const.mul ((cQ.sub continuousAt_const).pow 2)).div_const _).add
    (cfs fun a _ => cfs fun b _ => ((hG a b).mul (hP a)).mul (cA b))).sub ?_).sub ?_).add
      (hl.mul (cfs fun a _ => (cnu a).mul (hP a))))
  · unfold Jet.Pn
    exact hW.continuousAt.comp (continuousAt_const.mul
      (cfs fun a _ => cfs fun b _ => ((hG a b).mul (hP a)).mul (hP b)).sqrt)
  · unfold Jet.Pi
    exact continuousAt_const.mul (hF.continuousAt.comp ((cfs fun b _ => cfs fun c _ => (hG b c).mul ((hdP b c).sub
      (cfs fun d _ => (cGm d b c).mul (hP d)))).sub (cfs fun b _ => cfs fun c _ => ((hG b c).mul (hP b)).mul (cA c))))

end cont

/-! ## (a) the combined line: every slot varied at once -/

/-- the jet line j + eps k (all slots). -/
def jline (j k : Jet) (ε : ℝ) : Jet where
  G := lineM j.G k.G ε
  dG := fun c a b => j.dG c a b + ε * k.dG c a b
  T1 := fun a => j.T1 a + ε * k.T1 a
  T2 := fun a b => j.T2 a b + ε * k.T2 a b
  P := fun a => j.P a + ε * k.P a
  dP := fun a b => j.dP a b + ε * k.dP a b
  lam := j.lam + ε * k.lam

lemma jline_zero (j k : Jet) : jline j k 0 = j := by
  cases j; simp only [jline, zero_mul, add_zero]; congr 1; funext a b; simp [lineM]

/-- eps * g(eps) has derivative g(0) at 0 when g is continuous at 0. -/
lemma hasDerivAt_mul_cont {g : ℝ → ℝ} (hg : ContinuousAt g 0) : HasDerivAt (fun ε => ε * g ε) (g 0) 0 := by
  rw [hasDerivAt_iff_isLittleO_nhds_zero]
  have h1 : (fun ε : ℝ => g (0 + ε) - g 0) =o[nhds 0] (fun _ => (1:ℝ)) := by
    rw [Asymptotics.isLittleO_one_iff]
    have : Filter.Tendsto (fun ε : ℝ => g ε - g 0) (nhds 0) (nhds (g 0 - g 0)) := hg.tendsto.sub_const _
    simpa using this
  have h2 := (Asymptotics.isBigO_refl (fun ε : ℝ => ε) (nhds 0)).mul_isLittleO h1
  refine h2.congr' (Filter.Eventually.of_forall fun ε => ?_) (Filter.Eventually.of_forall fun ε => ?_)
  · simp only [zero_add, zero_mul, sub_zero, smul_eq_mul]; ring
  · simp

/-- W(K sqrt(eps^2 c(eps))) has derivative 0 at 0 when W'(0) = 0 and c is continuous at 0. -/
lemma W_line {W : ℝ → ℝ} (hW : HasDerivAt W 0 0) (K : ℝ) {c : ℝ → ℝ} (hc : ContinuousAt c 0) :
    HasDerivAt (fun ε => W (K * Real.sqrt (ε ^ 2 * c ε))) 0 0 := by
  have hy : ∀ ε, K * Real.sqrt (ε ^ 2 * c ε) = K * |ε| * Real.sqrt (c ε) := fun ε => by
    rw [Real.sqrt_mul (sq_nonneg ε), Real.sqrt_sq_eq_abs]; ring
  rw [hasDerivAt_iff_isLittleO_nhds_zero] at hW ⊢
  have hcs : ContinuousAt (fun ε => K * |ε| * Real.sqrt (c ε)) 0 := by
    exact (continuousAt_const.mul continuous_abs.continuousAt).mul hc.sqrt
  have ht : Filter.Tendsto (fun ε : ℝ => K * |ε| * Real.sqrt (c ε)) (nhds 0) (nhds 0) := by
    simpa using hcs.tendsto
  have h1 := hW.comp_tendsto ht
  simp only [zero_add, smul_zero, sub_zero, Function.comp_def] at h1 ⊢
  have hb : (fun ε : ℝ => K * |ε| * Real.sqrt (c ε)) =O[nhds 0] (fun ε : ℝ => ε) := by
    have hbd : (fun ε : ℝ => K * Real.sqrt (c ε)) =O[nhds 0] (fun _ => (1:ℝ)) :=
      ((continuousAt_const.mul hc.sqrt).tendsto).isBigO_one ℝ
    have := hbd.mul (Asymptotics.isBigO_refl (fun ε : ℝ => |ε|) (nhds 0))
    refine (this.congr_left fun ε => by ring).trans ?_
    simpa using (Asymptotics.isBigO_refl (fun ε : ℝ => ε) (nhds 0)).norm_left
  simp only [hy]
  simpa using h1.trans_isBigO hb

/-- the quadratic -G^ab T_a T_b along (G + eps E, T + eps tau). -/
lemma quad_line (G E : M4) (T τ : Fin 4 → ℝ) :
    HasDerivAt (fun ε => -∑ a, ∑ b, lineM G E ε a b * (T a + ε * τ a) * (T b + ε * τ b))
      (-∑ a, ∑ b, (E a b * T a * T b + G a b * τ a * T b + G a b * T a * τ b)) 0 := by
  set q0 := -∑ a, ∑ b, G a b * T a * T b
  set s1 := -∑ a, ∑ b, (E a b * T a * T b + G a b * τ a * T b + G a b * T a * τ b)
  set s2 := -∑ a, ∑ b, (E a b * τ a * T b + E a b * T a * τ b + G a b * τ a * τ b)
  set s3 := -∑ a, ∑ b, E a b * τ a * τ b
  have hf : (fun ε => -∑ a, ∑ b, lineM G E ε a b * (T a + ε * τ a) * (T b + ε * τ b)) =
      fun ε => q0 + ε * s1 + ε ^ 2 * s2 + ε ^ 3 * s3 := by
    funext ε; simp only [q0, s1, s2, s3, lineM, Fin.sum_univ_four]; ring
  rw [hf]
  have h := ((((hasDerivAt_id (0:ℝ)).mul_const s1).const_add q0).add (((hasDerivAt_pow 2 (0:ℝ))).mul_const s2)).add
    ((hasDerivAt_pow 3 (0:ℝ)).mul_const s3)
  refine h.congr_deriv ?_
  simp

/-- dPi along k at P = 0, dP = 0. -/
def piK (j k : Jet) : ℝ :=
  (∑ b, ∑ c, j.G b c * (k.dP b c - ∑ d, j.Gm d b c * k.P d)) - ∑ b, ∑ c, j.G b c * k.P b * j.A c
/-- the d/d eps of -G^ab T_a T_b along k. -/
def sK (j k : Jet) : ℝ :=
  -∑ a, ∑ b, (k.G a b * j.T1 a * j.T1 b + j.G a b * k.T1 a * j.T1 b + j.G a b * j.T1 a * k.T1 b)
/-- the combined first variation: A6's slot coefficients times k's slot entries. -/
def Dline (mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (j k : Jet) : ℝ :=
  (-(1 / 2) * Sg j.G * ∑ m, ∑ n, gl j.G n m * k.G m n) * (mu ^ 2 * (j.Q - 1) ^ 2 / (2 * K) - W 0 - gam * F 0) +
    Sg j.G * (mu ^ 2 * (2 * (j.Q - 1) * (sK j k / (2 * j.Q))) / (2 * K) +
      ∑ a, ∑ b, j.G a b * k.P a * j.A b - gam * dF0 * piK j k + j.lam * ∑ a, j.nu a * k.P a)

section line
variable (j k : Jet)

lemma line_cont : (∀ a b, ContinuousAt (fun ε => (jline j k ε).G a b) 0) ∧
    (∀ c a b, ContinuousAt (fun ε => (jline j k ε).dG c a b) 0) ∧
    (∀ a, ContinuousAt (fun ε => (jline j k ε).T1 a) 0) ∧ (∀ a b, ContinuousAt (fun ε => (jline j k ε).T2 a b) 0) := by
  refine ⟨fun a b => ?_, fun c a b => ?_, fun a => ?_, fun a b => ?_⟩ <;> simp only [jline, lineM] <;> fun_prop

/-- **(a)** the combined-line first variation of the matter density at P = 0, dP = 0. -/
theorem first_var_line (mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (hW : HasDerivAt W 0 0) (hF : HasDerivAt F dF0 0)
    (hjP : j.P = 0) (hjdP : j.dP = 0) (hd : det4 j.G < 0) (hq : 0 < -∑ a, ∑ b, j.G a b * j.T1 a * j.T1 b) :
    HasDerivAt (fun ε => Ldens mu gam K W F (jline j k ε)) (Dline mu gam K W F dF0 j k) 0 := by
  obtain ⟨cG, cdG, cT1, cT2⟩ := line_cont j k
  have h0 := jline_zero j k
  have hd0 : det4 (jline j k 0).G ≠ 0 := by rw [h0]; exact hd.ne
  have hQpos : 0 < j.Q := Real.sqrt_pos.mpr hq
  have hQ0 : (jline j k 0).Q ≠ 0 := by rw [h0]; exact hQpos.ne'
  have cA := cont_A (jline j k) 0 cG cdG cT1 cT2 hd0 hQ0
  have cGm := cont_Gm (jline j k) 0 cG cdG hd0
  have cnu := cont_nu (jline j k) 0 cG cT1 hQ0
  -- the four continuous carriers
  set a : ℝ → ℝ := fun ε => ∑ x, ∑ y, (jline j k ε).G x y * k.P x * (jline j k ε).A y
  set c : ℝ → ℝ := fun ε => ∑ x, ∑ y, (jline j k ε).G x y * k.P x * k.P y
  set p : ℝ → ℝ := fun ε => (∑ x, ∑ y, (jline j k ε).G x y * (k.dP x y - ∑ d, (jline j k ε).Gm d x y * k.P d)) -
    ∑ x, ∑ y, (jline j k ε).G x y * k.P x * (jline j k ε).A y
  set b : ℝ → ℝ := fun ε => ∑ x, (jline j k ε).nu x * k.P x
  have ca : ContinuousAt a 0 := cfs fun x _ => cfs fun y _ => ((cG x y).mul continuousAt_const).mul (cA y)
  have cc : ContinuousAt c 0 := cfs fun x _ => cfs fun y _ => ((cG x y).mul continuousAt_const).mul continuousAt_const
  have cp : ContinuousAt p 0 := (cfs fun x _ => cfs fun y _ => (cG x y).mul (continuousAt_const.sub
    (cfs fun d _ => (cGm d x y).mul continuousAt_const))).sub
      (cfs fun x _ => cfs fun y _ => ((cG x y).mul continuousAt_const).mul (cA y))
  have cb : ContinuousAt b 0 := cfs fun x _ => (cnu x).mul continuousAt_const
  -- the density along the line
  have hfun : ∀ ε, Ldens mu gam K W F (jline j k ε) = Sg (lineM j.G k.G ε) *
      (mu ^ 2 * (Qf (lineM j.G k.G ε) (fun x => j.T1 x + ε * k.T1 x) - 1) ^ 2 / (2 * K) + ε * a ε -
        W (K * Real.sqrt (ε ^ 2 * c ε)) - gam * F (ε * p ε) + (j.lam + ε * k.lam) * (ε * b ε)) := by
    intro ε
    have hP : (jline j k ε).P = fun x => ε * k.P x := by funext x; simp [jline, hjP]
    have hdP : (jline j k ε).dP = fun x y => ε * k.dP x y := by funext x y; simp [jline, hjdP]
    have e1 : ∑ x, ∑ y, (jline j k ε).G x y * (jline j k ε).P x * (jline j k ε).A y = ε * a ε := by
      simp only [a, hP, Fin.sum_univ_four]; ring
    have e2 : (jline j k ε).Pn = Real.sqrt (ε ^ 2 * c ε) := by
      simp only [Jet.Pn, c, hP]; congr 1; simp only [Fin.sum_univ_four]; ring
    have e3 : (jline j k ε).Pi = ε * p ε := by
      simp only [Jet.Pi, p, hP, hdP, Fin.sum_univ_four]; ring
    have e4 : ∑ x, (jline j k ε).nu x * (jline j k ε).P x = ε * b ε := by
      simp only [b, hP, Fin.sum_univ_four]; ring
    unfold Ldens
    rw [e1, e2, e3, e4]
    rfl
  -- derivative pieces
  have hq0 : (fun ε => -∑ x, ∑ y, lineM j.G k.G ε x y * (j.T1 x + ε * k.T1 x) * (j.T1 y + ε * k.T1 y)) 0 ≠ 0 := by
    simp only [lineM, zero_mul, add_zero]; exact hq.ne'
  have hQd := (quad_line j.G k.G j.T1 k.T1).sqrt hq0
  have hmu := (((hQd.sub_const 1).pow 2).const_mul (mu ^ 2)).div_const (2 * K)
  have hFp := (by simpa using hF : HasDerivAt F dF0 ((0:ℝ) * p 0)).comp (0:ℝ) (hasDerivAt_mul_cont cp)
  have hlam := ((hasDerivAt_id' (0:ℝ)).mul_const k.lam |>.const_add j.lam).mul (hasDerivAt_mul_cont cb)
  have hB := ((((hmu.add (hasDerivAt_mul_cont ca)).sub (W_line hW K cc)).sub (hFp.const_mul gam)).add hlam)
  have h := (Sg_line j.G k.G hd).mul hB
  refine (h.congr_of_eventuallyEq (Filter.Eventually.of_forall fun ε => (hfun ε).trans (by
    simp only [Pi.mul_apply, Pi.add_apply, Pi.sub_apply, Function.comp_def]; rfl))).congr_deriv ?_
  have ha0 : a 0 = ∑ x, ∑ y, j.G x y * k.P x * j.A y := by simp only [a, h0]
  have hp0 : p 0 = piK j k := by simp only [p, h0, piK]
  have hb0 : b 0 = ∑ x, j.nu x * k.P x := by simp only [b, h0]
  have hL0 : lineM j.G k.G 0 = j.G := by funext x y; simp [lineM]
  have hsK : (-∑ a, ∑ b, (k.G a b * j.T1 a * j.T1 b + j.G a b * k.T1 a * j.T1 b + j.G a b * j.T1 a * k.T1 b)) =
    sK j k := rfl
  have hS : √(-∑ a, ∑ b, j.G a b * j.T1 a * j.T1 b) = j.Q := rfl
  have hz : ∀ y : ℝ, (0:ℝ) ^ 2 * y = 0 := fun y => by ring
  simp only [hL0, Pi.add_apply, Pi.sub_apply, Pi.mul_apply, Pi.pow_apply, Function.comp_def, zero_mul, add_zero, hsK, hS, hz,
    Real.sqrt_zero, mul_zero, ha0, hp0, hb0]
  simp only [Dline]
  ring

end line

/-! ## (b) the pointwise integration-by-parts identity on the chart -/

lemma pd_mul' (f g : X → ℝ) (i : Fin 4) (x : X)
    (hf : DifferentiableAt ℝ (fun t => f (Function.update x i t)) (x i))
    (hg : DifferentiableAt ℝ (fun t => g (Function.update x i t)) (x i)) :
    pd i (fun y => f y * g y) x = pd i f x * g x + f x * pd i g x := by
  unfold pd
  rw [deriv_fun_mul hf hg]
  simp [Function.update_eq_self]

lemma pd_sum' (h : Fin 4 → X → ℝ) (i : Fin 4) (x : X)
    (hd : ∀ c, DifferentiableAt ℝ (fun t => h c (Function.update x i t)) (x i)) :
    pd i (fun y => ∑ c, h c y) x = ∑ c, pd i (h c) x := by
  unfold pd; exact (HasDerivAt.fun_sum fun c _ => (hd c).hasDerivAt).deriv

lemma dline {f : X → ℝ} (hf : Differentiable ℝ f) (i : Fin 4) (x : X) (t0 : ℝ) :
    DifferentiableAt ℝ (fun t => f (Function.update x i t)) t0 :=
  (hf _).comp t0 (hasDerivAt_update x i t0).differentiableAt

section chart
variable {s M Lam : ℝ}

lemma dline_sgcf {x : X} (hx : x ∈ D6 (US M Lam)) (i b c : Fin 4) :
    DifferentiableAt ℝ (fun t => sgcf (vS s M Lam) (vS s M Lam) (vS s M Lam) ((Function.update x i t) 1)
      ((Function.update x i t) 2) b c) (x i) := by
  have hv : DifferentiableAt ℝ (vS s M Lam) (x 1) := (v_hasDeriv hx.1).differentiableAt
  have hs : Real.sin (x 2) ≠ 0 := hx.2.ne'
  fin_cases i <;> simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, Function.update_apply] <;> norm_num <;>
    fin_cases b <;> fin_cases c <;> simp [sgcf, Matrix.cons_val] <;> fun_prop (disch := assumption)

/-- compactly supported variation fields: inverse metric, clock, P, lambda. -/
structure Var where
  G : Fin 4 → Fin 4 → X → ℝ
  T : X → ℝ
  P : Fin 4 → X → ℝ
  lam : X → ℝ

/-- the jet of the variation fields at x. -/
def kj (δ : Var) (x : X) : Jet where
  G := fun a b => δ.G a b x
  dG := fun c a b => pd c (δ.G a b) x
  T1 := fun a => pd a δ.T x
  T2 := fun a b => pd a (fun y => pd b δ.T y) x
  P := fun c => δ.P c x
  dP := fun b c => pd b (δ.P c) x
  lam := δ.lam x

/-- the first-variation integrand: d/d eps of the matter density along j0 + eps (jet of delta). -/
def Dfv (mu gam K : ℝ) (W F : ℝ → ℝ) (v : ℝ → ℝ) (δ : Var) (x : X) : ℝ :=
  deriv (fun ε => Ldens mu gam K W F (jline (j0 v x) (kj δ x) ε)) 0

/-- the flux dropped by the integration by parts: J_b = -gam F'(0) sqrt(-g) G^bc delta-P_c (sqrt(-g) G^bc written
as the explicit table `sgcf`, equal to it on the chart). -/
def Jfl (gam dF0 : ℝ) (v : ℝ → ℝ) (δ : Var) (b : Fin 4) (y : X) : ℝ :=
  -(gam * dF0) * ∑ c, sgcf v v v (y 1) (y 2) b c * δ.P c y

lemma sg_cong (b c : Fin 4) : ∀ y ∈ D6 (US M Lam),
    Sg (j0 (vS s M Lam) y).G * gi (vS s M Lam) b c y =
      (fun r θ => sgcf (vS s M Lam) (vS s M Lam) (vS s M Lam) r θ b c) (y 1) (y 2) := by
  intro y hy
  have := US_ne hy.1
  have := hy.2.ne'
  rw [Sg_j0 _ y (US_ne hy.1) hy.2]
  fin_cases b <;> fin_cases c <;> simp [gi, gicf, sgcf, Matrix.cons_val] <;> fs_close

set_option maxRecDepth 8000 in
/-- **(b)** on the chart, the first-variation integrand is EL . delta-phi plus an explicit divergence. -/
theorem chart_identity (mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (hW : HasDerivAt W 0 0) (hF : HasDerivAt F dF0 0)
    (hs : s ^ 2 = 1) (δ : Var) (hδP : ∀ c, Differentiable ℝ (δ.P c)) {x : X} (hx : x ∈ D6 (US M Lam)) :
    Dfv mu gam K W F (vS s M Lam) δ x =
      (∑ m, ∑ n, ELg mu gam K W F (vS s M Lam) m n x * δ.G m n x) +
        (∑ c, ELP mu gam K W F (vS s M Lam) c x * δ.P c x) + ELlam mu gam K W F (vS s M Lam) x * δ.lam x +
          ∑ b, pd b (Jfl gam dF0 (vS s M Lam) δ b) x := by
  have hq : 0 < -∑ a, ∑ b, (j0 (vS s M Lam) x).G a b * (j0 (vS s M Lam) x).T1 a * (j0 (vS s M Lam) x).T1 b := by
    rw [q_j0]; norm_num
  rw [Dfv, (first_var_line (j0 _ x) (kj δ x) mu gam K W F dF0 hW hF rfl rfl (det_neg hx _) hq).deriv]
  simp only [ELP_zero mu gam K W F dF0 hW hF hs hx, ELlam_zero, ELg_value mu gam K W F hx, zero_mul,
    Finset.sum_const_zero, add_zero]
  -- the flux divergence
  have hJ : ∀ b, pd b (Jfl gam dF0 (vS s M Lam) δ b) x = -(gam * dF0) * ∑ c,
      (pd b (fun y => Sg (j0 (vS s M Lam) y).G * gi (vS s M Lam) b c y) x * δ.P c x +
        Sg (j0 (vS s M Lam) x).G * gi (vS s M Lam) b c x * pd b (δ.P c) x) := by
    intro b
    unfold Jfl
    rw [pd_const_mul, pd_sum' _ _ _ fun c => (dline_sgcf hx b b c).mul (dline (hδP c) b x _)]
    congr 1
    refine Finset.sum_congr rfl fun c _ => ?_
    rw [pd_mul' _ _ _ _ (dline_sgcf hx b b c) (dline (hδP c) b x _)]
    rw [pd_congr (isOpen_D6 isOpen_US) (sg_cong b c) hx, sg_cong b c x hx]
  have hdiv := fun c => div_identity (v2 := v2S s M Lam) isOpen_US (fun r hr => US_ne hr)
    (fun r hr => v_hasDeriv (s := s) hr) hx c
  have hA := A_j0 (fun r hr => US_ne hr) (fun r hr => v_hasDeriv (s := s) hr) (D6_sub hx)
  have GM := Gm_j0 (v_hasDeriv (s := s) hx.1) (US_ne hx.1) hx.2.ne'
  have hgl := gl_j0 (vS s M Lam) x (US_ne hx.1) hx.2.ne'
  simp only [hJ, Dline, piK, sK, Q_j0, hA, GM, hgl, sub_self, zero_pow two_ne_zero, mul_zero, zero_mul, zero_div,
    add_zero, zero_add, sub_zero, Finset.sum_const_zero]
  have hG0 : ∀ a b, (j0 (vS s M Lam) x).G a b = gi (vS s M Lam) a b x := fun _ _ => rfl
  have hl0 : (j0 (vS s M Lam) x).lam = 0 := rfl
  simp only [kj, hG0, hl0, zero_mul, Finset.sum_const_zero, add_zero]
  simp only [Fin.sum_univ_four] at hdiv ⊢
  linear_combination (gam * dF0 * δ.P 0 x) * hdiv 0 + (gam * dF0 * δ.P 1 x) * hdiv 1 +
    (gam * dF0 * δ.P 2 x) * hdiv 2 + (gam * dF0 * δ.P 3 x) * hdiv 3

/-! ## (c) the divergences integrate to zero -/

/-- admissible variations: smooth, all supports inside one compact K contained in the chart domain. -/
structure VarOK (M Lam : ℝ) (δ : Var) (K : Set X) : Prop where
  cG : ∀ a b, ContDiff ℝ ∞ (δ.G a b)
  cT : ContDiff ℝ ∞ δ.T
  cP : ∀ c, ContDiff ℝ ∞ (δ.P c)
  cl : ContDiff ℝ ∞ δ.lam
  hK : IsCompact K
  hKD : K ⊆ D6 (US M Lam)
  sG : ∀ a b, tsupport (δ.G a b) ⊆ K
  sT : tsupport δ.T ⊆ K
  sP : ∀ c, tsupport (δ.P c) ⊆ K
  sl : tsupport δ.lam ⊆ K

lemma ev_zero {f : X → ℝ} {K : Set X} (h : tsupport f ⊆ K) {x : X} (hx : x ∉ K) : f =ᶠ[nhds x] 0 :=
  notMem_tsupport_iff_eventuallyEq.mp fun h' => hx (h h')

lemma pd_ev_zero {f : X → ℝ} {x : X} (h : f =ᶠ[nhds x] 0) (i : Fin 4) : pd i f x = 0 := by
  unfold pd
  have hc : Filter.Tendsto (fun t => Function.update x i t) (nhds (x i)) (nhds x) := by
    have := (hasDerivAt_update x i (x i)).continuousAt.tendsto
    rwa [Function.update_eq_self] at this
  have h2 : (fun t => f (Function.update x i t)) =ᶠ[nhds (x i)] fun _ => 0 := hc.eventually h
  rw [h2.deriv_eq]; simp

lemma pd_ev_zero' {f : X → ℝ} {x : X} (h : f =ᶠ[nhds x] 0) (i : Fin 4) : (fun y => pd i f y) =ᶠ[nhds x] 0 :=
  h.eventuallyEq_nhds.mono fun _ hy => pd_ev_zero hy i

lemma pd_eq_fderiv {f : X → ℝ} {y : X} (hf : DifferentiableAt ℝ f y) (i : Fin 4) :
    pd i f y = fderiv ℝ f y (Pi.single i 1) := by
  have hf' : HasFDerivAt f (fderiv ℝ f y) (Function.update y i (y i)) := by
    rw [Function.update_eq_self]; exact hf.hasFDerivAt
  exact (hf'.comp_hasDerivAt (y i) (hasDerivAt_update y i (y i))).deriv

section flux
variable {s M Lam : ℝ}

lemma wS_pos {r : ℝ} (hr : r ∈ US M Lam) : 0 < wS M Lam r := by
  have h := hr.2; unfold fS at h; unfold wS; linarith

lemma vS_contDiffAt {r : ℝ} (hr : r ∈ US M Lam) {n : WithTop ℕ∞} : ContDiffAt ℝ n (vS s M Lam) r := by
  have h0 : r ≠ 0 := US_ne hr
  have hw : ContDiffAt ℝ n (wS M Lam) r := by unfold wS; fun_prop (disch := assumption)
  exact contDiffAt_const.mul (hw.sqrt (wS_pos hr).ne')

lemma Jfl_contDiffOn (gam dF0 : ℝ) (δ : Var) (hP : ∀ c, ContDiff ℝ ∞ (δ.P c)) (b : Fin 4) :
    ContDiffOn ℝ 1 (Jfl gam dF0 (vS s M Lam) δ b) (D6 (US M Lam)) := by
  intro y hy
  refine ContDiffAt.contDiffWithinAt ?_
  have hv : ContDiffAt ℝ 1 (fun y : X => vS s M Lam (y 1)) y :=
    ContDiffAt.comp (g := vS s M Lam) (f := fun y : X => y 1) y (vS_contDiffAt (s := s) hy.1)
      (contDiff_apply ℝ ℝ (1 : Fin 4)).contDiffAt
  have hs : Real.sin (y 2) ≠ 0 := hy.2.ne'
  have hP1 : ∀ c, ContDiffAt ℝ 1 (δ.P c) y := fun c => ((hP c).of_le (by simp)).contDiffAt
  have h2 : ContDiffAt ℝ 1 (fun y : X => y 2) y := (contDiff_apply ℝ ℝ (2 : Fin 4)).contDiffAt
  have h1 : ContDiffAt ℝ 1 (fun y : X => y 1) y := (contDiff_apply ℝ ℝ (1 : Fin 4)).contDiffAt
  have hsin : ContDiffAt ℝ 1 (fun y : X => Real.sin (y 2)) y := Real.contDiff_sin.contDiffAt.comp y h2
  have hinv : ContDiffAt ℝ 1 (fun y : X => (Real.sin (y 2))⁻¹) y := hsin.inv hs
  unfold Jfl
  fin_cases b <;> simp only [Fin.sum_univ_four, sgcf, Matrix.cons_val, Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk] <;>
    norm_num <;> fun_prop (disch := assumption)

lemma Jfl_supp (gam dF0 : ℝ) {δ : Var} {K : Set X} (hKc : IsClosed K) (hP : ∀ c, tsupport (δ.P c) ⊆ K) (b : Fin 4) :
    tsupport (Jfl gam dF0 (vS s M Lam) δ b) ⊆ K := by
  refine closure_minimal (fun y hy => ?_) hKc
  by_contra hyK
  apply hy
  have : ∀ c, δ.P c y = 0 := fun c => (ev_zero (hP c) hyK).self_of_nhds
  simp [Jfl, this]

variable {gam dF0 : ℝ} {δ : Var} {K : Set X}

lemma Jfl_ev_zero (hok : VarOK M Lam δ K) (b : Fin 4) {x : X} (hx : x ∉ K) :
    Jfl gam dF0 (vS s M Lam) δ b =ᶠ[nhds x] 0 :=
  ev_zero (Jfl_supp gam dF0 hok.hK.isClosed hok.sP b) hx

lemma Jfl_diff (hok : VarOK M Lam δ K) (b : Fin 4) {y : X} (hy : y ∈ D6 (US M Lam)) :
    DifferentiableAt ℝ (Jfl gam dF0 (vS s M Lam) δ b) y :=
  ((Jfl_contDiffOn gam dF0 δ hok.cP b).contDiffAt ((isOpen_D6 isOpen_US).mem_nhds hy)).differentiableAt
    (by norm_num)

lemma pdJ_supp (hok : VarOK M Lam δ K) (b : Fin 4) :
    tsupport (fun y => pd b (Jfl gam dF0 (vS s M Lam) δ b) y) ⊆ K := by
  refine closure_minimal (fun y hy => ?_) hok.hK.isClosed
  by_contra hyK
  exact hy (pd_ev_zero (Jfl_ev_zero hok b hyK) b)

lemma pdJ_cont (hok : VarOK M Lam δ K) (b : Fin 4) :
    Continuous (fun y => pd b (Jfl gam dF0 (vS s M Lam) δ b) y) := by
  have hO : IsOpen (D6 (US M Lam)) := isOpen_D6 isOpen_US
  have hc : ContinuousOn (fun y => fderiv ℝ (Jfl gam dF0 (vS s M Lam) δ b) y (Pi.single b 1)) (D6 (US M Lam)) :=
    ((Jfl_contDiffOn gam dF0 δ hok.cP b).continuousOn_fderiv_of_isOpen hO le_rfl).clm_apply continuousOn_const
  refine (hc.congr fun y hy => pd_eq_fderiv (Jfl_diff hok b hy) b).continuous_of_tsupport_subset hO
    ((pdJ_supp hok b).trans hok.hKD)

lemma J_cont (hok : VarOK M Lam δ K) (b : Fin 4) : Continuous (Jfl gam dF0 (vS s M Lam) δ b) :=
  (Jfl_contDiffOn gam dF0 δ hok.cP b).continuousOn.continuous_of_tsupport_subset (isOpen_D6 isOpen_US)
    ((Jfl_supp gam dF0 hok.hK.isClosed hok.sP b).trans hok.hKD)

lemma J_line (hok : VarOK M Lam δ K) (b : Fin 4) (x : X) :
    HasLineDerivAt ℝ (Jfl gam dF0 (vS s M Lam) δ b) (pd b (Jfl gam dF0 (vS s M Lam) δ b) x) x (Pi.single b 1) := by
  by_cases hx : x ∈ D6 (US M Lam)
  · rw [pd_eq_fderiv (Jfl_diff hok b hx) b]
    exact (Jfl_diff hok b hx).hasFDerivAt.hasLineDerivAt _
  · have hxK : x ∉ K := fun h => hx (hok.hKD h)
    have h0 := Jfl_ev_zero (s := s) (gam := gam) (dF0 := dF0) hok b hxK
    rw [pd_ev_zero h0 b]
    have : HasFDerivAt (Jfl gam dF0 (vS s M Lam) δ b) (0 : X →L[ℝ] ℝ) x :=
      (hasFDerivAt_const (0:ℝ) x).congr_of_eventuallyEq h0
    simpa using this.hasLineDerivAt (Pi.single b 1)

/-- **(c)** the dropped total derivative integrates to zero (Mathlib's integration by parts for line derivatives,
with the constant 1 as the second factor). -/
theorem div_integral_zero (hok : VarOK M Lam δ K) (b : Fin 4) :
    ∫ x, pd b (Jfl gam dF0 (vS s M Lam) δ b) x = 0 := by
  have hJc : HasCompactSupport (Jfl gam dF0 (vS s M Lam) δ b) :=
    hok.hK.of_isClosed_subset (isClosed_tsupport _) (Jfl_supp gam dF0 hok.hK.isClosed hok.sP b)
  have hdc : HasCompactSupport (fun y => pd b (Jfl gam dF0 (vS s M Lam) δ b) y) :=
    hok.hK.of_isClosed_subset (isClosed_tsupport _) (pdJ_supp hok b)
  have iJ : MeasureTheory.Integrable (Jfl gam dF0 (vS s M Lam) δ b) :=
    (J_cont hok b).integrable_of_hasCompactSupport hJc
  have idJ : MeasureTheory.Integrable (fun y => pd b (Jfl gam dF0 (vS s M Lam) δ b) y) :=
    (pdJ_cont hok b).integrable_of_hasCompactSupport hdc
  have h := integral_bilinear_hasLineDerivAt_right_eq_neg_left_of_integrable (μ := MeasureTheory.volume)
    (f := Jfl gam dF0 (vS s M Lam) δ b) (f' := fun x => pd b (Jfl gam dF0 (vS s M Lam) δ b) x)
    (g := fun _ => (1:ℝ)) (g' := fun _ => (0:ℝ)) (v := Pi.single b 1) (B := ContinuousLinearMap.mul ℝ ℝ)
    (by simpa using idJ) (by simp) (by simpa using iJ) (fun x _ => J_line hok b x)
    (fun x _ => by simpa using ((hasFDerivAt_const (1:ℝ) x).hasLineDerivAt (Pi.single b (1:ℝ))))
  simp at h
  linarith

/-- off the supports the variation jet vanishes and so does the first-variation integrand. -/
lemma Dfv_off (mu gam' K' : ℝ) (W F : ℝ → ℝ) (hok : VarOK M Lam δ K) {x : X} (hx : x ∉ K) :
    Dfv mu gam' K' W F (vS s M Lam) δ x = 0 := by
  have hG := fun a b => ev_zero (hok.sG a b) hx
  have hT := ev_zero hok.sT hx
  have hP := fun c => ev_zero (hok.sP c) hx
  have hl := ev_zero hok.sl hx
  have hk : ∀ ε, jline (j0 (vS s M Lam) x) (kj δ x) ε = jline (j0 (vS s M Lam) x) (kj δ x) 0 := by
    intro ε
    have e1 : ∀ a b, δ.G a b x = 0 := fun a b => (hG a b).self_of_nhds
    have e2 : ∀ c a b, pd c (δ.G a b) x = 0 := fun c a b => pd_ev_zero (hG a b) c
    have e3 : ∀ a, pd a δ.T x = 0 := fun a => pd_ev_zero hT a
    have e4 : ∀ a b, pd a (fun y => pd b δ.T y) x = 0 := fun a b => pd_ev_zero (pd_ev_zero' hT b) a
    have e5 : ∀ c, δ.P c x = 0 := fun c => (hP c).self_of_nhds
    have e6 : ∀ b c, pd b (δ.P c) x = 0 := fun b c => pd_ev_zero (hP c) b
    have e7 : δ.lam x = 0 := hl.self_of_nhds
    simp only [jline, kj, e1, e2, e3, e4, e5, e6, e7, mul_zero]
    congr 1
    funext a b; simp [lineM]
  unfold Dfv
  rw [show (fun ε => Ldens mu gam' K' W F (jline (j0 (vS s M Lam) x) (kj δ x) ε)) =
    fun _ => Ldens mu gam' K' W F (jline (j0 (vS s M Lam) x) (kj δ x) 0) from funext fun ε => by rw [hk ε]]
  simp

/-- **(c), integrated.** For every admissible variation, the first variation of the matter action of (A) on the
stealth hole vanishes: int (d/d eps L_m) = 0 (A6's hypotheses W(0) = W'(0) = F(0) = 0; F'(0) arbitrary). -/
theorem matter_first_variation_zero (hs : s ^ 2 = 1) (mu K' : ℝ) (W F : ℝ → ℝ) (hW : HasDerivAt W 0 0)
    (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hok : VarOK M Lam δ K) :
    ∫ x, Dfv mu gam K' W F (vS s M Lam) δ x = 0 := by
  have hpt : (fun x => Dfv mu gam K' W F (vS s M Lam) δ x) =
      fun x => ∑ b, pd b (Jfl gam dF0 (vS s M Lam) δ b) x := by
    funext x
    by_cases hxD : x ∈ D6 (US M Lam)
    · rw [chart_identity mu gam K' W F dF0 hW hF hs δ (fun c => (hok.cP c).differentiable (by simp)) hxD]
      simp only [ELg_value mu gam K' W F hxD, hW0, hF0, ELP_zero mu gam K' W F dF0 hW hF hs hxD, ELlam_zero]
      simp
    · have hxK : x ∉ K := fun h => hxD (hok.hKD h)
      rw [Dfv_off mu gam K' W F hok hxK]
      simp [pd_ev_zero (Jfl_ev_zero (s := s) (gam := gam) (dF0 := dF0) hok _ hxK)]
  rw [hpt, MeasureTheory.integral_finsetSum _ fun b _ =>
    (pdJ_cont hok b).integrable_of_hasCompactSupport
      (hok.hK.of_isClosed_subset (isClosed_tsupport _) (pdJ_supp hok b))]
  simp [div_integral_zero hok]

end flux

/-- **Hilbert's variation, integrated form: the one cited premise.**
Locator (equation level): S. M. Carroll, "Lecture Notes on General Relativity", arXiv:gr-qc/9712019v1 (1997),
ch. 4, pp. 114-116: eq. (4.56) splits delta int d^n x sqrt(-g) R into (dS)_1 + (dS)_2 + (dS)_3; eq. (4.61) drops
(dS)_1 = int sqrt(-g) nabla_s(...) by Stokes for variations vanishing at infinity (compact support here); eq. (4.65)
delta sqrt(-g) = -(1/2) sqrt(-g) g_mn delta g^mn (proved in Lean as A6's `Sg_line`); eq. (4.66)
delta int d^n x sqrt(-g) R = int d^n x sqrt(-g) (R_mn - (1/2) R g_mn) delta g^mn. Original: D. Hilbert, Nachr. Ges.
Wiss. Goettingen, Math.-Phys. Kl. (1915) 395-407.
How the premise sits on (4.66): the varied variable is the inverse metric G^mn = g^mn (`δ.G`), symmetric (`hsym`, as
in Carroll); the measure is d^4x with sqrt(-g) = `Sg` (A6 `Sg_j0`: r^2 sin theta); `Ric` is R^a_bac with
R^r_sln = d_l Gam^r_ns - d_n Gam^r_ls + ..., the convention under which (4.60) holds as printed; the Lambda term
-2 Lam sqrt(-g) varies by (4.65) to + Lam sqrt(-g) g_mn delta g^mn, giving `Ein` = G_mn + Lam g_mn; the factor
1/(4K) multiplies both sides; variations are smooth with compact support inside the chart domain, a subclass of
Carroll's. `dSgrav` is that first variation as a function of the variation (Lean defines no gravity action). -/
def HilbertIntegrated (s M Lam K : ℝ) (dSgrav : Var → ℝ) : Prop :=
  ∀ (δ : Var) (Kset : Set X), VarOK M Lam δ Kset → (∀ a b x, δ.G a b x = δ.G b a x) →
    dSgrav δ = ∫ x, ∑ m, ∑ n, Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K) * δ.G m n x

/-- **A7 main theorem.** Under Hilbert's integrated variation alone, the stealth hole makes the action of (A)
stationary: for every admissible compactly supported variation of all fields, gravity's first variation plus the
integral of the matter density's first variation is zero. The matter integration by parts (D41) is proved here. -/
theorem stealth_stationary {gam dF0 : ℝ} {δ : Var} {K : Set X} (hs : s ^ 2 = 1) (mu K' : ℝ) (W F : ℝ → ℝ) (hW : HasDerivAt W 0 0)
    (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (dSgrav : Var → ℝ)
    (hH : HilbertIntegrated s M Lam K' dSgrav) (hok : VarOK M Lam δ K) (hsym : ∀ a b x, δ.G a b x = δ.G b a x) :
    dSgrav δ + ∫ x, Dfv mu gam K' W F (vS s M Lam) δ x = 0 := by
  rw [matter_first_variation_zero hs mu K' W F hW hW0 hF hF0 hok, hH δ K hok hsym, add_zero]
  have : (fun x => ∑ m, ∑ n, Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K') * δ.G m n x) =
      fun _ => 0 := by
    funext x
    by_cases hxD : x ∈ D6 (US M Lam)
    · simp [sds_einstein hs (D6_sub hxD)]
    · have hxK : x ∉ K := fun h => hxD (hok.hKD h)
      simp [(ev_zero (hok.sG _ _) hxK).self_of_nhds]
  simp [this]

/-! ## (d) the interchange: joint continuity, uniform bounds, dominated differentiation -/

lemma pd_contAt_of_contDiffOn {f : X → ℝ} {U : Set X} (hU : IsOpen U) (hf : ContDiffOn ℝ 1 f U) (i : Fin 4)
    {y : X} (hy : y ∈ U) : ContinuousAt (fun z => pd i f z) y := by
  have hc : ContinuousAt (fun z => fderiv ℝ f z (Pi.single i 1)) y :=
    (((hf.continuousOn_fderiv_of_isOpen hU le_rfl).clm_apply continuousOn_const).continuousAt (hU.mem_nhds hy))
  refine hc.congr ?_
  filter_upwards [hU.mem_nhds hy] with z hz
  exact (pd_eq_fderiv ((hf.contDiffAt (hU.mem_nhds hz)).differentiableAt (by norm_num)) i).symm

lemma pd_smooth {f : X → ℝ} (hf : ContDiff ℝ ∞ f) (i : Fin 4) : ContDiff ℝ ∞ (fun z => pd i f z) := by
  have : (fun z => pd i f z) = fun z => fderiv ℝ f z (Pi.single i 1) :=
    funext fun z => pd_eq_fderiv (hf.differentiable (by simp) z) i
  rw [this]
  exact (hf.fderiv_right le_rfl).clm_apply contDiff_const

lemma pd_cont {f : X → ℝ} (hf : ContDiff ℝ ∞ f) (i : Fin 4) : Continuous (fun z => pd i f z) :=
  (pd_smooth hf i).continuous

lemma gi_contDiffOn (a b : Fin 4) : ContDiffOn ℝ 1 (gi (vS s M Lam) a b) (D6 (US M Lam)) := by
  intro y hy
  refine ContDiffAt.contDiffWithinAt ?_
  have hv : ContDiffAt ℝ 1 (fun y : X => vS s M Lam (y 1)) y :=
    ContDiffAt.comp (g := vS s M Lam) (f := fun y : X => y 1) y (vS_contDiffAt (s := s) hy.1)
      (contDiff_apply ℝ ℝ (1 : Fin 4)).contDiffAt
  have hs : Real.sin (y 2) ≠ 0 := hy.2.ne'
  have hr : y 1 ≠ 0 := US_ne hy.1
  have h2 : ContDiffAt ℝ 1 (fun y : X => y 2) y := (contDiff_apply ℝ ℝ (2 : Fin 4)).contDiffAt
  have h1 : ContDiffAt ℝ 1 (fun y : X => y 1) y := (contDiff_apply ℝ ℝ (1 : Fin 4)).contDiffAt
  have hsin : ContDiffAt ℝ 1 (fun y : X => Real.sin (y 2)) y := Real.contDiff_sin.contDiffAt.comp y h2
  have hr2 : ContDiffAt ℝ 1 (fun y : X => (y 1 ^ 2)⁻¹) y := (h1.pow 2).inv (pow_ne_zero 2 hr)
  have hrs : ContDiffAt ℝ 1 (fun y : X => (y 1 ^ 2 * Real.sin (y 2) ^ 2)⁻¹) y :=
    ((h1.pow 2).mul (hsin.pow 2)).inv (mul_ne_zero (pow_ne_zero 2 hr) (pow_ne_zero 2 hs))
  have hs2 : Real.sin (y 2) ^ 2 ≠ 0 := pow_ne_zero 2 hs
  have hr2' : y 1 ^ 2 ≠ 0 := pow_ne_zero 2 hr
  rw [gi_eq]
  fin_cases a <;> fin_cases b <;> simp only [gicf, Matrix.cons_val, Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk] <;>
    norm_num <;> fun_prop (disch := assumption)

/-- the varied jet as a function of (eps, x). -/
def Jp (v : ℝ → ℝ) (δ : Var) (p : ℝ × X) : Jet := jline (j0 v p.2) (kj δ p.2) p.1

/-- the varied density Phi(eps, x). -/
def Phi (mu gam K : ℝ) (W F : ℝ → ℝ) (v : ℝ → ℝ) (δ : Var) (p : ℝ × X) : ℝ := Ldens mu gam K W F (Jp v δ p)

section joint
variable {δ : Var} {K : Set X}

lemma Jp_cont (hok : VarOK M Lam δ K) {p : ℝ × X} (hp : p.2 ∈ D6 (US M Lam)) :
    (∀ a b, ContinuousAt (fun q => (Jp (vS s M Lam) δ q).G a b) p) ∧
    (∀ c a b, ContinuousAt (fun q => (Jp (vS s M Lam) δ q).dG c a b) p) ∧
    (∀ a, ContinuousAt (fun q => (Jp (vS s M Lam) δ q).T1 a) p) ∧
    (∀ a b, ContinuousAt (fun q => (Jp (vS s M Lam) δ q).T2 a b) p) ∧
    (∀ a, ContinuousAt (fun q => (Jp (vS s M Lam) δ q).P a) p) ∧
    (∀ a b, ContinuousAt (fun q => (Jp (vS s M Lam) δ q).dP a b) p) ∧
    ContinuousAt (fun q => (Jp (vS s M Lam) δ q).lam) p := by
  have hO : IsOpen (D6 (US M Lam)) := isOpen_D6 isOpen_US
  have sn : ContinuousAt (fun q : ℝ × X => q.2) p := continuousAt_snd
  have fs : ContinuousAt (fun q : ℝ × X => q.1) p := continuousAt_fst
  have cs : ∀ {f : X → ℝ}, Continuous f → ContinuousAt (fun q : ℝ × X => f q.2) p :=
    fun hf => hf.continuousAt.comp sn
  have cgi : ∀ a b, ContinuousAt (fun q : ℝ × X => gi (vS s M Lam) a b q.2) p := fun a b =>
    ContinuousAt.comp (g := gi (vS s M Lam) a b) (f := fun q : ℝ × X => q.2)
      (((gi_contDiffOn (s := s) a b).continuousOn).continuousAt (hO.mem_nhds hp)) sn
  have cdgi : ∀ c a b, ContinuousAt (fun q : ℝ × X => pd c (gi (vS s M Lam) a b) q.2) p := fun c a b =>
    ContinuousAt.comp (g := fun y => pd c (gi (vS s M Lam) a b) y) (f := fun q : ℝ × X => q.2)
      (pd_contAt_of_contDiffOn hO (gi_contDiffOn (s := s) a b) c hp) sn
  have hT : ∀ a, (fun q : ℝ × X => pd a Tc q.2) = fun _ => if a = 0 then (1:ℝ) else 0 :=
    fun a => funext fun q => pdT a q.2
  refine ⟨fun a b => ?_, fun c a b => ?_, fun a => ?_, fun a b => ?_, fun a => ?_, fun a b => ?_, ?_⟩
  · exact (cgi a b).add (fs.mul (cs (hok.cG a b).continuous))
  · exact (cdgi c a b).add (fs.mul (cs (pd_cont (hok.cG a b) c)))
  · show ContinuousAt (fun q : ℝ × X => pd a Tc q.2 + q.1 * pd a δ.T q.2) p
    rw [show (fun q : ℝ × X => pd a Tc q.2 + q.1 * pd a δ.T q.2) =
      fun q => (if a = 0 then (1:ℝ) else 0) + q.1 * pd a δ.T q.2 from funext fun q => by rw [pdT]]
    exact continuousAt_const.add (fs.mul (cs (pd_cont hok.cT a)))
  · show ContinuousAt (fun q : ℝ × X => (j0 (vS s M Lam) q.2).T2 a b + q.1 * pd a (fun y => pd b δ.T y) q.2) p
    simp only [T2_j0, Pi.zero_apply, zero_add]
    exact fs.mul (cs (pd_cont (pd_smooth hok.cT b) a))
  · show ContinuousAt (fun q : ℝ × X => (0:ℝ) + q.1 * δ.P a q.2) p
    exact continuousAt_const.add (fs.mul (cs (hok.cP a).continuous))
  · show ContinuousAt (fun q : ℝ × X => (0:ℝ) + q.1 * pd a (δ.P b) q.2) p
    exact continuousAt_const.add (fs.mul (cs (pd_cont (hok.cP b) a)))
  · show ContinuousAt (fun q : ℝ × X => (0:ℝ) + q.1 * δ.lam q.2) p
    exact continuousAt_const.add (fs.mul (cs hok.cl.continuous))

/-- a uniform eps-window over K in which det G < 0 and Q > 0 along the variation. -/
lemma window (hok : VarOK M Lam δ K) : ∀ᶠ ε in nhds (0:ℝ), ∀ x ∈ K,
    det4 (Jp (vS s M Lam) δ (ε, x)).G < 0 ∧
      0 < -∑ a, ∑ b, (Jp (vS s M Lam) δ (ε, x)).G a b * (Jp (vS s M Lam) δ (ε, x)).T1 a *
        (Jp (vS s M Lam) δ (ε, x)).T1 b := by
  refine hok.hK.eventually_forall_of_forall_eventually fun x hx => ?_
  have hxD := hok.hKD hx
  obtain ⟨cG, -, cT1, -⟩ := Jp_cont (s := s) hok (p := (0, x)) hxD
  have h0 : Jp (vS s M Lam) δ (0, x) = j0 (vS s M Lam) x := jline_zero _ _
  have hdet := cont_det (Jp (vS s M Lam) δ) (0, x) cG
  have hq : ContinuousAt (fun q => -∑ a, ∑ b, (Jp (vS s M Lam) δ q).G a b * (Jp (vS s M Lam) δ q).T1 a *
      (Jp (vS s M Lam) δ q).T1 b) (0, x) :=
    (cfs fun a _ => cfs fun b _ => ((cG a b).mul (cT1 a)).mul (cT1 b)).neg
  have e1 := hdet.eventually (gt_mem_nhds (a := (0:ℝ)) (by show det4 (Jp (vS s M Lam) δ (0, x)).G < 0; rw [h0]; exact det_neg hxD _))
  have e2 := hq.eventually (lt_mem_nhds (a := (0:ℝ)) (by
    show (0:ℝ) < -∑ a, ∑ b, (Jp (vS s M Lam) δ (0, x)).G a b * (Jp (vS s M Lam) δ (0, x)).T1 a *
      (Jp (vS s M Lam) δ (0, x)).T1 b
    rw [h0, q_j0]; norm_num))
  exact e1.and e2

end joint

/-! ### the density along the line, written through four carriers -/

lemma abs_add_five (a b c d e : ℝ) : |a + b + c + d + e| ≤ |a| + |b| + |c| + |d| + |e| := by
  calc |a + b + c + d + e| ≤ |a + b + c + d| + |e| := abs_add_le _ _
    _ ≤ |a + b + c| + |d| + |e| := by gcongr; exact abs_add_le _ _
    _ ≤ |a + b| + |c| + |d| + |e| := by gcongr; exact abs_add_le _ _
    _ ≤ |a| + |b| + |c| + |d| + |e| := by gcongr; exact abs_add_le _ _

def aL (j k : Jet) (ε : ℝ) : ℝ := ∑ x, ∑ y, (jline j k ε).G x y * k.P x * (jline j k ε).A y
def cL (j k : Jet) (ε : ℝ) : ℝ := ∑ x, ∑ y, (jline j k ε).G x y * k.P x * k.P y
def pL (j k : Jet) (ε : ℝ) : ℝ := (∑ x, ∑ y, (jline j k ε).G x y * (k.dP x y - ∑ d, (jline j k ε).Gm d x y * k.P d)) -
    ∑ x, ∑ y, (jline j k ε).G x y * k.P x * (jline j k ε).A y
def bL (j k : Jet) (ε : ℝ) : ℝ := ∑ x, (jline j k ε).nu x * k.P x

lemma Ldens_line (mu gam K : ℝ) (W F : ℝ → ℝ) (j k : Jet) (hjP : j.P = 0) (hjdP : j.dP = 0) (ε : ℝ) :
    Ldens mu gam K W F (jline j k ε) = Sg (jline j k ε).G *
      (mu ^ 2 * ((jline j k ε).Q - 1) ^ 2 / (2 * K) + ε * aL j k ε -
        W (K * Real.sqrt (ε ^ 2 * cL j k ε)) - gam * F (ε * pL j k ε) + (j.lam + ε * k.lam) * (ε * bL j k ε)) := by
  have hP : (jline j k ε).P = fun x => ε * k.P x := by funext x; simp [jline, hjP]
  have hdP : (jline j k ε).dP = fun x y => ε * k.dP x y := by funext x y; simp [jline, hjdP]
  have e1 : ∑ x, ∑ y, (jline j k ε).G x y * (jline j k ε).P x * (jline j k ε).A y = ε * aL j k ε := by
    simp only [aL, hP, Fin.sum_univ_four]; ring
  have e2 : (jline j k ε).Pn = Real.sqrt (ε ^ 2 * cL j k ε) := by
    simp only [Jet.Pn, cL, hP]; congr 1; simp only [Fin.sum_univ_four]; ring
  have e3 : (jline j k ε).Pi = ε * pL j k ε := by
    simp only [Jet.Pi, pL, hP, hdP, Fin.sum_univ_four]; ring
  have e4 : ∑ x, (jline j k ε).nu x * (jline j k ε).P x = ε * bL j k ε := by
    simp only [bL, hP, Fin.sum_univ_four]; ring
  unfold Ldens
  rw [e1, e2, e3, e4]
  rfl

/-- the quadratic -G^ab T_a T_b along the line, minus its value at 0, is eps times a polynomial remainder. -/
def rq (j k : Jet) (ε : ℝ) : ℝ :=
  (-∑ a, ∑ b, (k.G a b * j.T1 a * j.T1 b + j.G a b * k.T1 a * j.T1 b + j.G a b * j.T1 a * k.T1 b)) +
    ε * (-∑ a, ∑ b, (k.G a b * k.T1 a * j.T1 b + k.G a b * j.T1 a * k.T1 b + j.G a b * k.T1 a * k.T1 b)) +
      ε ^ 2 * (-∑ a, ∑ b, k.G a b * k.T1 a * k.T1 b)

lemma q_line (j k : Jet) (ε : ℝ) :
    -∑ a, ∑ b, (jline j k ε).G a b * (jline j k ε).T1 a * (jline j k ε).T1 b =
      (-∑ a, ∑ b, j.G a b * j.T1 a * j.T1 b) + ε * rq j k ε := by
  simp only [jline, lineM, rq, Fin.sum_univ_four]; ring

lemma sqrt_sub_one_le {y : ℝ} (hy : 0 ≤ y) : |Real.sqrt y - 1| ≤ |y - 1| := by
  have h1 : (Real.sqrt y - 1) * (Real.sqrt y + 1) = y - 1 := by
    have := Real.sq_sqrt hy; nlinarith
  have h2 : 1 ≤ Real.sqrt y + 1 := by linarith [Real.sqrt_nonneg y]
  rw [← h1, abs_mul, abs_of_pos (by linarith : (0:ℝ) < Real.sqrt y + 1)]
  nlinarith [abs_nonneg (Real.sqrt y - 1)]

lemma small_W {W : ℝ → ℝ} (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) :
    ∃ d > 0, ∀ y : ℝ, |y| < d → |W y| ≤ |y| := by
  rw [hasDerivAt_iff_isLittleO_nhds_zero] at hW
  have := hW.bound (c := 1) one_pos
  obtain ⟨d, hd, h⟩ := Metric.eventually_nhds_iff.mp this
  refine ⟨d, hd, fun y hy => ?_⟩
  have := h (by simpa using hy)
  simpa [hW0] using this

lemma small_F {F : ℝ → ℝ} {dF0 : ℝ} (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) :
    ∃ d > 0, ∀ y : ℝ, |y| < d → |F y| ≤ (|dF0| + 1) * |y| := by
  rw [hasDerivAt_iff_isLittleO_nhds_zero] at hF
  have := hF.bound (c := 1) one_pos
  obtain ⟨d, hd, h⟩ := Metric.eventually_nhds_iff.mp this
  refine ⟨d, hd, fun y hy => ?_⟩
  have h' := h (by simpa using hy)
  simp only [zero_add, hF0, sub_zero, smul_eq_mul, Real.norm_eq_abs, one_mul] at h'
  calc |F y| = |(F y - y * dF0) + y * dF0| := by ring_nf
    _ ≤ |F y - y * dF0| + |y * dF0| := abs_add_le _ _
    _ ≤ |y| + |y| * |dF0| := by rw [abs_mul]; linarith
    _ = (|dF0| + 1) * |y| := by ring

section bound
variable {δ : Var} {K : Set X}

/-- continuity in (eps, x) of the carriers, where det G < 0 and Q > 0 along the variation. -/
lemma carriers_cont (hok : VarOK M Lam δ K) {p : ℝ × X} (hp : p.2 ∈ D6 (US M Lam))
    (hdn : det4 (Jp (vS s M Lam) δ p).G < 0)
    (hqp : 0 < -∑ a, ∑ b, (Jp (vS s M Lam) δ p).G a b * (Jp (vS s M Lam) δ p).T1 a * (Jp (vS s M Lam) δ p).T1 b) :
    ContinuousAt (fun q => Sg (Jp (vS s M Lam) δ q).G) p ∧
    ContinuousAt (fun q : ℝ × X => aL (j0 (vS s M Lam) q.2) (kj δ q.2) q.1) p ∧
    ContinuousAt (fun q : ℝ × X => cL (j0 (vS s M Lam) q.2) (kj δ q.2) q.1) p ∧
    ContinuousAt (fun q : ℝ × X => pL (j0 (vS s M Lam) q.2) (kj δ q.2) q.1) p ∧
    ContinuousAt (fun q : ℝ × X => bL (j0 (vS s M Lam) q.2) (kj δ q.2) q.1) p ∧
    ContinuousAt (fun q : ℝ × X => rq (j0 (vS s M Lam) q.2) (kj δ q.2) q.1) p := by
  obtain ⟨cG, cdG, cT1, cT2, -, -, -⟩ := Jp_cont (s := s) hok hp
  have hQ : (Jp (vS s M Lam) δ p).Q ≠ 0 := (Real.sqrt_pos.mpr hqp).ne'
  have cA := cont_A (Jp (vS s M Lam) δ) p cG cdG cT1 cT2 hdn.ne hQ
  have cGm := cont_Gm (Jp (vS s M Lam) δ) p cG cdG hdn.ne
  have cnu := cont_nu (Jp (vS s M Lam) δ) p cG cT1 hQ
  have sn : ContinuousAt (fun q : ℝ × X => q.2) p := continuousAt_snd
  have fs : ContinuousAt (fun q : ℝ × X => q.1) p := continuousAt_fst
  have cP : ∀ c, ContinuousAt (fun q : ℝ × X => δ.P c q.2) p := fun c => (hok.cP c).continuous.continuousAt.comp sn
  have cdP : ∀ b c, ContinuousAt (fun q : ℝ × X => pd b (δ.P c) q.2) p := fun b c =>
    (pd_cont (hok.cP c) b).continuousAt.comp sn
  have hO : IsOpen (D6 (US M Lam)) := isOpen_D6 isOpen_US
  have cgi : ∀ a b, ContinuousAt (fun q : ℝ × X => gi (vS s M Lam) a b q.2) p := fun a b =>
    ContinuousAt.comp (g := gi (vS s M Lam) a b) (f := fun q : ℝ × X => q.2)
      (((gi_contDiffOn (s := s) a b).continuousOn).continuousAt (hO.mem_nhds hp)) sn
  have cdG0 : ∀ a b, ContinuousAt (fun q : ℝ × X => δ.G a b q.2) p := fun a b =>
    (hok.cG a b).continuous.continuousAt.comp sn
  have cT0 : ∀ a, ContinuousAt (fun q : ℝ × X => pd a Tc q.2) p := fun a => by
    rw [show (fun q : ℝ × X => pd a Tc q.2) = fun _ => if a = 0 then (1:ℝ) else 0 from funext fun q => pdT a q.2]
    exact continuousAt_const
  have cdT : ∀ a, ContinuousAt (fun q : ℝ × X => pd a δ.T q.2) p := fun a =>
    (pd_cont hok.cT a).continuousAt.comp sn
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · unfold Sg
    exact ((cont_det _ p cG).neg.sqrt).inv₀ (Real.sqrt_pos.mpr (neg_pos.mpr hdn)).ne'
  · show ContinuousAt (fun q => ∑ x, ∑ y, (Jp (vS s M Lam) δ q).G x y * δ.P x q.2 * (Jp (vS s M Lam) δ q).A y) p
    exact cfs fun x _ => cfs fun y _ => ((cG x y).mul (cP x)).mul (cA y)
  · show ContinuousAt (fun q => ∑ x, ∑ y, (Jp (vS s M Lam) δ q).G x y * δ.P x q.2 * δ.P y q.2) p
    exact cfs fun x _ => cfs fun y _ => ((cG x y).mul (cP x)).mul (cP y)
  · show ContinuousAt (fun q => (∑ x, ∑ y, (Jp (vS s M Lam) δ q).G x y * (pd x (δ.P y) q.2 -
      ∑ d, (Jp (vS s M Lam) δ q).Gm d x y * δ.P d q.2)) -
        ∑ x, ∑ y, (Jp (vS s M Lam) δ q).G x y * δ.P x q.2 * (Jp (vS s M Lam) δ q).A y) p
    exact (cfs fun x _ => cfs fun y _ => (cG x y).mul ((cdP x y).sub (cfs fun d _ => (cGm d x y).mul (cP d)))).sub
      (cfs fun x _ => cfs fun y _ => ((cG x y).mul (cP x)).mul (cA y))
  · show ContinuousAt (fun q => ∑ x, (Jp (vS s M Lam) δ q).nu x * δ.P x q.2) p
    exact cfs fun x _ => (cnu x).mul (cP x)
  · show ContinuousAt (fun q : ℝ × X =>
      (-∑ a, ∑ b, (δ.G a b q.2 * pd a Tc q.2 * pd b Tc q.2 + gi (vS s M Lam) a b q.2 * pd a δ.T q.2 * pd b Tc q.2 +
        gi (vS s M Lam) a b q.2 * pd a Tc q.2 * pd b δ.T q.2)) +
      q.1 * (-∑ a, ∑ b, (δ.G a b q.2 * pd a δ.T q.2 * pd b Tc q.2 + δ.G a b q.2 * pd a Tc q.2 * pd b δ.T q.2 +
        gi (vS s M Lam) a b q.2 * pd a δ.T q.2 * pd b δ.T q.2)) +
      q.1 ^ 2 * (-∑ a, ∑ b, δ.G a b q.2 * pd a δ.T q.2 * pd b δ.T q.2)) p
    exact (((cfs fun a _ => cfs fun b _ => ((((cdG0 a b).mul (cT0 a)).mul (cT0 b)).add
      (((cgi a b).mul (cdT a)).mul (cT0 b))).add (((cgi a b).mul (cT0 a)).mul (cdT b))).neg).add
      (fs.mul (cfs fun a _ => cfs fun b _ => ((((cdG0 a b).mul (cdT a)).mul (cT0 b)).add
        (((cdG0 a b).mul (cT0 a)).mul (cdT b))).add (((cgi a b).mul (cdT a)).mul (cdT b))).neg)).add
      ((fs.pow 2).mul (cfs fun a _ => cfs fun b _ => ((cdG0 a b).mul (cdT a)).mul (cdT b)).neg)

/-- **the Lipschitz bound at the base point**: |Phi(eps, x)| <= C |eps| uniformly on K for small eps. -/
lemma lip_bound (hok : VarOK M Lam δ K) (mu gam K' : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ} (hW : HasDerivAt W 0 0)
    (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) :
    ∃ e > 0, ∃ C, ∀ x ∈ K, ∀ ε : ℝ, |ε| < e → |Phi mu gam K' W F (vS s M Lam) δ (ε, x)| ≤ C * |ε| := by
  obtain ⟨e0, he0, hwin⟩ := Metric.eventually_nhds_iff.mp (window (s := s) hok)
  set e2 := min (e0 / 2) 1 with he2
  have e2pos : 0 < e2 := lt_min (by linarith) one_pos
  have e2le : e2 ≤ 1 := min_le_right _ _
  set S := Set.Icc (-e2) e2 ×ˢ K
  have hSc : IsCompact S := isCompact_Icc.prod hok.hK
  have hgood : ∀ p ∈ S, p.2 ∈ D6 (US M Lam) ∧ det4 (Jp (vS s M Lam) δ p).G < 0 ∧
      0 < -∑ a, ∑ b, (Jp (vS s M Lam) δ p).G a b * (Jp (vS s M Lam) δ p).T1 a * (Jp (vS s M Lam) δ p).T1 b := by
    rintro ⟨ε, x⟩ ⟨⟨h1, h2⟩, hx⟩
    have hd : dist ε 0 < e0 := by
      rw [Real.dist_eq, sub_zero, abs_lt]; constructor <;> linarith [min_le_left (e0 / 2) 1]
    exact ⟨hok.hKD hx, hwin hd x hx⟩
  have cc := fun p (hp : p ∈ S) => carriers_cont (s := s) hok (hgood p hp).1 (hgood p hp).2.1 (hgood p hp).2.2
  obtain ⟨BS, hBS⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).1.continuousWithinAt
  obtain ⟨Ba, hBa⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.1.continuousWithinAt
  obtain ⟨Bc, hBc⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.2.1.continuousWithinAt
  obtain ⟨Bp, hBp⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.2.2.1.continuousWithinAt
  obtain ⟨Bb, hBb⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.2.2.2.1.continuousWithinAt
  obtain ⟨Br, hBr⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.2.2.2.2.continuousWithinAt
  obtain ⟨Bl, hBl⟩ := hok.hK.exists_bound_of_continuousOn hok.cl.continuous.continuousOn
  obtain ⟨dW, hdW, hWs⟩ := small_W hW hW0
  obtain ⟨dF, hdF, hFs⟩ := small_F hF hF0
  set e := min e2 (min (dW / (|K'| * Real.sqrt |Bc| + 1)) (dF / (|Bp| + 1)))
  have epos : 0 < e := lt_min e2pos (lt_min (div_pos hdW (by positivity)) (div_pos hdF (by positivity)))
  refine ⟨e, epos, |BS| * (|mu ^ 2 / (2 * K')| * |Br| ^ 2 + |Ba| + |K'| * Real.sqrt |Bc| +
    |gam| * ((|dF0| + 1) * |Bp|) + |Bl| * |Bb|), fun x hx ε hε => ?_⟩
  have hεe2 : |ε| ≤ e2 := le_trans hε.le (min_le_left _ _)
  have hε1 : |ε| ≤ 1 := hεe2.trans e2le
  have hpS : ((ε, x) : ℝ × X) ∈ S := ⟨⟨by linarith [neg_abs_le ε], by linarith [le_abs_self ε]⟩, hx⟩
  have bS := (hBS _ hpS).trans (le_abs_self BS)
  have ba := (hBa _ hpS).trans (le_abs_self Ba)
  have bc := (hBc _ hpS).trans (le_abs_self Bc)
  have bp := (hBp _ hpS).trans (le_abs_self Bp)
  have bb := (hBb _ hpS).trans (le_abs_self Bb)
  have br := (hBr _ hpS).trans (le_abs_self Br)
  have bl := (hBl x hx).trans (le_abs_self Bl)
  simp only [Real.norm_eq_abs] at bS ba bc bp bb br bl
  have hq := (hgood _ hpS).2.2
  unfold Phi Jp at *
  simp only at bS ba bc bp bb br hq ⊢
  rw [Ldens_line mu gam K' W F (j0 (vS s M Lam) x) (kj δ x) rfl rfl ε]
  set j := j0 (vS s M Lam) x
  set k := kj δ x
  have hl0 : j.lam = 0 := rfl
  -- the mu term
  have hqe : -∑ a, ∑ b, (jline j k ε).G a b * (jline j k ε).T1 a * (jline j k ε).T1 b = 1 + ε * rq j k ε := by
    rw [q_line, q_j0]
  have hQ1 : |(jline j k ε).Q - 1| ≤ |ε| * |Br| := by
    have := sqrt_sub_one_le hq.le
    simp only [Jet.Q, Qf] at this ⊢
    rw [hqe] at this ⊢
    calc _ ≤ |1 + ε * rq j k ε - 1| := this
      _ = |ε| * |rq j k ε| := by rw [show 1 + ε * rq j k ε - 1 = ε * rq j k ε by ring, abs_mul]
      _ ≤ |ε| * |Br| := mul_le_mul_of_nonneg_left br (abs_nonneg ε)
  have t1 : |mu ^ 2 * ((jline j k ε).Q - 1) ^ 2 / (2 * K')| ≤ |ε| * (|mu ^ 2 / (2 * K')| * |Br| ^ 2) := by
    rw [show mu ^ 2 * ((jline j k ε).Q - 1) ^ 2 / (2 * K') = mu ^ 2 / (2 * K') * ((jline j k ε).Q - 1) ^ 2 by ring,
      abs_mul, abs_pow]
    have h2 : |(jline j k ε).Q - 1| ^ 2 ≤ (|ε| * |Br|) ^ 2 := pow_le_pow_left₀ (abs_nonneg _) hQ1 2
    have h3 : (|ε| * |Br|) ^ 2 ≤ |ε| * |Br| ^ 2 := by
      rw [mul_pow]
      exact mul_le_mul_of_nonneg_right (by nlinarith [hε1, abs_nonneg ε]) (sq_nonneg _)
    calc |mu ^ 2 / (2 * K')| * |(jline j k ε).Q - 1| ^ 2 ≤ |mu ^ 2 / (2 * K')| * (|ε| * |Br| ^ 2) :=
          mul_le_mul_of_nonneg_left (h2.trans h3) (abs_nonneg _)
      _ = _ := by ring
  have t2 : |ε * aL j k ε| ≤ |ε| * |Ba| := by rw [abs_mul]; exact mul_le_mul_of_nonneg_left ba (abs_nonneg ε)
  -- the W term
  have hsq : Real.sqrt (ε ^ 2 * cL j k ε) ≤ |ε| * Real.sqrt |Bc| := by
    calc Real.sqrt (ε ^ 2 * cL j k ε) ≤ Real.sqrt (ε ^ 2 * |Bc|) :=
          Real.sqrt_le_sqrt (mul_le_mul_of_nonneg_left ((le_abs_self _).trans bc) (sq_nonneg ε))
      _ = |ε| * Real.sqrt |Bc| := by rw [Real.sqrt_mul (sq_nonneg ε), Real.sqrt_sq_eq_abs]
  have hyW : |K' * Real.sqrt (ε ^ 2 * cL j k ε)| ≤ |ε| * (|K'| * Real.sqrt |Bc|) := by
    rw [abs_mul, abs_of_nonneg (Real.sqrt_nonneg _)]
    calc |K'| * Real.sqrt (ε ^ 2 * cL j k ε) ≤ |K'| * (|ε| * Real.sqrt |Bc|) :=
          mul_le_mul_of_nonneg_left hsq (abs_nonneg _)
      _ = _ := by ring
  have t3 : |W (K' * Real.sqrt (ε ^ 2 * cL j k ε))| ≤ |ε| * (|K'| * Real.sqrt |Bc|) := by
    refine (hWs _ ?_).trans hyW
    have hlt : |ε| < dW / (|K'| * Real.sqrt |Bc| + 1) :=
      lt_of_lt_of_le hε ((min_le_right _ _).trans (min_le_left _ _))
    have hpos : 0 < |K'| * Real.sqrt |Bc| + 1 := by positivity
    rw [lt_div_iff₀ hpos] at hlt
    nlinarith [abs_nonneg ε, mul_nonneg (abs_nonneg K') (Real.sqrt_nonneg |Bc|)]
  -- the F term
  have hyF : |ε * pL j k ε| ≤ |ε| * |Bp| := by rw [abs_mul]; exact mul_le_mul_of_nonneg_left bp (abs_nonneg ε)
  have t4 : |gam * F (ε * pL j k ε)| ≤ |ε| * (|gam| * ((|dF0| + 1) * |Bp|)) := by
    have hlt : |ε| < dF / (|Bp| + 1) := lt_of_lt_of_le hε ((min_le_right _ _).trans (min_le_right _ _))
    rw [lt_div_iff₀ (by positivity)] at hlt
    have hsm : |ε * pL j k ε| < dF := by nlinarith [abs_nonneg ε, abs_nonneg Bp]
    have := hFs _ hsm
    rw [abs_mul]
    calc |gam| * |F (ε * pL j k ε)| ≤ |gam| * ((|dF0| + 1) * (|ε| * |Bp|)) :=
          mul_le_mul_of_nonneg_left (this.trans (mul_le_mul_of_nonneg_left hyF (by positivity))) (abs_nonneg _)
      _ = _ := by ring
  have t5 : |(j.lam + ε * k.lam) * (ε * bL j k ε)| ≤ |ε| * (|Bl| * |Bb|) := by
    rw [hl0, zero_add, abs_mul, abs_mul, abs_mul]
    have hk : |k.lam| ≤ |Bl| := by simpa [k, kj] using bl
    calc |ε| * |k.lam| * (|ε| * |bL j k ε|) ≤ |ε| * |Bl| * (1 * |Bb|) := by
          apply mul_le_mul (mul_le_mul_of_nonneg_left hk (abs_nonneg _))
            (mul_le_mul hε1 bb (abs_nonneg _) zero_le_one) (by positivity) (by positivity)
      _ = _ := by ring
  rw [abs_mul]
  have hsum : |mu ^ 2 * ((jline j k ε).Q - 1) ^ 2 / (2 * K') + ε * aL j k ε - W (K' * Real.sqrt (ε ^ 2 * cL j k ε)) -
      gam * F (ε * pL j k ε) + (j.lam + ε * k.lam) * (ε * bL j k ε)| ≤
      |ε| * (|mu ^ 2 / (2 * K')| * |Br| ^ 2 + |Ba| + |K'| * Real.sqrt |Bc| + |gam| * ((|dF0| + 1) * |Bp|) +
        |Bl| * |Bb|) := by
    have := abs_add_five (mu ^ 2 * ((jline j k ε).Q - 1) ^ 2 / (2 * K')) (ε * aL j k ε)
      (-W (K' * Real.sqrt (ε ^ 2 * cL j k ε))) (-(gam * F (ε * pL j k ε))) ((j.lam + ε * k.lam) * (ε * bL j k ε))
    rw [abs_neg, abs_neg] at this
    calc _ = |mu ^ 2 * ((jline j k ε).Q - 1) ^ 2 / (2 * K') + ε * aL j k ε +
          -W (K' * Real.sqrt (ε ^ 2 * cL j k ε)) + -(gam * F (ε * pL j k ε)) +
            (j.lam + ε * k.lam) * (ε * bL j k ε)| := by simp only [sub_eq_add_neg]
      _ ≤ _ := this
      _ ≤ _ := by
        have e : |ε| * (|mu ^ 2 / (2 * K')| * |Br| ^ 2 + |Ba| + |K'| * Real.sqrt |Bc| +
            |gam| * ((|dF0| + 1) * |Bp|) + |Bl| * |Bb|) = |ε| * (|mu ^ 2 / (2 * K')| * |Br| ^ 2) + |ε| * |Ba| +
            |ε| * (|K'| * Real.sqrt |Bc|) + |ε| * (|gam| * ((|dF0| + 1) * |Bp|)) + |ε| * (|Bl| * |Bb|) := by ring
        rw [e]; linarith [t1, t2, t3, t4, t5]
  calc |Sg (jline j k ε).G| * |_| ≤ |BS| * (|ε| * _) := mul_le_mul bS hsum (abs_nonneg _) (abs_nonneg _)
    _ = _ := by ring

lemma jline_off (hok : VarOK M Lam δ K) {x : X} (hx : x ∉ K) (ε : ℝ) :
    jline (j0 (vS s M Lam) x) (kj δ x) ε = jline (j0 (vS s M Lam) x) (kj δ x) 0 := by
  have hG := fun a b => ev_zero (hok.sG a b) hx
  have hT := ev_zero hok.sT hx
  have hP := fun c => ev_zero (hok.sP c) hx
  have hl := ev_zero hok.sl hx
  have e1 : ∀ a b, δ.G a b x = 0 := fun a b => (hG a b).self_of_nhds
  have e2 : ∀ c a b, pd c (δ.G a b) x = 0 := fun c a b => pd_ev_zero (hG a b) c
  have e3 : ∀ a, pd a δ.T x = 0 := fun a => pd_ev_zero hT a
  have e4 : ∀ a b, pd a (fun y => pd b δ.T y) x = 0 := fun a b => pd_ev_zero (pd_ev_zero' hT b) a
  have e5 : ∀ c, δ.P c x = 0 := fun c => (hP c).self_of_nhds
  have e6 : ∀ b c, pd b (δ.P c) x = 0 := fun b c => pd_ev_zero (hP c) b
  have e7 : δ.lam x = 0 := hl.self_of_nhds
  simp only [jline, kj, e1, e2, e3, e4, e5, e6, e7, mul_zero]
  congr 1
  funext a b; simp [lineM]

lemma Phi_zero (mu gam K' : ℝ) {W F : ℝ → ℝ} (hW0 : W 0 = 0) (hF0 : F 0 = 0) (x : X) :
    Phi mu gam K' W F (vS s M Lam) δ (0, x) = 0 := by
  unfold Phi Jp
  simp only [jline_zero]
  rw [Ldens_P0 mu gam K' W F _ rfl rfl, hW0, hF0]
  simp only [Lmu]
  have : Qf (j0 (vS s M Lam) x).G (j0 (vS s M Lam) x).T1 = 1 := Q_j0 _ x
  rw [this]; ring

lemma Phi_off (mu gam K' : ℝ) {W F : ℝ → ℝ} (hok : VarOK M Lam δ K) {x : X} (hx : x ∉ K) (ε : ℝ) :
    Phi mu gam K' W F (vS s M Lam) δ (ε, x) = Phi mu gam K' W F (vS s M Lam) δ (0, x) := by
  unfold Phi Jp; simp only; rw [jline_off hok hx ε]

end bound

section interchange
variable {δ : Var} {K : Set X} {gam dF0 : ℝ}

lemma Dfv_eq (hs : s ^ 2 = 1) (mu K' : ℝ) (W F : ℝ → ℝ) (hW : HasDerivAt W 0 0)
    (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hok : VarOK M Lam δ K) :
    (fun x => Dfv mu gam K' W F (vS s M Lam) δ x) = fun x => ∑ b, pd b (Jfl gam dF0 (vS s M Lam) δ b) x := by
  funext x
  by_cases hxD : x ∈ D6 (US M Lam)
  · rw [chart_identity mu gam K' W F dF0 hW hF hs δ (fun c => (hok.cP c).differentiable (by simp)) hxD]
    simp only [ELg_value mu gam K' W F hxD, hW0, hF0, ELP_zero mu gam K' W F dF0 hW hF hs hxD, ELlam_zero]
    simp
  · have hxK : x ∉ K := fun h => hxD (hok.hKD h)
    rw [Dfv_off mu gam K' W F hok hxK]
    simp [pd_ev_zero (Jfl_ev_zero (s := s) (gam := gam) (dF0 := dF0) hok _ hxK)]

lemma Dfv_cont (hs : s ^ 2 = 1) (mu K' : ℝ) (W F : ℝ → ℝ) (hW : HasDerivAt W 0 0)
    (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hok : VarOK M Lam δ K) :
    Continuous (fun x => Dfv mu gam K' W F (vS s M Lam) δ x) := by
  rw [Dfv_eq hs mu K' W F hW hW0 hF hF0 hok]
  exact continuous_finsetSum _ fun b _ => pdJ_cont hok b

lemma Phi_hasDeriv (mu K' : ℝ) {W F : ℝ → ℝ} (hW : HasDerivAt W 0 0) (hF : HasDerivAt F dF0 0)
    (hok : VarOK M Lam δ K) (x : X) :
    HasDerivAt (fun ε => Phi mu gam K' W F (vS s M Lam) δ (ε, x)) (Dfv mu gam K' W F (vS s M Lam) δ x) 0 := by
  by_cases hxD : x ∈ D6 (US M Lam)
  · have hq : 0 < -∑ a, ∑ b, (j0 (vS s M Lam) x).G a b * (j0 (vS s M Lam) x).T1 a * (j0 (vS s M Lam) x).T1 b := by
      rw [q_j0]; norm_num
    have h := first_var_line (j0 _ x) (kj δ x) mu gam K' W F dF0 hW hF rfl rfl (det_neg hxD _) hq
    unfold Dfv
    rw [h.deriv]; exact h
  · have hxK : x ∉ K := fun h => hxD (hok.hKD h)
    rw [Dfv_off mu gam K' W F hok hxK]
    have : (fun ε => Phi mu gam K' W F (vS s M Lam) δ (ε, x)) =
        fun _ => Phi mu gam K' W F (vS s M Lam) δ (0, x) := funext fun ε => Phi_off mu gam K' hok hxK ε
    rw [this]; exact hasDerivAt_const _ _

lemma Phi_cont (mu K' : ℝ) {W F : ℝ → ℝ} (hWc : Continuous W) (hFc : Continuous F) (hW0 : W 0 = 0)
    (hF0 : F 0 = 0) (hok : VarOK M Lam δ K) {ε : ℝ}
    (hε : ∀ x ∈ K, det4 (Jp (vS s M Lam) δ (ε, x)).G < 0 ∧ 0 < -∑ a, ∑ b, (Jp (vS s M Lam) δ (ε, x)).G a b *
      (Jp (vS s M Lam) δ (ε, x)).T1 a * (Jp (vS s M Lam) δ (ε, x)).T1 b) :
    Continuous (fun x => Phi mu gam K' W F (vS s M Lam) δ (ε, x)) := by
  refine continuous_iff_continuousAt.2 fun x => ?_
  by_cases hx : x ∈ K
  · have hxD := hok.hKD hx
    obtain ⟨cG, cdG, cT1, cT2, cP, cdP, cl⟩ := Jp_cont (s := s) hok (p := (ε, x)) hxD
    have hi : ContinuousAt (fun y : X => ((ε, y) : ℝ × X)) x := (continuous_const.prodMk continuous_id).continuousAt
    have hdn := (hε x hx).1
    have hQ : (Jp (vS s M Lam) δ (ε, x)).Q ≠ 0 := (Real.sqrt_pos.mpr (hε x hx).2).ne'
    exact cont_Ldens (fun y : X => Jp (vS s M Lam) δ (ε, y)) x (fun a b => (cG a b).comp hi)
      (fun c a b => (cdG c a b).comp hi) (fun a => (cT1 a).comp hi) (fun a b => (cT2 a b).comp hi) hdn.ne hQ
      mu gam K' hWc hFc (fun a => (cP a).comp hi) (fun a b => (cdP a b).comp hi) (cl.comp hi) hdn
  · have hO : IsOpen Kᶜ := hok.hK.isClosed.isOpen_compl
    refine (continuousAt_const (y := (0:ℝ))).congr ?_
    filter_upwards [hO.mem_nhds hx] with y hy
    rw [Phi_off mu gam K' hok hy ε, Phi_zero mu gam K' hW0 hF0]

/-- **(d) the interchange.** The matter action of (A) along the variation, int_X L_m(j0 + eps k) (the background
density vanishes identically, so this is the action difference), has derivative int_X (d/d eps L_m) at eps = 0. -/
theorem action_hasDeriv (hs : s ^ 2 = 1) (mu K' : ℝ) {W F : ℝ → ℝ} (hWc : Continuous W) (hFc : Continuous F)
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hok : VarOK M Lam δ K) :
    HasDerivAt (fun ε => ∫ x, Phi mu gam K' W F (vS s M Lam) δ (ε, x))
      (∫ x, Dfv mu gam K' W F (vS s M Lam) δ x) 0 := by
  obtain ⟨e, he, C, hC⟩ := lip_bound (s := s) hok mu gam K' hW hW0 hF hF0
  obtain ⟨e0, he0, hwin⟩ := Metric.eventually_nhds_iff.mp (window (s := s) hok)
  set e1 := min e e0
  have he1 : 0 < e1 := lt_min he he0
  set L : ℝ →L[ℝ] ℝ →L[ℝ] ℝ := ContinuousLinearMap.smulRightL ℝ ℝ ℝ 1
  have hDc := Dfv_cont (gam := gam) hs mu K' W F hW hW0 hF hF0 hok
  have hDint : MeasureTheory.Integrable (fun x => Dfv mu gam K' W F (vS s M Lam) δ x) := by
    rw [Dfv_eq hs mu K' W F hW hW0 hF hF0 hok]
    exact MeasureTheory.integrable_finset_sum _ fun b _ => (pdJ_cont hok b).integrable_of_hasCompactSupport
      (hok.hK.of_isClosed_subset (isClosed_tsupport _) (pdJ_supp hok b))
  have hbound : MeasureTheory.Integrable (K.indicator fun _ => C) :=
    (continuousOn_const.integrableOn_compact hok.hK).integrable_indicator hok.hK.measurableSet
  obtain ⟨-, key⟩ := hasFDerivAt_integral_of_dominated_loc_of_lip' (μ := MeasureTheory.volume)
    (F := fun ε x => Phi mu gam K' W F (vS s M Lam) δ (ε, x)) (x₀ := (0:ℝ))
    (F' := fun x => L (Dfv mu gam K' W F (vS s M Lam) δ x)) (bound := K.indicator fun _ => C)
    (s := Metric.ball 0 e1) (Metric.ball_mem_nhds 0 he1)
    (fun ε hε => (Phi_cont mu K' hWc hFc hW0 hF0 hok
      (hwin (lt_of_lt_of_le (Metric.mem_ball.mp hε) (min_le_right _ _)))).aestronglyMeasurable)
    (by simp only [Phi_zero mu gam K' hW0 hF0]; exact MeasureTheory.integrable_zero _ _ _)
    ((L.continuous.comp hDc).aestronglyMeasurable)
    (Filter.Eventually.of_forall fun x ε hε => by
      have hε' : |ε| < e := by
        have := Metric.mem_ball.mp hε; rw [Real.dist_eq, sub_zero] at this
        exact lt_of_lt_of_le this (min_le_left _ _)
      rw [Phi_zero mu gam K' hW0 hF0, sub_zero, sub_zero, Real.norm_eq_abs, Real.norm_eq_abs]
      by_cases hx : x ∈ K
      · rw [Set.indicator_of_mem hx]; exact hC x hx ε hε'
      · rw [Set.indicator_of_notMem hx, Phi_off mu gam K' hok hx ε, Phi_zero mu gam K' hW0 hF0]; simp)
    hbound (Filter.Eventually.of_forall fun x => (Phi_hasDeriv mu K' hW hF hok x).hasFDerivAt)
  rw [hasDerivAt_iff_hasFDerivAt]
  rw [ContinuousLinearMap.integral_comp_comm L hDint] at key
  exact key

/-- **A7 main theorem (D41 proved, Hilbert cited).** The stealth hole makes the action of (A) stationary: for every
admissible compactly supported smooth variation of all fields, d/d eps of the matter action at 0 is 0 (interchange
proved), Hilbert's integrated variation for the gravity part is 0 on the hole, and the total first variation
(gravity plus matter) is 0. -/
theorem stealth_action_stationary (hs : s ^ 2 = 1) (mu K' : ℝ) {W F : ℝ → ℝ} (hWc : Continuous W)
    (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0)
    (dSgrav : Var → ℝ) (hH : HilbertIntegrated s M Lam K' dSgrav) (hok : VarOK M Lam δ K)
    (hsym : ∀ a b x, δ.G a b x = δ.G b a x) :
    HasDerivAt (fun ε => ∫ x, Phi mu gam K' W F (vS s M Lam) δ (ε, x)) 0 0 ∧ dSgrav δ = 0 ∧
      dSgrav δ + deriv (fun ε => ∫ x, Phi mu gam K' W F (vS s M Lam) δ (ε, x)) 0 = 0 := by
  have h := action_hasDeriv (gam := gam) hs mu K' hWc hFc hW hW0 hF hF0 hok
  rw [matter_first_variation_zero hs mu K' W F hW hW0 hF hF0 hok] at h
  have hg := stealth_stationary hs mu K' W F hW hW0 hF hF0 dSgrav hH hok hsym (gam := gam)
  rw [matter_first_variation_zero hs mu K' W F hW hW0 hF hF0 hok, add_zero] at hg
  exact ⟨h, hg, by rw [h.deriv, hg, add_zero]⟩

end interchange
end chart
end BHS1RH.A7
end
