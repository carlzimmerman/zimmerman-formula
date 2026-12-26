import LCC9_Box
import LCC3_Link
import LCC8_Exact
/-! Q1: one action. Q2: the ripple's action out of the action on record, on flat space-time told by any clock. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC9
open LCC1 LCC2 LCC3

/-! ### at rest -/
lemma spot_zero (e : Event) : spot (fun _ => (0 : Space)) e = e := by
  funext c; refine Fin.cases rfl (fun i => ?_) c; simp [spot]
lemma pace_rest (v : Space → Space) (e : Event) : pace (fun e => v (place e)) e = Pi.single 0 1 := by
  funext c; refine Fin.cases (by simp [pace]) (fun i => ?_) c
  simp only [pace, Fin.cons_succ]
  rw [D0_place (fun x => v x i) e]; simp [Fin.succ_ne_zero]
lemma lift_zero (g : Event → Tab) (e : Event) : lift g 0 e = 0 := by unfold lift; rw [along_zero, zero_div]

theorem q1 : Q1 := by
  intro w n m rb rc u F e hl hL hg hy hd hi
  have hg1 : ∀ a b, DifferentiableAt ℝ (fun x => F.h x a b) (place e) := fun a b => (hg a b).differentiableAt (by simp)
  have s : slopes (fun e => F.h (place e)) e = still F.h (place e) := u2.2 F.h e hg1
  have sp1 : place (spot (fun e => F.X (place e) - place e) e) = F.X (place e) := by ext i; simp [place, spot]
  have pc0 : pace (fun _ => (0 : Space)) e = Pi.single 0 1 := pace_rest (fun _ => 0) e
  have pc1 : pace (fun e => F.X (place e) - place e) e = Pi.single 0 1 := pace_rest (fun x => F.X x - x) e
  have dl : DifferentiableAt ℝ (fun x => lapse (F.h x)) (place e) := (cd_lapse hg (hd _).ne (hi _)).differentiableAt (by simp)
  have gl := LCC8.v2.2.1 F.h (place e) hg (hd _) (hi _)
  have lp : ∀ x, 0 < lapse (F.h x) := fun x => by unfold lapse; exact div_pos one_pos (Real.sqrt_pos.2 (by linarith [hi x]))
  have li : lift (fun e => F.h (place e)) (F.P (place e)) e = ⟪F.P (place e), LCC8.lean (F.h (place e)) (still F.h (place e))⟫ := by
    unfold lift; rw [along_place (y := fun x => lapse (F.h x)) dl, gl, inner_smul_right]
    exact mul_div_cancel_left₀ _ (lp _).ne'
  have G : (w.par m).G = w.c.G := rfl
  have l1 := (lp (F.X (place e))).ne'
  unfold dens LCC3.dens rest atRest LCC8.act
  simp only [Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one, s, spot_zero, sp1, pc0, pc1, bit_rest, along_place hy, along_zero, li, lift_zero, G, hl, hL]
  field_simp
  ring

/-! ### flat space-time told by any clock -/
/-- the table of the metric: p the clock's rate, a, b, d its slopes in space -/
def tb (p a b d : ℝ) : Tab := !![-p ^ 2, -(p * a), -(p * b), -(p * d); -(p * a), 1 - a ^ 2, -(a * b), -(a * d); -(p * b), -(a * b), 1 - b ^ 2, -(b * d); -(p * d), -(a * d), -(b * d), 1 - d ^ 2]
noncomputable def tbi (p a b d : ℝ) : Tab := !![-(1 - a ^ 2 - b ^ 2 - d ^ 2) / p ^ 2, -a / p, -b / p, -d / p; -a / p, 1, 0, 0; -b / p, 0, 1, 0; -d / p, 0, 0, 1]
lemma tb_det (p a b d : ℝ) : (tb p a b d).det = -p ^ 2 := by
  unfold tb; simp [Matrix.det_succ_row_zero, Fin.sum_univ_succ, Fin.succAbove]; ring
lemma tb_inv {p : ℝ} (hp : p ≠ 0) (a b d : ℝ) : (tb p a b d)⁻¹ = tbi p a b d := by
  refine Matrix.inv_eq_right_inv ?_
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_four, tb, tbi] <;> field_simp <;> ring
lemma tb_vol {p : ℝ} (hp : 0 < p) (a b d : ℝ) : vol (tb p a b d) = p := by unfold vol; rw [tb_det, neg_neg, Real.sqrt_sq hp.le]
lemma tb_lapse {p : ℝ} (hp : 0 < p) (a b d : ℝ) : lapse (tb p a b d) = p / √(1 - a ^ 2 - b ^ 2 - d ^ 2) := by
  unfold lapse; rw [tb_inv hp.ne']
  have : -(tbi p a b d 0 0) = (1 - a ^ 2 - b ^ 2 - d ^ 2) / p ^ 2 := by simp [tbi]; ring
  rw [this, Real.sqrt_div' _ (by positivity), Real.sqrt_sq hp.le, one_div_div]

lemma D_one (a c : Fin 4) (e : Event) : D c (fun x : Event => x a) e = if a = c then 1 else 0 := by
  unfold D; rw [(hasFDerivAt_apply a e).fderiv]; simp [Pi.single_apply]

section flat
variable {T : Event → ℝ} {e : Event}

lemma told_tb (T : Event → ℝ) (e : Event) : told T e = tb (D 0 T e) (D 1 T e) (D 2 T e) (D 3 T e) := by
  have J : (Matrix.of fun a c => D c (fun x : Event => if a = 0 then T x else x a) e : Tab) = !![D 0 T e, D 1 T e, D 2 T e, D 3 T e; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1] := by
    ext a c
    simp only [Matrix.of_apply]
    by_cases a0 : a = 0
    · subst a0; simp only [ite_true]; fin_cases c <;> simp
    · simp only [ite_eq_right a0]; rw [D_one]; fin_cases a <;> fin_cases c <;> simp at a0 ⊢
  unfold told; simp only
  rw [J]
  ext a c
  fin_cases a <;> fin_cases c <;> simp [Matrix.mul_apply, Fin.sum_univ_four, eta, tb, Matrix.diagonal_apply, Matrix.transpose_apply] <;> ring

/-- entry by entry -/
lemma told_at (T : Event → ℝ) (e : Event) (a b : Fin 4) : told T e a b = (if a = b then (if a = 0 then 0 else 1) else 0) - D a T e * D b T e := by
  rw [told_tb]; fin_cases a <;> fin_cases b <;> simp [tb] <;> ring
lemma told_symm (T : Event → ℝ) (x : Event) : (told T x).IsSymm := by
  ext a b; simp only [Matrix.transpose_apply, told_at]; rw [mul_comm]; by_cases h : a = b
  · subst h; rfl
  · rw [ite_eq_right h, ite_eq_right (Ne.symm h)]
lemma told_det (h : 0 < D 0 T e) : (told T e).det < 0 := by rw [told_tb, tb_det]; have := pow_pos h 2; linarith
lemma told_vol (h : 0 < D 0 T e) : vol (told T e) = D 0 T e := by rw [told_tb, tb_vol h]
lemma told_inv (h : 0 < D 0 T e) : (told T e)⁻¹ = tbi (D 0 T e) (D 1 T e) (D 2 T e) (D 3 T e) := by rw [told_tb, tb_inv h.ne']

lemma grad_sq (F : Event → ℝ) (e : Event) : ‖grad F e‖ ^ 2 = D 1 F e ^ 2 + D 2 F e ^ 2 + D 3 F e ^ 2 := by
  rw [EuclideanSpace.norm_sq_eq, Fin.sum_univ_three]; simp only [grad, Real.norm_eq_abs, sq_abs]; rfl
lemma root_pos {F : Rip} (h : ‖grad F.T e‖ < 1) : 0 < root F e ∧ root F e ^ 2 = 1 - ‖grad F.T e‖ ^ 2 ∧ 0 < 1 - ‖grad F.T e‖ ^ 2 := by
  have k : 0 < 1 - ‖grad F.T e‖ ^ 2 := by nlinarith [norm_nonneg (grad F.T e)]
  exact ⟨Real.sqrt_pos.2 k, Real.sq_sqrt k.le, k⟩
lemma told_lapse {F : Rip} (h : 0 < D 0 F.T e) : lapse (told F.T e) = D 0 F.T e / root F e := by
  rw [told_tb, tb_lapse h]; unfold root; rw [grad_sq]; congr 2; ring
lemma told_up {F : Rip} (h : 0 < D 0 F.T e) (k : ‖grad F.T e‖ < 1) : (told F.T e)⁻¹ 0 0 < 0 := by
  rw [told_inv h]; have := (root_pos k).2.2; rw [grad_sq] at this
  simp only [tbi, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero]
  exact div_neg_of_neg_of_pos (by linarith) (pow_pos h 2)

lemma D_cdAt {F : Event → ℝ} {n m : WithTop ℕ∞} (h : ContDiffAt ℝ n F e) (hm : m + 1 ≤ n) (c : Fin 4) : ContDiffAt ℝ m (D c F) e := (h.fderiv_right hm).clm_apply contDiffAt_const
lemma D_swap {F : Event → ℝ} (h : ContDiffAt ℝ 2 F e) (c d : Fin 4) : D c (D d F) e = D d (D c F) e := by
  have k : ∀ d, D d F = fun x => fderiv ℝ F x (Pi.single d 1) := fun d => rfl
  have h2 : DifferentiableAt ℝ (fderiv ℝ F) e := (h.fderiv_right (m := 1) (by norm_num)).differentiableAt (by simp)
  have s : ∀ c d, D c (D d F) e = fderiv ℝ (fderiv ℝ F) e (Pi.single c 1) (Pi.single d 1) := fun c d => by
    rw [k d]; unfold D
    rw [(h2.hasFDerivAt.clm_apply (hasFDerivAt_const (Pi.single d (1 : ℝ) : Event) e)).fderiv]; simp
  rw [s, s]
  exact (h.isSymmSndFDerivAt (by simp)) _ _

lemma told_cd (h : ContDiffAt ℝ ∞ T e) (a b : Fin 4) : ContDiffAt ℝ ∞ (fun z => told T z a b) e := by
  have : (fun z => told T z a b) = fun z => (if a = b then (if a = 0 then (0 : ℝ) else 1) else 0) - D a T z * D b T z := funext fun z => told_at T z a b
  rw [this]; exact contDiffAt_const.sub ((D_cdAt h (by simp) a).mul (D_cdAt h (by simp) b))

/-- Christoffel's symbols: the clock's second slopes over its rate, upwards in time only -/
lemma told_chr (h : ContDiffAt ℝ 2 T e) (h0 : 0 < D 0 T e) (c a b : Fin 4) : Chr (told T) c a b e = if c = 0 then D a (D b T) e / D 0 T e else 0 := by
  have d1 : ∀ a, DifferentiableAt ℝ (D a T) e := fun a => (D_cdAt (m := 1) h (by norm_num) a).differentiableAt (by simp)
  have sl : ∀ c a b, slopes (told T) e c a b = -(D c (D a T) e * D b T e + D a T e * D c (D b T) e) := fun c a b => by
    have : (fun z => told T z a b) = fun z => (if a = b then (if a = 0 then (0 : ℝ) else 1) else 0) - D a T z * D b T z := funext fun z => told_at T z a b
    unfold slopes; rw [this]
    have m := (d1 a).hasFDerivAt.fun_mul (d1 b).hasFDerivAt
    unfold D at m ⊢; rw [(m.const_sub _).fderiv]; simp; ring
  have sy : ∀ a b, D a (D b T) e = D b (D a T) e := fun a b => D_swap h a b
  have k : ∀ d, slopes (told T) e a d b + slopes (told T) e b d a - slopes (told T) e d a b = -(2 * D d T e * D a (D b T) e) := fun d => by
    rw [sl, sl, sl, sy b d, sy a d, sy b a]; ring
  unfold Chr Gam; simp only [k, told_inv h0]
  have p := h0.ne'
  rw [Fin.sum_univ_four]
  fin_cases c <;> simp [tbi] <;> field_simp <;> ring

lemma told_ric (h : ContDiffAt ℝ ∞ T e) (h0 : 0 < D 0 T e) (a b : Fin 4) : Ric (told T) a b e = 0 := by
  have h3 : ContDiffAt ℝ 3 T e := h.of_le three_le_inf
  have cD : ∀ c, ContDiffAt ℝ 2 (D c T) e := fun c => D_cdAt h3 (by norm_num) c
  have near : ∀ᶠ z in 𝓝 e, ContDiffAt ℝ 2 T z ∧ 0 < D 0 T z :=
    ((h3.of_le (m := 2) (by norm_num)).eventually (by simp)).and ((cD 0).continuousAt.eventually_const_lt h0)
  have ch : ∀ c a b, Chr (told T) c a b =ᶠ[𝓝 e] fun z => if c = 0 then D a (D b T) z / D 0 T z else 0 := fun c a b => near.mono fun z hz => told_chr hz.1 hz.2 c a b
  have dc : ∀ d c a b, D d (Chr (told T) c a b) e = if c = 0 then D d (D a (D b T)) e / D 0 T e - D a (D b T) e * D d (D 0 T) e / D 0 T e ^ 2 else 0 := fun d c a b => by
    unfold D; rw [(ch c a b).fderiv_eq]
    by_cases c0 : c = 0
    · simp only [c0, ite_true]
      have u := ((D_cdAt (m := 1) (cD b) (by norm_num) a).differentiableAt (by simp)).hasFDerivAt
      have v := ((cD 0).differentiableAt (by simp)).hasFDerivAt
      have q := u.fun_mul (HasFDerivAt.comp e (hasDerivAt_inv h0.ne').hasFDerivAt v)
      have e1 : (fun z => D a (D b T) z / D 0 T z) = fun z => D a (D b T) z * ((fun x => x⁻¹) ∘ D 0 T) z := funext fun z => div_eq_mul_inv _ _
      unfold D at q e1 ⊢; rw [e1, q.fderiv]
      have := h0.ne'; unfold D at this
      simp; field_simp; ring
    · simp only [c0, ite_false]; simp
  have c0 : ∀ c a b, Chr (told T) c a b e = if c = 0 then D a (D b T) e / D 0 T e else 0 := fun c a b => (ch c a b).self_of_nhds
  have sw : D 0 (D a (D b T)) e = D b (D a (D 0 T)) e := by
    rw [D_swap (cD b) 0 a, D_swap (cD 0) b a]
    unfold D; congr 1
    exact Filter.EventuallyEq.fderiv_eq (near.mono fun z hz => D_swap hz.1 0 b)
  unfold Ric
  simp only [dc, c0]
  rw [Finset.sum_eq_single 0 (fun c _ hc => by simp [hc]) (by simp), Finset.sum_eq_single 0 (fun c _ hc => by simp [hc]) (by simp), Finset.sum_eq_single 0 (fun c _ hc => by simp [hc]) (by simp)]
  simp only [ite_true, sw]
  have p := h0.ne'
  field_simp; ring

lemma told_scal (h : ContDiffAt ℝ ∞ T e) (h0 : 0 < D 0 T e) : Scal (told T) e = 0 := by
  unfold Scal; simp only [told_ric h h0, mul_zero, Finset.sum_const_zero]

/-- theta of the metric is the spreading of tilt/sqrt(1 - tilt^2) -/
lemma told_theta {F : Rip} (h : ContDiffAt ℝ ∞ F.T e) (h0 : 0 < D 0 F.T e) (h1 : ‖grad F.T e‖ < 1) : Theta (told F.T e) (slopes (told F.T) e) = theta F e := by
  have cD : ∀ c, ContDiffAt ℝ ∞ (D c F.T) e := fun c => D_cdAt h (by simp) c
  have dD : ∀ c, DifferentiableAt ℝ (D c F.T) e := fun c => (cD c).differentiableAt (by simp)
  have gs : (fun z => ‖grad F.T z‖ ^ 2) = fun z => D 1 F.T z ^ 2 + D 2 F.T z ^ 2 + D 3 F.T z ^ 2 := funext fun z => grad_sq _ _
  have cg : ContinuousAt (fun z => ‖grad F.T z‖) e := by
    have : (fun z => ‖grad F.T z‖) = fun z => √(D 1 F.T z ^ 2 + D 2 F.T z ^ 2 + D 3 F.T z ^ 2) := funext fun z => by rw [← grad_sq, Real.sqrt_sq (norm_nonneg _)]
    rw [this]; exact (((((cD 1).continuousAt.pow 2).add ((cD 2).continuousAt.pow 2)).add ((cD 3).continuousAt.pow 2))).sqrt
  have near : ∀ᶠ z in 𝓝 e, 0 < D 0 F.T z ∧ ‖grad F.T z‖ < 1 := ((cD 0).continuousAt.eventually_const_lt h0).and (cg.eventually_lt_const h1)
  obtain ⟨r0, r2, k⟩ := root_pos h1
  have dr : HasFDerivAt (root F) ((-(1 / root F e)) • (D 1 F.T e • fderiv ℝ (D 1 F.T) e + D 2 F.T e • fderiv ℝ (D 2 F.T) e + D 3 F.T e • fderiv ℝ (D 3 F.T) e)) e := by
    have a := ((((dD 1).hasFDerivAt.fun_mul (dD 1).hasFDerivAt).fun_add ((dD 2).hasFDerivAt.fun_mul (dD 2).hasFDerivAt)).fun_add ((dD 3).hasFDerivAt.fun_mul (dD 3).hasFDerivAt)).const_sub 1
    have e1 : root F = fun z => √(1 - (D 1 F.T z * D 1 F.T z + D 2 F.T z * D 2 F.T z + D 3 F.T z * D 3 F.T z)) := funext fun z => by unfold root; rw [grad_sq]; congr 1; ring
    have k' : 1 - (D 1 F.T e * D 1 F.T e + D 2 F.T e * D 2 F.T e + D 3 F.T e * D 3 F.T e) ≠ 0 := by have := k.ne'; rw [grad_sq] at this; intro h; exact this (by linear_combination h)
    have b := a.sqrt k'
    have e2 : √(1 - (D 1 F.T e * D 1 F.T e + D 2 F.T e * D 2 F.T e + D 3 F.T e * D 3 F.T e)) = root F e := (congrFun e1 e).symm
    rw [e2] at b
    refine (b.congr_of_eventuallyEq (Eventually.of_forall fun z => congrFun e1 z)).congr_fderiv ?_
    ext v; simp; field_simp; ring
  have dR := dr.differentiableAt
  have dI : DifferentiableAt ℝ (fun z => (root F z)⁻¹) e := dR.inv r0.ne'
  have U := u2.1 (told F.T) e (told_symm _) (fun a b => (told_cd h a b).of_le one_le_inf) (told_det h0) (told_up h0 h1)
  have fl0 : D 0 (fun z => vol (told F.T z) * clock (told F.T z) 0) e = D 0 (root F) e := by
    unfold D; rw [Filter.EventuallyEq.fderiv_eq (near.mono fun z hz => ?_)]
    obtain ⟨z0, z2, _⟩ := root_pos hz.2
    have p := hz.1.ne'; have s := z0.ne'
    show vol (told F.T z) * clock (told F.T z) 0 = root F z
    unfold clock; rw [told_vol hz.1, told_lapse hz.1, told_inv hz.1]
    rw [grad_sq] at z2
    simp only [tbi, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero]
    have : 1 - D 1 F.T z ^ 2 - D 2 F.T z ^ 2 - D 3 F.T z ^ 2 = root F z ^ 2 := by rw [z2]; ring
    rw [this]; field_simp
  have fli : ∀ i : Fin 3, D i.succ (fun z => vol (told F.T z) * clock (told F.T z) i.succ) e = D i.succ (fun z => D 0 F.T z * ((root F z)⁻¹ * D i.succ F.T z)) e := fun i => by
    unfold D; rw [Filter.EventuallyEq.fderiv_eq (near.mono fun z hz => ?_)]
    obtain ⟨z0, z2, _⟩ := root_pos hz.2
    have p := hz.1.ne'; have s := z0.ne'
    show vol (told F.T z) * clock (told F.T z) i.succ = D 0 F.T z * ((root F z)⁻¹ * D i.succ F.T z)
    unfold clock; rw [told_vol hz.1, told_lapse hz.1, told_inv hz.1]
    have : tbi (D 0 F.T z) (D 1 F.T z) (D 2 F.T z) (D 3 F.T z) i.succ 0 = -D i.succ F.T z / D 0 F.T z := by fin_cases i <;> simp [tbi]
    rw [this]; field_simp
  have dm : ∀ i : Fin 3, D i.succ (fun z => D 0 F.T z * ((root F z)⁻¹ * D i.succ F.T z)) e
      = D i.succ (D 0 F.T) e * ((root F e)⁻¹ * D i.succ F.T e) + D 0 F.T e * D i.succ (fun z => (root F z)⁻¹ * D i.succ F.T z) e := fun i => (D_mul (dD 0) (dI.fun_mul (dD i.succ)) _).trans (add_comm _ _)
  have th : theta F e = ∑ i : Fin 3, D i.succ (fun z => (root F z)⁻¹ * D i.succ F.T z) e := rfl
  have t0 : D 0 (root F) e = -(1 / root F e) * (D 1 F.T e * D 0 (D 1 F.T) e + D 2 F.T e * D 0 (D 2 F.T) e + D 3 F.T e * D 0 (D 3 F.T) e) := by
    rw [show D 0 (root F) e = fderiv ℝ (root F) e (Pi.single 0 1) from rfl, dr.fderiv]; simp [D]; ring
  have sw : ∀ c, D 0 (D c F.T) e = D c (D 0 F.T) e := fun c => D_swap (h.of_le two_le_inf) 0 c
  rw [Fin.sum_univ_succ, fl0, told_vol h0, t0, Finset.sum_congr rfl fun i _ => (fli i).trans (dm i), Finset.sum_add_distrib, ← Finset.mul_sum, ← th, sw, sw, sw, Fin.sum_univ_three] at U
  refine mul_left_cancel₀ h0.ne' (U.trans ?_)
  have q : ∀ x : ℝ, 1 / root F e * x = (root F e)⁻¹ * x := fun x => by rw [one_div]
  show -(1 / root F e) * (D 1 F.T e * D 1 (D 0 F.T) e + D 2 F.T e * D 2 (D 0 F.T) e + D 3 F.T e * D 3 (D 0 F.T) e)
    + (D 1 (D 0 F.T) e * ((root F e)⁻¹ * D 1 F.T e) + D 2 (D 0 F.T) e * ((root F e)⁻¹ * D 2 F.T e) + D 3 (D 0 F.T) e * ((root F e)⁻¹ * D 3 F.T e) + D 0 F.T e * theta F e) = D 0 F.T e * theta F e
  rw [one_div]; ring

lemma told_len {F : Rip} (h1 : ‖grad F.T e‖ < 1) : len (told F.T e) ((root F e)⁻¹ • F.P e) = size F e := by
  obtain ⟨r0, _, _⟩ := root_pos h1
  unfold len size
  rw [← Real.sqrt_sq r0.le, ← Real.sqrt_div' _ (sq_nonneg _), Real.sqrt_sq r0.le]
  congr 1
  rw [EuclideanSpace.norm_sq_eq, inner3]
  simp only [told_at, Fin.sum_univ_three, PiLp.smul_apply, smul_eq_mul, Real.norm_eq_abs, sq_abs, grad]
  simp only [Fin.succ_inj, Fin.succ_ne_zero, ite_true, ite_false, Fin.reduceEq]
  field_simp; ring

/-- the push's two terms together: the slope of Y = N y at rest -/
lemma told_push {F : Rip} (h : ContDiffAt ℝ ∞ F.T e) (hy : DifferentiableAt ℝ F.Y e) (h0 : 0 < D 0 F.T e) (h1 : ‖grad F.T e‖ < 1) :
    along ((root F e)⁻¹ • F.P e) (fun e => F.Y e / lapse (told F.T e)) e + F.Y e / lapse (told F.T e) * lift (told F.T) ((root F e)⁻¹ • F.P e) e = ⟪F.P e, grad F.Y e⟫ / D 0 F.T e := by
  obtain ⟨r0, _, _⟩ := root_pos h1
  have cl : DifferentiableAt ℝ (fun z => lapse (told F.T z)) e := (cd_lapse (n := 1) (fun a b => (told_cd h a b).of_le one_le_inf) (told_det h0).ne (told_up h0 h1)).differentiableAt (by simp)
  have l0 : lapse (told F.T e) ≠ 0 := by rw [told_lapse h0]; exact (div_pos h0 r0).ne'
  have dq : ∀ c, D c (fun e => F.Y e / lapse (told F.T e)) e = D c F.Y e / lapse (told F.T e) - F.Y e * D c (fun z => lapse (told F.T z)) e / lapse (told F.T e) ^ 2 := fun c => by
    have q := hy.hasFDerivAt.fun_mul (HasFDerivAt.comp e (hasDerivAt_inv l0).hasFDerivAt cl.hasFDerivAt)
    have e1 : (fun e => F.Y e / lapse (told F.T e)) = fun e => F.Y e * ((fun x => x⁻¹) ∘ fun z => lapse (told F.T z)) e := funext fun z => div_eq_mul_inv _ _
    unfold D; rw [e1, q.fderiv]; simp; field_simp; ring
  have lv := told_lapse (F := F) h0
  unfold lift along
  simp only [dq, Fin.sum_univ_three, PiLp.smul_apply, smul_eq_mul]
  rw [inner3]; simp only [grad]
  have e2 : ∀ x : ℝ, x / D 0 F.T e = (root F e)⁻¹ * x / lapse (told F.T e) := fun x => by rw [lv]; have := h0.ne'; have := r0.ne'; field_simp
  rw [e2]; field_simp; ring
end flat

lemma q2a (w : Law) (mu0 : ℝ) (Mb Mc rc : Space → ℝ) (F : Rip) (e : Event) (h : ContDiffAt ℝ ∞ F.T e) (hy : DifferentiableAt ℝ F.Y e) (h0 : 0 < D 0 F.T e) (h1 : ‖grad F.T e‖ < 1) :
    dens w ![⟨Mb, fun _ => 0, 0⟩, ⟨Mc, rc, 1⟩] (world 2 mu0 F) e = Lag (told F.T e) (slopes (told F.T) e) / (16 * Real.pi * w.c.G)
      - D 0 F.T e * (w.Lam / (8 * Real.pi * w.c.G) + Mb (place e) + Mc (place e)) + act (w.par mu0) w.lam rc F e := by
  obtain ⟨r0, _, _⟩ := root_pos h1
  have pc0 : pace (fun _ => (0 : Space)) e = Pi.single 0 1 := pace_rest (fun _ => 0) e
  have g0 : √(-(told F.T e 0 0)) = D 0 F.T e := by rw [told_at]; simp; rw [← sq, Real.sqrt_sq h0.le]
  have pu := told_push h hy h0 h1
  have l0 : lapse (told F.T e) ≠ 0 := by rw [told_lapse h0]; exact (div_pos h0 r0).ne'
  have G : (w.par mu0).G = w.c.G := rfl
  have hG := w.c.hG; have hpi := Real.pi_pos
  unfold dens LCC3.dens world act cost
  simp only [Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one, spot_zero, pc0, bit_rest, g0, along_zero, lift_zero, told_vol h0, told_theta h h0 h1, told_len h1, G]
  have p := h0.ne'
  have e1 : D 0 F.T e * (along ((root F e)⁻¹ • F.P e) (fun e => F.Y e / lapse (told F.T e)) e) = ⟪F.P e, grad F.Y e⟫ - D 0 F.T e * (F.Y e / lapse (told F.T e) * lift (told F.T) ((root F e)⁻¹ • F.P e) e) := by
    rw [eq_sub_iff_add_eq, ← mul_add, pu]; field_simp
  have e2 : F.Y e / lapse (told F.T e) * lapse (told F.T e) = F.Y e := div_mul_cancel₀ _ l0
  have e3 : rc (place e) * (1 * (F.Y e / lapse (told F.T e)) + 0) * lapse (told F.T e) = rc (place e) * F.Y e := by rw [one_mul, add_zero, mul_assoc, e2]
  rw [e3]
  simp only [mul_add, mul_sub, mul_zero, zero_mul, add_zero, zero_add]
  rw [e1]
  field_simp; ring

section box
variable {L : ℝ}
lemma glued_T {T : Event → ℝ} (h : Glued L fun e => T e - e 0) : Glued L T := fun e i => by
  have := h e i
  simp only [Pi.add_apply, Pi.smul_apply, Pi.single_apply, (Fin.succ_ne_zero i).symm, ite_false, smul_zero, add_zero] at this
  linarith
lemma glued_told {T : Event → ℝ} (h : Glued L T) : Glued L (told T) := fun e i => by
  ext a b; rw [told_at, told_at, h.D a e i, h.D b e i]
lemma glued_flow {g : Event → Tab} (h : Glued L g) (c : Fin 4) : Glued L (flow g c) := fun e i => by
  have s : ∀ (e : Event) (i : Fin 3), slopes g (e + L • Pi.single i.succ 1) = slopes g e := fun e i => by funext c a b; exact (h.map fun m => m a b).D c e i
  unfold flow Chr; simp only [h e i, s e i]
end box

theorem q2 : Q2 := by
  refine ⟨q2a, fun T e h h0 => told_scal h h0, fun T T' C h h' p p' hC out => ?_, fun T T' J L a b hJ hL hab h h' p g g' out => ?_⟩
  · have germ : ∀ e ∉ C, ∀ᶠ z in 𝓝 e, T' z = T z := fun e he => by filter_upwards [hC.isClosed.isOpen_compl.mem_nhds he] with z hz using out z hz
    have tout : ∀ e ∉ C, told T' e = told T e := fun e he => by
      ext a b; rw [told_at, told_at]; unfold D; rw [(show T' =ᶠ[𝓝 e] T from germ e he).fderiv_eq]
    have k := x2 univ C (told T) (told T') isOpen_univ hC (subset_univ _) (told_symm T) (told_symm T') (fun e _ a b => (told_cd h.contDiffAt a b).of_le two_le_inf)
      (fun e _ a b => (told_cd h'.contDiffAt a b).of_le two_le_inf) (fun e _ => told_det (p e)) (fun e _ => told_det (p' e)) tout
    simp only [told_scal h.contDiffAt (p _), told_scal h'.contDiffAt (p' _), mul_zero, sub_self, integral_zero] at k
    exact k.symm
  · have T3 : ∀ {T : Event → ℝ}, Fine J T → ∀ e, e 0 ∈ J → ∀ a b, ContDiffAt ℝ 2 (fun z => told T z a b) e := fun h e he a b => (told_cd (h e he) a b).of_le two_le_inf
    have germ : ∀ e : Event, e 0 ∉ Icc a b → ∀ᶠ z in 𝓝 e, T' z = T z := fun e he => by
      filter_upwards [(isClosed_Icc.isOpen_compl.preimage (continuous_apply (0 : Fin 4))).mem_nhds he] with z hz using out z hz
    have tout : ∀ e : Event, e 0 ∉ Icc a b → told T' e = told T e := fun e he => by
      ext a b; rw [told_at, told_at]; unfold D; rw [(show T' =ᶠ[𝓝 e] T from germ e he).fderiv_eq]
    have sl : ∀ e : Event, e 0 ∉ Icc a b → slopes (told T') e = slopes (told T) e := fun e he => by
      funext c i j; unfold slopes D
      have : (fun z => told T' z i j) =ᶠ[𝓝 e] fun z => told T z i j := by
        filter_upwards [(isClosed_Icc.isOpen_compl.preimage (continuous_apply (0 : Fin 4))).mem_nhds he] with z hz using by simp only [tout z hz]
      rw [this.fderiv_eq]
    let I : Fin 4 → Event → ℝ := fun c e => flow (told T') c e - flow (told T) c e
    have I0 : ∀ c e, e 0 ∉ Icc a b → I c e = 0 := fun c e he => by simp only [I, flow, Chr, tout e he, sl e he, sub_self]
    have cI : ∀ c, ContDiff ℝ 1 (I c) := fun c => patch hab (fun e he => (cd_flow (T3 h' e he) (told_det (p e he).2) c).sub (cd_flow (T3 h e he) (told_det (p e he).1) c)) (I0 c)
    have gI : ∀ c, Glued L (I c) := fun c => (glued_flow (glued_told (glued_T g')) c).pair (glued_flow (glued_told (glued_T g)) c) fun x y => x - y
    have key : ∀ e, Lag (told T' e) (slopes (told T') e) - Lag (told T e) (slopes (told T) e) = -∑ c, D c (I c) e := fun e => by
      by_cases he : e 0 ∈ J
      · have a1 := u1 (told T) e (told_symm T) (T3 h e he) (told_det (p e he).1)
        have a2 := u1 (told T') e (told_symm T') (T3 h' e he) (told_det (p e he).2)
        rw [told_scal (h e he) (p e he).1, mul_zero] at a1
        rw [told_scal (h' e he) (p e he).2, mul_zero] at a2
        have d : ∀ c, D c (I c) e = D c (flow (told T') c) e - D c (flow (told T) c) e := fun c => by
          have b1 := ((cd_flow (T3 h' e he) (told_det (p e he).2) c).differentiableAt (by simp)).hasFDerivAt
          have b2 := ((cd_flow (T3 h e he) (told_det (p e he).1) c).differentiableAt (by simp)).hasFDerivAt
          unfold D; rw [(b1.fun_sub b2).fderiv]; rfl
        simp only [d, Finset.sum_sub_distrib]; linarith
      · have he' : e 0 ∉ Icc a b := fun k => he (hab k)
        rw [tout e he', sl e he', sub_self, Finset.sum_eq_zero fun c _ => D_out (I0 c) c e he', neg_zero]
    simp only [key, integral_neg]
    rw [integral_finsetSum _ fun c _ => ?_, Finset.sum_eq_zero fun c _ => no_flow hL (cI c) (gI c) (I0 c) c, neg_zero]
    exact slab_ok (((cI c).continuous_fderiv (by simp)).clm_apply continuous_const) (D_out (I0 c) c)

end LCC9
