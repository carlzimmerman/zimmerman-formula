import LCC18_Flat1
import LCC15_Flat2
/-! A world made of flat sheets with straight axes on one slice, as in LCC15: the push and its numbers, charge, the even numbers. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC18
open LCC1 LCC2 LCC3 LCC13 LCC15
open LCC9 (Glued cube spread)
open LCC10 (Shape Real3 qi up ga L3 Fl sD)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
/-- where the bit with the number q stands -/
lemma spot_pt (F : Sheets K J S) (ht : t ∈ J) (j : Fin k) (q : ℝ) : spot (S.F.v j) (pt t q) = pt t (LX S j t q) := by
  obtain ⟨_, a, b⟩ := F.places j (pt t q) ht
  refine ev_ext rfl rfl ?_ ?_
  · change (0 : ℝ) + S.F.v j (pt t q) 1 = 0; rw [a, add_zero]
  · change (0 : ℝ) + S.F.v j (pt t q) 2 = 0; rw [b, add_zero]
/-- a bit and the bit under the same height stand under one height -/
lemma spot_lane (F : Sheets K J S) (j : Fin k) {e : Event} (he : e 0 ∈ J) : lane (spot (S.F.v j) e) = spot (S.F.v j) (lane e) := by
  obtain ⟨a, _, _⟩ := F.places j e he
  obtain ⟨_, b, c⟩ := F.places j (lane e) he
  refine ev_ext rfl ?_ ?_ ?_
  · change e 1 + S.F.v j e 0 = e 1 + S.F.v j (lane e) 0; rw [← a]
  · change (0 : ℝ) = 0 + S.F.v j (lane e) 1; rw [b, add_zero]
  · change (0 : ℝ) = 0 + S.F.v j (lane e) 2; rw [c, add_zero]

/-- h^ii, one at a time -/
lemma q_ii (M : Motion w K J A S) (F : Sheets K J S) {e : Event} (he : e 0 ∈ J) (i : Fin 3) : S.q e i i = 1 / S.h e i i := by
  rw [q_diag M F he]; fin_cases i <;> simp
section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S) (ht : t ∈ J)
include oJ hA hK M F ht
omit F in
lemma mu_one {e : Event} (he : e 0 = t) : S.F.mu e = S.F.mu (pt t 0) := (mu_num oJ hA hK M ht he).trans (mu_num oJ hA hK M ht (e := pt t 0) rfl).symm
omit F in
lemma nu_one {e : Event} (he : e 0 = t) : S.F.nu e = S.F.nu (pt t 0) := (nu_num oJ hA hK M ht he).trans (nu_num oJ hA hK M ht (e := pt t 0) rfl).symm
omit F in
lemma grow_one {e : Event} (he : e 0 = t) : S.grow e = Lk S t := (grow_num oJ hA hK M ht he).trans (grow_num oJ hA hK M ht (e := pt t 0) rfl).symm
omit oJ hA hK F in
lemma LP_a (x : ℝ) : LP S t x / Lb S t x ^ 2 = La S t x * S.F.P (pt t x) 0 := by
  have b := Lb_pos M ht x
  unfold LP; field_simp
set_option linter.unusedSectionVars false in
/-- signed push: what LCC13 calls p, pull, W, H at the height x -/
theorem flat_p (x : ℝ) : S.p (pt t x) = |LP S t x / Lb S t x ^ 2| := by
  obtain ⟨_, _, a, b⟩ := F.push (pt t x) ht
  rw [LP_a M ht, ← Real.sqrt_sq_eq_abs, mul_pow, La_sq M ht]
  unfold Story.p LCC13.sq; congr 1
  simp only [Fin.sum_univ_three, a, b]; ring
lemma pull_flat (x : ℝ) : S.pull w (pt t x) = |gs w.c (w.thr (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2)| := by
  unfold Story.pull; rw [flat_p oJ hA hK M F ht, mu_one oJ hA hK M ht (e := pt t x) rfl, gs_law]
theorem flat_W (x : ℝ) : S.W w (pt t x) = Ws w.c (w.thr (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2) := by
  unfold Story.W Ws; rw [flat_p oJ hA hK M F ht, mu_one oJ hA hK M ht (e := pt t x) rfl]
theorem flat_H (x : ℝ) : S.H w (pt t x) = Hs w.c (w.thr (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2) := by
  unfold Story.H Hs; rw [flat_W oJ hA hK M F ht, pull_flat oJ hA hK M F ht, flat_p oJ hA hK M F ht, gs_mul w.c (w.pos _)]
lemma W_lane {e : Event} (he : e 0 = t) : S.W w e = S.W w (lane e) := by
  unfold Story.W; rw [th_p F e (he ▸ ht), mu_one oJ hA hK M ht he, mu_one oJ hA hK M ht (e := lane e) he]
lemma H_lane {e : Event} (he : e 0 = t) : S.H w e = S.H w (lane e) := by
  unfold Story.H Story.pull; rw [W_lane oJ hA hK M F ht he, th_p F e (he ▸ ht), mu_one oJ hA hK M ht he, mu_one oJ hA hK M ht (e := lane e) he]

/-! ### the push -/
/-- (P) the flux changed -/
theorem flat_push (x : ℝ) : HasDerivAt (LY S t) (LN S t x * Lr S t x * Lb S t x * gs w.c (w.thr (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2)) x := by
  have a := der_x ((tY M ht).d (e := pt t x) rfl)
  refine a.congr_deriv ?_
  have b := push_eq oJ hA hK M (e := pt t x) ht 0
  obtain ⟨_, _, c, d⟩ := F.push (pt t x) ht
  have g := gs_mul w.c (w.pos (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2)
  rw [pull_flat oJ hA hK M F ht, flat_p oJ hA hK M F ht, Fin.sum_univ_three, c, d, mul_zero, mul_zero, add_zero, add_zero, ← La_sq M ht] at b
  refine b.trans ?_
  rw [mul_assoc (LN S t x), mul_assoc (LN S t x), ← La_r M ht]
  have e := LP_a M ht x
  set p := LP S t x / Lb S t x ^ 2
  set G := gs w.c (w.thr (S.F.mu (pt t 0))) p
  change LN S t x * _ = LN S t x * _
  congr 1
  have l := La_pos M ht x
  by_cases z : p = 0
  · have : S.F.P (pt t x) 0 = 0 := by rw [z] at e; exact (mul_eq_zero.1 e.symm).resolve_left l.ne'
    have g0 : G = 0 := by change gs _ _ p = 0; rw [z]; simp [gs]
    rw [this, g0]; ring
  · have q : |p| ≠ 0 := abs_ne_zero.2 z
    have : La S t x ^ 2 * S.F.P (pt t x) 0 = La S t x * p := by rw [e]; ring
    rw [this, div_mul_eq_mul_div, div_eq_iff q]
    have : |G| * p = G * |p| := by
      have h : p * (|G| * p) = p * (G * |p|) := by rw [show p * (|G| * p) = |G| * (p * p) by ring, ← abs_mul_abs_self p, ← mul_assoc, ← g]; ring
      exact mul_left_cancel₀ z h
    linear_combination La S t x * this

/-! ### the even numbers -/
omit oJ hK in
lemma bulk_flat : bulk A t S = A ^ 2 * LV S A t := by
  change LCC13.Sum A t S.root = _
  rw [Sum_flat hA (fun e he => th_root F e (he ▸ ht)) (troot M ht).cs]
  congr 1; exact Rd_congr fun x => root_flat M F ht x
omit oJ M ht in
lemma Km_flat (j : Fin k) : LCC13.Sum A t (fun e => (K j).M (place e)) = A ^ 2 * Rd A (Km K j) := by
  rw [Sum_flat hA (fun e _ => (F.stuff j e).1) (fM hK t j).c]; rfl
omit oJ M ht in
lemma Kc_flat (j : Fin k) : LCC13.Sum A t (fun e => (K j).m (place e)) = A ^ 2 * Rd A (Kc K j) := by
  rw [Sum_flat hA (fun e _ => (F.stuff j e).2) (fm hK t j).c]; rfl
theorem flat_Y : Rd A (fun x => Lr S t x * Lb S t x ^ 3 * LY S t x) = 0 := by
  have a := Y_mean oJ hA hK M ht
  rw [Sum_flat hA (fun e he => by rw [th_root F e (he ▸ ht), th_Y F e (he ▸ ht)]) ((troot M ht).fn.mul (tY M ht).fn).c] at a
  rw [← (mul_eq_zero.1 a).resolve_left (by positivity)]
  exact Rd_congr fun x => by rw [root_flat M F ht]; rfl
theorem flat_mu : S.F.mu (pt t 0) * LV S A t = ∑ j, Rd A (Kc K j) := by
  have a := mu_is oJ hA hK M ht
  rw [bulk_flat hA M F ht, ← pt_zero, Finset.sum_congr rfl fun j _ => Kc_flat hA hK F j, ← Finset.mul_sum] at a
  exact mul_left_cancel₀ (by positivity : A ^ 2 ≠ 0) (by linear_combination a)
theorem flat_nu : S.F.nu (pt t 0) * LV S A t = ∑ j, Rd A (fun q => Kc K j q * (K j).f) := by
  have a := nu_is oJ hA hK M ht
  have b : ∀ j, LCC13.Sum A t (fun e => (K j).m (place e) * (K j).f) = A ^ 2 * Rd A (fun q => Kc K j q * (K j).f) := fun j => by
    rw [Sum_flat hA (fun e _ => by rw [(F.stuff j e).2]) ((fm hK t j).mul (Fn.const _)).c]; rfl
  rw [bulk_flat hA M F ht, ← pt_zero, Finset.sum_congr rfl fun j _ => b j, ← Finset.mul_sum] at a
  exact mul_left_cancel₀ (by positivity : A ^ 2 ≠ 0) (by linear_combination a)
/-- how the push's energy goes with the mean charge -/
lemma thr_rate (x : ℝ) : deriv (fun m => Wr w.c (w.thr m) (S.p (pt t x))) (S.F.mu (pt t 0)) = deriv w.thr (S.F.mu (pt t 0)) * Ts w.c (w.thr (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2) := by
  have a := Ts_der w.c (w.pos (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2)
  have b := ((M.thr (pt t 0) ht).differentiableAt (by simp)).hasDerivAt
  rw [flat_p oJ hA hK M F ht]
  exact ((a.comp _ b).deriv).trans (mul_comm _ _)
theorem flat_kp : S.kp (pt t 0) * LV S A t = Rd A fun x => Lr S t x * Lb S t x ^ 3 * LN S t x * (deriv w.thr (S.F.mu (pt t 0)) * Ts w.c (w.thr (S.F.mu (pt t 0))) (LP S t x / Lb S t x ^ 2)) := by
  have a := kp_is oJ hA hK M ht
  have c : Cs t fun e => deriv (fun m => Wr w.c (w.thr m) (S.p e)) (S.F.mu (pt t 0)) := fun e he => by
    have r : ∀ p, deriv (fun m => Wr w.c (w.thr m) p) (S.F.mu (pt t 0)) = fderiv ℝ (fun z : ℝ × ℝ => Wr w.c z.1 z.2) (w.thr (S.F.mu (pt t 0)), p) (deriv w.thr (S.F.mu (pt t 0)), 0) := fun p => by
      have b := ((M.thr (pt t 0) ht).differentiableAt (by simp)).hasDerivAt
      exact (((Wr_c1 w.c (w.pos _) p).differentiableAt (by simp)).hasFDerivAt.comp_hasDerivAt (S.F.mu (pt t 0)) (b.prodMk (hasDerivAt_const _ p))).deriv
    simp only [r]
    have g := (Wr_c1 w.c (w.pos (S.F.mu (pt t 0))) (S.p e)).continuousAt_fderiv (by simp)
    exact (ContinuousAt.comp (f := fun e => (w.thr (S.F.mu (pt t 0)), S.p e)) g (continuousAt_const.prodMk ((fp M ht).c e he))).clm_apply continuousAt_const
  rw [bulk_flat hA M F ht, ← pt_zero, Sum_congr (g := fun e => S.root e * S.N e * deriv (fun m => Wr w.c (w.thr m) (S.p e)) (S.F.mu (pt t 0))) fun e he => by rw [mu_one oJ hA hK M ht he],
    Sum_flat hA (fun e he => by rw [th_root F e (he ▸ ht), th_N F e (he ▸ ht), th_p F e (he ▸ ht)]) (show Cs t fun e => S.root e * S.N e * deriv (fun m => Wr w.c (w.thr m) (S.p e)) (S.F.mu (pt t 0)) from fun e he => (((troot M ht).cs e he).mul ((tN M ht).cs e he)).mul (c e he))] at a
  refine mul_left_cancel₀ (by positivity : A ^ 2 ≠ 0) ((by ring : _ = _).trans (a.trans ?_))
  congr 1; exact Rd_congr fun x => by rw [thr_rate oJ hA hK M F ht, root_flat M F ht]; rfl

/-! ### charge -/
omit oJ hK in
/-- a test of the height, met where the matter stands -/
lemma sum_spot {φ : ℝ → ℝ} (hφ : Continuous φ) (pφ : Function.Periodic φ A) (j : Fin k) {f : Event → ℝ} (hf : Fn A t f) (lf : ∀ e, e 0 = t → f e = f (lane e)) :
    LCC13.Sum A t (fun e => f e * φ (spot (S.F.v j) e 1)) = A ^ 2 * Rd A fun q => f (pt t q) * φ (LX S j t q) := by
  have g : Fn A t fun e : Event => φ (e 1) := ⟨fun e _ => (hφ.comp (continuous_apply 1)).continuousAt, fun e i => by
    by_cases hi : i = 0
    · subst hi; simpa using pφ (e 1)
    · have : (1 : Fin 4) ≠ i.succ := fun q => hi (Fin.succ_injective _ (q.symm.trans rfl : i.succ = Fin.succ 0))
      simp [this]⟩
  rw [Sum_flat hA (fun e he => by rw [lf e he, ← spot_lane F j (he ▸ ht)]; rfl) (hf.mul (fspot M ht j g)).c]
  congr 1
/-- (Ch) the push's potential changed -/
theorem flat_charge {φ φ' : ℝ → ℝ} (h : Tst A φ φ') :
    Rd A (fun x => LP S t x * φ' x + S.F.nu (pt t 0) * (Lr S t x * Lb S t x ^ 3) * φ x) = ∑ j, Rd A fun q => Kc K j q * (K j).f * φ (LX S j t q) := by
  obtain ⟨h1, h2, h3⟩ := lift_test (t := t) h
  have a := charge_eq oJ hA hK M ht h1
  have cφ' : Fn A t fun e : Event => φ' (e 1) := by have := h1.dfn 1; rwa [funext h2] at this
  have b : ∀ j, LCC13.Sum A t (fun e => (K j).m (place e) * (K j).f * φ (spot (S.F.v j) e 1)) = A ^ 2 * Rd A (fun q => Kc K j q * (K j).f * φ (LX S j t q)) := fun j =>
    sum_spot hA M F ht h.cont h.p j ((fm hK t j).mul (Fn.const _)) fun e _ => by rw [(F.stuff j e).2]
  rw [Finset.sum_congr rfl fun j _ => b j, ← Finset.mul_sum, Sum_congr (g := fun e => S.root e * (S.F.P e 0 * φ' (e 1) + S.F.nu (pt t 0) * φ (e 1))) fun e he => by
      obtain ⟨_, _, c, d⟩ := F.push e (he ▸ ht)
      rw [Fin.sum_univ_three, c, d, nu_one oJ hA hK M ht he]
      change S.root e * (S.F.P e 0 * D 1 (fun e : Event => φ (e 1)) e + _ + _ + _) = _
      rw [h2]; ring,
    Sum_flat hA (fun e he => by rw [th_root F e (he ▸ ht), (F.push e (he ▸ ht)).2.1]; rfl) ((troot M ht).fn.mul (((fP M ht 0).mul cφ').add ((Fn.const _).mul h1.fn))).c] at a
  refine Eq.trans (Rd_congr fun x => ?_) (mul_left_cancel₀ (by positivity : A ^ 2 ≠ 0) a)
  rw [root_flat M F ht]; unfold LP; rw [La_r M ht]; simp only [pt1]; ring
end eqs
end LCC18
