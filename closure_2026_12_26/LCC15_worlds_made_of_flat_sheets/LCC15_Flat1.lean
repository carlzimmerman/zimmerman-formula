import LCC15_Flat
import LCC15_Pull
import LCC13_Two6
import LCC13_LongFlat2
/-! Tools for a world made of flat sheets: what is told by time and height alone, its slopes, its sums over the box; shape, volume and slopes by a, b, r, B. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued cube spread)
open LCC13.LongFlat (three line)
open LCC10 (Shape Real3 qi up ga L3 Fl sD)

/-! ### events and lanes -/
lemma ev_ext {e e' : Event} (h0 : e 0 = e' 0) (h1 : e 1 = e' 1) (h2 : e 2 = e' 2) (h3 : e 3 = e' 3) : e = e' := by
  funext c; fin_cases c <;> assumption
@[simp] lemma pt2 (s x : ℝ) : pt s x 2 = 0 := rfl
@[simp] lemma pt3 (s x : ℝ) : pt s x 3 = 0 := rfl
@[simp] lemma lane0 (e : Event) : lane e 0 = e 0 := rfl
@[simp] lemma lane1 (e : Event) : lane e 1 = e 1 := rfl
@[simp] lemma lane2 (e : Event) : lane e 2 = 0 := rfl
@[simp] lemma lane3 (e : Event) : lane e 3 = 0 := rfl
lemma lane_of_pt (s x : ℝ) : lane (pt s x) = pt s x := rfl
lemma pt_zero (s : ℝ) : pt s 0 = Fin.cons s 0 := ev_ext rfl rfl rfl rfl
lemma pt_line (s x : ℝ) : pt s x = s • (Pi.single 0 1 : Event) + x • (Pi.single 1 1 : Event) := ev_ext (by simp) (by simp) (by simp) (by simp)
lemma pt_cd : ContDiff ℝ ∞ fun z : ℝ × ℝ => pt z.1 z.2 := by simp only [pt_line]; fun_prop
lemma pt_cont (s : ℝ) : Continuous (pt s) := by simp only [funext (pt_line s)]; fun_prop
lemma place_pt (s s' x : ℝ) : place (pt s x) = place (pt s' x) := rfl

/-- told by the time and the height, at the times J -/
def Thru (J : Set ℝ) {E : Type*} (f : Event → E) : Prop := ∀ e, e 0 ∈ J → f e = f (lane e)
namespace Thru
variable {J : Set ℝ} {f : Event → ℝ}
lemma nearJ (oJ : IsOpen J) {e : Event} (he : e 0 ∈ J) : ∀ᶠ z in 𝓝 e, z 0 ∈ J := (continuous_apply (0 : Fin 4)).continuousAt.preimage_mem_nhds (oJ.mem_nhds he)
/-- the same after a step along the sheets -/
lemma step (h : Thru J f) {e d : Event} (he : e 0 ∈ J) (d0 : d 0 = 0) (d1 : d 1 = 0) : f (e + d) = f e := by
  rw [h e he, h (e + d) (by simpa [d0] using he)]; congr 1
  exact ev_ext (by simp [d0]) (by simp [d1]) rfl rfl
/-- so are its slopes -/
lemma D (oJ : IsOpen J) (h : Thru J f) (c : Fin 4) : Thru J (LCC2.D c f) := fun e he => by
  unfold LCC2.D
  have a : f =ᶠ[𝓝 e] fun z => f (z + (lane e - e)) := by
    filter_upwards [nearJ oJ he] with z hz
    exact (h.step hz (by simp) (by simp)).symm
  rw [a.fderiv_eq, fderiv_comp_add_right]; congr 2; abel
/-- no slope along the sheets -/
lemma side (h : Thru J f) {i : Fin 3} (hi : i ≠ 0) {e : Event} (he : e 0 ∈ J) : LCC2.D i.succ f e = 0 := by
  by_cases d : DifferentiableAt ℝ f e
  · have a := D_line d i.succ
    have b : (fun r : ℝ => f (e + r • (Pi.single i.succ 1 : Event))) = fun _ => f e := funext fun r =>
      h.step he (by simp [(Fin.succ_ne_zero i).symm]) (by
        have : (1 : Fin 4) ≠ i.succ := fun q => hi (Fin.succ_injective _ (q.symm.trans rfl : i.succ = Fin.succ 0))
        simp [this])
    rw [b] at a; exact a.unique (hasDerivAt_const _ _)
  · unfold LCC2.D; rw [fderiv_zero_of_not_differentiableAt d]; rfl
end Thru

/-- slopes along the height and along the time, as slopes of functions of one number -/
lemma der_x {f : Event → ℝ} {t x : ℝ} (h : DifferentiableAt ℝ f (pt t x)) : HasDerivAt (fun x => f (pt t x)) (D 1 f (pt t x)) x := by
  have a : HasDerivAt (pt t) (Pi.single 1 1 : Event) x := by
    rw [funext (pt_line t)]; simpa using ((hasDerivAt_id x).smul_const (Pi.single 1 1 : Event)).const_add (t • (Pi.single 0 1 : Event))
  exact h.hasFDerivAt.comp_hasDerivAt x a
lemma der_t {f : Event → ℝ} {t x : ℝ} (h : DifferentiableAt ℝ f (pt t x)) : HasDerivAt (fun s => f (pt s x)) (D 0 f (pt t x)) t := by
  have a : HasDerivAt (fun s => pt s x) (Pi.single 0 1 : Event) t := by
    rw [funext fun s => pt_line s x]; simpa using ((hasDerivAt_id t).smul_const (Pi.single 0 1 : Event)).add_const (x • (Pi.single 1 1 : Event))
  exact h.hasFDerivAt.comp_hasDerivAt t a
/-- what fits the box goes round in the height -/
lemma go_round {A : ℝ} {E : Type*} {f : Event → E} (g : Glued A f) (t : ℝ) : Function.Periodic (fun x => f (pt t x)) A := fun x => by
  have := g (pt t x) 0
  change f (pt t (x + A)) = f (pt t x)
  rw [← this]; congr 1; exact ev_ext (by simp) (by simp) (by simp) (by simp)

/-! ### sums and tests -/
/-- a sum over the box of what is told by time and height alone -/
theorem Sum_flat {A t : ℝ} (hA : 0 < A) {f : Event → ℝ} (h : ∀ e, e 0 = t → f e = f (lane e)) (hf : Cs t f) : Sum A t f = A ^ 2 * Rd A fun x => f (pt t x) := by
  have a := three A hf.cont
  have b : ∀ a b c : ℝ, f (Fin.cons t ![a, b, c]) = f (pt t a) := fun a b c => (h _ rfl).trans rfl
  simp only [b, line hA] at a
  rw [LCC13.Sum, a, integral_const_mul, integral_const_mul, Rd, intervalIntegral.integral_of_le hA.le, integral_Icc_eq_integral_Ioc]; ring
/-- a test of the height alone is a test of the slice -/
theorem lift_test {A t : ℝ} {φ φ' : ℝ → ℝ} (h : Tst A φ φ') : Test A t (fun e => φ (e 1)) ∧ (∀ e, D 1 (fun e => φ (e 1)) e = φ' (e 1)) ∧ ∀ i : Fin 3, i ≠ 0 → ∀ e, D i.succ (fun e => φ (e 1)) e = 0 := by
  have d : ∀ e : Event, HasFDerivAt (fun e : Event => φ (e 1)) (φ' (e 1) • (ContinuousLinearMap.proj 1 : Event →L[ℝ] ℝ)) e := fun e =>
    (h.d (e 1)).comp_hasFDerivAt e (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1).hasFDerivAt
  have cφ : ContDiff ℝ 1 φ := contDiff_one_iff_deriv.2 ⟨fun x => (h.d x).differentiableAt, by rw [show deriv φ = φ' from funext fun x => (h.d x).deriv]; exact h.c⟩
  refine ⟨⟨fun e _ => (cφ.comp (contDiff_apply ℝ ℝ (1 : Fin 4))).contDiffAt, fun e i => ?_⟩, fun e => ?_, fun i hi e => ?_⟩
  · by_cases hi : i = 0
    · subst hi; simpa using h.p (e 1)
    · have : (1 : Fin 4) ≠ i.succ := fun q => hi (Fin.succ_injective _ (q.symm.trans rfl : i.succ = Fin.succ 0))
      simp [this]
  · unfold LCC2.D; rw [(d e).fderiv]; simp
  · have : (1 : Fin 4) ≠ i.succ := fun q => hi (Fin.succ_injective _ (q.symm.trans rfl : i.succ = Fin.succ 0))
    unfold LCC2.D; rw [(d e).fderiv]; simp [this]

/-! ### the shape -/
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
section shape
variable (M : Motion w K J A S) (F : Flat K J S)
include F
lemma th_h (i j : Fin 3) : Thru J fun e => S.h e i j := fun e he => by simp only [← F.shape e he]
lemma th_N : Thru J S.N := F.clock
lemma th_root : Thru J S.root := fun e he => by unfold Story.root; rw [← F.shape e he]
lemma th_q (i j : Fin 3) : Thru J fun e => S.q e i j := fun e he => by unfold Story.q; simp only [← F.shape e he]
lemma th_sD (oJ : IsOpen J) : Thru J (sD S.h) := fun e he => by
  funext c i j; exact (th_h F i j).D oJ c e he
lemma th_p : Thru J S.p := fun e he => by unfold Story.p; rw [← F.shape e he, ← (F.push e he).2.1]
lemma th_Y : Thru J S.Y := fun e he => by unfold Story.Y; rw [← F.clock e he, ← (F.push e he).1]
omit F in
lemma h_pos (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J) (i : Fin 3) : 0 < S.h e i i := (M.h.2 e he).diag_pos
/-- h, h^ij and sqrt(h) by h_11 and h_22 -/
lemma h_diag {e : Event} (he : e 0 ∈ J) : S.h e = fun i j => if i = j then ![S.h e 0 0, S.h e 1 1, S.h e 1 1] i else 0 := by
  obtain ⟨a, b⟩ := F.round e he
  funext i j
  by_cases q : i = j
  · subst q; fin_cases i <;> simp [a]
  · rw [b i j q, ite_eq_right q]
include M
lemma q_diag {e : Event} (he : e 0 ∈ J) : S.q e = fun i j => if i = j then ![1 / S.h e 0 0, 1 / S.h e 1 1, 1 / S.h e 1 1] i else 0 := by
  have p0 := (h_pos M he 0).ne'; have p1 := (h_pos M he 1).ne'
  have i1 : (Matrix.of (S.h e))⁻¹ = Matrix.of fun i j => if i = j then ![1 / S.h e 0 0, 1 / S.h e 1 1, 1 / S.h e 1 1] i else 0 := by
    refine Matrix.inv_eq_right_inv ?_
    ext i j
    rw [Matrix.mul_apply]
    simp only [Matrix.of_apply]
    rw [h_diag F he]
    fin_cases i <;> fin_cases j <;> simp [p0, p1]
  funext i j; unfold Story.q LCC10.qi; rw [i1]; rfl
omit M in
lemma det_diag {e : Event} (he : e 0 ∈ J) : (Matrix.of (S.h e)).det = S.h e 0 0 * S.h e 1 1 ^ 2 := by
  rw [Matrix.det_fin_three]; simp only [Matrix.of_apply]
  obtain ⟨a, b⟩ := F.round e he
  rw [b 0 1 (by decide), b 0 2 (by decide), b 1 2 (by decide), b 2 1 (by decide), ← a]; ring
variable (ht : t ∈ J) (x : ℝ)
include ht
omit F in
lemma La_pos : 0 < La S t x := Real.sqrt_pos.2 (h_pos M (e := pt t x) ht 0)
omit F in
lemma Lb_pos : 0 < Lb S t x := Real.sqrt_pos.2 (h_pos M (e := pt t x) ht 1)
omit F in
lemma Lr_pos : 0 < Lr S t x := div_pos (La_pos M ht x) (Lb_pos M ht x)
omit F in
lemma LN_pos : 0 < LN S t x := M.N.2 _ ht
omit F in
lemma La_sq : La S t x ^ 2 = S.h (pt t x) 0 0 := Real.sq_sqrt (h_pos M (e := pt t x) ht 0).le
omit F in
lemma Lb_sq : Lb S t x ^ 2 = S.h (pt t x) 1 1 := Real.sq_sqrt (h_pos M (e := pt t x) ht 1).le
omit F in
lemma La_r : La S t x = Lr S t x * Lb S t x := by unfold Lr; field_simp [(Lb_pos M ht x).ne']
/-- the slice's volume -/
lemma root_flat : S.root (pt t x) = Lr S t x * Lb S t x ^ 3 := by
  have a := La_pos M ht x; have b := Lb_pos M ht x
  unfold Story.root; rw [det_diag F (e := pt t x) ht, ← La_sq M ht, ← Lb_sq M ht, show La S t x ^ 2 * (Lb S t x ^ 2) ^ 2 = (La S t x * Lb S t x ^ 2) ^ 2 by ring, Real.sqrt_sq (by positivity), La_r M ht]; ring
end shape

/-! ### slopes of the shape -/
section slopes
variable (oJ : IsOpen J) (M : Motion w K J A S) (F : Flat K J S) (ht : t ∈ J) (x : ℝ)
include oJ F in
/-- no slopes of what is not on the diagonal; none along the sheets; both lengths along the sheets slope alike -/
lemma sD_flat {e : Event} (he : e 0 ∈ J) : (∀ c i j, i ≠ j → sD S.h e c i j = 0) ∧ (∀ (i : Fin 3), i ≠ 0 → sD S.h e i.succ = 0) ∧ ∀ c, sD S.h e c 2 2 = sD S.h e c 1 1 := by
  refine ⟨fun c i j n => ?_, fun i hi => ?_, fun c => ?_⟩
  · have a : (fun z => S.h z i j) =ᶠ[𝓝 e] fun _ => 0 := by filter_upwards [Thru.nearJ oJ he] with z hz using (F.round z hz).2 i j n
    unfold LCC10.sD LCC2.D; rw [a.fderiv_eq, fderiv_const_apply]; rfl
  · funext a b; exact (th_h F a b).side hi he
  · have a : (fun z => S.h z 2 2) =ᶠ[𝓝 e] fun z => S.h z 1 1 := by filter_upwards [Thru.nearJ oJ he] with z hz using ((F.round z hz).1).symm
    unfold LCC10.sD LCC2.D; rw [a.fderiv_eq]
include M ht
lemma h_d (i j : Fin 3) : DifferentiableAt ℝ (fun e => S.h e i j) (pt t x) := by
  have a := (M.h.1 (pt t x) ht).differentiableAt (by norm_num)
  exact differentiableAt_pi.1 (differentiableAt_pi.1 a i) j
/-- B = log b along the height -/
lemma LB_der : HasDerivAt (LB S t) (sD S.h (pt t x) 1 1 1 / (2 * Lb S t x ^ 2)) x := by
  have b := Lb_pos M ht x
  have a := ((der_x (h_d M ht x 1 1)).sqrt (h_pos M (e := pt t x) ht 1).ne').log b.ne'
  refine a.congr_deriv ?_
  change D 1 (fun e => S.h e 1 1) (pt t x) / (2 * Lb S t x) / Lb S t x = D 1 (fun e => S.h e 1 1) (pt t x) / (2 * Lb S t x ^ 2)
  field_simp
lemma sD_B : sD S.h (pt t x) 1 1 1 = 2 * Lb S t x ^ 2 * deriv (LB S t) x := by
  have b := Lb_pos M ht x
  rw [(LB_der M ht x).deriv]; field_simp
lemma LN_der : HasDerivAt (LN S t) (D 1 S.N (pt t x)) x := der_x ((M.N.1 (pt t x) ht).differentiableAt (by norm_num))
end slopes
end LCC15
