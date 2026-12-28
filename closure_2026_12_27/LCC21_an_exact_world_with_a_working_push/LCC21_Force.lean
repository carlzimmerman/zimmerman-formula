import LCC21_Allow
import Mathlib.Analysis.Calculus.LineDeriv.IntegrationByParts
import LCC21_Cont
import LCC13_Place
/-! THE PLACES OF MATTER in a resting sheet world: if there is no force on any kind, the action does not change to first order when one kind's places are changed. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3 LCC13
open LCC4 (emb spot_emb)
open LCC19.Whole (Big TT Chg Den Mat big there Runs g1 runs dens_big)

variable {s : Sheet} {r A : ℝ} {w : Law} {M0 m0 Ms ms : ℝ → ℝ} {tau : ℝ}

/-- slopes across the height, where the factor need not have a slope -/
lemma null_still {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {J : Set ℝ} {f : Event → E} (hf : LCC3.Bump J f) (L : E →L[ℝ] ℝ) {b : ℝ → ℝ} (cb : Continuous b) {c : Fin 4} (hc : c ≠ 1) :
    Null fun e => b (e 1) * L (fderiv ℝ f e (Pi.single c 1)) := by
  obtain ⟨a, d⟩ := part_cd hf L
  have i := whole_D a d cb c
  simp only [part_D hf L] at i
  refine ⟨i, ?_⟩
  have p := integral_bilinear_hasLineDerivAt_right_eq_neg_left_of_integrable (μ := (volume : Measure Event)) (B := ContinuousLinearMap.mul ℝ ℝ) (f := fun e : Event => b (e 1)) (f' := fun _ => 0) (g := fun e => L (f e)) (g' := fun e => L (fderiv ℝ f e (Pi.single c 1))) (v := (Pi.single c 1 : Event))
    (by simp) (by simpa using i) (by simpa using whole a d cb) (fun x _ => ?_) fun x _ => ?_
  · simpa using p
  · show HasDerivAt (fun t : ℝ => b ((x + t • (Pi.single c 1 : Event)) 1)) 0 0
    simp only [Pi.add_apply, Pi.smul_apply, Pi.single_apply, hc.symm, ite_false, smul_zero, add_zero]
    exact hasDerivAt_const _ _
  · exact (L.hasFDerivAt.comp x ((hf.1.differentiable (by simp)) x).hasFDerivAt).hasLineDerivAt (Pi.single c 1)

/-- a bit of matter as a function of rest mass and charge, of its height and of dx/dt -/
noncomputable def Bt (s : Sheet) (q : (ℝ × ℝ) × (ℝ × Space)) : ℝ :=
  q.1.1 * √(s.n q.2.1 ^ 2 - (s.X q.2.1 * q.2.2 0 ^ 2 + s.Z q.2.1 * q.2.2 1 ^ 2 + s.Z q.2.1 * q.2.2 2 ^ 2)) + q.1.2 * (s.n q.2.1 * (s.y q.2.1 + s.κ q.2.1))
section
variable (g : Good s r A)
include g
lemma Mat_Bt (M m x : ℝ) (u : Space) : Mat 1 ((M, m, u), ((fun a b => sg (s.n x) (s.X x) (s.Z x) a b), s.y x, s.κ x)) = Bt s ((M, m), (x, u)) := by
  obtain ⟨n0, X0, Z0⟩ := g.pos x
  show M * √(-pair (sg (s.n x) (s.X x) (s.Z x)) (Fin.cons 1 fun i : Fin 3 => u i) (Fin.cons 1 fun i : Fin 3 => u i)) + m * (1 * s.y x + s.κ x) * lapse (sg (s.n x) (s.X x) (s.Z x)) = _
  rw [pair_sg, neg_neg, sg_lapse n0 X0 Z0]; unfold Bt; ring
lemma Bt_cd {M m x : ℝ} {u : Space} (sl : s.X x * u 0 ^ 2 + s.Z x * u 1 ^ 2 + s.Z x * u 2 ^ 2 < s.n x ^ 2) : ContDiffAt ℝ 1 (Bt s) ((M, m), (x, u)) := by
  have cn : ContDiff ℝ 1 fun q : (ℝ × ℝ) × (ℝ × Space) => s.n q.2.1 := (g.n2.of_le (by norm_num)).comp (contDiff_snd.fst)
  have cX : ContDiff ℝ 1 fun q : (ℝ × ℝ) × (ℝ × Space) => s.X q.2.1 := (g.X2.of_le (by norm_num)).comp (contDiff_snd.fst)
  have cZ : ContDiff ℝ 1 fun q : (ℝ × ℝ) × (ℝ × Space) => s.Z q.2.1 := (g.Z2.of_le (by norm_num)).comp (contDiff_snd.fst)
  have cy : ContDiff ℝ 1 fun q : (ℝ × ℝ) × (ℝ × Space) => s.y q.2.1 := g.y1.comp (contDiff_snd.fst)
  have ck : ContDiff ℝ 1 fun q : (ℝ × ℝ) × (ℝ × Space) => s.κ q.2.1 := g.k1.comp (contDiff_snd.fst)
  have cu : ∀ i : Fin 3, ContDiff ℝ 1 fun q : (ℝ × ℝ) × (ℝ × Space) => q.2.2 i := fun i => ((EuclideanSpace.proj i : Space →L[ℝ] ℝ) ∘L ContinuousLinearMap.snd ℝ ℝ Space ∘L ContinuousLinearMap.snd ℝ (ℝ × ℝ) (ℝ × Space)).contDiff
  have cs : ContDiff ℝ 1 fun q : (ℝ × ℝ) × (ℝ × Space) => s.n q.2.1 ^ 2 - (s.X q.2.1 * q.2.2 0 ^ 2 + s.Z q.2.1 * q.2.2 1 ^ 2 + s.Z q.2.1 * q.2.2 2 ^ 2) :=
    (cn.pow 2).sub (((cX.mul ((cu 0).pow 2)).add (cZ.mul ((cu 1).pow 2))).add (cZ.mul ((cu 2).pow 2)))
  exact ((contDiff_fst.fst.contDiffAt).mul (cs.contDiffAt.sqrt (sub_pos.2 sl).ne')).add ((contDiff_fst.snd.contDiffAt).mul (cn.mul (cy.add ck)).contDiffAt)
/-- its slope when height and dx/dt change -/
lemma Bt_slope {M m x : ℝ} (j : Fin 5) (V U : Space) :
    fderiv ℝ (Bt s) ((M, m), (x, run r j)) ((0, 0), (V 0, U)) =
      V 0 * (M * (2 * s.n x * deriv s.n x - if j = 0 then 0 else deriv s.Z x * r ^ 2) / (2 * s.rj r j x) + m * deriv (fun x => s.n x * (s.y x + s.κ x)) x)
      + (-(M * s.Z x * run r j 1 / s.rj r j x) * U 1 + -(M * s.Z x * run r j 2 / s.rj r j x) * U 2) := by
  have R := root_run (r := r) (s.X x) (s.Z x) j
  have sl : s.X x * run r j 0 ^ 2 + s.Z x * run r j 1 ^ 2 + s.Z x * run r j 2 ^ 2 < s.n x ^ 2 := by
    rw [R]; split_ifs
    · exact pow_pos (g.pos x).1 2
    · exact g.slow _
  have a := line_slope ((Bt_cd g (M := M) (m := m) sl).differentiableAt (by simp)) ((0, 0), (V 0, U))
  have x0 : HasDerivAt (fun t : ℝ => x + t * V 0) (V 0) 0 := ln _ _
  have at0 : ∀ {φ : ℝ → ℝ} {φ' : ℝ}, HasDerivAt φ φ' x → HasDerivAt (fun t : ℝ => φ (x + t * V 0)) (φ' * V 0) 0 := fun {φ φ'} q => HasDerivAt.comp (h₂ := φ) (0 : ℝ) (by rw [zero_mul, add_zero]; exact q) x0
  have dn := at0 ((g.n2.differentiable (by simp)) x).hasDerivAt
  have dX := at0 ((g.X2.differentiable (by simp)) x).hasDerivAt
  have dZ := at0 ((g.Z2.differentiable (by simp)) x).hasDerivAt
  have nyk : ContDiff ℝ 1 fun x => s.n x * (s.y x + s.κ x) := (g.n2.of_le (by norm_num)).mul (g.y1.add g.k1)
  have dY := at0 ((nyk.differentiable (by simp)) x).hasDerivAt
  have u := fun i : Fin 3 => ln (run r j i) (U i)
  have p := (((dn.fun_pow 2).fun_sub (((dX.fun_mul ((u 0).fun_pow 2)).fun_add (dZ.fun_mul ((u 1).fun_pow 2))).fun_add (dZ.fun_mul ((u 2).fun_pow 2)))).sqrt (by simp only [zero_mul, add_zero]; exact (sub_pos.2 sl).ne')).const_mul M |>.fun_add (dY.const_mul m)
  have form : (fun t : ℝ => Bt s (((M, m), (x, run r j)) + t • (((0, 0), (V 0, U)) : (ℝ × ℝ) × (ℝ × Space)))) = fun t => M * √(s.n (x + t * V 0) ^ 2 - (s.X (x + t * V 0) * (run r j 0 + t * U 0) ^ 2 + s.Z (x + t * V 0) * (run r j 1 + t * U 1) ^ 2 + s.Z (x + t * V 0) * (run r j 2 + t * U 2) ^ 2)) + m * (s.n (x + t * V 0) * (s.y (x + t * V 0) + s.κ (x + t * V 0))) := by
    funext t
    show (M + t * 0) * _ + (m + t * 0) * _ = _
    rw [mul_zero, add_zero, add_zero]; rfl
  rw [form] at a
  rw [a.unique p]
  have q0 := (rj_pos g j x).ne'
  unfold Sheet.rj at q0 ⊢
  have e2 : s.X x * 0 ^ 2 + s.Z x * run r j 1 ^ 2 + s.Z x * run r j 2 ^ 2 = if j = 0 then 0 else s.Z x * r ^ 2 := by rw [← R, run_flat]
  simp only [zero_mul, add_zero, run_flat]
  rw [e2]
  have e3 : deriv s.Z x * run r j 1 ^ 2 + deriv s.Z x * run r j 2 ^ 2 = if j = 0 then 0 else deriv s.Z x * r ^ 2 := by have := root_run (r := r) (deriv s.X x) (deriv s.Z x) j; rw [run_flat] at this; rw [← this]; ring
  rw [← e3]
  field_simp
  ring
end
end LCC21

namespace LCC21
open LCC1 LCC2 LCC3 LCC13
open LCC4 (emb spot_emb)
open LCC19.Whole (Big TT Chg Den Mat big there Runs g1 runs dens_big)
variable {s : Sheet} {r A : ℝ} {w : Law} {M0 m0 Ms ms : ℝ → ℝ} {tau : ℝ}
section
variable (g : Good s r A) (hw : ContDiff ℝ 1 w.thr) (h : Heap A M0 m0 Ms ms)
include g hw
/-- the action when only the places of the kind j are changed -/
lemma dens_place (j : Fin 5) (v' : Event → Space) (e : Event) :
    LCC11.dens w (heap M0 m0 Ms ms) { (s.story r).F with v := Function.update (s.story r).F.v j v' } (s.story r).l e - LCC11.dens w (heap M0 m0 Ms ms) (s.story r).F (s.story r).l e =
      -(Bt s (((if j = 0 then M0 (e 1) else Ms (e 1)), (if j = 0 then m0 (e 1) else ms (e 1))), (e 1 + v' e 0, dash v' e)) - Bt s (((if j = 0 then M0 (e 1) else Ms (e 1)), (if j = 0 then m0 (e 1) else ms (e 1))), (e 1, run r j))) := by
  have M := sheet_fits g w hw univ
  have a := dens_big w (heap M0 m0 Ms ms) (s.story r).F (s.story r).l (g1 M (e := e) (mem_univ _)) (runs M (mem_univ _))
  have b := dens_big w (heap M0 m0 Ms ms) { (s.story r).F with v := Function.update (s.story r).F.v j v' } (s.story r).l (e := e) (g1 M (mem_univ _)) (runs M (mem_univ _))
  rw [a, b]
  have c : big { (s.story r).F with v := Function.update (s.story r).F.v j v' } (s.story r).l e = big (s.story r).F (s.story r).l e := rfl
  rw [c, sub_sub_sub_cancel_left, ← Finset.sum_sub_distrib, Finset.sum_eq_single j]
  · simp only [Function.update_self]
    rw [neg_sub, heap_f, heap_M, heap_m, run_dash]
    have t : ∀ z : Event, LCC19.Whole.there (s.story r).F z = ((fun a b => sg (s.n (z 1)) (s.X (z 1)) (s.Z (z 1)) a b), s.y (z 1), s.κ (z 1)) := fun _ => rfl
    have t' : ∀ z : Event, LCC19.Whole.there { (s.story r).F with v := Function.update (s.story r).F.v j v' } z = ((fun a b => sg (s.n (z 1)) (s.X (z 1)) (s.Z (z 1)) a b), s.y (z 1), s.κ (z 1)) := fun _ => rfl
    rw [t, t', Mat_Bt g, Mat_Bt g, run_high]; rfl
  · intro i _ hi; simp only [Function.update_of_ne hi]; exact sub_self _
  · intro q; exact absurd (Finset.mem_univ j) q
include h
/-- NO FORCE ON ANY KIND, so the action does not change to first order when its places are changed -/
theorem places_none (E : Eqs w s r tau M0 m0 Ms ms) {J : Set ℝ} (j : Fin 5) {V : Event → Space} (hV : LCC3.Bump J V) :
    HasDerivAt (fun t : ℝ => LCC12.change w (heap M0 m0 Ms ms) (s.story r).F (s.story r).l { (s.story r).F with v := Function.update (s.story r).F.v j fun e => (s.story r).F.v j e + t • V e } (s.story r).l) 0 0 := by
  have cV : Continuous V := hV.1.continuous
  have dV : ∀ e, DifferentiableAt ℝ V e := fun e => (hV.1.differentiable (by simp)) e
  have dv : ∀ e, DifferentiableAt ℝ ((s.story r).F.v j) e := fun e => by
    have : ContDiff ℝ 1 ((s.story r).F.v j) := ContDiff.smul (contDiff_apply ℝ ℝ 0) contDiff_const
    exact (this.differentiable (by simp)) e
  have cd : Continuous fun e => dash V e := by
    have : (fun e => dash V e) = fun e => fderiv ℝ V e (Pi.single 0 1) := funext fun e => dash_eq (dV e)
    rw [this]; exact (hV.1.continuous_fderiv (by simp)).clm_apply continuous_const
  have cM : Continuous fun x => if j = 0 then M0 x else Ms x := by split_ifs; exacts [h.cont.1, h.cont.2.2.1]
  have cm : Continuous fun x => if j = 0 then m0 x else ms x := by split_ifs; exacts [h.cont.2.1, h.cont.2.2.2]
  have p1 : Continuous fun e : Event => e 1 := continuous_apply 1
  have sl : ∀ x, s.X x * run r j 0 ^ 2 + s.Z x * run r j 1 ^ 2 + s.Z x * run r j 2 ^ 2 < s.n x ^ 2 := fun x => by
    rw [root_run]; split_ifs
    · exact pow_pos (g.pos x).1 2
    · exact g.slow _
  have v := vary (Φ := Bt s) (q := fun e : Event => (((if j = 0 then M0 (e 1) else Ms (e 1)), (if j = 0 then m0 (e 1) else ms (e 1))), (e 1, run r j))) (δ := fun e => ((0, 0), (V e 0, dash V e))) (C := tsupport V)
    (f := fun t e => -(LCC11.dens w (heap M0 m0 Ms ms) { (s.story r).F with v := Function.update (s.story r).F.v j fun e => (s.story r).F.v j e + t • V e } (s.story r).l e - LCC11.dens w (heap M0 m0 Ms ms) (s.story r).F (s.story r).l e)) hV.2.1
    (((cM.comp p1).prodMk (cm.comp p1)).prodMk (p1.prodMk continuous_const)).continuousOn
    (continuous_const.prodMk (((PiLp.continuous_apply 2 _ 0).comp cV).prodMk cd)).continuousOn
    (fun e _ => Bt_cd g (sl _)) (Eventually.of_forall fun t e => ⟨fun _ => ?_, fun he => ?_⟩)
  · have n : (fun t : ℝ => LCC12.change w (heap M0 m0 Ms ms) (s.story r).F (s.story r).l { (s.story r).F with v := Function.update (s.story r).F.v j fun e => (s.story r).F.v j e + t • V e } (s.story r).l) =
        fun t => -∫ e, -(LCC11.dens w (heap M0 m0 Ms ms) { (s.story r).F with v := Function.update (s.story r).F.v j fun e => (s.story r).F.v j e + t • V e } (s.story r).l e - LCC11.dens w (heap M0 m0 Ms ms) (s.story r).F (s.story r).l e) := by
      funext t; unfold LCC12.change; rw [integral_neg, neg_neg]
    rw [n]
    refine v.fun_neg.congr_deriv ?_
    rw [neg_eq_zero, setIntegral_eq_integral_of_forall_compl_eq_zero fun e he => ?_]
    · have b : ∀ i : Fin 3, Continuous fun x => -((if j = 0 then M0 x else Ms x) * s.Z x * run r j i / s.rj r j x) := fun i => by
        have := c_Z g; have := c_n g
        have cr : Continuous (s.rj r j) := by unfold Sheet.rj; split_ifs <;> fun_prop
        exact (((cM.mul (c_Z g)).mul continuous_const).div cr fun x => (rj_pos g j x).ne').neg
      have F : ∀ x, (if j = 0 then M0 x else Ms x) * (2 * s.n x * deriv s.n x - if j = 0 then 0 else deriv s.Z x * r ^ 2) / (2 * s.rj r j x) + (if j = 0 then m0 x else ms x) * deriv (fun x => s.n x * (s.y x + s.κ x)) x = 0 := fun x => by
        by_cases hj : j = 0
        · have r0 : s.rj r j x = s.n x := by unfold Sheet.rj; simp [hj, Real.sqrt_sq (g.pos x).1.le]
          have n0 := (g.pos x).1.ne'
          have := E.rest x
          rw [r0]; simp only [hj, ite_true, sub_zero]
          rw [← this]; field_simp
        · have r0 : s.rj r j x = s.sq r x := by unfold Sheet.rj Sheet.sq; simp [hj]
          rw [r0]; simp only [hj, ite_false]; exact E.stream x
      refine (((null_still hV (EuclideanSpace.proj (1 : Fin 3) : Space →L[ℝ] ℝ) (b 1) (c := 0) (by decide)).add (null_still hV (EuclideanSpace.proj (2 : Fin 3) : Space →L[ℝ] ℝ) (b 2) (c := 0) (by decide))).of fun e => ?_).2
      rw [Bt_slope g, F, mul_zero, zero_add, dash_eq (dV e)]; rfl
    · have z := near0 he
      have z1 : dash V e = 0 := by rw [dash_eq (dV e), z.fderiv_eq]; simp
      rw [z1, z.self_of_nhds]; exact map_zero _
  · rw [dens_place g hw, neg_neg]
    have e1 : dash (fun e => (s.story r).F.v j e + t • V e) e = run r j + t • dash V e := by rw [dash_add (dv e) (dV e), run_dash]
    rw [e1]
    have e2 : e 1 + ((s.story r).F.v j e + t • V e) 0 = e 1 + t * V e 0 := by
      show e 1 + (e 0 * run r j 0 + t * V e 0) = _; rw [run_flat]; ring
    rw [e2]
    congr 2
    refine Prod.ext (Prod.ext ?_ ?_) rfl
    · show _ = _ + t * 0; rw [mul_zero, add_zero]
    · show _ = _ + t * 0; rw [mul_zero, add_zero]
  · rw [dens_far w (heap M0 m0 Ms ms) (s.story r).F (s.story r).l j, sub_self, neg_zero]
    exact (near0 he).mono fun z hz => by simp only [hz, smul_zero, add_zero]
end
end LCC21
