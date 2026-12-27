import LCC15_Drift
import LCC19_Statement
import LCC19_p15Drift6
/-! For the wider class of motions: what LCC15_Drift proves of a motion, changed in 10 places where the wider class asks for it. WHAT THE TIME-SPACE PARTS OF THE METRIC SAY (the momentum condition), on every slice of every motion. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19.Drift
open LCC15
open LCC15.Drift hiding Aa_ca Bb_ca Ns_D Ns_c1 Ns_pos Ns_sq al_ca at_sp be_ca bit_drift ca_ca cb_ca cc_ca dam_ca dat_ca dens_cross felt_cross fo_D fo_c2 gg_eq glue_al glue_be glue_ca glue_cb glue_cc glue_fo glue_tt h_xi in_pos lie_sym mix_cross sD_sym start_is start_lin tt_ca uu_c1 uu_nn weak_cross xi_D xi_c1 zero_cross
open LCC3
open LCC1 hiding start
open LCC2 hiding u1
open LCC13 hiding cross
open LCC4 (HasD D_near)
open LCC9 (spread Glued cube)
open LCC10 hiding Same Bump cross lin start xi
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k} {t : ℝ}
section one
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S)
include oJ hA hK M
/-- the first change, as a sum over all of space-time -/
lemma weak_cross {η : Event → Tri} (hη : LCC3.Bump J η) :
    (∫ e, (lin (ca w S e) (η e) + ∑ i, lin (cb w S i e) (fderiv ℝ η e (Pi.single i 1)))) - ∑ j, ∫ e, lin (cc K S j e) (η (spot (S.F.v j) e)) = 0 := by
  obtain ⟨C, cC, CJ, C0⟩ := felt_cross hA M hη
  have η1 : ∀ e, ContDiffAt ℝ 1 η e := fun e => hη.1.contDiffAt.of_le (by simp)
  have z := zero_cross oJ hA hK M hη cC CJ C0
  have on : ∀ e ∈ C, lin (ca w S e) (η e) + ∑ i, lin (cb w S i e) (fderiv ℝ η e (Pi.single i 1)) = start w S (xi S η) e := fun e he => by
    simp only [lin_eq]; exact start_lin M (CJ e he) (η1 e)
  have onj : ∀ j e, lin (cc K S j e) (η (spot (S.F.v j) e)) = -feels K S (xi S η) j e := fun j e => by rw [lin_eq]; exact feels_lin η j e
  have a0 : ∀ e, e ∉ C → lin (ca w S e) (η e) + ∑ i, lin (cb w S i e) (fderiv ℝ η e (Pi.single i 1)) = 0 := fun e he => by
    have q := (C0 e he).1
    have d : fderiv ℝ η e = 0 := by rw [q.fderiv_eq]; simp
    rw [q.self_of_nhds, d]
    show lin _ 0 + ∑ i, lin _ 0 = 0
    simp
  have c0 : ∀ j e, e ∉ C → lin (cc K S j e) (η (spot (S.F.v j) e)) = 0 := fun j e he => by rw [(C0 e he).2 j, map_zero]
  have I1 : IntegrableOn (fun e => lin (ca w S e) (η e) + ∑ i, lin (cb w S i e) (fderiv ℝ η e (Pi.single i 1))) C := by
    refine ContinuousOn.integrableOn_compact cC fun e he => ContinuousAt.continuousWithinAt ?_
    have dη : Continuous (fderiv ℝ η) := hη.1.continuous_fderiv (by simp)
    exact ContinuousAt.add ((lin_ca (ca_ca M (CJ e he) oJ hA hK)).clm_apply hη.1.continuous.continuousAt)
      (tendsto_finsetSum _ fun i _ => (lin_ca (cb_ca M (CJ e he) oJ hA hK i)).clm_apply (dη.clm_apply continuous_const).continuousAt)
  have I2 : ∀ j, IntegrableOn (fun e => lin (cc K S j e) (η (spot (S.F.v j) e))) C := fun j => by
    refine ContinuousOn.integrableOn_compact cC fun e he => ContinuousAt.continuousWithinAt ?_
    exact (lin_ca (cc_ca hK M (CJ e he) j)).clm_apply (hη.1.continuous.continuousAt.comp (f := spot (S.F.v j)) (M.spot_ca (CJ e he) j))
  rw [← setIntegral_eq_integral_of_forall_compl_eq_zero (s := C) a0]
  simp only [fun j => (setIntegral_eq_integral_of_forall_compl_eq_zero (μ := (MeasureTheory.MeasureSpace.volume : Measure Event)) (s := C) (c0 j)).symm]
  rw [← integral_finsetSum _ fun j _ => I2 j, ← integral_sub I1 (integrable_finsetSum _ fun j _ => I2 j), ← z]
  refine setIntegral_congr_fun cC.measurableSet fun e he => ?_
  show _ - ∑ j, lin (cc K S j e) (η (spot (S.F.v j) e)) = _
  simp only [onj, Finset.sum_neg_distrib, sub_neg_eq_add]
  exact congrArg (· + _) (on e he)
end one
end LCC19.Drift
namespace LCC19
open LCC15
open LCC3
open LCC1 hiding start
open LCC2 hiding u1
open LCC13 hiding cross
open LCC15.Drift hiding Aa_ca Bb_ca Ns_D Ns_c1 Ns_pos Ns_sq al_ca at_sp be_ca bit_drift ca_ca cb_ca cc_ca dam_ca dat_ca dens_cross felt_cross fo_D fo_c2 gg_eq glue_al glue_be glue_ca glue_cb glue_cc glue_fo glue_tt h_xi in_pos lie_sym mix_cross sD_sym start_is start_lin tt_ca uu_c1 uu_nn weak_cross xi_D xi_c1 zero_cross
open LCC19.Drift
open LCC9 (Glued cube)
/-- WHAT THE TIME-SPACE PARTS OF THE METRIC SAY (the momentum condition), on every slice of every motion: k^ij - k h^ij, met with the change of the shape that a small shift ξ of the places makes, is 16 pi G times what matter's momentum meets of ξ -/
theorem drift_eq {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k} (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (ht : t ∈ J)
    {ξ : Fin 3 → Event → ℝ} (hξ : ∀ i, Test A t (ξ i)) :
    Sum A t (fun e => S.root e * ∑ i, ∑ j, ((∑ l, S.mb e i l * S.q e l j) - S.grow e * S.q e i j) *
        ∑ l, (ξ l e * D l.succ (fun z => S.h z i j) e + S.h e l j * D i.succ (ξ l) e + S.h e i l * D j.succ (ξ l) e))
      = 16 * Real.pi * w.c.G * ∑ j, Sum A t fun e => (K j).M (place e) * ∑ i, S.mom j e i * ξ i (spot (S.F.v j) e) := by
  have J' : ∀ {z : Event}, z 0 = t → z 0 ∈ J := fun h => by rwa [h]
  -- the same shift at all times, and its covector
  set φ : Fin 3 → Event → ℝ := fun l => still t (ξ l) with hφ
  have φ1 : ∀ l e, ContDiffAt ℝ 1 (φ l) e := fun l e => still_c1 (hξ l) e
  have gφ : ∀ l, Glued A (φ l) := fun l => still_glue (hξ l).glue
  set f : Event → Tri := fun e i => ∑ l, S.h e i l * φ l e with hf
  have f1 : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 f e := fun e he => contDiffAt_pi.2 fun i => ContDiffAt.sum fun l _ => ((M.h2 he i l).of_le (by norm_num)).mul (φ1 l e)
  have gf : Glued A f := fun e m => by simp only [hf, fun l => gφ l e m]; rw [glue_h M e m]
  have xf : ∀ i e, e 0 ∈ J → xi S f i e = φ i e := fun i e he => (LCC10.qi_inv (M.det he)).lift (M.symm he) (q_sym M he) (fun l => φ l e) i
  have st : ∀ e, e 0 ∈ J → start w S (xi S f) e = start w S φ e := fun e he => by
    rw [start_eq, start_eq]
    have d : ∀ c l, D c (xi S f l) e = D c (φ l) e := fun c l => close oJ (xf l) he c
    simp only [d, xf _ e he]
  have sl := slices oJ hA (E := Tri) (a := fun e => lin (ca w S e)) (b := fun i e => lin (cb w S i e)) (c := fun j e => lin (cc K S j e)) (v := S.F.v) (fun e he => lin_ca (ca_ca M he oJ hA hK)) (fun i e he => lin_ca (cb_ca M he oJ hA hK i))
    (fun j e he => lin_ca (cc_ca hK M he j)) (fun j e he => M.vc he j) ((glue_ca M).map lin) (fun i => (glue_cb M i).map lin) (fun j => (glue_cc hK M j).map lin) (fun j => M.glue_v j) (fun η hη => weak_cross oJ hA hK M hη) f1 gf ht
  -- the part that changes in time; summed by parts first, so that no slope of a slope of the clock's rate is asked for
  have fo1 : ∀ {e : Event}, e 0 ∈ J → ContDiffAt ℝ 1 (fo S) e := fun he => fo_c1 M he
  have cd : ∀ c l e, ContinuousAt (D c (φ l)) e := fun c l e => D_ca (φ1 l e) c
  have sh : ∀ (l : Fin 3) c (e : Event), D c (φ l) (Fin.cons t fun i => e i.succ) = D c (φ l) e := fun l c e => by
    have p : (Fin.cons t fun i => e i.succ : Event) = e + Pi.single 0 (t - e 0) := by
      funext i; refine Fin.cases ?_ (fun i => ?_) i <;> simp
    have q : (fun z => φ l (z + Pi.single 0 (t - e 0))) = φ l := funext fun z => by
      simp only [hφ, LCC13.still]; congr 1; funext i; refine Fin.cases rfl (fun i => ?_) i; simp
    have d := congrArg (fun L : Event →L[ℝ] ℝ => L (Pi.single c 1)) (fderiv_comp_add_right (𝕜 := ℝ) (f := φ l) (x := e) (Pi.single 0 (t - e 0)))
    rw [q] at d; rw [p]; exact d.symm
  set m : Space → ℝ := fun y => dv φ (Fin.cons t fun i => y i) with hm
  have mp : ∀ e, m (place e) = dv φ e := fun e => by simp only [hm, dv]; exact Finset.sum_congr rfl fun l _ => sh l l.succ e
  have cdv : Continuous (dv φ) := continuous_iff_continuousAt.2 fun e => tendsto_finsetSum _ fun l _ => cd l.succ l e
  have cm : Continuous m := cdv.comp (continuous_pi fun i => Fin.cases continuous_const (fun i => PiLp.continuous_apply 2 _ i) i)
  have gm : Glued A fun e => m (place e) := fun e i => by simp only [mp]; unfold dv; exact Finset.sum_congr rfl fun l _ => (gφ l).D l.succ e i
  have dR := (Sum_ddt' oJ hA ht cm gm (f := fo S) (fun e he => fo1 he) (glue_fo M)).const_mul (-(kap0 w))
  have parts : ∀ s ∈ J, (Sum A s fun e => ∑ l : Fin 3, D l.succ (fo S) e * φ l e) = -Sum A s fun e => m (place e) * fo S e := fun s hs => by
    have Js : ∀ {z : Event}, z 0 = s → z 0 ∈ J := fun h => by rwa [h]
    have div := Sum_div (A := A) (t := s) hA (F := fun l e => fo S e * φ l e) (fun l e he => (fo1 (Js he)).mul (φ1 l e)) fun l e i => by simp only [glue_fo M e i, gφ l e i]
    have dv1 : ∀ e, e 0 = s → ∑ l : Fin 3, D l.succ (fun e => fo S e * φ l e) e = (∑ l : Fin 3, D l.succ (fo S) e * φ l e) + m (place e) * fo S e := fun e he => by
      have h := fun l : Fin 3 => (LCC10.hmul (LCC10.hof (c := l.succ) ((fo1 (Js he)).differentiableAt (by simp))) (LCC10.hof (c := l.succ) ((φ1 l e).differentiableAt (by simp)))).v
      simp only [h, mp]; unfold dv; simp only [Fin.sum_univ_three]; ring
    have k1 : Cs s fun e => ∑ l : Fin 3, D l.succ (fo S) e * φ l e := fun e he => tendsto_finsetSum _ fun l _ => (D_ca (fo1 (Js he)) l.succ).mul (φ1 l e).continuousAt
    have k2 : Cs s fun e => m (place e) * fo S e := fun e he => (cm.comp place_cont).continuousAt.mul (fo1 (Js he)).continuousAt
    rw [Sum_congr dv1, Sum_add k1 k2] at div; linarith
  have same : ∀ s ∈ J, (∫ x in cube A, lin (cb w S 0 (Fin.cons s x)) (f (Fin.cons s x))) = -(kap0 w) * Sum A s fun e => m (place e) * fo S e := fun s hs => by
    rw [show (∫ x in cube A, lin (cb w S 0 (Fin.cons s x)) (f (Fin.cons s x))) = Sum A s fun e => kap0 w * ∑ l : Fin 3, D l.succ (fo S) e * φ l e from Sum_congr (f := fun e => lin (cb w S 0 e) (f e)) fun e he => by
      have he' : e 0 ∈ J := by rwa [he]
      have : ∑ l, cb w S 0 e l * f e l = ∑ i, be w S e 0 i * xi S f i e := by unfold cb xi; simp only [Fin.sum_univ_three]; ring
      rw [lin_eq, this]; simp only [xf _ e he', be, Fin.cons_zero, Finset.mul_sum, mul_assoc], Sum_mul, parts s hs]
    ring
  have eq1 := dR.unique (sl.congr_of_eventuallyEq (by filter_upwards [oJ.mem_nhds ht] with s hs using (same s hs).symm))
  -- its rate
  have son : ∀ l e, e 0 = t → φ l e = ξ l e := fun l e he => still_on he
  have sd : ∀ (i l : Fin 3) e, e 0 = t → D i.succ (φ l) e = D i.succ (ξ l) e := fun i l e he => still_D (hξ l) he i
  have rate : (Sum A t fun e => m (place e) * D 0 (fo S) e) = Sum A t fun e => D 0 (fo S) e * dv φ e := Sum_congr fun e _ => by rw [mp]; ring
  have k2 : Cs t fun e => D 0 (fo S) e * dv φ e := fun e he => (D_ca (fo1 (J' he)) 0).mul (tendsto_finsetSum _ fun l _ => cd l.succ l e)
  -- the rest
  set L : Event → ℝ := fun e => S.root e * ∑ i, ∑ j, tt S e i j * lie S φ e i j with hL
  have k3 : Cs t L := fun e he => (root_c2 M (J' he)).continuousAt.mul (tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => (tt_ca M (J' he) oJ hA hK i j).mul (tendsto_finsetSum _ fun l _ =>
    (((φ1 l e).continuousAt.mul (sD_c1 M (J' he) l.succ i j).continuousAt).add ((M.h2 (J' he) l j).continuousAt.mul (cd i.succ l e))).add ((M.h2 (J' he) i l).continuousAt.mul (cd j.succ l e))))
  have rest : (∫ x in cube A, (lin (ca w S (Fin.cons t x)) (f (Fin.cons t x)) + ∑ i, lin (cb w S i (Fin.cons t x)) (fderiv ℝ f (Fin.cons t x) (Pi.single i 1)))) = -(kap0 w * (Sum A t L + Sum A t fun e => D 0 (fo S) e * dv φ e)) := by
    rw [← Sum_add k3 k2, ← Sum_mul, ← Sum_neg]
    refine Sum_congr (f := fun e => lin (ca w S e) (f e) + ∑ i, lin (cb w S i e) (fderiv ℝ f e (Pi.single i 1))) fun e he => ?_
    simp only [lin_eq]; rw [start_lin M (J' he) (f1 e (J' he)), st e (J' he)]
    unfold Drift.start; simp only [show ∀ l, D 0 (φ l) e = 0 from fun l => still_rate (hξ l) e, mul_zero, Finset.sum_const_zero]; ring
  have bits : ∀ j, (∫ x in cube A, lin (cc K S j (Fin.cons t x)) (f (spot (S.F.v j) (Fin.cons t x)))) = -Sum A t fun e => (K j).M (place e) * ∑ i, S.mom j e i * ξ i (spot (S.F.v j) e) := fun j => by
    rw [← Sum_neg]; refine Sum_congr (f := fun e => lin (cc K S j e) (f (spot (S.F.v j) e))) fun e he => ?_
    have he' : spot (S.F.v j) e 0 = t := he
    rw [lin_eq, feels_lin]; unfold feels; simp only [xf _ _ (J' he'), son _ _ he']
  rw [rest, rate] at eq1; simp only [bits, Finset.sum_neg_distrib, sub_neg_eq_add] at eq1
  have goal : (Sum A t fun e => S.root e * ∑ i, ∑ j, ((∑ l, S.mb e i l * S.q e l j) - S.grow e * S.q e i j) *
      ∑ l, (ξ l e * D l.succ (fun z => S.h z i j) e + S.h e l j * D i.succ (ξ l) e + S.h e i l * D j.succ (ξ l) e)) = Sum A t L := Sum_congr fun e he => by
    simp only [hL, lie, sd _ _ e he, son _ e he]; rfl
  rw [goal]
  have g0 : 16 * Real.pi * w.c.G ≠ 0 := by have := w.c.hG; have := Real.pi_pos; positivity
  have kk : 16 * Real.pi * w.c.G * kap0 w = 1 := mul_inv_cancel₀ g0
  linear_combination (16 * Real.pi * w.c.G) * eq1 - Sum A t L * kk
end LCC19
