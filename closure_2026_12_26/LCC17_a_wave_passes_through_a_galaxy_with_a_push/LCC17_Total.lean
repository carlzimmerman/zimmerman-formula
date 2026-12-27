import LCC17_Fall
import LCC17_Rota
/-! THE WAVE SOLVES THE ACTION'S EQUATIONS: against every change that keeps the names, the first change of the action sums to nothing. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC4 (HasD D_near D_comm)
open LCC9 (grad spread dir)
open LCC10 (hmul Shape)
/-- the pull at a distance, for both kinds -/
noncomputable def mm (g : Fin 2) (u : ℝ) : ℝ := ![0, mc u] g
lemma m_e (g : Fin 2) (e : Event) : (gk g).m (place e) = mm g (far2 e) := by fin_cases g <;> rfl
section
variable {X : Rip 2} (hX : Change Z0 univ X)
include hX
/-! ### what turns -/
/-- at one time and one distance: what the turning part is the slope of -/
noncomputable def psiT (X : Rip 2) (t u : ℝ) (e : Event) : ℝ :=
  (-(8 / kpi cc * psi u * sw (Tn 0 t * (Vv u 0 + u • Vv u 1)))) * X.d e + (8 / kpi cc * psi u * sw (Tn 0 t * (Vv u 0 + u • Vv u 1))) * X.a e + (pp u * sw (Tn 0 t * (Vv u 0 + u • Vv u 1))) * X.u e
    - ∑ g, ((Ma g u * sw (Tn 0 t * Xi g u)) * beat gs X e + (mm g u * (gk g).f * sw (Tn 0 t * Xi g u)) * X.u e)
lemma T4_e {t u : ℝ} {e : Event} (h : place e ∉ Z0) (ht : e 0 = t) (hu : far2 e = u) : T4 X e = ∑ l : Fin 3, zA l e * D l.succ (psiT X t u) e := by
  have sx := sm_all (e := e) home0 isOpen_univ hX.fair trivial h
  subst ht hu
  set A := sw (Tn 0 (e 0) * (Vv (far2 e) 0 + far2 e • Vv (far2 e) 1)) with hA
  have tA : ts e = A := by rw [hA, mul_add, map_add, mul_smul_comm, map_smul, smul_eq_mul]; rfl
  have f0 := (home0.f0 (place e)).ne'
  have cB : ContDiffAt ℝ ∞ (beat gs X) e := (sx.1.div (home0.f.1 e trivial h) f0).sub (((home0.n.1 e trivial h).mul sx.2.1).div ((home0.f.1 e trivial h).pow 2) (pow_ne_zero _ f0))
  have bD : ∀ l : Fin 3, D l.succ (beat gs X) e = dbt gs (place e) (jt X e) l := fun l => beat_read home0 isOpen_univ hX.fair trivial h l
  have d : ∀ l : Fin 3, D l.succ (psiT X (e 0) (far2 e)) e = (-(8 / kpi cc * psi (far2 e) * A)) * Jdd (jt X e) l + (8 / kpi cc * psi (far2 e) * A) * Jda (jt X e) l + (pp (far2 e) * A) * Jdu (jt X e) l
      - ∑ g, ((Ma g (far2 e) * lo 0 e (Xi g (far2 e))) * dbt gs (place e) (jt X e) l + (mm g (far2 e) * (gk g).f * lo 0 e (Xi g (far2 e))) * Jdu (jt X e) l) := fun l => by
    have a := HasD.of (c := l.succ) sx.1; have dd := HasD.of (c := l.succ) sx.2.1; have u' := HasD.of (c := l.succ) sx.2.2.2.2.2.1; have b := HasD.of (c := l.succ) cB
    have := (((dd.cmul (-(8 / kpi cc * psi (far2 e) * A))).add (a.cmul (8 / kpi cc * psi (far2 e) * A))).add (u'.cmul (pp (far2 e) * A))).sub
      (HasD.sum Finset.univ fun g : Fin 2 => (b.cmul (Ma g (far2 e) * lo 0 e (Xi g (far2 e)))).add (u'.cmul (mm g (far2 e) * (gk g).f * lo 0 e (Xi g (far2 e)))))
    refine this.v.trans ?_
    rw [← bD l]; rfl
  have so := s_out 0 e
  have sy : ∀ i l, (rip 0).s e i l = (rip 0).s e l i := fun i l => (rip_fair 0).sym e trivial i l
  have p1 : ∑ i, ∑ l, (8 / kpi cc * LCC14.sl gs.n (place e) i * (Js (jt (rip 0) e) i l * Jdd (jt X e) l) + 8 / kpi cc * LCC14.sl gs.f (place e) l * (Js (jt (rip 0) e) i l * Jda (jt X e) i)) = 8 / kpi cc * psi (far2 e) * A * ∑ l, zA l e * Jdd (jt X e) l - 8 / kpi cc * psi (far2 e) * A * ∑ i, zA i e * Jda (jt X e) i := by
    have q1 : ∑ i, ∑ l, 8 / kpi cc * LCC14.sl gs.n (place e) i * (Js (jt (rip 0) e) i l * Jdd (jt X e) l) = 8 / kpi cc * psi (far2 e) * A * ∑ l, zA l e * Jdd (jt X e) l := by
      rw [Finset.sum_comm, Finset.mul_sum]; refine Finset.sum_congr rfl fun l _ => ?_
      have := so l; rw [← hA] at this
      calc _ = 8 / kpi cc * psi (far2 e) * Jdd (jt X e) l * ∑ i, (rip 0).s e l i * place e i := by
            rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by rw [g_ns, sy l i]; change _ * ((rip 0).s e i l * _) = _; ring
        _ = _ := by rw [this]; ring
    have q2 : ∑ i, ∑ l, 8 / kpi cc * LCC14.sl gs.f (place e) l * (Js (jt (rip 0) e) i l * Jda (jt X e) i) = -(8 / kpi cc * psi (far2 e) * A * ∑ i, zA i e * Jda (jt X e) i) := by
      rw [Finset.mul_sum, ← Finset.sum_neg_distrib]; refine Finset.sum_congr rfl fun i _ => ?_
      have := so i; rw [← hA] at this
      calc _ = -(8 / kpi cc * psi (far2 e) * Jda (jt X e) i * ∑ l, (rip 0).s e i l * place e l) := by
            rw [Finset.mul_sum, ← Finset.sum_neg_distrib]; exact Finset.sum_congr rfl fun l _ => by rw [g_fs]; change _ * ((rip 0).s e i l * _) = _; ring
        _ = _ := by rw [this]; ring
    simp only [Finset.sum_add_distrib]; rw [q1, q2]; ring
  have p2 : ∑ i, Jp (jt (rip 0) e) i * Jdu (jt X e) i = pp (far2 e) * A * ∑ i, zA i e * Jdu (jt X e) i := by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by rw [p_v h, tA]; ring
  have p3 : ∀ (g : Fin 2) (F : Fin 3 → ℝ), ∑ i, Jx (jt (rip 0) e) g i * F i = lo 0 e (Xi g (far2 e)) * ∑ i, zA i e * F i := fun g F => by
    rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by
      have := x_v h g i; change (rip 0).x g e i * F i = _; rw [this]; ring
  unfold T4; rw [p1, p2]; simp only [p3, M_e, m_e, d]
  simp only [Fin.sum_univ_three, Fin.sum_univ_two]; ring
/-- WHAT TURNS COLLECTS NOTHING -/
theorem T4_none (t : ℝ) : ∫ x : Space, T4 X (pt t x) = 0 := by
  have o := isOpen_univ (X := ℝ)
  refine turn_none (t := t) ((T4_De hX).int Z0_cl o Z0_null le_rfl trivial) fun x hx => ⟨psiT X t (‖x‖ ^ 2), fun y hy => ?_, fun y hy => ?_⟩
  all_goals
    have hz : place (pt t y) ∉ Z0 := by rw [place_pt]; intro k; exact hx (by change ‖x‖ ^ 2 ∈ N0; rw [← hy]; exact k)
  · have sx := sm_all (e := pt t y) home0 isOpen_univ hX.fair trivial hz
    have f0 := (home0.f0 (place (pt t y))).ne'
    have cB : ContDiffAt ℝ ∞ (beat gs X) (pt t y) := (sx.1.div (home0.f.1 _ trivial hz) f0).sub (((home0.n.1 _ trivial hz).mul sx.2.1).div ((home0.f.1 _ trivial hz).pow 2) (pow_ne_zero _ f0))
    exact (((contDiffAt_const.mul sx.2.1).add (contDiffAt_const.mul sx.1)).add (contDiffAt_const.mul sx.2.2.2.2.2.1)).sub (ContDiffAt.sum fun g _ => (contDiffAt_const.mul cB).add (contDiffAt_const.mul sx.2.2.2.2.2.1))
  · exact T4_e hX hz (pt_time t y) (by unfold far2; rw [place_pt, hy])
/-! ### the total -/
lemma off_z (t : ℝ) : ∀ᵐ x : Space, place (pt t x) ∉ Z0 := by
  have : ∀ᵐ x : Space, x ∉ Z0 := by rw [ae_iff]; simpa using Z0_null
  exact this.mono fun x h => by rwa [place_pt]
lemma key' {e : Event} (h : place e ∉ Z0) : two cc gk gs (rip 0) X e = D 0 (V0 X) e + ∑ i : Fin 3, D i.succ (Vg X i) e + T4 X e := first_change h hX.fair (hX.across e trivial)
lemma two_De : De Z0 univ 4 (two cc gk gs (rip 0) X) := (env0.pol_De (fr 0) (fx hX)).congr fun e _ h => by
  unfold two; rw [sw_0 h, zero_mul, mul_zero, zero_div, sub_zero]
/-- over a slice only the arrow in time is left -/
theorem slice_sum (t : ℝ) : ∫ x : Space, two cc gk gs (rip 0) X (pt t x) = ∫ x : Space, W0 X (pt t x) := by
  have o := isOpen_univ (X := ℝ)
  have dW : ∀ e, place e ∉ Z0 → D 0 (V0 X) e = W0 X e := fun e h => (V0_t h hX.fair).v
  have dV : De Z0 univ 4 fun e => ∑ i : Fin 3, D i.succ (Vg X i) e := (((two_De hX).sub (W0_De hX)).sub (T4_De hX)).congr fun e _ h => by rw [key' hX h, dW e h]; ring
  have s := spread0 Z0_cl o Z0_null (Vg_kink hX) (Vg_De hX) dV (t := t) trivial
  have i1 := (W0_De hX).int Z0_cl o Z0_null le_rfl (t := t) trivial
  have i2 := dV.int Z0_cl o Z0_null le_rfl (t := t) trivial
  have i3 := (T4_De hX).int Z0_cl o Z0_null le_rfl (t := t) trivial
  calc _ = ∫ x : Space, (W0 X (pt t x) + ∑ i : Fin 3, D i.succ (Vg X i) (pt t x) + T4 X (pt t x)) := integral_congr_ae ((off_z hX t).mono fun x h => by change two cc gk gs (rip 0) X (pt t x) = _; rw [key' hX h, dW _ h])
    _ = _ := (integral_add (i1.add i2) i3).trans (by rw [T4_none hX t, add_zero]; exact (integral_add i1 i2).trans (by rw [s, add_zero]))
/-- THE FIRST CHANGE OF THE ACTION SUMS TO NOTHING -/
theorem first_none : ∫ e, two cc gk gs (rip 0) X e = 0 := by
  have o := isOpen_univ (X := ℝ)
  by_cases I : Integrable (two cc gk gs (rip 0) X)
  swap
  · exact integral_undef I
  have I' := int_cut.1 I
  rw [sum_cut]; change ∫ q : ℝ × Space, two cc gk gs (rip 0) X (pt q.1 q.2) ∂(volume.prod volume) = 0
  rw [integral_prod _ I', integral_congr_ae (.of_forall fun t => slice_sum hX t)]
  have d : ∀ t, HasDerivAt (fun t => ∫ x : Space, V0 X (pt t x)) (∫ x : Space, W0 X (pt t x)) t := fun t =>
    (V0_De hX).ddt (W0_De hX) le_rfl Z0_cl o Z0_null (fun x hx t _ => by
      have h : place (pt t x) ∉ Z0 := by rwa [place_pt]
      have a := V0_t h hX.fair
      exact (along x a.d).congr_deriv a.v) trivial
  obtain ⟨T, cT, -, z⟩ := hX.ends
  have zV : ∀ t ∉ T, ∀ x, V0 X (pt t x) = 0 := fun t ht x => by
    obtain ⟨_, _, s, _, _, _, _, x'⟩ := z (pt t x) (by rwa [pt_time])
    simp [V0, s, x']
  have zW : ∀ t ∉ T, ∫ x : Space, W0 X (pt t x) = 0 := fun t ht => by
    have k : (fun t => ∫ x : Space, V0 X (pt t x)) =ᶠ[𝓝 t] fun _ => 0 := by
      filter_upwards [cT.isClosed.isOpen_compl.mem_nhds ht] with s hs; simp only [zV s hs, integral_zero]
    exact ((d t).congr_of_eventuallyEq k.symm).unique (hasDerivAt_const t 0)
  have cV : Continuous fun t => ∫ x : Space, V0 X (pt t x) := continuousOn_univ.1 ((V0_De hX).cont Z0_cl o Z0_null le_rfl)
  have cW : Continuous fun t => ∫ x : Space, W0 X (pt t x) := continuousOn_univ.1 ((W0_De hX).cont Z0_cl o Z0_null le_rfl)
  exact integral_eq_zero_of_hasDerivAt_of_integrable d (cW.integrable_of_hasCompactSupport (.intro cT zW)) (cV.integrable_of_hasCompactSupport (.intro cT fun t ht => by simp only [zV t ht, integral_zero]))
/-- where the change has ended there is nothing to sum -/
lemma two_off {T : Set ℝ} (cT : IsClosed T) (z : ∀ e : Event, e 0 ∉ T → X.a e = 0 ∧ X.d e = 0 ∧ X.s e = 0 ∧ X.b e = 0 ∧ X.l e = 0 ∧ X.u e = 0 ∧ X.p e = 0 ∧ ∀ j, X.x j e = 0) {e : Event} (h : place e ∉ Z0) (he : e 0 ∉ T) : two cc gk gs (rip 0) X e = 0 := by
  have n : ∀ᶠ z : Event in 𝓝 e, z 0 ∉ T := (continuous_apply (0 : Fin 4)).continuousAt.eventually (cT.isOpen_compl.mem_nhds he)
  have dz : ∀ (F : Event → ℝ) (m : Fin 4), (∀ z : Event, z 0 ∉ T → F z = 0) → D m F e = 0 := fun F m k => (D_near (n.mono fun z hz => k z hz) m).trans (D00 _)
  have j : jt X e = 0 := by
    obtain ⟨a, d, s, b, _, _, p, x⟩ := z e he
    refine Prod.ext (Prod.ext a (Prod.ext d (Prod.ext s (Prod.ext b (Prod.ext p (funext x)))))) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) ?_))
    · exact funext fun i => dz _ _ fun z' h' => (z z' h').1
    · exact funext fun i => dz _ _ fun z' h' => (z z' h').2.1
    · exact funext fun i => dz _ _ fun z' h' => (z z' h').2.2.2.2.2.1
    · exact funext fun i => funext fun l => dz _ _ fun z' h' => by rw [(z z' h').2.2.1]; rfl
    · exact funext fun m => funext fun i => funext fun l => dz _ _ fun z' h' => by rw [(z z' h').2.2.1]; rfl
    · exact funext fun i => funext fun l => dz _ _ fun z' h' => by rw [(z z' h').2.2.2.1]; rfl
    · refine funext fun g => ?_; ext i; exact dz _ _ fun z' h' => by rw [(z z' h').2.2.2.2.2.2.2 g]; rfl
  have t := two_diff home0 h
  have q := QQ_quad cc gk gs t.1 t.2
  obtain ⟨B, -, k⟩ := q
  have k' : ∀ v : Jt 2, QQ cc gk gs (place e) v = B v v := k
  unfold two; rw [sw_0 h, zero_mul, mul_zero, zero_div, sub_zero, j]
  unfold pol; rw [add_zero, k' 0, map_zero, sub_self, sub_zero]
/-- THE SUM IS A TRUE ONE: what is summed over all places and times can be summed, so that it comes to nothing is no matter of how Lean reads sums that do not settle -/
theorem summable : Integrable fun e => deriv (fun t : ℝ => LCC16.act cc gk gs (plus (rip 0) X t) e) 0 := by
  have o := isOpen_univ (X := ℝ)
  obtain ⟨T, cT, -, z⟩ := hX.ends
  obtain ⟨φ, one, -, sφ, -⟩ := exists_continuous_one_zero_of_isCompact cT isClosed_empty (disjoint_empty T)
  have I := ((two_De hX).fub Z0_cl o Z0_null le_rfl φ.continuous sφ (subset_univ _) ordConnected_univ).1
  refine I.congr ((null home0).mono fun e hz => ?_)
  refine Eq.trans ?_ (turn home0 o (rip_fair 0) hX hz).symm
  change φ (e 0) * _ = _
  by_cases he : e 0 ∈ T
  · rw [one he]; exact one_mul _
  · rw [two_off hX cT.isClosed z hz he, mul_zero]
/-- THE WAVE SOLVES THE ACTION'S EQUATIONS, against every change that keeps the names -/
theorem allowed : ∫ e, deriv (fun t : ℝ => LCC16.act cc gk gs (plus (rip 0) X t) e) 0 = 0 :=
  (integral_congr_ae ((null home0).mono fun e hz => turn home0 isOpen_univ (rip_fair 0) hX hz)).trans (first_none hX)
end
end LCC17
