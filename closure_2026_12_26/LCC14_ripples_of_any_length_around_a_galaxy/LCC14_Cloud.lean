import LCC14_Wave
/-! S7: a thin cloud at rest, and matter that turns in it and drags the drift along. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb D_comm)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix hmul)
set_option linter.unusedSectionVars false
variable {k : ℕ} {e : Event} {F F' φ : Event → ℝ}

/-- numbers for the action -/
noncomputable def exw : Law := ⟨⟨1, 1, 1 / 2, 1 / 2, one_pos, one_pos, by norm_num, by norm_num⟩, fun _ => 1 / 2, fun _ => by norm_num, 1, 0⟩
/-- the cloud: even within the distance 1, nothing beyond 2, smooth between -/
noncomputable def ball1 : ContDiffBump (0 : Space) := ⟨1, 2, one_pos, by norm_num⟩
noncomputable def cloud : Fin 1 → Kind := fun _ => ⟨fun x => 1 / 10 ^ 5 * ball1 x, fun _ => 0, 0⟩
lemma cloud_cd (j : Fin 1) : ContDiff ℝ ∞ (cloud j).M := contDiff_const.mul ball1.contDiff
lemma cloud_far (x : Space) (h : 2 ≤ ‖x‖) : (cloud 0).M x = 0 := by change 1 / 10 ^ 5 * ball1 x = 0; rw [ball1.zero_of_le_dist (by rw [dist_zero_right]; exact h), mul_zero]
lemma cloud_in (x : Space) (h : ‖x‖ ≤ 1) : (cloud 0).M x = 1 / 10 ^ 5 := by change 1 / 10 ^ 5 * ball1 x = _; rw [ball1.one_of_mem_closedBall (by rw [Metric.mem_closedBall, dist_zero_right]; exact h), mul_one]
lemma exw_D : (exw.par 0).D0 < 1 := by change (1 : ℝ) / 2 < 1; norm_num
lemma cloud_home : Home (exw.par 0) cloud (empty 0) ∅ := home_empty exw_D cloud_cd (fun _ => contDiff_const) (R := 2) fun j x h => ⟨by rw [Subsingleton.elim j 0]; exact cloud_far x h, rfl⟩
noncomputable def hw (x : Space) : ℝ := (√(1 ^ 2 + ‖x - 0‖ ^ 2))⁻¹
theorem cloud_weak : Weak (exw.par 0) cloud (empty 0) ∅ hw (1 / 1000) 1 := by
  have W : Holds hw := s2a 0 one_pos
  have w0 := W.2.1
  have g0 : ∀ x, ‖gradient (empty 0).n x‖ = 0 ∧ ‖gradient (empty 0).f x‖ = 0 := fun x => ⟨by rw [(e_grad x).2, norm_zero], by rw [(e_grad x).1, norm_zero]⟩
  have M0 : ∀ x, 0 ≤ (cloud 0).M x := fun x => mul_nonneg (by norm_num) ball1.nonneg
  have M1 : ∀ x, (cloud 0).M x ≤ 1 / 10 ^ 5 := fun x => mul_le_of_le_one_right (by norm_num) ball1.le_one
  have p1 := Real.pi_lt_d2; have p0 := Real.pi_pos
  have G1 : (exw.par 0).G = 1 := rfl
  refine { home := cloud_home, weight := W, ep0 := by norm_num, ep1 := le_rfl, ep2 := by change (1000 : ℝ) * (1 / 1000) ^ 2 ≤ 1 / 2; norm_num, eps1 := by change (1 : ℝ) / 2 ≤ 1; norm_num, la0 := zero_le_one, n := fun x => ⟨by change |(1 : ℝ) - 1| ≤ _; norm_num, ?_⟩, f := fun x => ⟨by change |(1 : ℝ) - 1| ≤ _; norm_num, ?_⟩, P := fun x => ⟨?_, ?_⟩, M := fun j x => by rw [Subsingleton.elim j 0]; exact M0 x, M1 := fun x => ⟨?_, ?_⟩, m := ⟨0, fun j x => by change |(0 : ℝ) * 0| ≤ _; simp⟩, tide := fun j x v _ => ?_, far := ⟨0, fun x => ?_⟩ }
  · rw [(g0 x).1]; have := w0 x; positivity
  · rw [(g0 x).2]; have := w0 x; positivity
  · change 4 * Real.pi * (exw.par 0).G * ‖(0 : Space)‖ ≤ _; rw [norm_zero, mul_zero]; have := w0 x; positivity
  · rw [e_load, Par.slope_zero]; have := w0 x; positivity
  · rw [Fin.sum_univ_one, G1, mul_one]
    by_cases h : 2 ≤ ‖x‖
    · rw [cloud_far x h, mul_zero]; positivity
    · push_neg at h
      have q : hw x ^ 2 = (1 + ‖x‖ ^ 2)⁻¹ := by unfold hw; rw [sub_zero, one_pow, inv_pow, Real.sq_sqrt (by positivity)]
      have r : (1 / 5 : ℝ) ≤ (1 + ‖x‖ ^ 2)⁻¹ := by rw [one_div]; exact inv_anti₀ (by positivity) (by nlinarith [norm_nonneg x])
      rw [q]; have a := M1 x; have b := M0 x
      have : 4 * Real.pi * (cloud 0).M x ≤ 4 * 3.15 * (1 / 10 ^ 5) := by gcongr
      norm_num at this ⊢; linarith
  · rw [Fin.sum_univ_one, G1, mul_one]; have a := M1 x; have b := M0 x
    have : 4 * Real.pi * (cloud 0).M x ≤ 4 * 3.15 * (1 / 10 ^ 5) := by gcongr
    norm_num at this ⊢; linarith
  · have t : twice (fun x => (empty 0).n x / (empty 0).f x) x v = 0 := by unfold twice empty; simp
    have z : (cloud j).m x * (cloud j).f = 0 := by change (0 : ℝ) * 0 = 0; simp
    rw [t, z, mul_zero, zero_mul, add_zero, abs_zero]
    have := M0 x; rw [Subsingleton.elim j 0]; positivity
  · rw [(g0 x).1, (g0 x).2]; change (0 : ℝ) ≤ _ ∧ (0 : ℝ) ≤ _ ∧ ‖(0 : Space)‖ ≤ _; simp

/-! ### functions of place that are nothing beyond the distance 1/2 -/
structure Lu (F : Event → ℝ) : Prop where
  cd : ContDiff ℝ ∞ F
  off : ∀ e, 1 / 2 < ‖place e‖ → F e = 0
  st : D 0 F = fun _ => 0
namespace Lu
lemma D (h : Lu F) (c : Fin 4) : Lu (D c F) where
  cd := D_cd h.cd c
  off e he := by
    have o : ∀ᶠ z in 𝓝 e, F z = 0 := by filter_upwards [(isOpen_lt continuous_const (place_cd.continuous.norm)).mem_nhds he] with z hz; exact h.off z hz
    rw [D_near (F := fun _ => 0) o c, D00]
  st := by rw [swp h.cd, h.st, D_0]
lemma zero : Lu fun _ => (0 : ℝ) := ⟨contDiff_const, fun _ _ => rfl, D_0 0⟩
lemma add (h : Lu F) (h' : Lu F') : Lu fun e => F e + F' e where
  cd := h.cd.add h'.cd
  off e he := by rw [h.off e he, h'.off e he, add_zero]
  st := by rw [D_add h.cd h'.cd, h.st, h'.st]; funext e; ring
lemma cmul (q : ℝ) (h : Lu F) : Lu fun e => q * F e where
  cd := contDiff_const.mul h.cd
  off e he := by rw [h.off e he, mul_zero]
  st := by rw [D_mul q h.cd, h.st]; funext e; ring
lemma U (h : Lu F) (i : Fin 3) : Lu (U i F) := by fin_cases i; exacts [h.D 2, (h.D 1).cmul _, zero]
lemma lap (h : Lu F) : Lu (lap F) := by
  have := (((h.D 1).D 1).add ((h.D 2).D 2)).add ((h.D 3).D 3)
  have q : LCC9.lap F = fun e => LCC2.D 1 (LCC2.D 1 F) e + LCC2.D 2 (LCC2.D 2 F) e + LCC2.D 3 (LCC2.D 3 F) e := funext fun e => by unfold LCC9.lap; rw [Fin.sum_univ_three]; rfl
  rw [q]; exact this
lemma both (h : Lu F) : Fades univ F ∧ Drops univ F := by
  have key : ∀ {F : Event → ℝ}, Lu F → ∀ t t' : ℝ, ∃ B, 0 ≤ B ∧ ∀ e, e 0 ∈ Icc t t' → |F e| ≤ B / (1 + ‖place e‖) ^ 2 := fun {F} h t t' => by
    have cK : IsCompact ((fun q : ℝ × Space => pt q.1 q.2) '' (Icc t t' ×ˢ Metric.closedBall (0 : Space) 1)) := (isCompact_Icc.prod (isCompact_closedBall _ _)).image pt_cd.continuous
    obtain ⟨B, b⟩ := cK.exists_bound_of_continuousOn h.cd.continuous.continuousOn
    refine ⟨4 * |B|, by positivity, fun e he => ?_⟩
    have r := one_far (place e)
    by_cases q : ‖place e‖ ≤ 1
    · have a := b e ⟨(e 0, place e), ⟨he, by simpa using q⟩, pt_place e⟩
      rw [le_div_iff₀ (by positivity)]
      have p : (1 + ‖place e‖) ^ 2 ≤ 4 := by nlinarith [norm_nonneg (place e)]
      calc |F e| * (1 + ‖place e‖) ^ 2 ≤ |B| * 4 := mul_le_mul (a.trans (le_abs_self B)) p (by positivity) (abs_nonneg _)
        _ = _ := by ring
    · rw [h.off e (by linarith [not_le.1 q]), abs_zero]; positivity
  refine ⟨fun t t' _ => ?_, fun t t' _ => ?_⟩
  · obtain ⟨B, B0, b⟩ := key h t t'
    choose C C0 c using fun i : Fin 3 => key (h.D i.succ) t t'
    have S0 : 0 ≤ ∑ i, C i := Finset.sum_nonneg fun i _ => C0 i
    refine ⟨B + ∑ i, C i, fun e he => ?_⟩
    have r := one_far (place e); have r1 : 1 ≤ 1 + ‖place e‖ := by linarith [norm_nonneg (place e)]
    constructor
    · refine (b e he).trans ?_
      rw [div_le_div_iff₀ (by positivity) r]
      nlinarith [mul_nonneg S0 (by positivity : 0 ≤ (1 + ‖place e‖) ^ 2), mul_le_mul_of_nonneg_left r1 (mul_nonneg B0 r.le)]
    · refine (grad_le_sum F e).trans ((Finset.sum_le_sum fun i _ => c i e he).trans ?_)
      rw [← Finset.sum_div]; exact div_le_div_of_nonneg_right (by linarith) (by positivity)
  · obtain ⟨B, _, b⟩ := key h t t'; exact ⟨B, b⟩
end Lu
lemma U_div (h : ContDiff ℝ ∞ F) (e : Event) : ∑ i : Fin 3, D i.succ (U i F) e = 0 := by
  rw [Fin.sum_univ_three]; change D 1 (D 2 F) e + D 2 (fun e => -1 * D 1 F e) e + D 3 (fun _ => (0 : ℝ)) e = 0
  rw [D_mul _ (D_cd h 1), D00, swp h 1 2]; ring
lemma U_mul (q : ℝ) (h : ContDiff ℝ ∞ F) (i : Fin 3) : U i (fun e => q * F e) = fun e => q * U i F e := by
  fin_cases i
  · exact D_mul q h 2
  · change (fun e => -1 * D 1 (fun e => q * F e) e) = fun e => q * (-1 * D 1 F e); rw [D_mul q h]; funext e; ring
  · change (fun _ => (0 : ℝ)) = fun _ => q * 0; funext e; ring
lemma lap_cd (h : ContDiff ℝ ∞ F) : ContDiff ℝ ∞ (lap F) := ContDiff.sum fun i _ => D_cd (D_cd h _) _
lemma U_lap (h : ContDiff ℝ ∞ F) (i : Fin 3) : lap (U i F) = U i (lap F) := by
  have q : ∀ {F : Event → ℝ}, lap F = fun e => D 1 (D 1 F) e + D 2 (D 2 F) e + D 3 (D 3 F) e := funext fun e => by unfold LCC9.lap; rw [Fin.sum_univ_three]; rfl
  have a : ∀ c, D c (D c (U i F)) = U i (D c (D c F)) := fun c => by rw [U_D h, U_D (D_cd h c)]
  have s := fun c => D_cd (D_cd h c) c
  rw [q, q, a, a, a, U_add ((s 1).add (s 2)) (s 3), U_add (s 1) (s 2)]

/-! ### the ripple: matter turns, the drift with it -/
noncomputable def kr : ℝ := kpi (exw.par 0) * (1 / 10 ^ 5)
/-- what turns matter -/
noncomputable def tur (φ : Event → ℝ) (e : Event) : ℝ := kr⁻¹ * lap φ e + -1 * φ e
noncomputable def spin (φ : Event → ℝ) : Rip 1 where
  a _ := 0
  d _ := 0
  s _ := 0
  b e := WithLp.toLp 2 fun i => U i φ e
  l _ := 0
  u _ := 0
  p _ := 0
  x _ e := WithLp.toLp 2 fun i => e 0 * U i (tur φ) e
section
variable (h : Lu φ)
include h
lemma tur_Lu : Lu (tur φ) := (h.lap.cmul _).add (h.cmul _)
lemma x_D (i : Fin 3) (e : Event) (c : Fin 4) : HasD c (fun e => e 0 * U i (tur φ) e) (e 0 * D c (U i (tur φ)) e + (if 0 = c then 1 else 0) * U i (tur φ) e) e := hmul (co c 0 e) (ofC ((tur_Lu h).U i).cd c e)
lemma x_t (i : Fin 3) : (D 0 fun e => e 0 * U i (tur φ) e) = U i (tur φ) := ofD fun e => by
  have := x_D h i e 0; refine ⟨this.d, this.v.trans ?_⟩; rw [((tur_Lu h).U i).st, ite_eq_left rfl]; ring
lemma spin_rate : rate (spin φ) = ⟨fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ e => WithLp.toLp 2 fun i => U i (tur φ) e⟩ := by
  have b : ∀ i, (D 0 fun z => (spin φ).b z i) = fun _ => 0 := fun i => (h.U i).st
  have x : ∀ j i, (D 0 fun z => (spin φ).x j z i) = U i (tur φ) := fun j i => x_t h i
  unfold rate; simp only [b, x]; unfold spin; simp only [ebb0, PiLp.zero_apply, Pi.zero_apply, D00, vec0]; rfl
lemma spin_fair : Fair ∅ univ (spin φ) := by
  have o := isOpen_univ (X := ℝ)
  refine ⟨k00 o, k00 o, Soft.sm o contDiff_const, Soft.sm o (sm_vec fun i => (h.U i).cd), s00 o, k00 o, j00 o, fun _ => jsm o (sm_vec fun i => (by fun_prop : ContDiff ℝ ∞ fun e : Event => e 0).mul ((tur_Lu h).U i).cd), fun j => ?_, fun _ _ _ _ => rfl, fun _ _ => Finset.sum_const_zero⟩
  exact jsm o (sm_vec fun i => D_cd ((by fun_prop : ContDiff ℝ ∞ fun e : Event => e 0).mul ((tur_Lu h).U i).cd) 0)
lemma spin_fair' : Fair ∅ univ (rate (spin φ)) := by
  have o := isOpen_univ (X := ℝ)
  rw [spin_rate h]
  refine ⟨k00 o, k00 o, Soft.sm o contDiff_const, s00 o, s00 o, k00 o, j00 o, fun _ => jsm o (sm_vec fun i => ((tur_Lu h).U i).cd), fun j => ?_, fun _ _ _ _ => rfl, fun _ _ => Finset.sum_const_zero⟩
  exact jsm o (sm_vec fun i => D_cd ((tur_Lu h).U i).cd 0)
lemma spin_far : Far univ (spin φ) where
  a := id0.fades _
  d := id0.fades _
  s _ _ := id0.fades _
  s' _ _ := by rw [show (D 0 fun e => (spin φ).s e _ _) = fun _ => 0 from funext fun e => D00 0]; exact id0.drops _
  b i := (h.U i).both.1
  u := id0.fades _
  p _ := id0.drops _
lemma spin_far' : Far univ (rate (spin φ)) := by
  rw [spin_rate h]
  exact { a := id0.fades _, d := id0.fades _, s := fun _ _ => id0.fades _, s' := fun i l => by rw [show (D 0 fun _ : Event => (0 : Shape) i l) = fun _ => 0 from funext fun e => D00 0]; exact id0.drops _, b := fun _ => id0.fades _, u := id0.fades _, p := fun _ => id0.drops _ }
lemma dense {G : Event → ℝ} (g : Lu G) (e : Event) : (cloud 0).M (place e) * G e = 1 / 10 ^ 5 * G e := by
  by_cases q : ‖place e‖ ≤ 1
  · rw [cloud_in _ q]
  · rw [g.off e (by linarith [not_le.1 q]), mul_zero, mul_zero]
theorem spin_around : Around exw cloud (empty 0) ∅ univ (spin φ) := by
  have T := tur_Lu h
  have k0 : kpi (exw.par 0) ≠ 0 := (kpi_pos _).ne'
  have dv : ∀ e, spread (spin φ).b e = 0 := U_div h.cd
  have tw : ∀ i l, (fun z => twist (spin φ) z i l) = fun z => -1 * D i.succ (U l φ) z + -1 * D l.succ (U i φ) z := fun i l => funext fun z => by
    unfold twist; rw [dv, one0]; change D 0 (fun _ => (0 : ℝ)) z - D i.succ (U l φ) z - D l.succ (U i φ) z + _ = _; rw [D00]; ring
  have ga : ∀ j i, (fun z => gait (spin φ) j z i) = fun z => U i (tur φ) z + U i φ z := fun j i => funext fun z => congrFun (congrArg (fun F => fun z => F z + U i φ z) (x_t h i)) z
  refine { allowed := ?_, fair := spin_fair h, fair' := spin_fair' h, far := spin_far h, far' := spin_far' h, helper := fun t _ => ?_, across := fun e _ l => Finset.sum_eq_zero fun i _ => D00 _ }
  · refine flat_allowed rfl cloud_home (fun _ _ => rfl) cloud_cd (spin_fair h) (fun _ => rfl) (fun _ => rfl) (fun _ => rfl) (fun _ => rfl) (fun e l => Finset.sum_eq_zero fun i _ => D00 _) dv (fun e i l => ?_) (fun e l => ?_) (fun j e i => ?_) (fun e => Finset.sum_eq_zero fun i _ => D00 _) fun e => ?_
    · rw [tw, ((((h.U l).D i.succ).cmul (-1)).add (((h.U i).D l.succ).cmul (-1))).st]
      exact (Finset.sum_eq_zero fun m _ => by rw [show (D m.succ fun z => (spin φ).s z i l) = fun _ => 0 from D_0 _]; exact D00 _).symm
    · have a : ∑ i : Fin 3, D i.succ (fun z => twist (spin φ) z i l) e = -1 * U l (lap φ) e := by
        have s : ∀ i : Fin 3, D i.succ (fun z => twist (spin φ) z i l) e = -1 * D i.succ (D i.succ (U l φ)) e + -1 * D l.succ (D i.succ (U i φ)) e := fun i => by
          rw [tw, D_add (((h.U l).D i.succ).cmul (-1)).cd (((h.U i).D l.succ).cmul (-1)).cd, D_mul _ ((h.U l).D _).cd, D_mul _ ((h.U i).D _).cd, swp (h.U i).cd i.succ l.succ]
        rw [Finset.sum_congr rfl fun i _ => s i, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, ← (HasD.sum Finset.univ fun i : Fin 3 => ofC ((h.U i).D i.succ).cd l.succ e).v, funext fun e => U_div h.cd e, D00, ← U_lap h.cd]; ring_nf; rfl
      have b : (cloud 0).M (place e) * gait (spin φ) 0 e l = (kpi (exw.par 0))⁻¹ * U l (lap φ) e := by
        rw [congrFun (ga 0 l) e, dense h ((T.U l).add (h.U l)) e]
        have q : U l (tur φ) e = kr⁻¹ * U l (lap φ) e + -1 * U l φ e := by
          have := U_add (h.lap.cmul kr⁻¹).cd (h.cmul (-1)).cd l
          rw [U_mul _ h.lap.cd, U_mul _ h.cd] at this; exact congrFun this e
        rw [q]; unfold kr; field_simp; ring
      rw [Fin.sum_univ_one, a, b]; ring
    · rw [ga, ((T.U i).add (h.U i)).st, mul_zero]
    · have q : ∀ i : Fin 3, D i.succ (fun z => ∑ j, (cloud j).M (place z) * (spin φ).x j z i) e = 1 / 10 ^ 5 * e 0 * D i.succ (U i (tur φ)) e := fun i => by
        have s : (fun z => ∑ j, (cloud j).M (place z) * (spin φ).x j z i) = fun z => 1 / 10 ^ 5 * (z 0 * U i (tur φ) z) := funext fun z => by
          rw [Fin.sum_univ_one]; change (cloud 0).M (place z) * (z 0 * U i (tur φ) z) = _
          linear_combination z 0 * dense h (T.U i) z
        rw [s, ((x_D h i e i.succ).cmul (1 / 10 ^ 5)).v, ite_eq_right (Fin.succ_ne_zero i).symm]; ring
      rw [Finset.sum_congr rfl fun i _ => q i, ← Finset.mul_sum, U_div T.cd, mul_zero]
  · have : (fun x : Space => spread (spin φ).l (Fin.cons t fun i => x i)) = fun _ => 0 := funext fun x => spread00 _
    rw [this]; exact tendsto_const_nhds
end

/-! ### one that turns -/
noncomputable def knob : ContDiffBump (0 : Space) := ⟨1 / 4, 1 / 2, by norm_num, by norm_num⟩
noncomputable def lob (e : Event) : ℝ := knob (place e)
lemma lob_Lu : Lu lob where
  cd := knob.contDiff.comp place_cd
  off e he := knob.zero_of_le_dist (by rw [dist_zero_right]; exact he.le)
  st := funext fun e => D_place0 (knob.contDiff.differentiable (n := ∞) (by simp) _)
/-- it moves somewhere, at every time -/
lemma lob_moves (t : ℝ) : ∃ e, e 0 = t ∧ (spin lob).b e ≠ 0 := by
  by_contra H; push_neg at H
  have d2 : ∀ e, e 0 = t → D 2 lob e = 0 := fun e he => congrArg (fun v : Space => v 0) (H e he)
  -- along y nothing changes
  have k : ∀ y, HasDerivAt (fun y : ℝ => lob (pt t (EuclideanSpace.single 1 y))) 0 y := fun y => by
    have a : HasFDerivAt lob (fderiv ℝ lob (pt t (EuclideanSpace.single 1 y))) (pt t (EuclideanSpace.single 1 y)) := (lob_Lu.cd.differentiable (by simp) _).hasFDerivAt
    have b : HasDerivAt (fun y : ℝ => pt t (EuclideanSpace.single (1 : Fin 3) y)) (Pi.single 2 1 : Event) y := by
      have q : (fun y : ℝ => pt t (EuclideanSpace.single (1 : Fin 3) y)) = fun y => (Pi.single 0 t : Event) + y • Pi.single 2 1 := funext fun y => by
        have a : (EuclideanSpace.single (1 : Fin 3) y : Space) = y • EuclideanSpace.single 1 1 := by ext i; simp
        rw [pt_eq, a, map_smul, emb_single]; rfl
      rw [q]; simpa using ((hasDerivAt_id y).smul_const (Pi.single 2 1 : Event)).const_add (Pi.single 0 t : Event)
    have := a.comp_hasDerivAt y b
    have z : fderiv ℝ lob (pt t (EuclideanSpace.single 1 y)) (Pi.single 2 1) = 0 := d2 _ rfl
    rwa [z] at this
  have c := is_const_of_deriv_eq_zero (fun y => (k y).differentiableAt) (fun y => (k y).deriv) 0 1
  have l : ∀ y : ℝ, lob (pt t (EuclideanSpace.single 1 y)) = knob (EuclideanSpace.single 1 y) := fun y => by unfold lob; rw [place_pt]
  rw [l, l, knob.one_of_mem_closedBall (by simp [knob]), knob.zero_of_le_dist (by rw [dist_zero_right, PiLp.norm_single]; simp [knob]; norm_num)] at c
  exact one_ne_zero c
/-- S7 -/
theorem s7 : S7 := by
  obtain ⟨e, _, b⟩ := lob_moves 0
  exact ⟨exw, cloud, hw, 1 / 1000, 1, spin lob, rfl, cloud_weak, spin_around lob_Lu, fun _ => rfl, e, b⟩
end LCC14
