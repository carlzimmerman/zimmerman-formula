import LCC12_Main
/-! LCC12, added after the freeze (found and proved by the second reader): A SWIRL OF MATTER. In every universe of the theory with matter, over any stretch of time, the action on record allows a ripple of one wave number whose density is even, whose helper is zero, and whose metric is not that of a gravity wave under any other names of places and times.
So besides matter that gathers and gravity waves something is left that matter and light can feel: the frame dragged along by matter that swirls. Ordinary gravity has the same. E14 (b) is not touched: it compares two ripples whose matter has the same density and the same momentum.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set Filter Topology TopologicalSpace
open scoped ContDiff
set_option linter.all false
set_option linter.deprecated false
set_option linter.unusedSimpArgs false
namespace LCC12Added
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6

section plain
variable {k : ℕ} {T : Opens ℝ}

lemma cos_cd (e : Event) : ContDiffAt ℝ ∞ (fun z : Event => Real.cos (z 1)) e := (Real.contDiff_cos.comp (contDiff_apply ℝ ℝ (1 : Fin 4))).contDiffAt
lemma sin_cd (e : Event) : ContDiffAt ℝ ∞ (fun z : Event => Real.sin (z 1)) e := (Real.contDiff_sin.comp (contDiff_apply ℝ ℝ (1 : Fin 4))).contDiffAt
noncomputable def cc (T : Opens ℝ) : S T := mk (fun e => Real.cos (e 1)) fun e _ => cos_cd e
noncomputable def ss (T : Opens ℝ) : S T := mk (fun e => Real.sin (e 1)) fun e _ => sin_cd e
lemma ev_cc (e : Event) (he : e 0 ∈ T) : ev e he (cc T) = Real.cos (e 1) := rfl
lemma ev_ss (e : Event) (he : e 0 ∈ T) : ev e he (ss T) = Real.sin (e 1) := rfl

lemma D_cos (c : Fin 4) (e : Event) : D c (fun z : Event => Real.cos (z 1)) e = if c = 1 then -Real.sin (e 1) else 0 := by
  have h1 := (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1).hasFDerivAt (x := e)
  have h := (Real.hasDerivAt_cos (e 1)).comp_hasFDerivAt e h1
  unfold D
  rw [show (fun z : Event => Real.cos (z 1)) = Real.cos ∘ ⇑(ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1) from rfl, h.fderiv]
  by_cases hc : c = 1
  · subst hc; simp
  · simp [hc, Pi.single_apply, Ne.symm hc]
lemma D_sin (c : Fin 4) (e : Event) : D c (fun z : Event => Real.sin (z 1)) e = if c = 1 then Real.cos (e 1) else 0 := by
  have h1 := (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1).hasFDerivAt (x := e)
  have h := (Real.hasDerivAt_sin (e 1)).comp_hasFDerivAt e h1
  unfold D
  rw [show (fun z : Event => Real.sin (z 1)) = Real.sin ∘ ⇑(ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1) from rfl, h.fderiv]
  by_cases hc : c = 1
  · subst hc; simp
  · simp [hc, Pi.single_apply, Ne.symm hc]
lemma d_cc (c : Fin 4) : d c (cc T) = if c = 1 then -ss T else 0 := S.ext' fun e he => by
  unfold cc; rw [d_mk, ev_mk, D_cos]; split_ifs
  · rw [map_neg, ev_ss]
  · rw [map_zero]
lemma d_ss (c : Fin 4) : d c (ss T) = if c = 1 then cc T else 0 := S.ext' fun e he => by
  unfold ss; rw [d_mk, ev_mk, D_sin]; split_ifs
  · rw [ev_cc]
  · rw [map_zero]
lemma s0 : (0 : Fin 3).succ = (1 : Fin 4) := rfl
lemma s1 : (1 : Fin 3).succ = (2 : Fin 4) := rfl
lemma s2 : (2 : Fin 3).succ = (3 : Fin 4) := rfl
lemma lp_cc : lp' (cc T) = -cc T := by
  simp only [lp', LinearMap.sum_apply, LinearMap.comp_apply, Fin.sum_univ_three, s0, s1, s2, d_cc]
  simp [d_cc, d_ss]

/-- the swirl in the plain algebra: drag K cos x1 / a along x2, displacement V cos x1 along x2, nothing else -/
noncomputable def whirl (u : Sky k T) (K : ℝ) (Vt : S T) : Rip k T where
  tk := 0
  dr i := if i = 1 then K • (u.I * cc T) else 0
  sw := 0
  sk _ _ := 0
  v _ i := if i = 1 then Vt * cc T else 0
  n := 0
  m := 0
  P _ := 0
  Q _ := 0
  Z _ := 0
  X _ := 0

variable {u : Sky k T} {K : ℝ} {Vt : S T}
lemma dv_one (F : S T) (h : d 2 F = 0) : dv (fun i : Fin 3 => if i = 1 then F else 0) = 0 := by
  simp [LCC6.dv, Fin.sum_univ_three, s0, s1, s2, h]
lemma dv_none : dv (fun _ : Fin 3 => (0 : S T)) = 0 := by simp [LCC6.dv]

lemma whirl_fl (o : u.Ok) (hV : d 0 Vt = u.I ^ 2 - K • u.I ^ 3) (j : Fin k) (i : Fin 3) : (whirl u K Vt).fl u j i = if i = 1 then cc T else 0 := by
  unfold Rip.fl whirl
  by_cases hi : i = 1
  · simp only [hi, if_true]
    rw [d_mul, hV, d_cc, if_neg (by decide), mul_zero, add_zero]
    refine S.ext' fun e he => ?_
    have q := congrArg (ev e he) o.AI
    simp only [map_mul, map_one] at q
    simp only [map_add, map_sub, map_mul, map_smul, map_pow, smul_eq_mul]
    linear_combination (norm := ring1) (ev e he (cc T) * (ev e he u.A * ev e he u.I + 1) - K * ev e he u.I * ev e he (cc T) * (ev e he u.A * ev e he u.I + 1)) * q
  · simp only [hi, if_false, map_zero, mul_zero, add_zero]

lemma whirl_dr (o : u.Ok) : dv (whirl (k := k) u K Vt).dr = 0 := dv_one _ (by rw [map_smul, d_mul, show d 2 u.I = 0 from o.sI 1, d_cc, if_neg (by decide)]; simp)

lemma whirl_eqs (o : u.Ok) (hV : d 0 Vt = u.I ^ 2 - K • u.I ^ 3) (hV2 : d 2 Vt = 0) (hK : K = -(4 * ∑ j, u.g j)) : (whirl u K Vt).Eqs u := by
  have I2 : d 2 u.I = 0 := o.sI 1
  have dr2 : d 2 (K • (u.I * cc T)) = 0 := by rw [map_smul, d_mul, I2, d_cc, if_neg (by decide)]; simp
  have ddr : dv (whirl u K Vt).dr = 0 := dv_one _ dr2
  have ddv : ∀ j, dv ((whirl u K Vt).v j) = 0 := fun j => dv_one _ (by rw [d_mul, hV2, d_cc, if_neg (by decide)]; simp)
  have sp0 : (whirl u K Vt).sp u = 0 := by unfold Rip.sp; rw [ddr]; simp [whirl]
  have cb0 : (whirl u K Vt).cb = fun _ => 0 := funext fun i => dv_none
  have hl0 : (whirl u K Vt).hl u = fun _ => 0 := funext fun i => by
    unfold Rip.hl whirl
    by_cases hi : i = 1
    · simp only [hi, if_true]
      rw [map_smul, d_mul, o.dI, d_cc, if_neg (by decide)]
      refine S.ext' fun e he => ?_
      simp only [map_add, map_mul, map_smul, map_neg, map_zero, smul_eq_mul]; ring
    · simp only [hi, if_false, map_zero, mul_zero, add_zero]
  have bk0 : (whirl u K Vt).bk u = 0 := by unfold Rip.bk; rw [sp0]; simp [whirl]
  have ch0 : ∀ i j, Rip.ch u ((whirl u K Vt).sk i j) = 0 := fun i j => by unfold Rip.ch whirl; simp
  refine ⟨?_, fun i => ?_, fun i j => ?_, fun j i => ?_, fun i => ⟨map_zero _, map_zero _⟩, ⟨dv_none, dv_none⟩, ?_, ?_⟩
  · rw [ddr, cb0, dv_none]; simp only [ddv]; simp [whirl]
  · rw [sp0, ddr, cb0]
    simp only [whirl_fl o hV, map_zero, sub_zero, zero_add, smul_zero]
    by_cases hi : i = 1
    · have : (whirl u K Vt).dr i = K • (u.I * cc T) := by unfold whirl; simp [hi]
      rw [this, map_smul, lp_time o.sI, lp_cc]
      simp only [hi, if_true]
      rw [← Finset.sum_smul, ← Finset.mul_sum, hK]
      refine S.ext' fun e he => ?_
      simp only [map_mul, map_smul, map_neg, map_pow, smul_eq_mul]; ring
    · have : (whirl u K Vt).dr i = 0 := by unfold whirl; simp [hi]
      rw [this]; simp [hi]
  · unfold Rip.spc
    rw [ch0, bk0, hl0, cb0, dv_none]
    simp [whirl]
  · rw [whirl_fl o hV]
    by_cases hi : i = 1
    · rw [if_pos hi, d_cc, if_neg (by decide)]; simp [whirl]
    · rw [if_neg hi]; simp [whirl]
  · simp only [ddv]; simp [whirl, dv_none]
  · simp only [ddv]; simp [whirl, dv_none]

/-- a metric that is a gravity wave under other names asks matter's momentum to be a gradient -/
lemma named_grad {r : Rip k T} (o : u.Ok) (l0 : u.lam = 0) (E : r.Eqs u) {X : Fin 3 → S T} {Z : S T} {g : Fin 3 → Fin 3 → S T} (N : Named u X Z g r) (F : Flatw g) (W : ∀ i j, Rip.ch u (g i j) = 0) (i : Fin 3) :
    ∑ j, (2 * u.g j) • (u.I ^ 3 * r.fl u j i) = ∑ j, (2 * u.g j) • (u.I ^ 3 * (-d i.succ Z)) := by
  let u' : Sky k T := { u with c := fun _ => 0, c' := fun _ => 0 }
  have o' : u'.Ok := ⟨o.sA, o.sI, o.sH, o.AI, o.dA, o.dI, o.dH⟩
  let r' : Rip k T := { r with v := fun _ i => -X i, n := 0, m := 0, P := fun _ => 0, Q := fun _ => 0, Z := fun _ => 0, X := fun _ => 0 }
  have N' : Named u' X Z g r' := ⟨N.tk, N.dr, N.sw, N.sk⟩
  have rd : ∀ (j : Fin k) (i : Fin 3), d 0 (r'.v j i + X i) = 0 := fun j i => by change d 0 (-X i + X i) = 0; rw [neg_add_cancel, map_zero]
  have E' : r'.Eqs u' := names_eqs o' N' F (Or.inl l0) W rd (fun j => by change dv (fun i => -X i) + dv X = 0; simp [LCC6.dv, Finset.sum_neg_distrib]) (fun i => ⟨map_zero _, map_zero _⟩) ⟨dv_none, dv_none⟩
    (by change dv (fun _ : Fin 3 => (0 : S T)) = 0 + (3 * ∑ _j : Fin k, (0 : ℝ)) • _; rw [dv_none]; simp) (by change dv (fun _ : Fin 3 => (0 : S T)) = 0 + (3 * ∑ _j : Fin k, (0 : ℝ)) • _; rw [dv_none]; simp)
  have s := E.shift i
  have s' := E'.shift i
  have f' : ∀ j, r'.fl u' j i = -d i.succ Z := fun j => n_fl o' N' (rd j i)
  rw [← s]
  exact s'.trans (Finset.sum_congr rfl fun j _ => by rw [f'])

/-- so a swirl is none -/
lemma whirl_no_names {r : Rip k T} (o : u.Ok) (l0 : u.lam = 0) (hg : 0 < ∑ j, u.g j) (E : r.Eqs u) (f : ∀ j i, r.fl u j i = if i = 1 then cc T else 0) {t : ℝ} (ht : t ∈ T)
    {X : Fin 3 → S T} {Z : S T} {g : Fin 3 → Fin 3 → S T} (N : Named u X Z g r) (F : Flatw g) (W : ∀ i j, Rip.ch u (g i j) = 0) : False := by
  have key : ∀ i : Fin 3, d i.succ Z = -(if i = 1 then cc T else 0) := fun i => by
    have h := named_grad o l0 E N F W i
    simp only [f, ← Finset.sum_smul, ← Finset.mul_sum] at h
    refine S.ext' fun e he => ?_
    have h' := congrArg (ev e he) h
    have q := congrArg (ev e he) o.AI
    simp only [map_mul, map_one] at q
    have i0 : ev e he u.I ≠ 0 := fun z => by rw [z, mul_zero] at q; exact zero_ne_one q
    simp only [map_smul, map_mul, map_pow, map_neg, smul_eq_mul] at h'
    have p : (2 * ∑ j, u.g j) * ev e he u.I ^ 3 ≠ 0 := mul_ne_zero (by positivity) (pow_ne_zero 3 i0)
    have := mul_left_cancel₀ p (show (2 * ∑ j, u.g j) * ev e he u.I ^ 3 * ev e he (if i = 1 then cc T else 0) = (2 * ∑ j, u.g j) * ev e he u.I ^ 3 * -ev e he (d i.succ Z) by linear_combination h')
    rw [map_neg, this, neg_neg]
  have k0 : d 1 Z = 0 := by have := key 0; rwa [if_neg (by decide), neg_zero] at this
  have k1 : d 2 Z = -cc T := by have := key 1; rwa [if_pos rfl] at this
  have c := d_comm (1 : Fin 4) 2 Z
  rw [k0, k1, map_zero, map_neg, d_cc, if_pos rfl, neg_neg] at c
  have v := congrArg (ev (fun i : Fin 4 => if i = 0 then t else Real.pi / 2) (by simpa using ht)) c
  rw [map_zero, ev_ss] at v
  simp at v
end plain
end LCC12Added

/-! ## The swirl as fields -/
namespace LCC12Added
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6

/-- drag W(t) cos x1 along x2, every stream moved by V(t) cos x1 along x2; nothing else -/
noncomputable def swirl (k : ℕ) (W V : ℝ → ℝ) : Small k where
  h e := fun i j => if (i = 0 ∧ j = 2) ∨ (i = 2 ∧ j = 0) then W (e 0) * Real.cos (e 1) else 0
  y _ := 0
  nu _ := 0
  kap _ := 0
  mu _ := 0
  P _ := 0
  Q _ := 0
  Z _ := 0
  Xi _ := 0
  v _ e := WithLp.toLp 2 fun i => if i = 1 then V (e 0) * Real.cos (e 1) else 0

section
variable {k : ℕ} {T : Opens ℝ} {W V : ℝ → ℝ}

lemma swirl_kept (hW : ∀ t ∈ (T : Set ℝ), ContDiffAt ℝ ∞ W t) (hV : ∀ t ∈ (T : Set ℝ), ContDiffAt ℝ ∞ V t) : Kept (T : Set ℝ) (swirl k W V) := by
  refine ⟨fun e _ i j => ?_, fun i j e he => ?_, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const,
    fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun j e he => ?_, fun I hI cI => ?_⟩
  · exact if_congr (by tauto) rfl rfl
  · by_cases c : (i = 0 ∧ j = 2) ∨ (i = 2 ∧ j = 0)
    · simp only [swirl, if_pos c]; exact (time_cd (hW _ he)).mul (cos_cd e)
    · simp only [swirl, if_neg c]; exact contDiffAt_const
  · refine (contDiffAt_piLp 2).2 fun i => ?_
    change ContDiffAt ℝ ∞ (fun x : Event => if i = 1 then V (x 0) * Real.cos (x 1) else 0) e
    by_cases c : i = 1
    · simp only [if_pos c]; exact (time_cd (hV _ he)).mul (cos_cd e)
    · simp only [if_neg c]; exact contDiffAt_const
  · obtain ⟨C, hC⟩ := cI.exists_bound_of_continuousOn (f := V) fun t ht => (hV t (hI ht)).continuousAt.continuousWithinAt
    refine ⟨C, fun j e he => ?_⟩
    have h1 : ‖(swirl k W V).v j e‖ = |V (e 0) * Real.cos (e 1)| := by
      rw [EuclideanSpace.norm_eq]; simp [swirl, Fin.sum_univ_three, Real.sqrt_sq_eq_abs]
    rw [h1, abs_mul]
    calc |V (e 0)| * |Real.cos (e 1)| ≤ |V (e 0)| * 1 := mul_le_mul_of_nonneg_left (Real.abs_cos_le_one _) (abs_nonneg _)
      _ ≤ C := by simpa using hC _ he

lemma phase_1 (e : Event) : phase (EuclideanSpace.single 0 1) e = e 1 := by simp [LCC4.phase, Fin.sum_univ_three]
lemma beat_cos {S : Set ℝ} (A : ℝ → ℝ) : Beat (EuclideanSpace.single 0 1) S fun e => A (e 0) * Real.cos (e 1) := ⟨A, fun _ => 0, fun e _ => by rw [phase_1]; ring⟩
lemma beat_0 {S : Set ℝ} {q : Space} : Beat q S fun _ => (0 : ℝ) := ⟨fun _ => 0, fun _ => 0, fun e _ => by ring⟩
lemma swirl_one (S : Set ℝ) : One (EuclideanSpace.single 0 1) S (swirl k W V) where
  h i j := by
    by_cases c : (i = 0 ∧ j = 2) ∨ (i = 2 ∧ j = 0)
    · simp only [swirl, if_pos c]; exact beat_cos W
    · simp only [swirl, if_neg c]; exact beat_0
  y := beat_0
  nu := beat_0
  kap := beat_0
  mu := beat_0
  P _ := beat_0
  Q _ := beat_0
  Z _ := beat_0
  Xi _ := beat_0
  v j i := by
    change Beat _ S fun e : Event => if i = 1 then V (e 0) * Real.cos (e 1) else 0
    by_cases c : i = 1
    · simp only [if_pos c]; exact beat_cos V
    · simp only [if_neg c]; exact beat_0

variable {w : Law} {M m f : Fin k → ℝ} {a nu mu : ℝ → ℝ} {K : ℝ}
lemma swirl_drag (i : Fin 3) (e : Event) : drag (swirl k W V) i e = if i = 1 then W (e 0) * Real.cos (e 1) else 0 := by fin_cases i <;> simp [drag, swirl]
lemma swirl_tick (e : Event) : tick (swirl k W V) e = 0 := by simp [tick, swirl]
lemma swirl_swell (e : Event) : swell a (swirl k W V) e = 0 := by simp [swell, swirl]
lemma swirl_skew (i j : Fin 3) (e : Event) : skew a (swirl k W V) i j e = 0 := by unfold skew; rw [swirl_swell]; simp [swirl]

lemma swirl_rip (hh : Home w M m f T a nu mu) (hR : Kept (T : Set ℝ) (swirl k W V)) (hW : ∀ t ∈ (T : Set ℝ), W t = K * (a t)⁻¹) (hV : ∀ t ∈ (T : Set ℝ), ContDiffAt ℝ ∞ V t) :
    rip' hh hR = whirl (sky hh) K (tm V hV) := by
  refine Rip.ext ?_ (funext fun i => ?_) ?_ (funext fun i => funext fun j => ?_) (funext fun j => funext fun i => ?_) ?_ ?_ (funext fun i => ?_) (funext fun i => ?_) (funext fun i => ?_) (funext fun i => ?_)
  all_goals refine S.ext' fun e he => ?_
  · rw [v_tk, swirl_tick]; exact (map_zero _).symm
  · rw [v_dr, swirl_drag]; unfold whirl
    by_cases c : i = 1
    · simp only [if_pos c]; rw [map_smul, map_mul, v_I, ev_cc, hW _ he, smul_eq_mul]; ring
    · simp only [if_neg c]; exact (map_zero _).symm
  · rw [v_sw, swirl_swell]; exact (map_zero _).symm
  · rw [v_sk, swirl_skew]; exact (map_zero _).symm
  · change (if i = 1 then V (e 0) * Real.cos (e 1) else 0) = _
    unfold whirl
    by_cases c : i = 1
    · simp only [if_pos c]; rw [map_mul, ev_tm, ev_cc]
    · simp only [if_neg c]; exact (map_zero _).symm
  all_goals exact (map_zero _).symm
end

/-- THE SWIRL. In every universe of the theory with matter and over any stretch of time T: a ripple of one wave number that the action on record allows, helper zero, matter's density even (its own and the volume's ripple are zero), which drags the frame along by 16 pi G rho a^2 cos x1 per unit of momentum,
    and whose metric is no gravity wave of the theory under any other names of places and times -/
theorem swirl_is_there (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (l0 : w.lam = 0) (hh : Home w M m f T a nu mu) (conn : IsPreconnected T) (t0 : ℝ) (h0 : t0 ∈ T) (hk : 0 < k) :
    ∃ R : Small k, Kept T R ∧ One (EuclideanSpace.single 0 1) T R ∧ LCC12.Allows w (spread M m f) T (lay (cosmos k a nu mu) R) (fun _ _ => 0) ∧
      (∀ e : Event, e 0 ∈ T → ∀ j, LCC4.div (R.v j) e = 0 ∧ swell a R e = 0 ∧ LCC6.flow a R j 1 e = Real.cos (e 1)) ∧
      (∀ e : Event, e 0 ∈ T → R.h e 0 2 = -(16 * Real.pi * w.c.G * (∑ j, M j)) / a (e 0) * Real.cos (e 1)) ∧
      ¬ ∃ (xi : Event → Space) (ze : Event → ℝ) (gam : Event → Fin 3 → Fin 3 → ℝ), Fair T xi ze ∧ Cross T gam ∧ Waves T a gam ∧ ∀ e : Event, e 0 ∈ T → R.h e = tilt a gam e + name a xi ze e := by
  have hO := hh.op
  obtain ⟨T, rfl⟩ : ∃ U : Opens ℝ, (U : Set ℝ) = T := ⟨⟨T, hh.op⟩, rfl⟩
  have g0 : 0 < ∑ j, M j := Finset.sum_pos (fun j _ => hh.mass j) ⟨⟨0, hk⟩, Finset.mem_univ _⟩
  have G0 := w.c.hG
  have pi := Real.pi_pos
  let K : ℝ := -(16 * Real.pi * w.c.G * ∑ j, M j)
  let W : ℝ → ℝ := fun t => K * (a t)⁻¹
  let g : ℝ → ℝ := fun t => (a t)⁻¹ ^ 2 - K * (a t)⁻¹ ^ 3
  let V : ℝ → ℝ := fun t => ∫ s in t0..t, g s
  have cg : ∀ t ∈ (T : Set ℝ), ContDiffAt ℝ ∞ g t := fun t ht => ((inv_cd hh t ht).pow 2).sub (contDiffAt_const.mul ((inv_cd hh t ht).pow 3))
  have c : ContinuousOn g (T : Set ℝ) := fun t ht => (cg t ht).continuousAt.continuousWithinAt
  have dV : ∀ t ∈ (T : Set ℝ), HasDerivAt V (g t) t := fun t ht =>
    intervalIntegral.integral_hasDerivAt_right ((c.mono (conn.ordConnected.uIcc_subset h0 ht)).intervalIntegrable) (c.stronglyMeasurableAtFilter hO t ht) (c.continuousAt (hO.mem_nhds ht))
  have cV : ∀ t ∈ (T : Set ℝ), ContDiffAt ℝ ∞ V t := fun t ht => by
    have : ContDiffOn ℝ ∞ V (T : Set ℝ) := (contDiffOn_infty_iff_deriv_of_isOpen hO).2 ⟨fun t ht => (dV t ht).differentiableAt.differentiableWithinAt,
      ContDiffOn.congr (f := g) (fun t ht => (cg t ht).contDiffWithinAt) fun t ht => (dV t ht).deriv⟩
    exact (this t ht).contDiffAt (hO.mem_nhds ht)
  have cW : ∀ t ∈ (T : Set ℝ), ContDiffAt ℝ ∞ W t := fun t ht => contDiffAt_const.mul (inv_cd hh t ht)
  have hR := swirl_kept (k := k) (T := T) cW cV
  have hr := swirl_rip hh hR (K := K) (fun _ _ => rfl) cV
  have o := sky_ok hh
  have hV0 : d 0 (tm V cV) = (sky hh).I ^ 2 - K • (sky hh).I ^ 3 := by
    rw [d0_tm]; refine S.ext' fun e he => ?_
    rw [ev_tm, (dV _ he).deriv]; simp only [map_sub, map_smul, map_pow, v_I, smul_eq_mul]; rfl
  have hK : K = -(4 * ∑ j, (sky hh).g j) := by
    change -(16 * Real.pi * w.c.G * ∑ j, M j) = -(4 * ∑ j, 4 * Real.pi * w.c.G * M j); rw [← Finset.mul_sum]; ring
  have E : (rip' hh hR).Eqs (sky hh) := by rw [hr]; exact whirl_eqs o hV0 (d_tm 1 cV) hK
  have fl : ∀ j i, (rip' hh hR).fl (sky hh) j i = if i = 1 then cc T else 0 := fun j i => by rw [hr]; exact whirl_fl o hV0 j i
  have q0 : (EuclideanSpace.single 0 1 : Space) ≠ 0 := by intro z; have := congrArg (fun v : Space => v 0) z; simp at this
  refine ⟨swirl k W V, hR, swirl_one _, ?_, fun e he j => ⟨?_, swirl_swell e, ?_⟩, fun e he => ?_, ?_⟩
  · have A5 : LCC5.Allows w (spread M m f) (T : Set ℝ) (lay (cosmos k a nu mu) (swirl k W V)) := (n1 k w M m f T a nu mu _ hh hR).2 ((eqs_iff hh hR fun _ _ => ⟨rfl, rfl⟩).2 E)
    have gn0 : LCC12.gn (sky hh) (rip' hh hR) = 0 := by rw [hr]; unfold LCC12.gn; rw [whirl_dr o]; simp [whirl]
    have L : ∀ e : Event, e 0 ∈ (T : Set ℝ) → ∀ i : Fin 3, D i.succ (LCC12.gain a (swirl k W V)) e = 0 := fun e he i => by rw [← ev_slope (LCC12.v_gn hh hR) i.succ e he, gn0, map_zero, map_zero]
    have z : ∀ e : Event, e 0 ∈ (T : Set ℝ) → LCC4.div (fun _ : Event => (0 : Space)) e = 0 := fun e _ => by simp [LCC4.div, D]
    have := (LCC12.e10 k w M m f T a nu mu (swirl k W V) (fun _ => 0) l0 hh hR (fun _ _ => contDiffAt_const) (Or.inr ⟨_, q0, fun i => ⟨fun _ => 0, fun _ => 0, fun e _ => by simp⟩⟩)).2 ⟨A5, L, z⟩
    simpa only [smul_zero] using this
  · have := v_v hh hR j e he
    rw [← this, hr]
    have : dv ((whirl (sky hh) K (tm V cV)).v j) = 0 := dv_one _ (by rw [d_mul, show d 2 (tm V cV) = 0 from d_tm 1 cV, d_cc, if_neg (by decide)]; simp)
    rw [this, map_zero]
  · rw [← v_fl hh hR j 1 e he, fl, if_pos rfl, ev_cc]
  · have : (swirl k W V).h e 0 2 = K * (a (e 0))⁻¹ * Real.cos (e 1) := by simp [swirl, W]
    rw [this, div_eq_mul_inv]
  · rintro ⟨xi, ze, gam, hF, hC, hW, H⟩
    have g1 : 0 < ∑ j, (sky hh).g j := by
      change 0 < ∑ j, 4 * Real.pi * w.c.G * M j; rw [← Finset.mul_sum]; positivity
    exact whirl_no_names o l0 g1 E fl h0 ((named_iff hh hR hF hC).1 H) (flatw hC) ((waves_iff hh hC).1 hW)

#print axioms swirl_is_there
end LCC12Added
