import LCC9_Vary
/-! Q3: ripples of any size. The energy is kept, and it is at least a positive number times the square of the ripple in the flux. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC9
open LCC1 LCC2 LCC3

section
variable {J : Set ℝ} {L a b : ℝ} {F G : Rip} {c : Par} {lam : ℝ}

/-! ### the box's sides stay glued -/
lemma Glued.grad {f : Event → ℝ} (h : Glued L f) : Glued L (grad f) := fun e i => by ext k; exact h.D k.succ e i
lemma glue_time {T : Event → ℝ} (h : Glued L fun e => T e - e 0) : Glued L T := fun e i => by
  have := h e i
  simp only [Pi.add_apply, Pi.smul_apply, Pi.single_apply, (Fin.succ_ne_zero i).symm, ite_false, smul_zero, add_zero] at this
  linarith
lemma glue_cost (c : Par) (lam : ℝ) (hT : Glued L F.T) (hP : Glued L F.P) : Glued L (cost c lam F) := by
  have r : Glued L (root F) := hT.grad.map fun g => √(1 - ‖g‖ ^ 2)
  have s : Glued L (size F) := fun e i => by unfold size; rw [hT.grad e i, hP e i, r e i]
  have t : Glued L (theta F) := fun e i => by
    unfold theta spread
    exact Finset.sum_congr rfl fun k _ => (((r.pair hT.grad fun x g => x⁻¹ • g).map fun v => v k).D k.succ) e i
  exact s.pair t fun x y => c.W x + lam / (16 * Real.pi * c.G) * y ^ 2

/-! ### the first-order change is continuous -/
lemma first_cont (hJ : IsOpen J) (hF : Fair J F) {e : Event} (he : e 0 ∈ J) (gT : ContDiff ℝ ∞ G.T) (gY : ContDiff ℝ ∞ G.Y) (gP : ContDiff ℝ ∞ G.P) : ContinuousAt (first c lam F G) e := by
  have o : ∀ᶠ z in 𝓝 e, z 0 ∈ J := soon hJ he
  have c1 := (cost_rate c lam (F := F) (o.mono fun z hz => ⟨hF.T z hz, hF.tilts z hz⟩) (hF.P e he)).1.continuousAt
  have c2 : ContinuousAt (fun z => fderiv ℝ (Cst c lam) (jet F z)) e := ContinuousAt.comp (f := jet F) ((Cst_cd c lam (j := jet F e) (hF.tilts e he)).fderiv_right (m := 0) (by simp)).continuousAt (jet_cd (hF.T e he) (hF.P e he)).continuousAt
  have c3 := (jet_cd (F := G) gT.contDiffAt gP.contDiffAt (e := e)).continuousAt
  exact (((gP.continuous.continuousAt.inner (𝕜 := ℝ) (grad_cd (hF.Y e he)).continuousAt).add ((hF.P e he).continuousAt.inner (𝕜 := ℝ) (grad_cd gY.contDiffAt).continuousAt)).sub
    ((cdD gT.contDiffAt 0).continuousAt.mul c1)).sub ((cdD (hF.T e he) 0).continuousAt.mul (c2.clm_apply c3))

lemma first_ok (hJ : IsOpen J) (hab : Icc a b ⊆ J) (hF : Fair J F) (hG : Brief a b G) : IntegrableOn (first c lam F G) (slab L) :=
  slab_ok (a := a) (b := b) (patch0 hab (fun e he => first_cont hJ hF he hG.T hG.Y hG.P) (first_out hG)) (first_out hG)

/-! ### what the action's three silences say -/
lemma silent (hJ : IsOpen J) (hF : Fair J F) (R : Rides c lam L J F) :
    (∀ f : Event → ℝ, Try J L f → ∫ e in slab L, first c lam F ⟨f, 0, 0⟩ e = 0 ∧ IntegrableOn (first c lam F ⟨f, 0, 0⟩) (slab L)) ∧
    (∀ f : Event → ℝ, Try J L f → ∫ e in slab L, first c lam F ⟨0, f, 0⟩ e = 0) ∧
    ∀ V : Event → Space, Try J L V → ∫ e in slab L, first c lam F ⟨0, 0, V⟩ e = 0 ∧ IntegrableOn (first c lam F ⟨0, 0, V⟩) (slab L) := by
  have z1 : ContDiff ℝ ∞ (0 : Event → ℝ) := contDiff_const
  have z2 : ContDiff ℝ ∞ (0 : Event → Space) := contDiff_const
  refine ⟨fun f hf => ?_, fun f hf => ?_, fun V hV => ?_⟩
  · have k := R.clock f hf
    obtain ⟨h1, _, a, b, hab, h0⟩ := hf
    have B : Brief a b ⟨f, 0, 0⟩ := ⟨h1, z1, z2, h0, fun _ _ => rfl, fun _ _ => rfl⟩
    refine ⟨(vary (L := L) (c := c) (lam := lam) hab hF B).unique (k.congr_of_eventuallyEq (Eventually.of_forall fun r => ?_)), first_ok hJ hab hF B⟩
    simp [plus]
  · have k := R.potential f hf
    obtain ⟨h1, _, a, b, hab, h0⟩ := hf
    have B : Brief a b ⟨0, f, 0⟩ := ⟨z1, h1, z2, fun _ _ => rfl, h0, fun _ _ => rfl⟩
    refine (vary (L := L) (c := c) (lam := lam) hab hF B).unique (k.congr_of_eventuallyEq (Eventually.of_forall fun r => ?_))
    simp [plus]
  · have k := R.flux V hV
    obtain ⟨h1, _, a, b, hab, h0⟩ := hV
    have B : Brief a b ⟨0, 0, V⟩ := ⟨z1, z1, h1, fun _ _ => rfl, fun _ _ => rfl, h0⟩
    refine ⟨(vary (L := L) (c := c) (lam := lam) hab hF B).unique (k.congr_of_eventuallyEq (Eventually.of_forall fun r => ?_)), first_ok hJ hab hF B⟩
    simp [plus]

lemma D_nil (c : Fin 4) (e : Event) : D c (0 : Event → ℝ) e = 0 := by unfold D; rw [show (0 : Event → ℝ) = fun _ => (0 : ℝ) from rfl]; simp
lemma grad_nil (e : Event) : grad (0 : Event → ℝ) e = 0 := by ext i; exact D_nil _ _
lemma jet_nil (Y : Event → ℝ) (e : Event) : jet ⟨0, Y, 0⟩ e = 0 := Prod.ext (grad_nil e) (Prod.ext (by funext i k; show D i.succ (D k.succ 0) e = 0; rw [show D k.succ (0 : Event → ℝ) = 0 from funext (D_nil _)]; exact D_nil _ _) rfl)

/-- a switch of time times a field: only the rate feels the switch -/
lemma D_cut {φ : ℝ → ℝ} (h1 : ContDiff ℝ ∞ φ) {f : Event → ℝ} {e : Event} (hf : DifferentiableAt ℝ f e) (k : Fin 4) :
    D k (fun z => φ (z 0) * f z) e = (if k = 0 then deriv φ (e 0) * f e else 0) + φ (e 0) * D k f e := by
  have pd := ((h1.differentiable (by simp)) (e 0)).hasDerivAt
  rw [D_mul (time_at pd).differentiableAt hf]
  refine Fin.cases ?_ (fun i => ?_) k
  · rw [timeD pd, ite_eq_left rfl]; ring
  · rw [timeline, ite_eq_right (Fin.succ_ne_zero i)]; ring

/-- (1) the clock's reading changed by a function of time alone -/
lemma still_cost (hJ : IsOpen J) (hF : Fair J F) (R : Rides c lam L J F) {φ : ℝ → ℝ} (h : Fit J φ) : ∫ e in slab L, deriv φ (e 0) * cost c lam F e = 0 := by
  obtain ⟨h1, a, b, hab, h0⟩ := h
  have T : Try J L fun e : Event => φ (e 0) := ⟨time_cd' h1, Glued.time φ, a, b, hab, fun e he => h0 _ he⟩
  have k := ((silent hJ hF R).1 _ T).1
  have e1 : ∀ e, first c lam F ⟨fun e => φ (e 0), 0, 0⟩ e = -(deriv φ (e 0) * cost c lam F e) := fun e => by
    have pd := ((h1.differentiable (by simp)) (e 0)).hasDerivAt
    have g : grad (fun e : Event => φ (e 0)) = 0 := by funext z; ext i; exact timeline φ i z
    have j0 : jet ⟨fun e : Event => φ (e 0), 0, 0⟩ e = 0 := by
      refine Prod.ext (congrFun g e) (Prod.ext ?_ rfl)
      funext i k
      show D i.succ (D k.succ fun e : Event => φ (e 0)) e = 0
      rw [show D k.succ (fun e : Event => φ (e 0)) = 0 from funext fun z => timeline φ k z]; exact D_nil _ _
    unfold first; rw [j0, timeD pd]
    show ⟪(0 : Space), _⟫ + ⟪_, grad (0 : Event → ℝ) e⟫ - _ - _ = _
    rw [grad_nil]; simp
  simp only [e1, integral_neg, neg_eq_zero] at k
  exact k

/-- (2) clock and flux both moved in time: the flux's rate gives nothing with the slope of the potential -/
lemma still_pair (hL : 0 < L) (hJ : IsOpen J) (hF : Fair J F) (gT : Glued L F.T) (gP : Glued L F.P) (R : Rides c lam L J F) {φ : ℝ → ℝ} (h : Fit J φ) :
    ∫ e in slab L, φ (e 0) * ⟪(rate F).P e, grad F.Y e⟫ = 0 := by
  have fT : Fine J (D 0 F.T) := fun e he => cdD (hF.T e he) 0
  have fP : Fine J (rate F).P := fun e he => contDiffAt_euclidean.2 fun i => cdD (contDiffAt_euclidean.1 (hF.P e he) i) 0
  have gPt : Glued L (rate F).P := fun e i => by ext k; exact ((gP.map fun v => v k).D 0) e i
  obtain ⟨k1, i1⟩ := (silent hJ hF R).1 _ (h.cut fT (gT.D 0))
  obtain ⟨k2, i2⟩ := (silent hJ hF R).2.2 _ (h.cut fP gPt)
  obtain ⟨h1, a, b, hab, h0⟩ := h
  have cC : ∀ e : Event, e 0 ∈ J → ContDiffAt ℝ 1 (cost c lam F) e ∧ D 0 (cost c lam F) e = fderiv ℝ (Cst c lam) (jet F e) (jet (rate F) e) := fun e he =>
    cost_rate c lam ((soon hJ he).mono fun z hz => ⟨hF.T z hz, hF.tilts z hz⟩) (hF.P e he)
  let f : Event → ℝ := fun e => φ (e 0) * (D 0 F.T e * cost c lam F e)
  have f1 : ContDiff ℝ 1 f := patch hab (fun e he => ((time_cd' h1).contDiffAt.of_le one_le_inf).mul (((fT e he).of_le one_le_inf).mul (cC e he).1)) fun e he => by simp only [f, h0 _ he, zero_mul]
  have f0 : ∀ e : Event, e 0 ∉ Icc a b → f e = 0 := fun e he => by simp only [f, h0 _ he, zero_mul]
  have fg : Glued L f := (Glued.time φ).pair ((gT.D 0).pair (glue_cost c lam gT gP) fun x y => x * y) fun x y => x * y
  have nf := no_flow hL f1 fg f0 0
  have key : ∀ e, first c lam F ⟨fun e => φ (e 0) • D 0 F.T e, 0, 0⟩ e + first c lam F ⟨0, 0, fun e => φ (e 0) • (rate F).P e⟩ e = φ (e 0) * ⟪(rate F).P e, grad F.Y e⟫ - D 0 f e := fun e => by
    by_cases he : e 0 ∈ J
    · have dT := (fT e he).differentiableAt (by simp)
      have dC := (cC e he).1.differentiableAt (by simp)
      have near : ∀ᶠ z in 𝓝 e, ContDiffAt ℝ ∞ (D 0 F.T) z := (soon hJ he).mono fun z hz => fT z hz
      have g1 : ∀ k : Fin 3, D k.succ (fun e => φ (e 0) • D 0 F.T e) =ᶠ[𝓝 e] fun z => φ (z 0) * D k.succ (D 0 F.T) z := fun k => near.mono fun z hz => by
        have := D_cut h1 (hz.differentiableAt (by simp)) k.succ
        rw [ite_eq_right (Fin.succ_ne_zero k), zero_add] at this; exact this
      have j1 : jet ⟨fun e => φ (e 0) • D 0 F.T e, 0, 0⟩ e + jet ⟨0, 0, fun e => φ (e 0) • (rate F).P e⟩ e = φ (e 0) • jet (rate F) e := by
        refine Prod.ext ?_ (Prod.ext ?_ ?_)
        · show grad _ e + grad (0 : Event → ℝ) e = φ (e 0) • grad (D 0 F.T) e
          rw [grad_nil, add_zero]; ext i; exact (g1 i).self_of_nhds
        · funext i k
          show D i.succ (D k.succ fun e => φ (e 0) • D 0 F.T e) e + D i.succ (D k.succ (0 : Event → ℝ)) e = φ (e 0) * D i.succ (D k.succ (D 0 F.T)) e
          rw [show D k.succ (0 : Event → ℝ) = 0 from funext (D_nil _), D_nil, add_zero, show D i.succ (D k.succ fun e => φ (e 0) • D 0 F.T e) e = D i.succ (fun z => φ (z 0) * D k.succ (D 0 F.T) z) e from congrArg (fun A : Event →L[ℝ] ℝ => A (Pi.single i.succ 1)) (Filter.EventuallyEq.fderiv_eq (g1 k)),
            D_cut h1 ((cdD (fT e he) k.succ).differentiableAt (by simp)) i.succ, ite_eq_right (Fin.succ_ne_zero i), zero_add]
        · show (0 : Space) + φ (e 0) • (rate F).P e = _; rw [zero_add]; rfl
      have j2 := congrArg (fderiv ℝ (Cst c lam) (jet F e)) j1
      rw [map_add, map_smul, ← (cC e he).2, smul_eq_mul] at j2
      have d1 : D 0 (fun e => φ (e 0) • D 0 F.T e) e = deriv φ (e 0) * D 0 F.T e + φ (e 0) * D 0 (D 0 F.T) e := by
        have := D_cut h1 dT 0; rw [ite_eq_left rfl] at this; exact this
      have d2 : D 0 f e = deriv φ (e 0) * (D 0 F.T e * cost c lam F e) + φ (e 0) * (D 0 F.T e * D 0 (cost c lam F) e + D 0 (D 0 F.T) e * cost c lam F e) := by
        have := D_cut h1 (dT.fun_mul dC) 0; rw [ite_eq_left rfl, D_mul dT dC] at this; exact this
      unfold first
      rw [d2, d1]
      show ⟪(0 : Space), _⟫ + ⟪_, grad (0 : Event → ℝ) e⟫ - _ - _ + (⟪φ (e 0) • (rate F).P e, _⟫ + ⟪_, grad (0 : Event → ℝ) e⟫ - D 0 (0 : Event → ℝ) e * _ - _) = _
      rw [grad_nil, D_nil, inner_zero_left, inner_zero_right, real_inner_smul_left]
      linear_combination (-(D 0 F.T e)) * j2
    · have he' : e 0 ∉ Icc a b := fun k => he (hab k)
      have z1 : ContDiff ℝ ∞ (0 : Event → ℝ) := contDiff_const
      have z2 : ContDiff ℝ ∞ (0 : Event → Space) := contDiff_const
      have B1 : Brief a b ⟨fun e => φ (e 0) • D 0 F.T e, 0, 0⟩ := ⟨patch hab (fun e he => ContDiffAt.fun_smul (time_cd' h1).contDiffAt (fT e he)) fun e he => by simp only [h0 _ he, zero_smul], z1, z2, fun e he => by simp only [h0 _ he, zero_smul], fun _ _ => rfl, fun _ _ => rfl⟩
      have B2 : Brief a b ⟨0, 0, fun e => φ (e 0) • (rate F).P e⟩ := ⟨z1, z1, patch hab (fun e he => ContDiffAt.fun_smul (time_cd' h1).contDiffAt (fP e he)) fun e he => by simp only [h0 _ he, zero_smul], fun _ _ => rfl, fun _ _ => rfl, fun e he => by simp only [h0 _ he, zero_smul]⟩
      rw [first_out B1 e he', first_out B2 e he', D_out f0 0 e he', h0 _ he']; ring
  have i3 : IntegrableOn (fun e => D 0 f e) (slab L) := slab_ok (a := a) (b := b) ((f1.continuous_fderiv (by simp)).clm_apply continuous_const) (D_out f0 0)
  have i4 : IntegrableOn (fun e : Event => φ (e 0) * ⟪(rate F).P e, grad F.Y e⟫) (slab L) :=
    Fit.ok ⟨h1, a, b, hab, h0⟩ fun e he => (fP e he).continuousAt.inner (𝕜 := ℝ) (grad_cd (hF.Y e he)).continuousAt
  have s := integral_add i1 i2
  rw [k1, k2] at s
  simp only [key] at s
  rw [integral_sub i4 i3, nf, sub_zero] at s
  linarith

/-- (3) the potential, less the even push, moved in time: the flux along the even slope is kept -/
lemma still_flux {bv : Space} (hL : 0 < L) (hJ : IsOpen J) (hF : Fair J F) (gT : Glued L F.T) (gP : Glued L F.P) (gY : Glued L fun e => F.Y e - ⟪bv, place e⟫) (R : Rides c lam L J F) {φ : ℝ → ℝ} (h : Fit J φ) :
    ∫ e in slab L, deriv φ (e 0) * ⟪bv, F.P e⟫ = 0 := by
  have ev : (fun e : Event => ⟪bv, place e⟫) = fun e => ∑ i : Fin 3, bv i * e i.succ := funext fun e => by simp [PiLp.inner_apply, place, mul_comm]
  have cp : ContDiff ℝ ∞ fun e : Event => ⟪bv, place e⟫ := by rw [ev]; exact ContDiff.sum fun i _ => contDiff_const.mul (contDiff_apply ℝ ℝ i.succ)
  have gp : ∀ (i : Fin 3) (e : Event), D i.succ (fun e : Event => ⟪bv, place e⟫) e = bv i := fun i e => by
    have h : HasFDerivAt (fun e : Event => ∑ k : Fin 3, bv k * e k.succ) (∑ k : Fin 3, bv k • fderiv ℝ (fun e : Event => e k.succ) e) e :=
      HasFDerivAt.fun_sum fun k _ => (hasFDerivAt_apply k.succ e).differentiableAt.hasFDerivAt.const_mul (bv k)
    have q : ∀ k : Fin 3, fderiv ℝ (fun e : Event => e k.succ) e (Pi.single i.succ 1) = if k = i then 1 else 0 := fun k => by
      rw [(hasFDerivAt_apply k.succ e).fderiv]; simp [Pi.single_apply, Fin.succ_inj]
    unfold D; rw [ev, h.fderiv]
    show (∑ k : Fin 3, bv k • fderiv ℝ (fun e : Event => e k.succ) e) (Pi.single i.succ 1) = bv i
    rw [sum_apply]
    have r : ∀ k : Fin 3, (bv k • fderiv ℝ (fun e : Event => e k.succ) e) (Pi.single i.succ 1) = bv k * (if k = i then 1 else 0) := fun k => by rw [← q k]; rfl
    simp [r]
  let y : Event → ℝ := fun e => F.Y e - ⟪bv, place e⟫
  have fy : Fine J y := fun e he => (hF.Y e he).sub cp.contDiffAt
  have gy : ∀ e, e 0 ∈ J → grad y e = grad F.Y e - bv := fun e he => by
    ext i
    show D i.succ y e = D i.succ F.Y e - bv i
    rw [← gp i e]; unfold D
    rw [(((hF.Y e he).differentiableAt (by simp)).hasFDerivAt.fun_sub (cp.contDiffAt.differentiableAt (by simp)).hasFDerivAt).fderiv]; rfl
  have T0 := h.cut fy gY
  have k := (silent hJ hF R).2.1 _ (T0.D 0)
  have p2 := still_pair hL hJ hF gT gP R h
  have fP : Fine J (rate F).P := fun e he => contDiffAt_euclidean.2 fun i => cdD (contDiffAt_euclidean.1 (hF.P e he) i) 0
  have fPi : ∀ i : Fin 3, Fine J fun e => F.P e i := fun i e he => contDiffAt_euclidean.1 (hF.P e he) i
  have Q : ∀ i : Fin 3, Try J L fun e => D i.succ (fun e => φ (e 0) • y e) e * F.P e i := fun i => (T0.D i.succ).mul (fPi i) (gP.map fun v => v i)
  have R0 : Try J L fun e : Event => φ (e 0) • ⟪bv, F.P e⟫ := h.cut (fun e he => contDiffAt_const.inner ℝ (hF.P e he)) (gP.map fun v => ⟪bv, v⟫)
  have i4 : IntegrableOn (fun e : Event => φ (e 0) * ⟪(rate F).P e, grad F.Y e⟫) (slab L) := h.ok fun e he => (fP e he).continuousAt.inner (𝕜 := ℝ) (grad_cd (hF.Y e he)).continuousAt
  have i5 : IntegrableOn (fun e : Event => deriv φ (e 0) * ⟪bv, F.P e⟫) (slab L) := h.d.ok fun e he => continuousAt_const.inner (𝕜 := ℝ) (hF.P e he).continuousAt
  have key : ∀ e, first c lam F ⟨0, D 0 fun e => φ (e 0) • y e, 0⟩ e = (∑ i : Fin 3, D 0 (fun e => D i.succ (fun e => φ (e 0) • y e) e * F.P e i) e) - φ (e 0) * ⟪(rate F).P e, grad F.Y e⟫ + D 0 (fun e : Event => φ (e 0) • ⟪bv, F.P e⟫) e - deriv φ (e 0) * ⟪bv, F.P e⟫ := fun e => by
    have f1 : first c lam F ⟨0, D 0 fun e => φ (e 0) • y e, 0⟩ e = ⟪F.P e, grad (D 0 fun e => φ (e 0) • y e) e⟫ := by
      unfold first; rw [jet_nil]
      show ⟪(0 : Space), _⟫ + _ - D 0 (0 : Event → ℝ) e * _ - _ = _
      rw [D_nil]; simp
    rw [f1]
    by_cases he : e 0 ∈ J
    · have dy := (fy e he).differentiableAt (by simp)
      have dP : ∀ i : Fin 3, DifferentiableAt ℝ (fun e => F.P e i) e := fun i => (fPi i e he).differentiableAt (by simp)
      have dI : DifferentiableAt ℝ (fun e => ⟪bv, F.P e⟫) e := (contDiffAt_const.inner ℝ (hF.P e he)).differentiableAt (by simp)
      have a1 : ∀ i : Fin 3, D i.succ (fun e => φ (e 0) • y e) e = φ (e 0) * D i.succ y e := fun i => by
        have := D_cut h.1 dy i.succ; rw [ite_eq_right (Fin.succ_ne_zero i), zero_add] at this; exact this
      have a2 : D 0 (fun e : Event => φ (e 0) • ⟪bv, F.P e⟫) e = deriv φ (e 0) * ⟪bv, F.P e⟫ + φ (e 0) * D 0 (fun e => ⟪bv, F.P e⟫) e := by
        have := D_cut h.1 dI 0; rw [ite_eq_left rfl] at this; exact this
      have a3 : D 0 (fun e => ⟪bv, F.P e⟫) e = ∑ i : Fin 3, bv i * D 0 (fun e => F.P e i) e := by
        have : (fun e => ⟪bv, F.P e⟫) = fun e => ∑ i : Fin 3, bv i * F.P e i := funext fun e => by simp [PiLp.inner_apply, mul_comm]
        have h : HasFDerivAt (fun e => ∑ i : Fin 3, bv i * F.P e i) (∑ i : Fin 3, bv i • fderiv ℝ (fun z => F.P z i) e) e := HasFDerivAt.fun_sum fun i _ => (dP i).hasFDerivAt.const_mul _
        unfold D; rw [this, h.fderiv]
        show (∑ i : Fin 3, bv i • fderiv ℝ (fun z => F.P z i) e) (Pi.single 0 1) = _
        rw [sum_apply]; rfl
      have a4 : ∀ i : Fin 3, D 0 (fun e => D i.succ (fun e => φ (e 0) • y e) e * F.P e i) e = D i.succ (fun e => φ (e 0) • y e) e * D 0 (fun e => F.P e i) e + D i.succ (D 0 fun e => φ (e 0) • y e) e * F.P e i := fun i => by
        rw [D_mul ((T0.D i.succ).1.differentiable (by simp) e) (dP i), D_sw T0.1.contDiffAt 0 i.succ]
      have a5 : ⟪(rate F).P e, grad F.Y e⟫ = ∑ i : Fin 3, D 0 (fun e => F.P e i) e * (D i.succ y e + bv i) := by
        have : grad F.Y e = grad y e + bv := by rw [gy e he]; abel
        rw [this]; simp only [PiLp.inner_apply, PiLp.add_apply, rate, grad, RCLike.inner_apply, conj_trivial]; exact Finset.sum_congr rfl fun i _ => mul_comm _ _
      have a6 : ⟪F.P e, grad (D 0 fun e => φ (e 0) • y e) e⟫ = ∑ i : Fin 3, D i.succ (D 0 fun e => φ (e 0) • y e) e * F.P e i := by
        simp only [PiLp.inner_apply, grad, RCLike.inner_apply, conj_trivial]
      rw [a6, a2, a3, a5]; simp only [a4, a1, Fin.sum_univ_three]; ring
    · obtain ⟨h1, a, b, hab, h0⟩ := h
      have he' : e 0 ∉ Icc a b := fun k => he (hab k)
      have o1 : ∀ e : Event, e 0 ∉ Icc a b → φ (e 0) • y e = 0 := fun e he => by simp only [h0 _ he, zero_smul]
      have o2 : ∀ e : Event, e 0 ∉ Icc a b → φ (e 0) • ⟪bv, F.P e⟫ = 0 := fun e he => by simp only [h0 _ he, zero_smul]
      have o3 : grad (D 0 fun e => φ (e 0) • y e) e = 0 := by ext i; exact D_out (D_out o1 0) i.succ e he'
      have o4 : deriv φ (e 0) = 0 := by
        have : φ =ᶠ[𝓝 (e 0)] fun _ => 0 := by filter_upwards [isClosed_Icc.isOpen_compl.mem_nhds he'] with z hz using h0 z hz
        rw [this.deriv_eq]; simp
      rw [o3, o4, h0 _ he', D_out o2 0 e he', Finset.sum_eq_zero fun i _ => D_out (fun z hz => by simp only [D_out o1 i.succ z hz, zero_mul]) 0 e he']; simp
  simp only [key] at k
  have s1 : IntegrableOn (fun e => ∑ i : Fin 3, D 0 (fun e => D i.succ (fun e => φ (e 0) • y e) e * F.P e i) e) (slab L) := integrable_finsetSum _ fun i _ => ((Q i).D 0).ok
  have s2 : IntegrableOn (fun e => D 0 (fun e : Event => φ (e 0) • ⟪bv, F.P e⟫) e) (slab L) := (R0.D 0).ok
  have m1 : IntegrableOn (fun e => (∑ i : Fin 3, D 0 (fun e => D i.succ (fun e => φ (e 0) • y e) e * F.P e i) e) - φ (e 0) * ⟪(rate F).P e, grad F.Y e⟫) (slab L) := s1.sub i4
  have m2 : IntegrableOn (fun e => (∑ i : Fin 3, D 0 (fun e => D i.succ (fun e => φ (e 0) • y e) e * F.P e i) e) - φ (e 0) * ⟪(rate F).P e, grad F.Y e⟫ + D 0 (fun e : Event => φ (e 0) • ⟪bv, F.P e⟫) e) (slab L) := m1.add s2
  rw [integral_sub m2 i5, integral_add m1 s2, integral_sub s1 i4, integral_finsetSum _ fun i _ => ((Q i).D 0).ok, p2, R0.flow hL 0, Finset.sum_eq_zero fun i _ => (Q i).flow hL 0] at k
  linarith

/-! ### the energy -/
lemma size_ge {e : Event} (h : ‖grad F.T e‖ < 1) : ‖F.P e‖ ≤ size F e := by
  have r0 : 0 < root F e := Real.sqrt_pos.2 (room_of h)
  have r2 : root F e ^ 2 = 1 - ‖grad F.T e‖ ^ 2 := Real.sq_sqrt (room_of h).le
  unfold size
  rw [le_div_iff₀ r0]
  refine Real.le_sqrt_of_sq_le ?_
  have := abs_real_inner_le_norm (F.P e) (grad F.T e)
  have q : ⟪F.P e, grad F.T e⟫ ^ 2 ≤ (‖F.P e‖ * ‖grad F.T e‖) ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) this 2
  rw [mul_pow, r2]; nlinarith

lemma least {bv : Space} (hb : bv ≠ 0) (c : Par) (lam : ℝ) {e : Event} (h : ‖grad F.T e‖ < 1) :
    hold c ‖calm c bv‖ / 2 * ‖F.P e - calm c bv‖ ^ 2 + lam / (16 * Real.pi * c.G) * theta F e ^ 2 ≤ above c lam bv F e := by
  have h1 := W_hold c (P0 := calm c bv) (by rw [norm_calm c hb]; exact (carry_gt c (nb hb)).le) (F.P e)
  rw [w_calm c hb] at h1
  have h2 := W_mono c (size_ge h)
  unfold above cost; linarith

theorem q3 : Q3 := by
  intro c lam L bv J F hl hL hb hJ hc Ri R
  have hF : Fair J F := ⟨Ri.T, Ri.Y, Ri.P, Ri.tilts⟩
  have gT := glue_time Ri.glueT
  have near : ∀ e : Event, e 0 ∈ J → ∀ᶠ z in 𝓝 e, z 0 ∈ J := fun e he => soon hJ he
  have cC : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 (cost c lam F) e := fun e he => (cost_rate c lam ((near e he).mono fun z hz => ⟨hF.T z hz, hF.tilts z hz⟩) (hF.P e he)).1
  have cI : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 (fun e => ⟪bv, F.P e⟫) e := fun e he => contDiffAt_const.inner ℝ ((hF.P e he).of_le one_le_inf)
  have k1 := keep hL hJ hc cC (glue_cost c lam gT Ri.glueP) fun φ h => still_cost hJ hF R h
  have k2 := keep hL hJ hc cI (Ri.glueP.map fun v => ⟪bv, v⟫) fun φ h => still_flux hL hJ hF gT Ri.glueP Ri.glueY R h
  have ab : ∀ e, above c lam bv F e = cost c lam F e - ⟪bv, F.P e⟫ + (⟪bv, calm c bv⟫ - c.W ‖calm c bv‖) := fun e => by unfold above; rw [inner_sub_right]; ring
  have cA : ∀ e, e 0 ∈ J → ContinuousAt (above c lam bv F) e := fun e he => by
    rw [show above c lam bv F = fun e => cost c lam F e - ⟪bv, F.P e⟫ + (⟪bv, calm c bv⟫ - c.W ‖calm c bv‖) from funext ab]
    exact ((cC e he).continuousAt.sub (cI e he).continuousAt).add continuousAt_const
  have a : ∀ t ∈ J, ∀ t' ∈ J, ∫ x in cube L, above c lam bv F (Fin.cons t x) = ∫ x in cube L, above c lam bv F (Fin.cons t' x) := fun t ht t' ht' => by
    have s : ∀ t ∈ J, ∫ x in cube L, above c lam bv F (Fin.cons t x) = (∫ x in cube L, cost c lam F (Fin.cons t x)) - (∫ x in cube L, ⟪bv, F.P (Fin.cons t x)⟫) + ∫ _ in cube L, (⟪bv, calm c bv⟫ - c.W ‖calm c bv‖) := fun t ht => by
      have i1 := cube_ok (L := L) (fun e he => (cC e he).continuousAt) ht
      have i2 := cube_ok (L := L) (fun e he => (cI e he).continuousAt) ht
      have i3 : IntegrableOn (fun _ : Fin 3 → ℝ => ⟪bv, calm c bv⟫ - c.W ‖calm c bv‖) (cube L) := continuousOn_const.integrableOn_compact (cube_compact L)
      have i4 : IntegrableOn (fun x => cost c lam F (Fin.cons t x) - ⟪bv, F.P (Fin.cons t x)⟫) (cube L) := i1.sub i2
      simp only [ab]; rw [integral_add i4 i3, integral_sub i1 i2]
    rw [s t ht, s t' ht', k1 t ht t' ht', k2 t ht t' ht']
  have lo : ∀ e, e 0 ∈ J → hold c ‖calm c bv‖ / 2 * ‖F.P e - calm c bv‖ ^ 2 + lam / (16 * Real.pi * c.G) * theta F e ^ 2 ≤ above c lam bv F e := fun e he => least hb c lam (hF.tilts e he)
  have hp := hold_pos c hb
  have hlam : 0 ≤ lam / (16 * Real.pi * c.G) := div_nonneg hl (by have := c.hG; have := Real.pi_pos; positivity)
  have cP : ∀ e, e 0 ∈ J → ContinuousAt (fun e => ‖F.P e - calm c bv‖ ^ 2) e := fun e he => (((hF.P e he).continuousAt.sub continuousAt_const).norm).pow 2
  have cT : ∀ e, e 0 ∈ J → ContinuousAt (fun e => theta F e ^ 2) e := fun e he => by
    have q : theta F =ᶠ[𝓝 e] fun z => tq (jet F z) := (near e he).mono fun z hz => theta_eq (hF.T z hz) (hF.tilts z hz)
    exact ((ContinuousAt.comp (f := jet F) (tq_cd (j := jet F e) (hF.tilts e he)).continuousAt (jet_cd (hF.T e he) (hF.P e he)).continuousAt).congr q.symm).pow 2
  refine ⟨a, hp, lo, fun t ht t' ht' => ?_, fun t ht z e he => ?_⟩
  · rw [← a t ht t' ht', ← integral_const_mul, ← integral_const_mul]
    have i1 := (cube_ok (L := L) cP ht).const_mul (hold c ‖calm c bv‖ / 2)
    have i2 := (cube_ok (L := L) cT ht).const_mul (lam / (16 * Real.pi * c.G))
    rw [← integral_add i1 i2]
    exact setIntegral_mono_on (i1.add i2) (cube_ok (L := L) cA ht) measurableSet_Icc fun x _ => lo _ ht
  · have z' : ∫ x in cube L, above c lam bv F (Fin.cons (e 0) x) = 0 := (a _ he t ht).trans z
    have nn : ∀ e, e 0 ∈ J → 0 ≤ above c lam bv F e := fun e he => le_trans (by have := sq_nonneg (theta F e); positivity) (lo e he)
    have c0 := cube_zero hL (cube_cont (L := L) cA he) (fun x _ => nn _ he) z'
    have g : Glued L (above c lam bv F) := (glue_cost c lam gT Ri.glueP).pair Ri.glueP fun x v => x - c.W ‖calm c bv‖ - ⟪bv, v - calm c bv⟫
    have all := g.all hL (t := e 0) (fun w hw hw0 => by
      have : w = Fin.cons (e 0) (fun i : Fin 3 => w i.succ) := by rw [← hw0]; exact (Fin.cons_self_tail w).symm
      rw [this]; exact c0 _ ⟨fun i => (hw i).1, fun i => (hw i).2⟩) e rfl
    have l := lo e he
    rw [all] at l
    have p1 : 0 ≤ hold c ‖calm c bv‖ / 2 * ‖F.P e - calm c bv‖ ^ 2 := by positivity
    have p2 : 0 ≤ lam / (16 * Real.pi * c.G) * theta F e ^ 2 := mul_nonneg hlam (sq_nonneg _)
    refine ⟨?_, fun l0 => ?_⟩
    · have : hold c ‖calm c bv‖ / 2 * ‖F.P e - calm c bv‖ ^ 2 = 0 := by linarith
      have := (mul_eq_zero.1 this).resolve_left (by positivity)
      exact sub_eq_zero.1 (norm_eq_zero.1 (pow_eq_zero_iff (two_ne_zero) |>.1 this))
    · have hlam' : 0 < lam / (16 * Real.pi * c.G) := div_pos l0 (by have := c.hG; have := Real.pi_pos; positivity)
      have : lam / (16 * Real.pi * c.G) * theta F e ^ 2 = 0 := by linarith
      exact pow_eq_zero_iff (two_ne_zero) |>.1 ((mul_eq_zero.1 this).resolve_left hlam'.ne')
end
end LCC9
