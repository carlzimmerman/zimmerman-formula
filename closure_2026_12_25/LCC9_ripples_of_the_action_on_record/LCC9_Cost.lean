import LCC9_Law
import LCC9_Box
/-! What a ripple costs, as a function of the slopes of its clock and of its flux; and how the action changes to first order. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC9
open LCC1 LCC2 LCC3

/-! ### the push's energy as a function of the square of the flux -/
noncomputable def Vq (c : Par) (u : ℝ) : ℝ := c.W √u
noncomputable def Vd (c : Par) (u : ℝ) : ℝ := c.slope √u / (2 * √u)
section
variable (c : Par)
lemma low_sq {u : ℝ} (h : u < door c ^ 2) : √u ≤ door c := (Real.sqrt_le_sqrt h.le).trans (Real.sqrt_sq (door_pos c).le).le
lemma V_has (u : ℝ) : HasDerivAt (Vq c) (Vd c u) u := by
  rcases lt_or_ge u (door c ^ 2) with h | h
  · have z : Vq c =ᶠ[𝓝 u] fun _ => 0 := by filter_upwards [Iio_mem_nhds h] with x hx using W_flat c (low_sq c hx)
    have : Vd c u = 0 := by unfold Vd; rw [slope_under c (low_sq c h), zero_div]
    rw [this]; exact (hasDerivAt_const u (0 : ℝ)).congr_of_eventuallyEq z
  · have u0 : 0 < u := lt_of_lt_of_le (pow_pos (door_pos c) 2) h
    have := (c.W_deriv √u).comp u (Real.hasDerivAt_sqrt u0.ne')
    exact this.congr_deriv (by unfold Vd; ring)
lemma Vd_cont : Continuous (Vd c) := continuous_iff_continuousAt.2 fun u => by
  rcases lt_or_ge u (door c ^ 2) with h | h
  · have z : Vd c =ᶠ[𝓝 u] fun _ => 0 := by filter_upwards [Iio_mem_nhds h] with x hx; unfold Vd; rw [slope_under c (low_sq c hx), zero_div]
    exact continuousAt_const.congr z.symm
  · have u0 : 0 < u := lt_of_lt_of_le (pow_pos (door_pos c) 2) h
    have s0 : 2 * √u ≠ 0 := by have := Real.sqrt_pos.2 u0; positivity
    exact (c.slope_cont.comp Real.continuous_sqrt).continuousAt.div (continuous_const.mul Real.continuous_sqrt).continuousAt s0
lemma V_cd : ContDiff ℝ 1 (Vq c) := contDiff_one_iff_deriv.2 ⟨fun u => (V_has c u).differentiableAt, by rw [show deriv (Vq c) = Vd c from funext fun u => (V_has c u).deriv]; exact Vd_cont c⟩
end

/-! ### slopes of the clock and flux at an event -/
abbrev Jet := Space × (Fin 3 → Fin 3 → ℝ) × Space
noncomputable def jet (F : Rip) (e : Event) : Jet := (grad F.T e, fun i k => D i.succ (D k.succ F.T) e, F.P e)
noncomputable def sz (j : Jet) : ℝ := (‖j.2.2‖ ^ 2 - ⟪j.2.2, j.1⟫ ^ 2) / (1 - ‖j.1‖ ^ 2)
noncomputable def tq (j : Jet) : ℝ := (√(1 - ‖j.1‖ ^ 2))⁻¹ * (∑ i, j.2.1 i i) + ((√(1 - ‖j.1‖ ^ 2))⁻¹) ^ 3 * ∑ i, ∑ k, j.1 i * j.1 k * j.2.1 i k
noncomputable def Cst (c : Par) (lam : ℝ) (j : Jet) : ℝ := Vq c (sz j) + lam / (16 * Real.pi * c.G) * tq j ^ 2

noncomputable def l1 (i : Fin 3) : Jet →L[ℝ] ℝ := (EuclideanSpace.proj i : Space →L[ℝ] ℝ).comp (ContinuousLinearMap.fst ℝ _ _)
noncomputable def l2 (i k : Fin 3) : Jet →L[ℝ] ℝ := ((ContinuousLinearMap.proj k : (Fin 3 → ℝ) →L[ℝ] ℝ).comp (ContinuousLinearMap.proj i : (Fin 3 → Fin 3 → ℝ) →L[ℝ] (Fin 3 → ℝ))).comp ((ContinuousLinearMap.fst ℝ _ _).comp (ContinuousLinearMap.snd ℝ _ _))
noncomputable def l3 (i : Fin 3) : Jet →L[ℝ] ℝ := (EuclideanSpace.proj i : Space →L[ℝ] ℝ).comp ((ContinuousLinearMap.snd ℝ _ _).comp (ContinuousLinearMap.snd ℝ _ _))
lemma jet_ext {j j' : Jet} (h1 : ∀ i, l1 i j = l1 i j') (h2 : ∀ i k, l2 i k j = l2 i k j') (h3 : ∀ i, l3 i j = l3 i j') : j = j' :=
  Prod.ext (by ext i; exact h1 i) (Prod.ext (by funext i k; exact h2 i k) (by ext i; exact h3 i))

lemma room_of {v : Space} (h : ‖v‖ < 1) : 0 < 1 - ‖v‖ ^ 2 := by nlinarith [norm_nonneg v]
lemma sz_cd {j : Jet} (h : ‖j.1‖ < 1) : ContDiffAt ℝ 1 sz j := by
  have p : ContDiff ℝ 1 fun j : Jet => j.2.2 := contDiff_snd.comp contDiff_snd
  have a : ContDiff ℝ 1 fun j : Jet => ‖j.2.2‖ ^ 2 - ⟪j.2.2, j.1⟫ ^ 2 := (p.norm_sq ℝ).sub ((p.inner ℝ contDiff_fst).pow 2)
  have b : ContDiff ℝ 1 fun j : Jet => 1 - ‖j.1‖ ^ 2 := contDiff_const.sub (contDiff_fst.norm_sq ℝ)
  exact a.contDiffAt.div b.contDiffAt (room_of h).ne'
lemma tq_cd {j : Jet} (h : ‖j.1‖ < 1) : ContDiffAt ℝ 1 tq j := by
  have b : ContDiff ℝ 1 fun j : Jet => 1 - ‖j.1‖ ^ 2 := contDiff_const.sub (contDiff_fst.norm_sq ℝ)
  have r : ContDiffAt ℝ 1 (fun j : Jet => (√(1 - ‖j.1‖ ^ 2))⁻¹) j := (b.contDiffAt.sqrt (room_of h).ne').inv (Real.sqrt_pos.2 (room_of h)).ne'
  have s1 : ContDiff ℝ 1 fun j : Jet => ∑ i, j.2.1 i i := ContDiff.sum fun i _ => (l2 i i).contDiff
  have s2 : ContDiff ℝ 1 fun j : Jet => ∑ i, ∑ k, j.1 i * j.1 k * j.2.1 i k := ContDiff.sum fun i _ => ContDiff.sum fun k _ => ((l1 i).contDiff.mul (l1 k).contDiff).mul (l2 i k).contDiff
  exact (r.mul s1.contDiffAt).add ((r.pow 3).mul s2.contDiffAt)
lemma Cst_cd (c : Par) (lam : ℝ) {j : Jet} (h : ‖j.1‖ < 1) : ContDiffAt ℝ 1 (Cst c lam) j :=
  ((V_cd c).contDiffAt.comp j (sz_cd h)).add (contDiffAt_const.mul ((tq_cd h).pow 2))

section
variable {F : Rip} {e : Event}
lemma cdD {f : Event → ℝ} (h : ContDiffAt ℝ ∞ f e) (c : Fin 4) : ContDiffAt ℝ ∞ (D c f) e := (h.fderiv_right (m := ∞) (by simp)).clm_apply contDiffAt_const
lemma grad_cd {f : Event → ℝ} (h : ContDiffAt ℝ ∞ f e) : ContDiffAt ℝ ∞ (grad f) e := contDiffAt_euclidean.2 fun i => cdD h i.succ
lemma jet_cd (hT : ContDiffAt ℝ ∞ F.T e) (hP : ContDiffAt ℝ ∞ F.P e) : ContDiffAt ℝ ∞ (jet F) e :=
  (grad_cd hT).prodMk ((contDiffAt_pi.2 fun i => contDiffAt_pi.2 fun k => cdD (cdD hT _) _).prodMk hP)

lemma root_D (hT : ContDiffAt ℝ ∞ F.T e) (h : ‖grad F.T e‖ < 1) (c : Fin 4) :
    DifferentiableAt ℝ (root F) e ∧ D c (root F) e = -((root F e)⁻¹ * ∑ k : Fin 3, D k.succ F.T e * D c (D k.succ F.T) e) := by
  have dD : ∀ c, DifferentiableAt ℝ (D c F.T) e := fun c => (cdD hT c).differentiableAt (by simp)
  have gs : ∀ z, ‖grad F.T z‖ ^ 2 = D (0 : Fin 3).succ F.T z * D (0 : Fin 3).succ F.T z + D (1 : Fin 3).succ F.T z * D (1 : Fin 3).succ F.T z + D (2 : Fin 3).succ F.T z * D (2 : Fin 3).succ F.T z := fun z => by
    rw [EuclideanSpace.norm_sq_eq, Fin.sum_univ_three]; simp only [grad, Real.norm_eq_abs, sq_abs]; simp only [sq]
  have a := ((((dD (0 : Fin 3).succ).hasFDerivAt.fun_mul (dD (0 : Fin 3).succ).hasFDerivAt).fun_add ((dD (1 : Fin 3).succ).hasFDerivAt.fun_mul (dD (1 : Fin 3).succ).hasFDerivAt)).fun_add ((dD (2 : Fin 3).succ).hasFDerivAt.fun_mul (dD (2 : Fin 3).succ).hasFDerivAt)).const_sub 1
  have e1 : root F = fun z => √(1 - (D (0 : Fin 3).succ F.T z * D (0 : Fin 3).succ F.T z + D (1 : Fin 3).succ F.T z * D (1 : Fin 3).succ F.T z + D (2 : Fin 3).succ F.T z * D (2 : Fin 3).succ F.T z)) := funext fun z => by unfold root; rw [gs]
  have b := a.sqrt (by rw [← gs]; exact (room_of h).ne')
  have e2 := congrFun e1 e
  rw [← e2, ← e1] at b
  refine ⟨b.differentiableAt, ?_⟩
  rw [show D c (root F) e = fderiv ℝ (root F) e (Pi.single c 1) from rfl, b.fderiv, Fin.sum_univ_three]
  have r0 : root F e ≠ 0 := (Real.sqrt_pos.2 (room_of h)).ne'
  simp [D]; field_simp; ring

lemma theta_eq (hT : ContDiffAt ℝ ∞ F.T e) (h : ‖grad F.T e‖ < 1) : theta F e = tq (jet F e) := by
  have r0 : root F e ≠ 0 := (Real.sqrt_pos.2 (room_of h)).ne'
  have dD : ∀ c, DifferentiableAt ℝ (D c F.T) e := fun c => (cdD hT c).differentiableAt (by simp)
  have k : ∀ i : Fin 3, D i.succ (fun z => (root F z)⁻¹ * D i.succ F.T z) e
      = (root F e)⁻¹ * D i.succ (D i.succ F.T) e + ((root F e)⁻¹) ^ 3 * ∑ k : Fin 3, D i.succ F.T e * D k.succ F.T e * D i.succ (D k.succ F.T) e := fun i => by
    obtain ⟨d, v⟩ := root_D hT h i.succ
    have q := HasFDerivAt.comp e (hasDerivAt_inv r0).hasFDerivAt d.hasFDerivAt
    have q' : D i.succ (fun z => (root F z)⁻¹) e = -(D i.succ (root F) e) / root F e ^ 2 := by
      have e1 : (fun z => (root F z)⁻¹) = (fun x => x⁻¹) ∘ root F := rfl
      unfold D; rw [e1, q.fderiv]; simp; field_simp
    rw [D_mul (show DifferentiableAt ℝ (fun z => (root F z)⁻¹) e from d.inv r0) (dD i.succ), q', v, Fin.sum_univ_three, Fin.sum_univ_three]
    first | (field_simp; done) | (field_simp; ring)
  have : theta F e = ∑ i : Fin 3, D i.succ (fun z => (root F z)⁻¹ * D i.succ F.T z) e := rfl
  rw [this, Finset.sum_congr rfl fun i _ => k i, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]; rfl

lemma size_eq (h : ‖grad F.T e‖ < 1) : size F e = √(sz (jet F e)) := by
  have r0 : 0 < root F e := Real.sqrt_pos.2 (room_of h)
  have r2 : root F e ^ 2 = 1 - ‖grad F.T e‖ ^ 2 := Real.sq_sqrt (room_of h).le
  unfold size sz jet; simp only
  rw [← r2, Real.sqrt_div' _ (sq_nonneg _), Real.sqrt_sq r0.le]

lemma cost_eq (c : Par) (lam : ℝ) (hT : ContDiffAt ℝ ∞ F.T e) (h : ‖grad F.T e‖ < 1) : cost c lam F e = Cst c lam (jet F e) := by
  unfold cost Cst Vq; rw [theta_eq hT h, size_eq h]

/-- the rate of the ripple -/
noncomputable def rate (F : Rip) : Rip := ⟨D 0 F.T, D 0 F.Y, fun e => WithLp.toLp 2 fun i => D 0 (fun z => F.P z i) e⟩

lemma D_sw {f : Event → ℝ} (h : ContDiffAt ℝ ∞ f e) (c d : Fin 4) : D c (D d f) e = D d (D c f) e := by
  have k : ∀ d, D d f = fun x => fderiv ℝ f x (Pi.single d 1) := fun d => rfl
  have h2 : DifferentiableAt ℝ (fderiv ℝ f) e := (h.fderiv_right (m := 1) (by simp)).differentiableAt (by simp)
  have s : ∀ c d, D c (D d f) e = fderiv ℝ (fderiv ℝ f) e (Pi.single c 1) (Pi.single d 1) := fun c d => by
    rw [k d]; unfold D
    rw [(h2.hasFDerivAt.clm_apply (hasFDerivAt_const (Pi.single d (1 : ℝ) : Event) e)).fderiv]; simp
  rw [s, s]
  exact (h.isSymmSndFDerivAt (by simp)) _ _

lemma near_two {f : Event → ℝ} (h : ContDiffAt ℝ ∞ f e) : ∀ᶠ z in 𝓝 e, ContDiffAt ℝ 2 f z := (h.of_le two_le_inf).eventually (by simp)
lemma D_sw2 {f : Event → ℝ} (h : ContDiffAt ℝ 2 f e) (c d : Fin 4) : D c (D d f) e = D d (D c f) e := by
  have k : ∀ d, D d f = fun x => fderiv ℝ f x (Pi.single d 1) := fun d => rfl
  have h2 : DifferentiableAt ℝ (fderiv ℝ f) e := (h.fderiv_right (m := 1) (by norm_num)).differentiableAt (by simp)
  have s : ∀ c d, D c (D d f) e = fderiv ℝ (fderiv ℝ f) e (Pi.single c 1) (Pi.single d 1) := fun c d => by
    rw [k d]; unfold D
    rw [(h2.hasFDerivAt.clm_apply (hasFDerivAt_const (Pi.single d (1 : ℝ) : Event) e)).fderiv]; simp
  rw [s, s]
  exact (h.isSymmSndFDerivAt (by simp)) _ _

lemma jet_rate (hT : ContDiffAt ℝ ∞ F.T e) (hP : ContDiffAt ℝ ∞ F.P e) : fderiv ℝ (jet F) e (Pi.single 0 1) = jet (rate F) e := by
  have d := (jet_cd hT hP).differentiableAt (by simp)
  have k : ∀ l : Jet →L[ℝ] ℝ, l (fderiv ℝ (jet F) e (Pi.single 0 1)) = fderiv ℝ (fun z => l (jet F z)) e (Pi.single 0 1) := fun l => by
    have q : HasFDerivAt (fun z => l (jet F z)) (l.comp (fderiv ℝ (jet F) e)) e := l.hasFDerivAt.comp e d.hasFDerivAt
    rw [q.fderiv]; rfl
  refine jet_ext (fun i => ?_) (fun i k' => ?_) fun i => ?_
  · rw [k]; exact D_sw hT 0 i.succ
  · rw [k]
    show D 0 (D i.succ (D k'.succ F.T)) e = D i.succ (D k'.succ (D 0 F.T)) e
    rw [D_sw (cdD hT _) 0 i.succ]
    unfold D; congr 1
    exact Filter.EventuallyEq.fderiv_eq ((near_two hT).mono fun z hz => D_sw2 hz 0 k'.succ)
  · rw [k]; rfl

/-- the cost changes at the rate of the ripple -/
lemma cost_rate (c : Par) (lam : ℝ) (hT : ∀ᶠ z in 𝓝 e, ContDiffAt ℝ ∞ F.T z ∧ ‖grad F.T z‖ < 1) (hP : ContDiffAt ℝ ∞ F.P e) :
    ContDiffAt ℝ 1 (cost c lam F) e ∧ D 0 (cost c lam F) e = fderiv ℝ (Cst c lam) (jet F e) (jet (rate F) e) := by
  obtain ⟨t1, t2⟩ := hT.self_of_nhds
  have eq : cost c lam F =ᶠ[𝓝 e] fun z => Cst c lam (jet F z) := hT.mono fun z hz => cost_eq c lam hz.1 hz.2
  have a := Cst_cd c lam (j := jet F e) t2
  have b := (jet_cd t1 hP).of_le one_le_inf
  refine ⟨(a.comp e b).congr_of_eventuallyEq eq, ?_⟩
  have q : HasFDerivAt (fun z => Cst c lam (jet F z)) ((fderiv ℝ (Cst c lam) (jet F e)).comp (fderiv ℝ (jet F) e)) e := (a.differentiableAt (by simp)).hasFDerivAt.comp e (b.differentiableAt (by simp)).hasFDerivAt
  unfold D; rw [eq.fderiv_eq, q.fderiv,
    ContinuousLinearMap.comp_apply, jet_rate t1 hP]

/-- r times G on top of F -/
noncomputable def plus (F G : Rip) (r : ℝ) : Rip := ⟨fun e => F.T e + r * G.T e, fun e => F.Y e + r * G.Y e, fun e => F.P e + r • G.P e⟩
lemma D_plus {f g : Event → ℝ} (hf : DifferentiableAt ℝ f e) (hg : DifferentiableAt ℝ g e) (r : ℝ) (c : Fin 4) : D c (fun z => f z + r * g z) e = D c f e + r * D c g e := by
  unfold D; rw [(hf.hasFDerivAt.fun_add (hg.hasFDerivAt.const_mul r)).fderiv]; rfl
lemma grad_plus {f g : Event → ℝ} (hf : DifferentiableAt ℝ f e) (hg : DifferentiableAt ℝ g e) (r : ℝ) : grad (fun z => f z + r * g z) e = grad f e + r • grad g e := by
  ext i; simp only [grad, D_plus hf hg]; rfl
lemma jet_plus {G : Rip} (hT : ContDiffAt ℝ ∞ F.T e) (gT : ContDiffAt ℝ ∞ G.T e) (r : ℝ) : jet (plus F G r) e = jet F e + r • jet G e := by
  have a : ∀ k, D k (fun z => F.T z + r * G.T z) =ᶠ[𝓝 e] fun z => D k F.T z + r * D k G.T z := fun k =>
    ((near_two hT).and (near_two gT)).mono fun z hz => D_plus (hz.1.differentiableAt (by simp)) (hz.2.differentiableAt (by simp)) r k
  refine Prod.ext (grad_plus (hT.differentiableAt (by simp)) (gT.differentiableAt (by simp)) r) (Prod.ext ?_ rfl)
  funext i k
  show D i.succ (D k.succ fun z => F.T z + r * G.T z) e = D i.succ (D k.succ F.T) e + r * D i.succ (D k.succ G.T) e
  rw [← D_plus ((cdD hT _).differentiableAt (by simp)) ((cdD gT _).differentiableAt (by simp))]
  show fderiv ℝ (D k.succ fun z => F.T z + r * G.T z) e _ = fderiv ℝ (fun z => D k.succ F.T z + r * D k.succ G.T z) e _
  rw [Filter.EventuallyEq.fderiv_eq (a k.succ)]
end

/-! ### the change of the action to first order -/
/-- a ripple smooth at the times J, the slices tilted less than light -/
structure Fair (J : Set ℝ) (F : Rip) : Prop where
  T : Fine J F.T
  Y : Fine J F.Y
  P : Fine J F.P
  tilts : ∀ e, e 0 ∈ J → ‖grad F.T e‖ < 1
/-- a change, smooth, there from a to b only -/
structure Brief (a b : ℝ) (G : Rip) : Prop where
  T : ContDiff ℝ ∞ G.T
  Y : ContDiff ℝ ∞ G.Y
  P : ContDiff ℝ ∞ G.P
  outT : ∀ e, e 0 ∉ Icc a b → G.T e = 0
  outY : ∀ e, e 0 ∉ Icc a b → G.Y e = 0
  outP : ∀ e, e 0 ∉ Icc a b → G.P e = 0

noncomputable def first (c : Par) (lam : ℝ) (F G : Rip) (e : Event) : ℝ :=
  ⟪G.P e, grad F.Y e⟫ + ⟪F.P e, grad G.Y e⟫ - D 0 G.T e * cost c lam F e - D 0 F.T e * fderiv ℝ (Cst c lam) (jet F e) (jet G e)

abbrev Dat := (ℝ × ℝ) × (Space × Space) × (Jet × Jet)
noncomputable def dat (F G : Rip) (e : Event) : Dat := ((D 0 F.T e, D 0 G.T e), (grad F.Y e, grad G.Y e), (jet F e, jet G e))
noncomputable def gg (c : Par) (lam : ℝ) (p : ℝ × Dat) : ℝ :=
  ⟪p.2.2.2.1.2.2 + p.1 • p.2.2.2.2.2.2, p.2.2.1.1 + p.1 • p.2.2.1.2⟫ - (p.2.1.1 + p.1 * p.2.1.2) * Cst c lam (p.2.2.2.1 + p.1 • p.2.2.2.2)

section
variable {J : Set ℝ} {L a b : ℝ} {F G : Rip} {c : Par} {lam : ℝ}

lemma line {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (A B : E) : HasDerivAt (fun s : ℝ => A + s • B) B 0 := by
  simpa using ((hasDerivAt_id (0 : ℝ)).smul_const B).const_add A
lemma gg_line {e : Event} (hT : ContDiffAt ℝ ∞ F.T e) (ht : ‖grad F.T e‖ < 1) : HasDerivAt (fun s : ℝ => gg c lam (s, dat F G e)) (first c lam F G e) 0 := by
  have a3 : HasDerivAt (fun s : ℝ => D 0 F.T e + s * D 0 G.T e) (D 0 G.T e) 0 := line _ _
  have z : jet F e + (0 : ℝ) • jet G e = jet F e := by rw [zero_smul, add_zero]
  have a5 : HasFDerivAt (Cst c lam) (fderiv ℝ (Cst c lam) (jet F e)) (jet F e + (0 : ℝ) • jet G e) := by
    have k : ContDiffAt ℝ 1 (Cst c lam) (jet F e) := Cst_cd c lam (j := jet F e) ht
    rw [z]; exact (k.differentiableAt (by simp)).hasFDerivAt
  have a6 := a5.comp_hasDerivAt (0 : ℝ) (line (jet F e) (jet G e))
  refine (((line (F.P e) (G.P e)).inner ℝ (line (grad F.Y e) (grad G.Y e))).fun_sub (a3.fun_mul a6)).congr_deriv ?_
  simp only [Function.comp_apply, z]
  rw [← cost_eq c lam hT ht]
  simp only [zero_smul, add_zero, zero_mul]; unfold first; ring

lemma out_same (hG : Brief a b G) {e : Event} (he : e 0 ∉ Icc a b) (rc : Space → ℝ) (r : ℝ) : act c lam rc (plus F G r) e = act c lam rc F e := by
  have o : ∀ᶠ z : Event in 𝓝 e, z 0 ∉ Icc a b := ((continuous_apply (0 : Fin 4)).continuousAt (x := e)).eventually ((isClosed_Icc (a := a) (b := b)).isOpen_compl.mem_nhds he)
  have t : (plus F G r).T =ᶠ[𝓝 e] F.T := by filter_upwards [o] with z hz; show F.T z + r * G.T z = _; rw [hG.outT z hz, mul_zero, add_zero]
  have y : (plus F G r).Y =ᶠ[𝓝 e] F.Y := by filter_upwards [o] with z hz; show F.Y z + r * G.Y z = _; rw [hG.outY z hz, mul_zero, add_zero]
  have p : (plus F G r).P =ᶠ[𝓝 e] F.P := by filter_upwards [o] with z hz; show F.P z + r • G.P z = _; rw [hG.outP z hz, smul_zero, add_zero]
  have gt : grad (plus F G r).T =ᶠ[𝓝 e] grad F.T := t.eventuallyEq_nhds.mono fun z hz => by ext i; simp only [grad]; unfold D; rw [hz.fderiv_eq]
  have gy : grad (plus F G r).Y e = grad F.Y e := by ext i; simp only [grad]; unfold D; rw [y.fderiv_eq]
  have rt : root (plus F G r) =ᶠ[𝓝 e] root F := gt.mono fun z hz => by unfold root; rw [hz]
  have th : theta (plus F G r) e = theta F e := by
    unfold theta spread; refine Finset.sum_congr rfl fun i _ => ?_
    have k : (fun z => ((root (plus F G r) z)⁻¹ • grad (plus F G r).T z) i) =ᶠ[𝓝 e] fun z => ((root F z)⁻¹ • grad F.T z) i := by
      filter_upwards [gt, rt] with z h1 h2; rw [h1, h2]
    show fderiv ℝ (fun z => ((root (plus F G r) z)⁻¹ • grad (plus F G r).T z) i) e _ = fderiv ℝ (fun z => ((root F z)⁻¹ • grad F.T z) i) e _
    rw [k.fderiv_eq]
  have sz : size (plus F G r) e = size F e := by unfold size; rw [p.self_of_nhds, gt.self_of_nhds, rt.self_of_nhds]
  have t0 : D 0 (plus F G r).T e = D 0 F.T e := by unfold D; rw [t.fderiv_eq]
  unfold act cost; rw [th, sz, t0, gy, p.self_of_nhds, y.self_of_nhds]
end
end LCC9
