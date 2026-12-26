import LCC12_Slice
import LCC12_Helper
import LCC3_Expand
import LCC4_Weak
/-! E7 and E8: the expanding universe in the action on record, and its history. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC12
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6

/-- the helper's part of the action, per coordinate volume and time -/
noncomputable def part (G : ℝ) (g : Event → Tab) (L : Event → Space) (e : Event) : ℝ :=
  vol (g e) * (4 * Theta (g e) (slopes g e) * LCC11.lift g L e - 6 * LCC11.lift g L e ^ 2) / (16 * Real.pi * G)
/-- what the push that falls with the charge adds -/
noncomputable def falls {k : ℕ} (F : World k) (e : Event) : ℝ := vol (F.g e) * (F.y e * LCC9.lift F.g (F.P e) e + F.kap e * LCC9.lift F.g (F.Q e) e)

section
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {T : Set ℝ}

lemma law_same (h : w.lam = 0) : { w with lam := 0 } = w := by cases w; simp only at h; subst h; rfl

lemma dens_parts (h : w.lam = 0) (F : World k) (L : Event → Space) (e : Event) : LCC11.dens w K F L e = LCC3.dens w K F e + falls F e + part w.c.G F.g L e := by
  have : LCC11.dens w K F L e = LCC9.dens { w with lam := 0 } K F e + part w.c.G F.g L e := rfl
  rw [this, law_same h]; rfl

lemma part_near {G : ℝ} {g g' : Event → Tab} {L L' : Event → Space} {e : Event} (h : g' =ᶠ[𝓝 e] g) (h' : L' =ᶠ[𝓝 e] L) : part G g' L' e = part G g L e := by
  have a := h.self_of_nhds
  have b : slopes g' e = slopes g e := by
    funext c i j; unfold slopes D
    have : (fun z => g' z i j) =ᶠ[𝓝 e] fun z => g z i j := h.mono fun z hz => by simp only [hz]
    rw [this.fderiv_eq]
  have c : LCC4.div L' e = LCC4.div L e := by
    unfold LCC4.div D
    refine Finset.sum_congr rfl fun i _ => ?_
    have : (fun z => L' z i) =ᶠ[𝓝 e] fun z => L z i := h'.mono fun z hz => by simp only [hz]
    rw [this.fderiv_eq]
  have d : LCC9.spread L' e = LCC9.spread L e := c
  unfold part LCC11.lift
  rw [a, b, d]

lemma part_still {G : ℝ} {g : Event → Tab} {L : Event → Space} {e : Event} (h : LCC4.div L e = 0) : part G g L e = 0 := by
  have d : LCC9.spread L e = 0 := h
  unfold part LCC11.lift
  rw [d]; simp

/-- where a change of a field is outside the times T it is nothing at all, nearby too -/
lemma off {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {V : Event → E} (h : Bump T V) {e : Event} (he : e 0 ∉ T) : V =ᶠ[𝓝 e] fun _ => 0 := by
  filter_upwards [(isClosed_tsupport V).isOpen_compl.mem_nhds fun z => he (h.2.2 e z)] with y hy using image_eq_zero_of_notMem_tsupport hy

/-- a change that neither the falling push nor the helper feels -/
lemma change_same (h : w.lam = 0) {F F' : World k} {L : Event → Space} (a : ∀ e, falls F e = 0) (a' : ∀ e, falls F' e = 0) (b : ∀ e, part w.c.G F'.g L e = part w.c.G F.g L e) :
    change w K F L F' L = LCC3.change w K F F' := by
  unfold change LCC3.change
  refine integral_congr_ae (ae_of_all _ fun e => ?_)
  change LCC11.dens w K F' L e - LCC11.dens w K F L e = _
  rw [dens_parts h, dens_parts h, a, a', b]; ring

variable {N a y nu kap mu : ℝ → ℝ}

lemma falls_zero {F : World k} (hP : F.P = fun _ => 0) (hQ : F.Q = fun _ => 0) (e : Event) : falls F e = 0 := by
  unfold falls; rw [hP, hQ]
  change vol (F.g e) * (F.y e * LCC9.lift F.g 0 e + F.kap e * LCC9.lift F.g 0 e) = 0
  rw [LCC9.lift_zero]; ring

/-- the clock's rate is the same all over a uniform slice -/
lemma lift_even (V : Space) (e : Event) : LCC9.lift (fun e => even (N (e 0)) (a (e 0))) V e = 0 := by
  have : along V (fun z : Event => lapse (even (N (z 0)) (a (z 0)))) e = 0 := by
    unfold along
    exact Finset.sum_eq_zero fun i _ => by rw [timeline (fun t => lapse (even (N t) (a t)))]; ring
  unfold LCC9.lift; rw [this, zero_div]

lemma part_even (hF : Fine T N a) (G : ℝ) (L : Event → Space) {e : Event} (he : e 0 ∈ T) :
    part G (fun e => even (N (e 0)) (a (e 0))) L e = (12 * rate N a (e 0) * LCC4.div L e - 6 * LCC4.div L e ^ 2 / (N (e 0) * a (e 0) ^ 3)) / (16 * Real.pi * G) := by
  have pN := hF.N0 _ he
  have pa := hF.a0 _ he
  have r := root_lapse (even_neg pN pa) (even_i00 pN pa)
  have v := even_vol pN pa
  have d : LCC9.spread L e = LCC4.div L e := rfl
  unfold part LCC11.lift
  rw [r, v, d, even_slopes (hF.dN he) (hF.da he), theta_even pN pa]
  unfold rate
  have := pN.ne'; have := pa.ne'
  field_simp; ring
end

/-- small changes of the helper -/
lemma div_add {L V : Event → Space} {e : Event} (hL : DifferentiableAt ℝ L e) (hV : DifferentiableAt ℝ V e) (s : ℝ) : LCC4.div (fun z => L z + s • V z) e = LCC4.div L e + s * LCC4.div V e := by
  unfold LCC4.div
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  have e1 : (fun z => (L z + s • V z) i) = fun z => L z i + s * V z i := funext fun z => by simp
  have a := ((differentiableAt_piLp 2).1 hL i).hasFDerivAt
  have b := ((differentiableAt_piLp 2).1 hV i).hasFDerivAt
  unfold D
  rw [e1, (a.fun_add (b.const_mul s)).fderiv]; simp

section
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {T : Set ℝ} {N a y nu kap mu : ℝ → ℝ} {L : Event → Space}

lemma div_bump {V : Event → Space} (h : Bump T V) : Continuous (LCC4.div V) ∧ HasCompactSupport (LCC4.div V) ∧ ∀ e ∉ tsupport V, LCC4.div V e = 0 := by
  have c : ∀ i : Fin 3, ContDiff ℝ ∞ fun z => V z i := fun i => (contDiff_piLp 2).1 h.1 i
  have z : ∀ e ∉ tsupport V, LCC4.div V e = 0 := fun e he => by
    have o : V =ᶠ[𝓝 e] fun _ => 0 := by
      filter_upwards [(isClosed_tsupport V).isOpen_compl.mem_nhds he] with y hy using image_eq_zero_of_notMem_tsupport hy
    unfold LCC4.div D
    refine Finset.sum_eq_zero fun i _ => ?_
    have : (fun z => V z i) =ᶠ[𝓝 e] fun _ => 0 := o.mono fun z hz => by simp only [hz]; rfl
    rw [this.fderiv_eq]; simp
  refine ⟨continuous_finsetSum _ fun i _ => ((c i).continuous_fderiv (by simp)).clm_apply continuous_const, HasCompactSupport.intro h.2.1.isCompact z, z⟩

/-- how the action begins to change when the helper is changed on a uniform universe -/
lemma helper_even (h : w.lam = 0) (hT : IsOpen T) (hF : Fine T N a) (hL : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ L e) {V : Event → Space} (hV : Bump T V) :
    HasDerivAt (fun s : ℝ => change w K (uniform k N a y nu kap mu) L (uniform k N a y nu kap mu) fun e => L e + s • V e)
      (-(3 / (4 * Real.pi * w.c.G)) * ∫ e, LCC4.div L e / (N (e 0) * a (e 0) ^ 3) * LCC4.div V e) 0 := by
  have G := w.c.hG
  have pi := Real.pi_pos
  obtain ⟨cN, ca, -, -, cr⟩ := cont_all hF
  obtain ⟨cV, sV, zV⟩ := div_bump hV
  have dV := hV.1.differentiable (by simp)
  have dvL : ContinuousOn (LCC4.div L) {e | e 0 ∈ T} := fun e he => by
    have : ContDiffAt ℝ ∞ (LCC4.div L) e := ContDiffAt.sum fun i _ => cd_D ((contDiffAt_piLp 2).1 (hL e he) i) i.succ
    exact this.continuousAt.continuousWithinAt
  have v0 : ∀ e : Event, e 0 ∈ T → N (e 0) * a (e 0) ^ 3 ≠ 0 := fun e he => (mul_pos (hF.N0 _ he) (pow_pos (hF.a0 _ he) 3)).ne'
  have tc : ∀ {φ : ℝ → ℝ}, ContinuousOn φ T → ContinuousOn (fun e : Event => φ (e 0)) {e | e 0 ∈ T} := fun h => h.comp (continuous_apply 0).continuousOn fun e he => he
  have cv : ContinuousOn (fun e : Event => N (e 0) * a (e 0) ^ 3) {e | e 0 ∈ T} := (tc cN).mul ((tc ca).pow 3)
  have U : IsOpen {e : Event | e 0 ∈ T} := hT.preimage (continuous_apply 0)
  -- a continuous function on the slab times the spreading of V can be summed over all events
  have int : ∀ {φ : Event → ℝ}, ContinuousOn φ {e | e 0 ∈ T} → Integrable fun e => φ e * LCC4.div V e := fun {φ} hφ => by
    have z : ∀ e, e ∉ tsupport V → φ e * LCC4.div V e = 0 := fun e he => by rw [zV e he, mul_zero]
    refine Continuous.integrable_of_hasCompactSupport ?_ (HasCompactSupport.intro hV.2.1.isCompact z)
    refine continuous_iff_continuousAt.2 fun e => ?_
    by_cases he : e ∈ tsupport V
    · exact (hφ.continuousAt (U.mem_nhds (hV.2.2 e he))).mul cV.continuousAt
    · refine continuousAt_const.congr (f := fun _ => (0 : ℝ)) ?_
      filter_upwards [(isClosed_tsupport V).isOpen_compl.mem_nhds he] with z' hz using (z z' hz).symm
  have i0 : Integrable (fun e => rate N a (e 0) * LCC4.div V e) ∧ ∫ e, rate N a (e 0) * LCC4.div V e = 0 := by
    have c : ∀ i : Fin 3, Bump T fun z => V z i := fun i => ⟨(contDiff_piLp 2).1 hV.1 i, hV.2.1.comp_left (g := fun v : Space => v i) rfl, fun e he => hV.2.2 e (tsupport_comp_subset (g := fun v : Space => v i) rfl V he)⟩
    have s := fun i => no_side cr (c i) i
    have e1 : (fun e => rate N a (e 0) * LCC4.div V e) = fun e => ∑ i : Fin 3, rate N a (e 0) * D i.succ (fun z => V z i) e := funext fun e => by unfold LCC4.div; rw [Finset.mul_sum]
    rw [e1]
    exact ⟨integrable_finsetSum _ fun i _ => (s i).1, by rw [integral_finsetSum _ fun i _ => (s i).1]; exact Finset.sum_eq_zero fun i _ => (s i).2⟩
  have i1 := int (φ := fun e => LCC4.div L e / (N (e 0) * a (e 0) ^ 3)) (dvL.div cv v0)
  have i2 := int (φ := fun e => LCC4.div V e / (N (e 0) * a (e 0) ^ 3)) (cV.continuousOn.div cv v0)
  have e : ∀ (s : ℝ) e, LCC11.dens w K (uniform k N a y nu kap mu) (fun e => L e + s • V e) e - LCC11.dens w K (uniform k N a y nu kap mu) L e =
      s * (3 / (4 * Real.pi * w.c.G) * (rate N a (e 0) * LCC4.div V e) + -(3 / (4 * Real.pi * w.c.G)) * (LCC4.div L e / (N (e 0) * a (e 0) ^ 3) * LCC4.div V e))
        + s ^ 2 * (-(3 / (8 * Real.pi * w.c.G)) * (LCC4.div V e / (N (e 0) * a (e 0) ^ 3) * LCC4.div V e)) := fun s e => by
    rw [dens_parts h, dens_parts h, add_sub_add_left_eq_sub]
    by_cases he : e 0 ∈ T
    · have := v0 e he
      change part w.c.G (fun e => even (N (e 0)) (a (e 0))) _ e - part w.c.G (fun e => even (N (e 0)) (a (e 0))) _ e = _
      rw [part_even hF _ _ he, part_even hF _ _ he, div_add ((hL e he).differentiableAt (by simp)) (dV e)]
      generalize N (e 0) * a (e 0) ^ 3 = v at this ⊢
      field_simp; ring
    · have o := off hV he
      have : (fun z => L z + s • V z) =ᶠ[𝓝 e] L := o.mono fun z hz => by simp only [hz, smul_zero, add_zero]
      rw [part_near EventuallyEq.rfl this, zV e fun z => he (hV.2.2 e z)]; ring
  have e2 : (fun s : ℝ => change w K (uniform k N a y nu kap mu) L (uniform k N a y nu kap mu) fun e => L e + s • V e) = fun s =>
      s * (-(3 / (4 * Real.pi * w.c.G)) * ∫ e, LCC4.div L e / (N (e 0) * a (e 0) ^ 3) * LCC4.div V e) + s ^ 2 * (-(3 / (8 * Real.pi * w.c.G)) * ∫ e, LCC4.div V e / (N (e 0) * a (e 0) ^ 3) * LCC4.div V e) := funext fun s => by
    unfold change
    simp only [e]
    have j0 : Integrable fun e => 3 / (4 * Real.pi * w.c.G) * (rate N a (e 0) * LCC4.div V e) := i0.1.const_mul _
    have j1 : Integrable fun e => -(3 / (4 * Real.pi * w.c.G)) * (LCC4.div L e / (N (e 0) * a (e 0) ^ 3) * LCC4.div V e) := i1.const_mul _
    have j2 : Integrable fun e => s ^ 2 * (-(3 / (8 * Real.pi * w.c.G)) * (LCC4.div V e / (N (e 0) * a (e 0) ^ 3) * LCC4.div V e)) := (i2.const_mul _).const_mul _
    have j3 : Integrable fun e => s * (3 / (4 * Real.pi * w.c.G) * (rate N a (e 0) * LCC4.div V e) + -(3 / (4 * Real.pi * w.c.G)) * (LCC4.div L e / (N (e 0) * a (e 0) ^ 3) * LCC4.div V e)) := (j0.add j1).const_mul _
    rw [integral_add j3 j2, integral_const_mul, integral_const_mul, integral_add j0 j1, integral_const_mul, integral_const_mul, integral_const_mul, i0.2, mul_zero, zero_add]
  rw [e2]; exact start _ _

/-- the helper's own equation in a uniform universe -/
lemma helper_iff (h : w.lam = 0) (hT : IsOpen T) (hF : Fine T N a) (hL : Held T L) :
    (∀ V : Event → Space, Bump T V → HasDerivAt (fun s : ℝ => change w K (uniform k N a y nu kap mu) L (uniform k N a y nu kap mu) fun e => L e + s • V e) 0 0) ↔ ∀ e, e 0 ∈ T → LCC4.div L e = 0 := by
  have G := w.c.hG
  have pi := Real.pi_pos
  constructor
  · intro H
    have v0 : ∀ e : Event, e 0 ∈ T → N (e 0) * a (e 0) ^ 3 ≠ 0 := fun e he => (mul_pos (hF.N0 _ he) (pow_pos (hF.a0 _ he) 3)).ne'
    have dvL : ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 (LCC4.div L) e := fun e he => by
      have : ContDiffAt ℝ ∞ (LCC4.div L) e := ContDiffAt.sum fun i _ => cd_D ((contDiffAt_piLp 2).1 (hL.smooth e he) i) i.succ
      exact this.of_le (by simp)
    have cq : ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 (fun e => LCC4.div L e / (N (e 0) * a (e 0) ^ 3)) e := fun e he =>
      (dvL e he).div ((time_cd (hF.N1 _ he)).mul ((time_cd ((hF.a2 _ he).of_le (by norm_num))).pow 3)) (v0 e he)
    have side : ∀ (i : Fin 3) (e : Event), e 0 ∈ T → D i.succ (fun e => LCC4.div L e / (N (e 0) * a (e 0) ^ 3)) e = 0 := fun i => by
      have p := (pays_iff (α := fun _ => 0) (β0 := fun _ => 0) (β := fun j e => if j = i then LCC4.div L e / (N (e 0) * a (e 0) ^ 3) else 0) (T := T) (fun _ _ => contDiffAt_const) (fun _ _ => contDiffAt_const)
        (fun j e he => by by_cases h : j = i <;> simp only [h, ite_true, ite_false] <;> first | exact cq e he | exact contDiffAt_const) hT).1 fun f hf => by
          have b : Bump T fun e => f e • EuclideanSpace.single i (1 : ℝ) := ⟨hf.1.smul contDiff_const, hf.2.1.smul_right, fun e he => hf.2.2 e (tsupport_smul_subset_left _ _ he)⟩
          have a := (helper_even (K := K) (y := y) (nu := nu) (kap := kap) (mu := mu) h hT hF hL.smooth b).unique (H _ b)
          have a' := (mul_eq_zero.1 a).resolve_left (neg_ne_zero.2 (by positivity))
          refine (integral_congr_ae (ae_of_all _ fun e => ?_)).trans a'
          have d : LCC4.div (fun e => f e • EuclideanSpace.single i (1 : ℝ)) e = D i.succ f e := by
            unfold LCC4.div
            rw [Finset.sum_eq_single i (fun j _ hj => ?_) (by simp)]
            · congr 1; funext z; simp
            · have : (fun z => (f z • EuclideanSpace.single i (1 : ℝ)) j) = fun _ => 0 := funext fun z => by simp [hj]
              rw [this]; simp [D]
          simp only [pays, d, zero_mul, zero_add, ite_mul, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
      intro e he
      have := p e he
      have z : D 0 (fun _ : Event => (0 : ℝ)) e = 0 := by simp [D]
      have s : ∑ j : Fin 3, D j.succ (fun e => if j = i then LCC4.div L e / (N (e 0) * a (e 0) ^ 3) else 0) e = D i.succ (fun e => LCC4.div L e / (N (e 0) * a (e 0) ^ 3)) e := by
        rw [Finset.sum_eq_single i (fun j _ hj => by simp only [hj, ite_false]; simp [D]) (by simp)]; simp only [ite_true]
      unfold due at this
      rw [z, s] at this; linarith
    intro e he
    have c := fun (e' : Event) (h' : e' 0 = e 0) => slice_const (F := fun e => LCC4.div L e / (N (e 0) * a (e 0) ^ 3)) (t := e 0) (fun z hz => cq z (by rw [hz]; exact he)) (fun z hz i => side i z (by rw [hz]; exact he)) h' rfl
    have c' : ∀ e' : Event, e' 0 = e 0 → LCC4.div L e' = LCC4.div L e := fun e' h' => by
      have := c e' h'
      simp only [h'] at this
      exact (div_left_inj' (v0 e he)).1 this
    obtain ⟨B, hB⟩ := hL.bound _ he
    exact slice_even (fun z hz => (hL.smooth z (by rw [hz]; exact he)).of_le (by simp)) hB c'
  · intro z V hV
    have := helper_even (K := K) (y := y) (nu := nu) (kap := kap) (mu := mu) h hT hF hL.smooth hV
    have e : ∫ e, LCC4.div L e / (N (e 0) * a (e 0) ^ 3) * LCC4.div V e = 0 := integral_eq_zero_of_ae (ae_of_all _ fun e => by
      by_cases he : e 0 ∈ T
      · change LCC4.div L e / (N (e 0) * a (e 0) ^ 3) * LCC4.div V e = 0; rw [z e he]; ring
      · change LCC4.div L e / (N (e 0) * a (e 0) ^ 3) * LCC4.div V e = 0; rw [(div_bump hV).2.2 e fun q => he (hV.2.2 e q)]; ring)
    rwa [e, mul_zero] at this

/-- a helper that spreads nowhere: the other ten changes are LCC3's -/
lemma others_iff (h : w.lam = 0) (hL : ∀ e, e 0 ∈ T → LCC4.div L e = 0) :
    Steady w K T (uniform k N a y nu kap mu) L ↔ LCC3.Steady w K T (uniform k N a y nu kap mu) ∧
      ∀ V : Event → Space, Bump T V → HasDerivAt (fun s : ℝ => change w K (uniform k N a y nu kap mu) L (uniform k N a y nu kap mu) fun e => L e + s • V e) 0 0 := by
  let U := uniform k N a y nu kap mu
  have f0 : ∀ e, falls U e = 0 := falls_zero rfl rfl
  have cg : ∀ (H : Event → Tab), (∀ i j, Bump T fun e => H e i j) → ∀ s : ℝ, change w K U L { U with g := fun e => U.g e + s • H e } L = LCC3.change w K U { U with g := fun e => U.g e + s • H e } := fun H hH s => by
    refine change_same h f0 (falls_zero rfl rfl) fun e => ?_
    by_cases he : e 0 ∈ T
    · rw [part_still (hL e he), part_still (hL e he)]
    · refine part_near ?_ EventuallyEq.rfl
      have o : ∀ᶠ z in 𝓝 e, ∀ i j, H z i j = 0 := eventually_all.2 fun i => eventually_all.2 fun j => off (hH i j) he
      filter_upwards [o] with z hz
      have : H z = 0 := by ext i j; exact hz i j
      change U.g z + s • H z = U.g z
      rw [this, smul_zero, add_zero]
  have cs : ∀ F' : World k, F'.g = U.g → F'.P = U.P → F'.Q = U.Q → change w K U L F' L = LCC3.change w K U F' := fun F' hg hP hQ =>
    change_same h f0 (falls_zero hP hQ) fun e => by rw [hg]
  have cP : ∀ (V : Event → Space) (s : ℝ), change w K U L { U with P := fun e => U.P e + s • V e } L = LCC3.change w K U { U with P := fun e => U.P e + s • V e } := fun V s =>
    change_same h f0 (fun e => by
      unfold falls
      rw [show LCC9.lift ({ U with P := fun e => U.P e + s • V e } : World k).g _ e = 0 from lift_even _ _, show LCC9.lift ({ U with P := fun e => U.P e + s • V e } : World k).g _ e = 0 from lift_even _ _]; ring) fun e => rfl
  have cQ : ∀ (V : Event → Space) (s : ℝ), change w K U L { U with Q := fun e => U.Q e + s • V e } L = LCC3.change w K U { U with Q := fun e => U.Q e + s • V e } := fun V s =>
    change_same h f0 (fun e => by
      unfold falls
      rw [show LCC9.lift ({ U with Q := fun e => U.Q e + s • V e } : World k).g _ e = 0 from lift_even _ _, show LCC9.lift ({ U with Q := fun e => U.Q e + s • V e } : World k).g _ e = 0 from lift_even _ _]; ring) fun e => rfl
  constructor
  · intro S
    refine ⟨⟨fun H h1 h2 => ?_, fun f hf => ?_, fun f hf => ?_, fun f hf => ?_, fun f hf => ?_, fun V hV => ?_, fun V hV => ?_, fun V hV => ?_, fun V hV => ?_, fun j V hV => ?_⟩, S.helper⟩
    · have := S.metric H h1 h2; simp only [U] at cg; simp only [cg H h2] at this; exact this
    · have := S.y f hf; rw [show (fun s : ℝ => change w K U L { U with y := fun e => U.y e + s * f e } L) = _ from funext fun s => cs _ rfl rfl rfl] at this; exact this
    · have := S.nu f hf; rw [show (fun s : ℝ => change w K U L { U with nu := fun e => U.nu e + s * f e } L) = _ from funext fun s => cs _ rfl rfl rfl] at this; exact this
    · have := S.kap f hf; rw [show (fun s : ℝ => change w K U L { U with kap := fun e => U.kap e + s * f e } L) = _ from funext fun s => cs _ rfl rfl rfl] at this; exact this
    · have := S.mu f hf; rw [show (fun s : ℝ => change w K U L { U with mu := fun e => U.mu e + s * f e } L) = _ from funext fun s => cs _ rfl rfl rfl] at this; exact this
    · have := S.P V hV; rw [show (fun s : ℝ => change w K U L { U with P := fun e => U.P e + s • V e } L) = _ from funext fun s => cP V s] at this; exact this
    · have := S.Q V hV; rw [show (fun s : ℝ => change w K U L { U with Q := fun e => U.Q e + s • V e } L) = _ from funext fun s => cQ V s] at this; exact this
    · have := S.Z V hV; rw [show (fun s : ℝ => change w K U L { U with Z := fun e => U.Z e + s • V e } L) = _ from funext fun s => cs _ rfl rfl rfl] at this; exact this
    · have := S.Xi V hV; rw [show (fun s : ℝ => change w K U L { U with Xi := fun e => U.Xi e + s • V e } L) = _ from funext fun s => cs _ rfl rfl rfl] at this; exact this
    · have := S.v j V hV; rw [show (fun s : ℝ => change w K U L { U with v := Function.update U.v j fun e => U.v j e + s • V e } L) = _ from funext fun s => cs _ rfl rfl rfl] at this; exact this
  · rintro ⟨S, hh⟩
    refine ⟨fun H h1 h2 => ?_, fun f hf => ?_, fun f hf => ?_, fun f hf => ?_, fun f hf => ?_, fun V hV => ?_, fun V hV => ?_, fun V hV => ?_, fun V hV => ?_, fun j V hV => ?_, hh⟩
    · change HasDerivAt (fun s : ℝ => change w K U L { U with g := fun e => U.g e + s • H e } L) 0 0
      simp only [cg H h2]; exact S.metric H h1 h2
    · rw [show (fun s : ℝ => change w K U L { U with y := fun e => U.y e + s * f e } L) = _ from funext fun s => cs _ rfl rfl rfl]; exact S.y f hf
    · rw [show (fun s : ℝ => change w K U L { U with nu := fun e => U.nu e + s * f e } L) = _ from funext fun s => cs _ rfl rfl rfl]; exact S.nu f hf
    · rw [show (fun s : ℝ => change w K U L { U with kap := fun e => U.kap e + s * f e } L) = _ from funext fun s => cs _ rfl rfl rfl]; exact S.kap f hf
    · rw [show (fun s : ℝ => change w K U L { U with mu := fun e => U.mu e + s * f e } L) = _ from funext fun s => cs _ rfl rfl rfl]; exact S.mu f hf
    · rw [show (fun s : ℝ => change w K U L { U with P := fun e => U.P e + s • V e } L) = _ from funext fun s => cP V s]; exact S.P V hV
    · rw [show (fun s : ℝ => change w K U L { U with Q := fun e => U.Q e + s • V e } L) = _ from funext fun s => cQ V s]; exact S.Q V hV
    · rw [show (fun s : ℝ => change w K U L { U with Z := fun e => U.Z e + s • V e } L) = _ from funext fun s => cs _ rfl rfl rfl]; exact S.Z V hV
    · rw [show (fun s : ℝ => change w K U L { U with Xi := fun e => U.Xi e + s • V e } L) = _ from funext fun s => cs _ rfl rfl rfl]; exact S.Xi V hV
    · rw [show (fun s : ℝ => change w K U L { U with v := Function.update U.v j fun e => U.v j e + s • V e } L) = _ from funext fun s => cs _ rfl rfl rfl]; exact S.v j V hV
end

theorem e7 : E7 := by
  intro k w M m f T N a y nu kap mu L h hT hF hy hnu hkap hmu hL
  have x := x4 k w M m f T N a y nu kap mu hT hF hy hnu hkap hmu
  have hi := helper_iff (K := LCC3.spread M m f) (y := y) (nu := nu) (kap := kap) (mu := mu) h hT hF hL
  constructor
  · intro S
    have d := hi.1 S.helper
    exact ⟨x.1 ((others_iff h d).1 S).1, d⟩
  · rintro ⟨E, d⟩
    exact (others_iff h d).2 ⟨x.2 E, hi.2 d⟩

theorem e8a (w : Law) (h : w.lam = 0) (A t : ℝ) : size w A t = (8 * Real.pi * w.c.G * A / w.Lam) ^ (1 / 3 : ℝ) * Real.sinh (3 / 2 * √(w.Lam / 3) * t) ^ (2 / 3 : ℝ) := by
  unfold size; rw [h]; norm_num

lemma held_zero (T : Set ℝ) : Held T fun _ => 0 := ⟨fun _ _ => contDiffAt_const, fun _ _ => ⟨0, fun _ _ => by simp⟩⟩
lemma div_zero' (e : Event) : LCC4.div (fun _ => 0) e = 0 := by
  unfold LCC4.div D
  refine Finset.sum_eq_zero fun i _ => ?_
  have : (fun _ : Event => (0 : Space) i) = fun _ => 0 := rfl
  rw [this]; simp

theorem e8 : E8 := by
  intro k w M m f h hL hA
  have hk : 0 < 1 + 3 * w.lam / 2 := by rw [h]; norm_num
  obtain ⟨a1, a2⟩ := x6 k w M m f hk hL hA
  refine ⟨fun A t => e8a w h A t, ?_, fun t0 t1 a y nu kap mu L h01 hF hy hnu hkap hmu up hH S => ?_⟩
  · have hF := size_fine (w := w) hk hL hA
    refine (others_iff h fun e _ => div_zero' e).2 ⟨a1, (helper_iff h isOpen_Ioi hF (held_zero _)).2 fun e _ => div_zero' e⟩
  · have E := (e7 k w M m f _ _ a y nu kap mu L h isOpen_Ioo hF hy hnu hkap hmu hH).1 S
    exact ⟨a2 t0 t1 a y nu kap mu h01 hF hy hnu hkap hmu up ((x4 k w M m f _ _ a y nu kap mu isOpen_Ioo hF hy hnu hkap hmu).2 E.1), E.2⟩
end LCC12
