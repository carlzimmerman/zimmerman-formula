import LCC14_Statement
import LCC4_Nudge
import LCC10_Expand
/-! How smooth the fields are near an event and on bounded pieces. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC10 (Shape)
open LCC4 (emb)
set_option linter.unusedSectionVars false

section
variable {E F F' : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedAddCommGroup F] [NormedSpace ℝ F] [NormedAddCommGroup F'] [NormedSpace ℝ F']
/-- near x, f changes no faster than distance times a number -/
def Lat (f : E → F) (x : E) : Prop := ∃ K : ℝ≥0, ∃ t ∈ 𝓝 x, LipschitzOnWith K f t
namespace Lat
variable {f g : E → F} {x : E}
lemma of (h : ContDiffAt ℝ 1 f x) : Lat f x := h.exists_lipschitzOnWith
lemma cont (h : Lat f x) : ContinuousAt f x := by obtain ⟨K, t, ht, k⟩ := h; exact k.continuousOn.continuousAt ht
lemma congr (h : Lat f x) (e : g =ᶠ[𝓝 x] f) : Lat g x := by
  obtain ⟨K, t, ht, k⟩ := h
  exact ⟨K, t ∩ {y | g y = f y}, inter_mem ht e, fun y hy z hz => by rw [hy.2, hz.2]; exact k hy.1 hz.1⟩
lemma pair {f' : E → F'} (h : Lat f x) (h' : Lat f' x) : Lat (fun x => (f x, f' x)) x := by
  obtain ⟨K, t, ht, k⟩ := h; obtain ⟨K', t', ht', k'⟩ := h'
  exact ⟨max K K', t ∩ t', inter_mem ht ht', (k.mono inter_subset_left).prodMk (k'.mono inter_subset_right)⟩
lemma pi {ι : Type*} [Fintype ι] {f : ι → E → ℝ} (h : ∀ i, Lat (f i) x) : Lat (fun x i => f i x) x := by
  choose K t ht k using h
  refine ⟨∑ i, K i, ⋂ i, t i, (iInter_mem).2 ht, LipschitzOnWith.of_dist_le_mul fun y hy z hz => (dist_pi_le_iff (by positivity)).2 fun i => ?_⟩
  exact ((k i).dist_le_mul y (mem_iInter.1 hy i) z (mem_iInter.1 hz i)).trans (mul_le_mul_of_nonneg_right (by exact_mod_cast Finset.single_le_sum (f := K) (fun _ _ => zero_le) (Finset.mem_univ i)) dist_nonneg)
/-- a smooth function of it -/
lemma post {φ : F → F'} (h : Lat f x) (hφ : ContDiffAt ℝ 1 φ (f x)) : Lat (fun x => φ (f x)) x := by
  obtain ⟨K, t, ht, k⟩ := h; obtain ⟨K', t', ht', k'⟩ := hφ.exists_lipschitzOnWith
  have c := k.continuousOn.continuousAt ht
  exact ⟨K' * K, t ∩ f ⁻¹' t', inter_mem ht (c ht'), k'.comp (k.mono inter_subset_left) fun y hy => hy.2⟩
lemma pre {φ : F' → E} {y : F'} (h : Lat f (φ y)) (hφ : Lat φ y) : Lat (fun y => f (φ y)) y := by
  obtain ⟨K, t, ht, k⟩ := h; obtain ⟨K', t', ht', k'⟩ := hφ
  have c := k'.continuousOn.continuousAt ht'
  exact ⟨K * K', t' ∩ φ ⁻¹' t, inter_mem ht' (c ht), k.comp (k'.mono inter_subset_left) fun y hy => hy.2⟩
lemma const (c : F) : Lat (fun _ : E => c) x := of contDiffAt_const
lemma add (h : Lat f x) (h' : Lat g x) : Lat (fun x => f x + g x) x := (h.pair h').post (φ := fun p : F × F => p.1 + p.2) (by fun_prop)
lemma sub (h : Lat f x) (h' : Lat g x) : Lat (fun x => f x - g x) x := (h.pair h').post (φ := fun p : F × F => p.1 - p.2) (by fun_prop)
lemma neg (h : Lat f x) : Lat (fun x => -f x) x := h.post (φ := fun p : F => -p) (by fun_prop)
lemma clm (h : Lat f x) (L : F →L[ℝ] F') : Lat (fun x => L (f x)) x := h.post (φ := fun p : F => L p) (by fun_prop)
lemma smul (h : Lat f x) (r : ℝ) : Lat (fun x => r • f x) x := h.post (φ := fun p : F => r • p) (by fun_prop)
lemma mul {f g : E → ℝ} (h : Lat f x) (h' : Lat g x) : Lat (fun x => f x * g x) x := (h.pair h').post (φ := fun p : ℝ × ℝ => p.1 * p.2) (by fun_prop)
lemma pow {f : E → ℝ} (h : Lat f x) (n : ℕ) : Lat (fun x => f x ^ n) x := h.post (φ := fun p : ℝ => p ^ n) (by fun_prop)
lemma inv {f : E → ℝ} (h : Lat f x) (h0 : f x ≠ 0) : Lat (fun x => (f x)⁻¹) x := h.post (φ := fun p : ℝ => p⁻¹) (contDiffAt_inv ℝ h0)
lemma div {f g : E → ℝ} (h : Lat f x) (h' : Lat g x) (h0 : g x ≠ 0) : Lat (fun x => f x / g x) x := by simp only [div_eq_mul_inv]; exact h.mul (h'.inv h0)
lemma sum {ι : Type*} (s : Finset ι) {f : ι → E → ℝ} (h : ∀ i, Lat (f i) x) : Lat (fun x => ∑ i ∈ s, f i x) x := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using const (0 : ℝ)
  | insert i s hi ih => simp only [Finset.sum_insert hi]; exact (h i).add ih
lemma slope (h : Lat f x) : ∃ B, ∀ᶠ y in 𝓝 x, ‖f y‖ ≤ B ∧ ‖fderiv ℝ f y‖ ≤ B := by
  obtain ⟨K, t, ht, k⟩ := h
  have c := (k.continuousOn.continuousAt ht).norm.eventually (gt_mem_nhds (lt_add_one ‖f x‖))
  refine ⟨max (‖f x‖ + 1) K, ?_⟩
  filter_upwards [c, eventually_mem_nhds_iff.2 ht] with y hy hy'
  exact ⟨hy.le.trans (le_max_left _ _), (norm_fderiv_le_of_lipschitzOn ℝ hy' k).trans (le_max_right _ _)⟩
/-- on a bounded piece: one bound for the values and the slopes -/
lemma bd {D : Set E} (hD : IsCompact D) (h : ∀ x ∈ D, Lat f x) : ∃ B, 0 ≤ B ∧ ∀ x ∈ D, ‖f x‖ ≤ B ∧ ‖fderiv ℝ f x‖ ≤ B := by
  refine hD.induction_on (p := fun s => ∃ B, 0 ≤ B ∧ ∀ x ∈ s, ‖f x‖ ≤ B ∧ ‖fderiv ℝ f x‖ ≤ B) ⟨0, le_rfl, by simp⟩ (fun s t st ⟨B, b0, h⟩ => ⟨B, b0, fun x hx => h x (st hx)⟩) (fun s t ⟨B, b0, h⟩ ⟨B', b0', h'⟩ => ⟨max B B', le_max_of_le_left b0, fun x hx => ?_⟩) fun x hx => ?_
  · rcases hx with hx | hx
    · exact ⟨(h x hx).1.trans (le_max_left _ _), (h x hx).2.trans (le_max_left _ _)⟩
    · exact ⟨(h' x hx).1.trans (le_max_right _ _), (h' x hx).2.trans (le_max_right _ _)⟩
  · obtain ⟨B, hB⟩ := (h x hx).slope
    exact ⟨_, mem_nhdsWithin_of_mem_nhds hB, max B 0, le_max_right _ _, fun y hy => ⟨hy.1.trans (le_max_left _ _), hy.2.trans (le_max_left _ _)⟩⟩
lemma lip {D : Set E} (hD : IsCompact D) (h : ∀ x ∈ D, Lat f x) : ∃ K, LipschitzOnWith K f D :=
  LocallyLipschitzOn.exists_lipschitzOnWith_of_compact hD fun x hx => by obtain ⟨K, t, ht, k⟩ := h x hx; exact ⟨K, t, mem_nhdsWithin_of_mem_nhds ht, k⟩
end Lat
end

section
variable {Z : Set Space} {J : Set ℝ} {E E' : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedAddCommGroup E'] [NormedSpace ℝ E'] {F G : Event → E} {e : Event}
lemma isOpen_time (oJ : IsOpen J) : IsOpen {e : Event | e 0 ∈ J} := oJ.preimage (continuous_apply 0)
lemma Kink.lat (h : Kink Z J F) (oJ : IsOpen J) (he : e 0 ∈ J) : Lat F e := by
  obtain ⟨K, t, ht, k⟩ := h.2 (show e ∈ {e : Event | e 0 ∈ J} from he)
  rw [(isOpen_time oJ).nhdsWithin_eq he] at ht; exact ⟨K, t, ht, k⟩
lemma Kink.of (oJ : IsOpen J) (h : ∀ e, e 0 ∈ J → place e ∉ Z → ContDiffAt ℝ ∞ F e) (h' : ∀ e, e 0 ∈ J → Lat F e) : Kink Z J F :=
  ⟨h, fun e he => by obtain ⟨K, t, ht, k⟩ := h' e he; exact ⟨K, t, mem_nhdsWithin_of_mem_nhds ht, k⟩⟩
lemma Soft.slat (h : Soft Z J F) (oJ : IsOpen J) (he : e 0 ∈ J) : Lat (fderiv ℝ F) e := by
  obtain ⟨K, t, ht, k⟩ := h.2.2 (show e ∈ {e : Event | e 0 ∈ J} from he)
  rw [(isOpen_time oJ).nhdsWithin_eq he] at ht; exact ⟨K, t, ht, k⟩
lemma Soft.of (oJ : IsOpen J) (h : ∀ e, e 0 ∈ J → place e ∉ Z → ContDiffAt ℝ ∞ F e) (d : ∀ e, e 0 ∈ J → DifferentiableAt ℝ F e) (h' : ∀ e, e 0 ∈ J → Lat (fderiv ℝ F) e) : Soft Z J F :=
  ⟨h, d, fun e he => by obtain ⟨K, t, ht, k⟩ := h' e he; exact ⟨K, t, mem_nhdsWithin_of_mem_nhds ht, k⟩⟩
lemma Soft.c1 (h : Soft Z J F) (oJ : IsOpen J) (he : e 0 ∈ J) : ContDiffAt ℝ 1 F e := by
  have o := isOpen_time oJ
  exact contDiffAt_one_iff.2 ⟨fderiv ℝ F, _, o.mem_nhds he, fun e he => (h.slat oJ he).cont.continuousWithinAt, fun e he => (h.2.1 e he).hasFDerivAt⟩
lemma Soft.lat (h : Soft Z J F) (oJ : IsOpen J) (he : e 0 ∈ J) : Lat F e := .of (h.c1 oJ he)
lemma Soft.kink (h : Soft Z J F) (oJ : IsOpen J) : Kink Z J F := .of oJ h.1 fun _ he => h.lat oJ he
lemma Soft.clm (h : Soft Z J F) (oJ : IsOpen J) (L : E →L[ℝ] E') : Soft Z J fun e => L (F e) := by
  refine .of oJ (fun e he hz => L.contDiff.contDiffAt.comp e (h.1 e he hz)) (fun e he => L.differentiableAt.comp e (h.2.1 e he)) fun e he => ?_
  refine ((h.slat oJ he).clm (ContinuousLinearMap.compL ℝ Event E E' L)).congr ?_
  filter_upwards [(isOpen_time oJ).mem_nhds he] with y hy
  exact (L.hasFDerivAt.comp y (h.2.1 y hy).hasFDerivAt).fderiv
lemma Kink.clm (h : Kink Z J F) (oJ : IsOpen J) (L : E →L[ℝ] E') : Kink Z J fun e => L (F e) :=
  .of oJ (fun e he hz => L.contDiff.contDiffAt.comp e (h.1 e he hz)) fun _ he => (h.lat oJ he).clm L
lemma Jump.clm (h : Jump Z J F) (L : E →L[ℝ] E') : Jump Z J fun e => L (F e) :=
  ⟨fun e he hz => L.contDiff.contDiffAt.comp e (h.1 e he hz), fun C hC cC => by
    obtain ⟨B, hB⟩ := h.2 C hC cC
    exact ⟨‖L‖ * B, fun e he => (L.le_opNorm _).trans (mul_le_mul_of_nonneg_left (hB e he) (norm_nonneg _))⟩⟩
lemma Kink.bd (h : Kink Z J F) (oJ : IsOpen J) {D : Set Event} (cD : IsCompact D) (hD : D ⊆ {e | e 0 ∈ J}) : ∃ B, 0 ≤ B ∧ ∀ e ∈ D, ‖F e‖ ≤ B ∧ ‖fderiv ℝ F e‖ ≤ B := Lat.bd cD fun _ he => h.lat oJ (hD he)
lemma Kink.jump (h : Kink Z J F) (oJ : IsOpen J) : Jump Z J F := ⟨h.1, fun C hC cC => by obtain ⟨B, _, k⟩ := h.bd oJ cC hC; exact ⟨B, fun e he => (k e he).1⟩⟩
lemma single1 (c : Fin 4) : ‖(Pi.single c 1 : Event)‖ = 1 := by rw [Pi.norm_single]; simp
lemma D_le (F : Event → ℝ) (c : Fin 4) (e : Event) : |D c F e| ≤ ‖fderiv ℝ F e‖ := by
  have := (fderiv ℝ F e).le_opNorm (Pi.single c 1); rwa [single1, mul_one] at this
lemma Kink.Dbd {F : Event → ℝ} (h : Kink Z J F) (oJ : IsOpen J) {D' : Set Event} (cD : IsCompact D') (hD : D' ⊆ {e | e 0 ∈ J}) : ∃ B, 0 ≤ B ∧ ∀ e ∈ D', |F e| ≤ B ∧ ∀ c, |D c F e| ≤ B := by
  obtain ⟨B, b0, k⟩ := h.bd oJ cD hD
  exact ⟨B, b0, fun e he => ⟨(k e he).1, fun c => (D_le F c e).trans (k e he).2⟩⟩
lemma Soft.D {F : Event → ℝ} (h : Soft Z J F) (oJ : IsOpen J) (c : Fin 4) : Kink Z J (D c F) :=
  .of oJ (fun e he hz => LCC10.D_cd' (h.1 e he hz) c (by simp)) fun _ he => (h.slat oJ he).clm (ContinuousLinearMap.apply ℝ ℝ (Pi.single c 1))
/-- the parts of a shape, of an arrow -/
lemma Soft.ij {s : Event → Shape} (h : Soft Z J s) (oJ : IsOpen J) (i j : Fin 3) : Soft Z J fun e => s e i j :=
  h.clm oJ ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) j).comp (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => Fin 3 → ℝ) i))
noncomputable def at3 (i : Fin 3) : Space →L[ℝ] ℝ := EuclideanSpace.proj i
lemma at3_eq (i : Fin 3) (v : Space) : at3 i v = v i := rfl
lemma Soft.i {b : Event → Space} (h : Soft Z J b) (oJ : IsOpen J) (i : Fin 3) : Soft Z J fun e => b e i := h.clm oJ (at3 i)
lemma Jump.i {b : Event → Space} (h : Jump Z J b) (i : Fin 3) : Jump Z J fun e => b e i := h.clm (at3 i)
lemma Kink.i {b : Event → Space} (h : Kink Z J b) (oJ : IsOpen J) (i : Fin 3) : Kink Z J fun e => b e i := h.clm oJ (at3 i)
end

/-! ### a function of place only -/
lemma place_cd : ContDiff ℝ ∞ (place : Event → Space) := by have := placeL.contDiff (n := (∞ : WithTop ℕ∞)); exact this
lemma place_emb (x : Space) : place (emb x) = x := by ext i; rfl
lemma place_add (e e' : Event) : place (e + e') = place e + place e' := (placeL.map_add e e')
lemma of_place {F : Space → ℝ} {n : WithTop ℕ∞} {x : Space} {e : Event} (hx : place e = x) (h : ContDiffAt ℝ n (fun e => F (place e)) e) : ContDiffAt ℝ n F x := by
  have k : F = fun y => (fun e => F (place e)) (e + emb (y - x)) := by funext y; simp only [place_add, place_emb, hx]; congr 1; abel
  rw [k]
  refine ContDiffAt.comp x (g := fun e => F (place e)) (by simpa using h) ?_
  have : ContDiff ℝ n fun y : Space => e + emb (y - x) := contDiff_const.add (emb.contDiff.comp (contDiff_id.sub contDiff_const))
  exact this.contDiffAt
lemma D_place {F : Space → ℝ} {e : Event} (h : DifferentiableAt ℝ F (place e)) (i : Fin 3) : D i.succ (fun z => F (place z)) e = fderiv ℝ F (place e) (EuclideanSpace.single i 1) := by
  have k : HasFDerivAt (fun z => F (place z)) ((fderiv ℝ F (place e)).comp placeL) e := h.hasFDerivAt.comp e placeL.hasFDerivAt
  unfold LCC2.D; rw [k.fderiv, ContinuousLinearMap.comp_apply, placeL_eq]; congr 1
  ext j; simp [place, Pi.single_apply, Fin.succ_inj]
lemma D_place0 {F : Space → ℝ} {e : Event} (h : DifferentiableAt ℝ F (place e)) : D 0 (fun z => F (place z)) e = 0 := by
  have k : HasFDerivAt (fun z => F (place z)) ((fderiv ℝ F (place e)).comp placeL) e := h.hasFDerivAt.comp e placeL.hasFDerivAt
  unfold LCC2.D; rw [k.fderiv]
  have : placeL (Pi.single 0 1) = 0 := by rw [placeL_eq]; ext j; simp [place]
  rw [ContinuousLinearMap.comp_apply, this, map_zero]
lemma D_place' (F : Space → ℝ) (e : Event) (h : DifferentiableAt ℝ (fun z => F (place z)) e) : D 0 (fun z => F (place z)) e = 0 := by
  -- the function does not change with time
  have k : HasDerivAt (fun t : ℝ => F (place (e + t • (Pi.single 0 1 : Event)))) (D 0 (fun z => F (place z)) e) 0 := by
    have := (h.hasFDerivAt.comp_hasDerivAt_of_eq (x := (0 : ℝ)) (f := fun t : ℝ => e + t • (Pi.single 0 1 : Event)) (by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (Pi.single 0 1 : Event)).const_add e) (by simp))
    exact this
  have c : (fun t : ℝ => F (place (e + t • (Pi.single 0 1 : Event)))) = fun _ => F (place e) := by
    funext t; congr 1; ext j; simp [place]
  rw [c] at k; exact k.unique (hasDerivAt_const _ _)
lemma dot_grad {F : Space → ℝ} {x v : Space} : ⟪v, gradient F x⟫ = ∑ i, v i * fderiv ℝ F x (EuclideanSpace.single i 1) := by
  rw [real_inner_comm]; unfold gradient; rw [InnerProductSpace.toDual_symm_apply]
  conv_lhs => rw [show v = ∑ i, v i • EuclideanSpace.single i (1 : ℝ) by ext j; simp [Finset.sum_apply, Pi.single_apply]]
  rw [map_sum]; exact Finset.sum_congr rfl fun i _ => by rw [map_smul, smul_eq_mul]

/-! ### the place x at the time t -/
noncomputable def pt (t : ℝ) (x : Space) : Event := Fin.cons t fun i => x i
lemma pt_time (t : ℝ) (x : Space) : pt t x 0 = t := rfl
lemma place_pt (t : ℝ) (x : Space) : place (pt t x) = x := by ext i; rfl
lemma pt_place (e : Event) : pt (e 0) (place e) = e := Fin.cons_self_tail e
lemma pt_eq (t : ℝ) (x : Space) : pt t x = Pi.single 0 t + emb x := by
  funext c; refine Fin.cases ?_ (fun i => ?_) c
  · simp [pt, LCC4.emb_zero]
  · simp [pt, LCC4.emb_succ]
lemma pt_cd : ContDiff ℝ ∞ fun q : ℝ × Space => pt q.1 q.2 := by
  simp only [pt_eq]
  have : ContDiff ℝ ∞ fun q : ℝ × Space => (Pi.single 0 q.1 : Event) := (ContinuousLinearMap.single ℝ (fun _ : Fin 4 => ℝ) 0).contDiff.comp contDiff_fst
  exact this.add (emb.contDiff.comp contDiff_snd)
end LCC14
