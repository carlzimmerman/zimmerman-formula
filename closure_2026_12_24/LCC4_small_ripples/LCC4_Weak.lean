import LCC4_Nudge
/-! From integrals to equations: slopes by parts on a slab of space-time, and what gives nothing with every change is zero. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC4
open LCC1 LCC2 LCC3

/-! ### slopes -/

/-- F has the slope v in the direction c at e -/
structure HasD (c : Fin 4) (F : Event → ℝ) (v : ℝ) (e : Event) : Prop where
  d : DifferentiableAt ℝ F e
  v : D c F e = v

namespace HasD
variable {c : Fin 4} {F F' : Event → ℝ} {v v' : ℝ} {e : Event}
lemma of (h : ContDiffAt ℝ ∞ F e) : HasD c F (D c F e) e := ⟨h.differentiableAt (by simp), rfl⟩
lemma add (h : HasD c F v e) (h' : HasD c F' v' e) : HasD c (fun z => F z + F' z) (v + v') e :=
  ⟨h.d.fun_add h'.d, by rw [← h.v, ← h'.v]; unfold D; rw [(h.d.hasFDerivAt.fun_add h'.d.hasFDerivAt).fderiv]; rfl⟩
lemma sub (h : HasD c F v e) (h' : HasD c F' v' e) : HasD c (fun z => F z - F' z) (v - v') e :=
  ⟨h.d.fun_sub h'.d, by rw [← h.v, ← h'.v]; unfold D; rw [(h.d.hasFDerivAt.fun_sub h'.d.hasFDerivAt).fderiv]; rfl⟩
lemma neg (h : HasD c F v e) : HasD c (fun z => -F z) (-v) e :=
  ⟨h.d.fun_neg, by rw [← h.v]; unfold D; rw [h.d.hasFDerivAt.fun_neg.fderiv]; rfl⟩
lemma cmul (q : ℝ) (h : HasD c F v e) : HasD c (fun z => q * F z) (q * v) e :=
  ⟨h.d.const_mul q, by rw [← h.v]; unfold D; rw [(h.d.hasFDerivAt.const_mul q).fderiv]; rfl⟩
lemma const (q : ℝ) : HasD c (fun _ => q) 0 e := ⟨differentiableAt_const _, by simp [D]⟩
/-- times a function of time -/
lemma tm {φ : ℝ → ℝ} {φ' : ℝ} (hφ : HasDerivAt φ φ' (e 0)) (h : HasD c F v e) : HasD c (fun z => φ (z 0) * F z) ((if c = 0 then φ' else 0) * F e + φ (e 0) * v) e := by
  have t := time_at hφ
  refine ⟨t.differentiableAt.fun_mul h.d, ?_⟩
  rw [D_mul t.differentiableAt h.d, h.v]
  have : D c (fun z : Event => φ (z 0)) e = if c = 0 then φ' else 0 := by
    refine Fin.cases ?_ (fun i => ?_) c
    · simp [timeD hφ]
    · simp [timeline φ, Fin.succ_ne_zero]
  rw [this]; ring
lemma sum {ι : Type*} (S : Finset ι) {F : ι → Event → ℝ} {v : ι → ℝ} (h : ∀ i, HasD c (F i) (v i) e) : HasD c (fun z => ∑ i ∈ S, F i z) (∑ i ∈ S, v i) e := by
  classical
  induction S using Finset.induction_on with
  | empty => simpa using const 0
  | insert i S hi ih => simp only [Finset.sum_insert hi]; exact (h i).add ih
lemma ite (P : Prop) [Decidable P] (h : HasD c F v e) (h' : HasD c F' v' e) : HasD c (fun z => if P then F z else F' z) (if P then v else v') e := by split_ifs <;> assumption
end HasD

/-- slopes of slopes do not care about their order -/
lemma D_comm {F : Event → ℝ} {e : Event} (h : ContDiffAt ℝ ∞ F e) (c d : Fin 4) : D c (D d F) e = D d (D c F) e := by
  have k : ∀ d, D d F = fun x => fderiv ℝ F x (Pi.single d 1) := fun d => rfl
  have h2 : DifferentiableAt ℝ (fderiv ℝ F) e := (h.fderiv_right (m := 1) (by simp)).differentiableAt (by simp)
  have s : ∀ c d, D c (D d F) e = fderiv ℝ (fderiv ℝ F) e (Pi.single c 1) (Pi.single d 1) := fun c d => by
    rw [k d]; unfold D
    rw [(h2.hasFDerivAt.clm_apply (hasFDerivAt_const (Pi.single d (1 : ℝ) : Event) e)).fderiv]; simp
  rw [s, s]
  exact (h.isSymmSndFDerivAt (by simp)) _ _

/-! ### by parts -/
section
variable {T : Set ℝ} {f : Event → ℝ}

lemma bump_D (hf : Bump T f) {e : Event} (he : e ∉ tsupport f) (c : Fin 4) : D c f e = 0 := image_eq_zero_of_notMem_tsupport fun z => he (tsupport_fderiv_apply_subset ℝ _ z)

lemma by_parts (hf : Bump T f) {β : Event → ℝ} (hβ : ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 β e) (c : Fin 4) :
    Integrable (fun e => β e * D c f e) ∧ Integrable (fun e => D c β e * f e) ∧ ∫ e, β e * D c f e = -∫ e, D c β e * f e := by
  have cf : ContDiff ℝ 1 f := hf.1.of_le (by simp)
  have cD : ContDiff ℝ 0 (fun e => D c f e) := contDiff_zero.2 ((hf.1.continuous_fderiv (by simp)).clm_apply continuous_const)
  have z0 : ∀ e ∉ tsupport f, f e = 0 := fun e he => image_eq_zero_of_notMem_tsupport he
  obtain ⟨a1, s1⟩ := glue (f := fun e => β e * f e) (n := 1) (U := {e : Event | e 0 ∈ T}) hf.2.1 hf.2.2 (fun e he => (hβ e he).mul cf.contDiffAt) (fun e he => by simp [z0 e he])
  obtain ⟨a2, s2⟩ := glue (f := fun e => β e * D c f e) (n := 0) (U := {e : Event | e 0 ∈ T}) hf.2.1 hf.2.2 (fun e he => ((hβ e he).of_le (by simp)).mul cD.contDiffAt) (fun e he => by simp [bump_D hf he])
  obtain ⟨a3, s3⟩ := glue (f := fun e => D c β e * f e) (n := 0) (U := {e : Event | e 0 ∈ T}) hf.2.1 hf.2.2
    (fun e he => (((hβ e he).fderiv_right (m := 0) (by simp)).clm_apply contDiffAt_const).mul (cf.contDiffAt.of_le (by simp))) (fun e he => by simp [z0 e he])
  have i2 := a2.continuous.integrable_of_hasCompactSupport (μ := volume) s2
  have i3 := a3.continuous.integrable_of_hasCompactSupport (μ := volume) s3
  refine ⟨i2, i3, ?_⟩
  obtain ⟨-, z1⟩ := no_net (μ := volume) a1 s1 (Pi.single c 1)
  have d : ∀ e, fderiv ℝ (fun e => β e * f e) e (Pi.single c 1) = β e * D c f e + D c β e * f e := fun e => by
    by_cases he : e ∈ tsupport f
    · exact D_mul ((hβ e (hf.2.2 e he)).differentiableAt (by simp)) (cf.contDiffAt.differentiableAt (by simp)) c
    · have o : (fun e => β e * f e) =ᶠ[𝓝 e] fun _ => 0 := by
        filter_upwards [(isClosed_tsupport f).isOpen_compl.mem_nhds he] with z hz; rw [z0 z hz, mul_zero]
      rw [o.fderiv_eq, z0 e he, bump_D hf he]; simp
  simp only [d] at z1
  rw [integral_add i2 i3] at z1
  linarith

/-- what a change of one field brings: b f + slopes -/
noncomputable def pays (α β0 : Event → ℝ) (β : Fin 3 → Event → ℝ) (f : Event → ℝ) (e : Event) : ℝ := α e * f e + β0 e * D 0 f e + ∑ i : Fin 3, β i e * D i.succ f e
/-- the factor of f after by parts -/
noncomputable def due (α β0 : Event → ℝ) (β : Fin 3 → Event → ℝ) (e : Event) : ℝ := α e - D 0 β0 e - ∑ i : Fin 3, D i.succ (β i) e

variable {α β0 : Event → ℝ} {β : Fin 3 → Event → ℝ} (h1 : ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 α e) (h2 : ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 β0 e) (h3 : ∀ i, ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 (β i) e)
include h1 h2 h3

lemma pays_eq (hf : Bump T f) : Integrable (pays α β0 β f) ∧ ∫ e, pays α β0 β f e = ∫ e, due α β0 β e * f e := by
  have z0 : ∀ e ∉ tsupport f, f e = 0 := fun e he => image_eq_zero_of_notMem_tsupport he
  obtain ⟨a1, s1⟩ := glue (f := fun e => α e * f e) (n := 0) (U := {e : Event | e 0 ∈ T}) hf.2.1 hf.2.2 (fun e he => ((h1 e he).of_le (by simp)).mul (hf.1.contDiffAt.of_le (by simp))) (fun e he => by simp [z0 e he])
  have i1 : Integrable fun e => α e * f e := a1.continuous.integrable_of_hasCompactSupport (μ := volume) s1
  obtain ⟨p1, p2, p3⟩ := by_parts hf h2 0
  have q := fun i => by_parts hf (h3 i) i.succ
  have j1 : Integrable fun e => ∑ i : Fin 3, β i e * D i.succ f e := integrable_finset_sum _ fun i _ => (q i).1
  have j2 : Integrable fun e => ∑ i : Fin 3, D i.succ (β i) e * f e := integrable_finset_sum _ fun i _ => (q i).2.1
  have i2 : Integrable fun e => α e * f e + β0 e * D 0 f e := i1.add p1
  have i3 : Integrable fun e => α e * f e - D 0 β0 e * f e := i1.sub p2
  refine ⟨i2.add j1, ?_⟩
  unfold pays due
  rw [integral_add i2 j1, integral_add i1 p1, p3, integral_finset_sum _ fun i _ => (q i).1]
  have : ∀ e, (α e - D 0 β0 e - ∑ i : Fin 3, D i.succ (β i) e) * f e = (α e * f e - D 0 β0 e * f e) - ∑ i : Fin 3, D i.succ (β i) e * f e := fun e => by rw [← Finset.sum_mul]; ring
  simp only [this]
  rw [integral_sub i3 j2, integral_sub i1 p2, integral_finset_sum _ fun i _ => (q i).2.1]
  simp only [(q _).2.2, Finset.sum_neg_distrib]; ring

lemma pays_iff (hT : IsOpen T) : (∀ f, Bump T f → ∫ e, pays α β0 β f e = 0) ↔ ∀ e, e 0 ∈ T → due α β0 β e = 0 := by
  have hU := slab hT
  constructor
  · intro h
    have cc : ContinuousOn (due α β0 β) {e | e 0 ∈ T} := fun e he => by
      have D1 := fun {β : Event → ℝ} (h : ContDiffAt ℝ 1 β e) (c : Fin 4) => (((h.fderiv_right (m := 0) (by simp)).clm_apply contDiffAt_const).continuousAt : ContinuousAt (fun x => fderiv ℝ β x (Pi.single c 1)) e)
      have s : ContinuousAt (fun e => ∑ i : Fin 3, D i.succ (β i) e) e := by
        simp only [Fin.sum_univ_three]; exact ((D1 (h3 0 e he) _).fun_add (D1 (h3 1 e he) _)).fun_add (D1 (h3 2 e he) _)
      exact ((((h1 e he).continuousAt).fun_sub (D1 (h2 e he) 0)).fun_sub s).continuousWithinAt
    have a := hU.ae_eq_zero_of_integral_contDiff_smul_eq_zero (cc.locallyIntegrableOn hU.measurableSet) (μ := volume) fun g g1 g2 g3 => by
      have b : Bump T g := ⟨g1, g2, fun e he => g3 he⟩
      rw [← h g b, (pays_eq h1 h2 h3 b).2]; exact integral_congr_ae (ae_of_all _ fun e => by simp only [smul_eq_mul]; ring)
    have a' : due α β0 β =ᵐ[volume.restrict {e | e 0 ∈ T}] fun _ => 0 := (ae_restrict_iff' hU.measurableSet).2 a
    intro e he
    exact Measure.eqOn_open_of_ae_eq a' hU cc continuousOn_const he
  · intro h f hf
    rw [(pays_eq h1 h2 h3 hf).2]
    refine integral_eq_zero_of_ae (ae_of_all _ fun e => ?_)
    by_cases he : e 0 ∈ T
    · simp [h e he]
    · simp [bump_zero hf he]
end

end LCC4
