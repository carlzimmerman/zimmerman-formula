import LCC6_Soft
/-! Functions of place and time that are smooth at the times T, two of them the same if they agree there: a commutative algebra, and the four slopes are linear maps of it that commute and obey the product rule. So equations between slopes become plain algebra. -/
open Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

section
variable {T : Opens ℝ}

/-- a function on the slab, 0 elsewhere -/
noncomputable def fill (F : {e : Event // e 0 ∈ T} → ℝ) (e : Event) : ℝ := by classical exact if h : e 0 ∈ T then F ⟨e, h⟩ else 0
lemma fill_in (F : {e : Event // e 0 ∈ T} → ℝ) {e : Event} (he : e 0 ∈ T) : fill F e = F ⟨e, he⟩ := by simp [fill, he]
lemma nearT {e : Event} (he : e 0 ∈ T) : ∀ᶠ z : Event in 𝓝 e, z 0 ∈ T := (continuous_apply (0 : Fin 4)).continuousAt.eventually (T.isOpen.mem_nhds he)
lemma fill_near {F : {e : Event // e 0 ∈ T} → ℝ} {G : Event → ℝ} (h : ∀ e (he : e 0 ∈ T), F ⟨e, he⟩ = G e) {e : Event} (he : e 0 ∈ T) : fill F =ᶠ[𝓝 e] G :=
  (nearT he).mono fun z hz => by rw [fill_in F hz, h]

/-- the algebra -/
noncomputable def Slab (T : Opens ℝ) : Subalgebra ℝ ({e : Event // e 0 ∈ T} → ℝ) where
  carrier := {F | ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ ∞ (fill F) e}
  mul_mem' {F G} hF hG e he := ((hF e he).mul (hG e he)).congr_of_eventuallyEq (fill_near (fun z hz => by simp [fill_in _ hz]) he)
  add_mem' {F G} hF hG e he := ((hF e he).add (hG e he)).congr_of_eventuallyEq (fill_near (fun z hz => by simp [fill_in _ hz]) he)
  algebraMap_mem' q e he := (contDiffAt_const (c := q)).congr_of_eventuallyEq (fill_near (fun z hz => by simp) he)

abbrev S (T : Opens ℝ) := ↥(Slab T)

/-- the value at a place and time -/
noncomputable def ev (e : Event) (he : e 0 ∈ T) : S T →ₐ[ℝ] ℝ := (Pi.evalAlgHom ℝ (fun _ : {e : Event // e 0 ∈ T} => ℝ) ⟨e, he⟩).comp (Slab T).val
lemma ev_fill (F : S T) {e : Event} (he : e 0 ∈ T) : ev e he F = fill F.1 e := (fill_in _ he).symm
lemma S.ext' {F G : S T} (h : ∀ e (he : e 0 ∈ T), ev e he F = ev e he G) : F = G := Subtype.ext (funext fun e => h e.1 e.2)

/-- a smooth function as a member -/
noncomputable def mk (F : Event → ℝ) (hF : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ ∞ F e) : S T := ⟨fun e => F e.1, fun e he => (hF e he).congr_of_eventuallyEq (fill_near (fun _ _ => rfl) he)⟩
@[simp] lemma ev_mk {F : Event → ℝ} (hF : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ ∞ F e) {e : Event} (he : e 0 ∈ T) : ev e he (mk F hF) = F e := rfl

/-- a slope -/
noncomputable def d (c : Fin 4) : S T →ₗ[ℝ] S T where
  toFun F := mk (D c (fill F.1)) fun e he => cd_D (F.2 e he) c
  map_add' F G := S.ext' fun e he => by
    rw [map_add, ev_mk, ev_mk, ev_mk, ← ((HasD.of (c := c) (F.2 e he)).add (HasD.of (c := c) (G.2 e he))).v]
    exact D_near (fill_near (fun z hz => by simp [fill_in _ hz]) he) c
  map_smul' q F := S.ext' fun e he => by
    rw [RingHom.id_apply, map_smul, ev_mk, ev_mk, smul_eq_mul, ← ((HasD.of (c := c) (F.2 e he)).cmul q).v]
    exact D_near (fill_near (fun z hz => by simp [fill_in _ hz]) he) c
lemma ev_d (c : Fin 4) (F : S T) {e : Event} (he : e 0 ∈ T) : ev e he (d c F) = D c (fill F.1) e := rfl
lemma d_mk (c : Fin 4) {F : Event → ℝ} (hF : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ ∞ F e) : d c (mk F hF) = mk (D c F) fun e he => cd_D (hF e he) c :=
  S.ext' fun e he => by rw [ev_d, ev_mk]; exact D_near (fill_near (fun _ _ => rfl) he) c
lemma mk_same {F G : Event → ℝ} (hF : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ ∞ F e) (hG : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ ∞ G e) (h : ∀ e : Event, e 0 ∈ T → F e = G e) : mk F hF = mk G hG := S.ext' h

lemma d_comm (c c' : Fin 4) (F : S T) : d c (d c' F) = d c' (d c F) := S.ext' fun e he => by
  have h : ∀ c c', ev e he (d c (d c' F)) = D c (D c' (fill F.1)) e := fun c c' => by rw [ev_d]; exact D_near (fill_near (fun _ _ => rfl) he) c
  rw [h, h]; exact D_comm (F.2 e he) c c'
lemma d_mul (c : Fin 4) (F G : S T) : d c (F * G) = d c F * G + F * d c G := S.ext' fun e he => by
  have dF := (F.2 e he).differentiableAt (by simp)
  have dG := (G.2 e he).differentiableAt (by simp)
  have q : ev e he (d c (F * G)) = D c (fun z => fill F.1 z * fill G.1 z) e := D_near (fill_near (fun z hz => by simp [fill_in _ hz]) he) c
  rw [q, D_mul dF dG, map_add, map_mul, map_mul, ev_d, ev_d, ev_fill, ev_fill]; ring

/-- a function of time alone -/
noncomputable def tm (φ : ℝ → ℝ) (h : ∀ s ∈ T, ContDiffAt ℝ ∞ φ s) : S T := mk (fun e => φ (e 0)) fun e he => time_cd (h _ he)
@[simp] lemma ev_tm {φ : ℝ → ℝ} (h : ∀ s ∈ T, ContDiffAt ℝ ∞ φ s) {e : Event} (he : e 0 ∈ T) : ev e he (tm φ h) = φ (e 0) := rfl
lemma cd_deriv {φ : ℝ → ℝ} {s : ℝ} (h : ContDiffAt ℝ ∞ φ s) : ContDiffAt ℝ ∞ (deriv φ) s := by
  have : ContDiffAt ℝ ∞ (fun x => fderiv ℝ φ x 1) s := (h.fderiv_right (m := ∞) (by simp)).clm_apply contDiffAt_const
  exact this.congr_of_eventuallyEq (Eventually.of_forall fun x => by simp)
@[simp] lemma d_tm (i : Fin 3) {φ : ℝ → ℝ} (h : ∀ s ∈ T, ContDiffAt ℝ ∞ φ s) : d i.succ (tm φ h) = 0 := by
  unfold tm; rw [d_mk]
  exact S.ext' fun e he => by rw [ev_mk, map_zero, timeline]
lemma d0_tm {φ : ℝ → ℝ} (h : ∀ s ∈ T, ContDiffAt ℝ ∞ φ s) : d 0 (tm φ h) = tm (deriv φ) fun s hs => cd_deriv (h s hs) := by
  unfold tm; rw [d_mk]
  exact S.ext' fun e he => by rw [ev_mk, ev_mk, timeD (((h _ he).differentiableAt (by simp)).hasDerivAt)]

/-- the sum of the slopes twice in space -/
noncomputable def lp (F : S T) : S T := ∑ i : Fin 3, d i.succ (d i.succ F)
lemma ev_lp {F : Event → ℝ} (hF : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ ∞ F e) {e : Event} (he : e 0 ∈ T) : ev e he (lp (mk F hF)) = lap F e := by
  simp only [lp, lap, map_sum, d_mk, ev_mk]
end
end LCC6
