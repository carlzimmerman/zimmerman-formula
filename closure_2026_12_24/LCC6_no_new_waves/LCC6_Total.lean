import LCC6_Jets
import LCC5_W1
/-! With any ripple: the action allows the world if and only if the integral of the second change is zero for every change of any one field. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {R : Small k} {t : Test k}

lemma mixN_far {e : Event} (h : ∀ᶠ z in 𝓝 e, t.H z = 0 ∧ t.y z = 0 ∧ t.nu z = 0 ∧ t.kap z = 0 ∧ t.mu z = 0 ∧ t.P z = 0 ∧ t.Q z = 0 ∧ t.Z z = 0 ∧ t.Xi z = 0 ∧ ∀ j, t.V j z = 0) :
    mixN w M m st a nu mu R t e = 0 := by
  have s : slopes t.H e = 0 := by
    funext c i j
    have := D_near (F := fun _ => (0 : ℝ)) (F' := fun z => t.H z i j) (h.mono fun z hz => congrFun (congrFun hz.1 i) j) c
    unfold slopes; rw [this]; simp [D]
  have v : ∀ j i, D 0 (fun x => t.V j x i) e = 0 := fun j i => by
    have := D_near (F := fun _ => (0 : ℝ)) (F' := fun z => t.V j z i) (h.mono fun z hz => by simp only [hz.2.2.2.2.2.2.2.2.2 j]; rfl) 0
    rw [this]; simp [D]
  unfold mixN gravS bitS
  rw [mixW_far h, s, h.self_of_nhds.1, grav_none]; simp [v]

lemma totalN (hthr : Continuous w.thr) (hO : IsOpen T) (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (hn : ∀ s ∈ T, ContDiffAt ℝ ∞ nu s) (hm : ∀ s ∈ T, ContDiffAt ℝ ∞ mu s) (hR : Kept T R) (ht : Good T t) :
    ∃ d : ℝ → ℝ, (∀ᶠ r in 𝓝 0, HasDerivAt (fun s => change w (spread M m st) (layer (base k a nu mu) a (core a R) R.h r) (nudge (layer (base k a nu mu) a (core a R) R.h r) t s)) (d r) 0) ∧
      HasDerivAt d (∫ e, mixN w M m st a nu mu R t e) 0 := by
  obtain ⟨K, hK, hKT, zK, far⟩ := outsideB (w := w) (M := M) (m := m) (st := st) (a := a) (nu := nu) (mu := mu) (β := R.h) (core_smooth hT pa hR) ht
  have cdL := fun e (he : e ∈ K) => model_cdB (w := w) (M := M) (m := m) (st := st) hT pa hn hm (core_smooth hT pa hR) hR.h ht (hKT e he)
  have jL := fun e (he : e ∈ K) => model_jetN (w := w) (M := M) (m := m) (st := st) (nu := nu) (mu := mu) hT pa hR ht hO (hKT e he)
  have out : ∫ e in K, mixN w M m st a nu mu R t e = ∫ e, mixN w M m st a nu mu R t e := setIntegral_eq_integral_of_forall_compl_eq_zero fun e he => mixN_far (zK e he)
  rw [← out]
  have loc : ∀ e ∈ K, ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((0, 0), e), dens w (spread M m st) (nudge (layer (base k a nu mu) a (core a R) R.h z.1.1) t z.1.2) z.2 = modelB w M m st a nu mu (core a R) R.h t (z.1.1, z.1.2, z.2) := fun e he => by
    have he' := hKT e he
    have o : ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((0, 0), e), z.2 0 ∈ T :=
      (show Continuous fun z : (ℝ × ℝ) × Event => z.2 0 by fun_prop).continuousAt.eventually (hO.mem_nhds he')
    filter_upwards [o, belowB hthr hT hm (core_smooth hT pa hR) hR.h ht he'] with z hz low
    exact dens_modelB hT hn hm (core_smooth hT pa hR) hR.h ht hz z.1.1 z.1.2 low
  obtain ⟨L, hL⟩ : ∃ L, L = modelB w M m st a nu mu (core a R) R.h t := ⟨_, rfl⟩
  obtain ⟨c, hc⟩ : ∃ c, c = mixN w M m st a nu mu R t := ⟨_, rfl⟩
  obtain ⟨g, hg⟩ : ∃ g : ℝ → ℝ → Event → ℝ, ∀ r s e, g r s e = dens w (spread M m st) (nudge (layer (base k a nu mu) a (core a R) R.h r) t s) e := ⟨_, fun _ _ _ => rfl⟩
  have g0 : ∀ r e, g r 0 e = dens w (spread M m st) (layer (base k a nu mu) a (core a R) R.h r) e := fun r e => by rw [hg, nudge_zero]
  have eg : ∀ r s, change w (spread M m st) (layer (base k a nu mu) a (core a R) R.h r) (nudge (layer (base k a nu mu) a (core a R) R.h r) t s) = ∫ e, (g r s e - g r 0 e) := fun r s => by
    unfold change; simp only [hg, nudge_zero]
  simp only [← hg, ← g0, ← hL] at loc far
  simp only [eg]
  rw [← hL] at cdL
  simp only [← hL, ← hc] at jL
  rw [← hc]
  clear hL hc hg g0 eg out zK
  have near : ∀ᶠ p : ℝ × ℝ in 𝓝 (0, 0), ∀ e ∈ K, g p.1 p.2 e = L (p.1, p.2, e) :=
    hK.eventually_forall_of_forall_eventually (P := fun (p : ℝ × ℝ) (e : Event) => g p.1 p.2 e = L (p.1, p.2, e)) loc
  have near0 : ∀ᶠ p : ℝ × ℝ in 𝓝 (0, 0), ∀ e ∈ K, g p.1 0 e = L (p.1, 0, e) :=
    ((show Continuous fun p : ℝ × ℝ => (p.1, (0 : ℝ)) by fun_prop).tendsto (0, 0)).eventually near
  exact plane hK cdL (f := fun r s e => g r s e - g r 0 e) (by filter_upwards [near, near0] with p h1 h2 e he; rw [h1 e he, h2 e he]) far jL

lemma allowedN (hthr : Continuous w.thr) (hO : IsOpen T) (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (hn : ∀ s ∈ T, ContDiffAt ℝ ∞ nu s) (hm : ∀ s ∈ T, ContDiffAt ℝ ∞ mu s) (hR : Kept T R) (ht : Good T t)
    (z : HasDerivAt (fun s => change w (spread M m st) (base k a nu mu) (nudge (base k a nu mu) t s)) 0 0) :
    First (fun r s => change w (spread M m st) (layer (base k a nu mu) a (core a R) R.h r) (nudge (layer (base k a nu mu) a (core a R) R.h r) t s)) ↔ ∫ e, mixN w M m st a nu mu R t e = 0 :=
  first_iff (totalN hthr hO hT pa hn hm hR ht) (by simp only [layer_zero]; exact z)

/-- the action allows the ripple if and only if the second change is zero for every change of any one field -/
lemma allowsN_iff (hh : Home w M m st T a nu mu) (hR : Kept T R) : Allows w (spread M m st) T (lay (cosmos k a nu mu) R) ↔
    (∀ H : Event → Tab, (∀ e, (H e).IsSymm) → (∀ i j, Bump T fun e => H e i j) → ∫ e, mixN w M m st a nu mu R { nil k with H := H } e = 0) ∧
    (∀ f, Bump T f → ∫ e, mixN w M m st a nu mu R { nil k with y := f } e = 0) ∧ (∀ f, Bump T f → ∫ e, mixN w M m st a nu mu R { nil k with nu := f } e = 0) ∧
    (∀ f, Bump T f → ∫ e, mixN w M m st a nu mu R { nil k with kap := f } e = 0) ∧ (∀ f, Bump T f → ∫ e, mixN w M m st a nu mu R { nil k with mu := f } e = 0) ∧
    (∀ V, Bump T V → ∫ e, mixN w M m st a nu mu R { nil k with P := V } e = 0) ∧ (∀ V, Bump T V → ∫ e, mixN w M m st a nu mu R { nil k with Q := V } e = 0) ∧
    (∀ V, Bump T V → ∫ e, mixN w M m st a nu mu R { nil k with Z := V } e = 0) ∧ (∀ V, Bump T V → ∫ e, mixN w M m st a nu mu R { nil k with Xi := V } e = 0) ∧
    ∀ j V, Bump T V → ∫ e, mixN w M m st a nu mu R { nil k with V := one j V } e = 0 := by
  have h : Set1 w M m st T a nu mu (core a R) := hh.set1 (core_smooth hh.smooth hh.pos hR)
  have S := h.steady
  change Allows w (spread M m st) T (layer (base k a nu mu) a (core a R) R.h) ↔ _
  have A := fun {t : Test k} (ht : Good T t) => allowedN (w := w) (M := M) (m := m) (st := st) (t := t) h.thr h.op h.ca h.pa h.cn h.cm hR ht
  have aH := fun (H : Event → Tab) (h1 : ∀ e, (H e).IsSymm) (h2 : ∀ i j, Bump T fun e => H e i j) => A (t := { nil k with H := H }) { good0 (k := k) (T := T) with symm := h1, H := h2 } (by simp only [← nudge_g]; exact S.metric H h1 h2)
  have ay := fun (f : Event → ℝ) (hf : Bump T f) => A (t := { nil k with y := f }) { good0 (k := k) (T := T) with y := hf } (by simp only [← nudge_y]; exact S.y f hf)
  have an := fun (f : Event → ℝ) (hf : Bump T f) => A (t := { nil k with nu := f }) { good0 (k := k) (T := T) with nu := hf } (by simp only [← nudge_nu]; exact S.nu f hf)
  have ak := fun (f : Event → ℝ) (hf : Bump T f) => A (t := { nil k with kap := f }) { good0 (k := k) (T := T) with kap := hf } (by simp only [← nudge_kap]; exact S.kap f hf)
  have am := fun (f : Event → ℝ) (hf : Bump T f) => A (t := { nil k with mu := f }) { good0 (k := k) (T := T) with mu := hf } (by simp only [← nudge_mu]; exact S.mu f hf)
  have aP := fun (f : Event → Space) (hf : Bump T f) => A (t := { nil k with P := f }) { good0 (k := k) (T := T) with P := hf } (by simp only [← nudge_P]; exact S.P f hf)
  have aQ := fun (f : Event → Space) (hf : Bump T f) => A (t := { nil k with Q := f }) { good0 (k := k) (T := T) with Q := hf } (by simp only [← nudge_Q]; exact S.Q f hf)
  have aZ := fun (f : Event → Space) (hf : Bump T f) => A (t := { nil k with Z := f }) { good0 (k := k) (T := T) with Z := hf } (by simp only [← nudge_Z]; exact S.Z f hf)
  have aX := fun (f : Event → Space) (hf : Bump T f) => A (t := { nil k with Xi := f }) { good0 (k := k) (T := T) with Xi := hf } (by simp only [← nudge_Xi]; exact S.Xi f hf)
  have aV := fun (j : Fin k) (f : Event → Space) (hf : Bump T f) => A (t := { nil k with V := one j f })
    { good0 (k := k) (T := T) with V := bump_one hf } (by simp only [← nudge_v]; exact S.v j f hf)
  simp only [← nudge_g, ← nudge_y, ← nudge_nu, ← nudge_kap, ← nudge_mu, ← nudge_P, ← nudge_Q, ← nudge_Z, ← nudge_Xi, ← nudge_v] at aH ay an ak am aP aQ aZ aX aV
  constructor
  · intro R
    exact ⟨fun H h1 h2 => (aH H h1 h2).1 (R.metric H h1 h2), fun f hf => (ay f hf).1 (R.y f hf), fun f hf => (an f hf).1 (R.nu f hf), fun f hf => (ak f hf).1 (R.kap f hf), fun f hf => (am f hf).1 (R.mu f hf),
      fun f hf => (aP f hf).1 (R.P f hf), fun f hf => (aQ f hf).1 (R.Q f hf), fun f hf => (aZ f hf).1 (R.Z f hf), fun f hf => (aX f hf).1 (R.Xi f hf), fun j f hf => (aV j f hf).1 (R.v j f hf)⟩
  · rintro ⟨bH, by', bn, bk, bm, bP, bQ, bZ, bX, bV⟩
    exact ⟨fun H h1 h2 => (aH H h1 h2).2 (bH H h1 h2), fun f hf => (ay f hf).2 (by' f hf), fun f hf => (an f hf).2 (bn f hf), fun f hf => (ak f hf).2 (bk f hf), fun f hf => (am f hf).2 (bm f hf),
      fun f hf => (aP f hf).2 (bP f hf), fun f hf => (aQ f hf).2 (bQ f hf), fun f hf => (aZ f hf).2 (bZ f hf), fun f hf => (aX f hf).2 (bX f hf), fun j f hf => (aV j f hf).2 (bV j f hf)⟩
end
end LCC6
