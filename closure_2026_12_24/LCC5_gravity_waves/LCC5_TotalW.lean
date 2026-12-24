import LCC5_SoftW
/-! With a wave in it too: the action allows the world if and only if the integral of the second change is zero. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2 LCC3 LCC4

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} {γ : Event → Fin 3 → Fin 3 → ℝ} {t : Test k}

lemma gravW_zero (a p : ℝ) (g : Fin 4 → Fin 4 → ℝ) (d : Fin 4 → Fin 4 → Fin 4 → ℝ) (lam Lam : ℝ) : gravW a p g d 0 0 lam Lam = 0 := by simp [gravW, lagW, thW, gH]

lemma mixW_far {e : Event} (h : ∀ᶠ z in 𝓝 e, t.H z = 0 ∧ t.y z = 0 ∧ t.nu z = 0 ∧ t.kap z = 0 ∧ t.mu z = 0 ∧ t.P z = 0 ∧ t.Q z = 0 ∧ t.Z z = 0 ∧ t.Xi z = 0 ∧ ∀ j, t.V j z = 0) :
    mixW w M m st a nu mu G γ t e = 0 := by
  have s : slopes t.H e = 0 := by
    funext c i j
    have := D_near (F := fun _ => (0 : ℝ)) (F' := fun z => t.H z i j) (h.mono fun z hz => congrFun (congrFun hz.1 i) j) c
    unfold slopes; rw [this]; simp [D]
  unfold mixW
  rw [mix_far h, s, h.self_of_nhds.1, gravW_zero]; simp

lemma totalW (hthr : Continuous w.thr) (hO : IsOpen T) (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (hn : ∀ s ∈ T, ContDiffAt ℝ ∞ nu s) (hm : ∀ s ∈ T, ContDiffAt ℝ ∞ mu s) (hG : Smooth T G) (hγ : Bent T γ) (ht : Good T t) :
    ∃ d : ℝ → ℝ, (∀ᶠ r in 𝓝 0, HasDerivAt (fun s => change w (spread M m st) (sway (base k a nu mu) a G γ r) (nudge (sway (base k a nu mu) a G γ r) t s)) (d r) 0) ∧
      HasDerivAt d (∫ e, mixW w M m st a nu mu G γ t e) 0 := by
  obtain ⟨K, hK, hKT, zK, far⟩ := outsideW (w := w) (M := M) (m := m) (st := st) (a := a) (nu := nu) (mu := mu) (γ := γ) hG ht
  have cdL := fun e (he : e ∈ K) => model_cdW (w := w) (M := M) (m := m) (st := st) hT pa hn hm hG hγ ht (hKT e he)
  have jL := fun e (he : e ∈ K) => model_jetW (w := w) (M := M) (m := m) (st := st) (nu := nu) (mu := mu) hT pa hG hγ ht hO (hKT e he)
  have out : ∫ e in K, mixW w M m st a nu mu G γ t e = ∫ e, mixW w M m st a nu mu G γ t e := setIntegral_eq_integral_of_forall_compl_eq_zero fun e he => mixW_far (zK e he)
  rw [← out]
  have loc : ∀ e ∈ K, ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((0, 0), e), dens w (spread M m st) (nudge (sway (base k a nu mu) a G γ z.1.1) t z.1.2) z.2 = modelW w M m st a nu mu G γ t (z.1.1, z.1.2, z.2) := fun e he => by
    have he' := hKT e he
    have o : ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((0, 0), e), z.2 0 ∈ T :=
      (show Continuous fun z : (ℝ × ℝ) × Event => z.2 0 by fun_prop).continuousAt.eventually (hO.mem_nhds he')
    filter_upwards [o, belowW hthr hT hm hG hγ.smooth ht he'] with z hz low
    exact dens_modelW hT hn hm hG hγ.smooth ht hz z.1.1 z.1.2 low
  obtain ⟨L, hL⟩ : ∃ L, L = modelW w M m st a nu mu G γ t := ⟨_, rfl⟩
  obtain ⟨c, hc⟩ : ∃ c, c = mixW w M m st a nu mu G γ t := ⟨_, rfl⟩
  obtain ⟨g, hg⟩ : ∃ g : ℝ → ℝ → Event → ℝ, ∀ r s e, g r s e = dens w (spread M m st) (nudge (sway (base k a nu mu) a G γ r) t s) e := ⟨_, fun _ _ _ => rfl⟩
  have g0 : ∀ r e, g r 0 e = dens w (spread M m st) (sway (base k a nu mu) a G γ r) e := fun r e => by rw [hg, nudge_zero]
  have eg : ∀ r s, change w (spread M m st) (sway (base k a nu mu) a G γ r) (nudge (sway (base k a nu mu) a G γ r) t s) = ∫ e, (g r s e - g r 0 e) := fun r s => by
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

lemma allowedW (hthr : Continuous w.thr) (hO : IsOpen T) (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (hn : ∀ s ∈ T, ContDiffAt ℝ ∞ nu s) (hm : ∀ s ∈ T, ContDiffAt ℝ ∞ mu s) (hG : Smooth T G) (hγ : Bent T γ) (ht : Good T t)
    (z : HasDerivAt (fun s => change w (spread M m st) (base k a nu mu) (nudge (base k a nu mu) t s)) 0 0) :
    First (fun r s => change w (spread M m st) (sway (base k a nu mu) a G γ r) (nudge (sway (base k a nu mu) a G γ r) t s)) ↔ ∫ e, mixW w M m st a nu mu G γ t e = 0 :=
  first_iff (totalW hthr hO hT pa hn hm hG hγ ht) (by simp only [sway_zero]; exact z)

/-- the action allows the ripple if and only if the second change is zero for every change of any one field -/
lemma allows_iff (h : Set1 w M m st T a nu mu G) (hγ : Bent T γ) : Allows w (spread M m st) T (sway (base k a nu mu) a G γ) ↔
    (∀ H : Event → Tab, (∀ e, (H e).IsSymm) → (∀ i j, Bump T fun e => H e i j) → ∫ e, mixW w M m st a nu mu G γ { nil k with H := H } e = 0) ∧
    (∀ f, Bump T f → ∫ e, mixW w M m st a nu mu G γ { nil k with y := f } e = 0) ∧ (∀ f, Bump T f → ∫ e, mixW w M m st a nu mu G γ { nil k with nu := f } e = 0) ∧
    (∀ f, Bump T f → ∫ e, mixW w M m st a nu mu G γ { nil k with kap := f } e = 0) ∧ (∀ f, Bump T f → ∫ e, mixW w M m st a nu mu G γ { nil k with mu := f } e = 0) ∧
    (∀ V, Bump T V → ∫ e, mixW w M m st a nu mu G γ { nil k with P := V } e = 0) ∧ (∀ V, Bump T V → ∫ e, mixW w M m st a nu mu G γ { nil k with Q := V } e = 0) ∧
    (∀ V, Bump T V → ∫ e, mixW w M m st a nu mu G γ { nil k with Z := V } e = 0) ∧ (∀ V, Bump T V → ∫ e, mixW w M m st a nu mu G γ { nil k with Xi := V } e = 0) ∧
    ∀ j V, Bump T V → ∫ e, mixW w M m st a nu mu G γ { nil k with V := one j V } e = 0 := by
  have S := h.steady
  have A := fun {t : Test k} (ht : Good T t) => allowedW (w := w) (M := M) (m := m) (st := st) (t := t) h.thr h.op h.ca h.pa h.cn h.cm h.sG hγ ht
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

end LCC5
