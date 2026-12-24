import LCC4_Soft
import LCC4_Weak
import LCC3_Expand
/-! The action allows a ripple under one kind of change if and only if the integral of the second change is zero. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} {t : Test k}

lemma mix_far {e : Event} (h : ∀ᶠ z in 𝓝 e, t.H z = 0 ∧ t.y z = 0 ∧ t.nu z = 0 ∧ t.kap z = 0 ∧ t.mu z = 0 ∧ t.P z = 0 ∧ t.Q z = 0 ∧ t.Z z = 0 ∧ t.Xi z = 0 ∧ ∀ j, t.V j z = 0) :
    mix w M m st a nu mu G t e = 0 := by
  have d0 : ∀ {F : Event → ℝ}, (∀ᶠ z in 𝓝 e, F z = 0) → ∀ c, D c F e = 0 := fun h c => by
    have := D_near (F := fun _ => (0 : ℝ)) h c
    rw [this]; simp [D]
  obtain ⟨h1, h2, h3, h4, h5, h6, h7, h8, h9, h10⟩ := h.self_of_nhds
  have s : slopes t.H e = 0 := by funext c i j; exact d0 (h.mono fun z hz => by rw [hz.1]; rfl) c
  have dH : ∀ c, D c (fun z => t.H z 0 0) e = 0 := d0 (h.mono fun z hz => by rw [hz.1]; rfl)
  have dy : ∀ c, D c t.y e = 0 := d0 (h.mono fun z hz => hz.2.1)
  have dn : ∀ c, D c t.nu e = 0 := d0 (h.mono fun z hz => hz.2.2.1)
  have dk : ∀ c, D c t.kap e = 0 := d0 (h.mono fun z hz => hz.2.2.2.1)
  have dm : ∀ c, D c t.mu e = 0 := d0 (h.mono fun z hz => hz.2.2.2.2.1)
  have dV : ∀ j i, D 0 (fun z => t.V j z i) e = 0 := fun j i => d0 (h.mono fun z hz => by rw [hz.2.2.2.2.2.2.2.2.2 j]; rfl) 0
  unfold mix pushRS bitRS
  rw [s, h1, h2, h3, h4, h5, h6, h7, h8, h9]
  simp [gravRS, dH, dy, dn, dk, dm, dV, h10]

lemma total (hthr : Continuous w.thr) (hO : IsOpen T) (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (hn : ∀ s ∈ T, ContDiffAt ℝ ∞ nu s) (hm : ∀ s ∈ T, ContDiffAt ℝ ∞ mu s) (hG : Smooth T G) (ht : Good T t) :
    ∃ d : ℝ → ℝ, (∀ᶠ r in 𝓝 0, HasDerivAt (fun s => change w (spread M m st) (stir (base k a nu mu) a G r) (nudge (stir (base k a nu mu) a G r) t s)) (d r) 0) ∧
      HasDerivAt d (∫ e, mix w M m st a nu mu G t e) 0 := by
  obtain ⟨K, hK, hKT, zK, far⟩ := outside (w := w) (M := M) (m := m) (st := st) (a := a) (nu := nu) (mu := mu) hG ht
  have cdL := fun e (he : e ∈ K) => model_cd (w := w) (M := M) (m := m) (st := st) hT pa hn hm hG ht (hKT e he)
  have jL := fun e (he : e ∈ K) => model_jet (w := w) (M := M) (m := m) (st := st) (nu := nu) (mu := mu) hT pa hG ht (hKT e he)
  have out : ∫ e in K, mix w M m st a nu mu G t e = ∫ e, mix w M m st a nu mu G t e := setIntegral_eq_integral_of_forall_compl_eq_zero fun e he => mix_far (zK e he)
  rw [← out]
  have loc : ∀ e ∈ K, ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((0, 0), e), dens w (spread M m st) (nudge (stir (base k a nu mu) a G z.1.1) t z.1.2) z.2 = model w M m st a nu mu G t (z.1.1, z.1.2, z.2) := fun e he => by
    have he' := hKT e he
    have o : ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((0, 0), e), z.2 0 ∈ T :=
      (show Continuous fun z : (ℝ × ℝ) × Event => z.2 0 by fun_prop).continuousAt.eventually (hO.mem_nhds he')
    filter_upwards [o, below hthr hT hm hG ht he'] with z hz low
    exact dens_model hT hn hm hG ht hz z.1.1 z.1.2 low
  obtain ⟨L, hL⟩ : ∃ L, L = model w M m st a nu mu G t := ⟨_, rfl⟩
  obtain ⟨c, hc⟩ : ∃ c, c = mix w M m st a nu mu G t := ⟨_, rfl⟩
  obtain ⟨g, hg⟩ : ∃ g : ℝ → ℝ → Event → ℝ, ∀ r s e, g r s e = dens w (spread M m st) (nudge (stir (base k a nu mu) a G r) t s) e := ⟨_, fun _ _ _ => rfl⟩
  have g0 : ∀ r e, g r 0 e = dens w (spread M m st) (stir (base k a nu mu) a G r) e := fun r e => by rw [hg, nudge_zero]
  have eg : ∀ r s, change w (spread M m st) (stir (base k a nu mu) a G r) (nudge (stir (base k a nu mu) a G r) t s) = ∫ e, (g r s e - g r 0 e) := fun r s => by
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

lemma allowed (hthr : Continuous w.thr) (hO : IsOpen T) (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (hn : ∀ s ∈ T, ContDiffAt ℝ ∞ nu s) (hm : ∀ s ∈ T, ContDiffAt ℝ ∞ mu s) (hG : Smooth T G) (ht : Good T t)
    (z : HasDerivAt (fun s => change w (spread M m st) (base k a nu mu) (nudge (base k a nu mu) t s)) 0 0) :
    First (fun r s => change w (spread M m st) (stir (base k a nu mu) a G r) (nudge (stir (base k a nu mu) a G r) t s)) ↔ ∫ e, mix w M m st a nu mu G t e = 0 :=
  first_iff (total hthr hO hT pa hn hm hG ht) (by simp only [stir_zero]; exact z)

/-! ### one field at a time -/

def nil (k : ℕ) : Test k := ⟨fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ _ => 0⟩
lemma bump0 (T : Set ℝ) (E : Type*) [NormedAddCommGroup E] [NormedSpace ℝ E] : Bump T (fun _ : Event => (0 : E)) :=
  ⟨contDiff_const, HasCompactSupport.zero, fun e he => by simp [tsupport_eq_empty_iff.2 (show (fun _ : Event => (0 : E)) = 0 from rfl)] at he⟩
lemma good0 : Good T (nil k) := ⟨fun _ => by simp [nil, Matrix.IsSymm], fun _ _ => bump0 T ℝ, bump0 T ℝ, bump0 T ℝ, bump0 T ℝ, bump0 T ℝ, bump0 T Space, bump0 T Space, bump0 T Space, bump0 T Space, fun _ => bump0 T Space⟩

variable (F : World k)
lemma nudge_g (H : Event → Tab) (s : ℝ) : { F with g := fun e => F.g e + s • H e } = nudge F { nil k with H := H } s := by simp [nudge, nil]
lemma nudge_y (f : Event → ℝ) (s : ℝ) : { F with y := fun e => F.y e + s * f e } = nudge F { nil k with y := f } s := by simp [nudge, nil]
lemma nudge_nu (f : Event → ℝ) (s : ℝ) : { F with nu := fun e => F.nu e + s * f e } = nudge F { nil k with nu := f } s := by simp [nudge, nil]
lemma nudge_kap (f : Event → ℝ) (s : ℝ) : { F with kap := fun e => F.kap e + s * f e } = nudge F { nil k with kap := f } s := by simp [nudge, nil]
lemma nudge_mu (f : Event → ℝ) (s : ℝ) : { F with mu := fun e => F.mu e + s * f e } = nudge F { nil k with mu := f } s := by simp [nudge, nil]
lemma nudge_P (V : Event → Space) (s : ℝ) : { F with P := fun e => F.P e + s • V e } = nudge F { nil k with P := V } s := by simp [nudge, nil]
lemma nudge_Q (V : Event → Space) (s : ℝ) : { F with Q := fun e => F.Q e + s • V e } = nudge F { nil k with Q := V } s := by simp [nudge, nil]
lemma nudge_Z (V : Event → Space) (s : ℝ) : { F with Z := fun e => F.Z e + s • V e } = nudge F { nil k with Z := V } s := by simp [nudge, nil]
lemma nudge_Xi (V : Event → Space) (s : ℝ) : { F with Xi := fun e => F.Xi e + s • V e } = nudge F { nil k with Xi := V } s := by simp [nudge, nil]
/-- a change of the kind j alone -/
def one (j : Fin k) (V : Event → Space) : Fin k → Event → Space := fun l => if l = j then V else fun _ => 0
lemma bump_one {j : Fin k} {V : Event → Space} (h : Bump T V) (l : Fin k) : Bump T (one j V l) := by
  unfold one; split_ifs
  · exact h
  · exact bump0 T Space
lemma nudge_v (j : Fin k) (V : Event → Space) (s : ℝ) : { F with v := Function.update F.v j fun e => F.v j e + s • V e } = nudge F { nil k with V := one j V } s := by
  have : (Function.update F.v j fun e => F.v j e + s • V e) = fun l e => F.v l e + s • one j V l e := by
    funext l e
    by_cases h : l = j
    · subst h; simp [one]
    · simp [one, h]
  simp [nudge, nil, this]

/-- everything R1 assumes, and what of it is needed -/
structure Set1 (w : Law) (M m st : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k) : Prop where
  thr : Continuous w.thr
  op : IsOpen T
  ca : ∀ s ∈ T, ContDiffAt ℝ ∞ a s
  pa : ∀ s ∈ T, 0 < a s
  cn : ∀ s ∈ T, ContDiffAt ℝ ∞ nu s
  cm : ∀ s ∈ T, ContDiffAt ℝ ∞ mu s
  pM : ∀ j, 0 < M j
  ex : Expands w M m st T (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu
  sG : Smooth T G

variable {F}
lemma set1 (hO : IsOpen T) (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (hthr : Continuous w.thr) (hM : ∀ j, 0 < M j) (hE : Expands w M m st T (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu) (hG : Smooth T G) :
    Set1 w M m st T a nu mu G := by
  have c : ∀ (q : ℝ) (φ : ℝ → ℝ), (∀ t ∈ T, φ t = q / a t ^ 3) → ∀ s ∈ T, ContDiffAt ℝ ∞ φ s := fun q φ h s hs => by
    have : ContDiffAt ℝ ∞ (fun t => q / a t ^ 3) s := contDiffAt_const.div ((hT s hs).pow 3) (pow_pos (pa s hs) 3).ne'
    refine this.congr_of_eventuallyEq ?_
    filter_upwards [hO.mem_nhds hs] with t ht using h t ht
  exact ⟨hthr, hO, hT, pa, c _ _ hE.nu, c _ _ hE.mu, hM, hE, hG⟩

lemma Set1.steady (h : Set1 w M m st T a nu mu G) : Steady w (spread M m st) T (base k a nu mu) :=
  (x4 k w M m st T (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu h.op ⟨fun _ _ => contDiffAt_const, fun t ht => (h.ca t ht).of_le (by simp), fun _ _ => one_pos, h.pa⟩ continuousOn_const
    (fun t ht => (h.cn t ht).continuousAt.continuousWithinAt) continuousOn_const (fun t ht => (h.cm t ht).continuousAt.continuousWithinAt)).2 h.ex

/-- the action allows the ripple if and only if the second change is zero for every change of any one field -/
lemma rides_iff (h : Set1 w M m st T a nu mu G) : Rides w (spread M m st) T (base k a nu mu) a G ↔
    (∀ H : Event → Tab, (∀ e, (H e).IsSymm) → (∀ i j, Bump T fun e => H e i j) → ∫ e, mix w M m st a nu mu G { nil k with H := H } e = 0) ∧
    (∀ f, Bump T f → ∫ e, mix w M m st a nu mu G { nil k with y := f } e = 0) ∧ (∀ f, Bump T f → ∫ e, mix w M m st a nu mu G { nil k with nu := f } e = 0) ∧
    (∀ f, Bump T f → ∫ e, mix w M m st a nu mu G { nil k with kap := f } e = 0) ∧ (∀ f, Bump T f → ∫ e, mix w M m st a nu mu G { nil k with mu := f } e = 0) ∧
    (∀ V, Bump T V → ∫ e, mix w M m st a nu mu G { nil k with P := V } e = 0) ∧ (∀ V, Bump T V → ∫ e, mix w M m st a nu mu G { nil k with Q := V } e = 0) ∧
    (∀ V, Bump T V → ∫ e, mix w M m st a nu mu G { nil k with Z := V } e = 0) ∧ (∀ V, Bump T V → ∫ e, mix w M m st a nu mu G { nil k with Xi := V } e = 0) ∧
    ∀ j V, Bump T V → ∫ e, mix w M m st a nu mu G { nil k with V := one j V } e = 0 := by
  have S := h.steady
  have A := fun {t : Test k} (ht : Good T t) => allowed (w := w) (M := M) (m := m) (st := st) (t := t) h.thr h.op h.ca h.pa h.cn h.cm h.sG ht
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
end LCC4
