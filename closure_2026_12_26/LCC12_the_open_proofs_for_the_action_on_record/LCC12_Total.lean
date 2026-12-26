import LCC12_More
/-! With any ripple in the fields and in the helper: the action on record allows the world if and only if the integral of the second change is zero for every change of any one field and of the helper. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC12
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {R : Small k} {t : Test k} {l V : Event → Space}

/-- the whole second change -/
noncomputable def mixE (w : Law) (M m st : Fin k → ℝ) (a nu mu : ℝ → ℝ) (R : Small k) (l : Event → Space) (t : Test k) (V : Event → Space) (e : Event) : ℝ :=
  mixN w M m st a nu mu R t e + mixH w.c.G a R.h t l V e

lemma falls_near {F F' : World k} {e : Event} (g : F'.g =ᶠ[𝓝 e] F.g) (y : F'.y e = F.y e) (kap : F'.kap e = F.kap e) (P : F'.P e = F.P e) (Q : F'.Q e = F.Q e) : falls F' e = falls F e := by
  have L : ∀ X : Space, LCC9.lift F'.g X e = LCC9.lift F.g X e := fun X => by
    unfold LCC9.lift along
    have a : ∀ i : Fin 3, D i.succ (fun z => lapse (F'.g z)) e = D i.succ (fun z => lapse (F.g z)) e := fun i => D_near (g.mono fun z hz => by simp only [hz]) _
    simp only [a, g.self_of_nhds]
  unfold falls
  rw [L, L, y, kap, P, Q, g.self_of_nhds]

lemma mixH_far {g : ℝ} {β : Event → Tab} {e : Event} (h : ∀ᶠ z in 𝓝 e, t.H z = 0) (h' : ∀ᶠ z in 𝓝 e, V z = 0) : mixH g a β t l V e = 0 := by
  have s : slopes t.H e = 0 := by
    funext c i j
    have := D_near (F := fun _ => (0 : ℝ)) (F' := fun z => t.H z i j) (h.mono fun z hz => congrFun (congrFun hz i) j) c
    unfold slopes; rw [this]; simp [D]
  have d : LCC4.div V e = 0 := by
    unfold LCC4.div
    refine Finset.sum_eq_zero fun i _ => ?_
    have := D_near (F := fun _ => (0 : ℝ)) (F' := fun z => V z i) (h'.mono fun z hz => by simp only [hz]; rfl) i.succ
    rw [this]; simp [D]
  unfold mixH lean1
  rw [s, d, h.self_of_nhds]; simp

lemma totalE (h : w.lam = 0) (hthr : Continuous w.thr) (hO : IsOpen T) (hT : ∀ s ∈ T, ContDiffAt ℝ ∞ a s) (pa : ∀ s ∈ T, 0 < a s) (hn : ∀ s ∈ T, ContDiffAt ℝ ∞ nu s) (hm : ∀ s ∈ T, ContDiffAt ℝ ∞ mu s) (hR : Kept T R) (ht : LCC4.Good T t)
    (hl : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l e) (hV : Bump T V) :
    ∃ d : ℝ → ℝ, (∀ᶠ r in 𝓝 0, HasDerivAt (fun s => change w (spread M m st) (layer (base k a nu mu) a (core a R) R.h r) (fun e => r • l e) (nudge (layer (base k a nu mu) a (core a R) R.h r) t s) fun e => r • l e + s • V e) (d r) 0) ∧
      HasDerivAt d (∫ e, mixE w M m st a nu mu R l t V e) 0 := by
  obtain ⟨K0, hK0, hKT0, zK0, far0⟩ := outsideB (w := w) (M := M) (m := m) (st := st) (a := a) (nu := nu) (mu := mu) (β := R.h) (core_smooth hT pa hR) ht
  obtain ⟨K, kdef⟩ : ∃ K, K = K0 ∪ tsupport V := ⟨_, rfl⟩
  have hK : IsCompact K := by rw [kdef]; exact hK0.union hV.2.1.isCompact
  have hKT : ∀ e ∈ K, e 0 ∈ T := fun e he => by
    rw [kdef] at he; exact he.elim (hKT0 e) (hV.2.2 e)
  have n0 : ∀ e ∉ K, e ∉ K0 := fun e he h => he (by rw [kdef]; exact Or.inl h)
  have nV : ∀ e ∉ K, ∀ᶠ z in 𝓝 e, V z = 0 := fun e he => by
    have : e ∉ tsupport V := fun h => he (by rw [kdef]; exact Or.inr h)
    filter_upwards [(isClosed_tsupport V).isOpen_compl.mem_nhds this] with z hz using image_eq_zero_of_notMem_tsupport hz
  have far : ∀ᶠ r in 𝓝 (0 : ℝ), ∀ s, ∀ e ∉ K, LCC11.dens w (spread M m st) (nudge (layer (base k a nu mu) a (core a R) R.h r) t s) (fun e => r • l e + s • V e) e -
      LCC11.dens w (spread M m st) (layer (base k a nu mu) a (core a R) R.h r) (fun e => r • l e) e = 0 := by
    filter_upwards [far0] with r hr s e he
    have z := zK0 e (n0 e he)
    have z0 := z.self_of_nhds
    have b := hr s e (n0 e he)
    have g : (nudge (layer (base k a nu mu) a (core a R) R.h r) t s).g =ᶠ[𝓝 e] (layer (base k a nu mu) a (core a R) R.h r).g := z.mono fun z hz => by simp only [nudge, hz.1, smul_zero, add_zero]
    have q : (fun e => r • l e + s • V e) =ᶠ[𝓝 e] fun e => r • l e := (nV e he).mono fun z hz => by simp only [hz, smul_zero, add_zero]
    have f : falls (nudge (layer (base k a nu mu) a (core a R) R.h r) t s) e = falls (layer (base k a nu mu) a (core a R) R.h r) e := falls_near g (by simp only [nudge, z0.2.1, mul_zero, add_zero])
      (by simp only [nudge, z0.2.2.2.1, mul_zero, add_zero]) (by simp only [nudge, z0.2.2.2.2.2.1, smul_zero, add_zero]) (by simp only [nudge, z0.2.2.2.2.2.2.1, smul_zero, add_zero])
    rw [dens_parts h, dens_parts h, f, part_near g q]; linarith
  have hKe := fun e (he : e ∈ K) => hKT e he
  have cdL := fun e (he : e ∈ K) => (model_cdB (w := w) (M := M) (m := m) (st := st) hT pa hn hm (core_smooth hT pa hR) hR.h ht (hKT e he)).add
    (more_cd (G := core a R) (β := R.h) hT pa (core_smooth hT pa hR) hR.h ht hl hV.1 w.c.G (hKT e he))
  have jL : ∀ e ∈ K, ∃ x y z, Jet (fun r s => modelB w M m st a nu mu (core a R) R.h t (r, s, e) + (fallB a (core a R) R.h t (r, s, e) + helpB w.c.G a R.h t l V (r, s, e))) x y z (mixE w M m st a nu mu R l t V e) := fun e he => by
    obtain ⟨x, y, z, J⟩ := model_jetN (w := w) (M := M) (m := m) (st := st) (nu := nu) (mu := mu) hT pa hR ht hO (hKT e he)
    obtain ⟨x', y', z', J'⟩ := more_jet (G := core a R) (β := R.h) hT pa hR.symm hO hR.h ht l V w.c.G (hKT e he)
    exact ⟨_, _, _, J.add J'⟩
  have zK : ∀ e ∉ K, mixE w M m st a nu mu R l t V e = 0 := fun e he => by
    unfold mixE; rw [mixN_far (zK0 e (n0 e he)), mixH_far ((zK0 e (n0 e he)).mono fun z hz => hz.1) (nV e he), add_zero]
  have out : ∫ e in K, mixE w M m st a nu mu R l t V e = ∫ e, mixE w M m st a nu mu R l t V e := setIntegral_eq_integral_of_forall_compl_eq_zero fun e he => zK e he
  rw [← out]
  have loc : ∀ e ∈ K, ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((0, 0), e), LCC11.dens w (spread M m st) (nudge (layer (base k a nu mu) a (core a R) R.h z.1.1) t z.1.2) (fun e => z.1.1 • l e + z.1.2 • V e) z.2 =
      modelB w M m st a nu mu (core a R) R.h t (z.1.1, z.1.2, z.2) + (fallB a (core a R) R.h t (z.1.1, z.1.2, z.2) + helpB w.c.G a R.h t l V (z.1.1, z.1.2, z.2)) := fun e he => by
    have he' := hKT e he
    have o : ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((0, 0), e), z.2 0 ∈ T :=
      (show Continuous fun z : (ℝ × ℝ) × Event => z.2 0 by fun_prop).continuousAt.eventually (hO.mem_nhds he')
    obtain ⟨g1, -, g2⟩ := gatB_cd (a := a) (β := R.h) (t := t) hT hR.h ht he'
    have d1 : (gatB a R.h t (0, 0, e) e).det < 0 := by rw [g2]; exact even_neg one_pos (pa _ he')
    have d2 : (gatB a R.h t (0, 0, e) e)⁻¹ 0 0 < 0 := by rw [g2]; exact even_i00 one_pos (pa _ he')
    have re : ContinuousAt (fun z : (ℝ × ℝ) × Event => ((z.1.1, z.1.2, z.2) : Z)) ((0, 0), e) := by fun_prop
    have o1 : ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((0, 0), e), (gatB a R.h t (z.1.1, z.1.2, z.2) z.2).det < 0 := by
      have c : ContinuousAt (fun z : Z => (gatB a R.h t z z.2.2).det) (0, 0, e) := (cd_det g1).continuousAt
      exact re.eventually (c.eventually_lt continuousAt_const d1)
    have o2 : ∀ᶠ z : (ℝ × ℝ) × Event in 𝓝 ((0, 0), e), (gatB a R.h t (z.1.1, z.1.2, z.2) z.2)⁻¹ 0 0 < 0 := by
      have c : ContinuousAt (fun z : Z => (gatB a R.h t z z.2.2)⁻¹ 0 0) (0, 0, e) := (LCC2.cd_inv (g := fun z : Z => gatB a R.h t z z.2.2) g1 d1.ne 0 0).continuousAt
      exact re.eventually (c.eventually_lt continuousAt_const d2)
    filter_upwards [o, belowB hthr hT hm (core_smooth hT pa hR) hR.h ht he', o1, o2] with z hz low c1 c2
    rw [dens_more h hT hR.h ht hl hV.1 hz z.1.1 z.1.2 c1 c2, dens_modelB hT hn hm (core_smooth hT pa hR) hR.h ht hz z.1.1 z.1.2 low, add_assoc]
  obtain ⟨L, hL⟩ : ∃ L : Z → ℝ, L = fun z => modelB w M m st a nu mu (core a R) R.h t z + (fallB a (core a R) R.h t z + helpB w.c.G a R.h t l V z) := ⟨_, rfl⟩
  obtain ⟨c, hc⟩ : ∃ c, c = mixE w M m st a nu mu R l t V := ⟨_, rfl⟩
  obtain ⟨g, hg⟩ : ∃ g : ℝ → ℝ → Event → ℝ, ∀ r s e, g r s e = LCC11.dens w (spread M m st) (nudge (layer (base k a nu mu) a (core a R) R.h r) t s) (fun e => r • l e + s • V e) e := ⟨_, fun _ _ _ => rfl⟩
  have g0 : ∀ r e, g r 0 e = LCC11.dens w (spread M m st) (layer (base k a nu mu) a (core a R) R.h r) (fun e => r • l e) e := fun r e => by
    rw [hg, nudge_zero]; simp only [zero_smul, add_zero]
  have eg : ∀ r s, change w (spread M m st) (layer (base k a nu mu) a (core a R) R.h r) (fun e => r • l e) (nudge (layer (base k a nu mu) a (core a R) R.h r) t s) (fun e => r • l e + s • V e) = ∫ e, (g r s e - g r 0 e) := fun r s => by
    unfold change; simp only [g0]; simp only [hg]
  have L' : ∀ r s e, modelB w M m st a nu mu (core a R) R.h t (r, s, e) + (fallB a (core a R) R.h t (r, s, e) + helpB w.c.G a R.h t l V (r, s, e)) = L (r, s, e) := fun r s e => by rw [hL]
  simp only [← hg, ← g0, L'] at loc far
  simp only [eg]
  replace cdL : ∀ e ∈ K, ContDiffAt ℝ 2 L (0, 0, e) := fun e he => by rw [hL]; exact cdL e he
  simp only [L', ← hc] at jL
  rw [← hc]
  clear L' hL hc hg g0 eg out zK
  have near : ∀ᶠ p : ℝ × ℝ in 𝓝 (0, 0), ∀ e ∈ K, g p.1 p.2 e = L (p.1, p.2, e) :=
    hK.eventually_forall_of_forall_eventually (P := fun (p : ℝ × ℝ) (e : Event) => g p.1 p.2 e = L (p.1, p.2, e)) loc
  have near0 : ∀ᶠ p : ℝ × ℝ in 𝓝 (0, 0), ∀ e ∈ K, g p.1 0 e = L (p.1, 0, e) :=
    ((show Continuous fun p : ℝ × ℝ => (p.1, (0 : ℝ)) by fun_prop).tendsto (0, 0)).eventually near
  exact plane hK cdL (f := fun r s e => g r s e - g r 0 e) (by filter_upwards [near, near0] with p h1 h2 e he; rw [h1 e he, h2 e he]) far jL

lemma bump_none : Bump T (fun _ : Event => (0 : Space)) := ⟨contDiff_const, HasCompactSupport.zero, fun e he => by simp [tsupport] at he⟩

/-- the action on record allows the ripple if and only if the second change is zero for every change of any one field, and of the helper -/
lemma allowsE_iff (h0 : w.lam = 0) (hh : Home w M m st T a nu mu) (hR : Kept T R) (hl : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l e) : Allows w (spread M m st) T (lay (cosmos k a nu mu) R) (fun r e => r • l e) ↔
    (∀ H : Event → Tab, (∀ e, (H e).IsSymm) → (∀ i j, Bump T fun e => H e i j) → ∫ e, mixE w M m st a nu mu R l { nil k with H := H } (fun _ => 0) e = 0) ∧
    (∀ f, Bump T f → ∫ e, mixN w M m st a nu mu R { nil k with y := f } e = 0) ∧ (∀ f, Bump T f → ∫ e, mixN w M m st a nu mu R { nil k with nu := f } e = 0) ∧
    (∀ f, Bump T f → ∫ e, mixN w M m st a nu mu R { nil k with kap := f } e = 0) ∧ (∀ f, Bump T f → ∫ e, mixN w M m st a nu mu R { nil k with mu := f } e = 0) ∧
    (∀ V, Bump T V → ∫ e, mixN w M m st a nu mu R { nil k with P := V } e = 0) ∧ (∀ V, Bump T V → ∫ e, mixN w M m st a nu mu R { nil k with Q := V } e = 0) ∧
    (∀ V, Bump T V → ∫ e, mixN w M m st a nu mu R { nil k with Z := V } e = 0) ∧ (∀ V, Bump T V → ∫ e, mixN w M m st a nu mu R { nil k with Xi := V } e = 0) ∧
    (∀ j V, Bump T V → ∫ e, mixN w M m st a nu mu R { nil k with V := one j V } e = 0) ∧ ∀ V, Bump T V → ∫ e, mixE w M m st a nu mu R l (nil k) V e = 0 := by
  have h : Set1 w M m st T a nu mu (core a R) := hh.set1 (core_smooth hh.smooth hh.pos hR)
  have fine : Fine T (fun _ => 1) a := ⟨fun _ _ => contDiffAt_const, fun t ht => (h.ca t ht).of_le (by simp), fun _ _ => one_pos, h.pa⟩
  have S : Steady w (spread M m st) T (base k a nu mu) fun _ => 0 := (others_iff h0 fun e _ => div_zero' e).2 ⟨h.steady, (helper_iff h0 h.op fine (held_zero _)).2 fun e _ => div_zero' e⟩
  change Allows w (spread M m st) T (layer (base k a nu mu) a (core a R) R.h) (fun r e => r • l e) ↔ _
  have A := fun {t : Test k} (ht : LCC4.Good T t) {V : Event → Space} (hV : Bump T V)
    (z : HasDerivAt (fun s => change w (spread M m st) (base k a nu mu) (fun _ => 0) (nudge (base k a nu mu) t s) fun e => s • V e) 0 0) =>
      first_iff (totalE (M := M) (m := m) (st := st) h0 h.thr h.op h.ca h.pa h.cn h.cm hR ht hl hV) (by simp only [layer_zero, zero_smul, zero_add]; exact z)
  -- nothing of the helper is changed
  have B := fun {t : Test k} (ht : LCC4.Good T t) (z : HasDerivAt (fun s => change w (spread M m st) (base k a nu mu) (fun _ => 0) (nudge (base k a nu mu) t s) fun _ => 0) 0 0) =>
    A ht (V := fun _ => 0) bump_none (by simp only [smul_zero]; exact z)
  simp only [smul_zero, add_zero] at B
  -- nor of the metric
  have C : ∀ t : Test k, t.H = (fun _ => 0) → ∫ e, mixE w M m st a nu mu R l t (fun _ => 0) e = ∫ e, mixN w M m st a nu mu R t e := fun t ht => by
    refine integral_congr_ae (ae_of_all _ fun e => ?_)
    change mixN w M m st a nu mu R t e + _ = _
    rw [mixH_far (Eventually.of_forall fun z => by rw [ht]) (Eventually.of_forall fun z => rfl), add_zero]
  have aH := fun (H : Event → Tab) (h1 : ∀ e, (H e).IsSymm) (h2 : ∀ i j, Bump T fun e => H e i j) => B (t := { nil k with H := H }) { good0 (k := k) (T := T) with symm := h1, H := h2 } (by simp only [← nudge_g]; exact S.metric H h1 h2)
  have ay := fun (f : Event → ℝ) (hf : Bump T f) => B (t := { nil k with y := f }) { good0 (k := k) (T := T) with y := hf } (by simp only [← nudge_y]; exact S.y f hf)
  have an := fun (f : Event → ℝ) (hf : Bump T f) => B (t := { nil k with nu := f }) { good0 (k := k) (T := T) with nu := hf } (by simp only [← nudge_nu]; exact S.nu f hf)
  have ak := fun (f : Event → ℝ) (hf : Bump T f) => B (t := { nil k with kap := f }) { good0 (k := k) (T := T) with kap := hf } (by simp only [← nudge_kap]; exact S.kap f hf)
  have am := fun (f : Event → ℝ) (hf : Bump T f) => B (t := { nil k with mu := f }) { good0 (k := k) (T := T) with mu := hf } (by simp only [← nudge_mu]; exact S.mu f hf)
  have aP := fun (f : Event → Space) (hf : Bump T f) => B (t := { nil k with P := f }) { good0 (k := k) (T := T) with P := hf } (by simp only [← nudge_P]; exact S.P f hf)
  have aQ := fun (f : Event → Space) (hf : Bump T f) => B (t := { nil k with Q := f }) { good0 (k := k) (T := T) with Q := hf } (by simp only [← nudge_Q]; exact S.Q f hf)
  have aZ := fun (f : Event → Space) (hf : Bump T f) => B (t := { nil k with Z := f }) { good0 (k := k) (T := T) with Z := hf } (by simp only [← nudge_Z]; exact S.Z f hf)
  have aX := fun (f : Event → Space) (hf : Bump T f) => B (t := { nil k with Xi := f }) { good0 (k := k) (T := T) with Xi := hf } (by simp only [← nudge_Xi]; exact S.Xi f hf)
  have aV := fun (j : Fin k) (f : Event → Space) (hf : Bump T f) => B (t := { nil k with V := one j f })
    { good0 (k := k) (T := T) with V := bump_one hf } (by simp only [← nudge_v]; exact S.v j f hf)
  have nn : ∀ (F : World k) (s : ℝ), nudge F (nil k) s = F := fun F s => by simp [nudge, nil]
  have aL := fun (f : Event → Space) (hf : Bump T f) => A (t := nil k) good0 hf (by simp only [nn]; have := S.helper f hf; simp only [zero_add] at this; exact this)
  simp only [← nudge_g, ← nudge_y, ← nudge_nu, ← nudge_kap, ← nudge_mu, ← nudge_P, ← nudge_Q, ← nudge_Z, ← nudge_Xi, ← nudge_v, nn] at aH ay an ak am aP aQ aZ aX aV aL
  have cy := fun f => C { nil k with y := f } rfl
  have cn := fun f => C { nil k with nu := f } rfl
  have ck := fun f => C { nil k with kap := f } rfl
  have cm := fun f => C { nil k with mu := f } rfl
  have cP := fun f => C { nil k with P := f } rfl
  have cQ := fun f => C { nil k with Q := f } rfl
  have cZ := fun f => C { nil k with Z := f } rfl
  have cX := fun f => C { nil k with Xi := f } rfl
  have cV := fun j f => C { nil k with V := one j f } rfl
  constructor
  · intro R
    exact ⟨fun H h1 h2 => (aH H h1 h2).1 (R.metric H h1 h2), fun f hf => (cy f).symm.trans ((ay f hf).1 (R.y f hf)), fun f hf => (cn f).symm.trans ((an f hf).1 (R.nu f hf)), fun f hf => (ck f).symm.trans ((ak f hf).1 (R.kap f hf)),
      fun f hf => (cm f).symm.trans ((am f hf).1 (R.mu f hf)), fun f hf => (cP f).symm.trans ((aP f hf).1 (R.P f hf)), fun f hf => (cQ f).symm.trans ((aQ f hf).1 (R.Q f hf)), fun f hf => (cZ f).symm.trans ((aZ f hf).1 (R.Z f hf)),
      fun f hf => (cX f).symm.trans ((aX f hf).1 (R.Xi f hf)), fun j f hf => (cV j f).symm.trans ((aV j f hf).1 (R.v j f hf)), fun f hf => (aL f hf).1 (R.helper f hf)⟩
  · rintro ⟨bH, by', bn, bk, bm, bP, bQ, bZ, bX, bV, bL⟩
    exact ⟨fun H h1 h2 => (aH H h1 h2).2 (bH H h1 h2), fun f hf => (ay f hf).2 ((cy f).trans (by' f hf)), fun f hf => (an f hf).2 ((cn f).trans (bn f hf)), fun f hf => (ak f hf).2 ((ck f).trans (bk f hf)),
      fun f hf => (am f hf).2 ((cm f).trans (bm f hf)), fun f hf => (aP f hf).2 ((cP f).trans (bP f hf)), fun f hf => (aQ f hf).2 ((cQ f).trans (bQ f hf)), fun f hf => (aZ f hf).2 ((cZ f).trans (bZ f hf)),
      fun f hf => (aX f hf).2 ((cX f).trans (bX f hf)), fun j f hf => (aV j f hf).2 ((cV j f).trans (bV j f hf)), fun f hf => (aL f hf).2 (bL f hf)⟩
end
end LCC12
