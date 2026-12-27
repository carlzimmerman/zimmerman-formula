import LCC18_Uni1
/-! The action does not change to first order when any part of the metric is changed about a universe that grows unequally, if its three rates obey the equations in `Grows` (after LCC3_Expand). -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC18.Uni
open LCC1 LCC2 LCC3

/-- the sum of the three rates, and the sum of their three products -/
def sm (k : Fin 3 → ℝ → ℝ) (t : ℝ) : ℝ := k 0 t + k 1 t + k 2 t
def pr (k : Fin 3 → ℝ → ℝ) (t : ℝ) : ℝ := k 0 t * k 1 t + k 0 t * k 2 t + k 1 t * k 2 t
/-- what stands beside H_00, H_ii, the slope in time of H_ii, and the slope along i of H_0i -/
noncomputable def ca (w : Law) (X k : Fin 3 → ℝ → ℝ) (V : ℝ → ℝ) (i : Fin 3) (t : ℝ) : ℝ := V t * (2 * k i t * (sm k t - k i t) - pr k t - w.Lam) / X i t
noncomputable def cb (X k : Fin 3 → ℝ → ℝ) (V : ℝ → ℝ) (i : Fin 3) (t : ℝ) : ℝ := -(V t * (sm k t - k i t)) / X i t
noncomputable def cc (X k : Fin 3 → ℝ → ℝ) (V : ℝ → ℝ) (i : Fin 3) (t : ℝ) : ℝ := V t * (sm k t - 2 * k i t) / X i t

/-- lengths squared X i that grow at the rates k i, volume V, rest mass A per place: the equations of ordinary gravity with cold matter and Lambda -/
structure Grows (w : Law) (A : ℝ) (T : Set ℝ) (X k : Fin 3 → ℝ → ℝ) (V : ℝ → ℝ) : Prop where
  pos : ∀ i, ∀ t ∈ T, 0 < X i t
  dX : ∀ i, ∀ t ∈ T, HasDerivAt (X i) (2 * X i t * k i t) t
  cX : ∀ i, ∀ t ∈ T, ContDiffAt ℝ 2 (X i) t
  ck : ∀ i, ∀ t ∈ T, ContDiffAt ℝ 1 (k i) t
  V0 : ∀ t ∈ T, 0 < V t
  cV : ∀ t ∈ T, ContDiffAt ℝ 1 V t
  sq : ∀ t ∈ T, V t ^ 2 = X 0 t * X 1 t * X 2 t
  first : ∀ t ∈ T, V t * pr k t = w.Lam * V t + 8 * Real.pi * w.c.G * A
  second : ∀ i, ∀ t ∈ T, HasDerivAt (cb X k V i) (ca w X k V i t) t

/-- the world: no push, helper zero, matter at rest -/
def uw (n : ℕ) (X : Fin 3 → ℝ → ℝ) (nu mu : ℝ → ℝ) : World n :=
  { uniform n (fun _ => 1) (fun _ => 1) (fun _ => 0) nu (fun _ => 0) mu with g := fun e => dg fun l => X l (e 0) }

section
variable {n : ℕ} {w : Law} {M m f : Fin n → ℝ} {T : Set ℝ} {X k : Fin 3 → ℝ → ℝ} {V nu mu : ℝ → ℝ}

lemma Grows.sub {A : ℝ} (h : Grows w A T X k V) {J : Set ℝ} (s : J ⊆ T) : Grows w A J X k V :=
  ⟨fun i t j => h.pos i t (s j), fun i t j => h.dX i t (s j), fun i t j => h.cX i t (s j), fun i t j => h.ck i t (s j), fun t j => h.V0 t (s j), fun t j => h.cV t (s j), fun t j => h.sq t (s j), fun t j => h.first t (s j),
    fun i t j => h.second i t (s j)⟩

lemma Grows.dvol {A : ℝ} (h : Grows w A T X k V) {t : ℝ} (ht : t ∈ T) : vol (dg fun l => X l t) = V t := by
  rw [LCC2.vol, dg_det, neg_neg, ← h.sq t ht]; exact Real.sqrt_sq (h.V0 t ht).le

lemma Grows.csm {A : ℝ} (h : Grows w A T X k V) {t : ℝ} (ht : t ∈ T) : ContDiffAt ℝ 1 (sm k) t := ((h.ck 0 t ht).add (h.ck 1 t ht)).add (h.ck 2 t ht)
lemma Grows.ccb {A : ℝ} (h : Grows w A T X k V) (i : Fin 3) {t : ℝ} (ht : t ∈ T) : ContDiffAt ℝ 1 (cb X k V i) t :=
  (((h.cV t ht).mul ((h.csm ht).sub (h.ck i t ht))).neg).div ((h.cX i t ht).of_le (by norm_num)) (h.pos i t ht).ne'
lemma Grows.ccc {A : ℝ} (h : Grows w A T X k V) (i : Fin 3) {t : ℝ} (ht : t ∈ T) : ContDiffAt ℝ 1 (cc X k V i) t :=
  ((h.cV t ht).mul ((h.csm ht).sub (contDiffAt_const.mul (h.ck i t ht)))).div ((h.cX i t ht).of_le (by norm_num)) (h.pos i t ht).ne'

/-- a slope in time beside its own shift adds up to nothing -/
lemma no_shift {b b' : ℝ → ℝ} (hb : ∀ t ∈ T, HasDerivAt b (b' t) t) (cb : ∀ t ∈ T, ContDiffAt ℝ 1 b t) {φ : Event → ℝ} (hφ : Bump T φ) :
    Integrable (fun e => b' (e 0) * φ e + b (e 0) * D 0 φ e) ∧ ∫ e, (b' (e 0) * φ e + b (e 0) * D 0 φ e) = 0 := by
  obtain ⟨p1, p2⟩ := glue (f := fun e => b (e 0) * φ e) (n := 1) (U := {e : Event | e 0 ∈ T}) hφ.2.1 (fun e he => hφ.2.2 e he) (fun e he => (time_cd (cb _ he)).mul (hφ.1.of_le (by simp)).contDiffAt)
    (fun e he => by simp [image_eq_zero_of_notMem_tsupport he])
  have N := no_net (μ := volume) p1 p2 (Pi.single 0 1)
  have d : ∀ e, fderiv ℝ (fun e : Event => b (e 0) * φ e) e (Pi.single 0 1) = b' (e 0) * φ e + b (e 0) * D 0 φ e := fun e => by
    by_cases he : e ∈ tsupport φ
    · have d := hb _ (hφ.2.2 e he)
      have := D_mul (time_at d).differentiableAt ((hφ.1.differentiable (by simp)) e) 0
      rw [show fderiv ℝ (fun e : Event => b (e 0) * φ e) e (Pi.single 0 1) = _ from this, timeD d]; ring
    · have o : (fun e : Event => b (e 0) * φ e) =ᶠ[𝓝 e] fun _ => 0 := by
        filter_upwards [(isClosed_tsupport φ).isOpen_compl.mem_nhds he] with z hz; rw [image_eq_zero_of_notMem_tsupport hz, mul_zero]
      rw [o.fderiv_eq, image_eq_zero_of_notMem_tsupport he, show D 0 φ e = 0 from image_eq_zero_of_notMem_tsupport fun z => he (tsupport_fderiv_apply_subset ℝ _ z)]; simp
  simp only [d] at N; exact N

/-- all ten parts of the metric -/
theorem metric_zero (h0 : w.lam = 0) (hG : Grows w (∑ j, M j) T X k V) {H : Event → Tab} (hs : ∀ e, (H e).IsSymm) (hb : ∀ i j, Bump T fun e => H e i j) :
    HasDerivAt (fun s : ℝ => LCC3.change w (LCC3.spread M m f) (uw n X nu mu) { uw n X nu mu with g := fun e => (uw n X nu mu).g e + s • H e }) 0 0 := by
  let A := ∑ j, M j
  let K : Set Event := ⋃ i, ⋃ j, tsupport fun e => H e i j
  have hK : IsCompact K := isCompact_iUnion fun i => isCompact_iUnion fun j => (hb i j).2.1
  have hKT : ∀ e ∈ K, e 0 ∈ T := fun e he => by
    obtain ⟨i, j, h⟩ : ∃ i j, e ∈ tsupport fun e => H e i j := by simpa [K] using he
    exact (hb i j).2.2 e h
  have nK : ∀ e ∉ K, ∀ i j, e ∉ tsupport fun e => H e i j := fun e he i j h => he (mem_iUnion.2 ⟨i, mem_iUnion.2 ⟨j, h⟩⟩)
  have zH : ∀ e ∉ K, H e = 0 := fun e he => by ext i j; exact image_eq_zero_of_notMem_tsupport (f := fun e => H e i j) (nK e he i j)
  have zD : ∀ e ∉ K, ∀ c i j, D c (fun z => H z i j) e = 0 := fun e he c i j =>
    image_eq_zero_of_notMem_tsupport fun z => nK e he i j (tsupport_fderiv_apply_subset ℝ _ z)
  have dH : ∀ i j, Differentiable ℝ fun e => H e i j := fun i j => (hb i j).1.differentiable (by simp)
  have cD : ∀ c i j, Continuous (fun e => D c (fun z => H z i j) e) := fun c i j => ((hb i j).1.continuous_fderiv (by simp)).clm_apply continuous_const
  have tc : ∀ {φ : ℝ → ℝ}, (∀ t ∈ T, ContinuousAt φ t) → ContinuousOn (fun e : Event => φ (e 0)) K := fun h =>
    ContinuousOn.comp (t := T) (fun t ht => (h t ht).continuousWithinAt) (continuous_apply 0).continuousOn hKT
  have tX := fun i => tc fun t ht => (hG.cX i t ht).continuousAt
  have tk := fun i => tc fun t ht => (hG.ck i t ht).continuousAt
  let x : Event → Fin 3 → ℝ := fun e l => X l (e 0)
  let y : Event → Fin 3 → ℝ := fun e l => k l (e 0)
  let q : Event → QQ := fun e => (fun i j => dg (x e) i j, fun c i j => dk (x e) (y e) c i j, fun i j => H e i j, fun c i j => slopes H e c i j)
  have cq : ContinuousOn q K := by
    refine ContinuousOn.prodMk ?_ (ContinuousOn.prodMk ?_ (ContinuousOn.prodMk ?_ ?_))
    · refine continuousOn_pi.2 fun i => continuousOn_pi.2 fun j => ?_
      simp only [dg_apply]
      by_cases h : i = j
      · simp only [h, ite_true]; fin_cases j
        · exact continuousOn_const
        · exact tX 0
        · exact tX 1
        · exact tX 2
      · simp only [h, ite_false]; exact continuousOn_const
    · refine continuousOn_pi.2 fun c => continuousOn_pi.2 fun i => continuousOn_pi.2 fun j => ?_
      simp only [dk]
      by_cases h : c = 0 ∧ i = j
      · simp only [h, and_self, ite_true]; fin_cases j
        · exact continuousOn_const
        · exact (continuousOn_const.mul (tX 0)).mul (tk 0)
        · exact (continuousOn_const.mul (tX 1)).mul (tk 1)
        · exact (continuousOn_const.mul (tX 2)).mul (tk 2)
      · simp only [h, ite_false]; exact continuousOn_const
    · exact continuousOn_pi.2 fun i => continuousOn_pi.2 fun j => (hb i j).1.continuous.continuousOn
    · exact continuousOn_pi.2 fun c => continuousOn_pi.2 fun i => continuousOn_pi.2 fun j => (cD c i j).continuousOn
  have gq : ∀ (s : ℝ) e, gz (s, q e) = dg (x e) + s • H e := fun s e => rfl
  have kq : ∀ (s : ℝ) e, kz (s, q e) = dk (x e) (y e) + s • slopes H e := fun s e => rfl
  let one : Fin 3 → Event → ℝ := fun i e => ca w X k V i (e 0) * H e i.succ i.succ + cb X k V i (e 0) * D 0 (fun z => H z i.succ i.succ) e
  let two : Fin 3 → Event → ℝ := fun i e => cc X k V i (e 0) * D i.succ (fun z => H z 0 i.succ) e
  let all : Event → ℝ := fun e => 1 / (16 * Real.pi * w.c.G) * ((one 0 e + two 0 e) + (one 1 e + two 1 e) + (one 2 e + two 2 e))
  have dX := fun (e : Event) (he : e 0 ∈ T) (i : Fin 3) => hG.dX i (e 0) he
  have U : ∀ (s : ℝ) e, dens w (LCC3.spread M m f) { uw n X nu mu with g := fun e => (uw n X nu mu).g e + s • H e } e - dens w (LCC3.spread M m f) (uw n X nu mu) e =
      dens w (LCC3.spread M m f) { uw n X nu mu with g := fun e => dg (x e) + s • H e } e
      - dens w (LCC3.spread M m f) { uw n X nu mu with g := fun e => dg (x e) + (0 : ℝ) • H e } e := fun s e => by
    have : (uw n X nu mu) = { uw n X nu mu with g := fun e => dg (x e) + (0 : ℝ) • H e } := by
      simp only [zero_smul, add_zero]; rfl
    conv_lhs => rw [show dens w (LCC3.spread M m f) (uw n X nu mu) e = dens w (LCC3.spread M m f) { uw n X nu mu with g := fun e => dg (x e) + (0 : ℝ) • H e } e from by rw [← this]]
    rfl
  have at_e : ∀ (s : ℝ) e, e 0 ∈ T → dens w (LCC3.spread M m f) { uw n X nu mu with g := fun e => dg (x e) + s • H e } e = grav w A (gz (s, q e)) (kz (s, q e)) := fun s e he => by
    rw [dens_rest _ rfl]
    simp only [uw, uniform, along_zero, len_zero, Par.W_zero, x, vary_dg (dX e he) dH s, gq, kq, grav, y]
    ring
  have key := under (μ := volume) (G := fun z => grav w A (gz z) (kz z)) (q := q) hK
    (f := fun s e => dens w (LCC3.spread M m f) { uw n X nu mu with g := fun e => (uw n X nu mu).g e + s • H e } e - dens w (LCC3.spread M m f) (uw n X nu mu) e)
    (c := all) cq
    (fun e he => by
      have p : ∀ i, 0 < x e i := fun i => hG.pos i _ (hKT e he)
      have z : gz (0, q e) = dg (x e) := by rw [gq, zero_smul, add_zero]
      refine grav_cd w A (by rw [z]; exact dg_neg p) (by rw [z]; exact dg_i00 p) ?_
      rw [z]; simp [dg_apply])
    (fun s e he => by rw [U s e, at_e s e (hKT e he), at_e 0 e (hKT e he)])
    (fun s e he => by
      have o : (fun z => (uw n X nu mu).g z + s • H z) =ᶠ[𝓝 e] (uw n X nu mu).g := by
        filter_upwards [hK.isClosed.isOpen_compl.mem_nhds he] with z hz; rw [zH z hz, smul_zero, add_zero]
      have o' : slopes (fun z => (uw n X nu mu).g z + s • H z) e = slopes (uw n X nu mu).g e := by
        funext c i j; unfold slopes D
        have : (fun z => ((uw n X nu mu).g z + s • H z) i j) =ᶠ[𝓝 e] fun z => (uw n X nu mu).g z i j := o.mono fun z hz => by simp only [hz]
        rw [this.fderiv_eq]
      rw [dens_rest _ rfl, dens_rest _ rfl]
      simp only [o', zH e he, smul_zero, add_zero]
      ring)
    (fun e he => by
      have p : ∀ i, 0 < x e i := fun i => hG.pos i _ (hKT e he)
      have h1 : ∀ i j, H e i j = H e j i := fun i j => (hs e).apply j i
      have h2 : ∀ c i j, slopes H e c i j = slopes H e c j i := fun c i j => by unfold slopes D; congr 3; funext z; exact (hs z).apply j i
      have g := dgrav_line p h1 h2 w h0 A (k := y e)
      have v : vol (dg (x e)) = V (e 0) := hG.dvol (hKT e he)
      have F := hG.first _ (hKT e he)
      have p0 := (hG.pos 0 _ (hKT e he)).ne'; have p1 := (hG.pos 1 _ (hKT e he)).ne'; have p2 := (hG.pos 2 _ (hKT e he)).ne'
      have G := w.c.hG
      have pi := Real.pi_pos
      simp only [gq, kq]
      refine g.congr_deriv ?_
      have z : -(V (e 0) * (y e 0 * y e 1 + y e 0 * y e 2 + y e 1 * y e 2)) + w.Lam * V (e 0) + 8 * Real.pi * w.c.G * A = 0 := by
        have : V (e 0) * (y e 0 * y e 1 + y e 0 * y e 2 + y e 1 * y e 2) = w.Lam * V (e 0) + 8 * Real.pi * w.c.G * A := F
        linarith
      rw [v, z, zero_div, zero_mul, zero_add]
      have e1 : (Fin.succ 0 : Fin 4) = 1 := rfl
      have e2 : (Fin.succ 1 : Fin 4) = 2 := rfl
      have e3 : (Fin.succ 2 : Fin 4) = 3 := rfl
      simp only [all, one, two, ca, cb, cc, sm, pr, slopes, x, y, e1, e2, e3]
      field_simp; ring)
  refine key.congr_deriv ?_
  rw [setIntegral_eq_integral_of_forall_compl_eq_zero fun e he => by simp only [all, one, two, zH e he, zD e he]; simp]
  have o := fun i : Fin 3 => no_shift (hG.second i) (fun t ht => hG.ccb i ht) (hb i.succ i.succ)
  have t := fun i : Fin 3 => no_side (T := T) (c := cc X k V i) (fun t ht => (hG.ccc i ht).continuousAt.continuousWithinAt) (hb 0 i.succ) i
  have s : ∀ i, Integrable (fun e => one i e + two i e) ∧ ∫ e, (one i e + two i e) = 0 := fun i =>
    ⟨(o i).1.add (t i).1, by rw [integral_add (o i).1 (t i).1]; exact (congrArg₂ (· + ·) (o i).2 (t i).2).trans (add_zero 0)⟩
  have s1 : Integrable fun e => (one 0 e + two 0 e) + (one 1 e + two 1 e) := (s 0).1.add (s 1).1
  rw [integral_const_mul, integral_add s1 (s 2).1, integral_add (s 0).1 (s 1).1, (s 0).2, (s 1).2, (s 2).2]; simp
end
end LCC18.Uni
