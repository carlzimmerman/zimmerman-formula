import LCC14_Reg
import LCC14_Two
/-! Values at a place that is moved by r times something, to second order in r; and fields whose slopes may jump at Z. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC10 (Shape)
open LCC4 (emb)
set_option linter.unusedSectionVars false

/-! ### evenly bounded with a limit -/
section
variable {ι : Type*}
/-- bounded for small r, evenly on A, and going to a -/
structure Nul (A : Set ι) (f : ι → ℝ → ℝ) (a : ι → ℝ) : Prop where
  bd : ∃ K d, 0 < d ∧ ∀ i ∈ A, ∀ r, |r| ≤ d → |f i r| ≤ K
  lim : ∀ i ∈ A, Tendsto (fun r => f i r) (𝓝[≠] 0) (𝓝 (a i))
variable {A : Set ι} {f g : ι → ℝ → ℝ} {a b a' : ι → ℝ}
lemma Nul.const (h : ∃ K, ∀ i ∈ A, |a i| ≤ K) : Nul A (fun i _ => a i) a := ⟨by obtain ⟨K, hK⟩ := h; exact ⟨K, 1, one_pos, fun i hi _ _ => hK i hi⟩, fun _ _ => tendsto_const_nhds⟩
lemma Nul.r : Nul A (fun _ r => r) fun _ => 0 := ⟨⟨1, 1, one_pos, fun _ _ _ h => h⟩, fun _ _ => tendsto_id.mono_left nhdsWithin_le_nhds⟩
lemma Nul.add (h : Nul A f a) (h' : Nul A g b) : Nul A (fun i r => f i r + g i r) fun i => a i + b i := by
  obtain ⟨K, d, d0, k⟩ := h.bd; obtain ⟨K', d', d0', k'⟩ := h'.bd
  exact ⟨⟨K + K', min d d', lt_min d0 d0', fun i hi r hr => (abs_add_le _ _).trans (add_le_add (k i hi r (hr.trans (min_le_left _ _))) (k' i hi r (hr.trans (min_le_right _ _))))⟩, fun i hi => (h.lim i hi).add (h'.lim i hi)⟩
lemma Nul.mul (h : Nul A f a) (h' : Nul A g b) : Nul A (fun i r => f i r * g i r) fun i => a i * b i := by
  obtain ⟨K, d, d0, k⟩ := h.bd; obtain ⟨K', d', d0', k'⟩ := h'.bd
  refine ⟨⟨K * K', min d d', lt_min d0 d0', fun i hi r hr => ?_⟩, fun i hi => (h.lim i hi).mul (h'.lim i hi)⟩
  have p := k i hi r (hr.trans (min_le_left _ _)); have q := k' i hi r (hr.trans (min_le_right _ _))
  rw [abs_mul]; exact mul_le_mul p q (abs_nonneg _) ((abs_nonneg _).trans p)
lemma Nul.sum {κ : Type*} (s : Finset κ) {f : κ → ι → ℝ → ℝ} {a : κ → ι → ℝ} (h : ∀ k ∈ s, Nul A (f k) (a k)) : Nul A (fun i r => ∑ k ∈ s, f k i r) fun i => ∑ k ∈ s, a k i := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using Nul.const (A := A) (a := fun _ => 0) ⟨0, by simp⟩
  | insert k s hk ih => simp only [Finset.sum_insert hk]; exact (h k (by simp)).add (ih fun m hm => h m (by simp [hm]))
lemma Nul.inv (h : Nul A f a) {m d : ℝ} (hm : 0 < m) (d0 : 0 < d) (hf : ∀ i ∈ A, ∀ r, |r| ≤ d → m ≤ f i r) (ha : ∀ i ∈ A, a i ≠ 0) : Nul A (fun i r => (f i r)⁻¹) fun i => (a i)⁻¹ :=
  ⟨⟨m⁻¹, d, d0, fun i hi r hr => by have := hf i hi r hr; rw [abs_of_nonneg (inv_nonneg.2 (hm.le.trans this))]; exact inv_anti₀ hm this⟩, fun i hi => (h.lim i hi).inv₀ (ha i hi)⟩
lemma Nul.congr (h : Nul A f a) {d : ℝ} (d0 : 0 < d) (e : ∀ i ∈ A, ∀ r, |r| ≤ d → g i r = f i r) (ea : ∀ i ∈ A, a i = a' i) : Nul A g a' := by
  obtain ⟨K, d', d0', k⟩ := h.bd
  refine ⟨⟨K, min d d', lt_min d0 d0', fun i hi r hr => by rw [e i hi r (hr.trans (min_le_left _ _))]; exact k i hi r (hr.trans (min_le_right _ _))⟩, fun i hi => ?_⟩
  rw [← ea i hi]; refine (h.lim i hi).congr' ?_
  filter_upwards [mem_nhdsWithin_of_mem_nhds (Metric.closedBall_mem_nhds (0 : ℝ) d0)] with r hr
  exact (e i hi r (by simpa using hr)).symm
lemma Nul.two (h : Nul A f a) : Two A (fun i r => r ^ 2 * f i r) (fun _ => 0) (fun _ => 0) a := Two.sq h.bd h.lim
lemma One.nul (h : One A f a b) : Nul A f a := by
  obtain ⟨K, d, K0, d0, d1, k⟩ := h.bd
  have b1 : ∀ i ∈ A, ∀ r, |r| ≤ d → |f i r - a i| ≤ K * |r| := fun i hi => (k i hi).2
  refine ⟨⟨2 * K, d, d0, fun i hi r hr => ?_⟩, fun i hi => ?_⟩
  · have p := b1 i hi r hr
    have q : K * |r| ≤ K := by nlinarith
    calc |f i r| = |(f i r - a i) + a i| := by ring_nf
      _ ≤ |f i r - a i| + |a i| := abs_add_le _ _
      _ ≤ _ := by linarith [(k i hi).1]
  · rw [tendsto_iff_norm_sub_tendsto_zero]
    refine squeeze_zero' (.of_forall fun _ => norm_nonneg _) (g := fun r => K * |r|) ?_ (((by simpa using (continuous_const.mul continuous_abs).tendsto (0 : ℝ) (f := fun r : ℝ => K * |r|)) : Tendsto (fun r : ℝ => K * |r|) (𝓝 0) (𝓝 0)).mono_left nhdsWithin_le_nhds)
    filter_upwards [mem_nhdsWithin_of_mem_nhds (Metric.closedBall_mem_nhds (0 : ℝ) d0)] with r hr
    exact b1 i hi r (by simpa using hr)
end

/-! ### one variable -/
lemma tay {g g' : ℝ → ℝ} {K t : ℝ} (hg : ∀ s ∈ uIcc 0 t, HasDerivAt g (g' s) s) (b : ∀ s ∈ uIcc 0 t, |g' s - g' 0| ≤ K * |s|) (hK : 0 ≤ K) : |g t - g 0 - g' 0 * t| ≤ K * t ^ 2 := by
  have d : ∀ s ∈ uIcc 0 t, HasDerivWithinAt (fun s => g s - g' 0 * s) (g' s - g' 0) (uIcc 0 t) s := fun s hs => ((hg s hs).sub (by simpa using (hasDerivAt_id s).const_mul (g' 0))).hasDerivWithinAt
  have a : ∀ s ∈ uIcc 0 t, |s| ≤ |t| := fun s hs => by
    rcases le_total 0 t with h | h
    · rw [uIcc_of_le h] at hs; rw [abs_of_nonneg hs.1, abs_of_nonneg h]; exact hs.2
    · rw [uIcc_of_ge h] at hs; rw [abs_of_nonpos hs.2, abs_of_nonpos h]; linarith [hs.1]
  have k := (convex_uIcc (0 : ℝ) t).norm_image_sub_le_of_norm_hasDerivWithin_le d (C := K * |t|) (fun s hs => (b s hs).trans (mul_le_mul_of_nonneg_left (a s hs) hK)) left_mem_uIcc right_mem_uIcc
  simp only [Real.norm_eq_abs, mul_zero, sub_zero] at k
  rw [show g t - g' 0 * t - g 0 = g t - g 0 - g' 0 * t by ring, mul_assoc, abs_mul_abs_self] at k
  rw [sq]; exact k
lemma tay2 {g g' : ℝ → ℝ} {c : ℝ} (hg : ∀ᶠ s in 𝓝 0, HasDerivAt g (g' s) s) (hc : HasDerivAt g' c 0) : Tendsto (fun t => (g t - g 0 - g' 0 * t) / t ^ 2) (𝓝[≠] 0) (𝓝 (c / 2)) := by
  rw [Metric.tendsto_nhdsWithin_nhds]
  intro ε e0
  have o := hc.isLittleO.def (show 0 < ε / 2 by positivity)
  obtain ⟨δ, d0, hδ⟩ := Metric.eventually_nhds_iff.1 (o.and hg)
  refine ⟨δ, d0, fun {t} ht hδt => ?_⟩
  have t0 : t ≠ 0 := ht
  rw [Real.dist_eq, sub_zero] at hδt
  have a : ∀ s ∈ uIcc 0 t, |s| ≤ |t| := fun s hs => by
    rcases le_total 0 t with h | h
    · rw [uIcc_of_le h] at hs; rw [abs_of_nonneg hs.1, abs_of_nonneg h]; exact hs.2
    · rw [uIcc_of_ge h] at hs; rw [abs_of_nonpos hs.2, abs_of_nonpos h]; linarith [hs.1]
  have near : ∀ s ∈ uIcc 0 t, dist s 0 < δ := fun s hs => by rw [Real.dist_eq, sub_zero]; exact (a s hs).trans_lt hδt
  have k := tay (g := fun s => g s - g' 0 * s - c / 2 * s ^ 2) (g' := fun s => g' s - g' 0 - c * s) (K := ε / 2) (t := t) (fun s hs => by
      have k3 := ((hδ (near s hs)).2.sub (by simpa using (hasDerivAt_id s).const_mul (g' 0))).sub ((hasDerivAt_pow 2 s).const_mul (c / 2))
      refine k3.congr_deriv ?_; norm_num; ring) (fun s hs => by
      have k := (hδ (near s hs)).1
      simp only [sub_zero, smul_eq_mul, Real.norm_eq_abs] at k
      rw [show g' s - g' 0 - c * s - (g' 0 - g' 0 - c * 0) = g' s - g' 0 - s * c by ring]; exact k) (by positivity)
  have t2 : 0 < t ^ 2 := by positivity
  rw [Real.dist_eq, show (g t - g 0 - g' 0 * t) / t ^ 2 - c / 2 = (g t - g' 0 * t - c / 2 * t ^ 2 - (g 0 - g' 0 * 0 - c / 2 * 0 ^ 2) - (g' 0 - g' 0 - c * 0) * t) / t ^ 2 by field_simp; ring, abs_div, abs_of_pos t2, div_lt_iff₀ t2]
  calc _ ≤ _ := k
    _ < _ := by nlinarith

/-! ### slopes everywhere, whose changes are no faster than distance times a number -/
section
variable {E F F' : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedAddCommGroup F] [NormedSpace ℝ F] [NormedAddCommGroup F'] [NormedSpace ℝ F']
def Smo (f : E → F) (x : E) : Prop := (∀ᶠ y in 𝓝 x, DifferentiableAt ℝ f y) ∧ Lat (fderiv ℝ f) x
namespace Smo
variable {f g : E → F} {x : E}
lemma of (h : ContDiffAt ℝ 2 f x) : Smo f x :=
  ⟨(h.eventually (by simp)).mono fun y hy => hy.differentiableAt (by simp), .of (h.fderiv_right (m := 1) (by norm_num))⟩
lemma diff (h : Smo f x) : DifferentiableAt ℝ f x := h.1.self_of_nhds
lemma lat (h : Smo f x) : Lat f x := .of (by
  obtain ⟨K, t, ht, k⟩ := h.2
  exact contDiffAt_one_iff.2 ⟨fderiv ℝ f, t ∩ {y | DifferentiableAt ℝ f y}, inter_mem ht h.1, k.continuousOn.mono inter_subset_left, fun y hy => hy.2.hasFDerivAt⟩)
lemma comp {φ : F → F'} (hφ : Smo φ (f x)) (h : Smo f x) : Smo (fun x => φ (f x)) x := by
  have c := h.diff.continuousAt
  have n := (c.eventually hφ.1).and h.1
  refine ⟨n.mono fun y hy => hy.1.comp y hy.2, ?_⟩
  have k := (((hφ.2.pre h.lat).pair h.2).post (φ := fun p : (F →L[ℝ] F') × (E →L[ℝ] F) => p.1.comp p.2) (by fun_prop))
  refine k.congr ?_
  filter_upwards [n] with y hy; exact fderiv_comp y hy.1 hy.2
lemma pair {f' : E → F'} (h : Smo f x) (h' : Smo f' x) : Smo (fun x => (f x, f' x)) x := by
  have n := h.1.and h'.1
  refine ⟨n.mono fun y hy => hy.1.prodMk hy.2, ?_⟩
  have k := (h.2.pair h'.2).post (φ := fun p : (E →L[ℝ] F) × (E →L[ℝ] F') => (ContinuousLinearMap.inl ℝ F F').comp p.1 + (ContinuousLinearMap.inr ℝ F F').comp p.2) (by fun_prop)
  refine k.congr ?_
  filter_upwards [n] with y hy; rw [hy.1.fderiv_prodMk hy.2]; ext v <;> simp
lemma add (h : Smo f x) (h' : Smo g x) : Smo (fun x => f x + g x) x := (of (f := fun p : F × F => p.1 + p.2) (by fun_prop)).comp (h.pair h')
lemma mul {f g : E → ℝ} (h : Smo f x) (h' : Smo g x) : Smo (fun x => f x * g x) x := (of (f := fun p : ℝ × ℝ => p.1 * p.2) (by fun_prop)).comp (h.pair h')
lemma const (c : F) : Smo (fun _ : E => c) x := of contDiffAt_const
lemma inv {f : E → ℝ} (h : Smo f x) (h0 : f x ≠ 0) : Smo (fun x => (f x)⁻¹) x := (of (f := fun p : ℝ => p⁻¹) (contDiffAt_inv ℝ h0)).comp h
lemma div {f g : E → ℝ} (h : Smo f x) (h' : Smo g x) (h0 : g x ≠ 0) : Smo (fun x => f x / g x) x := by simp only [div_eq_mul_inv]; exact h.mul (h'.inv h0)
end Smo
lemma Soft.smo {Z : Set Space} {J : Set ℝ} {F : Event → E} {e : Event} (h : Soft Z J F) (oJ : IsOpen J) (he : e 0 ∈ J) : Smo F e := ⟨by filter_upwards [(isOpen_time oJ).mem_nhds he] with y hy; exact h.2.1 y hy, h.slat oJ he⟩
lemma emb_smo (x : Space) : Smo (fun x : Space => emb x) x := .of emb.contDiff.contDiffAt
/-- fields at rest, as functions of the place -/
lemma Soft.at_rest {Z : Set Space} {F : Space → ℝ} (h : Soft Z univ fun e => F (place e)) (x : Space) : Smo F x ∧ (x ∉ Z → ContDiffAt ℝ ∞ F x) := by
  constructor
  · have := (h.smo isOpen_univ (e := emb x) trivial).comp (emb_smo x)
    simpa only [place_emb] using this
  · intro hx; exact of_place (place_emb x) (h.1 (emb x) trivial (by rwa [place_emb]))
end

/-! ### the moved place -/
section
variable {A : Set Event} {R B : ℝ} {x : Event → Space}
/-- a field at rest at a moved place -/
lemma path2 {F : Space → ℝ} (hF : ∀ y, Smo F y) (hR : ∀ e ∈ A, ‖place e‖ ≤ R) (hx : ∀ e ∈ A, ‖x e‖ ≤ B) (hA : ∀ e ∈ A, ContDiffAt ℝ ∞ F (place e)) :
    Two A (fun e r => F (place e + r • x e)) (fun e => F (place e)) (fun e => fderiv ℝ F (place e) (x e)) fun e => twice F (place e) (x e) / 2 := by
  by_cases ne : A.Nonempty
  swap
  · rw [not_nonempty_iff_eq_empty] at ne; subst ne; exact ⟨⟨0, 1, le_rfl, one_pos, le_rfl, by simp⟩, by simp⟩
  have B0 : 0 ≤ B := by obtain ⟨e, he⟩ := ne; exact (norm_nonneg _).trans (hx e he)
  have cb := isCompact_closedBall (0 : Space) (R + B)
  obtain ⟨K, hK⟩ := Lat.lip cb fun y _ => (hF y).2
  obtain ⟨M, M0, hM⟩ := Lat.bd cb fun y _ => (hF y).lat
  have ins : ∀ e ∈ A, ∀ s : ℝ, |s| ≤ 1 → place e + s • x e ∈ Metric.closedBall (0 : Space) (R + B) := fun e he s hs => by
    rw [mem_closedBall_zero_iff]
    calc _ ≤ ‖place e‖ + |s| * ‖x e‖ := (norm_add_le _ _).trans (by rw [norm_smul, Real.norm_eq_abs])
      _ ≤ R + 1 * B := add_le_add (hR e he) (mul_le_mul hs (hx e he) (norm_nonneg _) zero_le_one)
      _ = _ := by ring
  have i0 : ∀ e ∈ A, place e ∈ Metric.closedBall (0 : Space) (R + B) := fun e he => by simpa using ins e he 0 (by simp)
  have d : ∀ e (s : ℝ), HasDerivAt (fun s : ℝ => F (place e + s • x e)) (fderiv ℝ F (place e + s • x e) (x e)) s := fun e s =>
    (hF _).diff.hasFDerivAt.comp_hasDerivAt s (by simpa using ((hasDerivAt_id s).smul_const (x e)).const_add (place e))
  refine ⟨⟨max (max M (M * B)) (K * B * B), 1, by positivity, one_pos, le_rfl, fun e he => ⟨?_, ?_, fun r hr => ?_⟩⟩, fun e he => ?_⟩
  · exact (hM _ (i0 e he)).1.trans ((le_max_left _ _).trans (le_max_left _ _))
  · refine (((fderiv ℝ F (place e)).le_opNorm (x e)).trans (mul_le_mul (hM _ (i0 e he)).2 (hx e he) (norm_nonneg _) M0)).trans ((le_max_right _ _).trans (le_max_left _ _))
  · have k := tay (g := fun s : ℝ => F (place e + s • x e)) (g' := fun s => fderiv ℝ F (place e + s • x e) (x e)) (t := r) (K := K * B * B) (fun s _ => d e s) (fun s hs => by
      have s1 : |s| ≤ 1 := by
        refine le_trans ?_ hr
        rcases le_total 0 r with h | h
        · rw [uIcc_of_le h] at hs; rw [abs_of_nonneg hs.1, abs_of_nonneg h]; exact hs.2
        · rw [uIcc_of_ge h] at hs; rw [abs_of_nonpos hs.2, abs_of_nonpos h]; linarith [hs.1]
      have l := hK.norm_sub_le (ins e he s s1) (i0 e he)
      rw [add_sub_cancel_left, norm_smul, Real.norm_eq_abs] at l
      rw [zero_smul, add_zero, ← sub_apply]
      calc _ ≤ ‖fderiv ℝ F (place e + s • x e) - fderiv ℝ F (place e)‖ * ‖x e‖ := ContinuousLinearMap.le_opNorm _ _
        _ ≤ (K * (|s| * B)) * B := mul_le_mul (l.trans (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (hx e he) (abs_nonneg _)) K.2)) (hx e he) (norm_nonneg _) (by positivity)
        _ = _ := by ring) (by positivity)
    simp only [zero_smul, add_zero] at k
    exact k.trans (mul_le_mul_of_nonneg_right (le_max_right _ _) (sq_nonneg _))
  · have c : HasDerivAt (fun s : ℝ => fderiv ℝ F (place e + s • x e) (x e)) (twice F (place e) (x e)) 0 := by
      have a : DifferentiableAt ℝ (fun z => fderiv ℝ F z (x e)) (place e) := ((hA e he).fderiv_right (m := 1) (by simp)).differentiableAt (by simp) |>.clm_apply (differentiableAt_const _)
      exact a.hasFDerivAt.comp_hasDerivAt_of_eq (0 : ℝ) (by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (x e)).const_add (place e)) (by simp)
    have k := tay2 (g := fun s : ℝ => F (place e + s • x e)) (Eventually.of_forall fun s => d e s) c
    simpa only [zero_smul, add_zero] using k
/-- any field at a moved place, to first order -/
lemma path1 {D' : Set Event} {F : Event → ℝ} (cD : IsCompact D') (hF : ∀ y ∈ D', Lat F y) (hx : ∀ e ∈ A, ‖x e‖ ≤ B) (hD : ∀ e ∈ A, ∀ r : ℝ, |r| ≤ 1 → e + r • emb (x e) ∈ D') (hA : ∀ e ∈ A, DifferentiableAt ℝ F e) :
    One A (fun e r => F (e + r • emb (x e))) F fun e => fderiv ℝ F e (emb (x e)) := by
  by_cases ne : A.Nonempty
  swap
  · rw [not_nonempty_iff_eq_empty] at ne; subst ne; exact ⟨⟨0, 1, le_rfl, one_pos, le_rfl, by simp⟩, by simp⟩
  have B0 : 0 ≤ B := by obtain ⟨e, he⟩ := ne; exact (norm_nonneg _).trans (hx e he)
  obtain ⟨K, hK⟩ := Lat.lip cD hF
  obtain ⟨M, M0, hM⟩ := Lat.bd cD hF
  have i0 : ∀ e ∈ A, e ∈ D' := fun e he => by simpa using hD e he 0 (by simp)
  refine ⟨⟨max M (K * B), 1, by positivity, one_pos, le_rfl, fun e he => ⟨(hM _ (i0 e he)).1.trans (le_max_left _ _), fun r hr => ?_⟩⟩, fun e he => ?_⟩
  · have l := hK.norm_sub_le (hD e he r hr) (i0 e he)
    rw [add_sub_cancel_left, norm_smul, Real.norm_eq_abs] at l
    calc _ ≤ K * (|r| * ‖emb (x e)‖) := l
      _ ≤ K * (|r| * B) := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left ((LCC4.emb_norm _).trans (hx e he)) (abs_nonneg _)) K.2
      _ = K * B * |r| := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right (le_max_right _ _) (abs_nonneg _)
  · have d : HasDerivAt (fun s : ℝ => F (e + s • emb (x e))) (fderiv ℝ F e (emb (x e))) 0 :=
      (hA e he).hasFDerivAt.comp_hasDerivAt_of_eq (0 : ℝ) (by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (emb (x e))).const_add e) (by simp)
    have k := d.tendsto_slope_zero
    refine k.congr fun r => ?_
    simp only [zero_add, zero_smul, add_zero, smul_eq_mul]; ring
end
end LCC14
