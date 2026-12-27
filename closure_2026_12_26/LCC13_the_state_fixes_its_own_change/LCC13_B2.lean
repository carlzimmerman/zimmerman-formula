import LCC13_B1
/-! Two functions that meet on a slice, side by side; a bit's two places; sums over the slices near it. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13.Lim
set_option linter.unusedVariables false
open LCC1 LCC2 LCC3
open LCC4 (D_near emb along_emb spot_emb emb_norm)
open LCC9 (Glued cube cube_compact)
open LCC10 hiding Same Bump
open LCC11 (hold hold_self hold_cd)

variable {n m : ℕ} {e : Event} {f g f' g' : Event → ℝ} {a b c d : ℝ}

/-- f' and f both go to a, and their difference goes like c (z 0 - e 0) -/
structure Tw (e : Event) (f' f : Event → ℝ) (a c : ℝ) : Prop where
  l' : Ord 0 e f' a
  l : Ord 0 e f a
  r : Ord 1 e (fun z => f' z - f z) c
lemma Tw.val {a' c' : ℝ} (h : Tw e f' f a c) (ha : a = a') (hc : c = c') : Tw e f' f a' c' := by subst ha hc; exact h
lemma Tw.congr {F' F : Event → ℝ} (h : Tw e f' f a c) (k' : ∀ᶠ z in nr e, f' z = F' z) (k : ∀ᶠ z in nr e, f z = F z) : Tw e F' F a c :=
  ⟨h.l'.congr k', h.l.congr k, h.r.congr (by filter_upwards [k', k] with z x y; rw [x, y])⟩
lemma Tw.add (h : Tw e f' f a c) (k : Tw e g' g b d) : Tw e (fun z => f' z + g' z) (fun z => f z + g z) (a + b) (c + d) := ⟨h.l'.add k.l', h.l.add k.l, (h.r.add k.r).congr (.of_forall fun z => by ring)⟩
lemma Tw.sub (h : Tw e f' f a c) (k : Tw e g' g b d) : Tw e (fun z => f' z - g' z) (fun z => f z - g z) (a - b) (c - d) := ⟨h.l'.sub k.l', h.l.sub k.l, (h.r.sub k.r).congr (.of_forall fun z => by ring)⟩
lemma Tw.mul (h : Tw e f' f a c) (k : Tw e g' g b d) : Tw e (fun z => f' z * g' z) (fun z => f z * g z) (a * b) (c * b + a * d) :=
  ⟨h.l'.mul k.l', h.l.mul k.l, ((h.r.mul k.l').add (h.l.mul k.r)).congr (.of_forall fun z => by ring)⟩
lemma Tw.sum {ι : Type*} {s : Finset ι} {f' f : ι → Event → ℝ} {a c : ι → ℝ} (h : ∀ i ∈ s, Tw e (f' i) (f i) (a i) (c i)) : Tw e (fun z => ∑ i ∈ s, f' i z) (fun z => ∑ i ∈ s, f i z) (∑ i ∈ s, a i) (∑ i ∈ s, c i) :=
  ⟨.sum fun i hi => (h i hi).l', .sum fun i hi => (h i hi).l, (Ord.sum fun i hi => (h i hi).r).congr (.of_forall fun z => Finset.sum_sub_distrib _ _)⟩
lemma tw_same (h : ContinuousAt f e) : Tw e f f (f e) 0 := ⟨ord0 h, ord0 h, (ord_zero 1 e).eq fun z => (sub_self _).symm⟩
lemma tw_const (r : ℝ) (e : Event) : Tw e (fun _ => r) (fun _ => r) r 0 := tw_same (f := fun _ => r) continuousAt_const
lemma Tw.con (h : Tw e f' f a c) (r : ℝ) : Tw e (fun z => r * f' z) (fun z => r * f z) (r * a) (r * c) := ((tw_const r e).mul h).val rfl (by ring)
lemma Tw.inv (h : Tw e f' f a c) (a0 : a ≠ 0) : Tw e (fun z => 1 / f' z) (fun z => 1 / f z) (1 / a) (-(c / a ^ 2)) := by
  have o := ord_const 1 e
  refine ⟨o.div h.l' a0, o.div h.l a0, (((h.r.div h.l' a0).div h.l a0).neg.congr ?_).val (by rw [div_div, ← pow_two])⟩
  filter_upwards [h.l'.tends.eventually_ne a0, h.l.tends.eventually_ne a0] with z x y; field_simp; ring
lemma Tw.div (h : Tw e f' f a c) (k : Tw e g' g b d) (b0 : b ≠ 0) : Tw e (fun z => f' z / g' z) (fun z => f z / g z) (a / b) (c / b - a * d / b ^ 2) :=
  ((h.mul (k.inv b0)).congr (.of_forall fun z => by ring) (.of_forall fun z => by ring)).val (by ring) (by ring)
/-- two functions with one continuous slope that are one on the slice -/
lemma tw_c1 (h' : ContDiffAt ℝ 1 f' e) (h : ContDiffAt ℝ 1 f e) (z0 : ∀ z, z 0 = e 0 → f' z = f z) : Tw e f' f (f e) (D 0 f' e - D 0 f e) := by
  have q := ord1 (h'.sub h) fun z hz => sub_eq_zero.2 (z0 z hz)
  have v : D 0 (f' - f) e = D 0 f' e - D 0 f e := by unfold D; rw [fderiv_sub (h'.differentiableAt (by simp)) (h.differentiableAt (by simp))]; rfl
  exact ⟨(ord0 h'.continuousAt).val (z0 e rfl), ord0 h.continuousAt, q.val v⟩
lemma Tw.comp {φ : Event → Event} {e1 : Event} (h : Tw e1 f' f a c) (k : Tendsto φ (nr e) (𝓝 e1)) (k0 : ∀ᶠ z in nr e, φ z 0 = z 0) (t : e1 0 = e 0) : Tw e (fun z => f' (φ z)) (fun z => f (φ z)) a c :=
  ⟨h.l'.comp k k0 t, h.l.comp k k0 t, h.r.comp k k0 t⟩

lemma D_swap {F : Event → ℝ} (h : ContDiffAt ℝ 2 F e) (c d : Fin 4) : D c (D d F) e = D d (D c F) e := by
  have k : ∀ d, D d F = fun x => fderiv ℝ F x (Pi.single d 1) := fun d => rfl
  have h2 : DifferentiableAt ℝ (fderiv ℝ F) e := (h.fderiv_right (m := 1) (by norm_num)).differentiableAt (by simp)
  have s : ∀ c d, D c (D d F) e = fderiv ℝ (fderiv ℝ F) e (Pi.single c 1) (Pi.single d 1) := fun c d => by
    rw [k d]; unfold D
    rw [(h2.hasFDerivAt.clm_apply (hasFDerivAt_const (Pi.single d (1 : ℝ) : Event) e)).fderiv]; simp
  rw [s, s]
  exact (h.isSymmSndFDerivAt (by simp)) _ _
/-- how the slopes along the slice change: as the slopes of the change -/
lemma slope_change {t : ℝ} {G : Event → ℝ} (h' : ∀ z, z 0 = t → ContDiffAt ℝ 2 f' z) (h : ∀ z, z 0 = t → ContDiffAt ℝ 2 f z) (hG : ∀ z, z 0 = t → DifferentiableAt ℝ G z) (k : ∀ z, z 0 = t → D 0 f' z - D 0 f z = G z)
    {e : Event} (he : e 0 = t) (i : Fin 3) : D 0 (D i.succ f') e - D 0 (D i.succ f) e = D i.succ G e := by
  have d' := fun z hz => (D_c1 (h' z hz) 0).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0)
  have d := fun z hz => (D_c1 (h z hz) 0).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0)
  rw [D_swap (h' e he), D_swap (h e he), ← D_slice (f := fun z => D 0 f' z - D 0 f z) (fun z hz => (d' z hz).sub (d z hz)) hG k i he]
  unfold D at *; rw [fderiv_fun_sub (d' e he) (d e he)]; rfl

/-! ### a bit's two places -/
section spots
variable {v v' : Event → Space}
lemma spot_time (v : Event → Space) (z : Event) : spot v z 0 = z 0 := rfl
lemma spot_tends (hv : ContinuousAt v e) : Tendsto (spot v) (𝓝 e) (𝓝 (spot v e)) := by
  have : spot v = fun e => e + emb (v e) := funext fun e => spot_emb _ _
  rw [this]; exact continuousAt_id.add (emb.continuous.continuousAt.comp hv)
/-- F at the one place less F at the other: slopes times the way between -/
lemma hop {F : Event → ℝ} {c d : Fin 3 → ℝ} (hv : ContinuousAt v e) (hv' : ContinuousAt v' e) (same : v' e = v e) (hF : ∀ᶠ z in 𝓝 (spot v e), DifferentiableAt ℝ F z)
    (h : ∀ i : Fin 3, Ord n (spot v e) (D i.succ F) (c i)) (k : ∀ i : Fin 3, Ord m e (fun z => v' z i - v z i) (d i)) : Ord (n + m) e (fun z => F (spot v' z) - F (spot v z)) (∑ i, c i * d i) := by
  let p : Event → ℝ → Event := fun z r => spot v z + r • emb (v' z - v z)
  have near : ∀ U ∈ 𝓝 (spot v e), ∀ᶠ z in 𝓝 e, ∀ r ∈ Icc (0 : ℝ) 1, p z r ∈ U := fun U hU => by
    obtain ⟨δ, δ0, hδ⟩ := Metric.mem_nhds_iff.1 hU
    have a := (spot_tends hv).eventually (Metric.ball_mem_nhds _ (half_pos δ0))
    have b : Tendsto (fun z => ‖v' z - v z‖) (𝓝 e) (𝓝 0) := by have := (hv'.sub hv).norm.tendsto; simpa [same] using this
    filter_upwards [a, b.eventually_lt_const (half_pos δ0)] with z x y r hr
    refine hδ (Metric.mem_ball.2 ?_)
    have w : dist (p z r) (spot v z) ≤ ‖v' z - v z‖ := by
      rw [dist_eq_norm]; simp only [p, add_sub_cancel_left, norm_smul]
      rw [Real.norm_of_nonneg hr.1]; exact (mul_le_of_le_one_left (norm_nonneg _) hr.2).trans (emb_norm _)
    have := dist_triangle (p z r) (spot v z) (spot v e); have x : dist (LCC3.spot v z) (LCC3.spot v e) < δ / 2 := x; linarith
  have mv : ∀ᶠ z in 𝓝 e, ∃ r ∈ Icc (0 : ℝ) 1, F (spot v' z) - F (spot v z) = ∑ i : Fin 3, D i.succ F (p z r) * (v' z i - v z i) := by
    filter_upwards [near _ hF] with z hz
    have l : ∀ r, HasDerivAt (p z) (emb (v' z - v z)) r := fun r => by simpa [p] using ((hasDerivAt_id r).smul_const (emb (v' z - v z))).const_add (spot v z)
    have dd : ∀ r ∈ Icc (0 : ℝ) 1, HasDerivAt (fun r => F (p z r)) (fderiv ℝ F (p z r) (emb (v' z - v z))) r := fun r hr => (hz r hr).hasFDerivAt.comp_hasDerivAt r (l r)
    obtain ⟨r, hr, q⟩ := exists_hasDerivAt_eq_slope (fun r => F (p z r)) _ one_pos (fun r hr => (dd r hr).continuousAt.continuousWithinAt) fun r hr => dd r (Ioo_subset_Icc_self hr)
    refine ⟨r, Ioo_subset_Icc_self hr, ?_⟩
    have p1 : p z 1 = spot v' z := by simp only [p, one_smul, spot_emb, map_sub]; abel
    have p0 : p z 0 = spot v z := by simp [p]
    rw [p1, p0, sub_zero, div_one, along_emb] at q; rw [← q]
    exact Finset.sum_congr rfl fun i _ => mul_comm _ _
  let r : Event → ℝ := fun z => by classical exact if h : ∃ r ∈ Icc (0 : ℝ) 1, F (spot v' z) - F (spot v z) = ∑ i : Fin 3, D i.succ F (p z r) * (v' z i - v z i) then h.choose else 0
  have r1 : ∀ z, r z ∈ Icc (0 : ℝ) 1 := fun z => by
    simp only [r]; split_ifs with h
    · exact h.choose_spec.1
    · exact ⟨le_rfl, zero_le_one⟩
  have r2 : ∀ᶠ z in 𝓝 e, F (spot v' z) - F (spot v z) = ∑ i : Fin 3, D i.succ F (p z (r z)) * (v' z i - v z i) := mv.mono fun z hz => by
    simp only [r]; rw [dite_eq_left hz]; exact hz.choose_spec.2
  have go : Tendsto (fun z => p z (r z)) (nr e) (𝓝 (spot v e)) := (show Tendsto (fun z => p z (r z)) (𝓝 e) (𝓝 (spot v e)) from fun U hU => (near U hU).mono fun z hz => hz _ (r1 z)).mono_left (nr_le e)
  refine (Ord.sum fun i _ => ((h i).comp go (.of_forall fun z => ?_) rfl).mul (k i)).congr ((show ∀ᶠ z in nr e, _ from nr_le e r2).mono fun z hz => hz.symm)
  simp [p, spot_time, LCC4.emb_zero]
lemma Tw.at_spot (hv' : ContinuousAt v' e) (same : v' e = v e) (h : Tw (spot v e) f' f a c) : Tw e (fun z => f' (spot v' z)) (fun z => f (spot v' z)) a c :=
  h.comp (by have q := spot_tends hv'; rw [show LCC3.spot v' e = LCC3.spot v e by simp only [LCC3.spot, same]] at q; exact q.mono_left (nr_le e)) (.of_forall fun z => rfl) rfl
end spots

/-! ### sums over the slices near it -/
section sums
variable {t A : ℝ}
lemma ev_tends (t : ℝ) (x : Fin 3 → ℝ) : Tendsto (fun q : ℝ × (Fin 3 → ℝ) => (Fin.cons q.1 q.2 : Event)) (𝓝[≠] t ×ˢ 𝓝 x) (nr (Fin.cons t x)) := by
  refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
  · have := (LCC9.cons_cd 0).continuous.tendsto (t, x); rw [nhds_prod_eq] at this
    exact this.mono_left (Filter.prod_mono nhdsWithin_le_nhds le_rfl)
  · have : ∀ᶠ q : ℝ × (Fin 3 → ℝ) in 𝓝[≠] t ×ˢ 𝓝 x, q.1 ≠ t := tendsto_fst.eventually self_mem_nhdsWithin
    exact this.mono fun q hq => hq
/-- continuous along the slice -/
def Cx (t : ℝ) (f : Event → ℝ) : Prop := Continuous fun x : Fin 3 → ℝ => f (Fin.cons t x)
/-- limits that are taken jointly are continuous along the slice -/
lemma ord_cx {f0 : Event → ℝ} (h : ∀ e, e 0 = t → Ord n e f (f0 e)) : Cx t f0 := by
  refine continuous_iff_continuousAt.2 fun x => Metric.tendsto_nhds.2 fun ε hε => ?_
  have k := fun x => (h (Fin.cons t x) rfl).t.comp (ev_tends t x)
  have b := (Metric.tendsto_nhds.1 (k x)) (ε / 2) (half_pos hε)
  obtain ⟨U, hU, V, hV, w⟩ := Filter.mem_prod_iff.1 b
  filter_upwards [hV, eventually_mem_nhds_iff.2 hV] with y hy hy'
  have l : Tendsto (fun s : ℝ => f (Fin.cons s y) / (s - t) ^ n) (𝓝[≠] t) (𝓝 (f0 (Fin.cons t y))) := (k y).comp (tendsto_id.prodMk tendsto_const_nhds)
  have := le_of_tendsto (l.dist tendsto_const_nhds) (by filter_upwards [hU] with s hs; exact (show dist _ _ < _ from w (mk_mem_prod hs hy)).le : ∀ᶠ s in 𝓝[≠] t, dist (f (Fin.cons s y) / (s - t) ^ n) (f0 (Fin.cons t x)) ≤ ε / 2)
  linarith
lemma sum_lim {f0 : Event → ℝ} (h : ∀ e, e 0 = t → Ord n e f (f0 e)) (i : ∀ᶠ u in 𝓝[≠] t, Cs u f) : Tendsto (fun u => Sum A u f / (u - t) ^ n) (𝓝[≠] t) (𝓝 (Sum A t f0)) := by
  have k := sums_come (μ := volume) (cube_compact A) (R := fun u x => f (Fin.cons u x) / (u - t) ^ n) (R0 := fun x => f0 (Fin.cons t x)) (F := 𝓝[≠] t) (ord_cx h).continuousOn
    (fun x _ => ((h (Fin.cons t x) rfl).t.comp (ev_tends t x)).mono_left (Filter.prod_mono le_rfl nhdsWithin_le_nhds)) (i.mono fun u hu => hu.int.div_const _)
  refine k.congr fun u => ?_
  exact integral_div _ _
lemma cx_int (h : Cx t f) : IntegrableOn (fun x : Fin 3 → ℝ => f (Fin.cons t x)) (cube A) := h.continuousOn.integrableOn_compact (cube_compact A)
lemma cx_add (hf : Cx t f) (hg : Cx t g) : Sum A t (fun e => f e + g e) = Sum A t f + Sum A t g := integral_add (cx_int hf) (cx_int hg)
end sums
end LCC13.Lim
