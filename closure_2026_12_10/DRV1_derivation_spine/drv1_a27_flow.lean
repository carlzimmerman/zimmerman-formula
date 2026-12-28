import Mathlib

/-!
# DRV1 A27, flow: a solution of y' = F y, followed as far as it goes

F is C^1 on an open set U of a complete normed space. Two solutions that agree at 0 agree on any connected open range
(`sol_unique`); there is one of which every other is a part (`max_exists`); and it does not end at a finite parameter as
long as it stays in a compact part of U (`max_extend`, `max_extend_left`).
Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
-/

noncomputable section
namespace DRV1.A27
open Filter Set
open scoped Topology

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {F : E → E} {U : Set E} {J : Set ℝ} {y z : ℝ → E}

/-- y stays in U and solves y' = F y on J. -/
def Sol (F : E → E) (U : Set E) (J : Set ℝ) (y : ℝ → E) : Prop := ∀ t ∈ J, y t ∈ U ∧ HasDerivAt y (F (y t)) t

/-- y is a solution on an open connected range J around 0, and every other with the same start is a part of it. -/
def Max (F : E → E) (U : Set E) (J : Set ℝ) (y : ℝ → E) : Prop :=
  IsOpen J ∧ IsPreconnected J ∧ (0:ℝ) ∈ J ∧ Sol F U J y ∧ ∀ (J' : Set ℝ) (z : ℝ → E), IsOpen J' → IsPreconnected J' →
    (0:ℝ) ∈ J' → Sol F U J' z → z 0 = y 0 → J' ⊆ J ∧ EqOn z y J'

lemma sol_unique (hF : ∀ p ∈ U, ContDiffAt ℝ 1 F p) (hJ : IsOpen J) (hc : IsPreconnected J) (h0 : (0:ℝ) ∈ J)
    (hy : Sol F U J y) (hz : Sol F U J z) (h : y 0 = z 0) : EqOn y z J := by
  have loc : ∀ t ∈ J, y t = z t → y =ᶠ[𝓝 t] z := by
    intro t ht e
    obtain ⟨K, s, hs, hL⟩ := (hF _ (hy t ht).1).exists_lipschitzOnWith
    refine ODE_solution_unique_of_eventually (v := fun _ => F) (s := fun _ => s) (K := K)
      (Eventually.of_forall fun _ => hL) ?_ ?_ e
    · filter_upwards [hJ.mem_nhds ht, (hy t ht).2.continuousAt.preimage_mem_nhds hs] with u hu hu'
        using ⟨(hy u hu).2, hu'⟩
    · filter_upwards [hJ.mem_nhds ht, (hz t ht).2.continuousAt.preimage_mem_nhds (e ▸ hs)] with u hu hu'
        using ⟨(hz u hu).2, hu'⟩
  have sub : J ⊆ {t | y =ᶠ[𝓝 t] z} := by
    refine hc.subset_of_closure_inter_subset isOpen_setOfPred_eventually_nhds ⟨0, h0, loc 0 h0 h⟩ ?_
    rintro t ⟨ht, htJ⟩
    refine loc t htJ (tendsto_nhds_unique_of_frequently_eq (hy t htJ).2.continuousAt (hz t htJ).2.continuousAt ?_)
    exact (mem_closure_iff_frequently.mp ht).mono fun u (hu : y =ᶠ[𝓝 u] z) => hu.eq_of_nhds
  exact fun t ht => (show y =ᶠ[𝓝 t] z from sub ht).eq_of_nhds

lemma sol_exists [CompleteSpace E] (hU : IsOpen U) (hF : ∀ p ∈ U, ContDiffAt ℝ 1 F p) {p : E} (hp : p ∈ U) (t0 : ℝ) :
    ∃ α : ℝ → E, α t0 = p ∧ ∃ ε > 0, Sol F U (Ioo (t0 - ε) (t0 + ε)) α := by
  obtain ⟨α, h0, ε, hε, h⟩ := (hF p hp).exists_forall_mem_closedBall_exists_eq_forall_mem_Ioo_hasDerivAt₀ t0
  have hc : ContinuousAt α t0 := (h t0 ⟨by linarith, by linarith⟩).continuousAt
  have hn : α ⁻¹' U ∈ 𝓝 t0 := hc.preimage_mem_nhds (by rw [h0]; exact hU.mem_nhds hp)
  obtain ⟨δ, hδ, hb⟩ := Metric.mem_nhds_iff.mp hn
  refine ⟨α, h0, min ε δ, lt_min hε hδ, fun t ht => ⟨hb ?_, h t ?_⟩⟩
  · rw [Real.ball_eq_Ioo]; exact ⟨by linarith [ht.1, min_le_right ε δ], by linarith [ht.2, min_le_right ε δ]⟩
  · exact ⟨by linarith [ht.1, min_le_left ε δ], by linarith [ht.2, min_le_left ε δ]⟩

/-- every start has a solution of which every other is a part. -/
theorem max_exists [CompleteSpace E] (hU : IsOpen U) (hF : ∀ p ∈ U, ContDiffAt ℝ 1 F p) {p : E} (hp : p ∈ U) :
    ∃ (J : Set ℝ) (y : ℝ → E), y 0 = p ∧ Max F U J y := by
  classical
  let C : Set (Set ℝ × (ℝ → E)) :=
    {c | IsOpen c.1 ∧ IsPreconnected c.1 ∧ (0:ℝ) ∈ c.1 ∧ Sol F U c.1 c.2 ∧ c.2 0 = p}
  have ex : ∀ t, ∃ q : E, ∀ c ∈ C, t ∈ c.1 → c.2 t = q := by
    intro t
    by_cases h : ∃ c ∈ C, t ∈ c.1
    · obtain ⟨c, hc, ht⟩ := h
      refine ⟨c.2 t, fun d hd hdt => ?_⟩
      have hi : IsPreconnected (d.1 ∩ c.1) := (hd.2.1.ordConnected.inter hc.2.1.ordConnected).isPreconnected
      exact sol_unique hF (hd.1.inter hc.1) hi ⟨hd.2.2.1, hc.2.2.1⟩ (fun u hu => hd.2.2.2.1 u hu.1)
        (fun u hu => hc.2.2.2.1 u hu.2) (hd.2.2.2.2.trans hc.2.2.2.2.symm) ⟨hdt, ht⟩
    · exact ⟨0, fun d hd hdt => (h ⟨d, hd, hdt⟩).elim⟩
  choose y hy using ex
  obtain ⟨α, hα0, ε, hε, hα⟩ := sol_exists hU hF hp 0
  have hαC : ((Ioo (0 - ε) (0 + ε), α) : Set ℝ × (ℝ → E)) ∈ C :=
    ⟨isOpen_Ioo, isPreconnected_Ioo, ⟨by linarith, by linarith⟩, hα, hα0⟩
  have h0 : (0:ℝ) ∈ ⋃₀ (Prod.fst '' C) := ⟨_, ⟨_, hαC, rfl⟩, ⟨by linarith, by linarith⟩⟩
  have y0 : y 0 = p := (hy 0 _ hαC ⟨by linarith, by linarith⟩).symm.trans hα0
  refine ⟨⋃₀ (Prod.fst '' C), y, y0, isOpen_sUnion ?_, isPreconnected_sUnion 0 _ ?_ ?_, h0, ?_, ?_⟩
  · rintro _ ⟨c, hc, rfl⟩; exact hc.1
  · rintro _ ⟨c, hc, rfl⟩; exact hc.2.2.1
  · rintro _ ⟨c, hc, rfl⟩; exact hc.2.1
  · rintro t ⟨_, ⟨c, hc, rfl⟩, ht⟩
    have e : y =ᶠ[𝓝 t] c.2 := by
      filter_upwards [hc.1.mem_nhds ht] with u hu using (hy u c hc hu).symm
    have hs := hc.2.2.2.1 t ht
    rw [e.eq_of_nhds]
    exact ⟨hs.1, hs.2.congr_of_eventuallyEq e⟩
  · intro J' w hJ' hc' h0' hw e
    have hwC : ((J', w) : Set ℝ × (ℝ → E)) ∈ C := ⟨hJ', hc', h0', hw, e.trans y0⟩
    exact ⟨fun t ht => ⟨J', ⟨_, hwC, rfl⟩, ht⟩, fun t ht => hy t _ hwC ht⟩

/-- the solution does not end at S as long as it stays in a compact part of U before S. -/
theorem max_extend [CompleteSpace E] (hU : IsOpen U) (hF : ∀ p ∈ U, ContDiffAt ℝ 1 F p) (hM : Max F U J y) {S : ℝ}
    (hS : 0 < S) (hsub : Ico 0 S ⊆ J) {K : Set E} (hK : IsCompact K) (hKU : K ⊆ U) (hy : ∀ t ∈ Ico 0 S, y t ∈ K) :
    S ∈ J := by
  obtain ⟨hJ, hc, h0, hs, hmax⟩ := hM
  by_contra hSJ
  have hJS : ∀ t ∈ J, t < S := fun t ht => by
    by_contra h
    exact hSJ (hc.ordConnected.out h0 ht ⟨hS.le, not_lt.mp h⟩)
  obtain ⟨C, hC⟩ := hK.exists_bound_of_continuousOn (f := F)
    fun p hp => (hF p (hKU hp)).continuousAt.continuousWithinAt
  have hL : LipschitzOnWith (Real.toNNReal C) y (Ico 0 S) :=
    (convex_Ico 0 S).lipschitzOnWith_of_nnnorm_hasDerivWithin_le
      (fun t ht => (hs t (hsub ht)).2.hasDerivWithinAt) fun t ht => by
        rw [← NNReal.coe_le_coe, coe_nnnorm]; exact (hC _ (hy t ht)).trans (Real.le_coe_toNNReal C)
  have hle : 𝓝[<] S ≤ 𝓟 (Ico 0 S) := le_principal_iff.mpr (Ico_mem_nhdsLT hS)
  obtain ⟨q, hq'⟩ := CompleteSpace.complete
    ((cauchy_nhds.mono (nhdsWithin_le_nhds (s := Iio S))).map_of_le hL.uniformContinuousOn hle)
  have hq : Tendsto y (𝓝[<] S) (𝓝 q) := hq'
  have hqK : q ∈ K := hK.isClosed.mem_of_tendsto hq (eventually_of_mem (Ico_mem_nhdsLT hS) hy)
  obtain ⟨α, hα0, ε, hε, hα⟩ := sol_exists hU hF (hKU hqK) S
  set w : ℝ → E := fun t => if t < S then y t else α t with hw
  have wl : ∀ t < S, w =ᶠ[𝓝 t] y := fun t ht => by
    filter_upwards [Iio_mem_nhds ht] with u hu; simp [hw, mem_Iio.mp hu]
  have wr : ∀ t, S < t → w =ᶠ[𝓝 t] α := fun t ht => by
    filter_upwards [Ioi_mem_nhds ht] with u hu; simp [hw, not_lt.mpr (mem_Ioi.mp hu).le]
  have wS : w S = q := by simp [hw, hα0]
  have dl : HasDerivWithinAt w (F q) (Iic S) S := by
    refine hasDerivWithinAt_Iic_of_tendsto_deriv (s := Ioo 0 S) ?_ ?_ (Ioo_mem_nhdsLT hS) ?_
    · intro t ht
      exact ((hs t (hsub ⟨ht.1.le, ht.2⟩)).2.congr_of_eventuallyEq (wl t ht.2)).differentiableAt.differentiableWithinAt
    · have : Tendsto w (𝓝[Ioo 0 S] S) (𝓝 q) := by
        refine (hq.mono_left (nhdsWithin_mono _ Ioo_subset_Iio_self)).congr' ?_
        filter_upwards [self_mem_nhdsWithin] with u hu; simp [hw, hu.2]
      simpa [ContinuousWithinAt, wS] using this
    · have hFq : Tendsto (fun t => F (y t)) (𝓝[<] S) (𝓝 (F q)) := (hF q (hKU hqK)).continuousAt.tendsto.comp hq
      refine hFq.congr' ?_
      filter_upwards [Ioo_mem_nhdsLT hS] with t ht
      exact (((hs t (hsub ⟨ht.1.le, ht.2⟩)).2.congr_of_eventuallyEq (wl t ht.2)).deriv).symm
  have dr : HasDerivWithinAt w (F q) (Ici S) S := by
    have h := (hα S ⟨by linarith, by linarith⟩).2
    rw [hα0] at h
    exact h.hasDerivWithinAt.congr (fun t ht => by simp [hw, not_lt.mpr (mem_Ici.mp ht)]) (by simp [hw])
  have dS : HasDerivAt w (F q) S := by
    have h := dl.union dr
    rwa [Iic_union_Ici, hasDerivWithinAt_univ] at h
  have hδ : 0 < min ε S := lt_min hε hS
  have h1 := min_le_left ε S
  have h2 := min_le_right ε S
  have sol : Sol F U (J ∪ Ioo (S - min ε S) (S + min ε S)) w := by
    intro t ht
    rcases lt_trichotomy t S with h | h | h
    · have htJ : t ∈ J := by
        rcases ht with ht | ht
        · exact ht
        · exact hsub ⟨by linarith [ht.1], h⟩
      rw [(wl t h).eq_of_nhds]
      exact ⟨(hs t htJ).1, (hs t htJ).2.congr_of_eventuallyEq (wl t h)⟩
    · subst h; rw [wS]; exact ⟨hKU hqK, dS⟩
    · have hti : t ∈ Ioo (S - ε) (S + ε) := by
        rcases ht with ht | ht
        · exact absurd (hJS t ht) (not_lt.mpr h.le)
        · exact ⟨by linarith [ht.1], by linarith [ht.2]⟩
      rw [(wr t h).eq_of_nhds]
      exact ⟨(hα t hti).1, (hα t hti).2.congr_of_eventuallyEq (wr t h)⟩
  have pre : IsPreconnected (J ∪ Ioo (S - min ε S) (S + min ε S)) :=
    IsPreconnected.union (S - min ε S / 2) (hsub ⟨by linarith, by linarith⟩) ⟨by linarith, by linarith⟩ hc
      isPreconnected_Ioo
  exact hSJ ((hmax _ w (hJ.union isOpen_Ioo) pre (Or.inl h0) sol (by simp [hw, hS])).1
    (Or.inr ⟨by linarith, by linarith⟩))

lemma Sol.neg (h : Sol F U J y) : Sol (fun p => -F p) U (Neg.neg ⁻¹' J) (fun t => y (-t)) := fun t ht =>
  ⟨(h (-t) ht).1, by simpa [Function.comp_def] using (h (-t) ht).2.scomp t (hasDerivAt_neg t)⟩

/-- the same, run backwards. -/
lemma Max.neg (h : Max F U J y) : Max (fun p => -F p) U (Neg.neg ⁻¹' J) (fun t => y (-t)) := by
  obtain ⟨hJ, hc, h0, hs, hmax⟩ := h
  have pre : ∀ {A : Set ℝ}, IsPreconnected A → IsPreconnected (Neg.neg ⁻¹' A) := fun {A} hA =>
    (hA.ordConnected.preimage_anti fun a b hab => neg_le_neg hab).isPreconnected
  refine ⟨hJ.preimage continuous_neg, pre hc, by simpa using h0, hs.neg, fun J' z hJ' hc' h0' hz e => ?_⟩
  have hz' : Sol F U (Neg.neg ⁻¹' J') (fun t => z (-t)) := by simpa using hz.neg
  obtain ⟨sub, eq⟩ := hmax _ _ (hJ'.preimage continuous_neg) (pre hc') (by simpa using h0') hz' (by simpa using e)
  refine ⟨fun t ht => sub (show -(-t) ∈ J' by rwa [neg_neg]), fun t ht => ?_⟩
  have := eq (show -(-t) ∈ J' by rwa [neg_neg])
  simpa using this

theorem max_extend_left [CompleteSpace E] (hU : IsOpen U) (hF : ∀ p ∈ U, ContDiffAt ℝ 1 F p) (hM : Max F U J y) {S : ℝ}
    (hS : 0 < S) (hsub : Ioc (-S) 0 ⊆ J) {K : Set E} (hK : IsCompact K) (hKU : K ⊆ U)
    (hy : ∀ t ∈ Ioc (-S) 0, y t ∈ K) : -S ∈ J :=
  max_extend (F := fun p => -F p) hU (fun p hp => (hF p hp).neg) hM.neg hS
    (fun t ht => hsub ⟨by linarith [ht.2], by linarith [ht.1]⟩) hK hKU
    fun t ht => hy (-t) ⟨by linarith [ht.2], by linarith [ht.1]⟩

end DRV1.A27
end
