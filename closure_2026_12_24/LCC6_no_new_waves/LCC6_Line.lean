import LCC6_Beat
/-! Along time at one place: what starts from nothing by a law of the first order stays nothing. -/
open Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

/-- the place of x at the time t -/
def spotAt (t : ℝ) (x : Event) : Event := Fin.cons t fun l => x l.succ
lemma spotAt_0 (t : ℝ) (x : Event) : spotAt t x 0 = t := rfl
lemma spotAt_self (x : Event) : spotAt (x 0) x = x := by
  funext i; refine Fin.cases rfl (fun _ => rfl) i
lemma spot_der (t : ℝ) (x : Event) : HasDerivAt (fun s => spotAt s x) (Pi.single 0 1) t := by
  rw [hasDerivAt_pi]; intro i
  refine Fin.cases ?_ (fun l => ?_) i
  · rw [Pi.single_eq_same]; exact hasDerivAt_id' t
  · rw [Pi.single_eq_of_ne (Fin.succ_ne_zero l)]; exact hasDerivAt_const t (x l.succ)

/-- from nothing, nothing -/
lemma stay {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {T : Set ℝ} (conn : IsPreconnected T) {t0 : ℝ} (h0 : t0 ∈ T) {f f' : ℝ → E} (hf : ∀ t ∈ T, HasDerivAt f (f' t) t) {C : ℝ → ℝ} (hC : ContinuousOn C T)
    (bound : ∀ t ∈ T, ‖f' t‖ ≤ C t * ‖f t‖) (z : f t0 = 0) : ∀ t ∈ T, f t = 0 := by
  intro t ht
  rcases le_total t0 t with l | l
  · have I : Icc t0 t ⊆ T := conn.ordConnected.out h0 ht
    obtain ⟨K, hK⟩ := isCompact_Icc.exists_bound_of_continuousOn (hC.mono I)
    refine eq_zero_of_abs_deriv_le_mul_abs_self_of_eq_zero_right (f := f) (f' := f') (K := K) (a := t0) (b := t) (fun s hs => (hf s (I hs)).continuousAt.continuousWithinAt) (fun s hs => (hf s (I (Ico_subset_Icc_self hs))).hasDerivWithinAt) z
      (fun s hs => (bound s (I (Ico_subset_Icc_self hs))).trans (mul_le_mul_of_nonneg_right ((le_abs_self _).trans (hK s (Ico_subset_Icc_self hs))) (norm_nonneg _))) t ⟨l, le_rfl⟩
  · have I : Icc t t0 ⊆ T := conn.ordConnected.out ht h0
    obtain ⟨K, hK⟩ := isCompact_Icc.exists_bound_of_continuousOn (hC.mono I)
    have J : ∀ s ∈ Icc (-t0) (-t), -s ∈ Icc t t0 := fun s hs => ⟨by linarith [hs.2], by linarith [hs.1]⟩
    have g : ∀ s ∈ Icc (-t0) (-t), HasDerivAt (fun s => f (-s)) (-f' (-s)) s := fun s hs => by
      exact ((hf (-s) (I (J s hs))).scomp s (hasDerivAt_neg' s)).congr_deriv (by simp)
    have := eq_zero_of_abs_deriv_le_mul_abs_self_of_eq_zero_right (f := fun s => f (-s)) (f' := fun s => -f' (-s)) (K := K) (a := -t0) (b := -t) (fun s hs => (g s hs).continuousAt.continuousWithinAt) (fun s hs => (g s (Ico_subset_Icc_self hs)).hasDerivWithinAt)
      (by simpa using z) (fun s hs => by
        rw [norm_neg]
        exact (bound _ (I (J s (Ico_subset_Icc_self hs)))).trans (mul_le_mul_of_nonneg_right ((le_abs_self _).trans (hK _ (J s (Ico_subset_Icc_self hs)))) (norm_nonneg _))) (-t) ⟨by linarith, le_rfl⟩
    simpa using this

section
variable {T : Opens ℝ}
lemma line (F : S T) (x : Event) {t : ℝ} (ht : t ∈ T) : HasDerivAt (fun s => fill F.1 (spotAt s x)) (fill (d 0 F).1 (spotAt t x)) t := by
  have h : spotAt t x 0 ∈ T := ht
  rw [← ev_fill (d 0 F) h, ev_d]
  exact ((F.2 _ h).differentiableAt (by simp)).hasFDerivAt.comp_hasDerivAt t (spot_der t x)

/-- a member whose slope in time is 0 and that is 0 at the time t0 is 0 -/
lemma still {F : S T} (conn : IsPreconnected (T : Set ℝ)) {t0 : ℝ} (h0 : t0 ∈ T) (dF : d 0 F = 0) (z : ∀ e (he : e 0 ∈ T), e 0 = t0 → ev e he F = 0) : F = 0 := S.ext' fun e he => by
  have := stay conn h0 (f := fun s => fill F.1 (spotAt s e)) (f' := fun s => fill (d 0 F).1 (spotAt s e)) (C := fun _ => 0) (fun t ht => line F e ht) continuousOn_const
    (fun t ht => by rw [← ev_fill (d 0 F) (e := spotAt t e) ht, dF]; simp) (by rw [← ev_fill F (e := spotAt t0 e) h0]; exact z _ h0 rfl) (e 0) he
  rw [map_zero, ev_fill, ← spotAt_self e]; exact this

/-- 0 on the slice t0: then its slopes along the slice are 0 there -/
lemma slice {F : S T} {t0 : ℝ} (z : ∀ e (he : e 0 ∈ T), e 0 = t0 → ev e he F = 0) (i : Fin 3) : ∀ e (he : e 0 ∈ T), e 0 = t0 → ev e he (d i.succ F) = 0 := fun e he h => by
  have l : HasDerivAt (fun t : ℝ => e + t • (Pi.single i.succ 1 : Event)) (Pi.single i.succ 1) 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (Pi.single i.succ 1 : Event)).const_add e
  have h1 : HasDerivAt (fun t : ℝ => fill F.1 (e + t • (Pi.single i.succ 1 : Event))) (D i.succ (fill F.1) e) 0 := by
    have df' : HasFDerivAt (fill F.1) (fderiv ℝ (fill F.1) e) (e + (0 : ℝ) • (Pi.single i.succ 1 : Event)) := by simpa using ((F.2 e he).differentiableAt (by simp)).hasFDerivAt
    exact df'.comp_hasDerivAt (0 : ℝ) l
  have z0 : ∀ t : ℝ, (e + t • (Pi.single i.succ 1 : Event)) 0 = e 0 := fun t => by simp [Fin.succ_ne_zero]
  have e1 : (fun t : ℝ => fill F.1 (e + t • (Pi.single i.succ 1 : Event))) = fun _ => 0 := by
    funext t
    have he' : (e + t • (Pi.single i.succ 1 : Event)) 0 ∈ T := by rw [z0]; exact he
    rw [← ev_fill F he']; exact z _ he' (by rw [z0]; exact h)
  rw [e1] at h1
  rw [ev_d]; exact h1.unique (hasDerivAt_const _ _)
lemma slice_dv {X : Fin 3 → S T} {t0 : ℝ} (z : ∀ i e (he : e 0 ∈ T), e 0 = t0 → ev e he (X i) = 0) : ∀ e (he : e 0 ∈ T), e 0 = t0 → ev e he (dv X) = 0 := fun e he h => by
  unfold dv; rw [map_sum]; exact Finset.sum_eq_zero fun i _ => slice (z i) i e he h
end
end LCC6
