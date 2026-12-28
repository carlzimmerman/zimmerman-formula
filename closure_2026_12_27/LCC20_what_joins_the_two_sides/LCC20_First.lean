import LCC20_Val
import LCC20_Two
/-! THE FIRST CHANGE OF THE ACTION FOR A WORLD MADE OF PIECES, all fields but the places of matter changed: at the moments Z too it exists, and it is the sum of what is read event by event; the moments themselves have no volume. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC19.Whole
open LCC4 (HasD D_near spot_emb emb emb_zero emb_succ)
open LCC9 (spread Glued)
open LCC10 (Shape Real3 mix qi up sD hof hmul)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z O : Set ℝ} {A z : ℝ} {S : Story k}

/-! ### all fields but the places -/
lemma sid_cut {I : Set ℝ} {s : ℝ} (hs : s ∈ I) (h : Sid (Z ∩ I) s O) : Sid Z s O := h.imp (fun q => ⟨fun z => q.1 ⟨z, hs⟩, q.2⟩) fun q => ⟨q.1.1, q.2⟩

section first
variable (oJ : IsOpen J) (ap : LCC19.Apart J Z) (hA : 0 < A) (hK : Stuff K A) (W : Halves w K J Z A S)
include oJ ap hA hK W
omit oJ ap hA hK in
lemma Halves.vc {e : Event} (he : e 0 ∈ J) (j : Fin k) : ContinuousAt (S.F.v j) e := by
  by_cases q : e 0 ∈ Z
  · exact W.places j e ⟨he, q⟩
  · exact ((W.between.v j).1 e ⟨he, q⟩).continuousAt
omit oJ ap hK in
/-- the bounded piece of space-time where a bounded change is felt -/
lemma felt' {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : Event → E} (hf : LCC3.Bump J f) :
    ∃ C : Set Event, IsCompact C ∧ (∀ e ∈ C, e 0 ∈ J) ∧ ∀ e, e ∉ C → (f =ᶠ[𝓝 e] fun _ => 0) ∧ ∀ j, f (spot (S.F.v j) e) = 0 := by
  have cs := hf.2.1.isCompact
  let I : Set ℝ := (fun e : Event => e 0) '' tsupport f
  have cI : IsCompact I := cs.image (continuous_apply 0)
  have IJ : I ⊆ J := by rintro _ ⟨e, h, rfl⟩; exact hf.2.2 e h
  obtain ⟨R, hR⟩ := cs.exists_bound_of_continuousOn (f := fun e : Event => e) continuousOn_id
  choose B B0 hB using fun j => glued_bdd hA cI IJ (f := S.F.v j) (fun e he => W.vc he j) (W.between.glued.2.2.2.2.2.2.2.2.2.2.2 j)
  have R0 : ∀ e ∈ tsupport f, ∀ i : Fin 3, |e i.succ| ≤ R := fun e he i => (norm_le_pi_norm e i.succ).trans (hR e he)
  have BB : ∀ j, B j ≤ ∑ j, B j := fun j => Finset.single_le_sum (f := B) (fun j _ => B0 j) (Finset.mem_univ j)
  refine ⟨room I (R + ∑ j, B j), room_compact cI _, fun e he => IJ he.1, fun e he => ?_⟩
  have B1 : 0 ≤ ∑ j, B j := Finset.sum_nonneg fun j _ => B0 j
  by_cases h : e 0 ∈ I
  · have : ¬ ∀ i : Fin 3, |e i.succ| ≤ R + ∑ j, B j := fun q => he ⟨h, q⟩
    push Not at this
    obtain ⟨i, hi⟩ := this
    refine ⟨near0 fun q => ?_, fun j => image_eq_zero_of_notMem_tsupport fun q => ?_⟩
    · linarith [R0 e q i]
    · have a := R0 _ q i
      have b : |S.F.v j e i| ≤ B j := (PiLp.norm_apply_le (S.F.v j e) i).trans (hB j e h)
      rw [spot_place] at a
      have := abs_sub_abs_le_abs_sub (e i.succ) (-(S.F.v j e i)); rw [sub_neg_eq_add, abs_neg] at this
      linarith [BB j]
  · exact ⟨near0 fun q => h ⟨e, q, rfl⟩, fun j => image_eq_zero_of_notMem_tsupport fun q => h ⟨_, q, spot_time _ e⟩⟩

/-- THE FIRST CHANGE OF THE ACTION, all fields but the places changed -/
theorem first_all' {f : Event → Chg} (hf : LCC3.Bump J f) :
    Integrable (Ia w K S f) ∧ HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l (chF S.F f s) (chL S.l f s)) (∫ e, Ia w K S f e) 0 := by
  have M := W.between
  have F := M.toFits
  obtain ⟨C, cC, CJ, C0⟩ := felt' hA W hf
  let I : Set ℝ := (fun e : Event => e 0) '' C
  have cI : IsCompact I := cC.image (continuous_apply 0)
  have IJ : I ⊆ J := by rintro _ ⟨e, h, rfl⟩; exact CJ e h
  have fZ := apart_fin ap cI IJ
  have oO := LCC19.Shut.open_off oJ ap
  have off : ∀ e ∈ C, e 0 ∉ Z ∩ I → e 0 ∈ J \ Z := fun e he h => ⟨CJ e he, fun q => h ⟨q, e, he, rfl⟩⟩
  have hal : ∀ a ∈ C, ∀ O, Sid (Z ∩ I) (a 0) O → Half w (J \ Z) O (a 0) S := fun a ha O hO => half_of oJ ap hA hK W (CJ a ha) (sid_cut (I := I) (show a 0 ∈ I from ⟨a, ha, rfl⟩) hO)
  have cs : Continuous fun e => see (f e, slo f e) := see.continuous.comp (hf.1.continuous.prodMk (slo_cont hf.1))
  have ck : ∀ {e : Event}, e 0 ∈ J → ∀ j, ContinuousAt (fun e => ((0 : ℝ × ℝ × Space), see1 (f (spot (S.F.v j) e)))) e := fun {e} he j => continuousAt_const.prodMk (see1.continuous.continuousAt.comp (f := fun e => f (spot (S.F.v j) e)) (hf.1.continuous.continuousAt.comp (f := spot (S.F.v j)) (by
    have : spot (S.F.v j) = fun e => e + emb (S.F.v j e) := funext fun e => spot_emb _ _
    rw [this]; exact continuousAt_id.add (emb.continuous.continuousAt.comp (W.vc he j)))))
  have l1 : ∀ a ∈ C, ∀ O, Sid (Z ∩ I) (a 0) O → ∃ x, Tendsto (big S.F S.l) (At O a) (𝓝 x) ∧ ContDiffAt ℝ 1 (Den w) x := fun a ha O hO => by
    obtain ⟨x, hx, cx, -⟩ := (hal a ha O hO).big_lim oO hA hK M (e := a) rfl; exact ⟨x, hx, cx⟩
  have v := varyS2 (Φ := Den w) (Λ := fun j => Mat (K j).f) (q := big S.F S.l) (δ := fun e => see (f e, slo f e)) (y := fun j e => (par1 K S j e, there S.F (spot (S.F.v j) e))) (ζ := fun j e => ((0 : ℝ × ℝ × Space), see1 (f (spot (S.F.v j) e))))
    cC fZ (fun e he h => big_ca F (off e he h)) (fun e _ => cs.continuousAt) (fun j e he h => mat_ca F hK (off e he h) j) (fun j e he => ck (CJ e he) j)
    l1 fun j a ha O hO => (hal a ha O hO).mat_lim hK M j (e := a) rfl
  -- the clock keeps running
  have run : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ e ∈ C, e 0 ∉ Z ∩ I → Runs ((chF S.F f s).g e) := by
    refine all_near cC fun a ha O hO => ?_
    obtain ⟨x, hx, -, rx⟩ := (hal a ha O hO).big_lim oO hA hK M (e := a) rfl
    have t : Tendsto (fun p : ℝ × Event => (chF S.F f p.1).g p.2) (𝓝 0 ×ˢ At O a) (𝓝 (Matrix.of x.1.1)) := by
      refine tendsto_pi_nhds.2 fun i => tendsto_pi_nhds.2 fun j => ?_
      show Tendsto (fun p : ℝ × Event => S.F.g p.2 i j + p.1 * (f p.2).1 i j) _ (𝓝 (x.1.1 i j))
      have a1 : Tendsto (fun u => S.F.g u i j) (At O a) (𝓝 (x.1.1 i j)) := ((by fun_prop : Continuous fun x : Big => x.1.1 i j).tendsto x).comp hx
      have a2 : Tendsto (fun u => (f u).1 i j) (At O a) (𝓝 ((f a).1 i j)) := (((continuous_apply j).comp ((continuous_apply i).comp (continuous_fst.comp hf.1.continuous))).tendsto a).mono_left At_le
      have s0 : Tendsto (fun p : ℝ × Event => p.1) (𝓝 0 ×ˢ At O a) (𝓝 0) := tendsto_fst
      have := (a1.comp tendsto_snd).add (s0.mul (a2.comp (tendsto_snd (f := 𝓝 (0 : ℝ)))))
      rwa [zero_mul, add_zero] at this
    exact t.eventually (runs_open.mem_nhds rx)
  -- so the action's change is the change of the density of what is read
  have ch : (fun s : ℝ => LCC12.change w K S.F S.l (chF S.F f s) (chL S.l f s)) =ᶠ[𝓝 0] fun s => ∫ e in C, ((Den w (big S.F S.l e + s • see (f e, slo f e)) - ∑ j, Mat (K j).f ((par1 K S j e, there S.F (spot (S.F.v j) e)) + s • ((0 : ℝ × ℝ × Space), see1 (f (spot (S.F.v j) e))))) - (Den w (big S.F S.l e) - ∑ j, Mat (K j).f (par1 K S j e, there S.F (spot (S.F.v j) e)))) := by
    filter_upwards [run] with s hs
    unfold LCC12.change
    rw [← setIntegral_eq_integral_of_forall_compl_eq_zero (s := C) fun e he => by rw [far w K (C0 e he).1 (C0 e he).2 s, sub_self]]
    refine setIntegral_congr_ae cC.measurableSet ?_
    filter_upwards [ae_off fZ] with e hz he
    have eJ := off e he hz
    have df : ContDiffAt ℝ 1 f e := hf.1.contDiffAt.of_le (by simp)
    rw [dens_big w K S.F S.l (g1 F eJ) (runs F eJ), dens_big w K (chF S.F f s) (chL S.l f s) (fun a b => ?_) (hs e he hz), big_ch F eJ (df.differentiableAt (by simp))]
    · refine congrArg₂ _ (congrArg₂ _ rfl (Finset.sum_congr rfl fun j _ => ?_)) rfl
      show Mat (K j).f (par1 K S j e, there (chF S.F f s) (spot (S.F.v j) e)) = _
      rw [there_ch]
      refine congrArg _ (Prod.ext ?_ rfl)
      show par1 K S j e = par1 K S j e + s • (0 : ℝ × ℝ × Space)
      rw [smul_zero, add_zero]
    · show ContDiffAt ℝ 1 (fun z => S.F.g z a b + s * (f z).1 a b) e
      exact (g1 F eJ a b).add (contDiffAt_const.mul (contDiffAt_pi.1 (contDiffAt_pi.1 df.fst a) b))
  have z0 : ∀ e, e ∉ C → Ia w K S f e = 0 := fun e he => by
    unfold Ia; rw [slo_zero (C0 e he).1, (C0 e he).1.self_of_nhds, see_zero, map_zero, zero_sub, neg_eq_zero]
    exact Finset.sum_eq_zero fun j _ => by rw [(C0 e he).2 j, map_zero]; exact map_zero _
  refine ⟨(integrableOn_iff_integrable_of_support_subset fun e he => by by_contra h; exact he (z0 e h)).1 v.1, ?_⟩
  exact (v.2.congr_of_eventuallyEq ch).congr_deriv (setIntegral_eq_integral_of_forall_compl_eq_zero z0)
end first
end LCC20
