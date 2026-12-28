import LCC20_Cov
import LCC20_Slope
import LCC20_FirstV
/-! WHAT THE ACTION ASKS AT A MOMENT. A change that does not vanish at the moment z is cut off around z, more and more narrowly. If the action is stationary under the change and under all that is left of it, then the jump of what the change's slope in time is paired with sums up to zero over the slice; since the change may be large anywhere, that pair has no jump anywhere. And the other way round: if the pair has no jump, then being stationary under what is left is enough. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC19.Whole LCC19.Cut
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (spread Glued)
open LCC10 (Shape Real3 mix)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z O : Set ℝ} {A z : ℝ} {S : Story k}

/-! ### the pairs come to a value from each side -/
lemma pair_gen {Q P : Type*} [NormedAddCommGroup Q] [NormedSpace ℝ Q] [NormedAddCommGroup P] [NormedSpace ℝ P] {Φ : Q → ℝ} {X : Event → Q} {x : Q} (s : P →L[ℝ] Q) {l : Filter Event} (hx : Tendsto X l (𝓝 x)) (cx : ContDiffAt ℝ 1 Φ x)
    {p : Event → P} {p0 : P} (hp : Tendsto p l (𝓝 p0)) : Tendsto (fun e => fderiv ℝ Φ (X e) (s (p e))) l (𝓝 (fderiv ℝ Φ x (s p0))) := by
  have a : Tendsto (fun e => fderiv ℝ Φ (X e)) l (𝓝 (fderiv ℝ Φ x)) := ((cx.fderiv_right (m := 0) (by simp)).continuousAt.tendsto).comp hx
  have b : Tendsto (fun e => s (p e)) l (𝓝 (s p0)) := (s.continuous.tendsto p0).comp hp
  exact (isBoundedBilinearMap_apply (𝕜 := ℝ) (E := Q) (F := ℝ)).continuous.tendsto (fderiv ℝ Φ x, s p0) |>.comp (a.prodMk_nhds b)
lemma single_cont {f : Event → Chg} (cf : Continuous f) : Continuous fun e : Event => (((0 : Chg), (Pi.single 0 (f e) : Fin 4 → Chg)) : Chg × (Fin 4 → Chg)) := by
  refine continuous_const.prodMk (continuous_pi fun c => ?_)
  by_cases hc : c = 0
  · subst hc; simpa using cf
  · simp only [Pi.single_eq_of_ne hc]; exact continuous_const
section lims
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : LCC19.Motion w K J A S) (H : Half w J O z S)
include oJ hA hK M H
/-- what is paired with a change that has no jump itself -/
lemma Half.pair_lim {e : Event} (he : e 0 = z) : ∃ L : Big →L[ℝ] ℝ, ∀ f : Event → Chg, Continuous f → Tendsto (Ba w S f) (At O e) (𝓝 (L (see ((0 : Chg), (Pi.single 0 (f e) : Fin 4 → Chg))))) := by
  obtain ⟨x, hx, cx, -⟩ := H.big_lim oJ hA hK M he
  refine ⟨fderiv ℝ (Den w) x, fun f cf => ?_⟩
  have p := ((single_cont cf).tendsto e).mono_left (At_le (O := O) (e := e))
  exact pair_gen see hx cx p
lemma Half.Ba {f : Event → Chg} (cf : Continuous f) : Has O z (LCC19.Whole.Ba w S f) := fun e he => by
  obtain ⟨L, h⟩ := H.pair_lim oJ hA hK M he; exact ⟨_, h f cf⟩
lemma Half.cov (X : Chg) : Has O z (LCC20.cov w S X) := by
  have h := H.Ba oJ hA hK M (f := fun _ => X) continuous_const
  exact h
lemma Half.val_Ba {f : Event → Chg} (cf : Continuous f) {e : Event} (he : e 0 = z) : val O (LCC19.Whole.Ba w S f) e = val O (LCC20.cov w S (f e)) e := by
  obtain ⟨L, h⟩ := H.pair_lim oJ hA hK M he
  rw [val_eq H.ne he (h f cf)]
  have b := val_eq H.ne he (h (fun _ => f e) continuous_const)
  exact b.symm
end lims

/-! ### the cut-off, for a world made of pieces -/
section jump
variable (oJ : IsOpen J) (ap : LCC19.Apart J Z) (hA : 0 < A) (hK : Stuff K A) (W : Halves w K J Z A S)
include oJ ap hA hK W
theorem jump_all {f : Event → Chg} (hf : LCC3.Bump J f) (hz : z ∈ J ∩ Z) :
    Tendsto (fun n : ℕ => ∫ e, Ia w K S (fun e => chi z n e • f e) e) atTop (𝓝 ((∫ e, Ia w K S f e) + ∫ x : Fin 3 → ℝ, (val (Ioi z) (cov w S (f (Fin.cons z x))) (Fin.cons z x) - val (Iio z) (cov w S (f (Fin.cons z x))) (Fin.cons z x)))) := by
  have M := W.between
  have oO := LCC19.Shut.open_off oJ ap
  let C := tsupport f
  have cC : IsCompact C := hf.2.1.isCompact
  let I : Set ℝ := (fun e : Event => e 0) '' C
  have cI : IsCompact I := cC.image (continuous_apply 0)
  have IJ : I ⊆ J := by rintro _ ⟨e, h, rfl⟩; exact hf.2.2 e h
  have fZ := apart_fin ap cI IJ
  have H1 := half_of oJ ap hA hK W hz.1 (O := Iio z) (Or.inr ⟨hz.2, Or.inl rfl⟩)
  have H2 := half_of oJ ap hA hK W hz.1 (O := Ioi z) (Or.inr ⟨hz.2, Or.inr rfl⟩)
  have cf := hf.1.continuous
  have B0 : ∀ e, e ∉ C → Ba w S f e = 0 := fun e he => by unfold LCC19.Whole.Ba; rw [image_eq_zero_of_notMem_tsupport he, Pi.single_zero, see_zero, map_zero]
  have r := read_jump (z := z) (I := Ia w K S f) (B := Ba w S f) (F := fun n => Ia w K S (fun e => chi z n e • f e)) cC fZ (first_all' oJ ap hA hK W hf).1
    (fun n => (first_all' oJ ap hA hK W (bump_mono sdiff_subset (cut_bump hf z n))).1) (fun n e => by rw [Ia_cut z n hf.1 e]; rfl) (fun e he => ?_) B0 (H1.Ba oO hA hK M cf) (H2.Ba oO hA hK M cf)
  · have q : ∀ x : Fin 3 → ℝ, (val (Ioi z) (cov w S (f (Fin.cons z x))) (Fin.cons z x) - val (Iio z) (cov w S (f (Fin.cons z x))) (Fin.cons z x)) = val (Ioi z) (Ba w S f) (Fin.cons z x) - val (Iio z) (Ba w S f) (Fin.cons z x) := fun x => by
      rw [H1.val_Ba oO hA hK M cf (e := Fin.cons z x) (by simp), H2.val_Ba oO hA hK M cf (e := Fin.cons z x) (by simp)]
    simp only [q]; exact r
  · by_cases h : e ∈ C
    · have eJ : e 0 ∈ J \ Z := ⟨hf.2.2 e h, fun q => he ⟨q, e, h, rfl⟩⟩
      have p : Continuous fun e : Event => (Pi.single 0 (f e) : Fin 4 → Chg) := continuous_pi fun c => by
        by_cases hc : c = 0
        · subst hc; simpa using cf
        · simp only [Pi.single_eq_of_ne hc]; exact continuous_const
      have q : Continuous fun e : Event => see ((0 : Chg), (Pi.single 0 (f e) : Fin 4 → Chg)) := see.continuous.comp (continuous_const.prodMk p)
      exact (dden_ca M.toFits eJ).clm_apply q.continuousAt
    · exact continuousAt_const.congr (by filter_upwards [(isClosed_tsupport f).isOpen_compl.mem_nhds h] with y hy using (B0 y hy).symm)
end jump
end LCC20
