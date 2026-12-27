import LCC13_Vary
import LCC19_Statement
import LCC19_p13First
/-! For the wider class of motions: what LCC13_Vary proves of a motion, changed in 2 places where the wider class asks for it. The first change of the action under any smooth bounded change of all fields but the places of matter: it is zero for every motion. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19
open LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near dens_local spot_emb emb)
open LCC9 (spread Glued cube slab)
open LCC10 hiding Same Bump
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k}
/-! ### the metric of a change -/
/-! ### a small change leaves the clock running and the slices measuring -/
lemma plain_nudge (M : Motion w K J A S) {f : Event → Fld} (hf : LCC3.Bump J f) : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ z, z 0 ∈ J → Plain ((nudge S.F f s).g z) := by
  have key : ∀ᶠ s in 𝓝 (0 : ℝ), ∀ z ∈ tsupport f, (nudge S.F f s).g z 0 0 < 0 ∧ 0 < (Matrix.of fun i j : Fin 3 => (nudge S.F f s).g z i.succ j.succ).det := by
    refine hf.2.1.isCompact.eventually_forall_of_forall_eventually (x₀ := (0 : ℝ)) (P := fun s z => (nudge S.F f s).g z 0 0 < 0 ∧ 0 < (Matrix.of fun i j : Fin 3 => (nudge S.F f s).g z i.succ j.succ).det) fun z hz => ?_
    have zJ := hf.2.2 z hz
    have p := M.plain zJ
    have g : ∀ a b, ContinuousAt (fun q : ℝ × Event => S.F.g q.2 a b) (0, z) := fun a b => ContinuousAt.comp (g := fun z => S.F.g z a b) (f := fun q : ℝ × Event => q.2) (M.g1 zJ a b).continuousAt continuousAt_snd
    have cf : ContinuousAt (fun q : ℝ × Event => f q.2) (0, z) := (hf.1.continuous.comp continuous_snd).continuousAt
    have c1 : ContinuousAt (fun q : ℝ × Event => (nudge S.F f q.1).g q.2 0 0) (0, z) := by
      simp only [ng00]; exact (g 0 0).add (continuousAt_fst.mul (cf.fst.fst.neg))
    have ch : ∀ i j, ContinuousAt (fun q : ℝ × Event => half (f q.2).1.2 i j) (0, z) := fun i j => by
      have a : ∀ i j, ContinuousAt (fun q : ℝ × Event => (f q.2).1.2 i j) (0, z) := fun i j => continuousAt_pi.1 (continuousAt_pi.1 cf.fst.snd i) j
      unfold half; exact ((a i j).add (a j i)).div_const 2
    have cs : ∀ i j : Fin 3, ContinuousAt (fun q : ℝ × Event => (nudge S.F f q.1).g q.2 i.succ j.succ) (0, z) := fun i j => by
      simp only [ngss]; exact (g _ _).add (continuousAt_fst.mul (ch i j))
    have c2 : ContinuousAt (fun q : ℝ × Event => (Matrix.of fun i j : Fin 3 => (nudge S.F f q.1).g q.2 i.succ j.succ).det) (0, z) := by
      simp only [Matrix.det_fin_three, Matrix.of_apply]; fun_prop
    refine (c1.eventually_lt continuousAt_const ?_).and (continuousAt_const.eventually_lt c2 ?_)
    · simp only [ng00]; simpa using p.run
    · simp only [ngss]; simpa using p.det
  filter_upwards [key] with s hs z hz
  by_cases h : z ∈ tsupport f
  · refine ⟨fun i => ⟨?_, ?_⟩, (hs z h).1, (hs z h).2, fun i j => ?_⟩
    · rw [ng0s]; exact ((M.plain hz).off i).1
    · rw [ngs0]; exact ((M.plain hz).off i).2
    · rw [ngss, ngss, half_symm, (M.plain hz).symm i j]
  · rw [ng_zero S.F s (image_eq_zero_of_notMem_tsupport h)]; exact M.plain hz
/-! ### the density along a change -/
lemma dens_nudge (oJ : IsOpen J) (M : Motion w K J A S) {f : Event → Fld} (hf : LCC3.Bump J f) :
    ∀ᶠ s in 𝓝 (0 : ℝ), ∀ e, e 0 ∈ J → LCC11.dens w K (nudge S.F f s) (nudgeL S.l f s) e =
      Act w (hat (raw S.F S.l e + s • look (f e, slop f e))) - ∑ j, Lumq (K j).f ((par1 K S j e, raw1 S.F (spot (S.F.v j) e)) + s • ((0 : ℝ × ℝ × Space), look1 (f (spot (S.F.v j) e)))) := by
  filter_upwards [plain_nudge M hf] with s hs e he
  have nJ : ∀ᶠ z : Event in 𝓝 e, z 0 ∈ J := (oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds he
  have df : DifferentiableAt ℝ f e := (hf.1.differentiable (by simp)).differentiableAt
  have dh : ∀ i j, DifferentiableAt ℝ (fun z => half (f z).1.2 i j) e := fun i j => by
    have a : ∀ i j, DifferentiableAt ℝ (fun z => (f z).1.2 i j) e := fun i j => differentiableAt_pi.1 (differentiableAt_pi.1 df.fst.snd i) j
    have q := (DifferentiableAt.fun_add (a i j) (a j i)).mul_const ((2 : ℝ)⁻¹)
    unfold half; simpa only [div_eq_mul_inv] using q
  have dg : ∀ a b, DifferentiableAt ℝ (fun z => (nudge S.F f s).g z a b) e := fun a b => by
    have g := fun a b => (M.g1 he a b).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0)
    refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
    · simp only [ng00]; exact (g _ _).add ((df.fst.fst.neg).const_mul s)
    · simp only [ng0s]; exact g _ _
    · simp only [ngs0]; exact g _ _
    · simp only [ngss]; exact (g _ _).add ((dh i j).const_mul s)
  rw [dens_raw w K (F := nudge S.F f s) (nudgeL S.l f s) (nJ.mono fun z hz => hs z hz) dg fun j => hs _ he, raw_nudge M he df s]
  congr 1
  refine Finset.sum_congr rfl fun j _ => ?_
  show Lumq (K j).f (((K j).M (place e), (K j).m (place e), dash (S.F.v j) e), raw1 (nudge S.F f s) (spot (S.F.v j) e)) = _
  rw [raw1_nudge]
  congr 1
  refine Prod.ext ?_ rfl
  show par1 K S j e = par1 K S j e + s • (0 : ℝ × ℝ × Space)
  rw [smul_zero, add_zero]
end LCC19
