import LCC13_Bare
import LCC13_Names
/-! What a motion obeys on every slice, told by N, h, N y, nu, N kap, mu, P, Q, Z, Xi and the helper. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (spread Glued cube slab)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k} {t : ℝ}

/-- what the bits of matter of the kind j say of a change -/
noncomputable def Mt (K : Fin k → Kind) (S : Story k) (j : Fin k) (g : Event → Fld) (e : Event) : ℝ :=
  (K j).M (place e) * ((S.N (spot (S.F.v j) e) * (g (spot (S.F.v j) e)).1.1 - sq (g (spot (S.F.v j) e)).1.2 (dash (S.F.v j) e) / 2) / S.own j e)
    + (K j).m (place e) * ((K j).f * (g (spot (S.F.v j) e)).2.1.1 + (g (spot (S.F.v j) e)).2.1.2.2.1)

/-- THE FIRST CHANGE OF THE ACTION ON A SLICE -/
theorem law_told (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (ht : t ∈ J) {g : Event → Fld} (hg : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 g e) (gg : Glued A g) :
    HasDerivAt (fun t => Sum A t fun e => Gd w S e (look (0, Pi.single 0 (g e)))) (Sum A t (fun e => Gd w S e (look (g e, slop g e))) - ∑ j, Sum A t (Mt K S j g)) t := by
  have a := law_raw oJ hA hK M ht (f := bare S g) (fun e he => bare_c1 M he (hg e he)) (bare_glue M gg)
  have b : (∫ x in cube A, Fd w S (Fin.cons t x) (look (bare S g (Fin.cons t x), slop (bare S g) (Fin.cons t x)))) - ∑ j, ∫ x in cube A, Fd1 K S j (Fin.cons t x) (look1 (bare S g (spot (S.F.v j) (Fin.cons t x))))
      = Sum A t (fun e => Gd w S e (look (g e, slop g e))) - ∑ j, Sum A t (Mt K S j g) := by
    congr 1
    · exact Sum_congr (f := fun e => Fd w S e (look (bare S g e, slop (bare S g) e))) fun e he => Fd_bare M oJ (by rw [he]; exact ht) (hg e (by rw [he]; exact ht))
    · refine Finset.sum_congr rfl fun j _ => Sum_congr (f := fun e => Fd1 K S j e (look1 (bare S g (spot (S.F.v j) e)))) fun e he => ?_
      exact Fd1_bare M (by rw [he]; exact ht) j
  rw [← b]
  refine a.congr_of_eventuallyEq ?_
  filter_upwards [oJ.mem_nhds ht] with s hs
  exact (Sum_congr (f := fun e => Fd w S e (look (0, Pi.single 0 (bare S g e)))) fun e he => Fd_time M (by rw [he]; exact hs)).symm

/-! ### the first change of the action's body, part by part -/
/-- along a line -/
lemma Gd_line (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J) (δ : Jets) {v : ℝ} (h : HasDerivAt (fun r : ℝ => Act w (Jt S e + r • δ)) v 0) : Gd w S e δ = v := by
  have u' := ((Act_cd (M.nice he)).differentiableAt (by simp)).hasFDerivAt
  rw [M.hat_raw he] at u'
  have u : HasFDerivAt (Act w) (Gd w S e) (Jt S e + (0 : ℝ) • δ) := by rw [zero_smul, add_zero]; exact u'
  have L : HasDerivAt (fun r : ℝ => Jt S e + r • δ) δ 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const δ).const_add (Jt S e)
  have c := u.comp_hasDerivAt (0 : ℝ) L
  exact c.unique h
end LCC13
