import LCC15_Coer2
import LCC19_Statement
import LCC19_p15Drift
import LCC19_p15Flat1
/-! For the wider class of motions: what LCC15_Coer2 proves of a motion, word for word. The momentum condition along the height, in a world made of flat sheets. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC15
open LCC1 LCC2 LCC3
open LCC13
open LCC9 (Glued cube spread)
open LCC10 (Shape Real3 qi up ga L3 Fl sD)
namespace Coer
open LCC15.Coer hiding fmom tLa
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
lemma tLa (M : Motion w K J A S) (ht : t ∈ J) : Tst A (La S t) fun x => D 1 (fun e => S.h e 0 0) (pt t x) / (2 * La S t x) := tst_sqrt (tst_of (th M ht 0 0)) fun x => h_pos M (e := pt t x) ht 0
/-- momentum per rest mass may be summed -/
lemma fmom (M : Motion w K J A S) (ht : t ∈ J) (j : Fin k) (i : Fin 3) : Fn A t fun e => S.mom j e i := by
  have o : Fn A t (S.own j) := ⟨fun e he => (own_c1 M (he ▸ ht) j).continuousAt, glue_own M j⟩
  have d : ∀ l, Fn A t fun e => dash (S.F.v j) e l := fun l => ⟨fun e he => (dash_c1 M (he ▸ ht) j l).continuousAt, (glue_dash (M.glue_v j)).map fun p => p l⟩
  have h : ∀ l, Fn A t fun e => S.h (spot (S.F.v j) e) i l := fun l => fspot M ht j (th M ht i l).fn
  unfold Story.mom
  exact (Fn.fin fun l => (h l).mul (d l)).div o fun e he => (own_pos M (he ▸ ht) j).ne'
end Coer
open LCC15.Coer hiding fmom tLa
open LCC19.Coer
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
end LCC19
