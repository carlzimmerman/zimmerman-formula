import LCC4_Sm
/-! By parts: the equations of the six parts of space. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} (h : Set1 w M m st T a nu mu G)
include h

omit h in
lemma cs_div (i j : Fin 3) {e : Event} (cy : ∀ l, ContDiffAt ℝ ∞ (yl w a G l) e) (cw : ∀ l, ContDiffAt ℝ ∞ (wl w a G l) e) :
    ∑ l : Fin 3, D l.succ (cs w a G i j l) e = (if i = j then ∑ l : Fin 3, D l.succ (yl w a G l) e else 0) - (D i.succ (wl w a G j) e + D j.succ (wl w a G i) e) := by
  have c : ∀ l, D l.succ (cs w a G i j l) e = (if i = j then D l.succ (yl w a G l) e else 0) - ((if l = i then D l.succ (wl w a G j) e else 0) + (if l = j then D l.succ (wl w a G i) e else 0)) := fun l => by
    have o : ∀ (P : Prop) [Decidable P] {F : Event → ℝ}, ContDiffAt ℝ ∞ F e → HasD l.succ (fun z => if P then F z else 0) (if P then D l.succ F e else 0) e := fun P _ F hF => by
      split_ifs
      · exact HasD.of hF
      · simpa using HasD.const (c := l.succ) (0 : ℝ) (e := e)
    exact ((o _ (cy l)).sub ((o _ (cw j)).add (o _ (cw i)))).v
  simp only [c, Finset.sum_sub_distrib, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
  split_ifs <;> simp
end
end LCC4
