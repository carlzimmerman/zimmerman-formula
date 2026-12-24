import LCC5_Parts
/-! Three sets of ten parts together: the sums, and the equations they give after by parts. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

/-- the ten factors of a change of the metric and of its slopes -/
structure Tens where
  (A B : Event → ℝ)
  C : Fin 3 → Event → ℝ
  (A0 B0 : Fin 3 → Event → ℝ)
  C0 : Fin 3 → Fin 3 → Event → ℝ
  (As Bs : Fin 3 → Fin 3 → Event → ℝ)
  Cs : Fin 3 → Fin 3 → Fin 3 → Event → ℝ

namespace Tens
noncomputable def run (X : Tens) (H : Event → Tab) (e : Event) : ℝ := tally X.A X.B X.C X.A0 X.B0 X.C0 X.As X.Bs X.Cs H e
def add (X Y : Tens) : Tens := ⟨fun e => X.A e + Y.A e, fun e => X.B e + Y.B e, fun i e => X.C i e + Y.C i e, fun i e => X.A0 i e + Y.A0 i e, fun i e => X.B0 i e + Y.B0 i e, fun i l e => X.C0 i l e + Y.C0 i l e,
  fun i j e => X.As i j e + Y.As i j e, fun i j e => X.Bs i j e + Y.Bs i j e, fun i j l e => X.Cs i j l e + Y.Cs i j l e⟩
/-- smooth enough at the times T -/
structure Good (T : Set ℝ) (X : Tens) : Prop where
  A : On T X.A
  B : On T X.B
  C : ∀ i, On T (X.C i)
  A0 : ∀ i, On T (X.A0 i)
  B0 : ∀ i, On T (X.B0 i)
  C0 : ∀ i j, On T (X.C0 i j)
  As : ∀ i j, On T (X.As i j)
  Bs : ∀ i j, On T (X.Bs i j)
  Cs : ∀ i j l, On T (X.Cs i j l)
noncomputable def d00 (X : Tens) (e : Event) : ℝ := due X.A X.B X.C e
noncomputable def d0 (X : Tens) (i : Fin 3) (e : Event) : ℝ := due (X.A0 i) (X.B0 i) (X.C0 i) e
noncomputable def ds (X : Tens) (i j : Fin 3) (e : Event) : ℝ := due (X.As i j) (X.Bs i j) (X.Cs i j) e

variable {T : Set ℝ} {X Y : Tens}
lemma run_add (H : Event → Tab) (e : Event) : (X.add Y).run H e = X.run H e + Y.run H e := by
  simp only [run, add, tally, pays, Fin.sum_univ_three]; ring
lemma Good.add (hX : X.Good T) (hY : Y.Good T) : (X.add Y).Good T :=
  ⟨fun e he => (hX.A e he).add (hY.A e he), fun e he => (hX.B e he).add (hY.B e he), fun i e he => (hX.C i e he).add (hY.C i e he), fun i e he => (hX.A0 i e he).add (hY.A0 i e he), fun i e he => (hX.B0 i e he).add (hY.B0 i e he),
    fun i j e he => (hX.C0 i j e he).add (hY.C0 i j e he), fun i j e he => (hX.As i j e he).add (hY.As i j e he), fun i j e he => (hX.Bs i j e he).add (hY.Bs i j e he), fun i j l e he => (hX.Cs i j l e he).add (hY.Cs i j l e he)⟩

lemma due_add {α β0 α' β0' : Event → ℝ} {β β' : Fin 3 → Event → ℝ} {e : Event} (he : e 0 ∈ T) (h1 : On T β0) (h2 : On T β0') (h3 : ∀ i, On T (β i)) (h4 : ∀ i, On T (β' i)) :
    due (fun e => α e + α' e) (fun e => β0 e + β0' e) (fun i e => β i e + β' i e) e = due α β0 β e + due α' β0' β' e := by
  have o : ∀ {F : Event → ℝ} (c : Fin 4), On T F → HasD c F (D c F e) e := fun c h => ⟨(h e he).differentiableAt (by simp), rfl⟩
  unfold due
  rw [((o 0 h1).add (o 0 h2)).v]
  simp only [((o _ (h3 _)).add (o _ (h4 _))).v, Finset.sum_add_distrib]; ring

variable (hX : X.Good T) (hY : Y.Good T) {e : Event} (he : e 0 ∈ T)
include hX hY he
lemma d00_add : (X.add Y).d00 e = X.d00 e + Y.d00 e := due_add he hX.B hY.B hX.C hY.C
lemma d0_add (i : Fin 3) : (X.add Y).d0 i e = X.d0 i e + Y.d0 i e := due_add he (hX.B0 i) (hY.B0 i) (hX.C0 i) (hY.C0 i)
lemma ds_add (i j : Fin 3) : (X.add Y).ds i j e = X.ds i j e + Y.ds i j e := due_add he (hX.Bs i j) (hY.Bs i j) (hX.Cs i j) (hY.Cs i j)
omit hX hY he
lemma Good.iff (hX : X.Good T) (hT : IsOpen T) (sy : ∀ i j, ∀ e, e 0 ∈ T → X.ds i j e = X.ds j i e) :
    (∀ H : Event → Tab, (∀ e, (H e).IsSymm) → (∀ i j, Bump T fun e => H e i j) → ∫ e, X.run H e = 0) ↔
    (∀ e, e 0 ∈ T → X.d00 e = 0) ∧ (∀ i, ∀ e, e 0 ∈ T → X.d0 i e = 0) ∧ ∀ i j, ∀ e, e 0 ∈ T → X.ds i j e = 0 :=
  tally_iff hX.A hX.B hX.C hX.A0 hX.B0 hX.C0 hX.As hX.Bs hX.Cs hT sy
end Tens
end LCC6
