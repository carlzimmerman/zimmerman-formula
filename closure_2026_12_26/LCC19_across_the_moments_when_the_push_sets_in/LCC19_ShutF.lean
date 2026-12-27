import LCC19_ShutS
import LCC19_p15Ends1
import LCC19_p18Beside
/-! WHICH FIELDS OF A WORLD THAT PASSES THE MOMENTS Z CLOSE UP THERE, and which with their slope along the height. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued)
open LCC10 (Real3)
open LCC15 (pt go_round Rd carry)
open LCC15.Rate (aa)
open LCC18 (Sheets wave side)
open LCC18.Rate (bb)
open LCC18.NearF (rr lb qq zz uf pp ww)
namespace Shut
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J Z : Set ℝ} {A z : ℝ} {S : Story k}

/-- worlds of flat sheets at all times of J: at those of a part of J -/
lemma sheets_mono {I : Set ℝ} (h : I ⊆ J) (F : Sheets K J S) : Sheets K I S :=
  ⟨F.stuff, fun e he => F.clock e (h he), fun e he => F.shape e (h he), fun e he => F.straight e (h he), fun e he => F.push e (h he), fun j e he => F.places j e (h he)⟩

section plain
variable (P : Joined w K J Z A S)
include P
lemma cN : Cont J A S.N := ⟨fun e he => by
  by_cases h : e 0 ∈ Z
  · exact (P.N e ⟨he, h⟩).1
  · exact (P.between.N.1 e ⟨he, h⟩).continuousAt, P.between.glued.1⟩
lemma N0 {e : Event} (he : e 0 ∈ J) : 0 < S.N e := by
  by_cases h : e 0 ∈ Z
  · exact (P.N e ⟨he, h⟩).2
  · exact P.between.N.2 e ⟨he, h⟩
lemma ch_all {e : Event} (he : e 0 ∈ J) : ContinuousAt S.h e := by
  by_cases h : e 0 ∈ Z
  · exact (P.h e ⟨he, h⟩).1
  · exact (P.between.h.1 e ⟨he, h⟩).continuousAt
lemma real {e : Event} (he : e 0 ∈ J) : Real3 (S.h e) := by
  by_cases h : e 0 ∈ Z
  · exact (P.h e ⟨he, h⟩).2
  · exact P.between.h.2 e ⟨he, h⟩
lemma ch (i j : Fin 3) : Cont J A fun e => S.h e i j :=
  ⟨fun e he => (continuousAt_pi.1 (continuousAt_pi.1 (ch_all P he) i) j), P.between.glued.2.1.map fun h => h i j⟩
lemma hii {e : Event} (he : e 0 ∈ J) (i : Fin 3) : 0 < S.h e i i := by have : (Matrix.of (S.h e)).PosDef := real P he; simpa using this.diag_pos (i := i)
lemma ca : Cont J A (aa S) := (ch P 0 0).sqrt
lemma a_pos {e : Event} (he : e 0 ∈ J) : 0 < aa S e := Real.sqrt_pos.2 (hii P he 0)
lemma cb : Cont J A (bb S) := (((ch P 1 1).mul (ch P 2 2)).sqrt).sqrt
lemma b_pos {e : Event} (he : e 0 ∈ J) : 0 < bb S e := Real.sqrt_pos.2 (Real.sqrt_pos.2 (mul_pos (hii P he 1) (hii P he 2)))
lemma cr : Cont J A (rr S) := (ca P).div (cb P) fun _ he => (b_pos P he).ne'
lemma r_pos' {e : Event} (he : e 0 ∈ J) : 0 < rr S e := div_pos (a_pos P he) (b_pos P he)
lemma clb : Cont J A (lb S) := (cb P).log fun _ he => (b_pos P he).ne'
lemma cwave : Cont J A (wave S) := (((ch P 1 1).div (ch P 2 2) fun _ he => (hii P he 2).ne').log fun _ he => (div_pos (hii P he 1) (hii P he 2)).ne').div (Cont.const 4) fun _ _ => by norm_num
lemma cy : Cont J A S.F.y := ⟨fun e he => by
  by_cases h : e 0 ∈ Z
  · exact (P.push e ⟨he, h⟩).1
  · exact (P.between.y e ⟨he, h⟩).continuousAt, P.between.glued.2.2.2.1⟩
lemma cY : Cont J A S.Y := (cN P).mul (cy P)
lemma cPall {e : Event} (he : e 0 ∈ J) : ContinuousAt S.F.P e := by
  by_cases h : e 0 ∈ Z
  · exact (P.push e ⟨he, h⟩).2
  · exact P.between.P e ⟨he, h⟩
lemma cP0 : Cont J A fun e => S.F.P e 0 := ⟨fun e he => (PiLp.continuous_apply 2 _ 0).continuousAt.comp (cPall P he), P.between.glued.2.2.2.2.1.map fun P => P 0⟩
lemma cnu : Cont J A S.F.nu := ⟨fun e he => by
  by_cases h : e 0 ∈ Z
  · exact (P.even e ⟨he, h⟩).1
  · exact (P.between.even.1 e ⟨he, h⟩).continuousAt, P.between.glued.2.2.2.2.2.1⟩
lemma ckap : Cont J A S.F.kap := ⟨fun e he => by
  by_cases h : e 0 ∈ Z
  · exact (P.even e ⟨he, h⟩).2.1
  · exact (P.between.even.2.1 e ⟨he, h⟩).continuousAt, P.between.glued.2.2.2.2.2.2.1⟩
lemma cmu : Cont J A S.F.mu := ⟨fun e he => by
  by_cases h : e 0 ∈ Z
  · exact (P.even e ⟨he, h⟩).2.2
  · exact (P.between.even.2.2 e ⟨he, h⟩).continuousAt, P.between.glued.2.2.2.2.2.2.2.1⟩
lemma v_c1 (j : Fin k) {e : Event} (he : e 0 ∈ J) : ContDiffAt ℝ 1 (S.F.v j) e := by
  by_cases h : e 0 ∈ Z
  · exact P.v j e ⟨he, h⟩
  · exact (P.between.v j).1 e ⟨he, h⟩
lemma v_i (j : Fin k) (i : Fin 3) {e : Event} (he : e 0 ∈ J) : ContDiffAt ℝ 1 (fun z => S.F.v j z i) e := contDiffAt_euclidean.1 (v_c1 P j he) i
lemma cv (j : Fin k) (i : Fin 3) : Cont J A fun e => S.F.v j e i := ⟨fun e he => (v_i P j i he).continuousAt, (P.between.glue_v j).map fun v => v i⟩
lemma cdv (j : Fin k) (i : Fin 3) (c : Fin 4) : Cont J A (D c fun e => S.F.v j e i) := ⟨fun e he => D_ca (v_i P j i he) c, (cv P j i).gl.D c⟩
lemma slow' (j : Fin k) {e : Event} (he : e 0 ∈ J) : ∑ a, ∑ b, S.h (spot (S.F.v j) e) a b * D 0 (fun z => S.F.v j z a) e * D 0 (fun z => S.F.v j z b) e < S.N (spot (S.F.v j) e) ^ 2 := by
  by_cases h : e 0 ∈ Z
  · exact P.slow j e ⟨he, h⟩
  · exact P.between.slow j e ⟨he, h⟩
lemma c_spot (j : Fin k) {e : Event} (he : e 0 ∈ J) : ContinuousAt (spot (S.F.v j)) e := by
  have c : ∀ i, ContinuousAt (fun z => S.F.v j z i) e := fun i => (v_i P j i he).continuousAt
  refine continuousAt_pi.2 fun m => ?_
  refine Fin.cases ?_ (fun i => ?_) m
  · exact (continuous_apply (0 : Fin 4)).continuousAt.congr (.of_eq (funext fun z => by simp [spot]))
  · exact ((continuous_apply i.succ).continuousAt.add (c i)).congr (.of_eq (funext fun z => by simp [spot]))
/-- what has no jump, read where a bit stands -/
lemma at_bit (j : Fin k) {f : Event → ℝ} (h : Cont J A f) : Cont J A fun e => f (spot (S.F.v j) e) :=
  ⟨fun e he => ContinuousAt.comp (g := f) (f := spot (S.F.v j)) (h.ca (spot (S.F.v j) e) he) (c_spot P j he), Glued_spot (P.between.glue_v j) h.gl⟩
lemma cspeed (j : Fin k) (i : Fin 3) : Cont J A fun e => S.speed j e i := (cdv P j i 0).div (at_bit P j (cN P)) fun e he => (N0 P (e := spot (S.F.v j) e) he).ne'
lemma slow2 (j : Fin k) {e : Event} (he : e 0 ∈ J) : 0 < 1 - ∑ a, ∑ b, S.h (spot (S.F.v j) e) a b * S.speed j e a * S.speed j e b := by
  have n := N0 P (e := spot (S.F.v j) e) he
  have s := slow' P j he
  have q : ∑ a, ∑ b, S.h (spot (S.F.v j) e) a b * S.speed j e a * S.speed j e b = (∑ a, ∑ b, S.h (spot (S.F.v j) e) a b * D 0 (fun z => S.F.v j z a) e * D 0 (fun z => S.F.v j z b) e) / S.N (spot (S.F.v j) e) ^ 2 := by
    rw [Finset.sum_div]; refine Finset.sum_congr rfl fun a _ => ?_
    rw [Finset.sum_div]; refine Finset.sum_congr rfl fun b _ => ?_
    unfold Story.speed; field_simp
  rw [q, sub_pos, div_lt_one (by positivity)]; exact s
omit P in
lemma Cont.sum {ι : Type*} (s : Finset ι) {f : ι → Event → ℝ} (h : ∀ i, Cont J A (f i)) : Cont J A fun e => ∑ i ∈ s, f i e :=
  ⟨fun e he => tendsto_finsetSum s fun i _ => (h i).ca e he, fun e m => Finset.sum_congr rfl fun i _ => (h i).gl e m⟩
/-- momentum, by the statement's formula -/
lemma ccarry (j : Fin k) (i : Fin 3) : Cont J A fun e => carry S j e i := by
  unfold carry
  refine (Cont.sum _ fun l => (at_bit P j (ch P i l)).mul (cspeed P j l)).div (((Cont.const 1).sub (Cont.sum _ fun a => Cont.sum _ fun b => ((at_bit P j (ch P a b)).mul (cspeed P j a)).mul (cspeed P j b))).sqrt) fun e he => (Real.sqrt_pos.2 (slow2 P j he)).ne'
end plain
end Shut
end LCC19
