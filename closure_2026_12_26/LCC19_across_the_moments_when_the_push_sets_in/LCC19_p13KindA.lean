import LCC13_KindA
import LCC19_Statement
import LCC19_p13Hold
import LCC19_p13Motion
import LCC19_p13Slip
/-! For the wider class of motions: what LCC13_KindA proves of a motion, word for word. What the first change of the action is, kind by kind: changes of N y, nu, N kap, mu and of the four vectors. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19
open LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (spread Glued cube slab door)
open LCC10 hiding Same Bump first
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k} {t : ℝ}
section one
variable (M : Motion w K J A S)
include M
lemma Jt_eq {e : Event} (he : e 0 ∈ J) : Jt S e = ((S.N e, fun i : Fin 3 => D i.succ S.N e), (S.h e, sD S.h e), LCC9.spread S.l e,
    ((S.Y e, fun i : Fin 3 => D i.succ S.Y e), (S.F.nu e, fun i : Fin 3 => D i.succ S.F.nu e), (S.kp e, fun i : Fin 3 => D i.succ S.kp e), (S.F.mu e, fun i : Fin 3 => D i.succ S.F.mu e)), (S.F.P e, S.F.Q e, S.F.Z e, S.F.Xi e)) := by
  have o : (1 : WithTop ℕ∞) ≠ 0 := by simp
  have dn := (n1 M he).differentiableAt o
  have a : ∀ i : Fin 3, S.N e * D i.succ S.F.y e + S.F.y e * D i.succ S.N e = D i.succ S.Y e := fun i => by
    have := D_mul dn ((M.y e he).differentiableAt o) i.succ
    show _ = D i.succ (fun z => S.N z * S.F.y z) e; rw [this]; ring
  have b : ∀ i : Fin 3, S.N e * D i.succ S.F.kap e + S.F.kap e * D i.succ S.N e = D i.succ S.kp e := fun i => by
    have := D_mul dn ((M.even.2.1 e he).differentiableAt o) i.succ
    show _ = D i.succ (fun z => S.N z * S.F.kap z) e; rw [this]; ring
  unfold Jt jets; simp only [a, b]; rfl
/-- the action's body along a line -/
lemma Act_line {e : Event} (he : e 0 ∈ J) (δ : Jets) (r : ℝ) : Act w (Jt S e + r • δ) =
    Grav w.Lam (S.N e + r * δ.1.1) (fun i : Fin 3 => D i.succ S.N e + r * δ.1.2 i) (S.h e + r • δ.2.1.1) (sD S.h e + r • δ.2.1.2) (LCC9.spread S.l e + r * δ.2.2.1) / (16 * Real.pi * w.c.G)
      + √(Matrix.of (S.h e + r • δ.2.1.1)).det * (∑ i : Fin 3, (S.F.P e i + r * δ.2.2.2.2.1 i) * (D i.succ S.Y e + r * δ.2.2.2.1.1.2 i)
        - (S.N e + r * δ.1.1) * Wr w.c (w.thr (S.F.mu e + r * δ.2.2.2.1.2.2.2.1)) √(sq (S.h e + r • δ.2.1.1) (S.F.P e + r • δ.2.2.2.2.1))
        + (S.Y e + r * δ.2.2.2.1.1.1) * (S.F.nu e + r * δ.2.2.2.1.2.1.1) + (S.kp e + r * δ.2.2.2.1.2.2.1.1) * (S.F.mu e + r * δ.2.2.2.1.2.2.2.1)
        + ∑ i : Fin 3, (S.F.Q e i + r * δ.2.2.2.2.2.1 i) * (D i.succ S.kp e + r * δ.2.2.2.1.2.2.1.2 i)
        + (S.N e + r * δ.1.1) * ∑ i : Fin 3, (S.F.Z e i + r * δ.2.2.2.2.2.2.1 i) * (D i.succ S.F.nu e + r * δ.2.2.2.1.2.1.2 i)
        + (S.N e + r * δ.1.1) * ∑ i : Fin 3, (S.F.Xi e i + r * δ.2.2.2.2.2.2.2 i) * (D i.succ S.F.mu e + r * δ.2.2.2.1.2.2.2.2 i)) := by
  rw [Jt_eq M he]; rfl
/-! ### the tests -/
omit M
variable {φ : Event → ℝ} {V : Event → Space} {X : Event → Shape} {e : Event}
end one
end LCC19
