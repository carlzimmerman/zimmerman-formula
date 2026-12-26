import LCC10_Statement
/-! LCC10, second set, frozen after S1 to S7 were proved: matter that is held up by something. `AtRest` lets every bit of matter answer for itself, so stars and gas can lie there only where there is no pull. Here nothing of the kind is asked: the fields at rest may be any smooth ones.
What holds the matter up (orbits, pressure) is not in the action. It has to cancel the part of the action's change that is of first order in the ripple's height r; so only the part even in r is asked for here. What even part the holder has of its own is by hand, not in Lean (addendum A).
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3
open LCC9 (calm)
variable {k : ℕ}

/-- FIELDS AT REST, whether the action allows them or not: `AtRest` without its last line -/
structure Placed (w : Law) (K : Fin k → Kind) (H : Home) (x0 : Space) (R : ℝ) (b : Space) : Prop where
  R0 : 0 < R
  N : ∀ x ∈ Metric.ball x0 R, ContDiffAt ℝ ∞ H.N x ∧ 0 < H.N x
  h : ∀ x ∈ Metric.ball x0 R, ContDiffAt ℝ ∞ H.h x ∧ Real3 (H.h x)
  Y : ∀ x ∈ Metric.ball x0 R, ContDiffAt ℝ ∞ H.Y x
  P : ∀ x ∈ Metric.ball x0 R, ContDiffAt ℝ ∞ H.P x
  M : ∀ j, ContinuousOn (K j).M (Metric.ball x0 R) ∧ ContinuousOn (K j).m (Metric.ball x0 R)
  here : H.N x0 = 1 ∧ H.h x0 = fun i j => if i = j then 1 else 0
  low : (w.par H.mu).D0 < 1
  push : b ≠ 0 ∧ ‖b‖ ≠ (w.par H.mu).edge ∧ H.P x0 = calm (w.par H.mu) b

/-- `Comes` for the part of the action's change that is even in the ripple's height -/
def Evens (w : Law) (K : Fin k → Kind) (H : Home) (x0 : Space) (G G' : Rip k) (L : ℝ) : Prop :=
  Tendsto (fun q : ℝ × ℝ => (shift w K H (short x0 q.1 G) (short x0 q.1 G') q.2 + shift w K H (short x0 q.1 G) (short x0 q.1 G') (-q.2)) / (2 * (q.2 ^ 2 * q.1 ^ 5))) (𝓝[>] 0 ×ˢ 𝓝[≠] 0) (𝓝 L)

/-- S8. S2 on any smooth fields at rest, for the even part -/
def S8 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (H : Home) (x0 : Space) (R : ℝ) (b : Space) (J : Set ℝ) (G G' : Rip k) (C : Set Event),
  Placed w K H x0 R b → IsOpen J → Smooth J G → Smooth J G' → IsCompact C → C ⊆ {e | e 0 ∈ J} → (∀ e, e ∉ C → G'.a e = G.a e ∧ G'.b e = G.b e ∧ G'.s e = G.s e ∧ G'.u e = G.u e ∧ G'.p e = G.p e ∧ ∀ j, G'.x j e = G.x j e) →
  Evens w K H x0 G G' (∫ e, (soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G' e - soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G e))

/-- `Allowed`, for the even part -/
def AllowedE (w : Law) (K : Fin k → Kind) (H : Home) (x0 : Space) (J : Set ℝ) (G : Rip k) : Prop :=
  ∀ X : Rip k, Bump {e | e 0 ∈ J} X → ∃ L : ℝ → ℝ, (∀ t, Evens w K H x0 G (plus G X t) (L t)) ∧ HasDerivAt L 0 0

/-- S9. S3 on any smooth fields at rest, for the even part: the same equations -/
def S9 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (H : Home) (x0 : Space) (R : ℝ) (b : Space) (J : Set ℝ) (G : Rip k),
  Placed w K H x0 R b → IsOpen J → Smooth J G → (AllowedE w K H x0 J G ↔ Obeys (w.par H.mu) w.lam b (fun j => (K j).M x0) J G)

/-- F6. Altered, to be proved false: S2 as it stands (not only the even part) on any smooth fields at rest -/
def F6 : Prop := ∀ (k : ℕ) (w : Law) (K : Fin k → Kind) (H : Home) (x0 : Space) (R : ℝ) (b : Space) (J : Set ℝ) (G G' : Rip k) (C : Set Event),
  Placed w K H x0 R b → IsOpen J → Smooth J G → Smooth J G' → IsCompact C → C ⊆ {e | e 0 ∈ J} → (∀ e, e ∉ C → G'.a e = G.a e ∧ G'.b e = G.b e ∧ G'.s e = G.s e ∧ G'.u e = G.u e ∧ G'.p e = G.p e ∧ ∀ j, G'.x j e = G.x j e) →
  Comes w K H x0 G G' (∫ e, (soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G' e - soft (w.par H.mu) w.lam b (fun j => (K j).M x0) G e))
end LCC10
