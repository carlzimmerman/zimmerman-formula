import LCC13_Two6
/-! TWO MOTIONS IN ONE STATE, a moment later: the names of the parts of the exact inequality between them. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (spread Glued cube slab door)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t u : ℝ}
/-- by how much the clocks differ where lengths differ by lam; how much more the volumes differ than by lam: g = r'/(lam r) - 1, and g/(1+g); the push's potentials' difference -/
noncomputable def du (S S' : Story k) (lam : Event → ℝ) (e : Event) : ℝ := S'.N e * lam e - S.N e
noncomputable def dg (S S' : Story k) (lam : Event → ℝ) (e : Event) : ℝ := S'.root e / (lam e * S.root e) - 1
noncomputable def dh (S S' : Story k) (lam : Event → ℝ) (e : Event) : ℝ := 1 - lam e * S.root e / S'.root e
noncomputable def dY (S S' : Story k) (e : Event) : ℝ := S'.Y e - S.Y e
/-- the parts of the inequality, sums over the slice u -/
noncomputable def E1 (S S' : Story k) (lam : Event → ℝ) (A u : ℝ) : ℝ := Sum A u fun e =>
  S'.root e * (du S S' lam e / lam e * L3 (S'.q e) (sD S'.h e) - ∑ i : Fin 3, D i.succ (fun z => du S S' lam z / lam z) e * Fl (S'.q e) (sD S'.h e) i)
    - S.root e * (du S S' lam e * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ (du S S' lam) e * Fl (S.q e) (sD S.h e) i)
noncomputable def E2 (w : Law) (S S' : Story k) (lam : Event → ℝ) (A u : ℝ) : ℝ := Sum A u fun e =>
  du S S' lam e * (S'.root e / lam e * (S'.kk e - S'.grow e ^ 2 + 2 * w.Lam) - S.root e * (S.kk e - S.grow e ^ 2 + 2 * w.Lam))
noncomputable def E3 (K : Fin k → Kind) (S S' : Story k) (lam : Event → ℝ) (A u : ℝ) : ℝ := ∑ j, Sum A u fun e =>
  (K j).M (place e) * (S'.gam j e * (du S S' lam (spot (S'.F.v j) e) / lam (spot (S'.F.v j) e)) - S.gam j e * du S S' lam (spot (S.F.v j) e))
noncomputable def C1 (w : Law) (S S' : Story k) (lam : Event → ℝ) (A u : ℝ) : ℝ :=
  S'.c1 w u * Sum A u (fun e => S'.root e * dh S S' lam e) - S.c1 w u * Sum A u fun e => S.root e * dg S S' lam e
noncomputable def C2 (S S' : Story k) (lam : Event → ℝ) (A u : ℝ) : ℝ := Sum A u fun e =>
  S'.root e * (∑ i : Fin 3, ∑ j : Fin 3, S'.q e i j * D i.succ S'.N e * D j.succ (dh S S' lam) e) - S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ (dg S S' lam) e
noncomputable def C3 (w : Law) (S S' : Story k) (lam : Event → ℝ) (A u : ℝ) : ℝ := Sum A u fun e =>
  S'.root e * S'.N e * dh S S' lam e * (S'.kk e - w.Lam) - S.root e * S.N e * dg S S' lam e * (S.kk e - w.Lam)
noncomputable def C4 (K : Fin k → Kind) (S S' : Story k) (lam : Event → ℝ) (A u : ℝ) : ℝ := ∑ j, Sum A u fun e => (K j).M (place e) *
  ((2 * S'.gam j e - 1 / S'.gam j e) * (S'.N (spot (S'.F.v j) e) * dh S S' lam (spot (S'.F.v j) e)) - (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * dg S S' lam (spot (S.F.v j) e)))
/-- the push's potential against the even number nu, from the clock's rate and from the flux's own equation together -/
noncomputable def C5 (S S' : Story k) (lam : Event → ℝ) (A u : ℝ) : ℝ := Sum A u fun e =>
  -24 * (S'.root e * S'.F.nu e * S'.Y e * dh S S' lam e - S.root e * S.F.nu e * S.Y e * dg S S' lam e) + 16 * ((S'.root e * S'.F.nu e - S.root e * S.F.nu e) * dY S S' e)
noncomputable def Q2 (K : Fin k → Kind) (S S' : Story k) (A u : ℝ) : ℝ := ∑ j, Sum A u fun e => (K j).m (place e) * (K j).f * (dY S S' (spot (S'.F.v j) e) - dY S S' (spot (S.F.v j) e))
/-- what is lost: shapes that differ by more than lam^2, thresholds that differ -/
noncomputable def Er (w : Law) (S S' : Story k) (lam : Event → ℝ) (A u : ℝ) : ℝ := Sum A u fun e =>
  S.root e * S'.N e * S'.pull w e * (√(sq (S'.h e) (S.F.P e)) - lam e * S.p e) + S'.root e * S.N e * S.pull w e * (√(sq (S.h e) (S'.F.P e)) - S'.p e / lam e)
    + S'.N e * lam e * S.root e * (Wr w.c (w.thr (S'.F.mu e)) (S.p e) - Wr w.c (w.thr (S.F.mu e)) (S.p e)) + S.N e * (S'.root e / lam e) * (Wr w.c (w.thr (S.F.mu e)) (S'.p e) - Wr w.c (w.thr (S'.F.mu e)) (S'.p e))
end LCC13
