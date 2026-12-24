import LCC6_Ring
/-! The equations of N1 as plain algebra in the smooth functions of the slab: for ripples without push (y = kap = 0). -/
open Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

section
variable {T : Opens ℝ}
lemma d_time (c : Fin 4) {u F : S T} (hu : d c u = 0) : d c (u * F) = u * d c F := by rw [d_mul, hu, zero_mul, zero_add]
/-- the sum of slopes twice in space, as a linear map -/
noncomputable def lp' : S T →ₗ[ℝ] S T := ∑ i : Fin 3, (d i.succ).comp (d i.succ)
lemma lp_eq (F : S T) : lp F = lp' F := by simp [lp, lp']
lemma d_lp (c : Fin 4) (F : S T) : d c (lp' F) = lp' (d c F) := by
  rw [← lp_eq, ← lp_eq]; unfold lp; rw [map_sum]
  exact Finset.sum_congr rfl fun i _ => by rw [d_comm c i.succ, d_comm c i.succ]
/-- the divergence -/
noncomputable def dv (X : Fin 3 → S T) : S T := ∑ i : Fin 3, d i.succ (X i)
lemma d_dv (c : Fin 4) (X : Fin 3 → S T) : d c (dv X) = dv fun i => d c (X i) := by
  unfold dv; rw [map_sum]; exact Finset.sum_congr rfl fun i _ => d_comm _ _ _
lemma lp_dv (X : Fin 3 → S T) : lp' (dv X) = dv fun i => lp' (X i) := by
  unfold dv; rw [map_sum]; exact Finset.sum_congr rfl fun i _ => (d_lp _ _).symm
end

/-- the universe: a, 1/a and H as functions of the slab, the streams' weights and charges -/
structure Sky (k : ℕ) (T : Opens ℝ) where
  (A I H : S T)
  (lam : ℝ)
  (g c c' : Fin k → ℝ)
/-- its equations: g is 4 pi G times the rest masses -/
structure Sky.Ok {k : ℕ} {T : Opens ℝ} (u : Sky k T) : Prop where
  sA : ∀ i : Fin 3, d i.succ u.A = 0
  sI : ∀ i : Fin 3, d i.succ u.I = 0
  sH : ∀ i : Fin 3, d i.succ u.H = 0
  AI : u.A * u.I = 1
  dA : d 0 u.A = u.H * u.A
  dI : d 0 u.I = -(u.H * u.I)
  dH : (1 + 3 * u.lam / 2) • d 0 u.H = -((∑ j, u.g j) • u.I ^ 3)

/-- the ripple's fields as members of the slab -/
@[ext] structure Rip (k : ℕ) (T : Opens ℝ) where
  tk : S T
  dr : Fin 3 → S T
  sw : S T
  sk : Fin 3 → Fin 3 → S T
  v : Fin k → Fin 3 → S T
  (n m : S T)
  (P Q Z X : Fin 3 → S T)

namespace Rip
variable {k : ℕ} {T : Opens ℝ} (u : Sky k T) (r : Rip k T)
noncomputable def cb (i : Fin 3) : S T := dv fun l => r.sk l i
noncomputable def hl (i : Fin 3) : S T := d 0 (r.dr i) + u.H * r.dr i
noncomputable def fl (j : Fin k) (i : Fin 3) : S T := r.dr i + u.A ^ 2 * d 0 (r.v j i)
noncomputable def sp : S T := (2 + 3 * u.lam) • (d 0 r.sw - u.H * r.tk) - u.lam • (u.I ^ 2 * dv r.dr)
noncomputable def ch (F : S T) : S T := d 0 (d 0 F) + (3 : ℝ) • (u.H * d 0 F) - u.I ^ 2 * lp' F
noncomputable def bk : S T := d 0 (r.sp u) + (3 : ℝ) • (u.H * r.sp u) + (2 * ∑ j, u.g j) • (u.I ^ 3 * r.tk)
/-- what the space parts ask, left side -/
noncomputable def spc (i j : Fin 3) : S T :=
  d i.succ (d j.succ (r.tk + r.sw)) + (1 / 2 : ℝ) • (d i.succ (r.hl u j) + d j.succ (r.hl u i)) - (1 / 2 : ℝ) • (u.A ^ 2 * ch u (r.sk i j)) - (1 / 2 : ℝ) • (d i.succ (r.cb j) + d j.succ (r.cb i))
    + if i = j then u.A ^ 2 * r.bk u - lp' (r.tk + r.sw) - dv (r.hl u) + (1 / 2 : ℝ) • dv r.cb else 0

/-- the equations -/
structure Eqs : Prop where
  clock : (1 + 3 * u.lam / 2) • (u.H * ((3 : ℝ) • (d 0 r.sw - u.H * r.tk) - u.I ^ 2 * dv r.dr)) - u.I ^ 2 * lp' r.sw + (1 / 4 : ℝ) • (u.I ^ 2 * dv r.cb) + ∑ j, u.g j • (u.I ^ 3 * (dv (r.v j) + (3 : ℝ) • r.sw)) = 0
  shift : ∀ i : Fin 3, d i.succ (r.sp u) + (1 / 2 : ℝ) • (u.I ^ 2 * (lp' (r.dr i) - d i.succ (dv r.dr))) - (1 / 2 : ℝ) • d 0 (r.cb i) = ∑ j, (2 * u.g j) • (u.I ^ 3 * r.fl u j i)
  space : ∀ i j : Fin 3, r.spc u i j = 0
  bits : ∀ (j : Fin k) (i : Fin 3), d 0 (r.fl u j i) = -d i.succ r.tk
  even : ∀ i : Fin 3, d i.succ r.n = 0 ∧ d i.succ r.m = 0
  holds : dv r.Z = 0 ∧ dv r.X = 0
  flux : dv r.P = r.n + (3 * ∑ j, u.c j) • (u.I ^ 3 * r.sw) + ∑ j, u.c j • (u.I ^ 3 * dv (r.v j))
  charge : dv r.Q = r.m + (3 * ∑ j, u.c' j) • (u.I ^ 3 * r.sw) + ∑ j, u.c' j • (u.I ^ 3 * dv (r.v j))
end Rip

end LCC6
