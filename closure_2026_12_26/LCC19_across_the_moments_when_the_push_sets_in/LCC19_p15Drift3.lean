import LCC15_Drift3
import LCC19_Statement
import LCC19_p15Drift2
/-! For the wider class of motions: what LCC15_Drift3 proves of a motion, changed in 2 places where the wider class asks for it. The closed form is the action; how it starts to change with s. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19.Drift
open LCC15
open LCC15.Drift hiding Ns_D Ns_c1 Ns_pos Ns_sq bit_drift dens_cross h_xi in_pos mix_cross uu_c1 uu_nn xi_c1
open LCC3
open LCC1 hiding start
open LCC2 hiding u1
open LCC13 hiding cross
open LCC4 (HasD D_near)
open LCC9 (spread Glued)
open LCC10 hiding Same Bump cross lin start xi
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k}
section one
variable (M : Motion w K J A S)
include M
/-- THE ACTION AT ONE EVENT, the time-space parts of the metric changed by s times a covector -/
theorem dens_cross (oJ : IsOpen J) {η : Event → Fin 3 → ℝ} (hη : ∀ e, ContDiffAt ℝ 1 η e) {e : Event} (he : e 0 ∈ J) (s : ℝ) :
    LCC11.dens w K { S.F with g := fun z => S.F.g z + s • cross (η z) } S.l e = Gs (s, dat w S (xi S η) e) - ∑ j, Gm1 (s, dam K S (xi S η) j e) := by
  set ξ := xi S η with hξ
  have nJ : ∀ᶠ z : Event in 𝓝 e, z 0 ∈ J := (oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds he
  have x1 : ∀ i, ContDiffAt ℝ 1 (ξ i) e := fun i => xi_c1 M hη he i
  have d := dens_drift w K (F := { S.F with g := fun z => S.F.g z + s • cross (η z) }) (N := Ns S ξ s) (V := Vs ξ s) (h := S.h) S.l (e := e)
    (nJ.mono fun z hz => ⟨mix_cross M hz η s, Ns_pos M hz ξ s, M.det hz, M.symm hz⟩) (Ns_c1 M he x1 s) (fun i => contDiffAt_const.mul (x1 i)) fun i j => (M.h2 he i j).of_le (by norm_num)
  rw [d]
  simp only [bit_drift M he η s]
  congr 1
  have vd : ∀ c i, vD (Vs ξ s) e c i = s * D c (ξ i) e := fun c i => ((hof (c := c) ((x1 i).differentiableAt (by simp))).cmul s).v
  have vs : ∀ i, Vs ξ s e i = s * ξ i e := fun i => rfl
  have q : qi (S.h e) = S.q e := rfl
  have r : √(Matrix.of (S.h e)).det = S.root e := rfl
  have aa : Aa w { S.F with g := fun z => S.F.g z + s • cross (η z) } S.h e = Aa w S.F S.h e := rfl
  have bb : Bb { S.F with g := fun z => S.F.g z + s • cross (η z) } S.h e = Bb S.F S.h e := rfl
  have ue : ∀ i j, up (S.q e) (Ee (Vs ξ s) S.h e) i j = S.U e i j + s * u1 S ξ e i j := fun i j => by
    simp only [up, Ee, Eb, vd, vs, u1, lie, Story.U, Fin.sum_univ_three]; ring
  have E : ∑ i, ∑ j, up (S.q e) (Ee (Vs ξ s) S.h e) i j * up (S.q e) (Ee (Vs ξ s) S.h e) j i
      = S.EE e + s * (∑ i, ∑ j, (S.U e i j * u1 S ξ e j i + u1 S ξ e i j * S.U e j i)) + s ^ 2 * ∑ i, ∑ j, u1 S ξ e i j * u1 S ξ e j i := by
    simp only [ue, Story.EE, Fin.sum_univ_three]; ring
  have T : ∑ i, up (S.q e) (Ee (Vs ξ s) S.h e) i i = S.θ e + s * ∑ i, u1 S ξ e i i := by
    simp only [ue, Story.θ, Fin.sum_univ_three]; ring
  have V1 : ∑ i : Fin 3, vD (Vs ξ s) e i.succ i = s * dv ξ e := by simp only [vd, dv, Fin.sum_univ_three]; ring
  have V2 : ∑ i : Fin 3, ∑ j : Fin 3, vD (Vs ξ s) e j.succ i * vD (Vs ξ s) e i.succ j = s ^ 2 * ∑ i : Fin 3, ∑ j : Fin 3, D j.succ (ξ i) e * D i.succ (ξ j) e := by
    simp only [vd, Fin.sum_univ_three]; ring
  have V3 : ∀ i, vD (Vs ξ s) e 0 i - ∑ l : Fin 3, Vs ξ s e l * vD (Vs ξ s) e l.succ i = s * D 0 (ξ i) e - s ^ 2 * ∑ l : Fin 3, ξ l e * D l.succ (ξ i) e := fun i => by
    simp only [vd, vs, Fin.sum_univ_three]; ring
  have c := close_up (κ := kap0 w) (m := (Ns S ξ s e)⁻¹) (N := Ns S ξ s e) (nT := S.N e) (sg := S.root e) (ς := spread S.l e) (ς2 := spread S.l e ^ 2 / S.root e) (l3 := L3 (S.q e) (sD S.h e)) (a := Aa w S.F S.h e)
    (θ := S.θ e) (E0 := S.EE e) (E1 := ∑ i, ∑ j, (S.U e i j * u1 S ξ e j i + u1 S ξ e i j * S.U e j i)) (E2 := ∑ i, ∑ j, u1 S ξ e i j * u1 S ξ e j i) (T1 := ∑ i, u1 S ξ e i i) (σ := dv ξ e)
    (vv := ∑ i : Fin 3, ∑ j : Fin 3, D j.succ (ξ i) e * D i.succ (ξ j) e) (s := s) (n0 := D 0 S.N e) (fun i => D i.succ S.N e) (fun i => D 0 (ξ i) e) (fun i => ∑ l : Fin 3, ξ l e * D l.succ (ξ i) e) (fun i => ξ i e)
    (b1 w S e) (Bb S.F S.h e) (Fl (S.q e) (sD S.h e)) (gg S e) (fun i => du S ξ e i.succ) (du S ξ e 0) (fun i => rfl)
  rw [q, r, aa, bb, E, T, V1, V2]
  simp only [V3, Ns_D M he x1, div_eq_mul_inv _ (16 * Real.pi * w.c.G)]
  simp only [vs]
  exact c
end one
/-! ### the first change -/
end LCC19.Drift
