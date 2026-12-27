import LCC15_Drift2
import LCC19_Statement
import LCC19_p13Two6
/-! For the wider class of motions: what LCC15_Drift2 proves of a motion, changed in 4 places where the wider class asks for it. The action at one event of a motion whose time-space parts of the metric are changed by s times a covector: a closed form in s. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19.Drift
open LCC15
open LCC15.Drift hiding Ns_D Ns_c1 Ns_pos Ns_sq bit_drift h_xi in_pos mix_cross uu_c1 uu_nn xi_c1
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
lemma uu_nn {e : Event} (he : e 0 ∈ J) (ξ : Fin 3 → Event → ℝ) : 0 ≤ uu S ξ e := sq_nn (M.h.2 e he) (WithLp.toLp 2 fun i => ξ i e)
lemma in_pos {e : Event} (he : e 0 ∈ J) (ξ : Fin 3 → Event → ℝ) (s : ℝ) : 0 < S.N e ^ 2 + s ^ 2 * uu S ξ e := by
  have := pow_pos (M.N.2 e he) 2; have := mul_nonneg (sq_nonneg s) (uu_nn M he ξ); linarith
lemma Ns_pos {e : Event} (he : e 0 ∈ J) (ξ : Fin 3 → Event → ℝ) (s : ℝ) : 0 < Ns S ξ s e := Real.sqrt_pos.2 (in_pos M he ξ s)
lemma Ns_sq {e : Event} (he : e 0 ∈ J) (ξ : Fin 3 → Event → ℝ) (s : ℝ) : Ns S ξ s e ^ 2 = S.N e ^ 2 + s ^ 2 * uu S ξ e := Real.sq_sqrt (in_pos M he ξ s).le
lemma h_xi {e : Event} (he : e 0 ∈ J) (η : Event → Fin 3 → ℝ) (i : Fin 3) : ∑ l, S.h e i l * xi S η l e = η e i := by
  have a := hq M he i 0; have b := hq M he i 1; have c := hq M he i 2
  have r : η e i = η e 0 * (if i = 0 then 1 else 0) + η e 1 * (if i = 1 then 1 else 0) + η e 2 * (if i = 2 then 1 else 0) := by fin_cases i <;> simp
  rw [r, ← a, ← b, ← c]; unfold xi; simp only [Fin.sum_univ_three]; ring
/-- the changed metric, told by clock's rate, drift and shape -/
lemma mix_cross {e : Event} (he : e 0 ∈ J) (η : Event → Fin 3 → ℝ) (s : ℝ) : S.F.g e + s • cross (η e) = mix (Ns S (xi S η) s e) (Vs (xi S η) s e) (S.h e) := by
  have x := h_xi M he η
  rw [M.told]
  refine tab_ext ?_ (fun j => ?_) (fun i => ?_) fun i j => ?_ <;> simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul, mix00, mix0s, mixs0, mixss, cross00, cross0s, crosss0, crossss, Vs]
  · rw [Ns_sq M he]; unfold uu; simp only [Fin.sum_univ_three]; simp; ring
  · rw [← x j]; simp only [Fin.sum_univ_three, M.symm he j]; simp; ring
  · rw [← x i]; simp only [Fin.sum_univ_three]; simp; ring
  · simp
end one
/-! ### the closed form -/
section one
variable (M : Motion w K J A S)
include M
lemma bit_drift {e : Event} (he : e 0 ∈ J) (η : Event → Fin 3 → ℝ) (s : ℝ) (j : Fin k) :
    bit ((K j).M (place e)) ((K j).m (place e)) (K j).f (S.F.g (spot (S.F.v j) e) + s • cross (η (spot (S.F.v j) e))) (S.F.y (spot (S.F.v j) e)) (S.F.kap (spot (S.F.v j) e)) (pace (S.F.v j) e)
      = Gm1 (s, dam K S (xi S η) j e) := by
  have he' : (spot (S.F.v j) e) 0 ∈ J := he
  have n := Ns_pos M he' (xi S η) s
  have q := Ns_sq M he' (xi S η) s
  rw [mix_cross M he']
  unfold bit
  rw [mix_lapse n _ (qi_inv (M.det he'))]
  have a : -LCC2.pair (mix (Ns S (xi S η) s (spot (S.F.v j) e)) (Vs (xi S η) s (spot (S.F.v j) e)) (S.h (spot (S.F.v j) e))) (pace (S.F.v j) e) (pace (S.F.v j) e)
      = S.N (spot (S.F.v j) e) ^ 2 - sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e) - 2 * s * ∑ i, ∑ l, S.h (spot (S.F.v j) e) i l * dash (S.F.v j) e l * xi S η i (spot (S.F.v j) e) := by
    simp only [LCC2.pair, pace, Fin.sum_univ_succ (n := 3), Fin.cons_zero, Fin.cons_succ, mix00, mix0s, mixs0, mixss]
    rw [q]
    have s1 := M.symm he' 1 0; have s2 := M.symm he' 2 0; have s3 := M.symm he' 2 1
    simp only [LCC13.sq, uu, dash, Vs, Fin.sum_univ_three, s1, s2, s3]; ring
  rw [a]; show _ = (K j).M (place e) * √_ + _ * Ns S (xi S η) s (spot (S.F.v j) e)
  rfl
lemma xi_c1 {η : Event → Fin 3 → ℝ} (hη : ∀ e, ContDiffAt ℝ 1 η e) {e : Event} (he : e 0 ∈ J) (i : Fin 3) : ContDiffAt ℝ 1 (xi S η i) e := by
  unfold xi; exact ContDiffAt.sum fun j _ => ((q_c2 M he i j).of_le (by norm_num)).mul (contDiffAt_pi.1 (hη e) j)
lemma uu_c1 {ξ : Fin 3 → Event → ℝ} {e : Event} (he : e 0 ∈ J) (hξ : ∀ i, ContDiffAt ℝ 1 (ξ i) e) : ContDiffAt ℝ 1 (uu S ξ) e := by
  unfold uu; exact ContDiffAt.sum fun i _ => ContDiffAt.sum fun j _ => (((M.h2 he i j).of_le (by norm_num)).mul (hξ i)).mul (hξ j)
lemma Ns_c1 {ξ : Fin 3 → Event → ℝ} {e : Event} (he : e 0 ∈ J) (hξ : ∀ i, ContDiffAt ℝ 1 (ξ i) e) (s : ℝ) : ContDiffAt ℝ 1 (Ns S ξ s) e := by
  unfold Ns; exact (((M.n1 he).pow 2).add (contDiffAt_const.mul (uu_c1 M he hξ))).sqrt (in_pos M he ξ s).ne'
lemma Ns_D {ξ : Fin 3 → Event → ℝ} {e : Event} (he : e 0 ∈ J) (hξ : ∀ i, ContDiffAt ℝ 1 (ξ i) e) (s : ℝ) (c : Fin 4) : D c (Ns S ξ s) e = (Ns S ξ s e)⁻¹ * (S.N e * D c S.N e + s ^ 2 * du S ξ e c) := by
  have dN := (M.n1 he).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0)
  have du' := (uu_c1 M he hξ).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0)
  have a := (hmul (hof (c := c) dN) (hof dN)).add ((hof (c := c) du').cmul (s ^ 2))
  have e1 : (fun z => S.N z * S.N z + s ^ 2 * uu S ξ z) = fun z => S.N z ^ 2 + s ^ 2 * uu S ξ z := funext fun z => by ring
  rw [e1] at a
  have b := (a.d.hasFDerivAt).sqrt (in_pos M he ξ s).ne'
  have b' := congrArg (fun L => L (Pi.single c 1)) b.fderiv
  refine b'.trans ?_
  have v := a.v; unfold LCC2.D at v
  simp only [smul_apply, smul_eq_mul]
  rw [v]
  have n := (Ns_pos M he ξ s).ne'
  show 1 / (2 * Ns S ξ s e) * _ = _
  unfold du LCC2.D; field_simp; ring
end one
end LCC19.Drift
