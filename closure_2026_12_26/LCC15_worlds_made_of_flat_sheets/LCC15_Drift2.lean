import LCC15_Drift1
/-! The action at one event of a motion whose time-space parts of the metric are changed by s times a covector: a closed form in s. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC15.Drift
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near)
open LCC9 (spread Glued)
open LCC10 hiding Same Bump

/-- a change of the time-space parts alone -/
noncomputable def cross (η : Fin 3 → ℝ) : Tab := Matrix.of (Fin.cons (Fin.cons 0 η) fun i => Fin.cons (η i) fun _ => 0)
section
variable (η : Fin 3 → ℝ) (i j : Fin 3)
@[simp] lemma cross00 : cross η 0 0 = 0 := rfl
@[simp] lemma cross0s : cross η 0 j.succ = η j := rfl
@[simp] lemma crosss0 : cross η i.succ 0 = η i := rfl
@[simp] lemma crossss : cross η i.succ j.succ = 0 := rfl
end

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k}

/-- the shift that belongs to the covector, its length squared -/
noncomputable def xi (S : Story k) (η : Event → Fin 3 → ℝ) (i : Fin 3) (e : Event) : ℝ := ∑ j, S.q e i j * η e j
noncomputable def uu (S : Story k) (ξ : Fin 3 → Event → ℝ) (e : Event) : ℝ := ∑ i, ∑ j, S.h e i j * ξ i e * ξ j e
/-- the clock's rate and the drift of the changed metric -/
noncomputable def Ns (S : Story k) (ξ : Fin 3 → Event → ℝ) (s : ℝ) (e : Event) : ℝ := √(S.N e ^ 2 + s ^ 2 * uu S ξ e)
noncomputable def Vs (ξ : Fin 3 → Event → ℝ) (s : ℝ) (e : Event) : Space := WithLp.toLp 2 fun i => s * ξ i e
/-- the change of the shape that the shift makes -/
noncomputable def lie (S : Story k) (ξ : Fin 3 → Event → ℝ) (e : Event) (i j : Fin 3) : ℝ := ∑ l, (ξ l e * sD S.h e l.succ i j + S.h e l j * D i.succ (ξ l) e + S.h e i l * D j.succ (ξ l) e)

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
abbrev Dat := ℝ × ℝ × ℝ × ℝ × ℝ × ℝ × ℝ × ℝ × ℝ × ℝ
noncomputable def Gs : ℝ × Dat → ℝ := fun (s, N, u, c0, c1, c2, d1, d2, d3, d4, a) =>
  (√(N ^ 2 + s ^ 2 * u))⁻¹ * (c0 + c1 * s + c2 * s ^ 2) + (√(N ^ 2 + s ^ 2 * u))⁻¹ ^ 3 * (d1 * s + d2 * s ^ 2 + d3 * s ^ 3 + d4 * s ^ 4) + √(N ^ 2 + s ^ 2 * u) * a
abbrev Dam := ℝ × ℝ × ℝ × ℝ × ℝ × ℝ
noncomputable def Gm1 : ℝ × Dam → ℝ := fun (s, M, c, N, u, o, b) => M * √(o - 2 * s * b) + c * √(N ^ 2 + s ^ 2 * u)

noncomputable def kap0 (w : Law) : ℝ := (16 * Real.pi * w.c.G)⁻¹
/-- what the closed form reads: first the parts, then the ten numbers -/
noncomputable def u1 (S : Story k) (ξ : Fin 3 → Event → ℝ) (e : Event) : Shape := up (S.q e) fun i j => -(lie S ξ e i j) / 2
noncomputable def gg (S : Story k) (e : Event) (i : Fin 3) : ℝ := ∑ l, ga (S.q e) (sD S.h e) l i l
noncomputable def b1 (w : Law) (S : Story k) (e : Event) (i : Fin 3) : ℝ := Bb S.F S.h e i - S.root e * Fl (S.q e) (sD S.h e) i * kap0 w
noncomputable def dv (ξ : Fin 3 → Event → ℝ) (e : Event) : ℝ := ∑ i : Fin 3, D i.succ (ξ i) e
noncomputable def du (S : Story k) (ξ : Fin 3 → Event → ℝ) (e : Event) (c : Fin 4) : ℝ := D c (uu S ξ) e / 2
noncomputable def dat (w : Law) (S : Story k) (ξ : Fin 3 → Event → ℝ) (e : Event) : Dat :=
  (S.N e, uu S ξ e,
    kap0 w * (S.root e * (S.EE e - S.θ e ^ 2) + 4 * S.θ e * spread S.l e - 6 * (spread S.l e ^ 2 / S.root e)) + S.N e * ∑ i : Fin 3, D i.succ S.N e * b1 w S e i,
    kap0 w * (S.root e * (∑ i, ∑ j, (S.U e i j * u1 S ξ e j i + u1 S ξ e i j * S.U e j i) - 2 * S.θ e * ∑ i, u1 S ξ e i i) + 4 * (∑ i, u1 S ξ e i i) * spread S.l e
      - S.root e * S.θ e * dv ξ e + S.root e * ∑ i, gg S e i * D 0 (ξ i) e),
    kap0 w * (S.root e * (∑ i, ∑ j, u1 S ξ e i j * u1 S ξ e j i - (∑ i, u1 S ξ e i i) ^ 2) - S.root e * (∑ i : Fin 3, ∑ j : Fin 3, D j.succ (ξ i) e * D i.succ (ξ j) e) - S.root e * (∑ i, u1 S ξ e i i) * dv ξ e
      - S.root e * ∑ i, gg S e i * ∑ l : Fin 3, ξ l e * D l.succ (ξ i) e) + ∑ i : Fin 3, du S ξ e i.succ * b1 w S e i,
    kap0 w * S.root e * S.N e * (D 0 S.N e * dv ξ e - ∑ i : Fin 3, D i.succ S.N e * D 0 (ξ i) e),
    kap0 w * S.root e * S.N e * (∑ i : Fin 3, D i.succ S.N e * (∑ l : Fin 3, ξ l e * D l.succ (ξ i) e) - (∑ i : Fin 3, ξ i e * D i.succ S.N e) * dv ξ e),
    kap0 w * S.root e * (du S ξ e 0 * dv ξ e - ∑ i : Fin 3, du S ξ e i.succ * D 0 (ξ i) e),
    kap0 w * S.root e * (∑ i : Fin 3, du S ξ e i.succ * (∑ l : Fin 3, ξ l e * D l.succ (ξ i) e) - (∑ i : Fin 3, ξ i e * du S ξ e i.succ) * dv ξ e),
    Aa w S.F S.h e + S.root e * L3 (S.q e) (sD S.h e) * kap0 w)
/-- what a bit of matter reads -/
noncomputable def dam (K : Fin k → Kind) (S : Story k) (ξ : Fin 3 → Event → ℝ) (j : Fin k) (e : Event) : Dam :=
  ((K j).M (place e), (K j).m (place e) * ((K j).f * S.F.y (spot (S.F.v j) e) + S.F.kap (spot (S.F.v j) e)), S.N (spot (S.F.v j) e), uu S ξ (spot (S.F.v j) e),
    S.N (spot (S.F.v j) e) ^ 2 - sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e), ∑ i, ∑ l, S.h (spot (S.F.v j) e) i l * dash (S.F.v j) e l * ξ i (spot (S.F.v j) e))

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
  unfold Ns; exact ((((M.n2 he).of_le (by norm_num)).pow 2).add (contDiffAt_const.mul (uu_c1 M he hξ))).sqrt (in_pos M he ξ s).ne'
lemma Ns_D {ξ : Fin 3 → Event → ℝ} {e : Event} (he : e 0 ∈ J) (hξ : ∀ i, ContDiffAt ℝ 1 (ξ i) e) (s : ℝ) (c : Fin 4) : D c (Ns S ξ s) e = (Ns S ξ s e)⁻¹ * (S.N e * D c S.N e + s ^ 2 * du S ξ e c) := by
  have dN := (M.n2 he).differentiableAt (by simp : (2 : WithTop ℕ∞) ≠ 0)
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
end LCC15.Drift
