import LCC15_Drift2
/-! The closed form is the action; how it starts to change with s. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC15.Drift
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near)
open LCC9 (spread Glued)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k}

/-- the ten numbers put together: names for the slopes and sums -/
lemma close_up {κ m N nT sg ς ς2 l3 a θ E0 E1 E2 T1 σ vv s : ℝ} (n v0 w1 ξ b B f γ u' : Fin 3 → ℝ) (u0 : ℝ) (hb : ∀ i, b i = B i - sg * f i * κ) :
    m * sg * ((E0 + s * E1 + s ^ 2 * E2) - (θ + s * T1) ^ 2) * κ
      + sg * (N * l3 - ∑ i, m * (nT * n i + s ^ 2 * u' i) * f i) * κ
      + m * sg * (-(s ^ 2 * vv) - (θ + s * T1) * (s * σ) + m * (m * (nT * n0 + s ^ 2 * u0) - ∑ i, s * ξ i * (m * (nT * n i + s ^ 2 * u' i))) * (s * σ)
        + ∑ i, (γ i - m * (m * (nT * n i + s ^ 2 * u' i))) * (s * v0 i - s ^ 2 * w1 i)) * κ
      + m * (4 * (θ + s * T1) * ς - 6 * ς2) * κ + N * a + ∑ i, m * (nT * n i + s ^ 2 * u' i) * B i
    = m * ((κ * (sg * (E0 - θ ^ 2) + 4 * θ * ς - 6 * ς2) + nT * ∑ i, n i * b i)
        + (κ * (sg * (E1 - 2 * θ * T1) + 4 * T1 * ς - sg * θ * σ + sg * ∑ i, γ i * v0 i)) * s
        + (κ * (sg * (E2 - T1 ^ 2) - sg * vv - sg * T1 * σ - sg * ∑ i, γ i * w1 i) + ∑ i, u' i * b i) * s ^ 2)
      + m ^ 3 * (κ * sg * nT * (n0 * σ - ∑ i, n i * v0 i) * s + κ * sg * nT * (∑ i, n i * w1 i - (∑ i, ξ i * n i) * σ) * s ^ 2
        + κ * sg * (u0 * σ - ∑ i, u' i * v0 i) * s ^ 3 + κ * sg * (∑ i, u' i * w1 i - (∑ i, ξ i * u' i) * σ) * s ^ 4)
      + N * (a + sg * l3 * κ) := by
  simp only [hb, Fin.sum_univ_three]; ring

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
lemma root_line {N : ℝ} (hN : 0 < N) (u : ℝ) : HasDerivAt (fun s : ℝ => √(N ^ 2 + s ^ 2 * u)) 0 0 := by
  have a : HasDerivAt (fun s : ℝ => N ^ 2 + s ^ 2 * u) 0 0 := by simpa using (((hasDerivAt_id (0 : ℝ)).pow 2).mul_const u).const_add (N ^ 2)
  simpa using a.sqrt (by simpa using (pow_pos hN 2).ne')
lemma Gs_line {N : ℝ} (hN : 0 < N) (u c0 c1 c2 d1 d2 d3 d4 a : ℝ) : HasDerivAt (fun s : ℝ => Gs (s, N, u, c0, c1, c2, d1, d2, d3, d4, a)) (N⁻¹ * c1 + N⁻¹ ^ 3 * d1) 0 := by
  have r := root_line hN u
  have r0 : √(N ^ 2 + (0 : ℝ) ^ 2 * u) = N := by simp [Real.sqrt_sq hN.le]
  have m := r.inv (by rw [r0]; exact hN.ne')
  have i := hasDerivAt_id (0 : ℝ)
  have p : HasDerivAt (fun s : ℝ => c0 + c1 * s + c2 * s ^ 2) c1 0 := by simpa using ((i.const_mul c1).const_add c0).fun_add ((i.fun_pow 2).const_mul c2)
  have q : HasDerivAt (fun s : ℝ => d1 * s + d2 * s ^ 2 + d3 * s ^ 3 + d4 * s ^ 4) d1 0 := by
    simpa using (((i.const_mul d1).fun_add ((i.fun_pow 2).const_mul d2)).fun_add ((i.fun_pow 3).const_mul d3)).fun_add ((i.fun_pow 4).const_mul d4)
  have := ((m.mul p).add ((m.pow 3).mul q)).add (r.mul_const a)
  refine this.congr_deriv ?_
  simp [r0, Real.sqrt_sq hN.le]
lemma Gm_line {N o : ℝ} (hN : 0 < N) (ho : 0 < o) (m c u b : ℝ) : HasDerivAt (fun s : ℝ => Gm1 (s, m, c, N, u, o, b)) (-(m * (b / √o))) 0 := by
  have i := hasDerivAt_id (0 : ℝ)
  have p : HasDerivAt (fun s : ℝ => o - 2 * s * b) (-(2 * b)) 0 := by simpa using ((i.const_mul 2).mul_const b).const_sub o
  have q := p.sqrt (by simpa using ho.ne')
  refine ((q.const_mul m).add ((root_line hN u).const_mul c)).congr_deriv ?_
  have := (Real.sqrt_pos.2 ho).ne'
  simp; field_simp
lemma Gs_cd {x : Dat} (h : 0 < x.1) : ContDiffAt ℝ 1 Gs (0, x) := by
  have p : (x.1 ^ 2 + (0 : ℝ) ^ 2 * x.2.1) ≠ 0 := by have := pow_pos h 2; simp; exact h.ne'
  have r : ContDiffAt ℝ 1 (fun z : ℝ × Dat => √(z.2.1 ^ 2 + z.1 ^ 2 * z.2.2.1)) (0, x) := ContDiffAt.sqrt (by fun_prop) p
  have m := r.inv (Real.sqrt_ne_zero'.2 (lt_of_le_of_ne (by simpa using sq_nonneg x.1) p.symm))
  unfold Gs
  exact ((m.mul (by fun_prop)).add ((m.pow 3).mul (by fun_prop))).add (r.mul (by fun_prop))
lemma Gm_cd {x : Dam} (h : 0 < x.2.2.1) (ho : 0 < x.2.2.2.2.1) : ContDiffAt ℝ 1 Gm1 (0, x) := by
  have p : (x.2.2.1 ^ 2 + (0 : ℝ) ^ 2 * x.2.2.2.1) ≠ 0 := by simp; exact h.ne'
  have r : ContDiffAt ℝ 1 (fun z : ℝ × Dam => √(z.2.2.2.1 ^ 2 + z.1 ^ 2 * z.2.2.2.2.1)) (0, x) := ContDiffAt.sqrt (by fun_prop) p
  have q : ContDiffAt ℝ 1 (fun z : ℝ × Dam => √(z.2.2.2.2.2.1 - 2 * z.1 * z.2.2.2.2.2.2)) (0, x) := ContDiffAt.sqrt (by fun_prop) (by simpa using ho.ne')
  unfold Gm1
  exact (ContDiffAt.mul (by fun_prop) q).add (ContDiffAt.mul (by fun_prop) r)
end LCC15.Drift
