import LCC25_Stress

/-! LCC25, part 2: what is left of the stress once the host's share is taken off, and how small it is. -/
namespace LCC25
open Finset Topology

/-- the energy with its value and its slope at `P0` taken off; `w` is the flux beside `P0` -/
noncomputable def shifted (Ψ : V → ℝ) (P0 w : V) : ℝ := Ψ (P0 + w) - Ψ P0 - fderiv ℝ Ψ P0 w

/-- what is left of the stress: the stress of the shifted energy at the flux beside `P0` -/
noncomputable def rest (Ψ : V → ℝ) (P0 v : V) (i j : Fin 3) : ℝ := stress (shifted Ψ P0) (v - P0) i j

/-- the push of the shifted energy is the push less the host's push -/
theorem D_shifted {Ψ : V → ℝ} {P0 w : V} (h : DifferentiableAt ℝ Ψ (P0 + w)) (i : Fin 3) :
    D i (shifted Ψ P0) w = D i Ψ (P0 + w) - D i Ψ P0 := by
  have h1 : HasFDerivAt (fun z => Ψ (P0 + z)) (fderiv ℝ Ψ (P0 + w)) w := by
    have := HasFDerivAt.comp (g := Ψ) w h.hasFDerivAt ((hasFDerivAt_id w).const_add P0)
    exact this
  have h2 : HasFDerivAt (shifted Ψ P0) (fderiv ℝ Ψ (P0 + w) - fderiv ℝ Ψ P0) w :=
    (h1.sub_const (Ψ P0)).fun_sub (fderiv ℝ Ψ P0).hasFDerivAt
  unfold D
  rw [h2.fderiv]; rfl

/-- **The split of the stress.** From `T(v)` are taken: its value at `P0`; the host's push times the
flux beside `P0`; the part linear in the push beside `h0`. What is left is `rest`. -/
theorem stress_split {Ψ : V → ℝ} {P0 v : V} (h : DifferentiableAt ℝ Ψ v) (i j : Fin 3) :
    stress Ψ v i j = stress Ψ P0 i j + D i Ψ P0 * (v j - P0 j)
      + ((D i Ψ v - D i Ψ P0) * P0 j - if i = j then ∑ k, P0 k * (D k Ψ v - D k Ψ P0) else 0)
      + rest Ψ P0 v i j := by
  have hv : P0 + (v - P0) = v := add_sub_cancel P0 v
  have hs (k : Fin 3) : D k (shifted Ψ P0) (v - P0) = D k Ψ v - D k Ψ P0 := by
    rw [D_shifted (by rwa [hv]), hv]
  have hl : fderiv ℝ Ψ P0 (v - P0) = ∑ k, (v k - P0 k) * D k Ψ P0 := by
    rw [apply_eq_sum]; rfl
  unfold rest stress
  simp only [hs, shifted, hv, hl, Pi.sub_apply]
  split_ifs with hij
  · simp only [Fin.sum_univ_three]; ring
  · ring

/-- The third part has no divergence, because the push is a pure slope. -/
theorem linear_part_no_divergence {H : V → V} {x : V} (P0 : V) (hH : DifferentiableAt ℝ H x)
    (slope : ∀ i j, D j (fun z => H z i) x = D i (fun z => H z j) x) (i : Fin 3) :
    ∑ j, D j (fun z => H z i * P0 j - if i = j then ∑ k, P0 k * H z k else 0) x = 0 := by
  have h (j : Fin 3) : D j (fun z => H z i * P0 j - if i = j then ∑ k, P0 k * H z k else 0) x
      = P0 j * D j (fun z => H z i) x - if i = j then ∑ k, P0 k * D j (fun z => H z k) x else 0 := by
    have h1 : HasFDerivAt (fun z => H z i * P0 j) (P0 j • fderiv ℝ (fun z => H z i) x) x :=
      ((differentiableAt_pi.1 hH i).hasFDerivAt).mul_const (P0 j)
    have h2 : HasFDerivAt (fun z => ∑ k, P0 k * H z k) (∑ k, P0 k • fderiv ℝ (fun z => H z k) x) x :=
      HasFDerivAt.fun_sum fun k _ => ((differentiableAt_pi.1 hH k).hasFDerivAt).const_mul (P0 k)
    unfold D
    split_ifs
    · rw [(h1.fun_sub h2).fderiv]; simp
    · rw [(h1.fun_sub (hasFDerivAt_const (0 : ℝ) x)).fderiv]; simp
  simp only [h, sum_sub_distrib, sum_ite_eq, mem_univ, ite_true, slope i]
  exact sub_self _

section bounds
variable {W : Type*} [NormedAddCommGroup W] [NormedSpace ℝ W] {Ψ : W → ℝ} {Q0 : W}

/-- one continuous slope: push and energy beside `Q0` are small -/
theorem small_beside (hd : ∀ᶠ v in 𝓝 Q0, DifferentiableAt ℝ Ψ v) (hc : ContinuousAt (fderiv ℝ Ψ) Q0)
    {ε : ℝ} (hε : 0 < ε) : ∃ δ > 0, ∀ v, ‖v - Q0‖ ≤ δ → DifferentiableAt ℝ Ψ v ∧
      ‖fderiv ℝ Ψ v - fderiv ℝ Ψ Q0‖ ≤ ε ∧ |Ψ v - Ψ Q0 - fderiv ℝ Ψ Q0 (v - Q0)| ≤ ε * ‖v - Q0‖ := by
  have h1 : ∀ᶠ v in 𝓝 Q0, ‖fderiv ℝ Ψ v - fderiv ℝ Ψ Q0‖ ≤ ε := by
    filter_upwards [hc.eventually (Metric.closedBall_mem_nhds _ hε)] with v hv
    rwa [← dist_eq_norm]
  have h2 : ∀ᶠ v in 𝓝 Q0, ‖Ψ v - Ψ Q0 - fderiv ℝ Ψ Q0 (v - Q0)‖ ≤ ε * ‖v - Q0‖ :=
    (hd.self_of_nhds.hasFDerivAt.isLittleO).bound hε
  obtain ⟨δ, hδ, h⟩ := Metric.nhds_basis_closedBall.eventually_iff.1 (hd.and (h1.and h2))
  exact ⟨δ, hδ, fun v hv => h (by rwa [Metric.mem_closedBall, dist_eq_norm])⟩

/-- if the push grows at most like the distance from `Q0`, the energy beside `Q0` grows at most like
its square -/
theorem energy_beside {C δ : ℝ} (hC : 0 ≤ C) (hd : ∀ v, ‖v - Q0‖ ≤ δ → DifferentiableAt ℝ Ψ v)
    (hb : ∀ v, ‖v - Q0‖ ≤ δ → ‖fderiv ℝ Ψ v - fderiv ℝ Ψ Q0‖ ≤ C * ‖v - Q0‖) {v : W} (hv : ‖v - Q0‖ ≤ δ) :
    |Ψ v - Ψ Q0 - fderiv ℝ Ψ Q0 (v - Q0)| ≤ C * ‖v - Q0‖ ^ 2 := by
  have key := (convex_closedBall Q0 ‖v - Q0‖).norm_image_sub_le_of_norm_hasFDerivWithin_le' (f := Ψ)
    (f' := fderiv ℝ Ψ) (φ := fderiv ℝ Ψ Q0) (C := C * ‖v - Q0‖) (x := Q0) (y := v)
    (fun u hu => by
      rw [Metric.mem_closedBall, dist_eq_norm] at hu
      exact (hd u (hu.trans hv)).hasFDerivAt.hasFDerivWithinAt)
    (fun u hu => by
      rw [Metric.mem_closedBall, dist_eq_norm] at hu
      exact (hb u (hu.trans hv)).trans (by gcongr))
    (by simp) (by simp [dist_eq_norm])
  rw [Real.norm_eq_abs] at key
  calc _ ≤ C * ‖v - Q0‖ * ‖v - Q0‖ := key
    _ = C * ‖v - Q0‖ ^ 2 := by ring

/-- two continuous slopes: the push beside `Q0` grows at most like the distance, the energy at most
like its square -/
theorem quadratic_beside (h : ContDiffAt ℝ 2 Ψ Q0) : ∃ C δ : ℝ, 0 < C ∧ 0 < δ ∧ ∀ v, ‖v - Q0‖ ≤ δ →
    DifferentiableAt ℝ Ψ v ∧ ‖fderiv ℝ Ψ v - fderiv ℝ Ψ Q0‖ ≤ C * ‖v - Q0‖ ∧
      |Ψ v - Ψ Q0 - fderiv ℝ Ψ Q0 (v - Q0)| ≤ C * ‖v - Q0‖ ^ 2 := by
  have hd : ∀ᶠ v in 𝓝 Q0, DifferentiableAt ℝ Ψ v :=
    (h.eventually (by simp)).mono fun v hv => hv.differentiableAt (by simp)
  have h1 : DifferentiableAt ℝ (fderiv ℝ Ψ) Q0 :=
    (h.fderiv_right (m := 1) (by norm_num)).differentiableAt (by simp)
  obtain ⟨C, hC, hb⟩ := h1.isBigO_sub.exists_pos
  obtain ⟨δ, hδ, hh⟩ := Metric.nhds_basis_closedBall.eventually_iff.1 (hd.and hb.bound)
  have hm (u : W) (hu : ‖u - Q0‖ ≤ δ) := hh (show u ∈ Metric.closedBall Q0 δ by rwa [Metric.mem_closedBall, dist_eq_norm])
  exact ⟨C, δ, hC, hδ, fun v hv => ⟨(hm v hv).1, (hm v hv).2,
    energy_beside hC.le (fun u hu => (hm u hu).1) (fun u hu => (hm u hu).2) hv⟩⟩

end bounds

/-- a slope along an axis is at most the size of the whole slope -/
theorem abs_apply_single_le (A : V →L[ℝ] ℝ) (i : Fin 3) : |A (Pi.single i 1)| ≤ ‖A‖ := by
  have h := A.le_opNorm (Pi.single i 1)
  rwa [Pi.norm_single, norm_one, mul_one, Real.norm_eq_abs] at h

/-- how large a stress can be -/
theorem stress_le {Φ : V → ℝ} {w : V} {A B : ℝ} (hA : ∀ k, |D k Φ w| ≤ A) (hB : |Φ w| ≤ B)
    (i j : Fin 3) : |stress Φ w i j| ≤ 4 * (A * ‖w‖) + B := by
  have hw (k l : Fin 3) : |D k Φ w * w l| ≤ A * ‖w‖ := by
    rw [abs_mul]
    exact mul_le_mul (hA k) (norm_le_pi_norm w l) (abs_nonneg _) ((abs_nonneg _).trans (hA k))
  have h0 : 0 ≤ A * ‖w‖ := (abs_nonneg _).trans (hw 0 0)
  have hB0 : 0 ≤ B := (abs_nonneg _).trans hB
  have h3 : |(∑ k, D k Φ w * w k) - Φ w| ≤ 3 * (A * ‖w‖) + B := by
    have h4 : |∑ k, D k Φ w * w k| ≤ 3 * (A * ‖w‖) := by
      refine (abs_sum_le_sum_abs _ _).trans ((sum_le_sum fun k _ => hw k k).trans ?_)
      simp
    exact (abs_sub _ _).trans (add_le_add h4 hB)
  unfold stress
  refine (abs_sub _ _).trans ?_
  split_ifs
  · linarith [hw i j]
  · rw [abs_zero]; linarith [hw i j]

/-- the size of the rest at one value of the flux, from the sizes of push and energy beside `P0` -/
theorem rest_le {Ψ : V → ℝ} {P0 v : V} {A B : ℝ} (hd : DifferentiableAt ℝ Ψ v)
    (hA : ‖fderiv ℝ Ψ v - fderiv ℝ Ψ P0‖ ≤ A) (hB : |Ψ v - Ψ P0 - fderiv ℝ Ψ P0 (v - P0)| ≤ B)
    (i j : Fin 3) : |rest Ψ P0 v i j| ≤ 4 * (A * ‖v - P0‖) + B := by
  have hv' : P0 + (v - P0) = v := add_sub_cancel P0 v
  refine stress_le (fun k => ?_) (by rwa [shifted, hv']) i j
  rw [D_shifted (by rwa [hv']), hv']
  exact (abs_apply_single_le (fderiv ℝ Ψ v - fderiv ℝ Ψ P0) k).trans hA

/-- **T2, the size of the rest**, for an energy with two continuous slopes at the host's flux:
at most a number times the square of the flux beside `P0`. -/
theorem remainder_bound {Ψ : V → ℝ} {P0 : V} (h : ContDiffAt ℝ 2 Ψ P0) :
    ∃ K' δ : ℝ, 0 < K' ∧ 0 < δ ∧ ∀ v, ‖v - P0‖ ≤ δ → ∀ i j, |rest Ψ P0 v i j| ≤ K' * ‖v - P0‖ ^ 2 := by
  obtain ⟨C, δ, hC, hδ, hh⟩ := quadratic_beside h
  refine ⟨5 * C, δ, by positivity, hδ, fun v hv i j => ?_⟩
  obtain ⟨h1, h2, h3⟩ := hh v hv
  exact (rest_le h1 h2 h3 i j).trans (le_of_eq (by ring))

/-- Beside T2: with one continuous slope only, the rest is small against the flux beside `P0`. -/
theorem remainder_small {Ψ : V → ℝ} {P0 : V} (hd : ∀ᶠ v in 𝓝 P0, DifferentiableAt ℝ Ψ v)
    (hc : ContinuousAt (fderiv ℝ Ψ) P0) {ε : ℝ} (hε : 0 < ε) :
    ∃ δ > 0, ∀ v, ‖v - P0‖ ≤ δ → ∀ i j, |rest Ψ P0 v i j| ≤ ε * ‖v - P0‖ := by
  obtain ⟨δ, hδ, hh⟩ := small_beside hd hc (show 0 < ε / 5 by positivity)
  refine ⟨δ, hδ, fun v hv i j => ?_⟩
  obtain ⟨h1, h2, h3⟩ := hh v hv
  exact (rest_le h1 h2 h3 i j).trans (le_of_eq (by ring))

end LCC25
#print axioms LCC25.D_shifted
#print axioms LCC25.stress_split
#print axioms LCC25.linear_part_no_divergence
#print axioms LCC25.small_beside
#print axioms LCC25.energy_beside
#print axioms LCC25.quadratic_beside
#print axioms LCC25.abs_apply_single_le
#print axioms LCC25.stress_le
#print axioms LCC25.rest_le
#print axioms LCC25.remainder_bound
#print axioms LCC25.remainder_small
