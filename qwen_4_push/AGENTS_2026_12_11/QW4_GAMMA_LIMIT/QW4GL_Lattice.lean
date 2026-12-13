import DRV1.Lattice

/-!
# QW4.GL — the lattice energy family and the finite-dimensional core of its continuum limit

Lane QW4_GAMMA_LIMIT (criteria FROZEN_CRITERIA.md, wave 2026-12-11). Row S10c-disc's residual for COMPLETE is the
continuum limit (Gamma-convergence) of A8's lattice energy to AQUAL. This module freezes the family and proves, in
Lean, the finite-dimensional part of the theorem.

The continuously-infinite part (liminf, recovery, compactness, minimiser convergence) is paper-grade in REPORT.md;
this module certifies the algebraic and finite-dimensional statements that the paper proof invokes, and it certifies
that the family is A8's, not an analogue of it.

NOT CLOSED BY THIS: H^1_0, weak lower semicontinuity, Kolmogorov-Riesz compactness and the P1 interpolation
estimate are not in Mathlib; they are cited classical lemmas with printed hypotheses in REPORT.md.
-/

open Set Filter Topology
open scoped BigOperators

namespace QW4.GL

open DRV1.LAT

/-! ## The profile bounds -/

/-- f(t) <= t^2 for t >= 0 -/
theorem fB_le_sq {t : ℝ} (ht : 0 ≤ t) : fB t ≤ t ^ 2 := by
  have hlog : Real.log (1 + t) ≤ t := by
    have h := Real.log_le_sub_one_of_pos (show (0 : ℝ) < 1 + t by linarith)
    linarith
  unfold fB
  linarith

/-- the quadratic lower bound f(t) >= t^2/2 - 2 for t >= 0 -/
theorem fB_ge_sq_half {t : ℝ} (ht : 0 ≤ t) : t ^ 2 / 2 - 2 ≤ fB t := by
  have hlog : 0 ≤ Real.log (1 + t) := Real.log_nonneg (by linarith)
  have hsq : 0 ≤ (t - 2) ^ 2 := sq_nonneg (t - 2)
  unfold fB
  nlinarith

/-! ## The uniform 1-D mesh: nodes, differences, and the mesh-uniform Poincare inequality -/

/-- the nodal vector extended by the Dirichlet value 0 at node N -/
noncomputable def W {N : ℕ} (u : Fin N → ℝ) (n : ℕ) : ℝ := if h : n < N then u ⟨n, h⟩ else 0

/-- normalised difference; the last cell's right node is the Dirichlet node N, carrying value 0 -/
noncomputable def step {N : ℕ} (u : Fin N → ℝ) (j : Fin N) : ℝ := W u ((j : ℕ) + 1) - W u (j : ℕ)

theorem W_of_fin {N : ℕ} (u : Fin N → ℝ) (j : Fin N) : W u (j : ℕ) = u j := by
  rw [W, dif_pos j.isLt]

theorem W_of_lt {N : ℕ} {u : Fin N → ℝ} {n : ℕ} (h : n < N) : W u n = u ⟨n, h⟩ := dif_pos h

theorem W_of_ge {N : ℕ} {u : Fin N → ℝ} {n : ℕ} (h : ¬ n < N) : W u n = 0 := dif_neg h

theorem W_N {N : ℕ} (u : Fin N → ℝ) : W u N = 0 := W_of_ge (lt_irrefl N)

/-- the telescoping identity: the tail of the differences past node j sums to minus the nodal value -/
theorem sum_range_step {N : ℕ} {u : Fin N → ℝ} {j : ℕ} (hj : j ≤ N) :
    ∑ k ∈ Finset.range (N - j), (W u ((j + k) + 1) - W u (j + k)) = - W u j := by
  have hsub : j + (N - j) = N := Nat.add_sub_cancel' hj
  have hsplit := Finset.sum_range_add (f := fun m => W u (m + 1) - W u m) (n := j) (m := N - j)
  rw [hsub] at hsplit
  have htot : ∑ x ∈ Finset.range N, (W u (x + 1) - W u x) = W u N - W u 0 :=
    Finset.sum_range_sub (f := W u) (n := N)
  have hpre : ∑ x ∈ Finset.range j, (W u (x + 1) - W u x) = W u j - W u 0 :=
    Finset.sum_range_sub (f := W u) (n := j)
  rw [htot, hpre, W_N] at hsplit
  linarith

/-- the squared pointwise bound: each nodal value is controlled by the whole difference sum -/
theorem W_sq_le {N : ℕ} (u : Fin N → ℝ) {j : ℕ} (hj : j ≤ N) :
    (W u j) ^ 2 ≤ (N : ℝ) * ∑ i ∈ Finset.range N, (W u (i + 1) - W u i) ^ 2 := by
  set F : ℕ → ℝ := fun i => (W u (i + 1) - W u i) ^ 2 with hF
  set S : ℝ := ∑ i ∈ Finset.range N, F i with hS
  have hSnn : 0 ≤ S := Finset.sum_nonneg (fun i _ => by rw [hF]; exact sq_nonneg _)
  have hsplit : S = (∑ i ∈ Finset.range j, F i) + ∑ k ∈ Finset.range (N - j), F (j + k) := by
    rw [hS, ← Nat.add_sub_cancel' hj, Finset.sum_range_add]
    simp only [Nat.add_sub_cancel_left]
  have hpre : 0 ≤ ∑ i ∈ Finset.range j, F i := Finset.sum_nonneg (fun i _ => by rw [hF]; exact sq_nonneg _)
  have htail : (∑ k ∈ Finset.range (N - j), F (j + k)) ≤ S := by rw [hsplit]; linarith
  have hcs : (∑ k ∈ Finset.range (N - j), (W u ((j + k) + 1) - W u (j + k))) ^ 2
      ≤ ((N - j : ℕ) : ℝ) * ∑ k ∈ Finset.range (N - j), F (j + k) := by
    have h := Finset.sum_mul_sq_le_sq_mul_sq (s := Finset.range (N - j))
      (f := fun _ => (1 : ℝ)) (g := fun k => W u ((j + k) + 1) - W u (j + k))
    rw [hF]
    simpa using h
  have hNj : ((N - j : ℕ) : ℝ) ≤ (N : ℝ) := by exact_mod_cast Nat.sub_le N j
  have hWs : W u j = - ∑ k ∈ Finset.range (N - j), (W u ((j + k) + 1) - W u (j + k)) := by
    have h2 : (∑ k ∈ Finset.range (N - j), (W u ((j + k) + 1) - W u (j + k))) = - W u j :=
      sum_range_step hj
    linarith
  have h1 : (W u j) ^ 2 ≤ ((N - j : ℕ) : ℝ) * ∑ k ∈ Finset.range (N - j), F (j + k) := by
    rw [hWs, neg_sq]
    exact hcs
  have h2 : ((N - j : ℕ) : ℝ) * ∑ k ∈ Finset.range (N - j), F (j + k) ≤ (N : ℝ) * S := by
    calc ((N - j : ℕ) : ℝ) * ∑ k ∈ Finset.range (N - j), F (j + k)
        ≤ ((N - j : ℕ) : ℝ) * S := mul_le_mul_of_nonneg_left htail (by positivity)
      _ ≤ (N : ℝ) * S := mul_le_mul_of_nonneg_right hNj hSnn
  linarith

/-- **T2**: the mesh-uniform discrete Poincare inequality, constant L = N h:
    `sum_j h u_j^2 <= L^2 sum_j h (step u j / h)^2` -/
theorem discrete_poincare {N : ℕ} (h L : ℝ) (hh : 0 < h) (hL : (N : ℝ) * h = L)
    (u : Fin N → ℝ) :
    ∑ j : Fin N, h * (u j) ^ 2 ≤ L ^ 2 * ∑ j : Fin N, h * (step u j / h) ^ 2 := by
  set F : ℕ → ℝ := fun i => (W u (i + 1) - W u i) ^ 2 with hF
  set S : ℝ := ∑ i ∈ Finset.range N, F i with hS
  have hSnn : 0 ≤ S := Finset.sum_nonneg (fun i _ => by rw [hF]; exact sq_nonneg _)
  have key : ∀ j ∈ Finset.range N, h * (W u j) ^ 2 ≤ (N : ℝ) * h * S := by
    intro j hj
    have h1 : (W u j) ^ 2 ≤ (N : ℝ) * S := by
      have h2 := W_sq_le u (le_of_lt (Finset.mem_range.1 hj))
      simpa only [hS, hF] using h2
    calc h * (W u j) ^ 2 ≤ h * ((N : ℝ) * S) := mul_le_mul_of_nonneg_left h1 (le_of_lt hh)
      _ = (N : ℝ) * h * S := by ring
  have lsum : ∑ j : Fin N, h * (u j) ^ 2 = ∑ j ∈ Finset.range N, h * (W u j) ^ 2 := by
    rw [show (∑ j : Fin N, h * (u j) ^ 2) = ∑ j : Fin N, h * (W u (j : ℕ)) ^ 2 from
      Finset.sum_congr rfl (fun j _ => by rw [W_of_fin])]
    exact Fin.sum_univ_eq_sum_range (fun j => h * (W u j) ^ 2) N
  have rsum : ∑ j : Fin N, h * (step u j / h) ^ 2
      = (1 / h) * ∑ i ∈ Finset.range N, F i := by
    simp only [step, hF]
    rw [Fin.sum_univ_eq_sum_range (fun j => h * ((W u (j + 1) - W u j) / h) ^ 2) N, Finset.mul_sum]
    refine Finset.sum_congr rfl (fun j _ => ?_)
    field_simp
  rw [lsum, rsum, ← hS]
  calc ∑ j ∈ Finset.range N, h * (W u j) ^ 2
      ≤ ∑ _j ∈ Finset.range N, ((N : ℝ) * h * S) := Finset.sum_le_sum key
    _ = (N : ℝ) * ((N : ℝ) * h * S) := by
        rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul]
    _ = L ^ 2 * ((1 / h) * S) := by
        rw [← hL]
        field_simp
        try ring

/-! ## The lattice energy family and the a-priori h-uniform gradient bound -/

/-- A8's lattice energy on the uniform 1-D mesh: weights w_j = h c_d, cell gradients D_h u / a0, offsets
    g_j / a0, and the node-lumped source h rho_j u_j. This is `latE fB w Gm g c` for the concrete data of
    `family_is_A8`. -/
noncomputable def latE1 {N : ℕ} (h cd a0 : ℝ) (g rho : Fin N → ℝ) (u : Fin N → ℝ) : ℝ :=
  ∑ j : Fin N, (h * cd) * fB (|step u j / h + g j| / a0) + ∑ j : Fin N, (h * rho j) * u j

/-- the explicit constant of the h-uniform gradient bound: it depends on L, c_d, a0 and the two discrete
    norms `G2 = sum h g^2`, `P2 = sum h rho^2` only (no other h-dependence) -/
noncomputable def R2 (L cd a0 G2 P2 : ℝ) : ℝ :=
  (2 / (cd / (4 * a0 ^ 2))) * (cd / a0 ^ 2 * G2 + cd / (2 * a0 ^ 2) * G2 + 2 * cd * L
    + P2 * L ^ 2 / (2 * (cd / (4 * a0 ^ 2))))

/-- a constant sum over the mesh: `sum_j h c = c L` -/
theorem sum_h_mul {N : ℕ} (h L c : ℝ) (hL : (N : ℝ) * h = L) :
    ∑ _j : Fin N, h * c = c * L := by
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, ← hL]
  ring

/-- the energy at the zero configuration is bounded by the discrete norm of g -/
theorem latE1_zero_le {N : ℕ} (h cd a0 : ℝ) (ha0 : 0 < a0) (hhcd : 0 < h * cd)
    (g rho : Fin N → ℝ) :
    latE1 h cd a0 g rho 0 ≤ (cd / a0 ^ 2) * ∑ j : Fin N, h * (g j) ^ 2 := by
  have hstep0 : ∀ j : Fin N, step (0 : Fin N → ℝ) j = 0 := by
    intro j
    unfold step W
    split <;> simp
  have hzero : latE1 h cd a0 g rho 0 = ∑ j : Fin N, (h * cd) * fB (|g j| / a0) := by
    unfold latE1
    simp [hstep0]
  rw [hzero, Finset.mul_sum]
  refine Finset.sum_le_sum (fun j _ => ?_)
  have hnn : (0 : ℝ) ≤ |g j| / a0 := by positivity
  have h1 := fB_le_sq hnn
  have h3 : (|g j| / a0) ^ 2 = (g j) ^ 2 / a0 ^ 2 := by rw [div_pow, sq_abs]
  rw [h3] at h1
  have h2 := mul_le_mul_of_nonneg_left h1 (le_of_lt hhcd)
  refine le_trans h2 (le_of_eq ?_)
  field_simp

/-- **T3**: the a-priori h-uniform gradient bound. If the energy at u is no larger than at 0, the discrete
    gradient is bounded by `R2`, whose arguments are L, c_d, a0 and the two discrete norms of g and rho. -/
theorem grad_bound_uniform {N : ℕ} {h cd a0 : ℝ} (hh : 0 < h) (hcd : 0 < cd) (ha0 : 0 < a0)
    (L : ℝ) (hL : (N : ℝ) * h = L) (hLpos : 0 < L)
    {g rho : Fin N → ℝ} {u : Fin N → ℝ}
    (hu : latE1 h cd a0 g rho u ≤ latE1 h cd a0 g rho 0) :
    ∑ j : Fin N, h * (step u j / h) ^ 2
      ≤ R2 L cd a0 (∑ j : Fin N, h * (g j) ^ 2) (∑ j : Fin N, h * (rho j) ^ 2) := by
  set G2 : ℝ := ∑ j : Fin N, h * (g j) ^ 2 with hG2
  set P2 : ℝ := ∑ j : Fin N, h * (rho j) ^ 2 with hP2
  set S : ℝ := ∑ j : Fin N, h * (step u j / h) ^ 2 with hS
  set al : ℝ := cd / (4 * a0 ^ 2) with hal
  have halpos : 0 < al := by rw [hal]; positivity
  -- (i) the energy at zero
  have hE0 : latE1 h cd a0 g rho 0 ≤ (cd / a0 ^ 2) * G2 := by
    have h := latE1_zero_le h cd a0 ha0 (by positivity) g rho
    rwa [← hG2] at h
  -- (v) Poincare
  have hP : ∑ j : Fin N, h * (u j) ^ 2 ≤ L ^ 2 * S := by
    have h := discrete_poincare h L hh hL u
    rwa [← hS] at h
  -- (ii) the gradient part of the energy, from f >= t^2/2 - 2
  have hfB_low : ∀ j : Fin N, (cd / (2 * a0 ^ 2)) * (h * (step u j / h + g j) ^ 2) - h * (2 * cd)
      ≤ (h * cd) * fB (|step u j / h + g j| / a0) := by
    intro j
    have h1 : (step u j / h + g j) ^ 2 / a0 ^ 2 / 2 - 2 ≤ fB (|step u j / h + g j| / a0) := by
      have h := fB_ge_sq_half (show (0 : ℝ) ≤ |step u j / h + g j| / a0 by positivity)
      rwa [div_pow, sq_abs] at h
    have h2 := mul_le_mul_of_nonneg_left h1 (by positivity : (0 : ℝ) ≤ h * cd)
    refine le_trans (le_of_eq ?_) h2
    field_simp
  have hlow : (cd / (2 * a0 ^ 2)) * (∑ j : Fin N, h * (step u j / h + g j) ^ 2) - 2 * cd * L
      ≤ ∑ j : Fin N, (h * cd) * fB (|step u j / h + g j| / a0) := by
    have hsum := Finset.sum_le_sum (fun j (_ : j ∈ Finset.univ) => hfB_low j)
    rw [Finset.sum_sub_distrib, ← Finset.mul_sum, sum_h_mul h L (2 * cd) hL] at hsum
    linarith
  -- (iii) completing the square
  have hsqsplit : S / 2 - G2 ≤ ∑ j : Fin N, h * (step u j / h + g j) ^ 2 := by
    have hterm : ∀ j : Fin N, h * (step u j / h) ^ 2 / 2 - h * (g j) ^ 2
        ≤ h * (step u j / h + g j) ^ 2 := by
      intro j
      have h1 : (step u j / h) ^ 2 / 2 - (g j) ^ 2 ≤ (step u j / h + g j) ^ 2 := by
        nlinarith [sq_nonneg (step u j / h + 2 * g j)]
      have h2 := mul_le_mul_of_nonneg_left h1 (le_of_lt hh)
      refine le_trans (le_of_eq ?_) h2
      ring_nf
    have hsum := Finset.sum_le_sum (fun j (_ : j ∈ Finset.univ) => hterm j)
    have e1 : ∑ j : Fin N, (h * (step u j / h) ^ 2 / 2 - h * (g j) ^ 2) = S / 2 - G2 := by
      rw [Finset.sum_sub_distrib, ← Finset.sum_div, hS, hG2]
    linarith
  -- (iv) the source term, by AM-GM at eps = al / L^2
  have hsrc : -(∑ j : Fin N, h * (rho j) * u j)
      ≤ (al / (2 * L ^ 2)) * (∑ j : Fin N, h * (u j) ^ 2) + P2 / (2 * (al / L ^ 2)) := by
    have hterm : ∀ j : Fin N, -(h * (rho j) * u j)
        ≤ (al / (2 * L ^ 2)) * (h * (u j) ^ 2) + (h * (rho j) ^ 2) / (2 * (al / L ^ 2)) := by
      intro j
      have hpos : 0 < al / L ^ 2 := by positivity
      have h4 : 0 ≤ h / (2 * (al / L ^ 2)) := by positivity
      have h3 : (al / (2 * L ^ 2)) * (h * (u j) ^ 2) + (h * (rho j) ^ 2) / (2 * (al / L ^ 2))
          + h * (rho j) * u j
          = h / (2 * (al / L ^ 2)) * (al / L ^ 2 * u j + rho j) ^ 2 := by
        field_simp
        ring
      have h5 := mul_nonneg h4 (sq_nonneg (al / L ^ 2 * u j + rho j))
      rw [← h3] at h5
      linarith
    have hsum := Finset.sum_le_sum (fun j (_ : j ∈ Finset.univ) => hterm j)
    have e1 : ∑ j : Fin N, (-(h * (rho j) * u j)) = -(∑ j : Fin N, h * (rho j) * u j) := by
      rw [← Finset.sum_neg_distrib]
    have eB : ∑ j : Fin N, (h * (rho j) ^ 2) / (2 * (al / L ^ 2)) = P2 / (2 * (al / L ^ 2)) := by
      have hc : ∀ j : Fin N, (h * (rho j) ^ 2) / (2 * (al / L ^ 2))
          = (1 / (2 * (al / L ^ 2))) * (h * (rho j) ^ 2) := fun j => by ring
      rw [Finset.sum_congr rfl (fun j _ => hc j), ← Finset.mul_sum, ← hP2]
      ring
    have e2 : ∑ j : Fin N, ((al / (2 * L ^ 2)) * (h * (u j) ^ 2)
        + (h * (rho j) ^ 2) / (2 * (al / L ^ 2)))
        = (al / (2 * L ^ 2)) * (∑ j : Fin N, h * (u j) ^ 2) + P2 / (2 * (al / L ^ 2)) := by
      rw [Finset.sum_add_distrib, ← Finset.mul_sum, eB]
    rw [e1, e2] at hsum
    exact hsum
  -- assemble
  have hlow2 : (cd / (2 * a0 ^ 2)) * (S / 2 - G2) - 2 * cd * L - ((al / (2 * L ^ 2)) * (L ^ 2 * S)
      + P2 / (2 * (al / L ^ 2))) ≤ (cd / a0 ^ 2) * G2 := by
    have h1 : (cd / (2 * a0 ^ 2)) * (S / 2 - G2) - 2 * cd * L
        ≤ ∑ j : Fin N, (h * cd) * fB (|step u j / h + g j| / a0) := by
      have hm := mul_le_mul_of_nonneg_left hsqsplit (by positivity : (0 : ℝ) ≤ cd / (2 * a0 ^ 2))
      linarith
    have h2 : -(∑ j : Fin N, h * (rho j) * u j)
        ≤ (al / (2 * L ^ 2)) * (∑ j : Fin N, h * (u j) ^ 2) + P2 / (2 * (al / L ^ 2)) := hsrc
    have h4 : (al / (2 * L ^ 2)) * (∑ j : Fin N, h * (u j) ^ 2) ≤ (al / (2 * L ^ 2)) * (L ^ 2 * S) := by
      exact mul_le_mul_of_nonneg_left hP (by positivity)
    have h3 : latE1 h cd a0 g rho u = ∑ j : Fin N, (h * cd) * fB (|step u j / h + g j| / a0)
        + ∑ j : Fin N, h * (rho j) * u j := rfl
    linarith
  have hal2 : al / (2 * L ^ 2) * (L ^ 2 * S) = al / 2 * S := by
    field_simp
  rw [hal2] at hlow2
  have hexp : P2 / (2 * (al / L ^ 2)) = P2 * L ^ 2 / (2 * al) := by
    field_simp
  rw [hexp] at hlow2
  have hfinal : al / 2 * S ≤ (cd / a0 ^ 2) * G2 + (cd / (2 * a0 ^ 2)) * G2 + 2 * cd * L
      + P2 * L ^ 2 / (2 * al) := by
    have h2 := hlow2
    have e1 : cd / (2 * a0 ^ 2) = 2 * al := by rw [hal]; ring
    have e2 : cd / a0 ^ 2 = 4 * al := by rw [hal]; ring
    rw [e1, e2] at h2 ⊢
    linarith
  have hR : R2 L cd a0 G2 P2 = (2 / al) * ((cd / a0 ^ 2) * G2 + (cd / (2 * a0 ^ 2)) * G2
      + 2 * cd * L + P2 * L ^ 2 / (2 * al)) := by
    unfold R2
    rw [← hal]
  rw [hR]
  have hmul : (2 / al) * (al / 2 * S) = S := by
    field_simp
  calc S = (2 / al) * (al / 2 * S) := by rw [hmul]
    _ ≤ (2 / al) * ((cd / a0 ^ 2) * G2 + (cd / (2 * a0 ^ 2)) * G2 + 2 * cd * L
        + P2 * L ^ 2 / (2 * al)) := mul_le_mul_of_nonneg_left hfinal (by positivity)

/-! ## The family is A8's lattice: A8's existence, uniqueness and EL apply to it unedited -/

section Family

/-- coordinates: `Vn N` read as a nodal vector -/
noncomputable def coefV {N : ℕ} : Vn N ≃ₗ[ℝ] (Fin N → ℝ) := WithLp.linearEquiv 2 ℝ (Fin N → ℝ)

/-- the one-dimensional codomain element -/
noncomputable def toV1 (x : ℝ) : Vn 1 := (WithLp.equiv 2 (Fin 1 → ℝ)).symm fun _ => x

theorem norm_toV1 (x : ℝ) : ‖toV1 x‖ = |x| := by
  rw [EuclideanSpace.norm_eq]
  simp [toV1, Real.sqrt_sq_eq_abs, Finset.sum_const]

theorem toV1_add (x y : ℝ) : toV1 x + toV1 y = toV1 (x + y) := by
  unfold toV1
  ext i
  simp

theorem toV1_smul (r x : ℝ) : r • toV1 x = toV1 (r * x) := by
  unfold toV1
  ext i
  simp

theorem toV1_eq_zero {x : ℝ} (h : toV1 x = 0) : x = 0 := by
  have h2 := congrArg (fun v => (WithLp.equiv 2 (Fin 1 → ℝ)) v ⟨0, by omega⟩) h
  simpa [toV1] using h2

theorem inner_coefV {N : ℕ} (v w : Vn N) : inner ℝ v w = ∑ j : Fin N, coefV v j * coefV w j := by
  simp [coefV, PiLp.inner_apply, RCLike.inner_apply, mul_comm]

/-- multiplication by a scalar as a linear map into the one-dimensional codomain -/
noncomputable def scaleV1 (c : ℝ) : ℝ →ₗ[ℝ] Vn 1 where
  toFun x := toV1 (c * x)
  map_add' a b := by rw [mul_add, toV1_add]
  map_smul' r a := by
    show toV1 (c * (r * a)) = r • toV1 (c * a)
    rw [toV1_smul]
    congr 1
    ring

/-- the difference row: node j+1 minus node j; for the last cell the right node is the Dirichlet node -/
noncomputable def drow {N : ℕ} (j : Fin N) : (Fin N → ℝ) →ₗ[ℝ] ℝ where
  toFun u := (if h : (j : ℕ) + 1 < N then u ⟨(j : ℕ) + 1, h⟩ else 0) - u j
  map_add' u v := by
    simp only [Pi.add_apply]
    split <;> ring
  map_smul' c u := by
    simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply]
    split <;> ring

theorem drow_apply {N : ℕ} (u : Fin N → ℝ) (j : Fin N) : drow j u = step u j := by
  show ((if h : (j : ℕ) + 1 < N then u ⟨(j : ℕ) + 1, h⟩ else 0) - u j) = step u j
  by_cases h : (j : ℕ) + 1 < N
  · rw [dif_pos h]
    unfold step
    rw [W_of_lt h, W_of_fin]
  · rw [dif_neg h]
    unfold step
    rw [W_of_ge h, W_of_fin]

/-- the mesh gradients as a continuous-linear family, scaled by 1/(h a0) -/
noncomputable def Gm1 {N : ℕ} (h a0 : ℝ) (j : Fin N) : Vn N →L[ℝ] Vn 1 :=
  LinearMap.toContinuousLinearMap ((scaleV1 (1 / (h * a0))).comp ((drow j).comp coefV.toLinearMap))

theorem Gm1_apply {N : ℕ} (h a0 : ℝ) (j : Fin N) (v : Vn N) :
    Gm1 h a0 j v = toV1 (1 / (h * a0) * step (coefV v) j) := by
  show toV1 (1 / (h * a0) * drow j (coefV v)) = toV1 (1 / (h * a0) * step (coefV v) j)
  rw [drow_apply]

/-- the discrete Dirichlet Poincare condition holds for the mesh gradients of every uniform 1-D mesh -/
theorem family_poinc {N : ℕ} (h a0 : ℝ) (hh : 0 < h) (ha0 : 0 < a0) (L : ℝ)
    (hL : (N : ℝ) * h = L) : Poinc (Gm1 (N := N) h a0) := by
  intro v hv
  have hstep : ∀ j : Fin N, step (coefV v) j = 0 := by
    intro j
    have hvj := hv j
    simp only [Gm1_apply] at hvj
    have h1 : 1 / (h * a0) * step (coefV v) j = 0 :=
      toV1_eq_zero (x := 1 / (h * a0) * step (coefV v) j) hvj
    have h3 : (1 / (h * a0)) ≠ 0 := by positivity
    exact (mul_eq_zero.1 h1).resolve_left h3
  have hS : ∑ j : Fin N, h * (step (coefV v) j / h) ^ 2 = 0 := by
    refine Finset.sum_eq_zero (fun j _ => ?_)
    rw [hstep j]
    ring
  have hP := discrete_poincare h L hh hL (coefV v)
  rw [hS, mul_zero] at hP
  have hsum0 : ∑ i : Fin N, h * (coefV v i) ^ 2 = 0 :=
    le_antisymm hP (Finset.sum_nonneg (fun i _ => by positivity))
  have hzero : ∀ j : Fin N, coefV v j = 0 := by
    intro j
    have h4 := Finset.single_le_sum (f := fun i => h * (coefV v i) ^ 2)
      (fun i _ => by positivity) (Finset.mem_univ j)
    rw [hsum0] at h4
    have h5 : h * (coefV v j) ^ 2 = 0 := le_antisymm h4 (by positivity)
    have h6 : (coefV v j) ^ 2 = 0 := (mul_eq_zero.1 h5).resolve_left (ne_of_gt hh)
    exact sq_eq_zero_iff.1 h6
  have hv0 : coefV v = 0 := funext hzero
  exact coefV.injective (by rw [hv0, map_zero])

/-- **T1**: A8's EXISTENCE AND UNIQUENESS applied unedited to the 1-D mesh family, for every h -/
theorem family_existsUnique {N : ℕ} (h cd a0 : ℝ) (hh : 0 < h) (hcd : 0 < cd) (ha0 : 0 < a0)
    (L : ℝ) (hL : (N : ℝ) * h = L) (g : Fin N → Vn 1) (c : Vn N) :
    ∃! v : Vn N, ∀ z, latE fB (fun _ => h * cd) (Gm1 h a0) g c v
      ≤ latE fB (fun _ => h * cd) (Gm1 h a0) g c z :=
  formB_lattice_existsUnique (fun _ => by positivity) (family_poinc h a0 hh ha0 L hL) g c

/-- **T1**: A8's EULER-LAGRANGE EQUATIONS applied unedited to the 1-D mesh family -/
theorem family_EL {N : ℕ} (h cd a0 : ℝ) (g : Fin N → Vn 1) (c v : Vn N)
    (hv : ∀ z, latE fB (fun _ => h * cd) (Gm1 h a0) g c v
      ≤ latE fB (fun _ => h * cd) (Gm1 h a0) g c z) (z : Vn N) :
    ∑ k, 2 * (h * cd) * DRV1.muB ‖Gm1 h a0 k v + g k‖ * inner ℝ (Gm1 h a0 k v + g k) (Gm1 h a0 k z)
      + inner ℝ c z = 0 :=
  formB_lattice_EL hv z

/-- **WITNESS (T3's hypothesis set, faithful form)**: with zero external field and zero source the zero
configuration minimises the frozen lattice energy, for every mesh and every c_d > 0, a0 > 0 - so the a-priori
bound of `grad_bound_uniform` is attained there (bound 0). -/
theorem witness_zero_min {N : ℕ} (h cd a0 : ℝ) (hh : 0 < h) (hcd : 0 < cd) (ha0 : 0 < a0) :
    ∀ z : Fin N → ℝ, latE1 h cd a0 (fun _ => 0) (fun _ => 0) (0 : Fin N → ℝ)
      ≤ latE1 h cd a0 (fun _ => 0) (fun _ => 0) z := by
  have hstep : ∀ j : Fin N, step (0 : Fin N → ℝ) j = 0 := by
    intro j
    unfold step W
    split <;> simp
  have h0 : latE1 h cd a0 (fun _ => 0) (fun _ => 0) (0 : Fin N → ℝ) = 0 := by
    simp [latE1, hstep, fB_zero]
  intro z
  rw [h0]
  unfold latE1
  refine add_nonneg (Finset.sum_nonneg (fun j _ => ?_)) (Finset.sum_nonneg (fun j _ => by simp))
  exact mul_nonneg (by positivity) (fB_nonneg (by positivity))

/-- **WITNESS (T1's hypothesis set, concrete instance)**: the hypotheses of `family_existsUnique` are
satisfiable, and at the concrete 4-cell mesh (h = 1/4, c_d = 1, a0 = 1, zero field, zero source) the family
has exactly one minimiser. -/
theorem witness_family_existsUnique :
    ∃! v : Vn 4, ∀ z : Vn 4,
      latE fB (fun _ => (1 / 4 : ℝ) * 1) (Gm1 (1 / 4) 1) (fun _ : Fin 4 => (0 : Vn 1)) (0 : Vn 4) v
      ≤ latE fB (fun _ => (1 / 4 : ℝ) * 1) (Gm1 (1 / 4) 1) (fun _ : Fin 4 => (0 : Vn 1)) (0 : Vn 4) z :=
  family_existsUnique (N := 4) (h := 1 / 4) (cd := 1) (a0 := 1)
    (by norm_num) (by norm_num) (by norm_num) 1 (by norm_num) _ _

end Family

end QW4.GL

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
