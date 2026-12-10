import DRV1.Spine
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-!
# DRV1.Health — khronon / light-cone health (addendum A1, step S14b, gate G8)

Lane DRV1, addendum A1 (criteria FROZEN_CRITERIA_A1.md, origin eb88293e48). Re-proves, without
importing the record's files: GTL3's G8a algebra (K(Q) Taylor, kinetic entries, sigma
elimination, Minkowski tensor), SV2's criterion-B ordering, criterion A's content, and the
one-cell (diagonal) case of H2N5's discretised G8b chain. A theorem holds under its stated
hypotheses only. kappa = 1/2 and 5.41 FITTED. Adopts nothing.
-/

namespace DRV1

/-- The record's K(Q) = mu_K^2 (Q - 1)^2, with its second derivative as a named constant. -/
noncomputable def KQ (mu Q : ℝ) : ℝ := mu ^ 2 * (Q - 1) ^ 2

/-- K'' of K(Q): the constant term of the exact Taylor expansion's h^2 coefficient times 2. -/
noncomputable def KQ2 (mu : ℝ) : ℝ := 2 * mu ^ 2

/-- Exact Taylor expansion of K(Q): K'' = 2 mu_K^2 at every Q. -/
theorem KQ_taylor (mu Q h : ℝ) :
    KQ mu (Q + h) = KQ mu Q + h * (2 * mu ^ 2 * (Q - 1)) + h ^ 2 * (KQ2 mu / 2) := by
  unfold KQ KQ2; ring

/-- The sign that G8a uses: K'' >= 0. -/
theorem KQ2_nonneg (mu : ℝ) : 0 ≤ KQ2 mu := by unfold KQ2; positivity

/-- G8a, FRW scalar kinetic matrix on the beta = 0 route: diag(K'' a^3/(4 H^2 K N^3), a eta k^2/(2N)) has no negative
entry at eta = 0. -/
theorem kin_entries (mu a K Nb H eta k : ℝ) (ha : 0 < a) (hK : 0 < K) (hN : 0 < Nb) (hH : H ≠ 0)
    (heta : eta = 0) :
    0 ≤ KQ2 mu * a ^ 3 / (4 * H ^ 2 * K * Nb ^ 3) ∧ a * eta * k ^ 2 / (2 * Nb) = 0 := by
  refine ⟨?_, by subst heta; simp⟩
  have := KQ2_nonneg mu
  apply div_nonneg (mul_nonneg this (pow_pos ha 3).le)
  have : 0 < H ^ 2 := by positivity
  positivity

/-- The effective zeta'^2 coefficient after sigma is eliminated (GTL3's closed form). -/
noncomputable def kinEff (a K Nb H k Kq2 gL : ℝ) : ℝ :=
  a ^ 3 * (K * Kq2 * a ^ 2 + 2 * K * Nb ^ 2 * k ^ 2 + Kq2 * gL * k ^ 2) /
    (4 * H ^ 2 * K * Nb ^ 3 * (K * a ^ 2 + gL * k ^ 2))

/-- G8a, sigma eliminated: V_ss > 0, and Kin_zz + 4 Gy^2/V_ss equals kinEff, which is positive when K'' >= 0. -/
theorem sigma_eliminated (mu a K Nb H k gL : ℝ) (ha : 0 < a) (hK : 0 < K) (hN : 0 < Nb) (hH : H ≠ 0)
    (hk : k ≠ 0) (hgL : 0 ≤ gL) :
    0 < Nb * k ^ 2 * (K * a ^ 2 + gL * k ^ 2) / (2 * a) ∧
    KQ2 mu * a ^ 3 / (4 * H ^ 2 * K * Nb ^ 3)
        + 4 * (a * k ^ 2 / (4 * H)) ^ 2 / (Nb * k ^ 2 * (K * a ^ 2 + gL * k ^ 2) / (2 * a))
      = kinEff a K Nb H k (KQ2 mu) gL ∧
    0 < kinEff a K Nb H k (KQ2 mu) gL := by
  have hKq := KQ2_nonneg mu
  have hk2 : 0 < k ^ 2 := by positivity
  have ha2 : 0 < a ^ 2 := by positivity
  have hS : 0 < K * a ^ 2 + gL * k ^ 2 := by nlinarith [mul_nonneg hgL hk2.le, mul_pos hK ha2]
  refine ⟨?_, ?_, ?_⟩
  · apply div_pos _ (by linarith); exact mul_pos (mul_pos hN hk2) hS
  · unfold kinEff
    have hS' : K * a ^ 2 + gL * k ^ 2 ≠ 0 := ne_of_gt hS
    field_simp
    ring
  · unfold kinEff
    have hnum : 0 < K * KQ2 mu * a ^ 2 + 2 * K * Nb ^ 2 * k ^ 2 + KQ2 mu * gL * k ^ 2 := by
      have e1 : 0 ≤ K * KQ2 mu * a ^ 2 := by positivity
      have e2 : 0 < 2 * K * Nb ^ 2 * k ^ 2 := by positivity
      have e3 : 0 ≤ KQ2 mu * gL * k ^ 2 := by positivity
      linarith
    apply div_pos (mul_pos (pow_pos ha 3) hnum)
    have : 0 < H ^ 2 := by positivity
    positivity

/-- G8a, Minkowski tensor sector: kinetic coefficient 1/(16K) > 0 and omega^2 = k^2. -/
theorem tensor_minkowski (K k : ℝ) (hK : 0 < K) :
    0 < 1 / (16 * K) ∧ (k ^ 2 / (16 * K)) / (1 / (16 * K)) = k ^ 2 := by
  refine ⟨by positivity, ?_⟩
  have : (16 : ℝ) * K ≠ 0 := by positivity
  field_simp

/-- G8c criterion B: with grad tau future timelike (u) and a future causal displacement (k), tau advances. -/
theorem tau_advances {u0 u1 u2 u3 k0 k1 k2 k3 : ℝ} (hu0 : 0 < u0) (hk0 : 0 < k0)
    (hu : u1 ^ 2 + u2 ^ 2 + u3 ^ 2 < u0 ^ 2) (hk : k1 ^ 2 + k2 ^ 2 + k3 ^ 2 ≤ k0 ^ 2) :
    0 < u0 * k0 - (u1 * k1 + u2 * k2 + u3 * k3) := by
  have hcs : (u1 * k1 + u2 * k2 + u3 * k3) ^ 2 ≤ (u1 ^ 2 + u2 ^ 2 + u3 ^ 2) * (k1 ^ 2 + k2 ^ 2 + k3 ^ 2) := by
    nlinarith [sq_nonneg (u1 * k2 - u2 * k1), sq_nonneg (u1 * k3 - u3 * k1), sq_nonneg (u2 * k3 - u3 * k2)]
  have h1 : (u1 ^ 2 + u2 ^ 2 + u3 ^ 2) * (k1 ^ 2 + k2 ^ 2 + k3 ^ 2) < u0 ^ 2 * k0 ^ 2 := by
    calc (u1 ^ 2 + u2 ^ 2 + u3 ^ 2) * (k1 ^ 2 + k2 ^ 2 + k3 ^ 2)
        ≤ (u1 ^ 2 + u2 ^ 2 + u3 ^ 2) * k0 ^ 2 := by
          apply mul_le_mul_of_nonneg_left hk; positivity
      _ < u0 ^ 2 * k0 ^ 2 := by
          apply mul_lt_mul_of_pos_right hu; positivity
  have h3 : 0 < u0 * k0 := mul_pos hu0 hk0
  by_contra hcon
  push_neg at hcon
  have h4 : u0 * k0 ≤ u1 * k1 + u2 * k2 + u3 * k3 := by linarith
  have h5 : (u0 * k0) ^ 2 ≤ (u1 * k1 + u2 * k2 + u3 * k3) ^ 2 := pow_le_pow_left₀ h3.le h4 2
  nlinarith

/-- G8c criterion B: a chain of legs, none decreasing tau and one advancing it, cannot close. -/
theorem no_closed_chain {ι : Type*} (s : Finset ι) (d : ι → ℝ) (hnn : ∀ i ∈ s, 0 ≤ d i)
    (hpos : ∃ i ∈ s, 0 < d i) : ∑ i ∈ s, d i ≠ 0 :=
  ne_of_gt (Finset.sum_pos' hnn hpos)

/-- G8c criterion A's FAILS content: an instantaneous leg (dt = 0, dx != 0) lies outside the cone for every c. -/
theorem critA_outside_cone (c dx : ℝ) (hx : dx ≠ 0) : ¬ (|dx| ≤ c * |(0 : ℝ)|) := by
  simpa using abs_pos.mpr hx

/-- G8b, one-cell (diagonal) case of H2N5's chain: face weight w > 0, gradient d != 0, response M >= 1 (the record's
M = 1/(1-|Y|)^2 or 1/(1-|Y|), |Y| < 1), floor g >= c0 > 0, any scaling s. Then A = w d^2/(K M), L = w d^2 and
V = s^2 (1/A - K/L) + g satisfy c0 u^2 <= V u^2, and V u^2 > 0 for u != 0. -/
theorem g8b_one_cell (K w d M s g c0 u : ℝ) (hK : 0 < K) (hw : 0 < w) (hd : d ≠ 0) (hM : 1 ≤ M)
    (hc0 : 0 < c0) (hg : c0 ≤ g) :
    let A := w * d ^ 2 / (K * M)
    let L := w * d ^ 2
    let V := s ^ 2 * (1 / A - K / L) + g
    0 ≤ 1 / A - K / L ∧ c0 * u ^ 2 ≤ V * u ^ 2 ∧ (u ≠ 0 → 0 < V * u ^ 2) := by
  intro A L V
  have hd2 : 0 < d ^ 2 := by positivity
  have hL : 0 < L := mul_pos hw hd2
  have hM0 : 0 < M := by linarith
  have hQ : 1 / A - K / L = K * (M - 1) / L := by
    simp only [A, L]; field_simp
  have hQ0 : 0 ≤ 1 / A - K / L := by
    rw [hQ]; apply div_nonneg _ hL.le; exact mul_nonneg hK.le (by linarith)
  have hV : c0 ≤ V := by
    have : 0 ≤ s ^ 2 * (1 / A - K / L) := mul_nonneg (sq_nonneg s) hQ0
    simp only [V]; linarith
  refine ⟨hQ0, mul_le_mul_of_nonneg_right hV (sq_nonneg u), fun hu => ?_⟩
  exact mul_pos (by linarith) (by positivity)

end DRV1
