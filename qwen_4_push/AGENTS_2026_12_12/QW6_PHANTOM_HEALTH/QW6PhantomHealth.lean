import DRV1.Scalar

/-!
# QW6.PhantomHealth — the phantom era's mode equation and the absence of a finite cut-off

Lane QW6_PHANTOM_HEALTH, qwen_4_push wave 2026-12-12. Criteria `FROZEN_CRITERIA.md`, committed
alone as `f2a52beb6e`, not edited. **Information only: this module adopts nothing and changes no
gate word.** kappa = 1/2, the share 5.41 and L* are FITTED; this module prints no footing.

The record's own perturbation equation is `DRV1.Scalar.reduced_scalar` /
`ELV1.D3.km1_energy_conserved`: the scalar mode obeys `A psi_tt = B Laplacian psi`, i.e.
`A omega^2 = B k^2`, with `A = (8 + 12 eps)/eps`, `B = 4 (2 - alpha)/alpha` and
`c_s^2 = B/A = eps (2 - alpha)/(alpha (2 + 3 eps))`.

This module proves, over those conventions:

* the phantom sign gives `c_s^2 < 0` — on the record's ghost band `-2/3 < eps < 0`
  (`cs2_neg_ghost_band`, extending `DRV1.ghost_if_eps_neg`) and on the no-ghost branch
  `alpha > 2` (`cs2_neg_alpha_branch`); and, dictionary-independently, for any pair of principal
  coefficients with a negative product (`cs2_neg_of_coeff_product`);
* the record's own health conditions EXCLUDE the phantom sign (`health_excludes_phantom`), so the
  health conditions cannot be a cut-off;
* the symbol is negative for EVERY non-zero `k` (`dispersion_neg_everywhere`), there is NO finite
  `k_max` (`no_finite_kmax`), and the growth rate `Gamma(k) = k sqrt(-c_s^2)` is unbounded
  (`growth_rate_unbounded`): neither the action's gradient coefficient nor the finite phantom
  duration bounds the amplification at a finite scale;
* a mass term cuts the instability at LOW `k` only (`mass_cuts_low_k`), never at high `k`; the only
  genuine UV cut is a quartic term with a POSITIVE coefficient (`quartic_uv_cut`), and without that
  coefficient — the record's action, whose `Q` depends on `|grad Phi|^2` only — the symbol stays
  negative for every `k` (`quartic_needs_a_coefficient`);
* the `w = -1` marginal control (`marginal_zero_growth`) supplies zero growth, not a cut-off; and
  a finite duration never bounds the amplification uniformly in `k` (`exp_unbounded`).
-/

namespace QW6

open DRV1

/-- the record's kinetic coefficient, `DRV1.reduced_scalar`'s `(8 + 12 eps)/eps`. -/
noncomputable def Ac (eps : ℝ) : ℝ := (8 + 12 * eps) / eps

/-- the record's gradient coefficient, `DRV1.reduced_scalar`'s `4 (2 - alpha)/alpha`. -/
noncomputable def Bc (alpha : ℝ) : ℝ := 4 * (2 - alpha) / alpha

/-- the record's effective sound speed squared, `c_s^2 = B/A`. -/
noncomputable def cs2 (eps alpha : ℝ) : ℝ := eps * (2 - alpha) / (alpha * (2 + 3 * eps))

/-- the mode's dispersion symbol `omega^2 = c_s^2 k^2` (the record's `A omega^2 = B k^2`). -/
noncomputable def omega2 (cs k : ℝ) : ℝ := cs * k ^ 2

/-- the growth rate of an unstable mode: `Gamma = k sqrt(-c_s^2)`. -/
noncomputable def Gamma (cs k : ℝ) : ℝ := k * Real.sqrt (-cs)

theorem Ac_ne_zero (eps : ℝ) (he : eps ≠ 0) (h3 : 2 + 3 * eps ≠ 0) : Ac eps ≠ 0 :=
  div_ne_zero (by intro h; exact h3 (by linarith)) he

/-- `c_s^2` is the record's `B/A`: the identity behind `DRV1.reduced_scalar`. -/
theorem cs2_eq_Bc_div_Ac (eps alpha : ℝ) (he : eps ≠ 0) (h3 : 2 + 3 * eps ≠ 0)
    (ha : alpha ≠ 0) : cs2 eps alpha = Bc alpha / Ac eps := by
  have h3' : 2 + eps * 3 ≠ 0 := by intro h; exact h3 (by linarith)
  have h8 : 8 + eps * 12 ≠ 0 := by intro h; exact h3 (by linarith)
  unfold cs2 Bc Ac
  field_simp
  ring

/-- A negative product of the two principal coefficients gives a negative `c_s^2`: the
dictionary-independent form of the phantom sign, whichever coefficient carries the sign flip. -/
theorem cs2_neg_of_coeff_product (A B : ℝ) (hA : A ≠ 0) (h : A * B < 0) : B / A < 0 := by
  have e : B / A = (A * B) / A ^ 2 := by field_simp
  rw [e]
  exact div_neg_of_neg_of_pos h (sq_pos_of_ne_zero hA)

/-- The same, instantiated on the record's two coefficients. -/
theorem cs2_neg_of_product_neg (eps alpha : ℝ) (he : eps ≠ 0) (h3 : 2 + 3 * eps ≠ 0)
    (ha : alpha ≠ 0) (h : Ac eps * Bc alpha < 0) : cs2 eps alpha < 0 := by
  rw [cs2_eq_Bc_div_Ac eps alpha he h3 ha]
  exact cs2_neg_of_coeff_product (Ac eps) (Bc alpha) (Ac_ne_zero eps he h3) h

/-- The record's ghost band `-2/3 < eps < 0` (`DRV1.ghost_if_eps_neg`) gives `c_s^2 < 0` as well
as `A < 0`: the phantom branch is not rescued by the sign of the sound speed. -/
theorem cs2_neg_ghost_band (eps alpha : ℝ) (h1 : -(2 / 3) < eps) (h2 : eps < 0)
    (ha : 0 < alpha) (ha2 : alpha < 2) : cs2 eps alpha < 0 := by
  have hnum : eps * (2 - alpha) < 0 := mul_neg_of_neg_of_pos h2 (by linarith)
  have hden : 0 < alpha * (2 + 3 * eps) := mul_pos ha (by linarith)
  unfold cs2
  exact div_neg_of_neg_of_pos hnum hden

/-- The no-ghost phantom branch (`eps > 0`, `alpha > 2`: `A > 0`, `B < 0`) also gives
`c_s^2 < 0`: a gradient instability without a ghost. -/
theorem cs2_neg_alpha_branch (eps alpha : ℝ) (he : 0 < eps) (ha : 2 < alpha) :
    cs2 eps alpha < 0 := by
  have hnum : eps * (2 - alpha) < 0 := mul_neg_of_pos_of_neg he (by linarith)
  have hden : 0 < alpha * (2 + 3 * eps) := mul_pos (by linarith) (by linarith)
  unfold cs2
  exact div_neg_of_neg_of_pos hnum hden

/-- The record's health conclusion, read off `DRV1.scalar_healthy` verbatim: on the health band
`c_s^2 > 0`.  (The expression is identical, so the record's own theorem discharges it.) -/
theorem record_health_pos_cs2 (eps alpha : ℝ) (he : 0 < eps) (ha : 0 < alpha) (ha2 : alpha < 2) :
    0 < cs2 eps alpha :=
  (scalar_healthy eps alpha he ha ha2).2.2.2

/-- The record's health conditions EXCLUDE the phantom sign: they cannot cut the instability off,
they forbid the regime. -/
theorem health_excludes_phantom (eps alpha : ℝ) (he : 0 < eps) (ha : 0 < alpha)
    (ha2 : alpha < 2) : ¬ (cs2 eps alpha < 0) := by
  have h := record_health_pos_cs2 eps alpha he ha ha2
  linarith

/-- With `c_s^2 < 0` the dispersion symbol is negative for every non-zero wavenumber. -/
theorem dispersion_neg_everywhere (cs k : ℝ) (hc : cs < 0) (hk : k ≠ 0) : omega2 cs k < 0 := by
  unfold omega2
  exact mul_neg_of_neg_of_pos hc (sq_pos_of_ne_zero hk)

/-- NO FINITE CUT-OFF: for every candidate `k_max` there is a larger unstable wavenumber. -/
theorem no_finite_kmax (cs : ℝ) (hc : cs < 0) (kmax : ℝ) :
    ∃ k : ℝ, kmax < k ∧ omega2 cs k < 0 := by
  refine ⟨max kmax 0 + 1, by linarith [le_max_left kmax 0], ?_⟩
  exact dispersion_neg_everywhere cs _ hc (by linarith [le_max_right kmax 0])

/-- The growth rate is unbounded: no finite scale bounds the amplification's exponent. -/
theorem growth_rate_unbounded (cs : ℝ) (hc : cs < 0) (M : ℝ) :
    ∃ k : ℝ, 0 < k ∧ M < Gamma cs k := by
  have hs : 0 < Real.sqrt (-cs) := Real.sqrt_pos.2 (by linarith)
  refine ⟨(max M 0 + 1) / Real.sqrt (-cs),
    div_pos (by linarith [le_max_left M 0, le_max_right M 0]) hs, ?_⟩
  have hk : (max M 0 + 1) / Real.sqrt (-cs) * Real.sqrt (-cs) = max M 0 + 1 := by
    rw [div_mul_cancel₀ _ hs.ne']
  unfold Gamma
  rw [hk]
  linarith [le_max_left M 0]

/-- A mass term cuts the instability at LOW `k` only: with `c_s^2 < 0` the unstable set is
`k > m/|c_s|`, an IR cut — the opposite of a UV cut-off. -/
theorem mass_cuts_low_k (cs m : ℝ) (hc : cs < 0) (k : ℝ)
    (hk : m ^ 2 / (-cs) < k ^ 2) : omega2 cs k + m ^ 2 < 0 := by
  have hneg : 0 < -cs := by linarith
  have h2 := mul_lt_mul_of_pos_left hk hneg
  have h3 : (-cs) * (m ^ 2 / (-cs)) = m ^ 2 := by
    rw [mul_comm]; exact div_mul_cancel₀ _ hneg.ne'
  unfold omega2
  nlinarith [h2, h3]

/-- The only genuine UV cut is a quartic term with a POSITIVE coefficient: above
`k^2 = -c2/c4` the symbol turns positive and the mode is stable. -/
theorem quartic_uv_cut (c2 c4 k : ℝ) (hc2 : c2 < 0) (hc4 : 0 < c4)
    (hk : -c2 / c4 < k ^ 2) : 0 < c2 * k ^ 2 + c4 * k ^ 4 := by
  have hpos : 0 < -c2 / c4 := div_pos (by linarith) hc4
  have hk2 : 0 < k ^ 2 := lt_trans hpos hk
  have h2 := mul_lt_mul_of_pos_left hk hc4
  have h3 : c4 * (-c2 / c4) = -c2 := by
    rw [mul_comm]; exact div_mul_cancel₀ _ hc4.ne'
  have h4 : -c2 < c4 * k ^ 2 := by linarith [h2, h3]
  have e : c2 * k ^ 2 + c4 * k ^ 4 = k ^ 2 * (c2 + c4 * k ^ 2) := by ring
  rw [e]
  exact mul_pos hk2 (by linarith)

/-- Without the quartic coefficient (`c4 = 0`) — the record's action, whose `Q` depends on
`|grad Phi|^2` only — the symbol stays negative for every `k`. -/
theorem quartic_needs_a_coefficient (cs k : ℝ) (hc : cs < 0) (hk : k ≠ 0) :
    cs * k ^ 2 + 0 * k ^ 4 < 0 := by
  simpa [omega2] using dispersion_neg_everywhere cs k hc hk

/-- The `w = -1` marginal control: zero sound speed gives zero symbol for every `k` — zero growth,
not a cut-off. -/
theorem marginal_zero_growth (k : ℝ) : omega2 0 k = 0 := by
  unfold omega2
  ring

/-- The duration alone never bounds the amplification uniformly in `k`: for every finite exponent
`tau > 0` and every bound `C` there is a wavenumber whose amplification `exp (k tau)` exceeds `C`. -/
theorem exp_unbounded (tau C : ℝ) (htau : 0 < tau) : ∃ k : ℝ, C < Real.exp (k * tau) := by
  refine ⟨(|C| + 1) / tau, ?_⟩
  have hk : (|C| + 1) / tau * tau = |C| + 1 := by
    rw [div_mul_cancel₀ _ htau.ne']
  rw [hk]
  have h1 : |C| + 1 ≠ 0 := by positivity
  have h2 := Real.add_one_lt_exp (x := |C| + 1) h1
  linarith [le_abs_self C]

end QW6

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
