import TKS1
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Topology.Order.IntermediateValue

/-!
# FLK1 — expansion keys that are flat at rest

Lane FLK1, criteria `FROZEN_CRITERIA.md` section 2 (F1-F5).
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
The cold component is cold dark energy.

* F1 / F1b: a key with m' = 0 at the rest point a that is stiffer at some theta_1 > a has m'' > 0 somewhere
  in (a, theta_1) (two mean value theorems), and on an open interval there if m'' is continuous.
* F2 / F2b / F5: TKS1's mode theorems with l_2 = m'' (theta_c) S^2 / (2K). These are algebra on TKS1's mode
  system; they do not derive that system on a moving background.
* F3: the power keys m_0 + c x^(2n+2): derivatives, flatness at rest, convex off rest.
* F4 / F4b: a continuous clock expansion running from >= theta_1 down to <= a passes through the band
  (intermediate value theorem), for a time interval of positive length if m'' is continuous.
-/

namespace FLK1

open Set

/-! ## F1 -/

/-- F1: m' = m1, m1' = m2 everywhere, m1 a = 0, a < theta_1, m a < m theta_1 ⟹ 0 < m2 at some theta_c in (a, theta_1). -/
theorem convex_point (m m1 m2 : ℝ → ℝ) (hm : ∀ x, HasDerivAt m (m1 x) x)
    (hm1 : ∀ x, HasDerivAt m1 (m2 x) x) {a θ1 : ℝ} (h0 : m1 a = 0) (ha : a < θ1)
    (hrise : m a < m θ1) : ∃ θc, a < θc ∧ θc < θ1 ∧ 0 < m2 θc := by
  -- first mean value theorem: m1 ξ = slope of m on [a, θ1] > 0
  obtain ⟨ξ, ⟨hξa, hξ1⟩, hξ⟩ := exists_hasDerivAt_eq_slope (f := m) (f' := m1) (hab := ha)
    (fun x _ => (hm x).continuousAt.continuousWithinAt) (fun x _ => hm x)
  have hslope : 0 < m1 ξ := by
    rw [hξ]; exact div_pos (by linarith) (by linarith)
  -- second mean value theorem: m2 θc = slope of m1 on [a, ξ] = m1 ξ / (ξ - a) > 0
  obtain ⟨θc, ⟨hca, hcξ⟩, hc⟩ := exists_hasDerivAt_eq_slope (f := m1) (f' := m2) (hab := hξa)
    (fun x _ => (hm1 x).continuousAt.continuousWithinAt) (fun x _ => hm1 x)
  refine ⟨θc, hca, by linarith, ?_⟩
  rw [hc, h0, sub_zero]
  exact div_pos hslope (by linarith)

/-- F1b: with m2 continuous as well, m2 > 0 on a whole open interval (p, q) inside (a, theta_1). -/
theorem convex_band (m m1 m2 : ℝ → ℝ) (hm : ∀ x, HasDerivAt m (m1 x) x)
    (hm1 : ∀ x, HasDerivAt m1 (m2 x) x) (hc : Continuous m2) {a θ1 : ℝ} (h0 : m1 a = 0)
    (ha : a < θ1) (hrise : m a < m θ1) :
    ∃ p q, a < p ∧ p < q ∧ q < θ1 ∧ ∀ θ, p < θ → θ < q → 0 < m2 θ := by
  obtain ⟨θc, hca, hc1, hpos⟩ := convex_point m m1 m2 hm hm1 h0 ha hrise
  have hev : ∀ᶠ y in nhds θc, 0 < m2 y := tendsto_const_nhds.eventually_lt hc.continuousAt hpos
  obtain ⟨ε, hε, hball⟩ := Metric.eventually_nhds_iff.1 hev
  set e := min ε (min (θc - a) (θ1 - θc)) with he
  have he0 : 0 < e := lt_min hε (lt_min (by linarith) (by linarith))
  have heε : e ≤ ε := min_le_left _ _
  have hea : e ≤ θc - a := le_trans (min_le_right _ _) (min_le_left _ _)
  have he1 : e ≤ θ1 - θc := le_trans (min_le_right _ _) (min_le_right _ _)
  refine ⟨θc - e / 2, θc + e / 2, by linarith, by linarith, by linarith, ?_⟩
  intro θ hp hq
  apply hball
  rw [Real.dist_eq, abs_lt]
  constructor <;> linarith

/-! ## F2, F2b, F5: TKS1's mode system at l_2 = m2 θc * S^2 / (2K) -/

/-- F2: in the band (0 < m2 θc) with K > 0, D > 0, Nb > 0, S ≠ 0 the growth rate is unbounded in k. -/
theorem band_rate_unbounded (m2 : ℝ → ℝ) (K D Nb S θc : ℝ) (hK : 0 < K) (hD : 0 < D) (hNb : 0 < Nb)
    (hS : S ≠ 0) (h2 : 0 < m2 θc) (M : ℝ) :
    ∃ k : ℝ, M < Real.sqrt (D * ((m2 θc * S ^ 2 / (2 * K)) * k ^ 2 - Nb)) := by
  have hS2 : 0 < S ^ 2 := lt_of_le_of_ne (sq_nonneg S) (Ne.symm (pow_ne_zero 2 hS))
  have hl : 0 < m2 θc * S ^ 2 / (2 * K) := div_pos (mul_pos h2 hS2) (by linarith)
  exact TKS1.layout_rate_unbounded D Nb (m2 θc * S ^ 2 / (2 * K)) hD hNb hl M

/-- F2b: in the band, every k with k^2 > Nb / l_2 carries TKS1's growing exponential pair. -/
theorem band_mode_grows (m2 : ℝ → ℝ) (K D Nb S θc k : ℝ) (hK : 0 < K) (hD : 0 < D) (hNb : 0 < Nb)
    (hS : S ≠ 0) (h2 : 0 < m2 θc) (hk : Nb / (m2 θc * S ^ 2 / (2 * K)) < k ^ 2) :
    let g := Real.sqrt (D * ((m2 θc * S ^ 2 / (2 * K)) * k ^ 2 - Nb))
    0 < g ∧ ∀ t : ℝ,
      HasDerivAt (fun s => Real.exp (g * s)) (D * ((g / D) * Real.exp (g * t))) t ∧
      HasDerivAt (fun s => (g / D) * Real.exp (g * s))
        (-(Nb - (m2 θc * S ^ 2 / (2 * K)) * k ^ 2) * Real.exp (g * t)) t := by
  have hS2 : 0 < S ^ 2 := lt_of_le_of_ne (sq_nonneg S) (Ne.symm (pow_ne_zero 2 hS))
  have hl : 0 < m2 θc * S ^ 2 / (2 * K) := div_pos (mul_pos h2 hS2) (by linarith)
  exact TKS1.layout_mode_grows D Nb (m2 θc * S ^ 2 / (2 * K)) k hD hNb hl hk

/-- F5: on a plateau (m2 θc = 0) the mode system is TKS1's bounded cos/sin pair: the key is inert. -/
theorem plateau_inert (m2 : ℝ → ℝ) (K D Nb S θc k : ℝ) (hD : 0 < D) (hNb : 0 < Nb)
    (h2 : m2 θc = 0) (t : ℝ) :
    let w := Real.sqrt (D * Nb)
    HasDerivAt (fun s => Real.cos (w * s)) (D * (-(w / D) * Real.sin (w * t))) t ∧
    HasDerivAt (fun s => -(w / D) * Real.sin (w * s))
      (-(Nb - (m2 θc * S ^ 2 / (2 * K)) * k ^ 2) * Real.cos (w * t)) t := by
  have hl : m2 θc * S ^ 2 / (2 * K) = 0 := by rw [h2]; simp
  exact TKS1.layout_stable_without_key D Nb (m2 θc * S ^ 2 / (2 * K)) k hD hNb hl t

/-! ## F3: power keys m_0 + c x^(2n+2) -/

/-- F3 (first derivative): d/dx (m_0 + c x^(2n+2)) = c (2n+2) x^(2n+1). -/
theorem power_key_deriv (n : ℕ) (m0 c x : ℝ) :
    HasDerivAt (fun y : ℝ => m0 + c * y ^ (2 * n + 2))
      (c * (2 * (n : ℝ) + 2) * x ^ (2 * n + 1)) x := by
  have h := ((hasDerivAt_pow (2 * n + 2) x).const_mul c).const_add m0
  have e : 2 * n + 2 - 1 = 2 * n + 1 := by omega
  rw [e] at h
  refine h.congr_deriv ?_
  push_cast
  ring

/-- F3 (second derivative): d/dx (c (2n+2) x^(2n+1)) = c (2n+2)(2n+1) x^(2n). -/
theorem power_key_deriv2 (n : ℕ) (c x : ℝ) :
    HasDerivAt (fun y : ℝ => c * (2 * (n : ℝ) + 2) * y ^ (2 * n + 1))
      (c * (2 * (n : ℝ) + 2) * (2 * (n : ℝ) + 1) * x ^ (2 * n)) x := by
  have h := (hasDerivAt_pow (2 * n + 1) x).const_mul (c * (2 * (n : ℝ) + 2))
  have e : 2 * n + 1 - 1 = 2 * n := by omega
  rw [e] at h
  refine h.congr_deriv ?_
  push_cast
  ring

/-- F3 (flat at rest): the first derivative vanishes at 0, and the second vanishes at 0 when 1 ≤ n. -/
theorem power_key_flat (n : ℕ) (c : ℝ) :
    c * (2 * (n : ℝ) + 2) * (0 : ℝ) ^ (2 * n + 1) = 0 ∧
    (1 ≤ n → c * (2 * (n : ℝ) + 2) * (2 * (n : ℝ) + 1) * (0 : ℝ) ^ (2 * n) = 0) := by
  refine ⟨by simp, fun hn => ?_⟩
  have : (2 * n) ≠ 0 := by omega
  simp [zero_pow this]

/-- F3 (convex off rest): for c > 0 the second derivative is positive at every x ≠ 0. -/
theorem power_key_convex_off_rest (n : ℕ) (c : ℝ) (hc : 0 < c) {x : ℝ} (hx : x ≠ 0) :
    0 < c * (2 * (n : ℝ) + 2) * (2 * (n : ℝ) + 1) * x ^ (2 * n) := by
  have hx2 : 0 < x ^ 2 := lt_of_le_of_ne (sq_nonneg x) (Ne.symm (pow_ne_zero 2 hx))
  have hp : 0 < x ^ (2 * n) := by rw [pow_mul]; exact pow_pos hx2 n
  have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
  have h1 : 0 < 2 * (n : ℝ) + 2 := by linarith
  have h2 : 0 < 2 * (n : ℝ) + 1 := by linarith
  exact mul_pos (mul_pos (mul_pos hc h1) h2) hp

/-! ## F4, F4b: a clock now at rest crossed the band -/

/-- F4: theta_e continuous on [t1, t2] from ≥ theta_1 down to ≤ a ⟹ at some interior time theta_e is in the band. -/
theorem held_zone_crossed_band (m m1 m2 : ℝ → ℝ) (hm : ∀ x, HasDerivAt m (m1 x) x)
    (hm1 : ∀ x, HasDerivAt m1 (m2 x) x) {a θ1 : ℝ} (h0 : m1 a = 0) (ha : a < θ1)
    (hrise : m a < m θ1) (θe : ℝ → ℝ) {t1 t2 : ℝ} (ht : t1 < t2)
    (hcont : ContinuousOn θe (Icc t1 t2)) (hstart : θ1 ≤ θe t1) (hend : θe t2 ≤ a) :
    ∃ t, t1 < t ∧ t < t2 ∧ 0 < m2 (θe t) := by
  obtain ⟨θc, hca, hc1, hpos⟩ := convex_point m m1 m2 hm hm1 h0 ha hrise
  have hmem : θc ∈ Icc (θe t2) (θe t1) := ⟨by linarith, by linarith⟩
  obtain ⟨t, ⟨htl, htr⟩, hθ⟩ := intermediate_value_Icc' ht.le hcont hmem
  have hne1 : t ≠ t1 := by rintro rfl; linarith
  have hne2 : t ≠ t2 := by rintro rfl; linarith
  exact ⟨t, lt_of_le_of_ne htl (Ne.symm hne1), lt_of_le_of_ne htr hne2, by rw [hθ]; exact hpos⟩

/-- F4b: with m2 continuous, the crossing lasts a time interval of positive length. -/
theorem held_zone_time_in_band (m m1 m2 : ℝ → ℝ) (hm : ∀ x, HasDerivAt m (m1 x) x)
    (hm1 : ∀ x, HasDerivAt m1 (m2 x) x) (hc : Continuous m2) {a θ1 : ℝ} (h0 : m1 a = 0)
    (ha : a < θ1) (hrise : m a < m θ1) (θe : ℝ → ℝ) {t1 t2 : ℝ} (ht : t1 < t2)
    (hcont : ContinuousOn θe (Icc t1 t2)) (hstart : θ1 ≤ θe t1) (hend : θe t2 ≤ a) :
    ∃ t δ, t1 < t ∧ t < t2 ∧ 0 < δ ∧ ∀ s ∈ Icc t1 t2, |s - t| < δ → 0 < m2 (θe s) := by
  obtain ⟨t, h1, h2, hpos⟩ :=
    held_zone_crossed_band m m1 m2 hm hm1 h0 ha hrise θe ht hcont hstart hend
  have htmem : t ∈ Icc t1 t2 := ⟨h1.le, h2.le⟩
  have hcw : ContinuousWithinAt (fun s => m2 (θe s)) (Icc t1 t2) t :=
    hc.continuousAt.comp_continuousWithinAt (hcont t htmem)
  have hev : ∀ᶠ s in nhdsWithin t (Icc t1 t2), 0 < m2 (θe s) :=
    tendsto_const_nhds.eventually_lt hcw hpos
  obtain ⟨δ, hδ, hsub⟩ := Metric.mem_nhdsWithin_iff.1 hev
  refine ⟨t, δ, h1, h2, hδ, fun s hs hst => ?_⟩
  have hball : s ∈ Metric.ball t δ := by rw [Metric.mem_ball, Real.dist_eq]; exact hst
  exact hsub ⟨hball, hs⟩

end FLK1

#print axioms FLK1.convex_point
#print axioms FLK1.convex_band
#print axioms FLK1.band_rate_unbounded
#print axioms FLK1.band_mode_grows
#print axioms FLK1.plateau_inert
#print axioms FLK1.power_key_deriv
#print axioms FLK1.power_key_deriv2
#print axioms FLK1.power_key_flat
#print axioms FLK1.power_key_convex_off_rest
#print axioms FLK1.held_zone_crossed_band
#print axioms FLK1.held_zone_time_in_band
