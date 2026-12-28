import LCC21_World6
import LCC21_Allowed
/-! THE WORLD, written out: it is as smooth as a motion must be, its sides are glued, and the general theorem applies: the action allows it. -/
set_option linter.unusedSectionVars false
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21.World
open LCC1 LCC3
open Real (sin cos exp)

lemma int_cd {f : ℝ → ℝ} (cf : Continuous f) : ContDiff ℝ 1 fun x => ∫ t in (0 : ℝ)..x, f t := by
  have d : ∀ x, HasDerivAt (fun x => ∫ t in (0 : ℝ)..x, f t) (f x) x := fun x => intervalIntegral.integral_hasDerivAt_right (cf.intervalIntegrable _ _) (cf.stronglyMeasurableAtFilter _ _) cf.continuousAt
  rw [contDiff_one_iff_deriv]; exact ⟨fun x => (d x).differentiableAt, by rw [show deriv (fun x => ∫ t in (0 : ℝ)..x, f t) = f from funext fun x => (d x).deriv]; exact cf⟩

section
variable {c : Par} {om : ℝ} (h0 : 0 < om) (h1 : om ≤ 1 / 1000)
include h0 h1
theorem good : Good (sheet c om) (1 / 2) (2 * Real.pi) := by
  have L := Ln_pos (c := c) h0
  have n2 : ContDiff ℝ 2 (NN om) := (cNN om).of_le (by norm_num)
  have n1 : ContDiff ℝ 1 (NN om) := (cNN om).of_le (by norm_num)
  have l1 : ContDiff ℝ 1 (ll c om) := (cll c h0 h1).of_le (by norm_num)
  have b1 : ContDiff ℝ 1 (bb om) := (cbb h0 h1).of_le (by norm_num)
  have v : ∀ x, NN om x * ll c om x * bb om x ^ 2 ≠ 0 := fun x => mul_ne_zero (mul_ne_zero (NN_pos h0 x).ne' (ll_pos c h0 h1 x).ne') (pow_ne_zero 2 (bb_pos h0 x).ne')
  have w1 : ContDiff ℝ 1 fun x => NN om x * ll c om x * bb om x ^ 2 := (n1.mul l1).mul (b1.pow 2)
  have fl : ContDiff ℝ 1 fun x => -(kf c om x / (4 * Real.pi * c.G * Ln c om ^ 2 * ll c om x)) := ((ckf c h0 h1).div (contDiff_const.mul l1) fun x => mul_ne_zero (by have := c.hG; have := Real.pi_pos; positivity) (ll_pos c h0 h1 x).ne').neg
  refine ⟨contDiff_const.mul n2, contDiff_const.mul (cEE c h0 h1), contDiff_const.mul ((cbb h0 h1).pow 2), ?_, ?_, fl.continuous, fl, ?_, ?_, fun x => ?_, fun x => ?_, fun x => ?_⟩
  · exact (contDiff_const.sub ((cRR c).of_le (by norm_num))).div n1 fun x => (NN_pos h0 x).ne'
  · exact contDiff_const.div n1 fun x => (NN_pos h0 x).ne'
  · exact (int_cd (k_gz h0 h1)).div w1 v
  · exact (int_cd (k_gx h0 h1)).div w1 v
  · exact ⟨mul_pos L (NN_pos h0 x), mul_pos (pow_pos L 2) (EE_pos c h0 h1 x), mul_pos (pow_pos L 2) (pow_pos (bb_pos h0 x) 2)⟩
  · show Ln c om ^ 2 * bb om x ^ 2 * (1 / 2) ^ 2 < (Ln c om * NN om x) ^ 2
    have := mul_pos (pow_pos L 2) (root_pos h0 h1 x); nlinarith
  · obtain ⟨_, _, p0, p1, p2, pH, pN, pp, pq, pb, pT, pU⟩ := per_all (om := om) x
    obtain ⟨e, _, l, r, r1, _, _, k, _⟩ := per_c (c := c) (om := om) x
    have z := int_per (k_gz (c := c) h0 h1) (fun x => by unfold gz; rw [(per_c x).2.2.1, (per_all x).2.2.2.2.2.2.2.2.2.1, (per_c x).2.2.2.1]) (sum_gz h0 h1) x
    have z' := int_per (k_gx (c := c) h0 h1) (fun x => by unfold gx; rw [(per_c x).2.2.1, (per_all x).2.2.2.2.2.2.2.2.2.1, (per_c x).2.2.2.2.1]) (sum_gx h0 h1) x
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
    · show Ln c om * NN om (x + 2 * Real.pi) = Ln c om * NN om x; rw [pN]
    · show Ln c om ^ 2 * EE c om (x + 2 * Real.pi) = Ln c om ^ 2 * EE c om x; rw [e]
    · show Ln c om ^ 2 * bb om (x + 2 * Real.pi) ^ 2 = Ln c om ^ 2 * bb om x ^ 2; rw [pb]
    · show (Y0 c om - RR c om (x + 2 * Real.pi)) / NN om (x + 2 * Real.pi) = (Y0 c om - RR c om x) / NN om x; rw [r, pN]
    · show -(r0 c + Y0 c om) / NN om (x + 2 * Real.pi) = -(r0 c + Y0 c om) / NN om x; rw [pN]
    · show -(kf c om (x + 2 * Real.pi) / (4 * Real.pi * c.G * Ln c om ^ 2 * ll c om (x + 2 * Real.pi))) = -(kf c om x / (4 * Real.pi * c.G * Ln c om ^ 2 * ll c om x)); rw [k, l]
    · show -(kf c om (x + 2 * Real.pi) / (4 * Real.pi * c.G * Ln c om ^ 2 * ll c om (x + 2 * Real.pi))) = -(kf c om x / (4 * Real.pi * c.G * Ln c om ^ 2 * ll c om x)); rw [k, l]
    · show (∫ t in (0 : ℝ)..(x + 2 * Real.pi), gz c om t) / (NN om (x + 2 * Real.pi) * ll c om (x + 2 * Real.pi) * bb om (x + 2 * Real.pi) ^ 2) = (∫ t in (0 : ℝ)..x, gz c om t) / (NN om x * ll c om x * bb om x ^ 2); rw [z, pN, l, pb]
    · show (∫ t in (0 : ℝ)..(x + 2 * Real.pi), gx c om t) / (NN om (x + 2 * Real.pi) * ll c om (x + 2 * Real.pi) * bb om (x + 2 * Real.pi) ^ 2) = (∫ t in (0 : ℝ)..x, gx c om t) / (NN om x * ll c om x * bb om x ^ 2); rw [z', pN, l, pb]
omit h0 h1 in
lemma law_smooth : ContDiff ℝ 1 (law c om).thr := by
  show ContDiff ℝ 1 fun m => c.D0 * exp (tau c om * (m - m1 c om) / c.D0); fun_prop
end
end LCC21.World
