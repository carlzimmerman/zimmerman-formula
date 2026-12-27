/- Second reader: what follows for a whole disc, that no other balance exists, a dipole that the plane does not see, functions without slopes -/
import Mathlib
import TIDN_Shape
import TIDN_Mond
open Real Filter Topology Set MeasureTheory
namespace TIDN
noncomputable section

/-- the disc: sum of cos 2a over all stars inside the fixed circle rc is above zero -/
theorem on_a_fixed_disc {q rc : ℝ} (hq : 1 < q) (hr : 0 < rc) {dens : ℝ → ℝ} (cont : Continuous dens) (thins : StrictAntiOn dens (Ici 0)) :
    0 < ∫ r in (0 : ℝ)..rc, r * ∫ a in (0 : ℝ)..2 * π, dens (r * √((cos a / q) ^ 2 + sin a ^ 2)) * cos (2 * a) := by
  have c : Continuous fun r : ℝ => r * ∫ a in (0 : ℝ)..2 * π, dens (r * √((cos a / q) ^ 2 + sin a ^ 2)) * cos (2 * a) := by
    refine continuous_id.mul (intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' ?_ _ _)
    refine Continuous.mul (cont.comp ?_) ?_ <;> fun_prop
  exact intervalIntegral.intervalIntegral_pos_of_pos_on (c.intervalIntegrable _ _) (fun r h => mul_pos h.1 (on_a_fixed_circle hq h.1 cont thins)) hr

/-- the mean: divided by the number of stars inside the circle -/
theorem mean_on_a_fixed_disc {q rc : ℝ} (hq : 1 < q) (hr : 0 < rc) {dens : ℝ → ℝ} (cont : Continuous dens) (thins : StrictAntiOn dens (Ici 0)) (pos : ∀ R, 0 ≤ R → 0 < dens R) :
    0 < (∫ r in (0 : ℝ)..rc, r * ∫ a in (0 : ℝ)..2 * π, dens (r * √((cos a / q) ^ 2 + sin a ^ 2)) * cos (2 * a)) /
      ∫ r in (0 : ℝ)..rc, r * ∫ a in (0 : ℝ)..2 * π, dens (r * √((cos a / q) ^ 2 + sin a ^ 2)) := by
  refine div_pos (on_a_fixed_disc hq hr cont thins) ?_
  have c : Continuous fun r : ℝ => r * ∫ a in (0 : ℝ)..2 * π, dens (r * √((cos a / q) ^ 2 + sin a ^ 2)) := by
    refine continuous_id.mul (intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' ?_ _ _)
    exact cont.comp (by fun_prop)
  refine intervalIntegral.intervalIntegral_pos_of_pos_on (c.intervalIntegrable _ _) (fun r h => mul_pos h.1 ?_) hr
  have c1 : Continuous fun a : ℝ => dens (r * √((cos a / q) ^ 2 + sin a ^ 2)) := cont.comp (by fun_prop)
  exact intervalIntegral.intervalIntegral_pos_of_pos (c1.intervalIntegrable _ _) (fun a => pos _ (mul_nonneg h.1.le (Real.sqrt_nonneg _))) (by positivity)

/-- "and no others": every balance in the uneven pull IS a drawn-out copy of a balance in Newton's gravity -/
theorem no_others {GN L mue : ℝ} (hL : 0 < 1 + L) (hm : 0 < mue) {rho psi p : ℝ → ℝ → ℝ → ℝ} (b : Balance GN mue L rho psi p) :
    ∃ rho0 psi0 p0, Balance GN 1 0 rho0 psi0 p0 ∧ rho = drawnRho √(1 + L) rho0 ∧ psi = drawnPsi mue √(1 + L) psi0 ∧ p = drawnP mue √(1 + L) p0 := by
  have s0 := Real.sqrt_pos.2 hL
  set s := √(1 + L) with hs
  have back : ∀ x : ℝ, s * (s⁻¹ * x) = x := fun x => by field_simp
  have e1 : rho = drawnRho s (fun x y z => s * rho (s * x) y z) := by funext x y z; unfold drawnRho; simp only [back]; field_simp
  have e2 : psi = drawnPsi mue s (fun x y z => mue * s * psi (s * x) y z) := by funext x y z; unfold drawnPsi; simp only [back]; field_simp
  have e3 : p = drawnP mue s (fun x y z => mue * s ^ 2 * p (s * x) y z) := by funext x y z; unfold drawnP; simp only [back]; field_simp
  refine ⟨_, _, _, ?_, e1, e2, e3⟩
  rw [drawn_out hL hm, ← hs, ← e1, ← e2, ← e3]
  exact b

/-- `Balance` as written is met by a pressure without any slope: 1 where x is a ratio of whole numbers, 0 elsewhere, no stars, no depth -/
theorem balance_without_slopes (GN m l : ℝ) : ∃ p : ℝ → ℝ → ℝ → ℝ, (∀ y z x, ¬ ContinuousAt (fun x => p x y z) x) ∧ Balance GN m l (fun _ _ _ => 0) (fun _ _ _ => 0) p := by
  classical
  let f : ℝ → ℝ := fun x => if Irrational x then 0 else 1
  have nc : ∀ x, ¬ ContinuousAt f x := by
    intro x h
    have n : {t | dist (f t) (f x) < 1 / 2} ∈ 𝓝 x := Metric.continuousAt_iff'.1 h (1 / 2) (by norm_num)
    obtain ⟨u, hu, uo, ux⟩ := mem_nhds_iff.1 n
    obtain ⟨i, iu, hi⟩ := dense_irrational.inter_open_nonempty u uo ⟨x, ux⟩
    obtain ⟨r, ru, ⟨k, rfl⟩⟩ := (Rat.denseRange_cast (𝕜 := ℝ)).inter_open_nonempty u uo ⟨x, ux⟩
    have hi' : Irrational i := hi
    have f1 : f i = 0 := if_pos hi'
    have f2 : f (k : ℝ) = 1 := if_neg (Rat.not_irrational k)
    have d1 := hu iu
    have d2 := hu ru
    simp only [mem_setOf_eq, Real.dist_eq, f1, f2] at d1 d2
    rw [abs_lt] at d1 d2
    linarith [d1.1, d1.2, d2.1, d2.2]
  refine ⟨fun x _ _ => f x, fun _ _ x => nc x, ?_⟩
  constructor <;> intro x y z
  · simp [dx, dy, dz]
  · have : dx (fun x _ _ => f x) x y z = 0 := deriv_zero_of_not_differentiableAt fun h => nc x h.continuousAt
    rw [this]; simp [dx]
  · simp [dy]
  · simp [dz]

/-- a depth that is a saddle, no stars, an even pressure: `Balance` asks neither for stars nor for an end of the cluster, so it does not by itself make anything round -/
theorem empty_saddle : Balance 1 1 0 (fun _ _ _ => 0) (fun x y _ => x ^ 2 - y ^ 2) (fun _ _ _ => 1) := by
  constructor <;> intro x y z <;> simp [dx, dy, dz]
end
end TIDN
#print axioms TIDN.on_a_fixed_disc
#print axioms TIDN.mean_on_a_fixed_disc
#print axioms TIDN.no_others
#print axioms TIDN.balance_without_slopes
#print axioms TIDN.empty_saddle
