import HEQ3
/-! Altered statements of HEQ3: all four must be refused. -/
namespace HEQ3
open Real Set MeasureTheory
-- 1. the end condition falls with the push
example : StrictAntiOn p (Ici 0) := p_strict
-- 2. a bounded cost may bend upward everywhere
example {K : ℝ → ℝ} (d : Differentiable ℝ K) (d1 : Differentiable ℝ (deriv K)) (k0 : K 0 = 0) {x B : ℝ} (hx : 0 < x) (kx : 0 < K x) (hB : ∀ y, 0 ≤ y → K y ≤ B) :
    ∃ y, 0 < y ∧ 0 < deriv (deriv K) y := plateau_must_bend d d1 k0 hx kx hB
-- 3. zero push lowers J when it is left
example {X : Type*} [MeasurableSpace X] (m : Measure X) {P rho xi : X → ℝ} {b r : ℝ} (hP : ∀ x, 0 ≤ P x) (h0 : ∀ x, 0 ≤ rho x) (hr : ∀ x, rho x ≤ r) (rp : 0 < r)
    (small : ∀ x, |xi x| < b / r) (size : 0 < m {x | xi x ≠ 0}) (fin : Integrable (fun x => P x + {x | xi x ≠ 0}.indicator (fun _ => b) x + rho x * xi x) m) :
    ∫ x, (P x + {x | xi x ≠ 0}.indicator (fun _ => b) x + rho x * xi x) ∂m < 0 := zero_rests m hP h0 hr rp small size fin
-- 4. waves in the bent part swing
example {K2 A c k w2 : ℝ} (hc : 0 < c) (hk : 0 < k) (h : K2 + A * k ^ 2 < 0) (e : w2 * (K2 + A * k ^ 2) = c * k ^ 2) : 0 < w2 := bent_waves_grow hc hk h e
end HEQ3
