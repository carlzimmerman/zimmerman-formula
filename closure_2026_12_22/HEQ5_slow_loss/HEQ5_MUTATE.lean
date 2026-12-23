import HEQ5
/-! Altered statements of HEQ5: all four must be refused. -/
namespace HEQ5
open Finset
variable {ι : Type*}
-- 1. the loss feeds energy in
example {s : Finset ι} {m v : ι → ℝ} (tau : ℝ) (hm : ∑ i ∈ s, m i ≠ 0) :
    ∑ i ∈ s, m i * v i * (-(v i - common s m v) / tau) = (∑ i ∈ s, m i * (v i - common s m v) ^ 2) / tau := loss_rate tau hm
-- 2. no energy is lost only when every stream stands still
example {s : Finset ι} {m v : ι → ℝ} (pos : ∀ i ∈ s, 0 < m i) :
    ∑ i ∈ s, m i * (v i - common s m v) ^ 2 = 0 ↔ ∀ i ∈ s, v i = 0 := no_loss_iff_together pos
-- 3. relative motion dies half as fast
example {w : ℝ → ℝ} {tau : ℝ} (h : ∀ t, HasDerivAt w (-(w t) / tau) t) (t : ℝ) : w t = w 0 * Real.exp (-t / (2 * tau)) := relative_motion_dies h t
-- 4. the energy of a shell rises
example {x v U dU : ℝ → ℝ} {tau : ℝ} (hx : ∀ t, HasDerivAt x (v t) t) (hv : ∀ t, HasDerivAt v (-(dU (x t)) - v t / tau) t)
    (hU : ∀ r, HasDerivAt U (dU r) r) (t : ℝ) : HasDerivAt (fun t => v t ^ 2 / 2 + U (x t)) (v t ^ 2 / tau) t := energy_falls hx hv hU t
end HEQ5
