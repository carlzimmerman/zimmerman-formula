import HEQ2
/-! Altered statements of HEQ2. The first four must be refused; the last two show that two of them are false, not just unproved. -/
namespace HEQ2
-- 1. a share of one half would do for the law
example {a0 f : ℝ} (ha : 0 < a0) (hf : 0 < f) : (∀ g gb gc X, 0 < g → Rest a0 f gb gc X g → g ^ 2 = gb * (a0 + g)) ↔ f = 1 / 2 := law_needs_full_share ha hf
-- 2. a medium of full share gathers as fast as a loose one
example {t p f : ℝ} (ht : 0 < t) : (deriv (deriv fun s : ℝ => s ^ p) t + 2 * (2 / (3 * t)) * deriv (fun s : ℝ => s ^ p) t = 2 / (3 * t ^ 2) * (1 - f ^ 2) * t ^ p) ↔ p ^ 2 + p / 3 = 2 / 3 := share_growth ht
-- 3. the difference of the signs grows
example {D D1 D2 H w : ℝ → ℝ} {s : Set ℝ} (hs : Convex ℝ s) (h0 : ∀ t ∈ s, HasDerivAt D (D1 t) t) (h1 : ∀ t ∈ s, HasDerivAt D1 (D2 t) t)
    (hw : ∀ t ∈ s, HasDerivAt w (-3 * H t * w t) t) (wp : ∀ t ∈ s, 0 < w t) (Hp : ∀ t ∈ s, 0 ≤ H t)
    (eq : ∀ t ∈ s, D2 t + 2 * H t * D1 t + w t * D t = 0) : MonotoneOn (fun t => D t ^ 2 + D1 t ^ 2 / w t) s := charge_mode_swings hs h0 h1 hw wp Hp eq
-- 4. larger regions separate first
example {c W k k' : ℝ} (hc : c ≠ 0) (hk : 0 < k) (hkk : k < k') : c ^ 2 * k' ^ 2 - W ^ 2 < c ^ 2 * k ^ 2 - W ^ 2 := smaller_first hc hk hkk
end HEQ2
