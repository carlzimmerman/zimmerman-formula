/- The proofs of the true statements offered to altered ones: every one of these must be REFUSED (exit 1, one error each). That the altered statements are false is proved in OCLN_False. -/
import OCLN_Cluster
import OCLN_Paper
open Real MeasureTheory Set Filter Topology
namespace OCLN
theorem mut_1 {a : ℝ} (ha : 0 < a) (GM : ℝ) : widthSq (shell a) (gN GM (inside a)) = π * GM / (96 * a) := newton_width ha GM
theorem mut_2 {m n : ℝ → ℝ} (L : Layout m n) {GM a0 : ℝ} (hG : 0 < GM) (h0 : 0 < a0) : widthSq n (fun r => √(a0 * gN GM m r)) = 1 / 3 * √(GM * a0) := deep_width L hG h0
theorem mut_3 {a R : ℝ} (ha : 0 < a) (hR : 0 < R) : R ^ 2 / (a ^ 2 + R ^ 2) = 1 / 2 ↔ R = 2 * a := half_on_the_sky ha hR
theorem mut_4 {a0 x : ℝ} (ha : 0 < a0) (hx : 0 < x) : 2 * √(a0 * x) ≤ law a0 x := (law_between ha hx).1
theorem mut_5 {a0 x : ℝ} (ha : 0 < a0) (hx : 0 < x) : law a0 x ≤ √(a0 * x) := (law_between ha hx).2
theorem mut_6 {s c r : ℝ} (hs : 0 < s) (hr : 0 < r) (h : 1 / r ^ 2 = 1 / s ^ 2 + 1 / c ^ 2) : (∫ p : ℝ × ℝ, bell s p.1 p.2 * bell c p.1 p.2) / (∫ p : ℝ × ℝ, bell s p.1 p.2) = r / s := kept_share hs hr h
theorem mut_7 {A kN kR M R : ℝ} (h1 : 0 < kN) (h2 : 0 < kR) (hM : 0 < M) (hR : 0 < R) : log (kN * M ^ (1 / 2 : ℝ) * R ^ (-(1 / 2) : ℝ)) + A * (log (kR * M ^ (1 / 4 : ℝ)) - log (kN * M ^ (1 / 2 : ℝ) * R ^ (-(1 / 2) : ℝ))) = (1 - A) * log kN + A * log kR + (1 / 2 - A / 4) * log M - A / 2 * log R := strength_slopes h1 h2 hM hR
theorem mut_8 {s GM R : ℝ} (hG : 0 < GM) (hR : 0 < R) : gobs s R = 3 * s ^ 2 * √(2 / GM) * gbar GM R := size_on_both_axes hG hR
theorem mut_9 {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {u V v n : E} {D : ℝ} (hu : inner ℝ u n = 0) (hV : inner ℝ V u = 0) : inner ℝ (onSky u (V + v) D) n = inner ℝ v n / D := across_part hu hV
theorem mut_10 {s GM R : ℝ} (hR : 0 < R) : gobs s R = gbar GM R ↔ s ^ 2 = GM / (3 * R) := report_newton hR
end OCLN
