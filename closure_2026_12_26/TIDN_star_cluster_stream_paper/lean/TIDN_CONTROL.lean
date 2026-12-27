/- The lines of TIDN_MUTATE with the right words put back: every one must pass. So what is refused there is refused for the altered word alone. -/
import Mathlib
import TIDN_Tide
import TIDN_Law
import TIDN_Seen
import TIDN_Shape
import TIDN_Mond
open Real Filter Topology Set MeasureTheory
namespace TIDN
theorem right_1 {V : ℝ → ℝ} {R0 V' nu2 f : ℝ} (h : 0 < R0) (hV : HasDerivAt V V' R0) (poisson : deriv (fun R => R * (V R ^ 2 / R)) R0 / R0 + nu2 = f) : nu2 = f + 2 * (oortA (V R0) V' R0 ^ 2 - oortB (V R0) V' R0 ^ 2) := squeeze h hV poisson
theorem right_2 {V : ℝ → ℝ} {R0 V' : ℝ} (h : 0 < R0) (hV : HasDerivAt V V' R0) : HasFDerivAt (tide V R0) (((4 * oortA (V R0) V' R0 * (oortA (V R0) V' R0 - oortB (V R0) V' R0)) • ContinuousLinearMap.fst ℝ ℝ ℝ).prod 0) (0, 0) := stretch h hV
theorem right_3 {k P x y z u v w : ℝ → ℝ} (p : Path 1 0 0 k x y z u v w) (hP : ∀ t, HasDerivAt P (k (x t ^ 2 + y t ^ 2 + z t ^ 2) / 2) (x t ^ 2 + y t ^ 2 + z t ^ 2)) (inside : x 0 ^ 2 + y 0 ^ 2 + z 0 ^ 2 < 2 ^ 2) (low : energy 1 0 P x y z u v w 0 < P (2 ^ 2) - 1 * 2 ^ 2 / 2) (t : ℝ) : x t ^ 2 + y t ^ 2 + z t ^ 2 < 2 ^ 2 := held p zero_le_one le_rfl hP inside low t
theorem right_4 {a0 GM T rN r : ℝ} (ha : 0 < a0) (hT : 0 < T) (h : IsTidalRadius GM T rN) (hr : 0 < r) : Law a0 (GM / r ^ 2) (T * r) ↔ r ^ 4 = rN ^ 3 * (r + a0 / T) := (laws_door ha hT h hr).1
theorem right_5 {GM T rN y : ℝ} (hG : 0 < GM) (h : IsTidalRadius GM T rN) (hy : 0 < y) : PN GM (y ^ 2) = PN GM (rN ^ 2) - T * rN ^ 2 / 2 ↔ y = 2 / 3 * rN := (last_surface hG h).1 y hy
theorem right_6 {ι : Type*} {S : Finset ι} {l v : ι → ℝ → ℝ} {t : ℝ} (hv : ∀ i ∈ S, HasDerivAt (l i) (v i t) t) (h0 : 0 < together S (fun i => l i t) (fun i => l i t)) : HasDerivAt (fun t => log √(together S (fun i => l i t) (fun i => l i t))) (lineSlope S (fun i => l i t) (fun i => v i t)) t := slope_is_growth hv h0
theorem right_7 {ι : Type*} {S : Finset ι} (x y u v : ι → ℝ) (W f : ℝ) : lineSlope S (fun i => x i * cos f + y i * sin f) (fun i => (u i - W * y i) * cos f + (v i + W * x i) * sin f) = lineSlope S (fun i => x i * cos f + y i * sin f) (fun i => u i * cos f + v i * sin f) + W * ((together S x x - together S y y) / 2 * sin (2 * f) - together S x y * cos (2 * f)) / together S (fun i => x i * cos f + y i * sin f) (fun i => x i * cos f + y i * sin f) := two_frames x y u v W f
theorem right_8 (A B f s : ℝ) : (-(A - B) * (s * sin f)) * cos f + (-(A + B) * (s * cos f)) * sin f = s * (-A * sin (2 * f)) := field_stars_seen A B f s
theorem right_9 {q : ℝ} (hq : 0 < q) : (2 * π)⁻¹ * ∫ t in (0 : ℝ)..2 * π, cos2a q t = (q - 1) / (q + 1) := mean_cos2a hq
theorem right_10 {GM mue L x y z : ℝ} (hL : 0 < 1 + L) (off : x ≠ 0 ∨ y ≠ 0 ∨ z ≠ 0) : (1 + L) * dx (dx (depthBM GM mue L)) x y z + dy (dy (depthBM GM mue L)) x y z + dz (dz (depthBM GM mue L)) x y z = 0 := by have h := depthBM_solves (GM := GM) (mue := mue) hL off; exact h
theorem right_11 {GN L mue : ℝ} (hL : 0 < 1 + L) (hm : 0 < mue) {rho psi p : ℝ → ℝ → ℝ → ℝ} : Balance GN 1 0 rho psi p ↔ Balance GN mue L (drawnRho √(1 + L) rho) (drawnPsi mue √(1 + L) psi) (drawnP mue √(1 + L) p) := by have h := drawn_out (GN := GN) hL hm (rho := rho) (psi := psi) (p := p); exact h
theorem right_12 {GM nue K r : ℝ} (hr : 0 < r) : dy (depthM GM nue K) 0 r 0 = nue * GM / r ^ 2 * (1 + K / 2) := (pulls_M hr).2.1
theorem right_13 {q : ℝ} (hq : 0 < q) : 0 < ringQ q ↔ 1 < q := (Q_tells hq).1
theorem right_14 {GM nue K c : ℝ} (hc : 0 < c) : ∫ r in Ioi (0 : ℝ), 2 * π * r * dx (depthM GM nue K) c r 0 = nue * (1 + K) * (2 * π * GM) := (depthM_mass hc).1
theorem right_15 {q r : ℝ} (hq : 1 < q) (hr : 0 < r) {dens : ℝ → ℝ} (cont : Continuous dens) (thins : StrictAntiOn dens (Ici 0)) : 0 < ∫ a in (0 : ℝ)..2 * π, dens (r * √((cos a / q) ^ 2 + sin a ^ 2)) * cos (2 * a) := on_a_fixed_circle hq hr cont thins
theorem right_16 {q rc : ℝ} (hq : 1 < q) (hr : 0 < rc) {dens : ℝ → ℝ} (cont : Continuous dens) (thins : StrictAntiOn dens (Ici 0)) : 0 < ∫ r in (0 : ℝ)..rc, r * ∫ a in (0 : ℝ)..2 * π, dens (r * √((cos a / q) ^ 2 + sin a ^ 2)) * cos (2 * a) := on_a_fixed_disc hq hr cont thins
theorem right_17 {n2 rN : ℝ} (hn : 0 ≤ n2) (h : IsTidalRadius (GMsun 250) Tsun rN) {x y z u v w : ℝ → ℝ} {t : ℝ} (at_half : x t ^ 2 + y t ^ 2 + z t ^ 2 = (rN / 2) ^ 2) (fast : 0.4 ^ 2 ≤ u t ^ 2 + v t ^ 2 + w t ^ 2) : PN (GMsun 250) (rN ^ 2) - Tsun * rN ^ 2 / 2 ≤ energy Tsun n2 (PN (GMsun 250)) x y z u v w t := newton_lets_go_250 hn h at_half fast
theorem right_18 {GN L mue : ℝ} (hL : 0 < 1 + L) (hm : 0 < mue) {rho psi p : ℝ → ℝ → ℝ → ℝ} (b : Balance GN mue L rho psi p) : ∃ rho0 psi0 p0, Balance GN 1 0 rho0 psi0 p0 ∧ rho = drawnRho √(1 + L) rho0 ∧ psi = drawnPsi mue √(1 + L) psi0 ∧ p = drawnP mue √(1 + L) p0 := no_others hL hm b
end TIDN
