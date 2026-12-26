/- The proofs of the true statements offered to altered ones: every one of these must be REFUSED (exit 1, one error each). That the altered statements are false is proved in CIRN_False. -/
import CIRN_Disc
import CIRN_Motion
import CIRN_Normal
import CIRN_Paper
open Real MeasureTheory Set ProbabilityTheory
namespace CIRN
theorem mut_1 {n z r s : Fin 3 → ℝ} {om om' c : ℝ} (h : 0 < om) (h' : om' ≠ 0) (hc : 0 < c) (hs : onSky n s = -c • onSky n r) (hr : los n z r om ≠ 0) : los n z r om * los n z s om' < 0 := opposite_against h h' hc hs hr
theorem mut_2 {x y : ℂ} (hx : x ≠ 0) (hy : y ≠ 0) : chance (fun psi => side x psi * side y psi < 0) = 1 - off x y / 90 := turned_pair_degrees hx hy
theorem mut_3 {x : ℂ} (hx : x ≠ 0) {v : ℝ} (hv : v ≠ 0) : chance (fun psi => side x psi * v < 0) = 1 := mixed_pair hx hv
theorem mut_4 {v1 v2 w lo : ℝ} (hw : |w| ≤ 2 * lo) (h1 : lo < |v1 - w|) (h2 : lo < |v2 - w|) : (v1 - w) * (v2 - w) < 0 ↔ v1 * v2 < 0 := no_turning_round hw h1 h2
theorem mut_5 (nu mu : Measure ℝ) [IsProbabilityMeasure nu] [IsProbabilityMeasure mu] {lo hi : ℝ} (h : 0 ≤ lo) (hc : (nu.prod (mu.prod mu)).real (Counted lo hi) ≠ 0) : 1 / 2 ≤ shareOf (nu.prod (mu.prod mu)) (Counted lo hi) Against := own_motion_lowers nu mu h hc
theorem mut_6 {s : ℝ} (hs : 0 < s) (f : ℝ) : (Measure.pi fun _ : Fin 3 => gaussianReal 0 1).real {g | 0 < (s * g 0 - f * s * g 2) * (s * g 1 - f * s * g 2)} = 1 / 2 + arcsin f / π := moving_galaxy hs f
theorem mut_7 {S : Type*} [MeasurableSpace S] (m : Measure S) [IsProbabilityMeasure m] (onDisc : Set S) (h : m.real onDisc = 1 / 2) : (m.prod m).real (onDisc ×ˢ onDisc) = 1 / 2 := half_gives_a_quarter m onDisc h
theorem mut_8 (F h : ℝ) : D (someGalaxies F h) = 1 / 2 * F := D_some_galaxies F h
theorem mut_9 {p F : ℝ} (hp : 0 ≤ p) (hF : 0 ≤ F) (h h' : ℝ) : D (partOfSatellites p h) = D (someGalaxies F h') ↔ p = F := part_is_the_root hp hF h h'
theorem mut_10 {s s0 s1 F : ℝ} (h : s1 ≠ s0) : s = F * s1 + (1 - F) * s0 ↔ F = s / s1 := limit_read_off h
theorem mut_11 : 0.0025 < ∑ k ∈ Finset.range 6, (Nat.choose 12 k : ℝ) * 0.87 ^ k * 0.13 ^ (12 - k) := five_of_twelve.1
theorem mut_12 : 0.105 < √(0.27 ^ 2 - 0.16 ^ 2) ∧ √(0.27 ^ 2 - 0.16 ^ 2) < 0.115 := core_taken_out.1
theorem mut_13 : StrictAntiOn limitPrinted (Ioi 0) := printed_rises
theorem mut_14 {S T : Type*} [MeasurableSpace S] [MeasurableSpace T] (m : Measure S) [IsProbabilityMeasure m] {onDisc : Set S} (hS : MeasurableSet onDisc) (full rest : Measure T) {p : ℝ} (h : m.real onDisc = p) : partLaw m onDisc full rest = someLaw p full rest := part_like_some m hS full rest h
end CIRN
