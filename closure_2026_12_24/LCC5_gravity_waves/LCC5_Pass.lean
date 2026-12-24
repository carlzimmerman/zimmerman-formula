import LCC5_Packet
/-! What the wave equation says of a packet p0(t) F(n x - c(t)) + p1(t) F'(n x - c(t)): one number for each slope of F. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2
open LCC3 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5
open LCC4 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5

section
variable {n : Space} {T : Set ℝ} {a c v p0 p1 P0 P1 P2 R0 R1 R2 F : ℝ → ℝ} (hO : IsOpen T) (hn : ‖n‖ = 1) (cc : Cn T c) (c0 : Cn T p0) (c1 : Cn T p1) (hF : ContDiff ℝ ∞ F) (dc : Sl T c v)
  (d0 : Sl T p0 P0) (d1 : ∀ t ∈ T, HasDerivAt p1 (P1 t + p0 t * v t) t) (d2 : ∀ t ∈ T, P2 t = -(p1 t * v t)) (e0 : Sl T P0 R0) (e1 : Sl T P1 R1) (e2 : Sl T P2 R2)
include hO hn cc c0 c1 hF dc d0 d1 d2 e0 e1 e2

lemma pair2_ring {e : Event} (he : e 0 ∈ T) : D 0 (D 0 (pair2 n c p0 p1 F)) e + 3 * hub a (e 0) * D 0 (pair2 n c p0 p1 F) e - lap (pair2 n c p0 p1 F) e / a (e 0) ^ 2 =
    (R0 (e 0) + 3 * hub a (e 0) * P0 (e 0)) * F (spotc n c e) + (R1 (e 0) - P0 (e 0) * v (e 0) + 3 * hub a (e 0) * P1 (e 0)) * deriv F (spotc n c e) +
    (R2 (e 0) - P1 (e 0) * v (e 0) + 3 * hub a (e 0) * P2 (e 0) - p0 (e 0) / a (e 0) ^ 2) * deriv (deriv F) (spotc n c e) +
    (-(P2 (e 0) * v (e 0)) - p1 (e 0) / a (e 0) ^ 2) * deriv (deriv (deriv F)) (spotc n c e) := by
  obtain ⟨f1, g0⟩ := shape hF
  obtain ⟨f2, g1⟩ := shape f1
  obtain ⟨f3, g2⟩ := shape f2
  have one : ∀ z : Event, z 0 ∈ T → D 0 (pair2 n c p0 p1 F) z = pk n c P0 F z + (pk n c P1 (deriv F) z + pk n c P2 (deriv (deriv F)) z) := fun z hz => by
    rw [pair2_t hO cc c0 c1 hF hz]
    simp only [pk, (d0 _ hz).deriv, (d1 _ hz).deriv, (dc _ hz).deriv, d2 _ hz]; ring
  have near : D 0 (pair2 n c p0 p1 F) =ᶠ[𝓝 e] fun z => pk n c P0 F z + (pk n c P1 (deriv F) z + pk n c P2 (deriv (deriv F)) z) := by filter_upwards [(slab hO).mem_nhds he] with z hz using one z hz
  have b0 := pk_diff (n := n) dc e0 g0 he
  have b1 := pk_diff (n := n) dc e1 g1 he
  have b2 := pk_diff (n := n) dc e2 g2 he
  rw [D_near near, D_plus b0 (b1.fun_add b2), D_plus b1 b2, pk_t dc e0 g0 he, pk_t dc e1 g1 he, pk_t dc e2 g2 he, one e he, pair2_lap hO cc c0 c1 hF hn he]
  simp only [pair2, pk]; ring
end

section
variable {k : ℕ} {w : Law} {M m f : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {n : Space} {E : Fin 3 → Fin 3 → ℝ} {c p0 p1 F : ℝ → ℝ}
lemma pair2_cross (cc : Cn T c) (c0 : Cn T p0) (c1 : Cn T p1) (hF : ContDiff ℝ ∞ F) (hE : Plain n E) : Cross T fun e i j => pair2 n c p0 p1 F e * E i j :=
  plain_cross hE (fun _ he => pair2_cd cc c0 c1 hF he) (pair2 n c p0 p1 (deriv F)) fun _ he i => pair2_x cc c0 c1 hF he i

/-- a packet for which all four numbers are zero is allowed -/
lemma pair2_pass (H : Home w M m f T a nu mu) {v P0 P1 P2 R0 R1 R2 : ℝ → ℝ} (hn : ‖n‖ = 1) (hE : Plain n E) (cc : Cn T c) (c0 : Cn T p0) (c1 : Cn T p1) (hF : ContDiff ℝ ∞ F) (dc : Sl T c v)
    (d0 : Sl T p0 P0) (d1 : ∀ t ∈ T, HasDerivAt p1 (P1 t + p0 t * v t) t) (d2 : ∀ t ∈ T, P2 t = -(p1 t * v t)) (e0 : Sl T P0 R0) (e1 : Sl T P1 R1) (e2 : Sl T P2 R2)
    (z : ∀ t ∈ T, R0 t + 3 * hub a t * P0 t = 0 ∧ R1 t - P0 t * v t + 3 * hub a t * P1 t = 0 ∧ R2 t - P1 t * v t + 3 * hub a t * P2 t - p0 t / a t ^ 2 = 0 ∧ -(P2 t * v t) - p1 t / a t ^ 2 = 0) :
    Cross T (fun e i j => pair2 n c p0 p1 F e * E i j) ∧ Allows w (spread M m f) T (sway (cosmos k a nu mu) a (calm k) fun e i j => pair2 n c p0 p1 F e * E i j) := by
  have C := pair2_cross cc c0 c1 hF hE
  refine ⟨C, (solo H C).2 ((plain_waves H.op fun _ he => pair2_cd cc c0 c1 hF he).2 fun e he i j => ?_)⟩
  obtain ⟨z0, z1, z2, z3⟩ := z _ he
  rw [pair2_ring H.op hn cc c0 c1 hF dc d0 d1 d2 e0 e1 e2 he, z0, z1, z2, z3]; ring
end
end LCC5
