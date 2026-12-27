/-
TIDN_Seen: what the slopes and the shapes of the paper TIDN measure (sections 2 and 3).
Certifies the mathematics, not the physics, no measurement and no verdict. The line is the plain line of least squares, every star with the same weight. Speeds along the sky are those left after the cluster's own motion is taken out.
f is the angle of the direction l (along the sky, in the plane of the disc) from the line that runs from the Galaxy's centre through the cluster; x runs along that line, y along the turning.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED.
-/
import Mathlib
import TIDN_Tide
open Real Filter Topology Set
namespace TIDN
noncomputable section

/-! ### The slope of speed with place -/
variable {ι : Type*}
/-- the middle of the numbers `a` of the stars in S -/
def mid (S : Finset ι) (a : ι → ℝ) : ℝ := (∑ i ∈ S, a i) / S.card
/-- sum of products of the distances from the middle -/
def together (S : Finset ι) (a b : ι → ℝ) : ℝ := ∑ i ∈ S, (a i - mid S a) * (b i - mid S b)
/-- slope of the straight line fitted to the speeds v against the places l -/
def lineSlope (S : Finset ι) (l v : ι → ℝ) : ℝ := together S l v / together S l l

theorem sum_off_middle {S : Finset ι} (hS : S.Nonempty) (a : ι → ℝ) : ∑ i ∈ S, (a i - mid S a) = 0 := by
  have : (S.card : ℝ) ≠ 0 := by exact_mod_cast hS.card_pos.ne'
  rw [Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul]
  unfold mid
  field_simp
  ring

/-- no straight line comes closer to the stars, in the sum of squares, than the one with this slope -/
theorem best_line {S : Finset ι} (hS : S.Nonempty) (l v : ι → ℝ) (hl : 0 < together S l l) (c G : ℝ) :
    ∑ i ∈ S, (v i - (mid S v + lineSlope S l v * (l i - mid S l))) ^ 2 ≤ ∑ i ∈ S, (v i - (c + G * l i)) ^ 2 := by
  set L := fun i => l i - mid S l
  set V := fun i => v i - mid S v
  have hL : ∑ i ∈ S, L i = 0 := sum_off_middle hS l
  have hV : ∑ i ∈ S, V i = 0 := sum_off_middle hS v
  have ex : ∀ d g : ℝ, ∑ i ∈ S, (V i - g * L i + d) ^ 2 = ∑ i ∈ S, V i ^ 2 - 2 * g * together S l v + g ^ 2 * together S l l + S.card * d ^ 2 := by
    intro d g
    have : ∀ i ∈ S, (V i - g * L i + d) ^ 2 = V i ^ 2 - 2 * g * (L i * V i) + g ^ 2 * (L i * L i) + d ^ 2 + 2 * d * V i - 2 * d * g * L i := fun i _ => by ring
    rw [Finset.sum_congr rfl this]
    simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, hL, hV, Finset.sum_const, nsmul_eq_mul]
    unfold together
    ring
  have h1 : ∑ i ∈ S, (v i - (mid S v + lineSlope S l v * (l i - mid S l))) ^ 2 = ∑ i ∈ S, (V i - lineSlope S l v * L i + 0) ^ 2 :=
    Finset.sum_congr rfl fun i _ => by simp only [V, L]; ring
  have h2 : ∑ i ∈ S, (v i - (c + G * l i)) ^ 2 = ∑ i ∈ S, (V i - G * L i + (mid S v - c - G * mid S l)) ^ 2 :=
    Finset.sum_congr rfl fun i _ => by simp only [V, L]; ring
  rw [h1, h2, ex, ex]
  have h3 : lineSlope S l v * together S l l = together S l v := by unfold lineSlope; field_simp
  have h4 : 0 ≤ (S.card : ℝ) * (mid S v - c - G * mid S l) ^ 2 := by positivity
  have h5 : 0 ≤ (G - lineSlope S l v) ^ 2 * together S l l := by positivity
  have h6 : (G - lineSlope S l v) ^ 2 * together S l l = G ^ 2 * together S l l - 2 * G * together S l v + lineSlope S l v * together S l v := by rw [← h3]; ring
  have h7 : lineSlope S l v ^ 2 * together S l l = lineSlope S l v * together S l v := by rw [← h3]; ring
  rw [h7]
  linarith

theorem half_of_root {q : ℝ} (h : 0 < q) (a : ℝ) : 2 * a / (2 * √q) / √q = a / q := by
  have hp := Real.sqrt_pos.2 h
  rw [div_div, mul_assoc, Real.mul_self_sqrt h.le]
  field_simp

/-- THE SLOPE IS THE GROWTH. For the same stars and a direction l that is fixed on the sky, it is the rate at which the logarithm of their size along l grows, whatever else they do -/
theorem slope_is_growth {S : Finset ι} {l v : ι → ℝ → ℝ} {t : ℝ} (hv : ∀ i ∈ S, HasDerivAt (l i) (v i t) t) (h0 : 0 < together S (fun i => l i t) (fun i => l i t)) :
    HasDerivAt (fun t => log √(together S (fun i => l i t) (fun i => l i t))) (lineSlope S (fun i => l i t) (fun i => v i t)) t := by
  have hm : HasDerivAt (fun t => mid S fun i => l i t) (mid S fun i => v i t) t := by
    unfold mid
    exact (HasDerivAt.fun_sum fun i hi => hv i hi).div_const _
  have hq : HasDerivAt (fun t => together S (fun i => l i t) (fun i => l i t)) (2 * together S (fun i => l i t) (fun i => v i t)) t := by
    unfold together
    refine (HasDerivAt.fun_sum fun i hi => ((hv i hi).fun_sub hm).fun_mul ((hv i hi).fun_sub hm)).congr_deriv ?_
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => by ring
  have := (hq.sqrt h0.ne').log (Real.sqrt_pos.2 h0).ne'
  refine this.congr_deriv ?_
  unfold lineSlope
  exact half_of_root h0 _

/-- a cluster that keeps its size along l has slope zero, however fast its stars fly about and however it turns -/
theorem steady_has_no_slope {S : Finset ι} {l v : ι → ℝ → ℝ} {t c : ℝ} (hv : ∀ i ∈ S, HasDerivAt (l i) (v i t) t) (h0 : 0 < c)
    (steady : ∀ t, together S (fun i => l i t) (fun i => l i t) = c) : lineSlope S (fun i => l i t) (fun i => v i t) = 0 := by
  have h := slope_is_growth hv (by rw [steady]; exact h0)
  have e : (fun t => log √(together S (fun i => l i t) (fun i => l i t))) = fun _ => log √c := by funext t; rw [steady]
  rw [e] at h
  exact h.unique (hasDerivAt_const t _)

/-- TWO FRAMES. The stars stand at (x, y) and move with (u, v) in the frame that turns with the cluster at the pace W; against the fixed sky they move with (u - W y, v + W x). Along the direction l, at the angle f, the slope against the
fixed sky is the slope in the turning frame plus W ((Ixx - Iyy)/2 sin 2f - Ixy cos 2f) over the spread along l, where Ixx, Iyy, Ixy are the sums of squares and products of the places. So a train of stars that leans against the axes
(Ixy below zero: ahead of the cluster on the side of the centre, behind it on the far side) adds a slope along the line to the centre (f = 0) and takes some away along the turning (f = 90 degrees): the same W Ixy, divided by the spread along each -/
theorem two_frames {S : Finset ι} (x y u v : ι → ℝ) (W f : ℝ) :
    lineSlope S (fun i => x i * cos f + y i * sin f) (fun i => (u i - W * y i) * cos f + (v i + W * x i) * sin f) =
    lineSlope S (fun i => x i * cos f + y i * sin f) (fun i => u i * cos f + v i * sin f) +
      W * ((together S x x - together S y y) / 2 * sin (2 * f) - together S x y * cos (2 * f)) / together S (fun i => x i * cos f + y i * sin f) (fun i => x i * cos f + y i * sin f) := by
  have m1 : mid S (fun i => (u i - W * y i) * cos f + (v i + W * x i) * sin f) = mid S (fun i => u i * cos f + v i * sin f) + W * (mid S x * sin f - mid S y * cos f) := by
    unfold mid
    rw [← mul_right_inj' (show (1 : ℝ) ≠ 0 by norm_num)]
    simp only [Finset.sum_add_distrib, sub_mul, add_mul, Finset.sum_sub_distrib, ← Finset.sum_mul, ← Finset.mul_sum]
    ring
  have m2 : mid S (fun i => x i * cos f + y i * sin f) = mid S x * cos f + mid S y * sin f := by
    unfold mid; rw [Finset.sum_add_distrib, ← Finset.sum_mul, ← Finset.sum_mul]; ring
  have e : together S (fun i => x i * cos f + y i * sin f) (fun i => (u i - W * y i) * cos f + (v i + W * x i) * sin f) =
      together S (fun i => x i * cos f + y i * sin f) (fun i => u i * cos f + v i * sin f) + W * ((together S x x - together S y y) / 2 * sin (2 * f) - together S x y * cos (2 * f)) := by
    rw [Real.sin_two_mul, Real.cos_two_mul']
    have : (together S x x - together S y y) / 2 * (2 * sin f * cos f) - together S x y * (cos f ^ 2 - sin f ^ 2) =
        ∑ i ∈ S, (x i * cos f + y i * sin f - mid S (fun i => x i * cos f + y i * sin f)) * ((x i - mid S x) * sin f - (y i - mid S y) * cos f) := by
      unfold together
      rw [m2, ← Finset.sum_sub_distrib, Finset.sum_div, Finset.sum_mul, Finset.sum_mul, ← Finset.sum_sub_distrib]
      exact Finset.sum_congr rfl fun i _ => by ring
    rw [this]
    unfold together
    rw [m1, Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun i _ => by ring
  unfold lineSlope
  rw [e, add_div]

/-- in particular: if the slope in the turning frame is zero and the cluster does not lean, the slope against the fixed sky is zero from the side (f = 0) and end on (f = 90 degrees) -/
theorem upright_and_steady {S : Finset ι} (x y u v : ι → ℝ) (W f : ℝ)
    (steady : lineSlope S (fun i => x i * cos f + y i * sin f) (fun i => u i * cos f + v i * sin f) = 0) (upright : together S x y = 0) (view : sin (2 * f) = 0) :
    lineSlope S (fun i => x i * cos f + y i * sin f) (fun i => (u i - W * y i) * cos f + (v i + W * x i) * sin f) = 0 := by
  rw [two_frames x y u v W f, steady, upright, view]; simp

/-- a wrong distance changes places and speeds along the sky by the same factor and leaves the slope as it is. (What is taken out for the cluster's motion toward us goes as one over the distance; that is not covered here.) -/
theorem distance_drops_out {S : Finset ι} (l v : ι → ℝ) {c : ℝ} (hc : c ≠ 0) : lineSlope S (fun i => c * l i) (fun i => c * v i) = lineSlope S l v := by
  have m : ∀ a : ι → ℝ, mid S (fun i => c * a i) = c * mid S a := fun a => by unfold mid; rw [← Finset.mul_sum]; ring
  have s : ∀ a b : ι → ℝ, together S (fun i => c * a i) (fun i => c * b i) = c ^ 2 * together S a b := by
    intro a b; unfold together; rw [m, m, Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
  unfold lineSlope
  rw [s, s, mul_div_mul_left _ _ (by positivity)]

/-! ### The view, equation (3) -/
/-- speeds in the disc that change evenly with the place: outward by sx x + a y, along the turning by b x + sy y. Along the direction l, at angle f, the speed along l grows with the distance s by the slope of equation (3), with sxy = (a+b)/2 -/
theorem view (sx sy a b f s : ℝ) :
    (sx * (s * cos f) + a * (s * sin f)) * cos f + (b * (s * cos f) + sy * (s * sin f)) * sin f =
    s * ((sx + sy) / 2 + (sx - sy) / 2 * cos (2 * f) + (a + b) / 2 * sin (2 * f)) := by
  rw [Real.cos_two_mul', Real.sin_two_mul]
  have h := Real.sin_sq_add_cos_sq f
  linear_combination (s * (sx + sy) / 2) * h

/-- depth does not matter for a cluster whose places along l and along the line of sight d are unrelated: the fitted slope is then the one along l alone. (For a long cluster seen at a slant they are related.) -/
theorem depth_drops_out {S : Finset ι} (l d : ι → ℝ) (m n c : ℝ) (hl : 0 < together S l l) (apart : together S l d = 0) (hS : S.Nonempty) :
    lineSlope S l (fun i => m * l i + n * d i + c) = m := by
  have hc : (S.card : ℝ) ≠ 0 := by exact_mod_cast hS.card_pos.ne'
  have hm : mid S (fun i => m * l i + n * d i + c) = m * mid S l + n * mid S d + c := by
    unfold mid; rw [Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, Finset.sum_const, nsmul_eq_mul]; field_simp
  have : together S l (fun i => m * l i + n * d i + c) = m * together S l l + n * together S l d := by
    unfold together
    rw [hm, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun i _ => by ring
  unfold lineSlope
  rw [this, apart, mul_zero, add_zero, mul_div_assoc, div_self hl.ne', mul_one]

/-- speed of a star of the field that goes round the Galaxy on its own circle, against the cluster's speed, both at the moment when the axes point along x and y -/
def circles (V : ℝ → ℝ) (R0 : ℝ) (p : ℝ × ℝ) : ℝ × ℝ := (-(V (far R0 p) / far R0 p) * p.2, V (far R0 p) / far R0 p * (R0 + p.1) - V R0)

/-- FIELD STARS. Close to the cluster their speeds change by -(A-B) y outward and -(A+B) x along the turning -/
theorem field_stars {V : ℝ → ℝ} {R0 V' : ℝ} (h : 0 < R0) (hV : HasDerivAt V V' R0) :
    HasFDerivAt (circles V R0) ((-(oortA (V R0) V' R0 - oortB (V R0) V' R0) • ContinuousLinearMap.snd ℝ ℝ ℝ).prod (-(oortA (V R0) V' R0 + oortB (V R0) V' R0) • ContinuousLinearMap.fst ℝ ℝ ℝ)) (0, 0) := by
  have f0 := far_zero h
  have hW : HasDerivAt (fun r => V r / r) ((V' * R0 - V R0) / R0 ^ 2) (far R0 (0, 0)) := by
    rw [f0]; simpa using hV.fun_div (hasDerivAt_id' R0) h.ne'
  have hc := hW.comp_hasFDerivAt (0, 0) (far_deriv h)
  have a : HasFDerivAt (fun p : ℝ × ℝ => R0 + p.1) (ContinuousLinearMap.fst ℝ ℝ ℝ) (0, 0) := hasFDerivAt_fst.const_add R0
  have b : HasFDerivAt (fun p : ℝ × ℝ => p.2) (ContinuousLinearMap.snd ℝ ℝ ℝ) (0, 0) := hasFDerivAt_snd
  refine ((hc.neg.mul b).prodMk ((hc.mul a).sub_const (V R0))).congr_fderiv ?_
  ext <;> simp [f0, oortA, oortB]
  · field_simp; ring
  · field_simp; ring

/-- so what field stars add to the slope along l is -A sin 2f: nothing along the line to the centre (f = 0) or along the turning, all of it at 45 degrees -/
theorem field_stars_seen (A B f s : ℝ) :
    (-(A - B) * (s * sin f)) * cos f + (-(A + B) * (s * cos f)) * sin f = s * (-A * sin (2 * f)) := by
  rw [Real.sin_two_mul]; ring

/-! ### The fit, equation (4) -/
/-- a swelling that is the same in all directions changes the free growth and nothing else: F, H and c fit the slopes y best if and only if F, H and c + g fit the slopes y + g best -/
theorem swelling_drops_out (S : Finset ι) (w y a b : ι → ℝ) (g F H c : ℝ) :
    (∀ F' H' c', ∑ i ∈ S, w i * (y i - (F * a i + H * b i + c)) ^ 2 ≤ ∑ i ∈ S, w i * (y i - (F' * a i + H' * b i + c')) ^ 2) ↔
    (∀ F' H' c', ∑ i ∈ S, w i * (y i + g - (F * a i + H * b i + (c + g))) ^ 2 ≤ ∑ i ∈ S, w i * (y i + g - (F' * a i + H' * b i + c')) ^ 2) := by
  have e : ∀ F' H' c', ∑ i ∈ S, w i * (y i + g - (F' * a i + H' * b i + (c' + g))) ^ 2 = ∑ i ∈ S, w i * (y i - (F' * a i + H' * b i + c')) ^ 2 :=
    fun F' H' c' => Finset.sum_congr rfl fun i _ => by ring
  constructor
  · intro h F' H' c'
    have := h F' H' (c' - g)
    rw [e, ← e F' H' (c' - g), sub_add_cancel] at *
    exact this
  · intro h F' H' c'
    have := h F' H' (c' + g)
    rwa [e, e] at this

end
end TIDN
