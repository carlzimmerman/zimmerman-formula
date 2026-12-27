/-
TIDN_Tide: what the Galaxy's tide does to the stars of a small cluster (paper TIDN, sections 1 and 4).
Certifies the mathematics, not the physics, no measurement and no verdict. Inputs taken as given: a Galaxy that is the same all around its axis, a cluster that goes round it on a circle in its plane,
places small against the distance to the centre, and a round pull of the cluster's own stars that does not change with time. Measured numbers, taken as given: A = 15.3 and B = -11.9 km/s/kpc, a tenth of a solar mass per cubic parsec.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED.
-/
import Mathlib
open Real Filter Topology Set
namespace TIDN
noncomputable section

/-! ### Oort's two numbers, from the speed `V r` of a circle at distance r from the Galaxy's centre; `V'` is the slope of V at the cluster's distance R0 -/
def oortA (V0 V' R0 : ℝ) : ℝ := (V0 / R0 - V') / 2
def oortB (V0 V' R0 : ℝ) : ℝ := -(V0 / R0 + V') / 2

theorem turning_is_A_less_B (V0 V' R0 : ℝ) : V0 / R0 = oortA V0 V' R0 - oortB V0 V' R0 := by
  unfold oortA oortB; ring

/-! ### The tide along the disc -/
/-- distance from the Galaxy's centre of a star at x (outward) and y (along the turning) from the cluster -/
def far (R0 : ℝ) (p : ℝ × ℝ) : ℝ := √((R0 + p.1) ^ 2 + p.2 ^ 2)
/-- pull of the Galaxy, V^2/r toward its centre, and the outward push of the frame that turns with the cluster, both on a star at p -/
def tide (V : ℝ → ℝ) (R0 : ℝ) (p : ℝ × ℝ) : ℝ × ℝ :=
  (((V R0 / R0) ^ 2 - (V (far R0 p) / far R0 p) ^ 2) * (R0 + p.1), ((V R0 / R0) ^ 2 - (V (far R0 p) / far R0 p) ^ 2) * p.2)

theorem far_zero {R0 : ℝ} (h : 0 < R0) : far R0 (0, 0) = R0 := by
  unfold far; simp [Real.sqrt_sq h.le]

theorem far_deriv {R0 : ℝ} (h : 0 < R0) : HasFDerivAt (far R0) (ContinuousLinearMap.fst ℝ ℝ ℝ) (0, 0) := by
  have h1 : HasFDerivAt (fun p : ℝ × ℝ => (R0 + p.1) ^ 2 + p.2 ^ 2) ((2 * R0) • ContinuousLinearMap.fst ℝ ℝ ℝ) (0, 0) := by
    have a : HasFDerivAt (fun p : ℝ × ℝ => R0 + p.1) (ContinuousLinearMap.fst ℝ ℝ ℝ) (0, 0) := hasFDerivAt_fst.const_add R0
    have b : HasFDerivAt (fun p : ℝ × ℝ => p.2) (ContinuousLinearMap.snd ℝ ℝ ℝ) (0, 0) := hasFDerivAt_snd
    refine ((a.pow 2).add (b.pow 2)).congr_fderiv ?_
    ext <;> simp
  have h2 : (R0 + (0 : ℝ × ℝ).1) ^ 2 + (0 : ℝ × ℝ).2 ^ 2 ≠ 0 := by simp; exact h.ne'
  refine (h1.sqrt h2).congr_fderiv ?_
  have : √((R0 + (0 : ℝ × ℝ).1) ^ 2 + (0 : ℝ × ℝ).2 ^ 2) = R0 := by simp [Real.sqrt_sq h.le]
  simp only [add_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, Real.sqrt_sq h.le]
  ext <;> simp
  field_simp

/-- THE STRETCH. Close to the cluster the tide pulls outward along the line to the centre, by T = 4A(A-B) times the distance, and not at all along the turning -/
theorem stretch {V : ℝ → ℝ} {R0 V' : ℝ} (h : 0 < R0) (hV : HasDerivAt V V' R0) :
    HasFDerivAt (tide V R0) (((4 * oortA (V R0) V' R0 * (oortA (V R0) V' R0 - oortB (V R0) V' R0)) • ContinuousLinearMap.fst ℝ ℝ ℝ).prod 0) (0, 0) := by
  have f0 := far_zero h
  have hW : HasDerivAt (fun r => V r / r) ((V' * R0 - V R0) / R0 ^ 2) R0 := by
    have := hV.fun_div (hasDerivAt_id' R0) h.ne'
    simpa using this
  have hW' : HasDerivAt (fun r => V r / r) ((V' * R0 - V R0) / R0 ^ 2) (far R0 (0, 0)) := by rw [f0]; exact hW
  have hc := hW'.comp_hasFDerivAt (0, 0) (far_deriv h)
  have hq := (hc.pow 2).const_sub ((V R0 / R0) ^ 2)
  have a : HasFDerivAt (fun p : ℝ × ℝ => R0 + p.1) (ContinuousLinearMap.fst ℝ ℝ ℝ) (0, 0) := hasFDerivAt_fst.const_add R0
  have b : HasFDerivAt (fun p : ℝ × ℝ => p.2) (ContinuousLinearMap.snd ℝ ℝ ℝ) (0, 0) := hasFDerivAt_snd
  refine ((hq.mul a).prodMk (hq.mul b)).congr_fderiv ?_
  ext <;> simp [f0, oortA, oortB]
  field_simp
  ring

/-! ### The squeeze -/
/-- THE SQUEEZE. In the plane the Galaxy pulls by V^2/R toward its centre. Poisson's equation, (1/R) d/dR (R times that pull) + nu2 = 4 pi G rho, then gives the squeeze nu2 out of the plane: 4 pi G rho PLUS 2(A^2-B^2). -/
theorem squeeze {V : ℝ → ℝ} {R0 V' nu2 fourPiGrho : ℝ} (h : 0 < R0) (hV : HasDerivAt V V' R0)
    (poisson : deriv (fun R => R * (V R ^ 2 / R)) R0 / R0 + nu2 = fourPiGrho) :
    nu2 = fourPiGrho + 2 * (oortA (V R0) V' R0 ^ 2 - oortB (V R0) V' R0 ^ 2) := by
  have e : (fun R => R * (V R ^ 2 / R)) =ᶠ[𝓝 R0] fun R => V R ^ 2 := by
    filter_upwards [eventually_ne_nhds h.ne'] with R hR
    field_simp
  have d : deriv (fun R => V R ^ 2) R0 = 2 * V R0 * V' := by
    have := (hV.fun_pow 2).deriv
    simpa using this
  rw [e.deriv_eq, d] at poisson
  rw [← poisson]
  unfold oortA oortB
  field_simp
  ring

/-- with A = 15.3, B = -11.9 km/s/kpc and a tenth of a solar mass per cubic parsec, taken as given, the squeeze is 3.35 to 3.37 times the stretch -/
theorem squeeze_near_the_sun :
    3.35 * (4 * 0.0153 * (0.0153 + 0.0119)) < 4 * π * 0.00430091 * 0.1 + 2 * (0.0153 ^ 2 - 0.0119 ^ 2) ∧
    4 * π * 0.00430091 * 0.1 + 2 * (0.0153 ^ 2 - 0.0119 ^ 2) < 3.37 * (4 * 0.0153 * (0.0153 + 0.0119)) := by
  have a := Real.pi_gt_d4
  have b := Real.pi_lt_d4
  constructor <;> nlinarith

/-! ### A star in the frame that turns with the cluster -/
/-- The path of a star at (x, y, z) with speed (u, v, w). T: the stretch, W: the pace of the turning, n2: the squeeze. The cluster's own pull is round: toward its middle, `k s` times the distance, with s the distance squared. -/
structure Path (T W n2 : ℝ) (k : ℝ → ℝ) (x y z u v w : ℝ → ℝ) : Prop where
  dx : ∀ t, HasDerivAt x (u t) t
  dy : ∀ t, HasDerivAt y (v t) t
  dz : ∀ t, HasDerivAt z (w t) t
  du : ∀ t, HasDerivAt u (T * x t + 2 * W * v t - k (x t ^ 2 + y t ^ 2 + z t ^ 2) * x t) t
  dv : ∀ t, HasDerivAt v (-(2 * W * u t) - k (x t ^ 2 + y t ^ 2 + z t ^ 2) * y t) t
  dw : ∀ t, HasDerivAt w (-(n2 * z t) - k (x t ^ 2 + y t ^ 2 + z t ^ 2) * z t) t

/-- energy in the turning frame; P is the depth of the cluster's own pull, as a function of the distance squared -/
def energy (T n2 : ℝ) (P x y z u v w : ℝ → ℝ) (t : ℝ) : ℝ :=
  (u t ^ 2 + v t ^ 2 + w t ^ 2) / 2 - T * x t ^ 2 / 2 + n2 * z t ^ 2 / 2 + P (x t ^ 2 + y t ^ 2 + z t ^ 2)

variable {T W n2 : ℝ} {k P x y z u v w : ℝ → ℝ}

theorem Path.square (p : Path T W n2 k x y z u v w) (t : ℝ) :
    HasDerivAt (fun t => x t ^ 2 + y t ^ 2 + z t ^ 2) (2 * (x t * u t + y t * v t + z t * w t)) t := by
  refine ((((p.dx t).pow 2).add ((p.dy t).pow 2)).add ((p.dz t).pow 2)).congr_deriv ?_
  push_cast
  ring

/-- the energy in the turning frame never changes, whatever the pace of the turning -/
theorem energy_kept (p : Path T W n2 k x y z u v w)
    (hP : ∀ t, HasDerivAt P (k (x t ^ 2 + y t ^ 2 + z t ^ 2) / 2) (x t ^ 2 + y t ^ 2 + z t ^ 2)) (t t' : ℝ) :
    energy T n2 P x y z u v w t = energy T n2 P x y z u v w t' := by
  have key : ∀ t, HasDerivAt (energy T n2 P x y z u v w) 0 t := by
    intro t
    have h1 := ((((p.du t).pow 2).add ((p.dv t).pow 2)).add ((p.dw t).pow 2)).div_const 2
    have h2 := (((p.dx t).pow 2).const_mul T).div_const 2
    have h3 := (((p.dz t).pow 2).const_mul n2).div_const 2
    have h4 := (hP t).comp t (p.square t)
    refine (((h1.sub h2).add h3).add h4).congr_deriv ?_
    push_cast
    ring
  exact is_const_of_deriv_eq_zero (fun t => (key t).differentiableAt) (fun t => (key t).deriv) t t'

/-- HELD. A star that is once within D of the middle with less energy than a star at rest at (D, 0, 0) is within D at all times. (D is any distance; the door, below, is the best one.) -/
theorem held (p : Path T W n2 k x y z u v w) (hT : 0 ≤ T) (hn : 0 ≤ n2)
    (hP : ∀ t, HasDerivAt P (k (x t ^ 2 + y t ^ 2 + z t ^ 2) / 2) (x t ^ 2 + y t ^ 2 + z t ^ 2))
    {D t0 : ℝ} (inside : x t0 ^ 2 + y t0 ^ 2 + z t0 ^ 2 < D ^ 2)
    (low : energy T n2 P x y z u v w t0 < P (D ^ 2) - T * D ^ 2 / 2) (t : ℝ) :
    x t ^ 2 + y t ^ 2 + z t ^ 2 < D ^ 2 := by
  by_contra hc
  push Not at hc
  have cont : Continuous fun t => x t ^ 2 + y t ^ 2 + z t ^ 2 := continuous_iff_continuousAt.2 fun t => (p.square t).continuousAt
  have : D ^ 2 ∈ (fun t => x t ^ 2 + y t ^ 2 + z t ^ 2) '' (uIcc t0 t) := by
    apply intermediate_value_uIcc cont.continuousOn
    rw [mem_uIcc]; exact Or.inl ⟨inside.le, hc⟩
  obtain ⟨t1, -, h1⟩ := this
  have e := energy_kept p hP t0 t1
  rw [e] at low
  unfold energy at low
  simp only at h1
  rw [h1] at low
  have hx : x t1 ^ 2 ≤ D ^ 2 := by nlinarith [sq_nonneg (y t1), sq_nonneg (z t1)]
  nlinarith [sq_nonneg (u t1), sq_nonneg (v t1), sq_nonneg (w t1), mul_nonneg hT (sub_nonneg.2 hx), mul_nonneg hn (sq_nonneg (z t1))]

/-- TWO DOORS. A star that has `more` energy than one at rest at (D, 0, 0) can cross the distance D only close to the line to the Galaxy's centre: the square of its distance from that line is at most 2 more / T. -/
theorem two_doors (hT : 0 < T) (hn : 0 ≤ n2) {D t more : ℝ} (at_D : x t ^ 2 + y t ^ 2 + z t ^ 2 = D ^ 2)
    (e : energy T n2 P x y z u v w t = P (D ^ 2) - T * D ^ 2 / 2 + more) : y t ^ 2 + z t ^ 2 ≤ 2 * more / T := by
  rw [le_div_iff₀ hT]
  unfold energy at e
  rw [at_D] at e
  have : x t ^ 2 = D ^ 2 - (y t ^ 2 + z t ^ 2) := by linarith
  rw [this] at e
  nlinarith [sq_nonneg (u t), sq_nonneg (v t), sq_nonneg (w t), mul_nonneg hn (sq_nonneg (z t))]

/-- the doors: a star at rest on the line to the centre, on either side, where the cluster's own pull equals the tide's, can stay at rest -/
theorem door {D : ℝ} (balance : k (D ^ 2) = T) (side : ℝ) (hs : side = D ∨ side = -D) :
    Path T W n2 k (fun _ => side) (fun _ => 0) (fun _ => 0) (fun _ => 0) (fun _ => 0) (fun _ => 0) := by
  have h2 : side ^ 2 + 0 ^ 2 + 0 ^ 2 = D ^ 2 := by rcases hs with h | h <;> rw [h] <;> ring
  constructor <;> intro t
  · simpa using hasDerivAt_const t side
  · simpa using hasDerivAt_const t (0 : ℝ)
  · simpa using hasDerivAt_const t (0 : ℝ)
  · have := hasDerivAt_const t (0 : ℝ)
    refine this.congr_deriv ?_
    rw [h2, balance]; ring
  · have := hasDerivAt_const t (0 : ℝ)
    refine this.congr_deriv ?_
    ring
  · have := hasDerivAt_const t (0 : ℝ)
    refine this.congr_deriv ?_
    ring

/-- the conditions of `held` can be met by a star that moves: in the middle of an evenly filled ball a star swings up and down through the disc -/
theorem held_is_not_empty : ∃ (k P x y z u v w : ℝ → ℝ), Path 1 1 3 k x y z u v w ∧
    (∀ t, HasDerivAt P (k (x t ^ 2 + y t ^ 2 + z t ^ 2) / 2) (x t ^ 2 + y t ^ 2 + z t ^ 2)) ∧
    x 0 ^ 2 + y 0 ^ 2 + z 0 ^ 2 < 2 ^ 2 ∧ energy 1 3 P x y z u v w 0 < P (2 ^ 2) - 1 * 2 ^ 2 / 2 ∧ (z 0 = 1 ∧ z (π / 3) = -1) := by
  refine ⟨fun _ => 6, fun s => 3 * s, fun _ => 0, fun _ => 0, fun t => cos (3 * t), fun _ => 0, fun _ => 0, fun t => -(3 * sin (3 * t)), ?_, ?_, ?_, ?_, ?_⟩
  · have hl : ∀ t : ℝ, HasDerivAt (fun t : ℝ => 3 * t) 3 t := fun t => by simpa using (hasDerivAt_id t).const_mul 3
    constructor <;> intro t
    · simpa using hasDerivAt_const t (0 : ℝ)
    · simpa using hasDerivAt_const t (0 : ℝ)
    · exact (hl t).cos.congr_deriv (by ring)
    · exact (hasDerivAt_const t (0 : ℝ)).congr_deriv (by ring)
    · exact (hasDerivAt_const t (0 : ℝ)).congr_deriv (by ring)
    · exact (((hl t).sin.const_mul 3).neg).congr_deriv (by ring)
  · intro t
    have h : HasDerivAt (fun s : ℝ => 3 * s) (3 * 1) (0 ^ 2 + 0 ^ 2 + cos (3 * t) ^ 2) := (hasDerivAt_id _).const_mul 3
    exact h.congr_deriv (by norm_num)
  · norm_num
  · unfold energy; norm_num
  · refine ⟨by simp, ?_⟩
    have : 3 * (π / 3) = π := by ring
    simp only [this, cos_pi]

end
end TIDN
