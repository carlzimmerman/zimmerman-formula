import Mathlib

/-!
# LCC28, part 1: a slice in the far zone, and the eight named hypotheses

G = c = 1. Space is three numbers, r = |x|. Far from everything (r > R1) a slice is a graph t = f(x). What is known about it there from
elsewhere is written down below as H1 to H8; where each comes from is said in RESULT.md. Nothing is proved in this file but small things.
Information only; adopts nothing; moves no gate word.
-/

open MeasureTheory Set Filter Topology Metric
open scoped Gradient

namespace LCC28

noncomputable section

/-- Space: three numbers, Euclid's length. `‖x‖` is the distance r from the middle. -/
abbrev Space := EuclideanSpace ℝ (Fin 3)

/-- Everything further out than `R`. -/
def far (R : ℝ) : Set Space := {x | R < ‖x‖}

/-- The values of `g` along the ray that leaves the middle in the direction `w`, by the distance r. -/
def ray (g : Space → ℝ) (w : Space) : ℝ → ℝ := fun r => g (r • w)

/-- The step of length one along axis `i`. -/
def axis (i : Fin 3) : Space := EuclideanSpace.single i 1

/-- The second slope `d_i d_j f` at `x`. -/
def slope2 (f : Space → ℝ) (x : Space) (i j : Fin 3) : ℝ := fderiv ℝ (fderiv ℝ f) x (axis i) (axis j)

/-- What belongs to the space-time and not to the slice: the energy `E`; a size `C` for how far the far zone is from flat; the width `δ`
of the zone near the last light; the start `R1` of the far zone; and `om`, which goes to nil far away. -/
structure Zone where
  E : ℝ
  C : ℝ
  δ : ℝ
  R1 : ℝ
  om : ℝ → ℝ
  E_pos : 0 < E
  C_pos : 0 < C
  δ_pos : 0 < δ
  δ_le : δ ≤ 1 / 2
  one_le_R1 : 1 ≤ R1
  om_nonneg : ∀ r, 0 ≤ om r
  om_zero : Tendsto om atTop (𝓝 0)

/-- A slice in the far zone and what is carried along it. Only its values for r > R1 count. -/
structure Slice where
  /-- the time of the slice at the place x: the slice is t = f(x) -/
  f : Space → ℝ
  /-- the stretching that takes the slice's own curvature away -/
  v : Space → ℝ
  /-- the size of the bending K -/
  ka : Space → ℝ
  /-- the size of the slope of v -/
  nu : Space → ℝ
  /-- the lean of the slice against the steady frame of the far zone: 1 if it is level there -/
  ga : Space → ℝ
  /-- the slice's own volume for one unit of volume in x -/
  m : Space → ℝ
  /-- how unsteady the far frame is at the slice's event over x -/
  N : Space → ℝ
  /-- the time by which light goes out, near t - r -/
  u : Space → ℝ
  /-- the numbers that multiply the second slopes in the equation of an even slice, by place, time and slope -/
  A : Space → ℝ → Space → Matrix (Fin 3) (Fin 3) ℝ
  /-- what is left of that equation when the second slopes are nil -/
  B : Space → ℝ → Space → ℝ

/-- The numbers `A` of flat space at the slope `p`: 1 + p pᵀ / (1 - |p|²). -/
def A0 (p : Space) : Matrix (Fin 3) (Fin 3) ℝ := fun i j => (if i = j then 1 else 0) + p i * p j / (1 - ‖p‖ ^ 2)

/-- **H1, a slice that reaches the far time `T`.** It is twice differentiable, starts after time nil, goes to `T` far away, and is spacelike
in a nearly flat space-time. -/
structure H1 (Z : Zone) (T : ℝ) (S : Slice) : Prop where
  slopes : ∀ x ∈ far Z.R1, DifferentiableAt ℝ S.f x
  second_slopes : ∀ x ∈ far Z.R1, DifferentiableAt ℝ (fderiv ℝ S.f) x
  after_start : ∀ x ∈ far Z.R1, 0 ≤ S.f x
  far_time : Tendsto S.f (cocompact Space) (𝓝 T)
  spacelike : ∀ x y, segment ℝ x y ⊆ far Z.R1 → |S.f x - S.f y| ≤ 1.1 * ‖x - y‖

/-- **H2, mass.** The bending is paid for by the energy (constraint and positive mass theorem, by hand, not in Lean). -/
structure H2 (Z : Zone) (S : Slice) : Prop where
  v_pos : ∀ x ∈ far Z.R1, 0 < S.v x
  v_le : ∀ x ∈ far Z.R1, S.v x ≤ 1
  v_far : Tendsto S.v (cocompact Space) (𝓝 1)
  ka_nonneg : ∀ x ∈ far Z.R1, 0 ≤ S.ka x
  nu_nonneg : ∀ x ∈ far Z.R1, 0 ≤ S.nu x
  m_nonneg : ∀ x ∈ far Z.R1, 0 ≤ S.m x
  volume : ∀ x ∈ far Z.R1, (1 - Z.om ‖x‖) / S.ga x ≤ S.m x
  finite : IntegrableOn (fun x => (8 * S.nu x ^ 2 + S.ka x ^ 2 * S.v x ^ 2) * S.m x) (far Z.R1)
  mass : ∫ x in far Z.R1, (8 * S.nu x ^ 2 + S.ka x ^ 2 * S.v x ^ 2) * S.m x ≤ 16 * Real.pi * Z.E

/-- **H3, the lean.** It costs bending, or an unsteady frame, to change it. -/
structure H3 (Z : Zone) (S : Slice) : Prop where
  ga_ge : ∀ x ∈ far Z.R1, 1 ≤ S.ga x
  ga_far : Tendsto S.ga (cocompact Space) (𝓝 1)
  N_nonneg : ∀ x ∈ far Z.R1, 0 ≤ S.N x
  v_slope : ∀ w : Space, ‖w‖ = 1 → ∀ r, Z.R1 < r → DifferentiableAt ℝ (ray S.v w) r
  v_rate : ∀ w : Space, ‖w‖ = 1 → ∀ r, Z.R1 < r → |deriv (ray S.v w) r| ≤ (1 + Z.om r) * S.nu (r • w)
  ga_slope : ∀ w : Space, ‖w‖ = 1 → ∀ r, Z.R1 < r → DifferentiableAt ℝ (ray S.ga w) r
  ga_rate : ∀ w : Space, ‖w‖ = 1 → ∀ r, Z.R1 < r → S.ga (r • w) < 2 →
    |deriv (ray S.ga w) r| ≤ (1 + Z.om r) * (√3 * S.ka (r • w) + 7 * S.N (r • w))

/-- **H4, the slope.** A slice with a small lean has a small slope. -/
structure H4 (Z : Zone) (S : Slice) : Prop where
  slope_le : ∀ w : Space, ‖w‖ = 1 → ∀ r, Z.R1 < r → |deriv (ray S.f w) r| ≤ 1 + Z.om r
  slope_lean : ∀ w : Space, ‖w‖ = 1 → ∀ r, Z.R1 < r → S.ga (r • w) < 2 →
    |deriv (ray S.f w) r| ≤ √(1 - 1 / S.ga (r • w) ^ 2) + Z.om r

/-- **H5, a steady frame up to the last light.** -/
structure H5 (Z : Zone) (S : Slice) : Prop where
  u_slope : ∀ w : Space, ‖w‖ = 1 → ∀ r, Z.R1 < r → DifferentiableAt ℝ (ray S.u w) r
  u_rate : ∀ w : Space, ‖w‖ = 1 → ∀ r, Z.R1 < r → |deriv (ray S.u w) r - (deriv (ray S.f w) r - 1)| ≤ Z.om r
  u_near : ∀ x ∈ far Z.R1, |S.u x - (S.f x - ‖x‖)| ≤ Z.δ / 2 * ‖x‖
  steady : ∀ x ∈ far Z.R1, S.N x ≤ Z.C * ‖x‖ ^ (-(1 / 2) : ℝ) / (1 + |S.u x|)

/-- **H6, the last light.** The slice stays under the first light of the singular end. -/
def H6 (Z : Zone) (S : Slice) : Prop := ∀ x ∈ far Z.R1, S.f x ≤ (1 + Z.om ‖x‖) * ‖x‖

/-- **H7.** Near the last light `u` does not rise outward along a ray. -/
def H7 (Z : Zone) (S : Slice) : Prop :=
  ∀ w : Space, ‖w‖ = 1 → ∀ r, Z.R1 < r → (1 - Z.δ) * r < S.f (r • w) → deriv (ray S.u w) r ≤ 0

/-- **H8, the slice is even where t ≤ r/2.** There the far zone is close to flat space, and the equation with it. -/
structure H8 (Z : Zone) (S : Slice) : Prop where
  positive : ∀ x ∈ far Z.R1, ∀ t p, 0 ≤ t → t ≤ ‖x‖ / 2 → ‖p‖ ≤ 1 / 2 → (S.A x t p).PosSemidef
  near_flat : ∀ x ∈ far Z.R1, ∀ t p, 0 ≤ t → t ≤ ‖x‖ / 2 → ‖p‖ ≤ 1 / 2 →
    ∀ i j, |S.A x t p i j - A0 p i j| ≤ Z.C * ‖x‖ ^ (-(1 / 2) : ℝ)
  low : ∀ x ∈ far Z.R1, ∀ t p, 0 ≤ t → t ≤ ‖x‖ / 2 → ‖p‖ ≤ 1 / 2 →
    |S.B x t p| ≤ Z.C * (t * ‖x‖ ^ (-(5 / 2) : ℝ) + ‖p‖ * ‖x‖ ^ (-(3 / 2) : ℝ))
  even : ∀ x ∈ far Z.R1, S.f x ≤ ‖x‖ / 2 →
    ∑ i, ∑ j, S.A x (S.f x) (∇ S.f x) i j * slope2 S.f x i j + S.B x (S.f x) (∇ S.f x) = 0

/-- **An even slice of far time `T` in the far zone `Z`,** as H1 to H8 have it. -/
structure EvenSlice (Z : Zone) (T : ℝ) (S : Slice) : Prop where
  h1 : H1 Z T S
  h2 : H2 Z S
  h3 : H3 Z S
  h4 : H4 Z S
  h5 : H5 Z S
  h6 : H6 Z S
  h7 : H7 Z S
  h8 : H8 Z S

/-! ## What the theorem really uses

Less than H1 to H8 is enough. -/

/-- **Of H4 the second line:** where the slice leans little its slope is small. -/
def H4' (Z : Zone) (S : Slice) : Prop :=
  ∀ w : Space, ‖w‖ = 1 → ∀ r, Z.R1 < r → S.ga (r • w) < 2 → |deriv (ray S.f w) r| ≤ √(1 - 1 / S.ga (r • w) ^ 2) + Z.om r

/-- **Of H5 the rate of `u` and the steady frame,** each only where the slice leans little. Nothing is asked about how near `u` is to `f - r`. -/
structure H5' (Z : Zone) (S : Slice) : Prop where
  u_slope : ∀ w : Space, ‖w‖ = 1 → ∀ r, Z.R1 < r → DifferentiableAt ℝ (ray S.u w) r
  u_rate : ∀ w : Space, ‖w‖ = 1 → ∀ r, Z.R1 < r → S.ga (r • w) < 2 → deriv (ray S.u w) r ≤ deriv (ray S.f w) r - 1 + Z.om r
  steady : ∀ x ∈ far Z.R1, S.ga x < 2 → S.N x ≤ Z.C * ‖x‖ ^ (-(1 / 2) : ℝ) / (1 + |S.u x|)

/-- **A slice as the theorem needs it:** H1, H2, H3, H6, H8, half of H4, two thirds of H5; no H7, and no `δ` anywhere. -/
structure EvenEnough (Z : Zone) (T : ℝ) (S : Slice) : Prop where
  h1 : H1 Z T S
  h2 : H2 Z S
  h3 : H3 Z S
  h4 : H4' Z S
  h5 : H5' Z S
  h6 : H6 Z S
  h8 : H8 Z S

/-- H4 gives what is needed of it -/
theorem H4.less {Z : Zone} {S : Slice} (h : H4 Z S) : H4' Z S := h.slope_lean

/-- H5 gives what is needed of it -/
theorem H5.less {Z : Zone} {S : Slice} (h : H5 Z S) : H5' Z S where
  u_slope := h.u_slope
  u_rate := fun w hw r hr _ => by have := (abs_le.mp (h.u_rate w hw r hr)).2; linarith
  steady := fun x hx _ => h.steady x hx

/-- H1 to H8 are enough -/
theorem EvenSlice.enough {Z : Zone} {T : ℝ} {S : Slice} (h : EvenSlice Z T S) : EvenEnough Z T S :=
  ⟨h.h1, h.h2, h.h3, h.h4.less, h.h5.less, h.h6, h.h8⟩

/-! ## Small things used everywhere -/

/-- a place on a ray beyond R lies beyond R -/
theorem ray_mem {R r : ℝ} {w : Space} (hR : 0 ≤ R) (hw : ‖w‖ = 1) (hr : R < r) : r • w ∈ far R := by
  rw [far, mem_ofPred_eq, norm_smul, hw, mul_one, Real.norm_of_nonneg (hR.trans hr.le)]; exact hr

/-- the place at r on a ray is at the distance r -/
theorem ray_norm {r : ℝ} {w : Space} (hw : ‖w‖ = 1) (hr : 0 ≤ r) : ‖r • w‖ = r := by
  rw [norm_smul, hw, mul_one, Real.norm_of_nonneg hr]

/-- the far zone starts at a positive distance -/
theorem Zone.R1_pos (Z : Zone) : 0 < Z.R1 := one_pos.trans_le Z.one_le_R1

/-- the far zone is open -/
theorem isOpen_far (R : ℝ) : IsOpen (far R) := isOpen_lt continuous_const continuous_norm

/-- r^(-1/2) with a root -/
theorem pow_half {r : ℝ} (hr : 0 < r) : r ^ (-(1 / 2) : ℝ) = (√r)⁻¹ := by
  rw [Real.rpow_neg hr.le, Real.sqrt_eq_rpow]

/-- r^(-3/2) with a root -/
theorem pow_three_half {r : ℝ} (hr : 0 < r) : r ^ (-(3 / 2) : ℝ) = (r * √r)⁻¹ := by
  rw [Real.rpow_neg hr.le, Real.sqrt_eq_rpow, show (3 / 2 : ℝ) = 1 + 1 / 2 by norm_num, Real.rpow_add hr, Real.rpow_one]

/-- r^(-5/2) with a root -/
theorem pow_five_half {r : ℝ} (hr : 0 < r) : r ^ (-(5 / 2) : ℝ) = (r ^ 2 * √r)⁻¹ := by
  rw [Real.rpow_neg hr.le, Real.sqrt_eq_rpow, show (5 / 2 : ℝ) = 2 + 1 / 2 by norm_num, Real.rpow_add hr, Real.rpow_two]

/-- far out the rest `om` is as small as one likes -/
theorem Zone.om_small (Z : Zone) {e : ℝ} (he : 0 < e) : ∃ R, Z.R1 ≤ R ∧ ∀ r, R ≤ r → Z.om r ≤ e := by
  obtain ⟨R, hR⟩ := eventually_atTop.mp (Z.om_zero.eventually (ge_mem_nhds he))
  exact ⟨max R Z.R1, le_max_right _ _, fun r hr => hR r ((le_max_left _ _).trans hr)⟩

end

end LCC28
