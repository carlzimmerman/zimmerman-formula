import BHS1.H.Covariant

/-!
# QW5_B7_LAMBDA — the `Lambda > 0` structure of the record's static spherical form

Extends the open step O1 of `QW4_B7_NOVIKRUSAL` (`Lambda = 0`): the Schwarzschild–de Sitter horizon
equation, its two positive roots, their surface gravities in closed form, the sign structure of `f`, the exact
behaviour of the static Killing field at each root, the general-`kappa` Kruskal metric identity, and the
Novikov clock algebra.

Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Scope: `M > 0`, `Lam > 0`, `r > 0`, `f = 1 - 2M/r - Lam r^2/3` (the record's `BHS1H.A5.fS M Lam r`, proved
equal at `fL_eq_record`). Two positive roots are claimed under `0 < Lam`, `9 Lam M^2 < 1`; every theorem
states its own hypotheses. `r = 0` is not covered. The conformal-factor limit at each root, the manifold /
implicit-function / Gaussian-normal steps and the SdS ladder are NOT in this file; see `REPORT.md`.
-/

noncomputable section
namespace QW5B7L
open Real Filter Topology
open scoped Topology

/-! ## 1. The record's function, and the multiplied-out cubic -/

/-- `f = 1 - 2M/r - Lam r^2/3`: the record's static spherical function with a cosmological constant
(`BHS1H.A5.fS M Lam`). -/
def fL (M Lam r : ℝ) : ℝ := 1 - 2*M/r - Lam*r^2/3

/-- `r * f`, multiplied out: continuous on all of `ℝ`. -/
def fw (M Lam r : ℝ) : ℝ := r - 2*M - Lam*r^3/3

/-- the lane's `f` is the record's `f`. -/
theorem fL_eq_record (M Lam r : ℝ) : fL M Lam r = BHS1H.A5.fS M Lam r := by
  unfold fL BHS1H.A5.fS
  ring

/-- `r f(r) = r - 2M - Lam r^3/3` for `r != 0`. -/
theorem fw_eq {M Lam r : ℝ} (hr : r ≠ 0) : r * fL M Lam r = fw M Lam r := by
  unfold fL fw
  field_simp

/-- the difference identity that drives every monotonicity statement below — pure algebra, no derivative. -/
theorem fw_sub_fw (M Lam x y : ℝ) :
    fw M Lam y - fw M Lam x = (y - x) * (1 - Lam*(y^2 + x*y + x^2)/3) := by
  unfold fw
  ring

/-- at a root the multiplied-out cubic vanishes: `Lam r^3 = 3r - 6M`. -/
theorem cubic_at_root {M Lam r : ℝ} (hr : r ≠ 0) (h : fL M Lam r = 0) :
    3*r - 6*M - Lam*r^3 = 0 := by
  have hz : (1 - 2*M/r - Lam*r^2/3) = 0 := h
  have h2 : 3*r*(1 - 2*M/r - Lam*r^2/3) = 3*r - 6*M - Lam*r^3 := by
    field_simp
    ring
  have h1 : 3*r*(1 - 2*M/r - Lam*r^2/3) = 0 := by rw [hz]; ring
  linarith [h1, h2]

/-! ## 2. Two positive roots, and no others -/

/-- the value at `2M`: `f(2M) = -4 Lam M^2/3 < 0`. -/
theorem fw_two_M {M Lam : ℝ} (hL : 0 < Lam) (hM : 0 < M) : fw M Lam (2*M) < 0 := by
  have h : fw M Lam (2*M) = -(8:ℝ)/3 * Lam * M^3 := by unfold fw; ring
  rw [h]
  have : 0 < Lam * M^3 := by positivity
  nlinarith

/-- the value at `3M`: `f(3M) = 1/3 - 3 Lam M^2`. -/
theorem fL_three_M {M Lam : ℝ} (hM : M ≠ 0) : fL M Lam (3*M) = 1/3 - 3*Lam*M^2 := by
  unfold fL
  field_simp
  ring

/-- the sign at `3M` under the critical bound: `f(3M) > 0`. -/
theorem fw_three_M {M Lam : ℝ} (hM : 0 < M) (h9 : 9*Lam*M^2 < 1) : 0 < fw M Lam (3*M) := by
  have h : fw M Lam (3*M) = M*(1 - 9*Lam*M^2) := by unfold fw; ring
  rw [h]
  nlinarith

/-- the far value: `f(3/sqrt Lam) = -6/sqrt Lam - 2M < 0`. -/
theorem fw_far {M Lam : ℝ} (hM : 0 < M) (hL : 0 < Lam) :
    fw M Lam (3/Real.sqrt Lam) < 0 := by
  have hs : 0 < Real.sqrt Lam := Real.sqrt_pos.mpr hL
  have hs0 : Real.sqrt Lam ≠ 0 := ne_of_gt hs
  have hs2 : Real.sqrt Lam ^ 2 = Lam := Real.sq_sqrt hL.le
  have h : fw M Lam (3/Real.sqrt Lam) = -6/Real.sqrt Lam - 2*M := by
    unfold fw
    field_simp
    ring_nf
    nlinarith [hs2]
  rw [h]
  have h6 : 0 < 6/Real.sqrt Lam + 2*M := by positivity
  have he : -6/Real.sqrt Lam - 2*M = -(6/Real.sqrt Lam + 2*M) := by ring
  rw [he]
  linarith

/-- `3M < 1/sqrt Lam`, i.e. `3M` lies strictly below the maximum of `f`. -/
theorem three_M_lt_inv_sqrt {M Lam : ℝ} (hM : 0 < M) (hL : 0 < Lam) (h9 : 9*Lam*M^2 < 1) :
    3*M < 1/Real.sqrt Lam := by
  have hs : 0 < Real.sqrt Lam := Real.sqrt_pos.mpr hL
  have hs2 : Real.sqrt Lam ^ 2 = Lam := Real.sq_sqrt hL.le
  have hsq : (3*M*Real.sqrt Lam)^2 < 1 := by nlinarith [h9, hs2]
  have hpos : 0 ≤ 3*M*Real.sqrt Lam := by positivity
  have hlt : 3*M*Real.sqrt Lam < 1 := by nlinarith [hsq, hpos]
  rw [← mul_lt_mul_iff_of_pos_right hs, one_div, inv_mul_cancel₀ (ne_of_gt hs)]
  exact hlt

/-- the black-hole root exists: `r_h in (2M, 3M)`. -/
theorem exists_root_black {M Lam : ℝ} (hM : 0 < M) (hL : 0 < Lam) (h9 : 9*Lam*M^2 < 1) :
    ∃ r, 2*M < r ∧ r < 3*M ∧ fL M Lam r = 0 := by
  have h2M : (2:ℝ)*M ≤ 3*M := by nlinarith
  have hcont : ContinuousOn (fw M Lam) (Set.Icc (2*M) (3*M)) := by
    unfold fw; fun_prop
  have hmem : (0:ℝ) ∈ Set.Ioo (fw M Lam (2*M)) (fw M Lam (3*M)) :=
    ⟨fw_two_M hL hM, fw_three_M hM h9⟩
  obtain ⟨r, hr, hfr⟩ := intermediate_value_Ioo h2M hcont hmem
  refine ⟨r, hr.1, hr.2, ?_⟩
  have hr0 : r ≠ 0 := by linarith [hr.1]
  have h := fw_eq (M := M) (Lam := Lam) hr0
  rw [← h] at hfr
  exact (mul_eq_zero.mp hfr).resolve_left hr0

/-- the cosmological root exists: `r_c in (3M, 3/sqrt Lam)`. -/
theorem exists_root_cosmo {M Lam : ℝ} (hM : 0 < M) (hL : 0 < Lam) (h9 : 9*Lam*M^2 < 1) :
    ∃ r, 3*M < r ∧ r < 3/Real.sqrt Lam ∧ fL M Lam r = 0 := by
  have hs : 0 < Real.sqrt Lam := Real.sqrt_pos.mpr hL
  have h3M : (3:ℝ)*M ≤ 3/Real.sqrt Lam := by
    have h1 := three_M_lt_inv_sqrt hM hL h9
    have h2 : (1:ℝ)/Real.sqrt Lam < 3/Real.sqrt Lam :=
      div_lt_div_of_pos_right (by norm_num) hs
    linarith
  have hcont : ContinuousOn (fw M Lam) (Set.Icc (3*M) (3/Real.sqrt Lam)) := by
    unfold fw; fun_prop
  have hmem : (0:ℝ) ∈ Set.Ioo (fw M Lam (3/Real.sqrt Lam)) (fw M Lam (3*M)) :=
    ⟨fw_far hM hL, fw_three_M hM h9⟩
  obtain ⟨r, hr, hfr⟩ := intermediate_value_Ioo' h3M hcont hmem
  refine ⟨r, hr.1, hr.2, ?_⟩
  have hr0 : r ≠ 0 := by linarith [hr.1]
  have h := fw_eq (M := M) (Lam := Lam) hr0
  rw [← h] at hfr
  exact (mul_eq_zero.mp hfr).resolve_left hr0

/-! ## 3. Unique where `fw` is monotone; exactly two positive roots -/

/-- `x * sqrt Lam < 1` for `x` in the left interval. -/
theorem mul_sqrt_lt_one {Lam x : ℝ} (hL : 0 < Lam) (hx : x < 1/Real.sqrt Lam) :
    x * Real.sqrt Lam < 1 := by
  have hs : 0 < Real.sqrt Lam := Real.sqrt_pos.mpr hL
  rw [one_div] at hx
  calc x * Real.sqrt Lam < (Real.sqrt Lam)⁻¹ * Real.sqrt Lam :=
        mul_lt_mul_of_pos_right hx hs
    _ = 1 := inv_mul_cancel₀ (ne_of_gt hs)

/-- `1 < x * sqrt Lam` for `x` in the right interval. -/
theorem one_lt_mul_sqrt {Lam x : ℝ} (hL : 0 < Lam) (hx : 1/Real.sqrt Lam < x) :
    1 < x * Real.sqrt Lam := by
  have hs : 0 < Real.sqrt Lam := Real.sqrt_pos.mpr hL
  rw [one_div] at hx
  calc (1:ℝ) = (Real.sqrt Lam)⁻¹ * Real.sqrt Lam := (inv_mul_cancel₀ (ne_of_gt hs)).symm
    _ < x * Real.sqrt Lam := mul_lt_mul_of_pos_right hx hs

/-- `Lam (x^2 + xy + y^2) < 3` on the left interval. -/
theorem Lam_sum_sq_lt_three {Lam x y : ℝ} (hL : 0 < Lam) (hx : 0 < x) (hy : 0 < y)
    (hxs : x * Real.sqrt Lam < 1) (hys : y * Real.sqrt Lam < 1) :
    Lam*(y^2 + x*y + x^2) < 3 := by
  have hs : 0 < Real.sqrt Lam := Real.sqrt_pos.mpr hL
  have hs2 : Real.sqrt Lam ^ 2 = Lam := Real.sq_sqrt hL.le
  have hxs' : 0 ≤ x * Real.sqrt Lam := le_of_lt (by positivity)
  have hys' : 0 ≤ y * Real.sqrt Lam := le_of_lt (by positivity)
  have h1 : Lam*x^2 < 1 := by
    have h : (x*Real.sqrt Lam)^2 < 1 := by nlinarith
    nlinarith [h, hs2]
  have h2 : Lam*y^2 < 1 := by
    have h : (y*Real.sqrt Lam)^2 < 1 := by nlinarith
    nlinarith [h, hs2]
  have h3 : Lam*(x*y) < 1 := by
    have h : (x*Real.sqrt Lam)*(y*Real.sqrt Lam) < 1 := by nlinarith
    nlinarith [h, hs2]
  nlinarith [h1, h2, h3]

/-- `3 < Lam (x^2 + xy + y^2)` on the right interval. -/
theorem three_lt_Lam_sum_sq {Lam x y : ℝ} (hL : 0 < Lam)
    (hx : 1 < x * Real.sqrt Lam) (hy : 1 < y * Real.sqrt Lam) :
    3 < Lam*(y^2 + x*y + x^2) := by
  have hs : 0 < Real.sqrt Lam := Real.sqrt_pos.mpr hL
  have hs2 : Real.sqrt Lam ^ 2 = Lam := Real.sq_sqrt hL.le
  have hx0 : 0 < x := by
    by_contra h
    have h' : x ≤ 0 := not_lt.mp h
    nlinarith [hx, h', hs]
  have hy0 : 0 < y := by
    by_contra h
    have h' : y ≤ 0 := not_lt.mp h
    nlinarith [hy, h', hs]
  have h1 : 1 < Lam*x^2 := by
    have h : 1 < (x*Real.sqrt Lam)^2 := by nlinarith
    nlinarith [h, hs2]
  have h2 : 1 < Lam*y^2 := by
    have h : 1 < (y*Real.sqrt Lam)^2 := by nlinarith
    nlinarith [h, hs2]
  have h3 : 1 < Lam*(x*y) := by
    have h : 1 < (x*Real.sqrt Lam)*(y*Real.sqrt Lam) := by nlinarith
    nlinarith [h, hs2]
  nlinarith [h1, h2, h3]

/-- `fw` is strictly increasing on `(0, 1/sqrt Lam)`. -/
theorem fw_strictMonoOn {M Lam : ℝ} (hL : 0 < Lam) :
    StrictMonoOn (fw M Lam) (Set.Ioo 0 (1/Real.sqrt Lam)) := by
  intro x hx y hy hxy
  have hxs := mul_sqrt_lt_one hL hx.2
  have hys := mul_sqrt_lt_one hL hy.2
  have hd : 0 < y - x := sub_pos.mpr hxy
  have hs : 0 < 1 - Lam*(y^2 + x*y + x^2)/3 := by
    have := Lam_sum_sq_lt_three hL hx.1 hy.1 hxs hys
    linarith
  have hpos : 0 < fw M Lam y - fw M Lam x := by
    rw [fw_sub_fw]
    exact mul_pos hd hs
  linarith

/-- `fw` is strictly decreasing on `(1/sqrt Lam, inf)`. -/
theorem fw_strictAntiOn {M Lam : ℝ} (hL : 0 < Lam) :
    StrictAntiOn (fw M Lam) (Set.Ioi (1/Real.sqrt Lam)) := by
  intro x hx y hy hxy
  have hxs := one_lt_mul_sqrt hL hx
  have hys := one_lt_mul_sqrt hL hy
  have hd : 0 < y - x := sub_pos.mpr hxy
  have hs : 1 - Lam*(y^2 + x*y + x^2)/3 < 0 := by
    have := three_lt_Lam_sum_sq hL hxs hys
    linarith
  have hmul : fw M Lam y - fw M Lam x < 0 := by
    rw [fw_sub_fw]
    exact mul_neg_of_pos_of_neg hd hs
  linarith

/-- at most one root on the left interval. -/
theorem root_unique_up {M Lam r1 r2 : ℝ} (hL : 0 < Lam)
    (h1 : r1 ∈ Set.Ioo 0 (1/Real.sqrt Lam)) (h2 : r2 ∈ Set.Ioo 0 (1/Real.sqrt Lam))
    (e1 : fw M Lam r1 = 0) (e2 : fw M Lam r2 = 0) : r1 = r2 := by
  by_contra hne
  rcases lt_or_gt_of_ne hne with h | h
  · have := fw_strictMonoOn (M := M) hL h1 h2 h
    rw [e1, e2] at this
    exact lt_irrefl 0 this
  · have := fw_strictMonoOn (M := M) hL h2 h1 h
    rw [e1, e2] at this
    exact lt_irrefl 0 this

/-- at most one root on the right interval. -/
theorem root_unique_down {M Lam r1 r2 : ℝ} (hL : 0 < Lam)
    (h1 : 1/Real.sqrt Lam < r1) (h2 : 1/Real.sqrt Lam < r2)
    (e1 : fw M Lam r1 = 0) (e2 : fw M Lam r2 = 0) : r1 = r2 := by
  by_contra hne
  rcases lt_or_gt_of_ne hne with h | h
  · have := fw_strictAntiOn (M := M) hL h1 h2 h
    rw [e1, e2] at this
    exact lt_irrefl 0 this
  · have := fw_strictAntiOn (M := M) hL h2 h1 h
    rw [e1, e2] at this
    exact lt_irrefl 0 this

/-- the value at `1/sqrt Lam`: `f = (2/3)/sqrt Lam - 2M`, strictly positive under the critical bound. -/
theorem fw_at_inv_sqrt {M Lam : ℝ} (hL : 0 < Lam) :
    fw M Lam (1/Real.sqrt Lam) = (2/3)/Real.sqrt Lam - 2*M := by
  have hs : 0 < Real.sqrt Lam := Real.sqrt_pos.mpr hL
  have hs0 : Real.sqrt Lam ≠ 0 := ne_of_gt hs
  have hs2 : Real.sqrt Lam ^ 2 = Lam := Real.sq_sqrt hL.le
  unfold fw
  field_simp
  ring_nf
  nlinarith [hs2]

theorem fw_at_inv_sqrt_pos {M Lam : ℝ} (hM : 0 < M) (hL : 0 < Lam) (h9 : 9*Lam*M^2 < 1) :
    0 < fw M Lam (1/Real.sqrt Lam) := by
  have hs : 0 < Real.sqrt Lam := Real.sqrt_pos.mpr hL
  have hs2 : Real.sqrt Lam ^ 2 = Lam := Real.sq_sqrt hL.le
  rw [fw_at_inv_sqrt hL]
  have hlt : 3*M < 1/Real.sqrt Lam := three_M_lt_inv_sqrt hM hL h9
  rw [div_eq_mul_inv] at hlt
  rw [div_eq_mul_inv]
  nlinarith [hlt, hs, inv_pos.mpr hs]

/-- **exactly two positive roots**, and no others. -/
theorem exists_two_roots {M Lam : ℝ} (hM : 0 < M) (hL : 0 < Lam) (h9 : 9*Lam*M^2 < 1) :
    ∃ rh rc, 2*M < rh ∧ rh < 3*M ∧ 3*M < rc ∧ rc < 3/Real.sqrt Lam ∧
      fL M Lam rh = 0 ∧ fL M Lam rc = 0 ∧
      ∀ r, 0 < r → fL M Lam r = 0 → r = rh ∨ r = rc := by
  obtain ⟨rh, hr1, hr2, hrh⟩ := exists_root_black hM hL h9
  obtain ⟨rc, hc1, hc2, hrc⟩ := exists_root_cosmo hM hL h9
  have h3lt : 3*M < 1/Real.sqrt Lam := three_M_lt_inv_sqrt hM hL h9
  -- fw forms
  have fwh : fw M Lam rh = 0 := by
    rw [← fw_eq (ne_of_gt (by linarith : (0:ℝ) < rh))]; rw [hrh]; ring
  have fwc : fw M Lam rc = 0 := by
    rw [← fw_eq (ne_of_gt (by linarith : (0:ℝ) < rc))]; rw [hrc]; ring
  have hrhi : rh ∈ Set.Ioo 0 (1/Real.sqrt Lam) := ⟨by linarith, by linarith⟩
  have hrci : 1/Real.sqrt Lam < rc := by
    rcases lt_or_ge (1/Real.sqrt Lam) rc with h | h
    · exact h
    · exfalso
      rcases lt_or_eq_of_le h with h' | h'
      · have hmono : fw M Lam (3*M) < fw M Lam rc :=
          fw_strictMonoOn (M := M) hL ⟨by linarith, h3lt⟩ ⟨by linarith, h'⟩
            (by linarith : 3*M < rc)
        rw [fwc] at hmono
        have hpos := fw_three_M hM h9
        linarith
      · rw [h'] at fwc
        have hpos := fw_at_inv_sqrt_pos hM hL h9
        linarith
  refine ⟨rh, rc, hr1, hr2, hc1, hc2, hrh, hrc, ?_⟩
  intro r hrpos hr
  have fwr : fw M Lam r = 0 := by
    rw [← fw_eq (ne_of_gt hrpos)]; rw [hr]; ring
  rcases lt_trichotomy r (1/Real.sqrt Lam) with h | h | h
  · left
    exact root_unique_up hL ⟨hrpos, h⟩ hrhi fwr fwh
  · right
    exfalso
    rw [h] at fwr
    have := fw_at_inv_sqrt_pos hM hL h9
    linarith
  · right
    exact root_unique_down hL h hrci fwr fwc

/-! ## 4. The derivative, and the surface gravities in closed form -/

theorem hasDerivAt_fL {M Lam r : ℝ} (hr : r ≠ 0) :
    HasDerivAt (fL M Lam) (2*M/r^2 - 2*Lam*r/3) r := by
  have h0 : HasDerivAt (fun s : ℝ => 2*M/s) (-(2*M)/r^2) r := by
    have h : HasDerivAt (fun s : ℝ => 2*M * s⁻¹) (2*M * -(r^2)⁻¹) r :=
      (hasDerivAt_inv hr).const_mul (2*M)
    have hv : (2*M * -(r^2)⁻¹) = (-(2*M)/r^2) := by field_simp
    have hf : (fun s : ℝ => 2*M * s⁻¹) = (fun s => 2*M/s) := by funext s; rw [div_eq_mul_inv]
    rwa [hv, hf] at h
  have h1 : HasDerivAt (fun s : ℝ => Lam*s^2/3) (2*Lam*r/3) r := by
    have h : HasDerivAt (fun s : ℝ => Lam/3 * s^2) (Lam/3 * ((2:ℕ) * r ^ ((2:ℕ) - 1))) r :=
      (hasDerivAt_pow 2 r).const_mul (Lam/3)
    have hv : Lam/3 * ((2:ℕ) * r ^ ((2:ℕ) - 1) : ℝ) = 2*Lam*r/3 := by
      rw [show (2:ℕ) - 1 = 1 by norm_num, pow_one]; ring
    have hf : (fun s : ℝ => Lam/3 * s^2) = (fun s => Lam*s^2/3) := by
      funext s; ring
    rwa [hv, hf] at h
  have hmain : HasDerivAt (fun s : ℝ => 1 - 2*M/s - Lam*s^2/3) (0 - (-(2*M)/r^2) - (2*Lam*r/3)) r :=
    ((hasDerivAt_const (x := r) (c := (1:ℝ))).sub h0).sub h1
  have hfun : (fun s : ℝ => 1 - 2*M/s - Lam*s^2/3) = fL M Lam := by
    funext s; unfold fL; ring
  rw [hfun] at hmain
  refine hmain.congr_deriv ?_
  ring

/-- **at a root** the derivative collapses to `2(3M - r)/r^2`: the root is simple unless `r = 3M`. -/
theorem deriv_at_root {M Lam r : ℝ} (hr : r ≠ 0) (h : fL M Lam r = 0) :
    2*M/r^2 - 2*Lam*r/3 = 2*(3*M - r)/r^2 := by
  have h3 : 3*r - 6*M - Lam*r^3 = 0 := cubic_at_root hr h
  field_simp
  nlinarith [h3]

/-- at a root, `1 - Lam r^2 = 2(3M - r)/r`. -/
theorem one_sub_Lam_sq {M Lam r : ℝ} (hr : r ≠ 0) (h : fL M Lam r = 0) :
    1 - Lam*r^2 = 2*(3*M - r)/r := by
  have h3 : 3*r - 6*M - Lam*r^3 = 0 := cubic_at_root hr h
  field_simp
  nlinarith [h3]

/-- **the surface gravity in closed form**: `|f'(r)|/2 = |3M - r|/r^2` at each root. -/
theorem kappa_closed {M Lam r : ℝ} (hr : 0 < r) (h : fL M Lam r = 0) :
    |2*M/r^2 - 2*Lam*r/3|/2 = |3*M - r|/r^2 := by
  rw [deriv_at_root (ne_of_gt hr) h]
  have hr2 : (0:ℝ) < r^2 := by positivity
  rw [abs_div, abs_of_pos hr2, abs_mul, abs_of_pos (by norm_num : (0:ℝ) < 2)]
  field_simp

/-- the equivalent form `kappa = |1 - Lam r^2|/(2 r)` at each root. -/
theorem kappa_closed_patch {M Lam r : ℝ} (hr : 0 < r) (h : fL M Lam r = 0) :
    |2*M/r^2 - 2*Lam*r/3|/2 = |1 - Lam*r^2|/(2*r) := by
  rw [kappa_closed hr h, one_sub_Lam_sq (ne_of_gt hr) h]
  have hr2 : (0:ℝ) < r^2 := by positivity
  rw [abs_div, abs_of_pos hr, abs_mul, abs_of_pos (by norm_num : (0:ℝ) < 2)]
  field_simp

/-- the black-hole root's surface gravity is positive: `r_h < 3M`. -/
theorem kappa_pos_black {M Lam r : ℝ} (h1 : 2*M < r) (h2 : r < 3*M) (_hL : 0 < Lam)
    (_h : fL M Lam r = 0) : 0 < (3*M - r)/r^2 := by
  have hr : (0:ℝ) < r := by linarith
  exact div_pos (by linarith) (by positivity)

/-- the cosmological root's surface gravity is positive: `3M < r_c`. -/
theorem kappa_pos_cosmo {M Lam r : ℝ} (hM : 0 < M) (h1 : 3*M < r) (_h : fL M Lam r = 0) :
    0 < (r - 3*M)/r^2 := by
  have hr : (0:ℝ) < r := by linarith
  exact div_pos (by linarith) (by positivity)

/-- **the `Lambda > 0` surface gravity is strictly below the Schwarzschild value** `1/(4M)`. -/
theorem kappa_lt_schwarzschild {M r : ℝ} (hM : 0 < M) (h1 : 2*M < r) (_h2 : r ≤ 3*M) :
    (3*M - r)/r^2 < 1/(4*M) := by
  have h4M : (0:ℝ) < 4*M := by positivity
  have hr : (0:ℝ) < r := by linarith
  have hprod : 0 < (r - 2*M)*(r + 6*M) := by nlinarith
  field_simp
  nlinarith [hprod]

/-- the `Lam = 0` control: at `r = 2M` the closed form gives the QW4 value `1/(4M)`. -/
theorem kappa_schwarzschild_control {M : ℝ} (hM : 0 < M) :
    |3*M - 2*M|/(2*M)^2 = 1/(4*M) := by
  have hM0 : M ≠ 0 := ne_of_gt hM
  rw [show (3:ℝ)*M - 2*M = M by ring, abs_of_pos hM]
  field_simp
  ring

/-! ## 5. The sign structure of `f` on the three intervals -/

theorem fw_pos_patch {M Lam rh rc r : ℝ} (hM : 0 < M) (hL : 0 < Lam) (h9 : 9*Lam*M^2 < 1)
    (fh : fw M Lam rh = 0) (fhi : rh ∈ Set.Ioo 0 (1/Real.sqrt Lam))
    (fc : fw M Lam rc = 0) (fci : 1/Real.sqrt Lam < rc)
    (h1 : rh < r) (h2 : r < rc) : 0 < fw M Lam r := by
  have hr : 0 < r := by linarith [fhi.1]
  rcases lt_trichotomy r (1/Real.sqrt Lam) with h | h | h
  · have := fw_strictMonoOn (M := M) hL fhi ⟨hr, h⟩ h1
    rwa [fh] at this
  · rw [h]; exact fw_at_inv_sqrt_pos hM hL h9
  · have := fw_strictAntiOn (M := M) hL h fci h2
    rwa [fc] at this

theorem fw_neg_below {M Lam rh r : ℝ} (hL : 0 < Lam)
    (fh : fw M Lam rh = 0) (fhi : rh ∈ Set.Ioo 0 (1/Real.sqrt Lam))
    (hr : 0 < r) (h : r < rh) : fw M Lam r < 0 := by
  have := fw_strictMonoOn (M := M) hL ⟨hr, by linarith [fhi.2]⟩ fhi h
  rwa [fh] at this

theorem fw_neg_above {M Lam rc r : ℝ} (hL : 0 < Lam)
    (fc : fw M Lam rc = 0) (fci : 1/Real.sqrt Lam < rc)
    (h : rc < r) : fw M Lam r < 0 := by
  have h1 : (1:ℝ)/Real.sqrt Lam < r := lt_trans fci h
  have := fw_strictAntiOn (M := M) hL fci h1 h
  rwa [fc] at this

theorem fL_pos_of_fw_pos {M Lam r : ℝ} (hr : 0 < r) (h : 0 < fw M Lam r) : 0 < fL M Lam r := by
  have he := fw_eq (M := M) (Lam := Lam) (ne_of_gt hr)
  rw [← he] at h
  exact pos_of_mul_pos_right h (le_of_lt hr)

theorem fL_neg_of_fw_neg {M Lam r : ℝ} (hr : 0 < r) (h : fw M Lam r < 0) : fL M Lam r < 0 := by
  have he := fw_eq (M := M) (Lam := Lam) (ne_of_gt hr)
  rw [← he] at h
  exact neg_of_mul_neg_right h (le_of_lt hr)

/-- **`f > 0` exactly on the static patch** (between the two roots). -/
theorem fL_pos_patch {M Lam rh rc r : ℝ} (hM : 0 < M) (hL : 0 < Lam) (h9 : 9*Lam*M^2 < 1)
    (fh : fw M Lam rh = 0) (fhi : rh ∈ Set.Ioo 0 (1/Real.sqrt Lam))
    (fc : fw M Lam rc = 0) (fci : 1/Real.sqrt Lam < rc)
    (h1 : rh < r) (h2 : r < rc) : 0 < fL M Lam r :=
  fL_pos_of_fw_pos (by linarith [fhi.1]) (fw_pos_patch hM hL h9 fh fhi fc fci h1 h2)

/-- `f < 0` below the black-hole root. -/
theorem fL_neg_below {M Lam rh r : ℝ} (hL : 0 < Lam)
    (fh : fw M Lam rh = 0) (fhi : rh ∈ Set.Ioo 0 (1/Real.sqrt Lam))
    (hr : 0 < r) (h : r < rh) : fL M Lam r < 0 :=
  fL_neg_of_fw_neg hr (fw_neg_below hL fh fhi hr h)

/-- `f < 0` above the cosmological root. -/
theorem fL_neg_above {M Lam rc r : ℝ} (hL : 0 < Lam)
    (fc : fw M Lam rc = 0) (fci : 1/Real.sqrt Lam < rc)
    (h : rc < r) : fL M Lam r < 0 := by
  have hs : 0 < Real.sqrt Lam := Real.sqrt_pos.mpr hL
  have hpos : (0:ℝ) < 1/Real.sqrt Lam := by positivity
  exact fL_neg_of_fw_neg (by linarith) (fw_neg_above hL fc fci h)

/-! ## 6. The static Killing field at each root -/

/-- `xi = kappa (V d_V - U d_U)`: its `U` component. -/
def xiU (kappa U : ℝ) : ℝ := -(kappa*U)

/-- `xi = kappa (V d_V - U d_U)`: its `V` component. -/
def xiV (kappa V : ℝ) : ℝ := kappa*V

/-- the norm `g(xi,xi) = -f` in the static chart. -/
def xiNorm (M Lam r : ℝ) : ℝ := -fL M Lam r

/-- **`xi` vanishes exactly at `U = V = 0`** in the horizon-`kappa` Kruskal chart: zero exactly on that
bifurcation sphere, nowhere else. -/
theorem xi_zero_iff {kappa U V : ℝ} (h : kappa ≠ 0) :
    (xiU kappa U = 0 ∧ xiV kappa V = 0) ↔ (U = 0 ∧ V = 0) := by
  constructor
  · rintro ⟨h1, h2⟩
    constructor
    · have : kappa*U = 0 := by
        unfold xiU at h1
        exact neg_eq_zero.mp h1
      exact (mul_eq_zero.mp this).resolve_left h
    · unfold xiV at h2
      exact (mul_eq_zero.mp h2).resolve_left h
  · rintro ⟨rfl, rfl⟩
    exact ⟨by simp [xiU], by simp [xiV]⟩

/-- at `U = V = 0` both components vanish (the bifurcation sphere of either horizon). -/
theorem xi_zero_at_B (kappa : ℝ) : xiU kappa 0 = 0 ∧ xiV kappa 0 = 0 := by
  exact ⟨by simp [xiU], by simp [xiV]⟩

/-- `xi` is null on each horizon (`g(xi,xi) = -f = 0` where `f = 0`), and it is NOT the zero vector there. -/
theorem xi_null_at_root {M Lam r : ℝ} (h : fL M Lam r = 0) : xiNorm M Lam r = 0 := by
  unfold xiNorm; rw [h]; ring

/-- `xi` is timelike exactly on the static patch. -/
theorem xi_timelike_on_patch {M Lam rh rc r : ℝ} (hM : 0 < M) (hL : 0 < Lam) (h9 : 9*Lam*M^2 < 1)
    (fh : fw M Lam rh = 0) (fhi : rh ∈ Set.Ioo 0 (1/Real.sqrt Lam))
    (fc : fw M Lam rc = 0) (fci : 1/Real.sqrt Lam < rc)
    (h1 : rh < r) (h2 : r < rc) : xiNorm M Lam r < 0 := by
  have := fL_pos_patch hM hL h9 fh fhi fc fci h1 h2
  unfold xiNorm; linarith

/-- `xi` is spacelike outside the static patch. -/
theorem xi_spacelike_outside {M Lam r : ℝ} (h : fL M Lam r < 0) : 0 < xiNorm M Lam r := by
  unfold xiNorm; linarith

/-- `xi`'s rate on a clock `T` in the horizon-`kappa` Kruskal chart. -/
def xiT (kappa : ℝ) (T : ℝ → ℝ → ℝ) (U V : ℝ) : ℝ :=
  kappa * (V * deriv (fun s => T U s) V - U * deriv (fun s => T s V) U)

/-- **the exact obstruction**: `xi(T)` vanishes at `U = V = 0` for EVERY clock and EVERY `kappa`. -/
theorem xiT_at_B (kappa : ℝ) (T : ℝ → ℝ → ℝ) : xiT kappa T 0 0 = 0 := by
  unfold xiT
  simp

/-- hence no clock has the record's unit static rate at either bifurcation sphere. -/
theorem no_unit_rate_clock (kappa : ℝ) (T : ℝ → ℝ → ℝ) : ¬ ∀ U V, xiT kappa T U V = 1 := by
  intro h
  have h0 := h 0 0
  rw [xiT_at_B] at h0
  exact zero_ne_one h0

/-! ## 7. The Kruskal-type metric identity at any simple root -/

/-- **one identity, any `f`, any `kappa`**: if `Omega kappa^2 U V = f` then the static form is the
Kruskal-type form `-Omega dU dV`. No `Lambda = 0` restriction — with the root's own `kappa` it holds at the
black-hole root and at the cosmological root alike. -/
theorem kruskal_metric_gen {f kappa Om U V dt dr : ℝ} (hf : f ≠ 0)
    (hUV : Om * kappa^2 * U * V = f) :
    -f*dt^2 + dr^2/f = -Om * (kappa*U*(dt - dr/f)) * (kappa*V*(dt + dr/f)) := by
  have hkey : -Om * (kappa*U*(dt - dr/f)) * (kappa*V*(dt + dr/f))
      = -(Om*kappa^2*U*V) * (dt^2 - (dr/f)^2) := by ring
  rw [hkey, hUV]
  field_simp
  ring

/-- the same identity for the record's `f` at a root of it. -/
theorem kruskal_metric_sds {M Lam kappa Om U V dt dr r : ℝ}
    (hf : fL M Lam r ≠ 0) (hUV : Om * kappa^2 * U * V = fL M Lam r) :
    -fL M Lam r*dt^2 + dr^2/fL M Lam r
      = -Om * (kappa*U*(dt - dr/fL M Lam r)) * (kappa*V*(dt + dr/fL M Lam r)) :=
  kruskal_metric_gen hf hUV

/-! ## 8. Novikov algebra: where the at-rest family lives, and which horizon it crosses -/

/-- `f'(R) < 0` exactly when `Lam R^3 > 3M`. -/
theorem fp_neg_iff {M Lam R : ℝ} (hR : 0 < R) :
    2*M/R^2 - 2*Lam*R/3 < 0 ↔ 3*M < Lam*R^3 := by
  have hpos : (0:ℝ) < 3*R^2 := by positivity
  have key : 2*M/R^2 - 2*Lam*R/3 = (6*M - 2*Lam*R^3)/(3*R^2) := by
    field_simp
    ring
  constructor
  · intro h
    rw [key] at h
    by_contra hc
    have hc' : 3*M - Lam*R^3 ≥ 0 := by
      have : ¬ (3*M < Lam*R^3) := hc
      linarith
    have : 0 ≤ (6*M - 2*Lam*R^3)/(3*R^2) :=
      div_nonneg (by linarith) (le_of_lt hpos)
    linarith
  · intro h
    rw [key]
    apply div_neg_of_neg_of_pos _ hpos
    linarith

/-- the direction of the initial acceleration of the observer at rest at `R`: outward iff `Lam R^3 > 3M`. -/
theorem accel_sign {M Lam R : ℝ} (hR : 0 < R) :
    (0 < -(2*M/R^2 - 2*Lam*R/3)/2) ↔ (3*M < Lam*R^3) := by
  rw [← fp_neg_iff hR]
  constructor <;> intro h <;> linarith

/-- the crossing speed at a root is `f(R) > 0`: the congruence reaches either horizon with non-zero speed. -/
theorem crossing_speed_pos {M Lam R ri : ℝ} (hR : 0 < fL M Lam R) (hi : fL M Lam ri = 0) :
    0 < fL M Lam R - fL M Lam ri := by
  rw [hi]; linarith

/-- **the at-rest family exists exactly on the static patch** (`E^2 = f(R) > 0`). -/
theorem at_rest_timelike_iff {M Lam rh rc R : ℝ} (hM : 0 < M) (hL : 0 < Lam) (h9 : 9*Lam*M^2 < 1)
    (fh : fw M Lam rh = 0) (fhi : rh ∈ Set.Ioo 0 (1/Real.sqrt Lam))
    (fc : fw M Lam rc = 0) (fci : 1/Real.sqrt Lam < rc)
    (hR : 0 < R) :
    (0 < fL M Lam R) ↔ (rh < R ∧ R < rc) := by
  constructor
  · intro h
    constructor
    · by_contra hc
      have h' : R ≤ rh := not_lt.mp hc
      rcases lt_or_eq_of_le h' with h'' | h''
      · have := fL_neg_below hL fh fhi hR h''
        linarith
      · rw [h''] at h
        have hfw : fw M Lam rh = 0 := fh
        rw [← fw_eq (ne_of_gt (by linarith [fhi.1] : (0:ℝ) < rh))] at hfw
        nlinarith [hfw]
    · by_contra hc
      have h' : rc ≤ R := not_lt.mp hc
      rcases lt_or_eq_of_le h' with h'' | h''
      · have := fL_neg_above hL fc fci h''
        linarith
      · rw [← h''] at h
        have hfw : fw M Lam rc = 0 := fc
        rw [← fw_eq (ne_of_gt (by linarith [fci] : (0:ℝ) < rc))] at hfw
        nlinarith [hfw]
  · intro ⟨h1, h2⟩
    exact fL_pos_patch hM hL h9 fh fhi fc fci h1 h2

/-! ## 9. The record's sample `M = 1`, `Lam = 1/100`, and the `Lam -> 0` control -/

theorem sqrt_hundredth : Real.sqrt (1/100 : ℝ) = 1/10 := by
  rw [show (1/100 : ℝ) = (1/10)^2 by norm_num]
  exact Real.sqrt_sq (by norm_num)

/-- the record's sample has two roots, bracketed: `2 < r_h < 3 < r_c < 30`. -/
theorem sample_two_roots :
    ∃ rh rc, 2 < rh ∧ rh < 3 ∧ 3 < rc ∧ rc < 30 ∧ fL 1 (1/100) rh = 0 ∧ fL 1 (1/100) rc = 0 ∧
      ∀ r, 0 < r → fL 1 (1/100) r = 0 → r = rh ∨ r = rc := by
  have h := exists_two_roots (M := 1) (Lam := 1/100) (by norm_num) (by norm_num) (by norm_num)
  obtain ⟨rh, rc, h1, h2, h3, h4, h5, h6, h7⟩ := h
  have h30 : (3:ℝ)/Real.sqrt (1/100) = 30 := by rw [sqrt_hundredth]; norm_num
  refine ⟨rh, rc, ?_, ?_, ?_, ?_, h5, h6, h7⟩
  · simpa using h1
  · simpa using h2
  · simpa using h3
  · rw [h30] at h4; exact h4

/-- at the sample's black-hole root the surface gravity is `(3-r)/r^2`. -/
theorem sample_kappa_black {r : ℝ} (h1 : 2 < r) (h2 : r < 3) (h : fL 1 (1/100) r = 0) :
    |2/r^2 - 2*(1/100)*r/3|/2 = (3 - r)/r^2 := by
  have hr : (0:ℝ) < r := by linarith
  have hk := kappa_closed (M := 1) (Lam := 1/100) hr h
  rw [show (3:ℝ)*1 - r = 3 - r by norm_num, abs_of_pos (by linarith : (0:ℝ) < 3 - r)] at hk
  simpa using hk

/-- at the sample's cosmological root the surface gravity is `(r-3)/r^2`. -/
theorem sample_kappa_cosmo {r : ℝ} (h1 : 3 < r) (h : fL 1 (1/100) r = 0) :
    |2/r^2 - 2*(1/100)*r/3|/2 = (r - 3)/r^2 := by
  have hr : (0:ℝ) < r := by linarith
  have hk := kappa_closed (M := 1) (Lam := 1/100) hr h
  rw [show (3:ℝ)*1 - r = -(r - 3) by ring, abs_neg, abs_of_pos (by linarith : (0:ℝ) < r - 3)] at hk
  simpa using hk

/-! ## 10. Root-only forms, and the critical value of `Lam` -/

/-- `Lam (r_h^2 + r_h r_c + r_c^2) = 3`: the cosmological constant is fixed by the two roots. -/
theorem Lam_mul_Q {M Lam rh rc : ℝ} (hne : rh ≠ rc)
    (hh : fL M Lam rh = 0) (hc : fL M Lam rc = 0) (hhr : rh ≠ 0) (hcr : rc ≠ 0) :
    Lam*(rh^2 + rh*rc + rc^2) = 3 := by
  have h1 := cubic_at_root hhr hh
  have h2 := cubic_at_root hcr hc
  have key : (rh - rc) * (3 - Lam*(rh^2 + rh*rc + rc^2)) = 0 := by
    have e : (rh - rc) * (3 - Lam*(rh^2 + rh*rc + rc^2))
        = (3*rh - Lam*rh^3) - (3*rc - Lam*rc^3) := by ring
    rw [e]
    linarith
  have hne' : rh - rc ≠ 0 := sub_ne_zero.mpr hne
  have := (mul_eq_zero.mp key).resolve_left hne'
  linarith

/-- `2M (r_h^2 + r_h r_c + r_c^2) = r_h r_c (r_h + r_c)`: the mass is fixed by the two roots. -/
theorem two_M_from_roots {M Lam rh rc : ℝ} (hne : rh ≠ rc)
    (hh : fL M Lam rh = 0) (hc : fL M Lam rc = 0) (hhr : rh ≠ 0) (hcr : rc ≠ 0) :
    2*M*(rh^2 + rh*rc + rc^2) = rh*rc*(rh + rc) := by
  have hQ := Lam_mul_Q hne hh hc hhr hcr
  have h1 := cubic_at_root hhr hh
  have h1' : 6*M = 3*rh - Lam*rh^3 := by linarith
  have key : 6*M*(rh^2 + rh*rc + rc^2) = 3*rh*(rh^2 + rh*rc + rc^2) - 3*rh^3 := by
    have hLQ : Lam*rh^3*(rh^2 + rh*rc + rc^2) = 3*rh^3 := by
      calc Lam*rh^3*(rh^2 + rh*rc + rc^2)
          = rh^3*(Lam*(rh^2 + rh*rc + rc^2)) := by ring
        _ = rh^3*3 := by rw [hQ]
        _ = 3*rh^3 := by ring
    calc 6*M*(rh^2 + rh*rc + rc^2)
        = (3*rh - Lam*rh^3)*(rh^2 + rh*rc + rc^2) := by rw [h1']
      _ = 3*rh*(rh^2 + rh*rc + rc^2) - Lam*rh^3*(rh^2 + rh*rc + rc^2) := by ring
      _ = 3*rh*(rh^2 + rh*rc + rc^2) - 3*rh^3 := by rw [hLQ]
  nlinarith [key]

/-- **the surface gravities in terms of the two roots only** (division-free form). -/
theorem kappa_root_forms {M Lam rh rc : ℝ} (hne : rh ≠ rc)
    (hh : fL M Lam rh = 0) (hc : fL M Lam rc = 0) (hhr : rh ≠ 0) (hcr : rc ≠ 0) :
    (3*M - rh) * (2*(rh^2 + rh*rc + rc^2)) = rh*(rc - rh)*(rc + 2*rh) ∧
      (rc - 3*M) * (2*(rh^2 + rh*rc + rc^2)) = rc*(rc - rh)*(rh + 2*rc) := by
  have hM := two_M_from_roots hne hh hc hhr hcr
  constructor <;> nlinarith [hM]

/-- **if `f > 0` anywhere then `9 Lam M^2 < 1`**: the critical bound is necessary. -/
theorem nineLamMsq_lt_one {M Lam r : ℝ} (hM : 0 < M) (hr : 0 < r) (h : 0 < fL M Lam r) :
    9*Lam*M^2 < 1 := by
  have h1 : 0 < (1 - 2*M/r - Lam*r^2/3) * (3*r^2) := mul_pos h (by positivity)
  have h2 : (1 - 2*M/r - Lam*r^2/3) * (3*r^2) = 3*r^2 - 6*M*r - Lam*r^4 := by
    field_simp
    ring
  rw [h2] at h1
  have h3 : Lam*r^4 < 3*r^2 - 6*M*r := by linarith
  have h4 : 0 ≤ r*(r - 3*M)^2*(r + 6*M) := by
    have h6 : (0:ℝ) < r + 6*M := by linarith
    exact mul_nonneg (mul_nonneg (le_of_lt hr) (sq_nonneg _)) (le_of_lt h6)
  have h5 : 27*M^2*r^2 - 54*M^3*r ≤ r^4 := by nlinarith [h4]
  have hr4 : 0 < r^4 := by positivity
  have h3' : 9*M^2*Lam*r^4 < 9*M^2*(3*r^2 - 6*M*r) := by
    have hm := mul_lt_mul_of_pos_left h3 (by positivity : (0:ℝ) < 9*M^2)
    linarith [hm]
  nlinarith [h3', h5, hr4]

/-- at or beyond the critical value there is no positive root: `f <= 0` everywhere on `r > 0`
(the degenerate/Nariai value `Lam = 1/(9M^2)` gives `r = 3M`, `f' = 0`, `kappa = 0`). -/
theorem fL_nonpos_of_crit {M Lam r : ℝ} (hM : 0 < M) (hr : 0 < r) (h9 : 1 ≤ 9*Lam*M^2) :
    fL M Lam r ≤ 0 := by
  by_contra h
  have h' : 0 < fL M Lam r := not_le.mp h
  have := nineLamMsq_lt_one hM hr h'
  linarith

/-- the frozen name for `f(3M)`. -/
theorem fL_at_3M {M Lam : ℝ} (hM : M ≠ 0) : fL M Lam (3*M) = 1/3 - 3*Lam*M^2 :=
  fL_three_M hM

/-- the frozen name for `g(xi,xi) = -f` in the static chart. -/
theorem xi_norm_static (M Lam r : ℝ) : xiNorm M Lam r = -fL M Lam r := rfl

/-- the `Lam -> 0` control at the degenerate point: `kappa = 0` when `r = 3M` (Nariai). -/
theorem kappa_zero_nariai {M : ℝ} : |3*M - 3*M|/(3*M)^2 = 0 := by
  rw [show (3:ℝ)*M - 3*M = 0 by ring]
  simp

/-! ## 11. Simplicity at each root, `f(3M) > 0`, the Nariai value, and the sample brackets -/

/-- at a root other than `r = 3M` the root is simple: `f'(r) != 0`. -/
theorem deriv_ne_zero_at_root {M Lam r : ℝ} (_hM : 0 < M) (hr : r ≠ 0)
    (h : fL M Lam r = 0) (h3 : r ≠ 3*M) : 2*M/r^2 - 2*Lam*r/3 ≠ 0 := by
  rw [deriv_at_root hr h]
  have hr2 : (0:ℝ) < r^2 := by positivity
  intro hzero
  have hnum : 2*(3*M - r) = 0 := by
    rcases div_eq_zero_iff.mp hzero with h' | h'
    · exact h'
    · exact absurd h' (ne_of_gt hr2)
  exact h3 (by linarith)

/-- the black-hole root is where `f` increases through zero: `f'(r_h) > 0`, i.e. `eps_h = +1`. -/
theorem deriv_pos_black {M Lam r : ℝ} (h1 : 2*M < r) (h2 : r < 3*M) (h : fL M Lam r = 0) :
    0 < 2*M/r^2 - 2*Lam*r/3 := by
  have hr : (0:ℝ) < r := by linarith
  rw [deriv_at_root (ne_of_gt hr) h]
  exact div_pos (by linarith) (by positivity)

/-- the cosmological root is where `f` decreases through zero: `f'(r_c) < 0`, i.e. `eps_c = -1`. -/
theorem deriv_neg_cosmo {M Lam r : ℝ} (hM : 0 < M) (h1 : 3*M < r) (h : fL M Lam r = 0) :
    2*M/r^2 - 2*Lam*r/3 < 0 := by
  have hr : (0:ℝ) < r := by linarith
  rw [deriv_at_root (ne_of_gt hr) h]
  exact div_neg_of_neg_of_pos (by linarith) (by positivity)

/-- `f(3M) > 0` under the critical bound. -/
theorem fL_pos_three_M {M Lam : ℝ} (hM : 0 < M) (h9 : 9*Lam*M^2 < 1) :
    0 < fL M Lam (3*M) := by
  rw [fL_three_M (ne_of_gt hM)]
  nlinarith

/-- equality in `kappa <= 1/(4M)` happens only at `r = 2M` (the `Lam = 0` value is the limit
`r_h -> 2M`, never attained at `Lam > 0`). -/
theorem kappa_eq_schwarzschild_iff {M r : ℝ} (hM : 0 < M) (hr : 0 < r) :
    (3*M - r)/r^2 = 1/(4*M) ↔ r = 2*M := by
  have hM0 : M ≠ 0 := ne_of_gt hM
  have hr2 : (0:ℝ) < r^2 := by positivity
  constructor
  · intro h
    have h' : 4*M*(3*M - r) = r^2 := by
      field_simp at h
      linarith
    have hfac : (r - 2*M)*(r + 6*M) = 0 := by nlinarith [h']
    rcases mul_eq_zero.mp hfac with h2 | h2
    · linarith
    · nlinarith
  · intro h
    rw [h]
    field_simp
    ring

/-- the degenerate (Nariai) value `Lam = 1/(9M^2)`: `r = 3M` is a root. -/
theorem nariai_root {M Lam : ℝ} (hM : M ≠ 0) (h9 : 9*Lam*M^2 = 1) : fL M Lam (3*M) = 0 := by
  rw [fL_three_M hM]
  nlinarith [h9]

/-- at the Nariai value the derivative vanishes at `r = 3M`. -/
theorem nariai_deriv_zero {M Lam : ℝ} (hM : 0 < M) (h9 : 9*Lam*M^2 = 1) :
    2*M/(3*M)^2 - 2*Lam*(3*M)/3 = 0 := by
  have hM0 : M ≠ 0 := ne_of_gt hM
  field_simp
  nlinarith [h9]

/-- at the Nariai value the surface gravity is zero: `kappa = 0`. -/
theorem nariai_kappa_zero {M Lam : ℝ} (hM : 0 < M) (h9 : 9*Lam*M^2 = 1) :
    |2*M/(3*M)^2 - 2*Lam*(3*M)/3|/2 = 0 := by
  rw [nariai_deriv_zero hM h9]
  simp

/-- on the horizon `{U = 0}` (e.g. at `V = 1`) the static Killing field is NOT zero as a vector. -/
theorem xi_nonzero_on_horizon {kappa : ℝ} (h : kappa ≠ 0) :
    xiU kappa 0 = 0 ∧ xiV kappa 1 ≠ 0 := by
  constructor
  · simp [xiU]
  · unfold xiV
    simpa using h

/-- the acceleration of the at-rest observer vanishes exactly at `Lam R^3 = 3M` (the `r_m` static
geodesic, the maximum of `f`). -/
theorem accel_zero_iff {M Lam R : ℝ} (hR : 0 < R) :
    (2*M/R^2 - 2*Lam*R/3 = 0) ↔ (Lam*R^3 = 3*M) := by
  have hpos : (0:ℝ) < 3*R^2 := by positivity
  have key : 2*M/R^2 - 2*Lam*R/3 = (6*M - 2*Lam*R^3)/(3*R^2) := by
    field_simp
    ring
  rw [key, div_eq_zero_iff]
  constructor
  · rintro (h | h)
    · linarith
    · exact absurd h (ne_of_gt hpos)
  · intro h
    left
    linarith

/-- the sample values at the rational bracket points: `f(2.02) < 0 < f(2.03)`. -/
theorem sample_bracket_black :
    fL 1 (1/100) (202/100) < 0 ∧ 0 < fL 1 (1/100) (203/100) := by
  constructor <;> norm_num [fL]

/-- the sample values at the rational bracket points: `f(16.2) > 0 > f(16.3)`. -/
theorem sample_bracket_cosmo :
    0 < fL 1 (1/100) (162/10) ∧ fL 1 (1/100) (163/10) < 0 := by
  constructor <;> norm_num [fL]

/-- a root of the sample in `(2.02, 2.03)`, from the sign change (IVT). -/
theorem sample_root_black_bracket :
    ∃ rh, 202/100 < rh ∧ rh < 203/100 ∧ fL 1 (1/100) rh = 0 := by
  have hb := sample_bracket_black
  have hcont : ContinuousOn (fw 1 (1/100)) (Set.Icc (202/100) (203/100)) := by
    unfold fw; fun_prop
  have hmem : (0:ℝ) ∈ Set.Ioo (fw 1 (1/100) (202/100)) (fw 1 (1/100) (203/100)) := by
    have e1 : fw 1 (1/100) (202/100) = (202/100) * fL 1 (1/100) (202/100) := by
      rw [← fw_eq (M := 1) (Lam := 1/100) (by norm_num : (202/100:ℝ) ≠ 0)]
    have e2 : fw 1 (1/100) (203/100) = (203/100) * fL 1 (1/100) (203/100) := by
      rw [← fw_eq (M := 1) (Lam := 1/100) (by norm_num : (203/100:ℝ) ≠ 0)]
    rw [e1, e2]
    exact ⟨mul_neg_of_pos_of_neg (by norm_num) hb.1, mul_pos (by norm_num) hb.2⟩
  obtain ⟨r, hr, hfr⟩ := intermediate_value_Ioo (by norm_num : (202/100:ℝ) ≤ 203/100) hcont hmem
  refine ⟨r, hr.1, hr.2, ?_⟩
  have hr0 : r ≠ 0 := by linarith [hr.1]
  have h := fw_eq (M := 1) (Lam := 1/100) hr0
  rw [← h] at hfr
  exact (mul_eq_zero.mp hfr).resolve_left hr0

/-- a root of the sample in `(16.2, 16.3)`, from the sign change (IVT). -/
theorem sample_root_cosmo_bracket :
    ∃ rc, 162/10 < rc ∧ rc < 163/10 ∧ fL 1 (1/100) rc = 0 := by
  have hb := sample_bracket_cosmo
  have hcont : ContinuousOn (fw 1 (1/100)) (Set.Icc (162/10) (163/10)) := by
    unfold fw; fun_prop
  have hmem : (0:ℝ) ∈ Set.Ioo (fw 1 (1/100) (163/10)) (fw 1 (1/100) (162/10)) := by
    have e1 : fw 1 (1/100) (163/10) = (163/10) * fL 1 (1/100) (163/10) := by
      rw [← fw_eq (M := 1) (Lam := 1/100) (by norm_num : (163/10:ℝ) ≠ 0)]
    have e2 : fw 1 (1/100) (162/10) = (162/10) * fL 1 (1/100) (162/10) := by
      rw [← fw_eq (M := 1) (Lam := 1/100) (by norm_num : (162/10:ℝ) ≠ 0)]
    rw [e1, e2]
    exact ⟨mul_neg_of_pos_of_neg (by norm_num) hb.2, mul_pos (by norm_num) hb.1⟩
  obtain ⟨r, hr, hfr⟩ := intermediate_value_Ioo' (by norm_num : (162/10:ℝ) ≤ 163/10) hcont hmem
  refine ⟨r, hr.1, hr.2, ?_⟩
  have hr0 : r ≠ 0 := by linarith [hr.1]
  have h := fw_eq (M := 1) (Lam := 1/100) hr0
  rw [← h] at hfr
  exact (mul_eq_zero.mp hfr).resolve_left hr0

/-- **the record's sample, tightly bracketed**: the two positive roots of `r^3 - 300 r + 600 = 0`
lie in `(2.02, 2.03)` and `(16.2, 16.3)`, and they are the only two. -/
theorem sample_two_roots_tight :
    ∃ rh rc, 202/100 < rh ∧ rh < 203/100 ∧ 162/10 < rc ∧ rc < 163/10 ∧
      fL 1 (1/100) rh = 0 ∧ fL 1 (1/100) rc = 0 ∧
      ∀ r, 0 < r → fL 1 (1/100) r = 0 → r = rh ∨ r = rc := by
  obtain ⟨rh, hb1, hb2, hb3⟩ := sample_root_black_bracket
  obtain ⟨rc, hc1, hc2, hc3⟩ := sample_root_cosmo_bracket
  have h10 : (1:ℝ)/Real.sqrt (1/100) = 10 := by rw [sqrt_hundredth]; norm_num
  have hfw_rh : fw 1 (1/100) rh = 0 := by
    rw [← fw_eq (by linarith : (rh:ℝ) ≠ 0)]; rw [hb3]; ring
  have hfw_rc : fw 1 (1/100) rc = 0 := by
    rw [← fw_eq (by linarith : (rc:ℝ) ≠ 0)]; rw [hc3]; ring
  refine ⟨rh, rc, hb1, hb2, hc1, hc2, hb3, hc3, ?_⟩
  intro r hr hr0
  have hfw_r : fw 1 (1/100) r = 0 := by
    rw [← fw_eq (ne_of_gt hr)]; rw [hr0]; ring
  rcases lt_trichotomy r 10 with h | h | h
  · left
    refine root_unique_up (M := 1) (Lam := 1/100) (by norm_num) ?_ ?_ hfw_r hfw_rh
    · refine ⟨hr, ?_⟩
      rw [h10]; exact h
    · refine ⟨by linarith, ?_⟩
      rw [h10]; linarith
  · exfalso
    have hpos : 0 < fw 1 (1/100) (10:ℝ) := by
      have := fw_at_inv_sqrt_pos (M := 1) (Lam := 1/100) (by norm_num) (by norm_num) (by norm_num)
      rwa [h10] at this
    rw [h] at hfw_r
    linarith
  · right
    refine root_unique_down (M := 1) (Lam := 1/100) (by norm_num) ?_ ?_ hfw_r hfw_rc
    · rw [h10]; exact h
    · rw [h10]; linarith

end QW5B7L

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
