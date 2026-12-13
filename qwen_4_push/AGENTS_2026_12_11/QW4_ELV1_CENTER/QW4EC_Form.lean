import ELV1.Galaxy5
import ELV1.Slice6
import ELV1.IdentityG5
import ELV1.Grow7
import ELV1.Smooth5
import ELV1.Integrate5

/-!
# QW4EC_Form — the record's galaxy medium: explicit form, symmetry, regularity (C-a, C-b, C-c)

Lane QW4_ELV1_CENTER, wave 2026-12-11. Criteria: `FROZEN_CRITERIA.md` (committed alone, before any
script, Lean file or build output existed in this folder). Carl's decision (2026-12-11).
Information only: this adopts nothing and changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled (neither footing enters: every statement here is parameter-free in a0).

`GALift a0 k R0 i j z = galG a0 k R0 i j (Fin.tail z)` is the record's galaxy medium `galG`
(ELV1.Galaxy5) lifted to spacetime by dropping the time coordinate. `galG` is form B's flux `Jv`
linearised about the monopole `vGal`: `galG i j x = <DJv(vGal x) e_j, e_i>`.

* C-a `galG_explicit`: for x with `sq3 x != 0`,
  galG i j x = (g/(a0+g)) (if i = j then 1 else 0) + (a0 g/(a0+g)^2) (x i x j / sq3 x), g = gGal x.
* C-b `galG_comm`, `GALift_comm`: symmetry of the medium (the record never proved it although its
  energy theorem `energy_conservedW` asks it).
* C-c `galG_zero_centre`, `galG_contDiffAt`, `galG_bound`, and the lifted `GALift_...` versions:
  the medium vanishes at the centre, is C^2 off the centre, and is O(|x|) at the centre.
-/

open Set Filter Topology MeasureTheory Finset

namespace QW4EC

open ELV1.D3

/-- the record's galaxy medium lifted to spacetime: G i j z = galG a0 k R0 i j (tail z) -/
noncomputable def GALift (a0 k R0 : ℝ) (i j : Fin 3) (z : Fin 4 → ℝ) : ℝ :=
  galG a0 k R0 i j (Fin.tail z)

theorem GALift_emb (a0 k R0 : ℝ) (i j : Fin 3) (t : ℝ) (y : Fin 3 → ℝ) :
    GALift a0 k R0 i j (emb t y) = galG a0 k R0 i j y := by
  rw [GALift, tail_emb]

theorem continuous_GALift {a0 k R0 : ℝ} (ha : 0 < a0) (hR0 : 0 < R0) (i j : Fin 3) :
    Continuous (GALift a0 k R0 i j) :=
  (continuous_galG ha hR0 i j).comp (continuous_pi fun _ => continuous_apply _)

/-! ## the coordinate projection `Fin.tail` as a continuous linear map -/

def tailLM : (Fin 4 → ℝ) →ₗ[ℝ] (Fin 3 → ℝ) where
  toFun := Fin.tail
  map_add' := by intro a b; funext i; rfl
  map_smul' := by intro c a; funext i; rfl

noncomputable def tailCLM : (Fin 4 → ℝ) →L[ℝ] (Fin 3 → ℝ) := tailLM.toContinuousLinearMap

theorem tailCLM_apply (z : Fin 4 → ℝ) : tailCLM z = Fin.tail z := rfl

theorem tailCLM_single_zero : tailCLM (Pi.single 0 (1 : ℝ) : Fin 4 → ℝ) = 0 := by
  funext i
  have h2 : (Fin.tail (Pi.single 0 (1 : ℝ) : Fin 4 → ℝ)) i = 0 := by
    simp [Fin.tail, Pi.single_apply, Fin.succ_ne_zero i]
  simpa [tailCLM, tailLM] using h2

theorem GALift_eq_comp (a0 k R0 : ℝ) (i j : Fin 3) :
    GALift a0 k R0 i j = fun z : Fin 4 → ℝ => galG a0 k R0 i j (tailCLM z) := by
  funext z
  rw [GALift, tailCLM_apply]

/-! ## C-a: the explicit form of the medium -/

/-- galG is the i-th component of the derivative of Jv at vGal -/
theorem galG_apply (a0 k R0 : ℝ) (i j : Fin 3) (x : Fin 3 → ℝ) :
    galG a0 k R0 i j x =
      ((fderiv ℝ (Jv (n := 2) a0) (vGal k R0 x)) (EuclideanSpace.single j 1) : Eu 2) i := by
  rw [galG, EuclideanSpace.inner_single_right]
  simp

/-- the components of the monopole field vGal -/
theorem vGal_apply (k R0 : ℝ) (x : Fin 3 → ℝ) (m : Fin 3) :
    vGal k R0 x m = k * x m / (R0 ^ 2 + sq3 x) := by
  simp [vGal]

/-- C-a: THE EXPLICIT FORM OF THE GALAXY MEDIUM (the k = 0 case included, both sides 0) -/
theorem galG_explicit {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    (i j : Fin 3) {x : Fin 3 → ℝ} (hx : sq3 x ≠ 0) :
    galG a0 k R0 i j x =
      gGal k R0 x / (a0 + gGal k R0 x) * (if i = j then (1 : ℝ) else 0) +
      a0 * gGal k R0 x / (a0 + gGal k R0 x) ^ 2 * (x i * x j / sq3 x) := by
  have hx0 : x ≠ 0 := fun h => hx (by simp [h, sq3])
  have hs : 0 < sq3 x := sq3_pos hx0
  set r := Real.sqrt (sq3 x) with hrdef
  have hr0 : 0 < r := Real.sqrt_pos.2 hs
  have hr2 : r ^ 2 = sq3 x := Real.sq_sqrt hs.le
  set D := R0 ^ 2 + r ^ 2 with hDdef
  have hD0 : 0 < D := by positivity
  have hDval : D = R0 ^ 2 + sq3 x := by rw [hDdef, hr2]
  have hgval : gGal k R0 x = k * r / D := by
    unfold gGal
    rw [← hDval, ← hrdef]
  rcases eq_or_lt_of_le hk with hk0 | hkp
  · subst hk0
    have hv : vGal 0 R0 x = 0 := by
      ext m
      simp [vGal]
    rw [galG_apply, hv, (Jv_hasFDerivAt_zero (n := 2) ha).fderiv]
    simp [gGal]
  · have hv : vGal k R0 x ≠ 0 := by
      intro h
      have := norm_vGal hkp.le hR0 x
      rw [h, norm_zero] at this
      have hpos : 0 < gGal k R0 x := by
        rw [hgval]
        positivity
      linarith
    rw [galG_apply, (Jv_hasFDerivAt ha hv).fderiv]
    simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply,
      ContinuousLinearMap.smulRight_apply, ContinuousLinearMap.id_apply, PiLp.add_apply,
      PiLp.smul_apply, smul_eq_mul]
    have hD' : fderiv ℝ (fun w : Eu 2 => ‖w‖) (vGal k R0 x) (EuclideanSpace.single j 1) =
        (vGal k R0 x) j / ‖vGal k R0 x‖ := by
      have h := fderiv_norm_apply hv (EuclideanSpace.single j 1)
      rw [EuclideanSpace.inner_single_right] at h
      simp only [one_mul] at h
      have h2 : ‖vGal k R0 x‖ *
          fderiv ℝ (fun w : Eu 2 => ‖w‖) (vGal k R0 x) (EuclideanSpace.single j 1) =
          vGal k R0 x j := by simpa using h
      rw [← h2]
      field_simp
    rw [hD']
    rw [norm_vGal hkp.le hR0 x, hgval]
    have hvi : vGal k R0 x i = k * x i / D := by rw [vGal_apply, ← hDval]
    have hvj : vGal k R0 x j = k * x j / D := by rw [vGal_apply, ← hDval]
    rw [hvi, hvj, ← hr2]
    have hsingle1 : (EuclideanSpace.single i (1 : ℝ) : Eu 2) i = 1 := by
      simp [PiLp.single_apply]
    by_cases hij : i = j
    · subst hij
      simp only [hsingle1, if_pos rfl, ite_true]
      field_simp
      try ring
    · have hsingle0 : (EuclideanSpace.single j (1 : ℝ) : Eu 2) i = 0 := by
        simp [PiLp.single_apply, hij]
      rw [hsingle0, if_neg hij]
      field_simp

/-! ## C-b: symmetry -/

/-- galG vanishes at the spatial origin -/
theorem galG_zero_centre {a0 k R0 : ℝ} (ha : 0 < a0) (i j : Fin 3) :
    galG a0 k R0 i j 0 = 0 := by
  have hv : vGal k R0 (0 : Fin 3 → ℝ) = 0 := by
    ext m
    simp [vGal]
  rw [galG_apply, hv, (Jv_hasFDerivAt_zero (n := 2) ha).fderiv]
  simp

/-- C-b: the medium is symmetric -/
theorem galG_comm {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    (i j : Fin 3) (x : Fin 3 → ℝ) : galG a0 k R0 i j x = galG a0 k R0 j i x := by
  rcases eq_or_ne x 0 with rfl | hx
  · rw [galG_zero_centre ha, galG_zero_centre ha]
  · have hs : sq3 x ≠ 0 := (sq3_pos hx).ne'
    rw [galG_explicit ha hk hR0 i j hs, galG_explicit ha hk hR0 j i hs]
    by_cases hij : i = j
    · subst hij
      simp only [if_pos rfl]
    · rw [if_neg hij, if_neg (Ne.symm hij), mul_comm (x j) (x i)]

theorem GALift_comm {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    (i j : Fin 3) (z : Fin 4 → ℝ) : GALift a0 k R0 i j z = GALift a0 k R0 j i z :=
  galG_comm ha hk hR0 i j (Fin.tail z)

/-! ## C-c: regularity -/

theorem contDiff_sq3_fin3 : ContDiff ℝ 2 (fun y : Fin 3 → ℝ => sq3 y) := by
  unfold sq3
  fun_prop

/-- C-c (ii): the medium is C^2 off the centre -/
theorem galG_contDiffAt {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    (i j : Fin 3) {x : Fin 3 → ℝ} (hx : sq3 x ≠ 0) : ContDiffAt ℝ 2 (galG a0 k R0 i j) x := by
  have hs : 0 < sq3 x := lt_of_le_of_ne (sq3_nonneg x) (Ne.symm hx)
  have hopen : IsOpen {y : Fin 3 → ℝ | sq3 y ≠ 0} :=
    isOpen_compl_singleton.preimage continuous_sq3
  have hev : galG a0 k R0 i j =ᶠ[𝓝 x] fun y =>
      gGal k R0 y / (a0 + gGal k R0 y) * (if i = j then (1 : ℝ) else 0) +
      a0 * gGal k R0 y / (a0 + gGal k R0 y) ^ 2 * (y i * y j / sq3 y) := by
    filter_upwards [hopen.mem_nhds hx] with y hy
    exact galG_explicit ha hk hR0 i j hy
  refine ContDiffAt.congr_of_eventuallyEq ?_ hev
  have hsq3 : ContDiffAt ℝ 2 (fun y : Fin 3 → ℝ => sq3 y) x := contDiff_sq3_fin3.contDiffAt
  have hsqrt : ContDiffAt ℝ 2 (fun y : Fin 3 → ℝ => Real.sqrt (sq3 y)) x :=
    ContDiffAt.sqrt hsq3 hs.ne'
  have hden : (fun y : Fin 3 → ℝ => R0 ^ 2 + sq3 y) x ≠ 0 := by
    show R0 ^ 2 + sq3 x ≠ 0
    have := sq3_nonneg x
    positivity
  have hg : ContDiffAt ℝ 2 (gGal k R0) x := by
    unfold gGal
    exact (contDiffAt_const.mul hsqrt).div (contDiffAt_const.add hsq3) hden
  have hga : (fun y : Fin 3 → ℝ => a0 + gGal k R0 y) x ≠ 0 := by
    show a0 + gGal k R0 x ≠ 0
    have := gGal_nonneg (R0 := R0) hk x
    positivity
  have h1 : ContDiffAt ℝ 2 (fun y => gGal k R0 y / (a0 + gGal k R0 y)) x :=
    hg.div (contDiffAt_const.add hg) hga
  have h2 : ContDiffAt ℝ 2 (fun y => a0 * gGal k R0 y / (a0 + gGal k R0 y) ^ 2) x := by
    refine (contDiffAt_const.mul hg).div ((contDiffAt_const.add hg).pow 2) ?_
    show (a0 + gGal k R0 x) ^ 2 ≠ 0
    have := gGal_nonneg (R0 := R0) hk x
    positivity
  have h3 : ContDiffAt ℝ 2 (fun y : Fin 3 → ℝ => (if i = j then (1 : ℝ) else 0)) x :=
    contDiffAt_const
  have h4 : ContDiffAt ℝ 2 (fun y : Fin 3 → ℝ => y i * y j / sq3 y) x :=
    (((contDiffAt_apply ℝ ℝ (n := 2) i x).mul (contDiffAt_apply ℝ ℝ (n := 2) j x)).div hsq3 hx)
  exact (h1.mul h3).add (h2.mul h4)

/-- the elementary bound |x i| <= sqrt (sq3 x) -/
theorem abs_coord_le_sqrt_sq3 (x : Fin 3 → ℝ) (i : Fin 3) :
    |x i| ≤ Real.sqrt (sq3 x) := by
  rw [← Real.sqrt_sq (abs_nonneg (x i))]
  refine Real.sqrt_le_sqrt ?_
  rw [sq_abs, sq3]
  exact Finset.single_le_sum (f := fun k => x k ^ 2) (fun k _ => sq_nonneg _) (mem_univ i)

/-- C-c (iii): the component bound (the medium is O(|x|) at the centre) -/
theorem galG_bound {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    (i j : Fin 3) (x : Fin 3 → ℝ) :
    |galG a0 k R0 i j x| ≤ 2 * k * Real.sqrt (sq3 x) / (a0 * R0 ^ 2) := by
  have hs0 : sq3 (0 : Fin 3 → ℝ) = 0 := by simp [sq3]
  rcases eq_or_ne x 0 with rfl | hx
  · rw [galG_zero_centre ha, abs_zero, hs0]
    simp only [Real.sqrt_zero, mul_zero, div_zero]
    norm_num
  have hs : 0 < sq3 x := sq3_pos hx
  have hs' : sq3 x ≠ 0 := hs.ne'
  have hr : 0 ≤ Real.sqrt (sq3 x) := Real.sqrt_nonneg _
  have hD : 0 < R0 ^ 2 + sq3 x := by positivity
  have hgval : gGal k R0 x = k * Real.sqrt (sq3 x) / (R0 ^ 2 + sq3 x) := rfl
  have hg0 : 0 ≤ gGal k R0 x := gGal_nonneg hk x
  have hgu : gGal k R0 x ≤ k * Real.sqrt (sq3 x) / R0 ^ 2 := by
    rw [hgval]
    exact div_le_div_of_nonneg_left (by positivity) (by positivity)
      (by linarith [sq3_nonneg x])
  have hA : gGal k R0 x / (a0 + gGal k R0 x) ≤ gGal k R0 x / a0 :=
    div_le_div_of_nonneg_left hg0 ha (by linarith)
  have hA0 : 0 ≤ gGal k R0 x / (a0 + gGal k R0 x) := div_nonneg hg0 (by linarith)
  have hB : a0 * gGal k R0 x / (a0 + gGal k R0 x) ^ 2 ≤ gGal k R0 x / a0 := by
    rw [div_le_div_iff₀ (by positivity) ha]
    have h1 : 0 ≤ gGal k R0 x * gGal k R0 x * (2 * a0 + gGal k R0 x) := by positivity
    nlinarith [h1]
  have hB0 : 0 ≤ a0 * gGal k R0 x / (a0 + gGal k R0 x) ^ 2 := by positivity
  have hxi : |x i * x j / sq3 x| ≤ 1 := by
    rw [abs_div, abs_mul, abs_of_pos hs, div_le_one hs]
    calc |x i| * |x j| ≤ Real.sqrt (sq3 x) * Real.sqrt (sq3 x) :=
          mul_le_mul (abs_coord_le_sqrt_sq3 x i) (abs_coord_le_sqrt_sq3 x j)
            (abs_nonneg _) hr
      _ = sq3 x := Real.mul_self_sqrt hs.le
  rw [galG_explicit ha hk hR0 i j hs']
  have h1 : |gGal k R0 x / (a0 + gGal k R0 x) * (if i = j then (1 : ℝ) else 0)| ≤
      gGal k R0 x / a0 := by
    rcases eq_or_ne i j with h | h
    · subst h
      rw [if_pos rfl, mul_one, abs_of_nonneg hA0]
      exact hA
    · rw [if_neg h, mul_zero, abs_zero]
      exact hA0.trans hA
  have h2 : |a0 * gGal k R0 x / (a0 + gGal k R0 x) ^ 2 * (x i * x j / sq3 x)| ≤
      gGal k R0 x / a0 := by
    rw [abs_mul, abs_of_nonneg hB0]
    calc a0 * gGal k R0 x / (a0 + gGal k R0 x) ^ 2 * |x i * x j / sq3 x| ≤
          (gGal k R0 x / a0) * 1 :=
        mul_le_mul hB hxi (abs_nonneg _) (div_nonneg hg0 ha.le)
      _ = gGal k R0 x / a0 := mul_one _
  calc |gGal k R0 x / (a0 + gGal k R0 x) * (if i = j then (1 : ℝ) else 0) +
        a0 * gGal k R0 x / (a0 + gGal k R0 x) ^ 2 * (x i * x j / sq3 x)|
      ≤ |gGal k R0 x / (a0 + gGal k R0 x) * (if i = j then (1 : ℝ) else 0)| +
        |a0 * gGal k R0 x / (a0 + gGal k R0 x) ^ 2 * (x i * x j / sq3 x)| := abs_add_le _ _
    _ ≤ gGal k R0 x / a0 + gGal k R0 x / a0 := add_le_add h1 h2
    _ = 2 * gGal k R0 x / a0 := by ring
    _ ≤ 2 * (k * Real.sqrt (sq3 x) / R0 ^ 2) / a0 := by gcongr
    _ = 2 * k * Real.sqrt (sq3 x) / (a0 * R0 ^ 2) := by ring

/-! ## C-c (iv): the lifted versions -/

theorem GALift_contDiffAt {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    (i j : Fin 3) {z : Fin 4 → ℝ} (hz : Fin.tail z ≠ 0) :
    ContDiffAt ℝ 2 (GALift a0 k R0 i j) z := by
  have hs : sq3 (Fin.tail z) ≠ 0 := (sq3_pos hz).ne'
  rw [GALift_eq_comp]
  exact (galG_contDiffAt ha hk hR0 i j hs).comp z tailCLM.contDiff.contDiffAt

theorem GALift_differentiableAt {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    (i j : Fin 3) {z : Fin 4 → ℝ} (hz : Fin.tail z ≠ 0) :
    DifferentiableAt ℝ (GALift a0 k R0 i j) z :=
  (GALift_contDiffAt ha hk hR0 i j hz).differentiableAt (by norm_num)

/-- the medium does not depend on the time coordinate (off the centre worldline) -/
theorem GALift_pdi_zero {a0 k R0 : ℝ} (ha : 0 < a0) (hk : 0 ≤ k) (hR0 : 0 < R0)
    (i j : Fin 3) {z : Fin 4 → ℝ} (hz : Fin.tail z ≠ 0) : pdi (GALift a0 k R0 i j) 0 z = 0 := by
  have hs : sq3 (Fin.tail z) ≠ 0 := (sq3_pos hz).ne'
  have hd : DifferentiableAt ℝ (galG a0 k R0 i j) (tailCLM z) := by
    rw [tailCLM_apply]
    exact (galG_contDiffAt ha hk hR0 i j hs).differentiableAt (by norm_num)
  rw [GALift_eq_comp]
  unfold pdi
  rw [show (fun z => galG a0 k R0 i j (tailCLM z)) = (galG a0 k R0 i j) ∘ tailCLM from rfl]
  rw [fderiv_comp (x := z) hd tailCLM.differentiableAt]
  rw [ContinuousLinearMap.fderiv, ContinuousLinearMap.comp_apply, tailCLM_single_zero, map_zero]

end QW4EC
