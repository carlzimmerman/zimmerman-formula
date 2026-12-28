import drv1_a27_statement
import drv1_a27_flow
import OPR2_Main
import OPR2_Clock

/-!
# DRV1 A27, hole: what the geodesic equation of the hole's metric says of a light ray

In the hole's own coordinates (T, x, y, z), Lambda = 0, clock falling inward. From `HIL1.GamG` (through OPR2's closed form
`GamG_flow`): energy and angular momentum are conserved, the square of the tangent stays zero, and the radius obeys
r'^2 = E^2 - (1 - 2M/r) J^2/r^2 and r'' = J^2 (r - 3M)/r^4.
Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
-/

noncomputable section
namespace DRV1.A27
open BHS1.A5 BHS1.A6 HIL1 FEQ1 OPR2 DRV1.A26
open Filter Set
open scoped Topology ContDiff

variable {M : ℝ} {x k : X}

/-! ## the flow's two radial functions at Lambda = 0 -/

lemma mem_UW (hM : 0 < M) {r : ℝ} (hr : 0 < r) : r ∈ BHW1.UW M 0 := by rw [UW_eq hM le_rfl]; exact hr

lemma mem_cU (hM : 0 < M) (hx : 0 < rad x) : x ∈ cU M 0 := mem_UW hM hx

/-- v/r, the flow's strength. -/
abbrev al (M : ℝ) (x : X) : ℝ := aR 1 M 0 (rad x)
/-- its slope in r^2. -/
abbrev al1 (M : ℝ) (x : X) : ℝ := a1R 1 M 0 (rad x)

lemma aR_pos (hM : 0 < M) {r : ℝ} (hr : 0 < r) : 0 < aR 1 M 0 r := by
  unfold aR vS
  rw [one_mul]
  exact div_pos (Real.sqrt_pos.mpr (wS_pos' hM le_rfl hr)) hr

lemma aR_sq (hM : 0 < M) {r : ℝ} (hr : 0 < r) : aR 1 M 0 r ^ 2 * r ^ 3 = 2 * M := by
  have h := BHW1.I1W (s := 1) (by norm_num) (mem_UW hM hr)
  unfold aR
  rw [div_pow, h]; unfold wS; field_simp; ring

lemma a1R_eq (hM : 0 < M) {r : ℝ} (hr : 0 < r) : 4 * a1R 1 M 0 r * r ^ 2 = -3 * aR 1 M 0 r := by
  have h1 := BHW1.I1W (s := 1) (by norm_num) (mem_UW hM hr)
  have h2 := BHW1.I2W (s := 1) (by norm_num) (mem_UW hM hr)
  have hv : 0 < vS 1 M 0 r := by unfold vS; rw [one_mul]; exact Real.sqrt_pos.mpr (wS_pos' hM le_rfl hr)
  have h3 : v1S 1 M 0 r = -vS 1 M 0 r / (2 * r) := by
    have e : vS 1 M 0 r * v1S 1 M 0 r = vS 1 M 0 r * (-vS 1 M 0 r / (2 * r)) := by
      rw [h2, show vS 1 M 0 r * (-vS 1 M 0 r / (2 * r)) = -(vS 1 M 0 r ^ 2) / (2 * r) by ring, h1]
      unfold w1S wS; field_simp; ring
    exact mul_left_cancel₀ hv.ne' e
  unfold a1R aR
  rw [h3]; field_simp; ring

/-! ## momentum, energy, square and bending in closed form -/

/-- x.p, r times the radial momentum. -/
def xp (M : ℝ) (x k : X) : ℝ := x 1 * mom M x k 1 + x 2 * mom M x k 2 + x 3 * mom M x k 3
/-- the rate of the radius along the ray. -/
def rr (x k : X) : ℝ := (x 1 * k 1 + x 2 * k 2 + x 3 * k 3) / rad x
/-- the square of the angular momentum. -/
def jj (M : ℝ) (x k : X) : ℝ := len (cross x (mom M x k)) ^ 2

lemma low_hole (x : X) (a b : Fin 4) : low (hole M) a b x = nL (fun i => flow 1 M 0 i x) a b :=
  low_nG (N := flow 1 M 0) x a b

lemma mom_space (i : Fin 4) (hi : i ≠ 0) : mom M x k i = k i + al M x * x i * k 0 := by
  unfold mom
  simp only [low_hole, Fin.sum_univ_four, nL, flow_apply, al]
  fin_cases i
  · exact absurd rfl hi
  all_goals simp; ring

lemma energy_eq : energy M x k = k 0 - al M x * xp M x k := by
  unfold energy xp
  rw [mom_space 1 (by decide), mom_space 2 (by decide), mom_space 3 (by decide)]
  unfold mom
  simp only [low_hole, Fin.sum_univ_four, nL, flow_apply, al]
  simp; ring

lemma square_eq : square M x k = -k 0 ^ 2 + (mom M x k 1 ^ 2 + mom M x k 2 ^ 2 + mom M x k 3 ^ 2) := by
  rw [mom_space 1 (by decide), mom_space 2 (by decide), mom_space 3 (by decide)]
  unfold square
  simp only [low_hole, Fin.sum_univ_four, nL, flow_apply, al]
  simp; ring

lemma len_sq (v : X) : len v ^ 2 = v 1 ^ 2 + v 2 ^ 2 + v 3 ^ 2 := Real.sq_sqrt (by positivity)

lemma jj_eq : jj M x k = rad x ^ 2 * (mom M x k 1 ^ 2 + mom M x k 2 ^ 2 + mom M x k 3 ^ 2) - xp M x k ^ 2 := by
  unfold jj xp; rw [len_sq, rad_sq]; simp [cross]; ring

lemma GamG_hole (hM : 0 < M) (hx : 0 < rad x) (a b c : Fin 4) : GamG (hole M) a b c x =
    cGam (fun i => flow 1 M 0 i x) (fun i j => fB 1 M 0 i j x) a b c :=
  GamG_flow (hole_isFlow 1 M 0) (mem_cU hM hx) a b c

/-- B(p, p), the rate of k^T. -/
def bb (M : ℝ) (x k : X) : ℝ :=
  al M x * (mom M x k 1 ^ 2 + mom M x k 2 ^ 2 + mom M x k 3 ^ 2) + 2 * al1 M x * xp M x k ^ 2

lemma bend_zero (hM : 0 < M) (hx : 0 < rad x) : bend M x k 0 = bb M x k := by
  unfold bb xp
  rw [mom_space 1 (by decide), mom_space 2 (by decide), mom_space 3 (by decide)]
  unfold bend
  simp only [GamG_hole hM hx, Fin.sum_univ_four, cGam, cNB, cNBN, e0, flow_apply, fB, al, al1]
  simp; ring

lemma bend_space (hM : 0 < M) (hx : 0 < rad x) (i : Fin 4) (hi : i ≠ 0) : bend M x k i =
    -(al M x * x i * bb M x k) + k 0 ^ 2 * (al M x * (al M x + 2 * al1 M x * (x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2)) * x i) := by
  unfold bb xp
  rw [mom_space 1 (by decide), mom_space 2 (by decide), mom_space 3 (by decide)]
  unfold bend
  simp only [GamG_hole hM hx, Fin.sum_univ_four, cGam, cNB, cNBN, e0, flow_apply, fB, al, al1]
  fin_cases i
  · exact absurd rfl hi
  all_goals simp; ring

/-! ## the pointwise facts of a null tangent -/

lemma al_sq (hM : 0 < M) (hx : 0 < rad x) : al M x ^ 2 * rad x ^ 3 = 2 * M := aR_sq hM hx
lemma al_pos (hM : 0 < M) (hx : 0 < rad x) : 0 < al M x := aR_pos hM hx
lemma al1_eq (hM : 0 < M) (hx : 0 < rad x) : 4 * al1 M x * rad x ^ 2 = -3 * al M x := a1R_eq hM hx

lemma null_pp (hn : square M x k = 0) : mom M x k 1 ^ 2 + mom M x k 2 ^ 2 + mom M x k 3 ^ 2 = k 0 ^ 2 := by
  rw [square_eq] at hn; linarith

lemma jj_null (hn : square M x k = 0) : jj M x k = rad x ^ 2 * k 0 ^ 2 - xp M x k ^ 2 := by rw [jj_eq, null_pp hn]

lemma jj_nonneg : 0 ≤ jj M x k := by unfold jj; positivity

lemma xk_eq : x 1 * k 1 + x 2 * k 2 + x 3 * k 3 = xp M x k - al M x * rad x ^ 2 * k 0 := by
  unfold xp
  rw [mom_space 1 (by decide), mom_space 2 (by decide), mom_space 3 (by decide), rad_sq]; ring

lemma rr_eq (M : ℝ) : rr x k = (xp M x k - al M x * rad x ^ 2 * k 0) / rad x := by unfold rr; rw [xk_eq]

/-- r'^2 = E^2 - (1 - 2M/r) J^2/r^2. -/
lemma rr_sq (hM : 0 < M) (hx : 0 < rad x) (hn : square M x k = 0) :
    rr x k ^ 2 = energy M x k ^ 2 - (1 - 2 * M / rad x) * jj M x k / rad x ^ 2 := by
  rw [rr_eq M, energy_eq, jj_null hn, ← al_sq hM hx]
  have := hx.ne'
  field_simp; ring

/-- |k|^2 = E^2 + 2M J^2/r^3 (space parts). -/
lemma kk_eq (hM : 0 < M) (hx : 0 < rad x) (hn : square M x k = 0) :
    k 1 ^ 2 + k 2 ^ 2 + k 3 ^ 2 = energy M x k ^ 2 + 2 * M * jj M x k / rad x ^ 3 := by
  have e : k 1 ^ 2 + k 2 ^ 2 + k 3 ^ 2 = (mom M x k 1 ^ 2 + mom M x k 2 ^ 2 + mom M x k 3 ^ 2) -
      2 * al M x * k 0 * xp M x k + al M x ^ 2 * rad x ^ 2 * k 0 ^ 2 := by
    unfold xp
    rw [mom_space 1 (by decide), mom_space 2 (by decide), mom_space 3 (by decide), rad_sq]; ring
  rw [e, null_pp hn, energy_eq, jj_null hn, ← al_sq hM hx]
  have := hx.ne'
  field_simp; ring

lemma xp_le (hx : 0 < rad x) (hn : square M x k = 0) (h0 : 0 < k 0) : xp M x k ≤ rad x * k 0 := by
  have h := jj_nonneg (M := M) (x := x) (k := k)
  rw [jj_null hn] at h
  nlinarith [mul_pos hx h0]

/-- k^T (1 - v) <= E. -/
lemma k0_le (hM : 0 < M) (hx : 0 < rad x) (hn : square M x k = 0) (h0 : 0 < k 0) :
    k 0 * (1 - al M x * rad x) ≤ energy M x k := by
  rw [energy_eq]
  nlinarith [mul_le_mul_of_nonneg_left (xp_le hx hn h0) (al_pos hM hx).le]

/-- k^T (E - v r') = E^2 + v^2 J^2/r^2. -/
lemma k0_mul (hx : 0 < rad x) (hn : square M x k = 0) :
    k 0 * (energy M x k - al M x * rad x * rr x k) = energy M x k ^ 2 + al M x ^ 2 * jj M x k := by
  rw [rr_eq M, energy_eq, jj_null hn]
  have := hx.ne'
  field_simp; ring

lemma bb_eq (hM : 0 < M) (hx : 0 < rad x) (hn : square M x k = 0) :
    bb M x k = al M x * (k 0 ^ 2 - 3 / 2 * xp M x k ^ 2 / rad x ^ 2) := by
  have h : al1 M x = -3 * al M x / (4 * rad x ^ 2) := by
    rw [eq_div_iff (by positivity)]; linarith [al1_eq hM hx]
  unfold bb; rw [null_pp hn, h]
  have := hx.ne'
  field_simp; ring

/-- the rate of k^T is at most 3/2 (v/r) J^2/r^2. -/
lemma bb_le (hM : 0 < M) (hx : 0 < rad x) (hn : square M x k = 0) :
    bb M x k ≤ 3 / 2 * al M x * jj M x k / rad x ^ 2 := by
  rw [bb_eq hM hx hn, jj_null hn]
  have e : 3 / 2 * al M x * (rad x ^ 2 * k 0 ^ 2 - xp M x k ^ 2) / rad x ^ 2 -
      al M x * (k 0 ^ 2 - 3 / 2 * xp M x k ^ 2 / rad x ^ 2) = al M x * k 0 ^ 2 / 2 := by
    have := hx.ne'
    field_simp; ring
  have := al_pos hM hx
  have : 0 ≤ al M x * k 0 ^ 2 / 2 := by positivity
  linarith

lemma bb_abs (hM : 0 < M) (hx : 0 < rad x) (hn : square M x k = 0) : |bb M x k| ≤ al M x * k 0 ^ 2 := by
  have hj := jj_nonneg (M := M) (x := x) (k := k)
  rw [jj_null hn] at hj
  have h1 : xp M x k ^ 2 / rad x ^ 2 ≤ k 0 ^ 2 := by rw [div_le_iff₀ (by positivity)]; linarith
  have h2 : 0 ≤ xp M x k ^ 2 / rad x ^ 2 := by positivity
  have ha := al_pos hM hx
  rw [bb_eq hM hx hn, abs_mul, abs_of_pos ha]
  refine mul_le_mul_of_nonneg_left ?_ ha.le
  rw [show 3 / 2 * xp M x k ^ 2 / rad x ^ 2 = 3 / 2 * (xp M x k ^ 2 / rad x ^ 2) by ring, abs_le]
  constructor <;> linarith

lemma cross_mom (x k : X) : cross x (mom M x k) = cross x k := by
  unfold cross
  rw [mom_space 1 (by decide), mom_space 2 (by decide), mom_space 3 (by decide)]
  congr 2
  · ring
  · congr 1
    · ring
    · congr 1; ring

/-! ## along a curve -/

/-- at s the curve is off the centre and obeys the geodesic equation. -/
structure Geo (M : ℝ) (x k : ℝ → X) (s : ℝ) : Prop where
  off : 0 < rad (x s)
  dx : HasDerivAt x (k s) s
  dk : HasDerivAt k (bend M (x s) (k s)) s

section curve
variable {x k : ℝ → X} {s : ℝ}

lemma Geo.xi (h : Geo M x k s) (i : Fin 4) : HasDerivAt (fun t => x t i) (k s i) s := hasDerivAt_pi.mp h.dx i
lemma Geo.ki (h : Geo M x k s) (i : Fin 4) : HasDerivAt (fun t => k t i) (bend M (x s) (k s) i) s :=
  hasDerivAt_pi.mp h.dk i

lemma Geo.dr (h : Geo M x k s) : HasDerivAt (fun t => OPR2.rad (x t)) (rr (x s) (k s)) s := by
  have h1 := ((((h.xi 1).pow 2).add ((h.xi 2).pow 2)).add ((h.xi 3).pow 2)).sqrt (by
    show x s 1 ^ 2 + x s 2 ^ 2 + x s 3 ^ 2 ≠ 0
    rw [← rad_sq]; exact pow_ne_zero 2 h.off.ne')
  refine h1.congr_deriv ?_
  show _ / (2 * OPR2.rad (x s)) = _
  have := h.off.ne'
  unfold rr; field_simp; push_cast; ring

lemma Geo.da (hM : 0 < M) (h : Geo M x k s) : HasDerivAt (fun t => al M (x t))
    (2 * al1 M (x s) * (x s 1 * k s 1 + x s 2 * k s 2 + x s 3 * k s 3)) s := by
  have h1 := (aR_deriv (s := 1) (mem_UW hM h.off)).comp s h.dr
  refine h1.congr_deriv ?_
  have := h.off.ne'
  unfold rr; field_simp

lemma Geo.dp (hM : 0 < M) (h : Geo M x k s) (i : Fin 4) (hi : i ≠ 0) :
    HasDerivAt (fun t => mom M (x t) (k t) i)
      (k s 0 * (al M (x s) * mom M (x s) (k s) i + 2 * al1 M (x s) * xp M (x s) (k s) * x s i)) s := by
  have e : (fun t => mom M (x t) (k t) i) = fun t => k t i + al M (x t) * x t i * k t 0 :=
    funext fun t => mom_space i hi
  rw [e]
  refine ((h.ki i).add (((h.da hM).mul (h.xi i)).mul (h.ki 0))).congr_deriv ?_
  rw [bend_space hM h.off i hi, bend_zero hM h.off]
  unfold bb xp
  rw [mom_space 1 (by decide), mom_space 2 (by decide), mom_space 3 (by decide), mom_space i hi]
  simp only [Pi.mul_apply]
  ring

lemma Geo.dE (hM : 0 < M) (h : Geo M x k s) : HasDerivAt (fun t => energy M (x t) (k t)) 0 s := by
  have e : (fun t => energy M (x t) (k t)) = fun t => k t 0 - al M (x t) * (x t 1 * mom M (x t) (k t) 1 +
      x t 2 * mom M (x t) (k t) 2 + x t 3 * mom M (x t) (k t) 3) := funext fun t => energy_eq
  rw [e]
  refine ((h.ki 0).sub ((h.da hM).mul ((((h.xi 1).mul (h.dp hM 1 (by decide))).add
    ((h.xi 2).mul (h.dp hM 2 (by decide)))).add ((h.xi 3).mul (h.dp hM 3 (by decide)))))).congr_deriv ?_
  rw [bend_zero hM h.off]
  unfold bb xp
  simp only [Pi.add_apply, Pi.mul_apply]
  rw [mom_space 1 (by decide), mom_space 2 (by decide), mom_space 3 (by decide)]
  ring

lemma Geo.dJ (hM : 0 < M) (h : Geo M x k s) (i : Fin 4) :
    HasDerivAt (fun t => cross (x t) (mom M (x t) (k t)) i) 0 s := by
  have m := fun i hi => h.dp hM i hi
  fin_cases i
  · exact hasDerivAt_const s 0
  · refine (((h.xi 2).mul (m 3 (by decide))).sub ((h.xi 3).mul (m 2 (by decide)))).congr_deriv ?_
    rw [mom_space 2 (by decide), mom_space 3 (by decide)]; ring
  · refine (((h.xi 3).mul (m 1 (by decide))).sub ((h.xi 1).mul (m 3 (by decide)))).congr_deriv ?_
    rw [mom_space 1 (by decide), mom_space 3 (by decide)]; ring
  · refine (((h.xi 1).mul (m 2 (by decide))).sub ((h.xi 2).mul (m 1 (by decide)))).congr_deriv ?_
    rw [mom_space 1 (by decide), mom_space 2 (by decide)]; ring

lemma Geo.dn (hM : 0 < M) (h : Geo M x k s) : HasDerivAt (fun t => square M (x t) (k t)) 0 s := by
  have m := fun i hi => h.dp hM i hi
  have e : (fun t => square M (x t) (k t)) = fun t => -k t 0 ^ 2 +
      (mom M (x t) (k t) 1 ^ 2 + mom M (x t) (k t) 2 ^ 2 + mom M (x t) (k t) 3 ^ 2) := funext fun t => square_eq
  rw [e]
  refine (((h.ki 0).pow 2).neg.add ((((m 1 (by decide)).pow 2).add ((m 2 (by decide)).pow 2)).add
    ((m 3 (by decide)).pow 2))).congr_deriv ?_
  rw [bend_zero hM h.off]
  unfold bb xp; push_cast; ring

/-- r'' = J^2 (r - 3M)/r^4. -/
lemma Geo.drr (hM : 0 < M) (h : Geo M x k s) (hn : square M (x s) (k s) = 0) :
    HasDerivAt (fun t => rr (x t) (k t))
      (jj M (x s) (k s) * (OPR2.rad (x s) - 3 * M) / OPR2.rad (x s) ^ 4) s := by
  have hr := h.off
  have h1 := ((((h.xi 1).mul (h.ki 1)).add ((h.xi 2).mul (h.ki 2))).add ((h.xi 3).mul (h.ki 3))).div h.dr hr.ne'
  refine h1.congr_deriv ?_
  have hb := bb_eq hM hr hn
  have hk := kk_eq hM hr hn
  have ha := al_sq hM hr
  have ha1 := al1_eq hM hr
  have hj := jj_null hn
  have e1 : k s 1 * k s 1 + x s 1 * bend M (x s) (k s) 1 + (k s 2 * k s 2 + x s 2 * bend M (x s) (k s) 2) +
      (k s 3 * k s 3 + x s 3 * bend M (x s) (k s) 3) = (k s 1 ^ 2 + k s 2 ^ 2 + k s 3 ^ 2) -
        al M (x s) * OPR2.rad (x s) ^ 2 * bb M (x s) (k s) + k s 0 ^ 2 * (al M (x s) *
          (al M (x s) + 2 * al1 M (x s) * OPR2.rad (x s) ^ 2) * OPR2.rad (x s) ^ 2) := by
    rw [bend_space hM hr 1 (by decide), bend_space hM hr 2 (by decide), bend_space hM hr 3 (by decide), rad_sq]; ring
  have e2 : 2 * al1 M (x s) * OPR2.rad (x s) ^ 2 = -3 / 2 * al M (x s) := by linarith
  simp only [Pi.add_apply, Pi.mul_apply]
  rw [e1, e2, hb, hk, xk_eq (M := M), rr_eq M, energy_eq, hj, ← ha]
  have hr0 := hr.ne'
  have hM3 : 3 * M = 3 / 2 * (al M (x s) ^ 2 * OPR2.rad (x s) ^ 3) := by rw [ha]; ring
  rw [hM3]
  field_simp; ring

end curve

end DRV1.A27
end
