import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic

/-!
# QW4 witness lane: Astra's explicit nonzero example, checked premise by premise

Lane QW4_MOVING_ACTION (qwen_4_push wave 2026-12-11), Task 2 first bullet of
qwen_4_push/instructions_from_astra/01_TASKS.md, formalizing the analytic example of
qwen_4_push/instructions_from_astra/02_EXPLICIT_WITNESS.md (committed in d8af70267a).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings never pooled.

This file is SELF-CONTAINED (no import of astra_63_push/Moving.lean): it verifies, on the
exact rationals b = 200, x = 112, T = 120, delta = 1,
    p = 1/(b^2 x^2 + 1),  q = T - 1 - 3/4 - x^2 p,
    h = 3-u,  S = -h/b^2,  D = -1/b^2,  z = -u^2 + u^3/4,  v = 2u - 3u^2/4,
    a = -2 + 3u/2,  C = q - u z,  Q = C + x^2 u^2 p,  U = 0,  Phi = -T s,
    A = S + T s,  At = T - 1/b^2,  Ur = 0,  f = 1 - 1/(b^2 T),      (u = 1-s)
every premise of the LOCAL moving-slice system whose frozen target is
Astra63.Moving.actionToInfall (astra_63_push/MOVING_CRITERIA.md): both variation
directions vanish identically (H = b^2 S + h = 0 and Pdir = D + x^2 w(p) = 0, hence the
path is constant in its parameter and the rate vanishes), |p| < 1, density h >= 2 and
p > 0, v and a are the first and second s-derivatives of z, the couplings uv - z = u^2 h
and Q - (q - u z) = x^2 u^2 p, Q(0) = T-1, the inner carrier C strictly positive, C and Q
above q throughout, hmass, the numeric bounds 200 <= b, 112 <= x, 119 <= T, q <= 120,
T-1-q <= 104/100 (indeed < 0.751), the outer force relation At + U(0) Ur = f T, and the
sign test: p -> -p alone leaves residual exactly -2/b^2 and destroys stationarity (the
rate would integrate to a positive number, so the hs premise fails; observing f still
above 99% would miss it -- recorded here explicitly).

SCOPE (the handoff's own limits, restated): this is an example of the LOCAL premises.
The affine potential only supplies the required gradient at s = 0; the interior Poisson
variant (Phi replaced by the primitive of -(1+Q)/u^2, A = S - Phi) is checked symbolically
in qw4_witness_check.py section 4. Nothing here gives time evolution, certifies a physical
grid solution, or is a cosmological solution. The composition of the slice implication
with Astra63.Unheld.snapshot is ASTRA's theorem (actionToInfall), NOT duplicated here;
the instantiation file QW4_WitnessInstantiation.lean (when present) feeds exactly these
verified data into it.

Notation map to MOVING_CRITERIA.md / Moving.lean: hW_ <-> h, SW_ <-> S, DW_ <-> D,
pW_ <-> p, zW_/vW_/aW_ <-> z/v/a, CW_/QW_ <-> C/Q, UW_ <-> U, PhiW_ <-> Phi, AW_ <-> A;
I = Set.Icc 0 (1/25); Moving.H b S h = b^2*S+h and Moving.P x D p = D+x^2*w p are the two
Euler residuals of the frozen slice integrand, checked vanishing below.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
-/

noncomputable section
namespace QW4Witness

open Set MeasureTheory

/-- The frozen exact rationals of 02_EXPLICIT_WITNESS.md. -/
def bV : ℝ := 200
def xV : ℝ := 112
def TV : ℝ := 120
def δV : ℝ := 1
def pV : ℝ := 1 / (bV ^ 2 * xV ^ 2 + 1)
def qV : ℝ := TV - 1 - 3 / 4 - xV ^ 2 * pV
def fV : ℝ := 1 - 1 / (bV ^ 2 * TV)

/-- The slice functions on s (u = 1-s). -/
def hW_ (s : ℝ) : ℝ := 2 + s                 -- h = 3 - u
def SW_ (s : ℝ) : ℝ := -(2 + s) / bV ^ 2     -- S = -h/b^2 = (u-3)/b^2
def DW_ (_ : ℝ) : ℝ := -1 / bV ^ 2           -- D = -1/b^2 (constant)
def pW_ (_ : ℝ) : ℝ := pV                    -- p constant
def zW_ (s : ℝ) : ℝ := -(1 - s) ^ 2 + (1 - s) ^ 3 / 4
def vW_ (s : ℝ) : ℝ := 2 * (1 - s) - 3 * (1 - s) ^ 2 / 4
def aW_ (s : ℝ) : ℝ := -2 + 3 * (1 - s) / 2
def CW_ (s : ℝ) : ℝ := qV - (1 - s) * zW_ s            -- C = q - u z
def QW_ (s : ℝ) : ℝ := CW_ s + xV ^ 2 * (1 - s) ^ 2 * pV  -- Q = C + x^2 u^2 p
def UW_ (_ : ℝ) : ℝ := 0                     -- U = 0
def PhiW_ (s : ℝ) : ℝ := -TV * s             -- Phi = -T s
def AW_ (s : ℝ) : ℝ := SW_ s + TV * s        -- A = S + T s
def AtV : ℝ := TV - 1 / bV ^ 2               -- At = T - 1/b^2
def UrV : ℝ := 0                             -- Ur = 0

/-! ## 1. The two variation directions vanish identically -/

theorem pV_eq : pV = 1 / ((200:ℝ) ^ 2 * (112:ℝ) ^ 2 + 1) := by
  norm_num [pV, bV, xV]

theorem p_pos : 0 < pV := by
  rw [pV_eq]
  norm_num

theorem abs_pV : |pV| = pV := abs_of_pos p_pos

theorem p_subcap : |pV| < 1 := by
  rw [abs_pV, pV_eq]
  norm_num

/-- H = b^2 S + h vanishes identically (first Euler residual of the frozen slice
integrand, MOVING_CRITERIA.md). -/
theorem H_vanishes (s : ℝ) : bV ^ 2 * SW_ s + hW_ s = 0 := by
  show bV ^ 2 * (-(2 + s) / bV ^ 2) + (2 + s) = 0
  have hb : bV ≠ 0 := by norm_num [bV]
  field_simp [hb]
  ring

/-- The second Euler residual Pdir = D + x^2 w(p), w(p) = p/(1-|p|), vanishes identically
(exactly the identity p/(1-p) = 1/(b^2 x^2) of the handoff). -/
theorem Pdir_vanishes (s : ℝ) : DW_ s + xV ^ 2 * (pV / (1 - |pV|)) = 0 := by
  rw [abs_pV]
  show (-1 / bV ^ 2) + xV ^ 2 * (pV / (1 - pV)) = 0
  have hp_ne : (1 - pV : ℝ) ≠ 0 := by
    have hp1 : pV < (1:ℝ) := by rw [← abs_pV]; exact p_subcap
    linarith
  have hb_ne : (bV : ℝ) ≠ 0 := by norm_num [bV]
  have hx_ne : (xV : ℝ) ≠ 0 := by norm_num [xV]
  field_simp [hp_ne, hb_ne, hx_ne]
  ring_nf
  norm_num [pV, bV, xV]

/-- Consequently the path is constant in its parameter and the rate vanishes: for the
frozen slice action, varying h along H and p along Pdir moves nothing. -/
theorem rate_vanishes (e s : ℝ) :
    (1 - s) ^ 2 * ((bV ^ 2 * SW_ s + hW_ s) ^ 2
      + bV ^ 2 * xV ^ 2 * (DW_ s + xV ^ 2 * (pV / (1 - |pV|))) ^ 2) = 0 := by
  rw [H_vanishes, Pdir_vanishes]
  ring

/-! ## 2. Density and subcap -/

theorem h_ge_two (s : ℝ) (hs : s ∈ Icc 0 (1 / 25)) : 2 ≤ hW_ s := by
  have : (0:ℝ) ≤ s := hs.1
  linarith [show hW_ s = 2 + s from rfl]

theorem h_nonneg (s : ℝ) (hs : s ∈ Icc 0 (1 / 25)) : 0 ≤ hW_ s := by
  linarith [h_ge_two s hs]

/-! ## 3. Derivatives: v = z', a = v', and the slice couplings -/

theorem z_hasDeriv (s : ℝ) : HasDerivAt zW_ (vW_ s) s := by
  have hu : HasDerivAt (fun x : ℝ => 1 - x) (-1) s := by
    have h := HasDerivAt.sub (hasDerivAt_const s (1:ℝ)) (hasDerivAt_id' s)
    refine (h.congr_of_eventuallyEq ?_).congr_deriv (by norm_num)
    exact Filter.Eventually.of_forall (fun x => by simp [Pi.sub_apply])
  have raw := ((hu.pow 2).const_mul (-1)).add ((hu.pow 3).div_const 4)
  refine (raw.congr_deriv ?mv).congr_of_eventuallyEq ?mf
  · simp [vW_]
    ring
  · refine Filter.Eventually.of_forall (fun t => ?_)
    simp [zW_]

theorem v_hasDeriv (s : ℝ) : HasDerivAt vW_ (aW_ s) s := by
  have hu : HasDerivAt (fun x : ℝ => 1 - x) (-1) s := by
    have h := HasDerivAt.sub (hasDerivAt_const s (1:ℝ)) (hasDerivAt_id' s)
    refine (h.congr_of_eventuallyEq ?_).congr_deriv (by norm_num)
    exact Filter.Eventually.of_forall (fun x => by simp [Pi.sub_apply])
  have raw := (hu.const_mul (2:ℝ)).add ((hu.pow 2).const_mul (-3 / 4))
  refine (raw.congr_deriv ?mv).congr_of_eventuallyEq ?mf
  · simp [aW_]
    ring
  · refine Filter.Eventually.of_forall (fun t => ?_)
    simp [vW_]
    ring

theorem S_hasDeriv (s : ℝ) : HasDerivAt SW_ (DW_ s) s := by
  have raw := ((hasDerivAt_const s (2:ℝ)).add (hasDerivAt_id' s)).const_mul (-(1 / bV ^ 2))
  refine (raw.congr_deriv ?mv).congr_of_eventuallyEq ?mf
  · simp [DW_]
    ring
  · refine Filter.Eventually.of_forall (fun t => ?_)
    simp [SW_]
    ring

theorem A_hasDeriv_at_zero : HasDerivAt AW_ AtV 0 := by
  have raw := ((S_hasDeriv 0).add ((hasDerivAt_id' (0:ℝ)).const_mul TV))
  refine (raw.congr_deriv ?mv).congr_of_eventuallyEq ?mf
  · simp only [AtV, DW_]
    norm_num [bV]
    ring
  · refine Filter.Eventually.of_forall (fun t => ?_)
    simp [AW_]

theorem U_hasDeriv_at_zero : HasDerivAt UW_ UrV 0 := by
  show HasDerivAt (fun _ : ℝ => (0:ℝ)) (0:ℝ) 0
  exact hasDerivAt_const (0:ℝ) (0:ℝ)

/-! ## 3b. The W premise class: an explicit antiderivative of w(y) = y/(1-|y|)

`hw` of Astra63.Moving.actionToInfall asks for a function W with HasDerivAt W (w y) y
for every |y| < 1. The candidate below is the integral of w, so the fundamental theorem
supplies the derivative on the whole open interval; it is the nonempty witness of the
W premise class (the only premise of the slice target not otherwise instantiated by the
explicit rationals). Wcan 0 = 0. -/

/-- Wcan y = integral from 0 to y of t/(1-|t|); Wcan'(y) = y/(1-|y|) on |y| < 1. -/
def Wcan (y : ℝ) : ℝ := ∫ t in (0:ℝ)..y, t / (1 - |t|)

theorem Wcan_zero : Wcan 0 = 0 := by simp [Wcan]

theorem Wcan_hasDeriv {y : ℝ} (hy : |y| < 1) :
    HasDerivAt Wcan (y / (1 - |y|)) y := by
  have hg : ContinuousAt (fun t : ℝ => t / (1 - |t|)) y := by
    apply ContinuousAt.div
    · exact continuousAt_id
    · fun_prop
    · intro h
      linarith [abs_nonneg y]
  have hmeas : AEStronglyMeasurable (fun t : ℝ => t / (1 - |t|)) volume := by
    apply Measurable.aestronglyMeasurable
    fun_prop
  have hcont : ContinuousOn (fun t : ℝ => t / (1 - |t|)) (uIcc 0 y) := by
    apply ContinuousOn.div
    · exact continuousOn_id
    · exact continuousOn_const.sub continuous_abs.continuousOn
    · intro t ht
      have hty : |t| ≤ |y| := by
        by_cases hy0 : 0 ≤ y
        · rw [uIcc_of_le hy0] at ht
          rw [abs_of_nonneg hy0, abs_of_nonneg ht.1]
          exact ht.2
        · have hy0 : y ≤ 0 := le_of_lt (not_le.mp hy0)
          rw [uIcc_comm, uIcc_of_le hy0] at ht
          rw [abs_of_nonpos ht.2, abs_of_nonpos hy0]
          linarith [ht.1]
      intro h
      have : |t| < 1 := lt_of_le_of_lt hty hy
      linarith
  have hint := intervalIntegral.integral_hasDerivAt_right
    (f := fun t : ℝ => t / (1 - |t|)) hcont.intervalIntegrable
    hmeas.stronglyMeasurableAtFilter hg
  change HasDerivAt (fun u => ∫ x in (0:ℝ)..u, x / (1 - |x|)) (y / (1 - |y|)) y
  exact hint

theorem Phi_hasDeriv_at_zero : HasDerivAt PhiW_ (-TV) 0 := by
  have raw := (hasDerivAt_id' (0:ℝ)).const_mul (-TV)
  refine (raw.congr_deriv ?mv).congr_of_eventuallyEq ?mf
  · ring
  · refine Filter.Eventually.of_forall (fun t => ?_)
    simp [PhiW_]

/-- The coupling uv - z = u^2 h (the hc premise shape of MOVING_CRITERIA.md). -/
theorem hC_coupling (s : ℝ) : (1 - s) * vW_ s - zW_ s = (1 - s) ^ 2 * hW_ s := by
  simp [vW_, zW_, hW_]
  ring

/-- The signed-law coupling Q - (q - u z) = x^2 u^2 p (the hP premise shape). -/
theorem hP_coupling (s : ℝ) : QW_ s - (qV - (1 - s) * zW_ s) = xV ^ 2 * (1 - s) ^ 2 * pV := by
  simp [QW_, CW_]

/-! ## 4. Mass data and numeric premises -/

theorem Q_zero : QW_ 0 = TV - 1 := by
  show (qV - (1 - 0) * zW_ 0) + xV ^ 2 * (1 - 0) ^ 2 * pV = TV - 1
  simp [zW_, qV, pV, bV, xV, TV]
  norm_num

theorem hmass_bound : (24 / 25) * zW_ (1 / 25) ≤ qV := by
  show (24/25) * (-(1 - 1/25) ^ 2 + (1 - 1/25) ^ 3 / 4) ≤ qV
  simp [qV, pV, bV, xV, TV]
  norm_num

theorem inner_C_positive : 0 < CW_ (1 / 25) := by
  show (0:ℝ) < qV - (1 - 1/25) * zW_ (1/25)
  simp [zW_, qV, pV, bV, xV, TV]
  norm_num

theorem C_above_q (s : ℝ) (hs : s ∈ Icc 0 (1 / 25)) : qV ≤ CW_ s := by
  have hu : 0 < 1 - s := by linarith [hs.2]
  have hu1 : 1 - s ≤ 1 := by linarith [hs.1]
  have key : CW_ s - qV = -((1 - s) * zW_ s) := by
    simp [CW_]
  have zneg : zW_ s ≤ 0 := by
    simp [zW_]
    have h1 : 0 ≤ (1 - s) ^ 2 := by positivity
    have h2 : (1 - s) ^ 3 / 4 ≤ (1 - s) ^ 2 / 4 := by
      apply div_le_div_of_nonneg_right _ (by norm_num)
      nlinarith [pow_two_nonneg (1 - s), hu.le]
    nlinarith [pow_two_nonneg (1 - s), hu.le]
  have : 0 ≤ -((1 - s) * zW_ s) := by
    rw [show -((1 - s) * zW_ s) = (1 - s) * (-zW_ s) by ring]
    exact mul_nonneg (by linarith) (by linarith)
  linarith [key]

theorem Q_above_q (s : ℝ) (hs : s ∈ Icc 0 (1 / 25)) : qV ≤ QW_ s := by
  have hu : 0 < 1 - s := by linarith [hs.2]
  have hu1 : 1 - s ≤ 1 := by linarith [hs.1]
  have key : QW_ s - qV = (1 - s) ^ 3 * (1 - (1 - s) / 4) + xV ^ 2 * (1 - s) ^ 2 * pV := by
    simp [QW_, CW_, zW_]
    ring
  have t1 : 0 ≤ (1 - s) ^ 3 * (1 - (1 - s) / 4) := by
    apply mul_nonneg
    · positivity
    · linarith
  have t2 : 0 ≤ xV ^ 2 * (1 - s) ^ 2 * pV := by
    apply mul_nonneg
    · positivity
    · exact le_of_lt p_pos
  linarith [key]

theorem numeric_bounds : (200:ℝ) ≤ bV ∧ (112:ℝ) ≤ xV ∧ (119:ℝ) ≤ TV ∧ qV ≤ 120 := by
  constructor; · norm_num [bV]
  constructor; · norm_num [xV]
  constructor; · norm_num [TV]
  · show qV ≤ (120:ℝ)
    simp [qV, pV, bV, xV, TV]
    norm_num

theorem gap_exact : TV - 1 - qV = 3 / 4 + xV ^ 2 * pV := by
  simp [qV]
  ring

theorem gap_small : TV - 1 - qV ≤ 104 / 100 := by
  rw [gap_exact]
  show (3/4 : ℝ) + xV ^ 2 * pV ≤ 104/100
  simp [pV, bV, xV]
  norm_num

theorem gap_under_751 : TV - 1 - qV < 751 / 1000 := by
  rw [gap_exact]
  show (3/4 : ℝ) + xV ^ 2 * pV < 751/1000
  simp [pV, bV, xV]
  norm_num

/-! ## 5. Outer force relation and the conclusion value -/

theorem hf_relation : AtV + UW_ 0 * UrV = fV * TV := by
  show AtV + 0 * 0 = fV * TV
  simp [AtV, fV, TV, bV]
  norm_num

theorem edge_consistency : DW_ 0 = (fV - 1) * TV := by
  show (-1 / bV ^ 2 : ℝ) = (fV - 1) * TV
  simp [fV, TV, bV]
  norm_num

theorem conclusion_value : (99:ℝ) / 100 ≤ fV := by
  show (99/100 : ℝ) ≤ 1 - 1 / (bV ^ 2 * TV)
  simp [bV, TV]
  norm_num

/-! ## 6. The sign test (handoff item 3): p -> -p alone -/

theorem sign_test_residual :
    DW_ 0 + xV ^ 2 * ((-pV) / (1 - |(-pV)|)) = -2 / bV ^ 2 := by
  rw [abs_neg, abs_pV]
  show (-1 / bV ^ 2 : ℝ) + xV ^ 2 * ((-pV) / (1 - pV)) = -2 / bV ^ 2
  have hp_ne : (1 - pV : ℝ) ≠ 0 := by
    have hp1 : pV < (1:ℝ) := by rw [← abs_pV]; exact p_subcap
    linarith
  have hb_ne : (bV : ℝ) ≠ 0 := by norm_num [bV]
  have hx_ne : (xV : ℝ) ≠ 0 := by norm_num [xV]
  field_simp [hp_ne, hb_ne, hx_ne]
  ring_nf
  norm_num [pV, bV, xV]

/-- Stationarity is lost under the sign flip: the mutated rate density at e = 0 is
(1-s)^2 * b^2 x^2 * (2/b^2)^2 = 4 x^2 (1-s)^2 / b^2 > 0, so its integral over the slice
is positive and the hs premise (zero first variation) fails. Recording the value
explicitly: observing f still above 99% would miss this failure. -/
theorem sign_test_rate_positive (s : ℝ) :
    (1 - s) ^ 2 * bV ^ 2 * xV ^ 2 * (-2 / bV ^ 2) ^ 2
      = 4 * xV ^ 2 * (1 - s) ^ 2 / bV ^ 2 := by
  by_cases hb : bV = 0
  · simp [hb]
  · field_simp [hb]
    ring

theorem sign_test_rate_nonzero_on_slice (s : ℝ) (hs : s ∈ Icc 0 (1 / 25)) :
    0 < (1 - s) ^ 2 * bV ^ 2 * xV ^ 2 * (-2 / bV ^ 2) ^ 2 := by
  rw [sign_test_rate_positive s]
  have hb2 : (0:ℝ) < bV ^ 2 := by norm_num [bV]
  have hx2 : (0:ℝ) < xV ^ 2 := by norm_num [xV]
  have h1s : (0:ℝ) < (1 - s) ^ 2 := by
    apply sq_pos_of_pos
    linarith [hs.2]
  positivity

end QW4Witness

/-!
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
-/
