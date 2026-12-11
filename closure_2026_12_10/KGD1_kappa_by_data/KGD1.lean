import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.Real.Pi.Bounds

/-!
# KGD1 — kappa, a0, H_Lambda, the GHY value, and the decision rule

Lane KGD1, criteria `FROZEN_CRITERIA.md` section 4 (L1-L7).
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Conventions: `rhoL G H = 3 H^2 / (8 pi G)` is the vacuum density for an expansion rate H = H_Lambda = H0 sqrt(Omega_Lambda);
`a0of k c G H = k c sqrt(G rhoL)`; `kG = sqrt(2/(3 pi))` is the GHY boundary value. A gate's kappa likelihood is read as
Gaussian, `q k kh s = ((k - kh)/s)^2`; `dchi kh s = q (1/2) kh s - q kG kh s` (positive: 1/2 fits worse, the data lean to kG).

L1 a0 = k c H sqrt(3/(8 pi)). L2 kG sqrt(3/(8 pi)) = 1/(2 pi), so a0(kG) = c H/(2 pi). L3 0.4606 < kG < 0.4607 and
kG < 1/2. L4 the ratio a0(kG)/a0(1/2) = 2 kG. L5 the closed form of dchi and its sign (midpoint (1/2 + kG)/2). L6 the
resolving-power bound: for kh between kG and 1/2, |dchi| <= (1/2 - kG)^2/s^2, so a gate with s > (1/2 - kG)/2 cannot
reach |dchi| >= 4 there. L7 the word map (thresholds +-4) and its soundness. L8 kappa inferred from a fixed a0 scales as
1/H (why the two footings read the same a0 as different kappa).
-/

namespace KGD1

open Real

noncomputable def rhoL (G H : ℝ) : ℝ := 3 * H ^ 2 / (8 * π * G)
noncomputable def a0of (k c G H : ℝ) : ℝ := k * c * Real.sqrt (G * rhoL G H)
noncomputable def kG : ℝ := Real.sqrt (2 / (3 * π))

/-- L1: a0 = k c H sqrt(3/(8 pi)) for G > 0, H >= 0. -/
theorem a0_closed (k c G H : ℝ) (hG : 0 < G) (hH : 0 ≤ H) :
    a0of k c G H = k * c * H * Real.sqrt (3 / (8 * π)) := by
  unfold a0of rhoL
  have hpi : 0 < π := Real.pi_pos
  have e : G * (3 * H ^ 2 / (8 * π * G)) = H ^ 2 * (3 / (8 * π)) := by
    field_simp
  rw [e, Real.sqrt_mul (sq_nonneg H), Real.sqrt_sq hH]
  ring

/-- L2: the GHY product. -/
theorem kG_share : kG * Real.sqrt (3 / (8 * π)) = 1 / (2 * π) := by
  unfold kG
  have hpi : 0 < π := Real.pi_pos
  rw [← Real.sqrt_mul (by positivity)]
  have e : 2 / (3 * π) * (3 / (8 * π)) = (1 / (2 * π)) ^ 2 := by
    field_simp; ring
  rw [e, Real.sqrt_sq (by positivity)]

/-- L2: at kappa = kG, a0 = c H / (2 pi). -/
theorem a0_GHY (c G H : ℝ) (hG : 0 < G) (hH : 0 ≤ H) : a0of kG c G H = c * H / (2 * π) := by
  rw [a0_closed _ _ _ _ hG hH]
  have h := kG_share
  calc kG * c * H * Real.sqrt (3 / (8 * π)) = (kG * Real.sqrt (3 / (8 * π))) * (c * H) := by ring
    _ = c * H / (2 * π) := by rw [h]; ring

theorem kG_sq : kG ^ 2 = 2 / (3 * π) := by
  unfold kG; rw [Real.sq_sqrt (by have := Real.pi_pos; positivity)]

theorem kG_nonneg : 0 ≤ kG := Real.sqrt_nonneg _

/-- L3: 0.4606 < kG. -/
theorem kG_gt : (0.4606 : ℝ) < kG := by
  unfold kG
  rw [Real.lt_sqrt (by norm_num)]
  have h := Real.pi_lt_d6
  have hpi : 0 < π := Real.pi_pos
  rw [lt_div_iff₀ (by positivity)]
  nlinarith

/-- L3: kG < 0.4607. -/
theorem kG_lt : kG < (0.4607 : ℝ) := by
  unfold kG
  rw [Real.sqrt_lt' (by norm_num)]
  have h := Real.pi_gt_d6
  have hpi : 0 < π := Real.pi_pos
  rw [div_lt_iff₀ (by positivity)]
  nlinarith

theorem kG_lt_half : kG < 1 / 2 := by linarith [kG_lt]

/-- L4: a0(kG)/a0(1/2) = 2 kG, inside (0.9212, 0.9214). -/
theorem ratio (c G H : ℝ) (hG : 0 < G) (hH : 0 < H) (hc : 0 < c) :
    a0of kG c G H / a0of (1 / 2) c G H = 2 * kG := by
  rw [a0_closed _ _ _ _ hG hH.le, a0_closed _ _ _ _ hG hH.le]
  have hs : 0 < Real.sqrt (3 / (8 * π)) := Real.sqrt_pos.mpr (by have := Real.pi_pos; positivity)
  field_simp

theorem ratio_bounds : (0.9212 : ℝ) < 2 * kG ∧ 2 * kG < 0.9214 := by
  constructor <;> linarith [kG_gt, kG_lt]

/-- The Gaussian chi^2 of kappa = k for a gate with best kh and width s. -/
noncomputable def q (k kh s : ℝ) : ℝ := ((k - kh) / s) ^ 2
noncomputable def dchi (kh s : ℝ) : ℝ := q (1 / 2) kh s - q kG kh s

/-- L5: closed form. -/
theorem dchi_closed (kh s : ℝ) (hs : s ≠ 0) :
    dchi kh s = (1 / 2 - kG) * (1 / 2 + kG - 2 * kh) / s ^ 2 := by
  unfold dchi q
  field_simp
  ring

/-- L5: below the midpoint (1/2 + kG)/2, dchi > 0 (1/2 fits worse). -/
theorem dchi_pos (kh s : ℝ) (hs : s ≠ 0) (h : kh < (1 / 2 + kG) / 2) : 0 < dchi kh s := by
  rw [dchi_closed _ _ hs]
  have a : 0 < 1 / 2 - kG := by linarith [kG_lt_half]
  have b : 0 < 1 / 2 + kG - 2 * kh := by linarith
  have c : 0 < s ^ 2 := by positivity
  positivity

/-- L5 (as a preference): kh below the midpoint -> kG fits better. -/
theorem below_mid_prefers_kG (kh s : ℝ) (hs : s ≠ 0) (h : kh < (1 / 2 + kG) / 2) :
    q kG kh s < q (1 / 2) kh s := by
  have := dchi_pos kh s hs h
  unfold dchi at this; linarith

/-- L5: kh above the midpoint -> 1/2 preferred. -/
theorem above_mid_prefers_half (kh s : ℝ) (hs : s ≠ 0) (h : (1 / 2 + kG) / 2 < kh) :
    q (1 / 2) kh s < q kG kh s := by
  have e := dchi_closed kh s hs
  have a : 0 < 1 / 2 - kG := by linarith [kG_lt_half]
  have b : 0 < 2 * kh - (1 / 2 + kG) := by linarith
  have c : 0 < s ^ 2 := by positivity
  have : dchi kh s < 0 := by
    rw [e]
    have : (1 / 2 - kG) * (1 / 2 + kG - 2 * kh) / s ^ 2 = -((1 / 2 - kG) * (2 * kh - (1 / 2 + kG)) / s ^ 2) := by ring
    rw [this]; have : 0 < (1 / 2 - kG) * (2 * kh - (1 / 2 + kG)) / s ^ 2 := by positivity
    linarith
  unfold dchi at this; linarith

/-- L6: resolving power. For kh in [kG, 1/2], |dchi| <= (1/2 - kG)^2 / s^2. -/
theorem dchi_bound (kh s : ℝ) (hs : s ≠ 0) (h1 : kG ≤ kh) (h2 : kh ≤ 1 / 2) :
    |dchi kh s| ≤ (1 / 2 - kG) ^ 2 / s ^ 2 := by
  rw [dchi_closed _ _ hs, abs_div, abs_of_pos (by positivity : (0 : ℝ) < s ^ 2)]
  apply div_le_div_of_nonneg_right _ (by positivity)
  have a : 0 ≤ 1 / 2 - kG := by linarith [kG_lt_half]
  rw [abs_mul, abs_of_nonneg a, sq]
  apply mul_le_mul_of_nonneg_left _ a
  rw [abs_le]; constructor <;> linarith

/-- L6: so a gate with s > (1/2 - kG)/2 cannot decide (|dchi| < 4) when kh lies between the two values. -/
theorem cannot_decide (kh s : ℝ) (hs : (1 / 2 - kG) / 2 < s) (h1 : kG ≤ kh) (h2 : kh ≤ 1 / 2) :
    |dchi kh s| < 4 := by
  have a : 0 < 1 / 2 - kG := by linarith [kG_lt_half]
  have s0 : 0 < s := by linarith
  have hb := dchi_bound kh s s0.ne' h1 h2
  have : (1 / 2 - kG) ^ 2 / s ^ 2 < 4 := by
    rw [div_lt_iff₀ (by positivity)]
    nlinarith
  linarith

/-- L6 numeric: the threshold width (1/2 - kG)/2 lies in (0.01965, 0.01970). -/
theorem width_bounds : (0.01965 : ℝ) < (1 / 2 - kG) / 2 ∧ (1 / 2 - kG) / 2 < 0.01970 := by
  constructor <;> linarith [kG_gt, kG_lt]

/-- L7: the word map. -/
inductive Word | preferHalf | preferGHY | notDecided
  deriving DecidableEq

noncomputable def word (d : ℝ) : Word :=
  if (4 : ℝ) ≤ -d then Word.preferHalf else if (4 : ℝ) ≤ d then Word.preferGHY else Word.notDecided

/-- L7 soundness: PREFER 1/2 only when chi2(kG) - chi2(1/2) >= 4. -/
theorem word_half_sound (kh s : ℝ) (h : word (dchi kh s) = Word.preferHalf) :
    q (1 / 2) kh s + 4 ≤ q kG kh s := by
  unfold word at h
  split_ifs at h with h1
  · unfold dchi at h1; linarith

/-- L7 soundness: PREFER KAPPA_GHY only when chi2(1/2) - chi2(kG) >= 4. -/
theorem word_ghy_sound (kh s : ℝ) (h : word (dchi kh s) = Word.preferGHY) :
    q kG kh s + 4 ≤ q (1 / 2) kh s := by
  unfold word at h
  split_ifs at h with h1 h2
  · unfold dchi at h2; linarith

/-- L7: inside the resolving-power region the word is NOT DECIDED. -/
theorem word_not_decided (kh s : ℝ) (hs : (1 / 2 - kG) / 2 < s) (h1 : kG ≤ kh) (h2 : kh ≤ 1 / 2) :
    word (dchi kh s) = Word.notDecided := by
  have hb := cannot_decide kh s hs h1 h2
  rw [abs_lt] at hb
  unfold word
  split_ifs with a b
  · exfalso; linarith
  · exfalso; linarith
  · rfl

/-- L8: kappa read from a fixed a0 scales as 1/H: two footings with H1 < H2 read the same a0 as k1 > k2. -/
theorem kappa_from_a0 (A c G H1 H2 k1 k2 : ℝ) (hG : 0 < G) (hc : 0 < c) (hA : 0 < A)
    (h1 : 0 < H1) (h12 : H1 < H2) (e1 : a0of k1 c G H1 = A) (e2 : a0of k2 c G H2 = A) : k2 < k1 := by
  rw [a0_closed _ _ _ _ hG h1.le] at e1
  rw [a0_closed _ _ _ _ hG (by linarith)] at e2
  have hs : 0 < Real.sqrt (3 / (8 * π)) := Real.sqrt_pos.mpr (by have := Real.pi_pos; positivity)
  have hH2 : 0 < H2 := by linarith
  have hk2 : 0 < k2 := by
    by_contra hn; rw [not_lt] at hn
    have : k2 * c * H2 * Real.sqrt (3 / (8 * π)) ≤ 0 := by
      have : 0 ≤ c * H2 * Real.sqrt (3 / (8 * π)) := by positivity
      nlinarith
    linarith
  have hcs : 0 < c * Real.sqrt (3 / (8 * π)) := by positivity
  have : k1 * H1 = k2 * H2 := by
    have : k1 * H1 * (c * Real.sqrt (3 / (8 * π))) = k2 * H2 * (c * Real.sqrt (3 / (8 * π))) := by
      linarith [show k1 * c * H1 * Real.sqrt (3 / (8 * π)) = k1 * H1 * (c * Real.sqrt (3 / (8 * π))) by ring,
                show k2 * c * H2 * Real.sqrt (3 / (8 * π)) = k2 * H2 * (c * Real.sqrt (3 / (8 * π))) by ring]
    exact mul_right_cancel₀ hcs.ne' this
  nlinarith

end KGD1

#print axioms KGD1.a0_closed
#print axioms KGD1.kG_share
#print axioms KGD1.a0_GHY
#print axioms KGD1.kG_sq
#print axioms KGD1.kG_nonneg
#print axioms KGD1.kG_gt
#print axioms KGD1.kG_lt
#print axioms KGD1.kG_lt_half
#print axioms KGD1.ratio
#print axioms KGD1.ratio_bounds
#print axioms KGD1.dchi_closed
#print axioms KGD1.dchi_pos
#print axioms KGD1.below_mid_prefers_kG
#print axioms KGD1.above_mid_prefers_half
#print axioms KGD1.dchi_bound
#print axioms KGD1.cannot_decide
#print axioms KGD1.width_bounds
#print axioms KGD1.word_half_sound
#print axioms KGD1.word_ghy_sound
#print axioms KGD1.word_not_decided
#print axioms KGD1.kappa_from_a0
