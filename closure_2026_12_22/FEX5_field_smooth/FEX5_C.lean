import FEX5_Statement
import FEX1_A23
import FEX2_M

/-! FEX5, part C: the algebra of the stiffness (L1), the continuous version of a field that settles to constants (C1),
the field read back from its flux (C2), and the C^1 version of a potential whose field is continuous (C3). No hypothesis is left open. -/

noncomputable section
open MeasureTheory Metric Filter Topology Set
open scoped ContDiff ENNReal Convolution
open Astra63.Gap (Space)
namespace FEX5.C

/-! ## L1, the algebra -/

/-- Lagrange: the part of v along y is not longer than v -/
lemma lag (a b c x y z : ℝ) : (a * x + b * y + c * z) ^ 2 + ((b * z - c * y) ^ 2 + (c * x - a * z) ^ 2 + (a * y - b * x) ^ 2) =
    (a ^ 2 + b ^ 2 + c ^ 2) * (x ^ 2 + y ^ 2 + z ^ 2) := by ring

/-- a matrix p applied from both sides to y -/
lemma twoSided (p11 p12 p13 p21 p22 p23 p31 p32 p33 y1 y2 y3 N1 N2 N3 A1 A2 A3 a Y : ℝ)
    (hN1 : N1 = p11 * y1 + p12 * y2 + p13 * y3) (hN2 : N2 = p21 * y1 + p22 * y2 + p23 * y3) (hN3 : N3 = p31 * y1 + p32 * y2 + p33 * y3)
    (hA1 : A1 = y1 * p11 + y2 * p21 + y3 * p31) (hA2 : A2 = y1 * p12 + y2 * p22 + y3 * p32) (hA3 : A3 = y1 * p13 + y2 * p23 + y3 * p33)
    (ha : a = A1 * y1 + A2 * y2 + A3 * y3) (hY : Y = y1 ^ 2 + y2 ^ 2 + y3 ^ 2) :
    Y * (N1 ^ 2 + N2 ^ 2 + N3 ^ 2) + Y * (A1 ^ 2 + A2 ^ 2 + A3 ^ 2) - a ^ 2 ≤
      Y ^ 2 * (p11 ^ 2 + p12 ^ 2 + p13 ^ 2 + (p21 ^ 2 + p22 ^ 2 + p23 ^ 2) + (p31 ^ 2 + p32 ^ 2 + p33 ^ 2)) := by
  have hY0 : 0 ≤ Y := by rw [hY]; positivity
  have r1 := lag p11 p12 p13 y1 y2 y3
  have r2 := lag p21 p22 p23 y1 y2 y3
  have r3 := lag p31 p32 p33 y1 y2 y3
  have r4 := lag A1 A2 A3 y1 y2 y3
  have c1 := lag (p12 * y3 - p13 * y2) (p22 * y3 - p23 * y2) (p32 * y3 - p33 * y2) y1 y2 y3
  have c2 := lag (p13 * y1 - p11 * y3) (p23 * y1 - p21 * y3) (p33 * y1 - p31 * y3) y1 y2 y3
  have c3 := lag (p11 * y2 - p12 * y1) (p21 * y2 - p22 * y1) (p31 * y2 - p32 * y1) y1 y2 y3
  rw [show (p12 * y3 - p13 * y2) * y1 + (p22 * y3 - p23 * y2) * y2 + (p32 * y3 - p33 * y2) * y3 = A2 * y3 - A3 * y2 by rw [hA2, hA3]; ring] at c1
  rw [show (p13 * y1 - p11 * y3) * y1 + (p23 * y1 - p21 * y3) * y2 + (p33 * y1 - p31 * y3) * y3 = A3 * y1 - A1 * y3 by rw [hA1, hA3]; ring] at c2
  rw [show (p11 * y2 - p12 * y1) * y1 + (p21 * y2 - p22 * y1) * y2 + (p31 * y2 - p32 * y1) * y3 = A1 * y2 - A2 * y1 by rw [hA2, hA1]; ring] at c3
  rw [← hN1, ← hY] at r1
  rw [← hN2, ← hY] at r2
  rw [← hN3, ← hY] at r3
  rw [← ha, ← hY] at r4
  rw [← hY] at c1 c2 c3
  have s1 : (A2 * y3 - A3 * y2) ^ 2 ≤ ((p12 * y3 - p13 * y2) ^ 2 + (p22 * y3 - p23 * y2) ^ 2 + (p32 * y3 - p33 * y2) ^ 2) * Y := by
    rw [← c1]; exact le_add_of_nonneg_right (by positivity)
  have s2 : (A3 * y1 - A1 * y3) ^ 2 ≤ ((p13 * y1 - p11 * y3) ^ 2 + (p23 * y1 - p21 * y3) ^ 2 + (p33 * y1 - p31 * y3) ^ 2) * Y := by
    rw [← c2]; exact le_add_of_nonneg_right (by positivity)
  have s3 : (A1 * y2 - A2 * y1) ^ 2 ≤ ((p11 * y2 - p12 * y1) ^ 2 + (p21 * y2 - p22 * y1) ^ 2 + (p31 * y2 - p32 * y1) ^ 2) * Y := by
    rw [← c3]; exact le_add_of_nonneg_right (by positivity)
  linear_combination s1 + s2 + s3 - r4 + Y * r1 + Y * r2 + Y * r3

/-- the combination of the three facts; h is the size of the matrix, k its curl, Y = |y|^2 -/
lemma combine (N1 N2 N3 A1 A2 A3 y1 y2 y3 a Y h k : ℝ) (hY : Y = y1 ^ 2 + y2 ^ 2 + y3 ^ 2)
    (ha : a = A1 * y1 + A2 * y2 + A3 * y3) (ha' : a = N1 * y1 + N2 * y2 + N3 * y3)
    (h1 : Y * (N1 ^ 2 + N2 ^ 2 + N3 ^ 2) + Y * (A1 ^ 2 + A2 ^ 2 + A3 ^ 2) - a ^ 2 ≤ Y ^ 2 * h)
    (h2 : (N1 - A1) ^ 2 + (N2 - A2) ^ 2 + (N3 - A3) ^ 2 ≤ k * Y) (h3 : 5 * k ≤ h) (hp : 0 < Y) :
    Y * h - (A1 ^ 2 + A2 ^ 2 + A3 ^ 2) + (N1 ^ 2 + N2 ^ 2 + N3 ^ 2) ≤ 2 * Y * (h - k) := by
  have sq : 0 ≤ (3 * Y * (N1 - A1) - (Y * (N1 + A1) - 2 * a * y1)) ^ 2 + (3 * Y * (N2 - A2) - (Y * (N2 + A2) - 2 * a * y2)) ^ 2
      + (3 * Y * (N3 - A3) - (Y * (N3 + A3) - 2 * a * y3)) ^ 2 := by positivity
  set n := N1 ^ 2 + N2 ^ 2 + N3 ^ 2 with hn
  set l := A1 ^ 2 + A2 ^ 2 + A3 ^ 2 with hl
  set X := (N1 - A1) ^ 2 + (N2 - A2) ^ 2 + (N3 - A3) ^ 2 with hX
  have e : (3 * Y * (N1 - A1) - (Y * (N1 + A1) - 2 * a * y1)) ^ 2 + (3 * Y * (N2 - A2) - (Y * (N2 + A2) - 2 * a * y2)) ^ 2
      + (3 * Y * (N3 - A3) - (Y * (N3 + A3) - 2 * a * y3)) ^ 2 = Y * (8 * Y * X + 2 * (Y * n + Y * l) - 4 * a ^ 2 - 6 * Y * (n - l)) := by
    have e1 : (N1 - A1) * y1 + (N2 - A2) * y2 + (N3 - A3) * y3 = 0 := by linear_combination ha - ha'
    have e2 : (N1 + A1) * y1 + (N2 + A2) * y2 + (N3 + A3) * y3 = 2 * a := by linear_combination -ha - ha'
    rw [hn, hl, hX]
    linear_combination (12 * a * Y) * e1 - 4 * a * Y * e2 - 4 * a ^ 2 * hY
  rw [e] at sq
  have sq' := nonneg_of_mul_nonneg_right sq hp
  have h4 : 0 ≤ Y * (8 * X + 2 * Y * h - 6 * (n - l)) := by nlinarith [sq_nonneg a]
  have h5 := nonneg_of_mul_nonneg_right h4 hp
  nlinarith

/-- the matrix m s + tau b n, b = s n, has little curl: h - 5 k is a sum of squares -/
lemma curlSmall (s11 s12 s13 s22 s23 s33 n1 n2 n3 m t b1 b2 b3 c : ℝ) (hn : n1 ^ 2 + n2 ^ 2 + n3 ^ 2 = 1) (h0 : 0 ≤ t) (h1 : t ≤ m)
    (hb1 : b1 = s11 * n1 + s12 * n2 + s13 * n3) (hb2 : b2 = s12 * n1 + s22 * n2 + s23 * n3) (hb3 : b3 = s13 * n1 + s23 * n2 + s33 * n3)
    (hc : c = b1 * n1 + b2 * n2 + b3 * n3) :
    5 * (t ^ 2 * (b1 ^ 2 + b2 ^ 2 + b3 ^ 2 - c ^ 2)) ≤
      m ^ 2 * (s11 ^ 2 + s22 ^ 2 + s33 ^ 2 + 2 * s12 ^ 2 + 2 * s13 ^ 2 + 2 * s23 ^ 2) + (2 * m * t + t ^ 2) * (b1 ^ 2 + b2 ^ 2 + b3 ^ 2) := by
  have q : 0 ≤ (s11 - 2 * n1 * b1 + c * n1 ^ 2) ^ 2 + (s22 - 2 * n2 * b2 + c * n2 ^ 2) ^ 2 + (s33 - 2 * n3 * b3 + c * n3 ^ 2) ^ 2
      + 2 * (s12 - n1 * b2 - n2 * b1 + c * n1 * n2) ^ 2 + 2 * (s13 - n1 * b3 - n3 * b1 + c * n1 * n3) ^ 2 + 2 * (s23 - n2 * b3 - n3 * b2 + c * n2 * n3) ^ 2 := by positivity
  set B := b1 ^ 2 + b2 ^ 2 + b3 ^ 2 with hB
  have e : (s11 - 2 * n1 * b1 + c * n1 ^ 2) ^ 2 + (s22 - 2 * n2 * b2 + c * n2 ^ 2) ^ 2 + (s33 - 2 * n3 * b3 + c * n3 ^ 2) ^ 2
      + 2 * (s12 - n1 * b2 - n2 * b1 + c * n1 * n2) ^ 2 + 2 * (s13 - n1 * b3 - n3 * b1 + c * n1 * n3) ^ 2 + 2 * (s23 - n2 * b3 - n3 * b2 + c * n2 * n3) ^ 2
      = s11 ^ 2 + s22 ^ 2 + s33 ^ 2 + 2 * s12 ^ 2 + 2 * s13 ^ 2 + 2 * s23 ^ 2 - 2 * B + c ^ 2 := by
    rw [hB]
    linear_combination (4 * b1 - 2 * c * n1) * hb1 + (4 * b2 - 2 * c * n2) * hb2 + (4 * b3 - 2 * c * n3) * hb3
      + (4 * c * (n1 ^ 2 + n2 ^ 2 + n3 ^ 2) - 4 * c - 2 * (b1 * n1 + b2 * n2 + b3 * n3)) * hc
      + (2 * (b1 ^ 2 + b2 ^ 2 + b3 ^ 2) + c ^ 2 * (n1 ^ 2 + n2 ^ 2 + n3 ^ 2 - 3)) * hn
  rw [e] at q
  have hl := lag b1 b2 b3 n1 n2 n3
  rw [hn, ← hc, ← hB] at hl
  have hB1 : 0 ≤ B - c ^ 2 := by
    have : 0 ≤ (b2 * n3 - b3 * n2) ^ 2 + (b3 * n1 - b1 * n3) ^ 2 + (b1 * n2 - b2 * n1) ^ 2 := by positivity
    linarith
  have hm : 0 ≤ m := h0.trans h1
  have m1 : t ^ 2 ≤ m ^ 2 := pow_le_pow_left₀ h0 h1 2
  have m2 : t ^ 2 ≤ m * t := by nlinarith
  have g1 := mul_nonneg (sq_nonneg m) q
  have g2 := mul_nonneg (sub_nonneg.2 m1) hB1
  have g3 := mul_nonneg (sub_nonneg.2 m2) hB1
  have g4 := mul_nonneg (sq_nonneg m) (sq_nonneg c)
  have g5 := mul_nonneg (mul_nonneg hm h0) (sq_nonneg c)
  have g6 := mul_nonneg (sq_nonneg t) (sq_nonneg c)
  linarith

/-- the length of the curl part applied to y -/
lemma curlLen (n1 n2 n3 y1 y2 y3 t b1 b2 b3 c β ν : ℝ) (hn : n1 ^ 2 + n2 ^ 2 + n3 ^ 2 = 1) (hc : c = b1 * n1 + b2 * n2 + b3 * n3)
    (hβ : β = b1 * y1 + b2 * y2 + b3 * y3) (hν : ν = n1 * y1 + n2 * y2 + n3 * y3) :
    (t * (ν * b1 - β * n1)) ^ 2 + (t * (ν * b2 - β * n2)) ^ 2 + (t * (ν * b3 - β * n3)) ^ 2 ≤
      (t ^ 2 * (b1 ^ 2 + b2 ^ 2 + b3 ^ 2 - c ^ 2)) * (y1 ^ 2 + y2 ^ 2 + y3 ^ 2) := by
  have hl := lag b1 b2 b3 n1 n2 n3
  rw [hn, ← hc, mul_one] at hl
  -- y crossed with b x n
  have h2 := lag (b2 * n3 - b3 * n2) (b3 * n1 - b1 * n3) (b1 * n2 - b2 * n1) y1 y2 y3
  have h3 : b1 ^ 2 + b2 ^ 2 + b3 ^ 2 - c ^ 2 = (b2 * n3 - b3 * n2) ^ 2 + (b3 * n1 - b1 * n3) ^ 2 + (b1 * n2 - b2 * n1) ^ 2 := by linarith
  rw [h3, mul_assoc, ← h2, hβ, hν]
  have : 0 ≤ (t * ((b2 * n3 - b3 * n2) * y1 + (b3 * n1 - b1 * n3) * y2 + (b1 * n2 - b2 * n1) * y3)) ^ 2 := sq_nonneg _
  linear_combination this

lemma nsq (x : Space) : ‖x‖ ^ 2 = x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 := by
  rw [EuclideanSpace.norm_sq_eq, Fin.sum_univ_three]; simp

lemma inn (x y : Space) : inner ℝ x y = x 0 * y 0 + x 1 * y 1 + x 2 * y 2 := by
  rw [PiLp.inner_apply, Fin.sum_univ_three]; simp; ring

lemma e_apply (i j : Fin 3) : e i j = if j = i then 1 else 0 := by simp [e]

end FEX5.C

theorem FEX5.stiffnessAlgebra : FEX5.StiffnessAlgebra := by
  intro s n m t hs hn h0 h1
  have hn' : n 0 ^ 2 + n 1 ^ 2 + n 2 ^ 2 = 1 := by rw [← FEX5.C.nsq, hn, one_pow]
  set b := fun i => inner ℝ (s i) n with hbd
  have hb0 : b 0 = s 0 0 * n 0 + s 0 1 * n 1 + s 0 2 * n 2 := FEX5.C.inn _ _
  have hb1 : b 1 = s 0 1 * n 0 + s 1 1 * n 1 + s 1 2 * n 2 := by rw [hs 0 1]; exact FEX5.C.inn _ _
  have hb2 : b 2 = s 0 2 * n 0 + s 1 2 * n 1 + s 2 2 * n 2 := by rw [hs 0 2, hs 1 2]; exact FEX5.C.inn _ _
  set p : FEX5.Mat := fun i => m • s i + (t * b i) • n with hp
  have pij : ∀ i j, p i j = m * s i j + t * b i * n j := fun i j => by simp [hp]
  set c := b 0 * n 0 + b 1 * n 1 + b 2 * n 2 with hc
  set k := t ^ 2 * (b 0 ^ 2 + b 1 ^ 2 + b 2 ^ 2 - c ^ 2) with hk
  have hhs : FEX5.hs p = p 0 0 ^ 2 + p 0 1 ^ 2 + p 0 2 ^ 2 + (p 1 0 ^ 2 + p 1 1 ^ 2 + p 1 2 ^ 2) + (p 2 0 ^ 2 + p 2 1 ^ 2 + p 2 2 ^ 2) := by
    simp only [FEX5.hs, Fin.sum_univ_three, FEX5.C.nsq]
  have h5 : 5 * k ≤ FEX5.hs p := by
    have := FEX5.C.curlSmall (s 0 0) (s 0 1) (s 0 2) (s 1 1) (s 1 2) (s 2 2) (n 0) (n 1) (n 2) m t (b 0) (b 1) (b 2) c hn' h0 h1 hb0 hb1 hb2 hc
    refine this.trans (le_of_eq ?_)
    rw [hhs]; simp only [pij]; rw [hs 1 0, hs 2 0, hs 2 1]
    linear_combination (2 * m * t * b 0) * hb0 + (2 * m * t * b 1) * hb1 + (2 * m * t * b 2) * hb2 - t ^ 2 * (b 0 ^ 2 + b 1 ^ 2 + b 2 ^ 2) * hn'
  have htr : FEX5.tr2 p = FEX5.hs p - k := by
    have hl := FEX5.C.lag (b 0) (b 1) (b 2) (n 0) (n 1) (n 2)
    rw [hn', ← hc] at hl
    rw [hhs, hk]
    simp only [FEX5.tr2, Fin.sum_univ_three, pij]; rw [hs 1 0, hs 2 0, hs 2 1]
    linear_combination -t ^ 2 * hl
  refine ⟨by rw [htr]; linarith, fun y => ?_⟩
  rcases eq_or_ne y 0 with rfl | hy
  · simp [FEX5.along, FEX5.normal]
  have hY : 0 < ‖y‖ ^ 2 := by positivity
  have hA : ∀ j, FEX5.along p y j = y 0 * p 0 j + y 1 * p 1 j + y 2 * p 2 j := fun j => by
    simp [FEX5.along, Fin.sum_univ_three]
  have hN : ∀ j, FEX5.normal p y j = p j 0 * y 0 + p j 1 * y 1 + p j 2 * y 2 := fun j => by
    rw [← FEX5.C.inn]
    simp [FEX5.normal, FEX5.C.e_apply]
  have d : ∀ j, FEX5.normal p y j - FEX5.along p y j = t * ((n 0 * y 0 + n 1 * y 1 + n 2 * y 2) * b j - (b 0 * y 0 + b 1 * y 1 + b 2 * y 2) * n j) := fun j => by
    rw [hN, hA]; simp only [pij]; rw [hs 0 j, hs 1 j, hs 2 j]; ring
  rw [htr, FEX5.C.nsq (FEX5.along p y), FEX5.C.nsq (FEX5.normal p y)]
  refine FEX5.C.combine _ _ _ _ _ _ (y 0) (y 1) (y 2) _ _ _ _ (FEX5.C.nsq y) rfl ?_ ?_ ?_ h5 hY
  · simp only [hA, hN]; ring
  · rw [hhs]
    exact FEX5.C.twoSided _ _ _ _ _ _ _ _ _ (y 0) (y 1) (y 2) _ _ _ _ _ _ _ _ (hN 0) (hN 1) (hN 2) (hA 0) (hA 1) (hA 2) rfl (FEX5.C.nsq y)
  · rw [d, d, d, FEX5.C.nsq y]
    exact FEX5.C.curlLen _ _ _ _ _ _ t _ _ _ c _ _ hn' hc rfl rfl

namespace FEX5.C

/-! ## C1, Campanato's argument -/

/-- the average minimises the mean square -/
lemma avg_near {V : Space → Space} {s : Set Space} (hs0 : 0 < volume.real s) (hs : volume s ≠ ⊤) (hm : MemLp V 2 (volume.restrict s)) (c : Space) :
    ‖(⨍ y in s, V y) - c‖ ^ 2 * volume.real s ≤ ∫ y in s, ‖V y - c‖ ^ 2 := by
  have : IsFiniteMeasure (volume.restrict s) := ⟨by rw [Measure.restrict_apply_univ]; exact hs.lt_top⟩
  have h2 : MemLp (fun y => V y - c) 2 (volume.restrict s) := hm.sub (memLp_const c)
  have h1 : Integrable (fun y => V y - c) (volume.restrict s) := h2.integrable (by norm_num)
  have hV : Integrable V (volume.restrict s) := hm.integrable (by norm_num)
  have hq : Integrable (fun y => ‖V y - c‖ ^ 2) (volume.restrict s) := (memLp_two_iff_integrable_sq_norm h2.1).1 h2
  set v := volume.real s with hv
  set J := ∫ y in s, ‖V y - c‖ with hJ
  have hJ0 : 0 ≤ J := integral_nonneg fun y => norm_nonneg _
  have e1 : (⨍ y in s, V y) - c = v⁻¹ • ∫ y in s, (V y - c) := by
    rw [integral_sub hV (integrable_const _), setAverage_eq, smul_sub]
    simp only [integral_const, measureReal_restrict_apply_univ]
    rw [← hv, inv_smul_smul₀ hs0.ne']
  have e2 : ‖(⨍ y in s, V y) - c‖ ≤ v⁻¹ * J := by
    rw [e1, norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.2 hs0)]
    exact mul_le_mul_of_nonneg_left (norm_integral_le_integral_norm _) (inv_pos.2 hs0).le
  have e3 : 0 ≤ ∫ y in s, (‖V y - c‖ - v⁻¹ * J) ^ 2 := integral_nonneg fun y => sq_nonneg _
  have e4 : ∫ y in s, (‖V y - c‖ - v⁻¹ * J) ^ 2 = (∫ y in s, ‖V y - c‖ ^ 2) - 2 * (v⁻¹ * J) * J + (v⁻¹ * J) ^ 2 * v := by
    have : ∀ y, (‖V y - c‖ - v⁻¹ * J) ^ 2 = ‖V y - c‖ ^ 2 - 2 * (v⁻¹ * J) * ‖V y - c‖ + (v⁻¹ * J) ^ 2 := fun y => by ring
    simp_rw [this]
    have i1 : Integrable (fun y => 2 * (v⁻¹ * J) * ‖V y - c‖) (volume.restrict s) := h1.norm.const_mul _
    have i2 : Integrable (fun y => ‖V y - c‖ ^ 2 - 2 * (v⁻¹ * J) * ‖V y - c‖) (volume.restrict s) := hq.sub i1
    rw [integral_add i2 (integrable_const _), integral_sub hq i1, integral_const_mul]
    simp only [integral_const, measureReal_restrict_apply_univ, smul_eq_mul]
    rw [← hv, ← hJ]; ring
  rw [e4] at e3
  have e5 : (v⁻¹ * J) ^ 2 * v = (v⁻¹ * J) * J := by field_simp
  have e6 : ‖(⨍ y in s, V y) - c‖ ^ 2 * v ≤ (v⁻¹ * J) ^ 2 * v :=
    mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (norm_nonneg _) e2 2) hs0.le
  linarith

lemma ball_ae (x : Space) (r : ℝ) : (closedBall x r : Set Space) =ᵐ[volume] ball x r := by
  have h1 : ball x r ⊆ closedBall x r := ball_subset_closedBall
  have h2 : volume (closedBall x r) ≤ volume (ball x r) := (Measure.addHaar_closedBall_eq_addHaar_ball volume x r).le
  exact (ae_eq_of_subset_of_measure_ge h1 h2 measurableSet_ball.nullMeasurableSet measure_closedBall_lt_top.ne).symm

lemma vol_ball (x : Space) {r : ℝ} (hr : 0 ≤ r) : volume.real (closedBall x r) = r ^ 3 * volume.real (ball (0 : Space) 1) := by
  rw [Measure.addHaar_real_closedBall volume x hr, finrank_euclideanSpace_fin]

/-- the average over a ball of fixed radius is continuous in the centre -/
lemma avg_continuous {V : Space → Space} (hV : LocallyIntegrable V volume) {r : ℝ} (hr : 0 ≤ r) :
    Continuous fun x : Space => ⨍ y in closedBall x r, V y := by
  have e0 : (fun x : Space => ⨍ y in closedBall x r, V y) =
      fun x => (r ^ 3 * volume.real (ball (0 : Space) 1))⁻¹ • ∫ y, (closedBall x r).indicator V y := by
    funext x
    rw [setAverage_eq, vol_ball x hr, integral_indicator measurableSet_closedBall]
  rw [e0]
  suffices h : Continuous fun x : Space => ∫ y, (closedBall x r).indicator V y from
    (continuous_const_smul (r ^ 3 * volume.real (ball (0 : Space) 1))⁻¹).comp h
  refine continuous_iff_continuousAt.2 fun x0 => ?_
  refine continuousAt_of_dominated (bound := (closedBall x0 (r + 1)).indicator fun y => ‖V y‖) ?_ ?_ ?_ ?_
  · exact Eventually.of_forall fun x => hV.aestronglyMeasurable.indicator measurableSet_closedBall
  · filter_upwards [ball_mem_nhds x0 one_pos] with x hx
    refine Eventually.of_forall fun y => ?_
    rw [mem_ball] at hx
    rw [norm_indicator_eq_indicator_norm]
    refine indicator_le_indicator_of_subset (fun z hz => ?_) (fun z => norm_nonneg _) y
    rw [mem_closedBall] at hz ⊢; linarith [dist_triangle z x x0]
  · have hi : IntegrableOn (fun y => ‖V y‖) (closedBall x0 (r + 1)) volume := (hV.integrableOn_isCompact (isCompact_closedBall _ _)).norm
    exact (integrable_indicator_iff measurableSet_closedBall).2 hi
  · have hs : ∀ᵐ y : Space ∂volume, y ∉ sphere x0 r := measure_eq_zero_iff_ae_notMem.1 (Measure.addHaar_sphere volume x0 r)
    filter_upwards [hs] with y hy
    rcases lt_or_gt_of_ne (show dist y x0 ≠ r from hy) with h | h
    · have : (fun x => (closedBall x r).indicator V y) =ᶠ[𝓝 x0] fun _ => V y := by
        have hc : Continuous fun x : Space => dist y x := by fun_prop
        filter_upwards [hc.continuousAt.eventually (gt_mem_nhds h)] with x hx
        exact indicator_of_mem (mem_closedBall.2 hx.le) _
      exact continuousAt_const.congr this.symm
    · have : (fun x => (closedBall x r).indicator V y) =ᶠ[𝓝 x0] fun _ => 0 := by
        have hc : Continuous fun x : Space => dist y x := by fun_prop
        filter_upwards [hc.continuousAt.eventually (lt_mem_nhds h)] with x hx
        exact indicator_of_notMem (fun h' => absurd (mem_closedBall.1 h') (not_le.2 hx)) _
      exact continuousAt_const.congr this.symm

/-- the ratio of the steps -/
def ρ : ℝ := (1 / 2 : ℝ) ^ (1 / 16 : ℝ)

lemma ρ_pos : 0 < ρ := by unfold ρ; positivity
lemma ρ_lt : ρ < 1 := Real.rpow_lt_one (by norm_num) (by norm_num) (by norm_num)

lemma pow_split (k : ℕ) : ((1 / 2 : ℝ) ^ k) ^ (25 / 8 : ℝ) = ((1 / 2 : ℝ) ^ k) ^ 3 * (ρ ^ k) ^ 2 := by
  have h : (0:ℝ) < (1 / 2 : ℝ) ^ k := by positivity
  have e : (ρ ^ k) ^ 2 = ((1 / 2 : ℝ) ^ k) ^ (1 / 8 : ℝ) := by
    unfold ρ
    rw [← pow_mul, ← Real.rpow_natCast, ← Real.rpow_mul (by norm_num), ← Real.rpow_natCast, ← Real.rpow_mul (by norm_num)]
    congr 1; push_cast; ring
  rw [e, ← Real.rpow_natCast (_ ^ k) 3, ← Real.rpow_add h]
  norm_num

/-- averages over balls of radius 2^-k -/
def av (V : Space → Space) (k : ℕ) (x : Space) : Space := ⨍ y in closedBall x ((1 / 2 : ℝ) ^ k), V y

lemma av_step {V : Space → Space} (hm : AEStronglyMeasurable V volume) (hs : ∀ R : ℝ, IntegrableOn (fun x => ‖V x‖ ^ 2) (ball 0 R) volume) {C : ℝ} (hC : 0 ≤ C) {x : Space}
    (h : ∀ r : ℝ, 0 < r → r ≤ 1 → ∃ c : Space, (∫ y in ball x r, ‖V y - c‖ ^ 2) ≤ C * r ^ (25 / 8 : ℝ)) (k : ℕ) :
    dist (av V k x) (av V (k + 1) x) ≤ 2 * √(8 * C / volume.real (ball (0 : Space) 1)) * ρ ^ k := by
  set v := volume.real (ball (0 : Space) 1) with hv
  have hv0 : 0 < v := ENNReal.toReal_pos (measure_ball_pos _ _ one_pos).ne' measure_ball_lt_top.ne
  have hr : (0:ℝ) < (1 / 2 : ℝ) ^ k := by positivity
  obtain ⟨c, hc⟩ := h _ hr (pow_le_one₀ (by norm_num) (by norm_num))
  rw [pow_split] at hc
  have hr2 : (1 / 2 : ℝ) ^ (k + 1) = (1 / 2 : ℝ) ^ k / 2 := by rw [pow_succ]; ring
  have hL : ∀ s : ℝ, MemLp V 2 (volume.restrict (closedBall x s)) := fun s => by
    refine (memLp_two_iff_integrable_sq_norm hm.restrict).2 ((hs (s + ‖x‖ + 1)).mono_set fun y hy => ?_)
    rw [mem_closedBall, dist_eq_norm] at hy
    rw [mem_ball_zero_iff]
    have := norm_add_le (y - x) x
    rw [sub_add_cancel] at this; linarith
  have hfin : ∀ s : ℝ, volume (closedBall x s) ≠ ⊤ := fun s => measure_closedBall_lt_top.ne
  have key : ∀ s : ℝ, 0 < s → s ≤ (1 / 2 : ℝ) ^ k → ((1 / 2 : ℝ) ^ k) ^ 3 ≤ 8 * s ^ 3 →
      ‖(⨍ y in closedBall x s, V y) - c‖ ≤ √(8 * C / v) * ρ ^ k := by
    intro s hs0 hs1 hs2
    have hp : 0 < volume.real (closedBall x s) := by rw [vol_ball x hs0.le]; positivity
    have a1 := avg_near hp (hfin s) (hL s) c
    have a2 : ∫ y in closedBall x s, ‖V y - c‖ ^ 2 ≤ ∫ y in closedBall x ((1 / 2 : ℝ) ^ k), ‖V y - c‖ ^ 2 := by
      refine setIntegral_mono_set ?_ (Eventually.of_forall fun y => by positivity) (closedBall_subset_closedBall hs1).eventuallyLE
      have : IsFiniteMeasure (volume.restrict (closedBall x ((1 / 2 : ℝ) ^ k))) := ⟨by rw [Measure.restrict_apply_univ]; exact (hfin _).lt_top⟩
      have h2 : MemLp (fun y => V y - c) 2 (volume.restrict (closedBall x ((1 / 2 : ℝ) ^ k))) := (hL _).sub (memLp_const c)
      exact (memLp_two_iff_integrable_sq_norm h2.1).1 h2
    rw [setIntegral_congr_set (ball_ae x ((1 / 2 : ℝ) ^ k))] at a2
    rw [vol_ball x hs0.le] at a1
    set N := ‖(⨍ y in closedBall x s, V y) - c‖ with hN
    set q := ρ ^ k with hq
    have hq0 : 0 ≤ q := pow_nonneg ρ_pos.le k
    have a3 : N ^ 2 * (s ^ 3 * v) ≤ C * ((8 * s ^ 3) * q ^ 2) :=
      (a1.trans (a2.trans hc)).trans (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hs2 (sq_nonneg _)) hC)
    have a4 : N ^ 2 * v ≤ 8 * C * q ^ 2 := by
      have hs3 : 0 < s ^ 3 := by positivity
      refine le_of_mul_le_mul_left ?_ hs3
      linarith
    have a5 : N ^ 2 ≤ (√(8 * C / v) * q) ^ 2 := by
      rw [mul_pow, Real.sq_sqrt (by positivity), div_mul_eq_mul_div, le_div_iff₀ hv0]; exact a4
    exact (sq_le_sq₀ (norm_nonneg _) (by positivity)).1 a5
  have b1 := key _ hr le_rfl (by nlinarith [pow_pos hr 3])
  have b2 := key ((1 / 2 : ℝ) ^ (k + 1)) (by positivity) (by rw [hr2]; linarith) (by rw [hr2]; apply le_of_eq; ring)
  have b3 := dist_triangle_right (av V k x) (av V (k + 1) x) c
  rw [dist_eq_norm _ c, dist_eq_norm _ c] at b3
  unfold av at b3 ⊢
  linarith

end FEX5.C

theorem FEX5.continuousVersion : FEX5.ContinuousVersion := by
  intro V hm hs hdec
  have hl := FEX2.M.locInt hm hs
  have hc : ∀ R : ℝ, 0 < R → ∃ D : ℝ, ∀ x ∈ ball (0 : Space) R, ∀ k, dist (FEX5.C.av V k x) (FEX5.C.av V (k + 1) x) ≤ D * FEX5.C.ρ ^ k := by
    intro R hR
    obtain ⟨C, hC, h⟩ := hdec R hR
    exact ⟨_, fun x hx k => FEX5.C.av_step hm hs hC (h x hx) k⟩
  have hlim : ∀ x, ∃ y, Tendsto (fun k => FEX5.C.av V k x) atTop (𝓝 y) := by
    intro x
    obtain ⟨D, hD⟩ := hc (‖x‖ + 1) (by positivity)
    exact cauchySeq_tendsto_of_complete (cauchySeq_of_le_geometric _ D FEX5.C.ρ_lt (hD x (by rw [mem_ball_zero_iff]; linarith)))
  choose W hW using hlim
  refine ⟨W, ?_, ?_⟩
  · have hloc : TendstoLocallyUniformly (FEX5.C.av V) W atTop := by
      rw [tendstoLocallyUniformly_iff_forall_isCompact]
      intro A hA
      obtain ⟨R, hR⟩ := hA.isBounded.subset_ball_lt 0 0
      obtain ⟨D, hD⟩ := hc R hR.1
      have h0 : Tendsto (fun k : ℕ => D * FEX5.C.ρ ^ k / (1 - FEX5.C.ρ)) atTop (𝓝 0) := by
        simpa using ((tendsto_pow_atTop_nhds_zero_of_lt_one FEX5.C.ρ_pos.le FEX5.C.ρ_lt).const_mul D).div_const (1 - FEX5.C.ρ)
      rw [Metric.tendstoUniformlyOn_iff]
      intro ε hε
      filter_upwards [h0.eventually (gt_mem_nhds hε)] with k hk x hx
      rw [dist_comm]
      exact (dist_le_of_le_geometric_of_tendsto _ D FEX5.C.ρ_lt (hD x (hR.2 hx)) (hW x) k).trans_lt hk
    exact hloc.continuous (Frequently.of_forall fun k => FEX5.C.avg_continuous hl (by positivity))
  · filter_upwards [IsUnifLocDoublingMeasure.ae_tendsto_average (μ := (volume : Measure Space)) hl 1] with x hx
    refine tendsto_nhds_unique (hW x) (hx (l := atTop) (fun _ => x) (fun k : ℕ => (1 / 2 : ℝ) ^ k) ?_ ?_)
    · exact tendsto_nhdsWithin_iff.2 ⟨tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num) (by norm_num), Eventually.of_forall fun k => by
        show (0:ℝ) < _; positivity⟩
    · exact Eventually.of_forall fun k => mem_closedBall_self (by positivity)

namespace FEX5.C
open FEX1 (Test Potential)

/-! ## C2, the field read back from its flux -/

/-- the size of the flux fixes the size of the field -/
lemma size_inj {a s t : ℝ} (ha : 0 < a) (hs : 0 ≤ s) (ht : 0 ≤ t) (h : s ^ 2 / (a + s) = t ^ 2 / (a + t)) : s = t := by
  rw [div_eq_div_iff (by positivity) (by positivity)] at h
  have h1 : (s - t) * (a * (s + t) + s * t) = 0 := by linear_combination h
  rcases mul_eq_zero.1 h1 with h2 | h2
  · linarith
  · have h3 : 0 ≤ s * t := by positivity
    have h4 : 0 ≤ a * (s + t) := by positivity
    have h5 : a * (s + t) = 0 := by linarith
    rcases mul_eq_zero.1 h5 with h6 | h6 <;> linarith

/-- the inverse of the flux map -/
def back (K : SOB1.Coef) (z : Space) : Space := (FEX1.A23.T K ‖z‖ / ‖z‖) • z

lemma back_norm (K : SOB1.Coef) (z : Space) : ‖back K z‖ = FEX1.A23.T K ‖z‖ := by
  have hT := FEX1.A23.T_nonneg K (norm_nonneg z)
  unfold back
  rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
  by_cases hz : z = 0
  · subst hz; simp [FEX1.A23.T_zero]
  · exact div_mul_cancel₀ _ (norm_ne_zero_iff.2 hz)

lemma back_continuous (K : SOB1.Coef) : Continuous (back K) := by
  have hT : Continuous fun z : Space => FEX1.A23.T K ‖z‖ := (FEX1.A23.T_continuous K).comp continuous_norm
  refine continuous_iff_continuousAt.2 fun z => ?_
  by_cases hz : z = 0
  · subst hz
    have h0 : back K 0 = 0 := by simp [back]
    rw [ContinuousAt, h0, tendsto_zero_iff_norm_tendsto_zero]
    simp_rw [back_norm K]
    simpa [FEX1.A23.T_zero] using hT.tendsto 0
  · exact (hT.continuousAt.div continuous_norm.continuousAt (norm_ne_zero_iff.2 hz)).smul continuousAt_id

lemma back_Df (K : SOB1.Coef) (w : Space) : back K (K.Df w) = w := by
  by_cases hw : w = 0
  · subst hw; simp [back, FEX1.A23.Df_eq]
  have ha := K.a0_pos
  have hd : 0 < 2 * K.c / K.a0 ^ 2 := by have := K.c_pos; positivity
  have hn : 0 < ‖w‖ := norm_pos_iff.2 hw
  have hm : 0 < 2 * K.c / K.a0 ^ 2 * (‖w‖ / (K.a0 + ‖w‖)) := by positivity
  have e : ‖K.Df w‖ = 2 * K.c / K.a0 ^ 2 * (‖w‖ / (K.a0 + ‖w‖)) * ‖w‖ := by
    rw [FEX1.A23.Df_eq, norm_smul, Real.norm_eq_abs, abs_of_pos hm]
  have ht : FEX1.A23.T K ‖K.Df w‖ = ‖w‖ := by
    refine size_inj ha (FEX1.A23.T_nonneg K (norm_nonneg _)) hn.le (mul_left_cancel₀ hd.ne' ?_)
    rw [FEX1.A23.T_law K (norm_nonneg _), e]; ring
  unfold back
  rw [ht, e, FEX1.A23.Df_eq, smul_smul]
  have : ‖w‖ / (2 * K.c / K.a0 ^ 2 * (‖w‖ / (K.a0 + ‖w‖)) * ‖w‖) * (2 * K.c / K.a0 ^ 2 * (‖w‖ / (K.a0 + ‖w‖))) = 1 := by
    generalize 2 * K.c / K.a0 ^ 2 * (‖w‖ / (K.a0 + ‖w‖)) = q at *
    field_simp
  rw [this, one_smul]

/-! ## C3, a potential with a continuous field is of class C^1 -/

/-- bumps that shrink to a point -/
def bump (n : ℕ) : ContDiffBump (0 : Space) := ⟨1 / (n + 1) / 2, 1 / (n + 1), by positivity, by
  have : (0:ℝ) < 1 / (n + 1) := by positivity
  linarith⟩

lemma bump_lim : Tendsto (fun n => (bump n).rOut) atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat

/-- the mollified field approaches a continuous field uniformly on every ball -/
lemma moll_unif {h : Space → Space} (hh : Continuous h) (x0 : Space) (R : ℝ) :
    TendstoUniformlyOn (fun n x => ∫ t, (bump n).normed volume t • h (x - t)) h atTop (ball x0 R) := by
  have hu := (isCompact_closedBall x0 (R + 1)).uniformContinuousOn_of_continuous hh.continuousOn
  rw [Metric.uniformContinuousOn_iff_le] at hu
  rw [Metric.tendstoUniformlyOn_iff]
  intro ε hε
  obtain ⟨δ, hδ, H⟩ := hu (ε / 2) (by positivity)
  filter_upwards [bump_lim.eventually (gt_mem_nhds (lt_min hδ one_pos))] with n hn x hx
  have hn1 := hn.trans_le (min_le_left _ _)
  have hn2 := hn.trans_le (min_le_right _ _)
  have h1 : dist (((bump n).normed volume ⋆[ContinuousLinearMap.lsmul ℝ ℝ, volume] h : Space → Space) x) (h x) ≤ ε / 2 := by
    refine (bump n).dist_normed_convolution_le hh.aestronglyMeasurable fun y hy => ?_
    rw [mem_ball] at hy hx
    refine H y ?_ x ?_ (by linarith)
    · rw [mem_closedBall]; linarith [dist_triangle y x x0]
    · rw [mem_closedBall]; linarith
  rw [dist_comm]
  refine lt_of_le_of_lt h1 (by linarith)

end FEX5.C

theorem FEX5.readBack (K : SOB1.Coef) : FEX5.ReadBack K :=
  ⟨FEX5.C.back K, FEX5.C.back_continuous K, FEX5.C.back_Df K⟩

theorem FEX5.classicalPotential : FEX5.ClassicalPotential := by
  intro u g g' hu hg' he
  have hsu : ∀ R : ℝ, IntegrableOn (fun x => ‖u x‖ ^ 2) (ball 0 R) volume := by simpa using hu.sq_u
  have hul := FEX2.M.locInt hu.meas_u hsu
  have hgl := FEX2.M.locInt hu.meas_g hu.sq_g
  set U : ℕ → Space → ℝ := fun n => u ⋆[ContinuousLinearMap.mul ℝ ℝ, volume] (FEX5.C.bump n).normed volume with hU
  set G : ℕ → Space → Space := fun n x => ∫ t, (FEX5.C.bump n).normed volume t • g' (x - t) with hG
  have hUd : ∀ n x, HasFDerivAt (U n) (InnerProductSpace.toDual ℝ Space (G n x)) x := by
    intro n x
    have h1 : ContDiff ℝ ∞ (U n) :=
      (FEX5.C.bump n).hasCompactSupport_normed.contDiff_convolution_right (n := ⊤) _ hul ((FEX5.C.bump n).contDiff_normed (n := ⊤))
    have h2 : gradient (U n) x = G n x := by
      rw [hU, FEX2.M.gradMoll hu hul hgl]
      refine integral_congr_ae ?_
      have := (quasiMeasurePreserving_sub_left_of_right_invariant (volume : Measure Space) x).ae_eq_comp he
      filter_upwards [this] with t ht
      simp only [Function.comp_apply] at ht
      rw [ht]
    rw [← h2]
    exact (h1.differentiable (by simp) x).hasGradientAt.hasFDerivAt
  have hae : ∀ᵐ x : Space ∂volume, Tendsto (fun n => U n x) atTop (𝓝 (u x)) := by
    have := ContDiffBump.ae_convolution_tendsto_right_of_locallyIntegrable (μ := (volume : Measure Space)) (φ := FEX5.C.bump) (K := 2) (g := u)
      FEX5.C.bump_lim (Eventually.of_forall fun n => le_of_eq (by
        show (1:ℝ) / (n + 1) = 2 * (1 / (n + 1) / 2); ring)) hul
    filter_upwards [this] with x hx
    refine hx.congr fun n => ?_
    rw [hU]
    simp only
    rw [convolution_def, convolution_def, ← integral_sub_left_eq_self _ volume x]
    simp [mul_comm]
  obtain ⟨x0, hx0⟩ := hae.exists
  have hGu : ∀ R, TendstoUniformlyOn (fun n x => InnerProductSpace.toDual ℝ Space (G n x)) (fun x => InnerProductSpace.toDual ℝ Space (g' x)) atTop (ball x0 R) :=
    fun R => (InnerProductSpace.toDual ℝ Space).isometry.uniformContinuous.comp_tendstoUniformlyOn (FEX5.C.moll_unif hg' x0 R)
  have hcau : ∀ x, ∃ y, Tendsto (fun n => U n x) atTop (𝓝 y) := by
    intro x
    have h1 := uniformCauchySeqOn_ball_of_fderiv (𝕜 := ℝ) (f := U) (r := dist x x0 + 1) (hGu _).uniformCauchySeqOn (fun n y _ => hUd n y) hx0.cauchy_map
    exact cauchySeq_tendsto_of_complete (h1.cauchy_map (by rw [mem_ball]; linarith))
  choose φ hφ using hcau
  have hd : ∀ x, HasFDerivAt φ (InnerProductSpace.toDual ℝ Space (g' x)) x := fun x =>
    hasFDerivAt_of_tendstoLocallyUniformlyOn isOpen_ball (hGu (dist x x0 + 1)).tendstoLocallyUniformlyOn (fun n y _ => hUd n y)
      (fun y _ => hφ y) (by rw [mem_ball]; linarith)
  refine ⟨φ, contDiff_one_iff_hasFDerivAt.2 ⟨_, (InnerProductSpace.toDual ℝ Space).continuous.comp hg', hd⟩, ?_, fun x => HasGradientAt.gradient (hd x)⟩
  filter_upwards [hae] with x hx
  exact tendsto_nhds_unique (hφ x) hx

#print axioms FEX5.stiffnessAlgebra
#print axioms FEX5.continuousVersion
#print axioms FEX5.readBack
#print axioms FEX5.classicalPotential
