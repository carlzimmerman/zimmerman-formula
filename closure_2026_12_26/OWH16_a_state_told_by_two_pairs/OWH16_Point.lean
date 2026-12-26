import OWH16_Num
/-! OWH16, proofs, part 2: what holds at each place of a slice. Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open scoped RealInnerProductSpace
namespace OWH16
open OWH15

/-- energy of the one slice tested with N p/g, less energy of the other tested with N p: what the slopes give. v = p g, gu the slope of log g -/
lemma pt_grad {p N g : ℝ} {gp gN gu gv f1 f2 : Vec} (hg : g ≠ 0) (hv : gv = g • (gp + p • gu)) (h1 : f1 = g⁻¹ • (p • gN + N • gp - (N * p) • gu)) (h2 : f2 = p • gN + N • gp) :
    ⟪gv, f1⟫ - ⟪gp, f2⟫ = p ^ 2 * ⟪gN, gu⟫ - N * p ^ 2 * ‖gu‖ ^ 2 := by
  have e : ⟪gv, f1⟫ = ⟪gp + p • gu, p • gN + N • gp - (N * p) • gu⟫ := by
    rw [hv, h1, real_inner_smul_left, real_inner_smul_right, ← mul_assoc, mul_inv_cancel₀ hg, one_mul]
  rw [e, h2]
  simp only [inner_add_left, inner_add_right, inner_sub_right, real_inner_smul_left, real_inner_smul_right, real_inner_self_eq_norm_sq]
  rw [real_inner_comm gp gu, real_inner_comm gN gu]; ring

/-- and the rest of it -/
lemma pt_rest {p g : ℝ} (hp : 0 < p) (hg : 0 < g) (R A be N x1 x2 : ℝ) :
    (R * (p * g) - A / (p * g) ^ 7 + be * (p * g) ^ 5 - x2 * (p * g) ^ 5) * (N * (p * g⁻¹)) - (R * p - A / p ^ 7 + be * p ^ 5 - x1 * p ^ 5) * (N * p)
      = p ^ 6 * N * (A / p ^ 12 * (1 - (g ^ 8)⁻¹) + be * (g ^ 4 - 1) + (x1 - g ^ 4 * x2)) := by
  field_simp; ring

/-- THE PUSH. en is the push's energy |P||F| - wt; the first slice's push is F, the second's F' -/
lemma pt_push {L L' : Law} {F P F' P' gY : Vec} {a p N g u t : ℝ} (hp : 0 < p) (hg : 0 < g) (hN : 0 < N) (hE : L'.eps = L.eps)
    (h : L.Fits F ((p ^ 4)⁻¹ • P)) (h' : L'.Fits F' (((p * g) ^ 4)⁻¹ • P')) (hu : 0 ≤ g ^ 4 - 1 - 4 * u)
    (ht : L'.wt ‖F‖ - L.wt ‖F‖ ≤ t * (‖F‖ * ‖(p ^ 4)⁻¹ • P‖)) (hY : gY = -(a * N * p ^ 2) • F) :
    p ^ 6 * N * (4 * a ^ 2 * ((‖(p ^ 4)⁻¹ • P‖ * ‖F‖ - L.wt ‖F‖) - g ^ 4 * (‖((p * g) ^ 4)⁻¹ • P'‖ * ‖F'‖ - L'.wt ‖F'‖) - 4 * L.wt ‖F‖ * u))
      ≤ -(4 * a) * (⟪P, gY⟫ - ⟪P', gY⟫) + 4 * (a ^ 2 * N * p ^ 6 * (‖F‖ * ‖(p ^ 4)⁻¹ • P‖) * (g ^ 4 - 1 - 4 * u + t * g ^ 4)) - 2 * a ^ 2 * L.eps * (N * p ^ 6 * g ^ 4 * ‖F - F'‖ ^ 2) := by
  set P1 := (p ^ 4)⁻¹ • P with hP1
  set P2 := ((p * g) ^ 4)⁻¹ • P' with hP2
  have e1 : P = p ^ 4 • P1 := by rw [hP1, smul_smul, mul_inv_cancel₀ (by positivity), one_smul]
  have e2 : P' = (p * g) ^ 4 • P2 := by rw [hP2, smul_smul, mul_inv_cancel₀ (by positivity), one_smul]
  have y := young (F := F) h'
  rw [hE] at y
  have i := fit_inner h
  have w := wt_le h
  have g4 : 0 < g ^ 4 := by positivity
  have k : (‖P1‖ * ‖F‖ - L.wt ‖F‖) - g ^ 4 * (‖P2‖ * ‖F'‖ - L'.wt ‖F'‖) - 4 * L.wt ‖F‖ * u
      ≤ ⟪F, P1⟫ - g ^ 4 * ⟪F, P2⟫ + ‖F‖ * ‖P1‖ * (g ^ 4 - 1 - 4 * u + t * g ^ 4) - g ^ 4 * (L.eps / 2 * ‖F - F'‖ ^ 2) := by
    have a1 := mul_le_mul_of_nonneg_left y g4.le
    have a2 := mul_le_mul_of_nonneg_left ht g4.le
    have a3 := mul_le_mul_of_nonneg_right w hu
    rw [i]; nlinarith
  have s1 : ⟪P, gY⟫ = -(a * N * p ^ 6) * ⟪F, P1⟫ := by rw [e1, hY, real_inner_smul_left, real_inner_smul_right, real_inner_comm P1 F]; ring
  have s2 : ⟪P', gY⟫ = -(a * N * p ^ 6 * g ^ 4) * ⟪F, P2⟫ := by rw [e2, hY, real_inner_smul_left, real_inner_smul_right, real_inner_comm P2 F]; ring
  rw [s1, s2]
  have := mul_le_mul_of_nonneg_left k (show 0 ≤ p ^ 6 * N * (4 * a ^ 2) by positivity)
  linarith

/-- THE PUSH'S WEIGHT, held by the shallow potential. H is the misfit; gH its slope -/
lemma pt_weight {L : Law} {F P gY gu gYH : Vec} {a p N Y s nu y m q k H E t : ℝ} (hp : 0 < p) (ha : 0 < a) (hm : 0 < m) (hN : m ≤ N) (hH : 0 ≤ H) (hk : 0 ≤ k) (h : L.Fits F ((p ^ 4)⁻¹ • P))
    (hY : gY = -(a * N * p ^ 2) • F) (hYH : gYH = Y • ((4 * (E - 1) + 4 * (t * E)) • gu) + H • gY) (y0 : -y ≤ Y) (y1 : Y ≤ 0) (hs : 0 ≤ s) (hn : 0 ≤ nu) (ht : 0 ≤ t * E)
    (hG : (|E - 1| + t * E) ^ 2 ≤ 2 * q ^ 2 * k * H) (hS : 64 * y ^ 2 * q ^ 2 * k ≤ m ^ 2) :
    a ^ 2 * N * p ^ 6 * (‖F‖ * ‖(p ^ 4)⁻¹ • P‖) * H
      ≤ -(2 * a) * (⟪P, gYH⟫ + (s - nu * p ^ 6) * (Y * H)) + 2 * (a * nu * y) * (p ^ 6 * H) + 2 * m * (p ^ 2 * ‖gu‖ ^ 2) + 16 * a ^ 2 * y ^ 2 * q ^ 2 * k * L.D0 ^ 2 / m * (p ^ 6 * H) := by
  set P1 := (p ^ 4)⁻¹ • P with hP1
  have e1 : P = p ^ 4 • P1 := by rw [hP1, smul_smul, mul_inv_cancel₀ (by positivity), one_smul]
  have i := fit_inner h
  have sq := fit_sq h
  set X := ‖P1‖
  set e := ‖F‖
  set U := ‖gu‖ with hU
  set G := |E - 1| + t * E with hGd
  have X0 : 0 ≤ X := norm_nonneg _
  have e0 : 0 ≤ e := norm_nonneg _
  have U0 : 0 ≤ U := norm_nonneg _
  have G0 : 0 ≤ G := add_nonneg (abs_nonneg _) ht
  have yy : 0 ≤ y := by linarith
  have N0 : 0 < N := hm.trans_le hN
  set W := a ^ 2 * N * p ^ 6 * (e * X) * H with hW
  have W0 : 0 ≤ W := by positivity
  -- the slope of the product
  have s1 : ⟪P, gYH⟫ = Y * (4 * (E - 1) + 4 * (t * E)) * p ^ 4 * ⟪P1, gu⟫ - a * N * p ^ 6 * (e * X) * H := by
    rw [hYH, hY, e1]; simp only [inner_add_right, real_inner_smul_left, real_inner_smul_right]
    rw [real_inner_comm F P1, i]; ring
  have b1 : Y * (4 * (E - 1) + 4 * (t * E)) * p ^ 4 * ⟪P1, gu⟫ ≤ 4 * y * G * p ^ 4 * (X * U) := by
    refine (le_abs_self _).trans ?_
    rw [abs_mul, abs_mul, abs_mul, abs_of_pos (show 0 < p ^ 4 by positivity)]
    have c1 : |Y| ≤ y := abs_le.2 ⟨y0, by linarith⟩
    have c2 : |4 * (E - 1) + 4 * (t * E)| ≤ 4 * G := by
      rw [← mul_add, abs_mul, abs_of_pos (show (0 : ℝ) < 4 by norm_num)]
      exact mul_le_mul_of_nonneg_left ((abs_add_le _ _).trans (by rw [abs_of_nonneg ht])) (by norm_num)
    have c3 := abs_real_inner_le_norm P1 gu
    calc |Y| * |4 * (E - 1) + 4 * (t * E)| * p ^ 4 * |⟪P1, gu⟫| ≤ y * (4 * G) * p ^ 4 * (X * U) := by gcongr
      _ = _ := by ring
  -- the mean of the two squares
  have b2 : a * (4 * y * G * p ^ 4 * (X * U)) ≤ m * (p ^ 2 * U ^ 2) + 4 * a ^ 2 * y ^ 2 * G ^ 2 * p ^ 6 * X ^ 2 / m := by
    have z := div_nonneg (sq_nonneg (m * p * U - 2 * a * y * G * p ^ 3 * X)) hm.le
    have : (m * p * U - 2 * a * y * G * p ^ 3 * X) ^ 2 / m = m * (p ^ 2 * U ^ 2) + 4 * a ^ 2 * y ^ 2 * G ^ 2 * p ^ 6 * X ^ 2 / m - a * (4 * y * G * p ^ 4 * (X * U)) := by field_simp; ring
    linarith
  have b3 : 4 * a ^ 2 * y ^ 2 * G ^ 2 * p ^ 6 * X ^ 2 / m ≤ 8 * a ^ 2 * y ^ 2 * q ^ 2 * k * L.D0 ^ 2 / m * (p ^ 6 * H) + W / 2 := by
    have c1 : 4 * a ^ 2 * y ^ 2 * G ^ 2 * p ^ 6 * X ^ 2 ≤ 4 * a ^ 2 * y ^ 2 * (2 * q ^ 2 * k * H) * p ^ 6 * (L.D0 ^ 2 + 4 * (e * X)) := by gcongr
    have c2 : 64 * y ^ 2 * q ^ 2 * k * (a ^ 2 * p ^ 6 * (e * X) * H) ≤ m * N * (a ^ 2 * p ^ 6 * (e * X) * H) :=
      mul_le_mul_of_nonneg_right (hS.trans (by nlinarith)) (by positivity)
    rw [div_le_iff₀ hm]
    have : (8 * a ^ 2 * y ^ 2 * q ^ 2 * k * L.D0 ^ 2 / m * (p ^ 6 * H) + W / 2) * m = 8 * a ^ 2 * y ^ 2 * q ^ 2 * k * L.D0 ^ 2 * (p ^ 6 * H) + W * m / 2 := by field_simp
    rw [this, hW]; linarith
  have b4 : 0 ≤ -a * ((s - nu * p ^ 6) * (Y * H)) + a * nu * y * (p ^ 6 * H) := by
    have c1 : 0 ≤ a * s * (-Y) * H := by have : 0 ≤ -Y := by linarith
                                         positivity
    have c2 : 0 ≤ a * nu * (Y + y) * (p ^ 6 * H) := by have : 0 ≤ Y + y := by linarith
                                                       positivity
    linarith
  have b5 := mul_le_mul_of_nonneg_left b1 ha.le
  have : W = -a * ⟪P, gYH⟫ + a * (Y * (4 * (E - 1) + 4 * (t * E)) * p ^ 4 * ⟪P1, gu⟫) := by rw [s1, hW]; ring
  have two : 16 * a ^ 2 * y ^ 2 * q ^ 2 * k * L.D0 ^ 2 / m * (p ^ 6 * H) = 2 * (8 * a ^ 2 * y ^ 2 * q ^ 2 * k * L.D0 ^ 2 / m * (p ^ 6 * H)) := by ring
  rw [two]; linarith

/-- the misfit's growth against the misfit -/
lemma pt_growth {E psi q t l : ℝ} (hE : 0 < E) (hEq : E ≤ q ^ 2) (h1 : 1 ≤ q ^ 2) (hp : 0 ≤ psi) (h : (E - 1) ^ 2 ≤ 2 * q ^ 2 * psi) (t0 : 0 ≤ t) (tl : t ≤ l) :
    (|E - 1| + t * E) ^ 2 ≤ 2 * q ^ 2 * (1 + 2 * l) * (psi + t * E) := by
  have l0 : 0 ≤ l := t0.trans tl
  have q0 : 0 < q ^ 2 := by linarith
  rcases eq_or_lt_of_le l0 with z | z
  · have : t = 0 := by linarith
    rw [this, ← z]; simp only [zero_mul, add_zero, sq_abs, mul_zero, mul_one]; exact h
  · refine le_of_mul_le_mul_left ?_ z
    have a1 := sq_nonneg (l * |E - 1| - t * E)
    have a2 : (|E - 1|) ^ 2 ≤ 2 * q ^ 2 * psi := by rw [sq_abs]; exact h
    have a3 : (t * E) ^ 2 ≤ l * (t * E * q ^ 2) := by
      calc (t * E) ^ 2 = t * (t * E * E) := by ring
        _ ≤ l * (t * E * q ^ 2) := by gcongr
    have a4 : l * (|E - 1| + t * E) ^ 2 ≤ (1 + l) * (l * |E - 1| ^ 2 + (t * E) ^ 2) := by nlinarith
    have tE : 0 ≤ t * E := by positivity
    calc l * (|E - 1| + t * E) ^ 2 ≤ (1 + l) * (l * |E - 1| ^ 2 + (t * E) ^ 2) := a4
      _ ≤ (1 + l) * (l * (2 * q ^ 2 * psi) + l * (t * E * q ^ 2)) := by gcongr
      _ ≤ l * (2 * q ^ 2 * (1 + 2 * l) * (psi + t * E)) := by
        have b1 : 0 ≤ l * (l * (q ^ 2 * psi)) := by positivity
        have b2 : 0 ≤ l * (q ^ 2 * (t * E)) := by positivity
        have b3 : 0 ≤ l * (l * (q ^ 2 * (t * E))) := by positivity
        nlinarith

end OWH16
