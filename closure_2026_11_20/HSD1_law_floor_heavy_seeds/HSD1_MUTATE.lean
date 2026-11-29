/-
HSD1 mutation twin (2026-11-20): each theorem hsd1_mut_X is a false variant of theorem hsd1_X in HSD1.lean (one factor,
sign, exponent or inequality changed in the statement) with the certificate's proof kept, and each MUST FAIL to
compile (compile_MUTATE.txt: exit 1, an error inside every twin theorem's own line range). Algebra only: not physics,
no number, no label. kappa = 1/2 FITTED; not theory closed.
-/
import Mathlib

open Real

/-! ## A  Virial fragment scale -/

theorem hsd1_mut_A1 : ∫ x in (0:ℝ)..1, 3 * x ^ 4 = 3 / 4 := by
  rw [intervalIntegral.integral_const_mul, integral_pow]
  norm_num

theorem hsd1_mut_A2 : ∫ x in (0:ℝ)..1, 3 * x ^ ((7:ℝ) / 2) = 2 / 9 := by
  rw [intervalIntegral.integral_const_mul, integral_rpow (Or.inl (by norm_num))]
  rw [Real.one_rpow, Real.zero_rpow (by norm_num)]
  norm_num

theorem hsd1_mut_A3 (x : ℝ) (hx : 0 ≤ x) : x ^ 2 * x * Real.sqrt x = x ^ ((5:ℝ) / 2) := by
  rw [Real.sqrt_eq_rpow, show (7:ℝ) / 2 = ((3:ℕ):ℝ) + 1 / 2 by norm_num, Real.rpow_add' hx (by norm_num),
    Real.rpow_natCast]
  ring

theorem hsd1_mut_A4 (M s2 G R ρ : ℝ) (hM : 0 < M) (hs : 0 < s2) (hG : 0 < G) (hR : 0 < R) (hρ : 0 < ρ)
    (hvir : 3 * M * s2 = 3 / 5 * G * M ^ 2 / R) (hvol : R ^ 3 = 3 * M / (4 * π * ρ)) :
    M ^ 2 = (3 * s2 / G) ^ 3 * (3 / (4 * π * ρ)) := by
  have h0 := hvir
  rw [eq_div_iff hR.ne'] at h0
  have h1 : M * (5 * s2 * R) = M * (G * M) := by linear_combination (5 / 3) * h0
  have h2 : 5 * s2 * R = G * M := mul_left_cancel₀ hM.ne' h1
  have h3 : 3 / (4 * π * ρ) = R ^ 3 / M := by
    rw [hvol]; field_simp
  have h4 : R = G * M / (5 * s2) := by
    rw [eq_div_iff (by positivity)]; linarith
  rw [h3, h4]
  field_simp

theorem hsd1_mut_A5 (s2 G a0 M : ℝ) (hG : 0 < G) (ha : 0 < a0) (hM : 0 ≤ M)
    (hvir : 3 * s2 = 2 / 3 * Real.sqrt (a0 * G * M)) : M = 27 * s2 ^ 2 / (4 * G * a0) := by
  have hS : Real.sqrt (a0 * G * M) = 9 * s2 / 2 := by linarith
  have hsq : a0 * G * M = (9 * s2 / 2) ^ 2 := by
    rw [← hS, Real.sq_sqrt (by positivity)]
  rw [eq_div_iff (by positivity)]
  linear_combination 4 * hsq

/-! ## B  The floor mass -/

theorem hsd1_mut_B1 (f σ l G a0 : ℝ) :
    f * 81 * (l * σ) ^ 4 / (4 * G * a0) = l ^ 3 * (f * 81 * σ ^ 4 / (4 * G * a0)) := by
  ring

theorem hsd1_mut_B2 (f k m T1 T2 G a0 : ℝ) :
    f * 81 * (k * T2 / m) ^ 2 / (4 * G * a0) * T1 ^ 2 = f * 81 * (k * T1 / m) ^ 2 / (4 * G * a0) * T2 ^ 3 := by
  ring

theorem hsd1_mut_B3 (f s2 G a0 a0' : ℝ) (hf : 0 ≤ f) (hG : 0 < G) (ha : 0 < a0) (haa : a0 ≤ a0') :
    f * 81 * s2 ^ 2 / (4 * G * a0) ≤ f * 81 * s2 ^ 2 / (4 * G * a0') := by
  apply div_le_div_of_nonneg_left (by positivity) (by positivity)
  nlinarith

/-! ## C  r_M and the a0-crossing density -/

theorem hsd1_mut_C1 (G M a0 r : ℝ) (hG : 0 < G) (hM : 0 < M) (ha : 0 < a0) (_hr : 0 < r)
    (hrM : r ^ 2 = G * M / a0) : G * M / r ^ 2 = 2 * a0 := by
  rw [hrM]; field_simp

theorem hsd1_mut_C2 (G M a0 r R : ℝ) (ha : 0 < a0) (hR : 0 < R) (hRr : R ≤ r) (hrM : r ^ 2 = G * M / a0) :
    G * M / R ^ 2 ≤ a0 := by
  have hGM : G * M = a0 * r ^ 2 := by rw [hrM]; field_simp
  rw [hGM, le_div_iff₀ (by positivity)]
  nlinarith [mul_le_mul hRr hRr hR.le (by linarith : (0:ℝ) ≤ r)]

theorem hsd1_mut_C3 (G M a0 r R : ℝ) (ha : 0 < a0) (hr : 0 < r) (hrR : r ≤ R) (hrM : r ^ 2 = G * M / a0) :
    a0 ≤ G * M / R ^ 2 := by
  have hGM : G * M = a0 * r ^ 2 := by rw [hrM]; field_simp
  rw [hGM, div_le_iff₀ (by nlinarith)]
  nlinarith [mul_le_mul hrR hrR hr.le (by linarith : (0:ℝ) ≤ R)]

theorem hsd1_mut_C4 (s2 G a0 M r : ℝ) (hs : 0 < s2) (hG : 0 < G) (ha : 0 < a0) (hr : 0 < r)
    (hM : M = 81 * s2 ^ 2 / (4 * G * a0)) (hrM : r ^ 2 = G * M / a0) : r = 9 * s2 / (4 * a0) := by
  have h : r ^ 2 = (9 * s2 / (2 * a0)) ^ 2 := by
    rw [hrM, hM]; field_simp; ring
  exact (pow_left_inj₀ hr.le (by positivity) two_ne_zero).mp h

theorem hsd1_mut_C5 (s2 G a0 M r ρ : ℝ) (hs : 0 < s2) (hG : 0 < G) (ha : 0 < a0) (hr : 0 < r)
    (hM : M = 81 * s2 ^ 2 / (4 * G * a0)) (hrM : r ^ 2 = G * M / a0) (hρ : ρ = 3 * M / (4 * π * r ^ 3)) :
    ρ = a0 ^ 2 / (3 * π * G * s2) := by
  have h : r ^ 2 = (9 * s2 / (2 * a0)) ^ 2 := by
    rw [hrM, hM]; field_simp; ring
  have hr' : r = 9 * s2 / (2 * a0) := (pow_left_inj₀ hr.le (by positivity) two_ne_zero).mp h
  rw [hρ, hr', hM]
  field_simp
  ring

theorem hsd1_mut_C6 (G M a0 r ρ : ℝ) (hG : 0 < G) (hM : 0 < M) (ha : 0 < a0) (hr : 0 < r)
    (hrM : r ^ 2 = G * M / a0) (hρ : ρ = 3 * M / (4 * π * r ^ 3)) :
    ρ ^ 2 * (16 * π ^ 2 * G ^ 3 * M) = 9 * a0 ^ 2 := by
  have h6 : r ^ 6 = (G * M / a0) ^ 3 := by rw [← hrM]; ring
  calc ρ ^ 2 * (16 * π ^ 2 * G ^ 3 * M) = 9 * M ^ 3 * G ^ 3 / r ^ 6 := by
        rw [hρ]; field_simp; ring
    _ = 9 * a0 ^ 3 := by rw [h6]; field_simp

theorem hsd1_mut_C7 (G M a0 r R ρ ρc : ℝ) (ha : 0 < a0) (hr : 0 < r) (hR : 0 < R) (hc : 0 < ρc)
    (hcρ : ρc ≤ ρ) (hmass : R ^ 3 * ρ = r ^ 3 * ρc) (hrM : r ^ 2 = G * M / a0) : G * M / R ^ 2 ≤ a0 := by
  have h3 : R ^ 3 ≤ r ^ 3 := by
    have h : R ^ 3 * ρ ≤ r ^ 3 * ρ := by
      rw [hmass]; exact mul_le_mul_of_nonneg_left hcρ (by positivity)
    exact le_of_mul_le_mul_right h (by linarith)
  have hRr : R ≤ r := by
    by_contra h
    have : r ^ 3 < R ^ 3 := pow_lt_pow_left₀ (not_le.mp h) hr.le (by norm_num)
    linarith
  have hGM : G * M = a0 * r ^ 2 := by rw [hrM]; field_simp
  rw [hGM, le_div_iff₀ (by positivity)]
  nlinarith [mul_le_mul hRr hRr hR.le hr.le]

/-! ## D  Newtonian virial Jeans mass -/

theorem hsd1_mut_D1 (J σ G ρ : ℝ) (hG : 0 < G) (hρ : 0 < ρ) (hJ : J ^ 2 = (5 * σ ^ 2 / G) ^ 3 * (3 / (4 * π * ρ))) :
    J ^ 2 = 125 / (4 * π) * (σ ^ 6 / (G ^ 3 * ρ)) := by
  rw [hJ]; field_simp; ring

theorem hsd1_mut_D2 (J J' σ l G ρ : ℝ) (hl : 0 < l) (hJ0 : 0 ≤ J) (hJ'0 : 0 ≤ J')
    (hJ : J ^ 2 = (5 * σ ^ 2 / G) ^ 3 * (3 / (4 * π * ρ)))
    (hJ' : J' ^ 2 = (5 * (l * σ) ^ 2 / G) ^ 3 * (3 / (4 * π * ρ))) : J' = l ^ 2 * J := by
  have h : J' ^ 2 = (l ^ 3 * J) ^ 2 := by rw [hJ', mul_pow (l ^ 3) J 2, hJ]; ring
  exact (pow_left_inj₀ hJ'0 (by positivity) two_ne_zero).mp h

theorem hsd1_mut_D3 (J J' s2 G ρ μ : ℝ) (hρ : 0 < ρ) (hμ : 0 < μ)
    (hJ : J ^ 2 = (5 * s2 / G) ^ 3 * (3 / (4 * π * ρ)))
    (hJ' : J' ^ 2 = (5 * s2 / G) ^ 3 * (3 / (4 * π * (μ * ρ)))) : J' ^ 2 = J ^ 2 * μ := by
  rw [hJ', hJ]; field_simp

theorem hsd1_mut_D4 (J1 J2 s2 G ρ1 ρ2 : ℝ) (hs : 0 < s2) (hG : 0 < G) (h1 : 0 < ρ1) (h12 : ρ1 ≤ ρ2)
    (hJ1 : 0 ≤ J1) (_hJ2 : 0 ≤ J2) (e1 : J1 ^ 2 = (5 * s2 / G) ^ 3 * (3 / (4 * π * ρ1)))
    (e2 : J2 ^ 2 = (5 * s2 / G) ^ 3 * (3 / (4 * π * ρ2))) : J1 ≤ J2 := by
  have hsq : J2 ^ 2 ≤ J1 ^ 2 := by
    rw [e1, e2]
    apply mul_le_mul_of_nonneg_left _ (by positivity)
    apply div_le_div_of_nonneg_left (by norm_num) (by positivity)
    nlinarith [Real.pi_pos]
  nlinarith [hsq]

/-! ## E  Law / Newton at the a0-crossing density -/

theorem hsd1_mut_E1 (s2 G a0 M r ρ J : ℝ) (hs : 0 < s2) (hG : 0 < G) (ha : 0 < a0) (hr : 0 < r)
    (hM : M = 81 * s2 ^ 2 / (4 * G * a0)) (hrM : r ^ 2 = G * M / a0) (hρ : ρ = 3 * M / (4 * π * r ^ 3))
    (hJ : J ^ 2 = (5 * s2 / G) ^ 3 * (3 / (4 * π * ρ))) : 729 * J ^ 2 = 100 * M ^ 2 := by
  have h : r ^ 2 = (9 * s2 / (2 * a0)) ^ 2 := by
    rw [hrM, hM]; field_simp; ring
  have hr' : r = 9 * s2 / (2 * a0) := (pow_left_inj₀ hr.le (by positivity) two_ne_zero).mp h
  rw [hJ, hρ, hr', hM]
  field_simp
  ring

theorem hsd1_mut_E2 (J M : ℝ) (hM : 0 < M) (hJ : 0 ≤ J) (hid : 729 * J ^ 2 = 1000 * M ^ 2) :
    1173 / 1000 * M < J ∧ J < 1172 / 1000 * M := by
  constructor
  · nlinarith [sq_nonneg (J - 1171 / 1000 * M), mul_pos hM hM]
  · nlinarith [sq_nonneg (J - 1172 / 1000 * M), mul_pos hM hM]

theorem hsd1_mut_E3 (s2 G a0 M r ρ J : ℝ) (hs : 0 < s2) (hG : 0 < G) (ha : 0 < a0) (hr : 0 < r) (hJ0 : 0 ≤ J)
    (hM : M = 25 * s2 ^ 2 / (G * a0)) (hrM : r ^ 2 = G * M / a0) (hρ : ρ = 3 * M / (4 * π * r ^ 3))
    (hJ : J ^ 2 = (5 * s2 / G) ^ 3 * (3 / (4 * π * ρ))) : J = 2 * M := by
  have h : r ^ 2 = (5 * s2 / a0) ^ 2 := by
    rw [hrM, hM]; field_simp; ring
  have hr' : r = 5 * s2 / a0 := (pow_left_inj₀ hr.le (by positivity) two_ne_zero).mp h
  have hsq : J ^ 2 = M ^ 2 := by
    rw [hJ, hρ, hr', hM]
    field_simp
    ring
  have hMpos : 0 ≤ M := by rw [hM]; positivity
  exact (pow_left_inj₀ hJ0 hMpos two_ne_zero).mp hsq

theorem hsd1_mut_E4 (s2 G a0 : ℝ) : 25 * s2 ^ 2 / (G * a0) = 25 / (81 / 2) * (81 * s2 ^ 2 / (4 * G * a0)) := by
  ring

theorem hsd1_mut_E5 (J Jc M s2 G ρ ρc : ℝ) (hs : 0 < s2) (hG : 0 < G) (hρ : 0 < ρ) (hρc : ρ ≤ ρc)
    (hJ : 0 ≤ J) (hM : 0 < M) (e : J ^ 2 = (5 * s2 / G) ^ 3 * (3 / (4 * π * ρ)))
    (ec : Jc ^ 2 = (5 * s2 / G) ^ 3 * (3 / (4 * π * ρc))) (hid : 729 * Jc ^ 2 = 1000 * M ^ 2) : J < M := by
  have hsq : Jc ^ 2 ≤ J ^ 2 := by
    rw [e, ec]
    apply mul_le_mul_of_nonneg_left _ (by positivity)
    apply div_le_div_of_nonneg_left (by norm_num) (by positivity)
    nlinarith [Real.pi_pos]
  nlinarith [mul_pos hM hM]

theorem hsd1_mut_E6 : (5 * Real.sqrt 5 * 3 / Real.sqrt 2 / (81 / 4)) ^ 2 = 1000 / 81 := by
  rw [div_pow, div_pow, mul_pow, mul_pow, Real.sq_sqrt (by norm_num), Real.sq_sqrt (by norm_num)]
  norm_num

/-! ## F  The kernel nu(y) = sqrt(1 + 1/y) and the brackets -/

theorem hsd1_mut_F1 (y : ℝ) (hy : 0 < y) : 2 ≤ Real.sqrt (1 + 1 / y) := by
  have h : (0:ℝ) < 1 / y := one_div_pos.mpr hy
  calc (1:ℝ) = Real.sqrt 1 := Real.sqrt_one.symm
    _ ≤ Real.sqrt (1 + 1 / y) := Real.sqrt_le_sqrt (by linarith)

theorem hsd1_mut_F2 (u v : ℝ) (hu : 0 < u) (huv : u ≤ v) : Real.sqrt (1 + 1 / u) ≤ Real.sqrt (1 + 1 / v) := by
  have h : 1 / v ≤ 1 / u := one_div_le_one_div_of_le hu huv
  exact Real.sqrt_le_sqrt (by linarith)

theorem hsd1_mut_F3 (g a0 : ℝ) (hg : 0 < g) (ha : 0 < a0) :
    g * Real.sqrt (1 + 1 / (g / a0)) = Real.sqrt (g ^ 2 + 2 * a0 * g) := by
  have h1 : g ^ 2 + a0 * g = g ^ 2 * (1 + 1 / (g / a0)) := by field_simp
  rw [h1, Real.sqrt_mul (sq_nonneg g), Real.sqrt_sq hg.le]

theorem hsd1_mut_F4 (g a0 : ℝ) (hg : 0 < g) (ha : 0 < a0) : g * Real.sqrt (1 + 1 / (g / a0)) ≤ g + a0 / 4 := by
  have h1 : g ^ 2 + a0 * g = g ^ 2 * (1 + 1 / (g / a0)) := by field_simp
  have h2 : g * Real.sqrt (1 + 1 / (g / a0)) = Real.sqrt (g ^ 2 + a0 * g) := by
    rw [h1, Real.sqrt_mul (sq_nonneg g), Real.sqrt_sq hg.le]
  rw [h2]
  calc Real.sqrt (g ^ 2 + a0 * g) ≤ Real.sqrt ((g + a0 / 2) ^ 2) := Real.sqrt_le_sqrt (by nlinarith [sq_nonneg a0])
    _ = g + a0 / 2 := Real.sqrt_sq (by linarith)

theorem hsd1_mut_F5 (g a0 : ℝ) (hg : 0 < g) (ha : 0 < a0) : Real.sqrt (2 * a0 * g) ≤ g * Real.sqrt (1 + 1 / (g / a0)) := by
  have h1 : g ^ 2 + a0 * g = g ^ 2 * (1 + 1 / (g / a0)) := by field_simp
  have h2 : g * Real.sqrt (1 + 1 / (g / a0)) = Real.sqrt (g ^ 2 + a0 * g) := by
    rw [h1, Real.sqrt_mul (sq_nonneg g), Real.sqrt_sq hg.le]
  rw [h2]
  exact Real.sqrt_le_sqrt (by nlinarith [sq_nonneg g])

theorem hsd1_mut_F6 (g a0 : ℝ) (hg : 0 < g) (ha : 0 < a0) :
    g * Real.sqrt (1 + 1 / (g / a0)) ≤ Real.sqrt (a0 * g) + g / 2 := by
  have h1 : g ^ 2 + a0 * g = g ^ 2 * (1 + 1 / (g / a0)) := by field_simp
  have h2 : g * Real.sqrt (1 + 1 / (g / a0)) = Real.sqrt (g ^ 2 + a0 * g) := by
    rw [h1, Real.sqrt_mul (sq_nonneg g), Real.sqrt_sq hg.le]
  have hs := Real.sq_sqrt (by positivity : (0:ℝ) ≤ a0 * g)
  have hs0 := Real.sqrt_nonneg (a0 * g)
  rw [h2]
  calc Real.sqrt (g ^ 2 + a0 * g) ≤ Real.sqrt ((Real.sqrt (a0 * g) + g) ^ 2) :=
        Real.sqrt_le_sqrt (by nlinarith)
    _ = Real.sqrt (a0 * g) + g := Real.sqrt_sq (by linarith)

theorem hsd1_mut_F7 (gNg gNd a0 : ℝ) (hg : 0 < gNg) (ha : 0 < a0) :
    gNg + 2 * gNd ≤ gNg * Real.sqrt (1 + 1 / (gNg / a0)) + gNd := by
  have h : (0:ℝ) < 1 / (gNg / a0) := one_div_pos.mpr (div_pos hg ha)
  have h1 : 1 ≤ Real.sqrt (1 + 1 / (gNg / a0)) := by
    calc (1:ℝ) = Real.sqrt 1 := Real.sqrt_one.symm
      _ ≤ Real.sqrt (1 + 1 / (gNg / a0)) := Real.sqrt_le_sqrt (by linarith)
  nlinarith

theorem hsd1_mut_F8 (gNg gNd a0 : ℝ) (hg : 0 < gNg) (hd : 0 ≤ gNd) (ha : 0 < a0) :
    2 * (gNg + gNd) ≤ (gNg + gNd) * Real.sqrt (1 + 1 / ((gNg + gNd) / a0)) := by
  have ht : 0 < gNg + gNd := by linarith
  have h : (0:ℝ) < 1 / ((gNg + gNd) / a0) := one_div_pos.mpr (div_pos ht ha)
  have h1 : 1 ≤ Real.sqrt (1 + 1 / ((gNg + gNd) / a0)) := by
    calc (1:ℝ) = Real.sqrt 1 := Real.sqrt_one.symm
      _ ≤ Real.sqrt (1 + 1 / ((gNg + gNd) / a0)) := Real.sqrt_le_sqrt (by linarith)
  nlinarith

theorem hsd1_mut_F9 (gNg gNd a0 : ℝ) (hg : 0 < gNg) (hd : 0 ≤ gNd) (ha : 0 < a0) :
    gNg ≤ gNg * Real.sqrt (1 + 1 / ((gNg + gNd) / a0)) ∧
      gNg * Real.sqrt (1 + 1 / (gNg / a0)) ≤ gNg * Real.sqrt (1 + 1 / ((gNg + gNd) / a0)) := by
  have ht : 0 < gNg + gNd := by linarith
  have h : (0:ℝ) < 1 / ((gNg + gNd) / a0) := one_div_pos.mpr (div_pos ht ha)
  have h1 : 1 ≤ Real.sqrt (1 + 1 / ((gNg + gNd) / a0)) := by
    calc (1:ℝ) = Real.sqrt 1 := Real.sqrt_one.symm
      _ ≤ Real.sqrt (1 + 1 / ((gNg + gNd) / a0)) := Real.sqrt_le_sqrt (by linarith)
  have h2 : 1 / ((gNg + gNd) / a0) ≤ 1 / (gNg / a0) :=
    one_div_le_one_div_of_le (div_pos hg ha) (div_le_div_of_nonneg_right (by linarith) ha.le)
  have h3 : Real.sqrt (1 + 1 / ((gNg + gNd) / a0)) ≤ Real.sqrt (1 + 1 / (gNg / a0)) :=
    Real.sqrt_le_sqrt (by linarith)
  constructor
  · nlinarith
  · exact mul_le_mul_of_nonneg_left h3 hg.le

theorem hsd1_mut_F10 (g1 g2 a0 : ℝ) (h1 : 0 < g1) (h12 : g1 < g2) (ha : 0 < a0) :
    g2 * Real.sqrt (1 + 1 / (g2 / a0)) < g1 * Real.sqrt (1 + 1 / (g1 / a0)) := by
  have h2 : 0 < g2 := by linarith
  have e1 : g1 * Real.sqrt (1 + 1 / (g1 / a0)) = Real.sqrt (g1 ^ 2 + a0 * g1) := by
    have h : g1 ^ 2 + a0 * g1 = g1 ^ 2 * (1 + 1 / (g1 / a0)) := by field_simp
    rw [h, Real.sqrt_mul (sq_nonneg g1), Real.sqrt_sq h1.le]
  have e2 : g2 * Real.sqrt (1 + 1 / (g2 / a0)) = Real.sqrt (g2 ^ 2 + a0 * g2) := by
    have h : g2 ^ 2 + a0 * g2 = g2 ^ 2 * (1 + 1 / (g2 / a0)) := by field_simp
    rw [h, Real.sqrt_mul (sq_nonneg g2), Real.sqrt_sq h2.le]
  rw [e1, e2]
  exact Real.sqrt_lt_sqrt (by positivity) (by nlinarith)

/-! ## G  Root order -/

theorem hsd1_mut_G1 (φN φL : ℝ → ℝ) (hL : StrictMono φL) (hle : ∀ x, φN x ≤ φL x) (c xN xL : ℝ)
    (hN : φN xN = c) (hLc : φL xL = c) : xN ≤ xL := by
  by_contra h
  have h1 := hL (not_le.mp h)
  have h2 := hle xN
  linarith

theorem hsd1_mut_G2 (WN WL TN : ℝ) (hWN : 0 < WN) (hle : WN ≤ WL) (hT : 0 ≤ TN) :
    1 ≤ WL / WN ∧ TN * (WL / WN) ≤ TN := by
  have h : 1 ≤ WL / WN := (one_le_div hWN).mpr hle
  exact ⟨h, by nlinarith⟩

/-! ## H  K3 / K4 decision algebra -/

theorem hsd1_mut_H1 (g a0 : ℝ) (ha : 0 < a0) : 1 ≤ g / a0 ↔ g ≤ a0 := one_le_div ha

theorem hsd1_mut_H2 (g a0 a0' : ℝ) (hg : 0 ≤ g) (ha' : 0 < a0') (haa : a0' ≤ a0) : g / a0' ≤ g / a0 :=
  div_le_div_of_nonneg_left hg ha' haa

theorem hsd1_mut_H3 (gNg gNd a0 : ℝ) (hd : 0 ≤ gNd) (ha : 0 < a0) : (gNg + gNd) / a0 ≤ gNg / a0 :=
  div_le_div_of_nonneg_right (by linarith) ha.le

theorem hsd1_mut_H4 {ι : Type*} (s : Finset ι) (ya yb : ι → ℝ) (h : ∀ i, ya i ≤ yb i)
    (hbite : 6 ≤ (s.filter (fun i => 1 ≤ ya i)).card) : 7 ≤ (s.filter (fun i => 1 ≤ yb i)).card := by
  refine le_trans hbite (Finset.card_le_card ?_)
  intro i hi
  simp only [Finset.mem_filter] at hi ⊢
  exact ⟨hi.1, le_trans hi.2 (h i)⟩

theorem hsd1_mut_H5 (r : ℝ) (hr : 0 < r) : |Real.logb 10 r| ≤ Real.logb 10 3 ↔ 1 / 2 ≤ r ∧ r ≤ 3 := by
  have hn : -Real.logb 10 3 = Real.logb 10 (1 / 3) := by
    rw [one_div, Real.logb_inv]
  rw [abs_le, hn, Real.logb_le_logb (by norm_num) (by norm_num) hr,
    Real.logb_le_logb (by norm_num) hr (by norm_num)]

/-! ## I  Collapse time and inflow -/

theorem hsd1_mut_I1 (t G g R ρe : ℝ) (hG : 0 < G) (hg : 0 < g) (hR : 0 < R)
    (he : ρe = 3 * g / (4 * π * G * R)) (ht : t ^ 2 = 3 * π / (32 * G * ρe)) : t ^ 2 = π ^ 2 * R / (4 * g) := by
  rw [ht, he]; field_simp; ring

theorem hsd1_mut_I2 (g G M R : ℝ) (hG : 0 < G) (hR : 0 < R) (hg : g = G * M / R ^ 2) :
    3 * g / (4 * π * G * R) = 3 * M / (4 * π * R ^ 2) := by
  rw [hg]; field_simp

theorem hsd1_mut_I3 (t1 t2 g1 g2 R M : ℝ) (ht1 : 0 < t1) (ht2 : 0 < t2) (hg1 : 0 < g1) (hg : g1 ≤ g2) (hR : 0 < R)
    (hM : 0 ≤ M) (e1 : t1 ^ 2 = π ^ 2 * R / (8 * g1)) (e2 : t2 ^ 2 = π ^ 2 * R / (8 * g2)) :
    t2 ≤ t1 ∧ M / t2 ≤ M / t1 := by
  have hsq : t2 ^ 2 ≤ t1 ^ 2 := by
    rw [e1, e2]
    apply div_le_div_of_nonneg_left (by positivity) (by positivity)
    linarith
  have h : t2 ≤ t1 := by nlinarith
  exact ⟨h, div_le_div_of_nonneg_left hM ht2 h⟩

/-! ## J  AMENDMENT A1-2 free fall -/

theorem hsd1_mut_J1 (b : ℝ) :
    HasDerivAt (fun x => x + Real.sin x * Real.cos x) (2 * Real.sin b ^ 2) b := by
  have h := (hasDerivAt_id' b).add ((Real.hasDerivAt_sin b).mul (Real.hasDerivAt_cos b))
  exact h.congr_deriv (by linear_combination (-1) * Real.sin_sq_add_cos_sq b)

theorem hsd1_mut_J2 (n R b : ℝ) (hb : Real.cos b ≠ 0) :
    n / Real.cos b ^ 6 * (R * Real.cos b ^ 2) ^ 3 = n * R ^ 2 := by
  field_simp

theorem hsd1_mut_J3 (tc : ℝ) :
    tc * (π / 2 + Real.sin (π / 2) * Real.cos (π / 2)) / (π / 2) = 2 * tc ∧
      tc * (0 + Real.sin 0 * Real.cos 0) / (π / 2) = 0 := by
  constructor
  · rw [Real.sin_pi_div_two, Real.cos_pi_div_two]
    field_simp
    ring
  · simp

/-! ## K  Eddington growth -/

theorem hsd1_mut_K1 (M0 D tS t : ℝ) :
    HasDerivAt (fun s => M0 * Real.exp (D * s / tS)) (2 * D / tS * (M0 * Real.exp (D * t / tS))) t := by
  have h1 : HasDerivAt (fun s => D * s / tS) (D / tS) t := by
    simpa using ((hasDerivAt_id' t).const_mul D).div_const tS
  have h2 := h1.exp.const_mul M0
  exact h2.congr_deriv (by ring)

theorem hsd1_mut_K2 (M0 D dt tS : ℝ) (hM0 : 0 < M0) :
    Real.logb 10 (M0 * Real.exp (D * dt / tS)) = Real.logb 10 M0 + D * dt / tS := by
  rw [Real.logb_mul hM0.ne' (Real.exp_pos _).ne']
  unfold Real.logb
  rw [Real.log_exp]

theorem hsd1_mut_K3 (Mt M0 D dt tS : ℝ) :
    Mt ≤ M0 * Real.exp (D * dt / tS) ↔ Mt * Real.exp (D * dt / tS) ≤ M0 := by
  rw [Real.exp_neg, ← div_eq_mul_inv, div_le_iff₀ (Real.exp_pos _)]

theorem hsd1_mut_K4 (M0 L D tS : ℝ) (hD : 0 < D) (htS : 0 < tS) :
    Real.logb 10 M0 + D * ((L - Real.logb 10 M0) * Real.log 10 * tS / D) / tS / Real.log 10 = 2 * L := by
  have hl : 0 < Real.log 10 := Real.log_pos (by norm_num)
  field_simp
  ring

theorem hsd1_mut_K5 (M0 M0' L D tS : ℝ) (hM0 : 0 < M0) (hle : M0 ≤ M0') (hD : 0 < D) (htS : 0 < tS) :
    (L - Real.logb 10 M0) * Real.log 10 * tS / D ≤ (L - Real.logb 10 M0') * Real.log 10 * tS / D := by
  have hl : 0 < Real.log 10 := Real.log_pos (by norm_num)
  have h1 := Real.logb_le_logb_of_le (by norm_num : (1:ℝ) < 10) hM0 hle
  apply div_le_div_of_nonneg_right _ hD.le
  nlinarith [mul_pos hl htS]

theorem hsd1_mut_K6 (a D dt tS l : ℝ) :
    (a + D / 2 * dt / tS / l) - a = ((a + D * dt / tS / l) - a) / 3 := by
  ring

/-! ## L  K1 overproduction and the window -/

theorem hsd1_mut_L1 (ρBH n Ms : ℝ) (hn : 0 < n) (hMs : 0 < Ms) : ρBH / (n * Ms) < 1 ↔ n * Ms < ρBH :=
  div_lt_one (mul_pos hn hMs)

theorem hsd1_mut_L2 (f ρBH n Ms : ℝ) (hn : 0 < n) (hMs : 0 < Ms) : f ≤ ρBH / (n * Ms) ↔ f * (n * Ms) ≤ 2 * ρBH :=
  le_div_iff₀ (mul_pos hn hMs)

theorem hsd1_mut_L3 (f nL nlate : ℝ) (hn : 0 < nlate) : nL / nlate ≤ f ↔ nL ≤ 2 * f * nlate :=
  div_le_iff₀ hn

theorem hsd1_mut_L4 (fmin fmax : ℝ) : (∃ f : ℝ, fmin ≤ f ∧ f ≤ fmax) ↔ fmin < fmax :=
  ⟨fun ⟨_, h1, h2⟩ => h1.trans h2, fun h => ⟨fmin, le_rfl, h⟩⟩

theorem hsd1_mut_L5 (x lo hi : ℝ) (h : lo ≤ hi) : hi ≤ min (max x lo) hi ∧ min (max x lo) hi ≤ hi :=
  ⟨le_min (le_max_right _ _) h, min_le_right _ _⟩

theorem hsd1_mut_L6 (x : ℝ) : (2000000:ℝ) < min (max x 10000) 1000000 :=
  lt_min (lt_of_lt_of_le (by norm_num) (le_max_right _ _)) (by norm_num)

theorem hsd1_mut_L7 (x y lo hi : ℝ) (h : x ≤ y) : min (max y lo) hi ≤ min (max x lo) hi :=
  min_le_min (max_le_max h le_rfl) le_rfl

/-! ## M  NFW dust field -/

theorem hsd1_mut_M1 (G Md m mc r rs ρs x : ℝ) (hmc : 0 < mc) (hr : 0 < r) (hrs : 0 < rs)
    (hρs : ρs = Md / (4 * π * rs ^ 3 * mc)) (hx : x = r / rs) :
    G * (Md * m / mc) / r ^ 2 = 4 * π * G * ρs * rs * (m / x ^ 3) := by
  rw [hρs, hx]; field_simp

theorem hsd1_mut_M2 (G ρs rs x : ℝ) :
    4 * π * G * ρs * rs * (1 / 2 - 2 * x / 3) = (2 * π * G * ρs * rs) * (1 - 2 * x / 3) := by
  ring
