/-
HSD1 algebra certificate (2026-11-20), lane closure_2026_11_20/HSD1_law_floor_heavy_seeds.
It certifies ALGEBRA only: the closed forms, identities, inequalities and monotonicity statements over the reals
that the lane's numbers rest on. It certifies no physics (not the law, the brackets, the chemistry, the halo model or
any literature limit), no number (no value the lane's runs produced or any input's source) and no label (no kill-test
verdict, no ALLOWED ONLY IF window, no vs-LCDM word). kappa = 1/2 FITTED; not theory closed.
Notation: s2 = sigma^2 (gas dispersion squared), G Newton's constant, a0 the law's acceleration scale, f CFG878's
fraction, rho a density, M a mass, r or R a radius; positivity is stated as an explicit hypothesis wherever used.

A  Virial fragment scale
  A1  Newtonian virial integral of a uniform sphere: int_0^1 3 x^4 dx = 3/5
  A2  deep-law virial integral: int_0^1 3 x^(7/2) dx = 2/3
  A3  the deep integrand: x^2 * x * sqrt x = x^(7/2) for x >= 0
  A4  Newton: 3 M s2 = (3/5) G M^2 / R with R^3 = 3 M / (4 pi rho) gives M^2 = (5 s2 / G)^3 (3 / (4 pi rho))
  A5  deep law: 3 s2 = (2/3) sqrt(a0 G M) gives M = 81 s2^2 / (4 G a0) (the density-free floor)
B  The floor M = f 81 sigma^4 / (4 G a0)
  B1  sigma^4 scaling: sigma -> l sigma multiplies it by l^4
  B2  with s2 = k T / m: M(T2) T1^2 = M(T1) T2^2 (the 8000 K / 1e4 K ratio is (T2/T1)^2)
  B3  antitone in a0 (f >= 0): a0 <= a0' gives M(a0') <= M(a0)
C  r_M = sqrt(G M / a0) and the a0-crossing density
  C1  r^2 = G M / a0 (r > 0) gives G M / r^2 = a0
  C2  inside r_M (R <= r) the own field G M / R^2 is >= a0
  C3  outside r_M (r <= R) the own field is <= a0
  C4  at the floor mass, r_M = 9 s2 / (2 a0)
  C5  at the floor mass, rho_cross = 3 M / (4 pi r_M^3) = a0^2 / (6 pi G s2)
  C6  general mass: rho_cross^2 (16 pi^2 G^3 M) = 9 a0^3 (rho_cross falls as M^(-1/2))
  C7  a sphere of the same mass denser than rho_cross has own field >= a0 (Newtonian side)
D  Newtonian virial Jeans mass M_J^2 = (5 s2 / G)^3 (3 / (4 pi rho))
  D1  M_J^2 = (375 / (4 pi)) sigma^6 / (G^3 rho), i.e. M_J proportional to sigma^3 / sqrt(G^3 rho)
  D2  sigma -> l sigma gives M_J -> l^3 M_J
  D3  rho -> mu rho gives M_J'^2 mu = M_J^2
  D4  antitone in rho: rho1 <= rho2 gives M_J(rho2) <= M_J(rho1)
E  Law / Newton at the a0-crossing density (the lane's identity line)
  E1  M_J(rho_cross(M_L))^2 * 729 = 1000 * M_L^2, i.e. M_J / M_L = (10/9)^(3/2)
  E2  729 J^2 = 1000 M^2 (J >= 0, M > 0) gives 1.171 M < J < 1.172 M
  E3  the self-consistent mass M = 25 s2^2 / (G a0) has M_J(rho_cross(M)) = M
  E4  25 s2^2 / (G a0) = (25 / 20.25) * 81 s2^2 / (4 G a0) (the pre-seal hand number)
  E5  below rho_cross(M_L), Newton's virial Jeans mass exceeds the floor M_L
  E6  the KA script's analytic form: (5 sqrt5 * 3 / sqrt2 / 20.25)^2 = 1000 / 729
F  The kernel nu(y) = sqrt(1 + 1/y) and the gravity brackets
  F1  nu(y) >= 1 for y > 0
  F2  nu is antitone: 0 < u <= v gives nu(v) <= nu(u)
  F3  closed form: g nu(g / a0) = sqrt(g^2 + a0 g)
  F4  Newtonian limit: g nu(g / a0) <= g + a0 / 2 (MUTATE-1's a0 -> 1e-30 recovers N)
  F5  deep limit, lower: sqrt(a0 g) <= g nu(g / a0)
  F6  deep limit, upper: g nu(g / a0) <= sqrt(a0 g) + g
  F7  bracket a's field on the gas is >= bracket N's
  F8  bracket b's field on the gas is >= bracket N's
  F9  bracket b's self-gravity lies between N's and a's (the dust's field lowers nu)
  F10 the law's field is strictly increasing in the Newtonian field
G  Root order (the law can only lower the unit and the atomic threshold)
  G1  phi_N <= phi_L pointwise, phi_L strictly increasing, phi_N(xN) = phi_L(xL) = c give xL <= xN
  G2  W_N <= W_L gives chi = W_L / W_N >= 1 and T_vir,br = T_vir,N chi >= T_vir,N
H  K3 / K4 decision algebra
  H1  y = g / a0 >= 1 iff g >= a0
  H2  a smaller a0 raises y (the MUTATE-1 direction)
  H3  y_a = g_gas / a0 <= y_b = (g_gas + g_dust) / a0
  H4  K3's count is monotone: pointwise larger y keeps "6 or more of the halos have y >= 1"
  H5  K4's tolerance: |log10 r| <= log10 3 iff 1/3 <= r <= 3
I  Collapse time and inflow
  I1  t^2 = 3 pi / (32 G rho_eff), rho_eff = 3 g / (4 pi G R) give t^2 = pi^2 R / (8 g)
  I2  the Newtonian edge field g = G M / R^2 gives rho_eff = 3 M / (4 pi R^3)
  I3  a stronger edge field gives a shorter collapse and a larger inflow M / t
J  AMENDMENT A1-2 free-fall parametrisation
  J1  d/dbeta (beta + sin beta cos beta) = 2 cos^2 beta
  J2  n = n_on / cos^6 beta, R = R_on cos^2 beta conserve n R^3
  J3  t(pi/2) = t_coll and t(0) = 0
K  Eddington growth M(t) = M0 exp(D dt / t_S)
  K1  it solves dM/dt = (D / t_S) M
  K2  log10 M = log10 M0 + D dt / t_S / ln 10 (QSG2's log_M_reached)
  K3  the seed needed: Mt <= M0 exp(D dt / t_S) iff Mt exp(-D dt / t_S) <= M0
  K4  z_latest's dt = (L - log10 M0) ln 10 t_S / D reaches exactly log10 M = L
  K5  a smaller seed needs a longer dt (must start earlier)
  K6  duty D/2 adds half the log-growth of duty D
L  K1 overproduction and the seed-fraction window
  L1  f_max = rho_BH / (n M_seed) < 1 iff the all-halo seed density n M_seed exceeds rho_BH
  L2  f <= f_max iff f n M_seed <= rho_BH
  L3  f >= f_min = n_LRD / n_late iff f n_late >= n_LRD
  L4  the window [f_min, f_max] is non-empty iff f_min <= f_max
  L5  clip(x, lo, hi) = min(max(x, lo), hi) lies in [lo, hi]
  L6  every clipped seed min(max(x, 1e4), 1e6) exceeds 1500 (K1b's M33 line)
  L7  the clip is monotone
M  NFW dust field
  M1  rho_s = M_d / (4 pi r_s^3 m_c) gives G M_d m / (m_c r^2) = 4 pi G rho_s r_s (m / x^2), x = r / r_s
  M2  the small-x series: 4 pi G rho_s r_s (1/2 - 2x/3) = (2 pi G rho_s r_s)(1 - 4x/3)
-/
import Mathlib

open Real

/-! ## A  Virial fragment scale -/

theorem hsd1_A1 : ∫ x in (0:ℝ)..1, 3 * x ^ 4 = 3 / 5 := by
  rw [intervalIntegral.integral_const_mul, integral_pow]
  norm_num

theorem hsd1_A2 : ∫ x in (0:ℝ)..1, 3 * x ^ ((7:ℝ) / 2) = 2 / 3 := by
  rw [intervalIntegral.integral_const_mul, integral_rpow (Or.inl (by norm_num))]
  rw [Real.one_rpow, Real.zero_rpow (by norm_num)]
  norm_num

theorem hsd1_A3 (x : ℝ) (hx : 0 ≤ x) : x ^ 2 * x * Real.sqrt x = x ^ ((7:ℝ) / 2) := by
  rw [Real.sqrt_eq_rpow, show (7:ℝ) / 2 = ((3:ℕ):ℝ) + 1 / 2 by norm_num, Real.rpow_add' hx (by norm_num),
    Real.rpow_natCast]
  ring

theorem hsd1_A4 (M s2 G R ρ : ℝ) (hM : 0 < M) (hs : 0 < s2) (hG : 0 < G) (hR : 0 < R) (hρ : 0 < ρ)
    (hvir : 3 * M * s2 = 3 / 5 * G * M ^ 2 / R) (hvol : R ^ 3 = 3 * M / (4 * π * ρ)) :
    M ^ 2 = (5 * s2 / G) ^ 3 * (3 / (4 * π * ρ)) := by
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

theorem hsd1_A5 (s2 G a0 M : ℝ) (hG : 0 < G) (ha : 0 < a0) (hM : 0 ≤ M)
    (hvir : 3 * s2 = 2 / 3 * Real.sqrt (a0 * G * M)) : M = 81 * s2 ^ 2 / (4 * G * a0) := by
  have hS : Real.sqrt (a0 * G * M) = 9 * s2 / 2 := by linarith
  have hsq : a0 * G * M = (9 * s2 / 2) ^ 2 := by
    rw [← hS, Real.sq_sqrt (by positivity)]
  rw [eq_div_iff (by positivity)]
  linear_combination 4 * hsq

/-! ## B  The floor mass -/

theorem hsd1_B1 (f σ l G a0 : ℝ) :
    f * 81 * (l * σ) ^ 4 / (4 * G * a0) = l ^ 4 * (f * 81 * σ ^ 4 / (4 * G * a0)) := by
  ring

theorem hsd1_B2 (f k m T1 T2 G a0 : ℝ) :
    f * 81 * (k * T2 / m) ^ 2 / (4 * G * a0) * T1 ^ 2 = f * 81 * (k * T1 / m) ^ 2 / (4 * G * a0) * T2 ^ 2 := by
  ring

theorem hsd1_B3 (f s2 G a0 a0' : ℝ) (hf : 0 ≤ f) (hG : 0 < G) (ha : 0 < a0) (haa : a0 ≤ a0') :
    f * 81 * s2 ^ 2 / (4 * G * a0') ≤ f * 81 * s2 ^ 2 / (4 * G * a0) := by
  apply div_le_div_of_nonneg_left (by positivity) (by positivity)
  nlinarith

/-! ## C  r_M and the a0-crossing density -/

theorem hsd1_C1 (G M a0 r : ℝ) (hG : 0 < G) (hM : 0 < M) (ha : 0 < a0) (_hr : 0 < r)
    (hrM : r ^ 2 = G * M / a0) : G * M / r ^ 2 = a0 := by
  rw [hrM]; field_simp

theorem hsd1_C2 (G M a0 r R : ℝ) (ha : 0 < a0) (hR : 0 < R) (hRr : R ≤ r) (hrM : r ^ 2 = G * M / a0) :
    a0 ≤ G * M / R ^ 2 := by
  have hGM : G * M = a0 * r ^ 2 := by rw [hrM]; field_simp
  rw [hGM, le_div_iff₀ (by positivity)]
  nlinarith [mul_le_mul hRr hRr hR.le (by linarith : (0:ℝ) ≤ r)]

theorem hsd1_C3 (G M a0 r R : ℝ) (ha : 0 < a0) (hr : 0 < r) (hrR : r ≤ R) (hrM : r ^ 2 = G * M / a0) :
    G * M / R ^ 2 ≤ a0 := by
  have hGM : G * M = a0 * r ^ 2 := by rw [hrM]; field_simp
  rw [hGM, div_le_iff₀ (by nlinarith)]
  nlinarith [mul_le_mul hrR hrR hr.le (by linarith : (0:ℝ) ≤ R)]

theorem hsd1_C4 (s2 G a0 M r : ℝ) (hs : 0 < s2) (hG : 0 < G) (ha : 0 < a0) (hr : 0 < r)
    (hM : M = 81 * s2 ^ 2 / (4 * G * a0)) (hrM : r ^ 2 = G * M / a0) : r = 9 * s2 / (2 * a0) := by
  have h : r ^ 2 = (9 * s2 / (2 * a0)) ^ 2 := by
    rw [hrM, hM]; field_simp; ring
  exact (pow_left_inj₀ hr.le (by positivity) two_ne_zero).mp h

theorem hsd1_C5 (s2 G a0 M r ρ : ℝ) (hs : 0 < s2) (hG : 0 < G) (ha : 0 < a0) (hr : 0 < r)
    (hM : M = 81 * s2 ^ 2 / (4 * G * a0)) (hrM : r ^ 2 = G * M / a0) (hρ : ρ = 3 * M / (4 * π * r ^ 3)) :
    ρ = a0 ^ 2 / (6 * π * G * s2) := by
  have h : r ^ 2 = (9 * s2 / (2 * a0)) ^ 2 := by
    rw [hrM, hM]; field_simp; ring
  have hr' : r = 9 * s2 / (2 * a0) := (pow_left_inj₀ hr.le (by positivity) two_ne_zero).mp h
  rw [hρ, hr', hM]
  field_simp
  ring

theorem hsd1_C6 (G M a0 r ρ : ℝ) (hG : 0 < G) (hM : 0 < M) (ha : 0 < a0) (hr : 0 < r)
    (hrM : r ^ 2 = G * M / a0) (hρ : ρ = 3 * M / (4 * π * r ^ 3)) :
    ρ ^ 2 * (16 * π ^ 2 * G ^ 3 * M) = 9 * a0 ^ 3 := by
  have h6 : r ^ 6 = (G * M / a0) ^ 3 := by rw [← hrM]; ring
  calc ρ ^ 2 * (16 * π ^ 2 * G ^ 3 * M) = 9 * M ^ 3 * G ^ 3 / r ^ 6 := by
        rw [hρ]; field_simp; ring
    _ = 9 * a0 ^ 3 := by rw [h6]; field_simp

theorem hsd1_C7 (G M a0 r R ρ ρc : ℝ) (ha : 0 < a0) (hr : 0 < r) (hR : 0 < R) (hc : 0 < ρc)
    (hcρ : ρc ≤ ρ) (hmass : R ^ 3 * ρ = r ^ 3 * ρc) (hrM : r ^ 2 = G * M / a0) : a0 ≤ G * M / R ^ 2 := by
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

theorem hsd1_D1 (J σ G ρ : ℝ) (hG : 0 < G) (hρ : 0 < ρ) (hJ : J ^ 2 = (5 * σ ^ 2 / G) ^ 3 * (3 / (4 * π * ρ))) :
    J ^ 2 = 375 / (4 * π) * (σ ^ 6 / (G ^ 3 * ρ)) := by
  rw [hJ]; field_simp; ring

theorem hsd1_D2 (J J' σ l G ρ : ℝ) (hl : 0 < l) (hJ0 : 0 ≤ J) (hJ'0 : 0 ≤ J')
    (hJ : J ^ 2 = (5 * σ ^ 2 / G) ^ 3 * (3 / (4 * π * ρ)))
    (hJ' : J' ^ 2 = (5 * (l * σ) ^ 2 / G) ^ 3 * (3 / (4 * π * ρ))) : J' = l ^ 3 * J := by
  have h : J' ^ 2 = (l ^ 3 * J) ^ 2 := by rw [hJ', mul_pow (l ^ 3) J 2, hJ]; ring
  exact (pow_left_inj₀ hJ'0 (by positivity) two_ne_zero).mp h

theorem hsd1_D3 (J J' s2 G ρ μ : ℝ) (hρ : 0 < ρ) (hμ : 0 < μ)
    (hJ : J ^ 2 = (5 * s2 / G) ^ 3 * (3 / (4 * π * ρ)))
    (hJ' : J' ^ 2 = (5 * s2 / G) ^ 3 * (3 / (4 * π * (μ * ρ)))) : J' ^ 2 * μ = J ^ 2 := by
  rw [hJ', hJ]; field_simp

theorem hsd1_D4 (J1 J2 s2 G ρ1 ρ2 : ℝ) (hs : 0 < s2) (hG : 0 < G) (h1 : 0 < ρ1) (h12 : ρ1 ≤ ρ2)
    (hJ1 : 0 ≤ J1) (_hJ2 : 0 ≤ J2) (e1 : J1 ^ 2 = (5 * s2 / G) ^ 3 * (3 / (4 * π * ρ1)))
    (e2 : J2 ^ 2 = (5 * s2 / G) ^ 3 * (3 / (4 * π * ρ2))) : J2 ≤ J1 := by
  have hsq : J2 ^ 2 ≤ J1 ^ 2 := by
    rw [e1, e2]
    apply mul_le_mul_of_nonneg_left _ (by positivity)
    apply div_le_div_of_nonneg_left (by norm_num) (by positivity)
    nlinarith [Real.pi_pos]
  nlinarith [hsq]

/-! ## E  Law / Newton at the a0-crossing density -/

theorem hsd1_E1 (s2 G a0 M r ρ J : ℝ) (hs : 0 < s2) (hG : 0 < G) (ha : 0 < a0) (hr : 0 < r)
    (hM : M = 81 * s2 ^ 2 / (4 * G * a0)) (hrM : r ^ 2 = G * M / a0) (hρ : ρ = 3 * M / (4 * π * r ^ 3))
    (hJ : J ^ 2 = (5 * s2 / G) ^ 3 * (3 / (4 * π * ρ))) : 729 * J ^ 2 = 1000 * M ^ 2 := by
  have h : r ^ 2 = (9 * s2 / (2 * a0)) ^ 2 := by
    rw [hrM, hM]; field_simp; ring
  have hr' : r = 9 * s2 / (2 * a0) := (pow_left_inj₀ hr.le (by positivity) two_ne_zero).mp h
  rw [hJ, hρ, hr', hM]
  field_simp
  ring

theorem hsd1_E2 (J M : ℝ) (hM : 0 < M) (hJ : 0 ≤ J) (hid : 729 * J ^ 2 = 1000 * M ^ 2) :
    1171 / 1000 * M < J ∧ J < 1172 / 1000 * M := by
  constructor
  · nlinarith [sq_nonneg (J - 1171 / 1000 * M), mul_pos hM hM]
  · nlinarith [sq_nonneg (J - 1172 / 1000 * M), mul_pos hM hM]

theorem hsd1_E3 (s2 G a0 M r ρ J : ℝ) (hs : 0 < s2) (hG : 0 < G) (ha : 0 < a0) (hr : 0 < r) (hJ0 : 0 ≤ J)
    (hM : M = 25 * s2 ^ 2 / (G * a0)) (hrM : r ^ 2 = G * M / a0) (hρ : ρ = 3 * M / (4 * π * r ^ 3))
    (hJ : J ^ 2 = (5 * s2 / G) ^ 3 * (3 / (4 * π * ρ))) : J = M := by
  have h : r ^ 2 = (5 * s2 / a0) ^ 2 := by
    rw [hrM, hM]; field_simp; ring
  have hr' : r = 5 * s2 / a0 := (pow_left_inj₀ hr.le (by positivity) two_ne_zero).mp h
  have hsq : J ^ 2 = M ^ 2 := by
    rw [hJ, hρ, hr', hM]
    field_simp
    ring
  have hMpos : 0 ≤ M := by rw [hM]; positivity
  exact (pow_left_inj₀ hJ0 hMpos two_ne_zero).mp hsq

theorem hsd1_E4 (s2 G a0 : ℝ) : 25 * s2 ^ 2 / (G * a0) = 25 / (81 / 4) * (81 * s2 ^ 2 / (4 * G * a0)) := by
  ring

theorem hsd1_E5 (J Jc M s2 G ρ ρc : ℝ) (hs : 0 < s2) (hG : 0 < G) (hρ : 0 < ρ) (hρc : ρ ≤ ρc)
    (hJ : 0 ≤ J) (hM : 0 < M) (e : J ^ 2 = (5 * s2 / G) ^ 3 * (3 / (4 * π * ρ)))
    (ec : Jc ^ 2 = (5 * s2 / G) ^ 3 * (3 / (4 * π * ρc))) (hid : 729 * Jc ^ 2 = 1000 * M ^ 2) : M < J := by
  have hsq : Jc ^ 2 ≤ J ^ 2 := by
    rw [e, ec]
    apply mul_le_mul_of_nonneg_left _ (by positivity)
    apply div_le_div_of_nonneg_left (by norm_num) (by positivity)
    nlinarith [Real.pi_pos]
  nlinarith [mul_pos hM hM]

theorem hsd1_E6 : (5 * Real.sqrt 5 * 3 / Real.sqrt 2 / (81 / 4)) ^ 2 = 1000 / 729 := by
  rw [div_pow, div_pow, mul_pow, mul_pow, Real.sq_sqrt (by norm_num), Real.sq_sqrt (by norm_num)]
  norm_num

/-! ## F  The kernel nu(y) = sqrt(1 + 1/y) and the brackets -/

theorem hsd1_F1 (y : ℝ) (hy : 0 < y) : 1 ≤ Real.sqrt (1 + 1 / y) := by
  have h : (0:ℝ) < 1 / y := one_div_pos.mpr hy
  calc (1:ℝ) = Real.sqrt 1 := Real.sqrt_one.symm
    _ ≤ Real.sqrt (1 + 1 / y) := Real.sqrt_le_sqrt (by linarith)

theorem hsd1_F2 (u v : ℝ) (hu : 0 < u) (huv : u ≤ v) : Real.sqrt (1 + 1 / v) ≤ Real.sqrt (1 + 1 / u) := by
  have h : 1 / v ≤ 1 / u := one_div_le_one_div_of_le hu huv
  exact Real.sqrt_le_sqrt (by linarith)

theorem hsd1_F3 (g a0 : ℝ) (hg : 0 < g) (ha : 0 < a0) :
    g * Real.sqrt (1 + 1 / (g / a0)) = Real.sqrt (g ^ 2 + a0 * g) := by
  have h1 : g ^ 2 + a0 * g = g ^ 2 * (1 + 1 / (g / a0)) := by field_simp
  rw [h1, Real.sqrt_mul (sq_nonneg g), Real.sqrt_sq hg.le]

theorem hsd1_F4 (g a0 : ℝ) (hg : 0 < g) (ha : 0 < a0) : g * Real.sqrt (1 + 1 / (g / a0)) ≤ g + a0 / 2 := by
  have h1 : g ^ 2 + a0 * g = g ^ 2 * (1 + 1 / (g / a0)) := by field_simp
  have h2 : g * Real.sqrt (1 + 1 / (g / a0)) = Real.sqrt (g ^ 2 + a0 * g) := by
    rw [h1, Real.sqrt_mul (sq_nonneg g), Real.sqrt_sq hg.le]
  rw [h2]
  calc Real.sqrt (g ^ 2 + a0 * g) ≤ Real.sqrt ((g + a0 / 2) ^ 2) := Real.sqrt_le_sqrt (by nlinarith [sq_nonneg a0])
    _ = g + a0 / 2 := Real.sqrt_sq (by linarith)

theorem hsd1_F5 (g a0 : ℝ) (hg : 0 < g) (ha : 0 < a0) : Real.sqrt (a0 * g) ≤ g * Real.sqrt (1 + 1 / (g / a0)) := by
  have h1 : g ^ 2 + a0 * g = g ^ 2 * (1 + 1 / (g / a0)) := by field_simp
  have h2 : g * Real.sqrt (1 + 1 / (g / a0)) = Real.sqrt (g ^ 2 + a0 * g) := by
    rw [h1, Real.sqrt_mul (sq_nonneg g), Real.sqrt_sq hg.le]
  rw [h2]
  exact Real.sqrt_le_sqrt (by nlinarith [sq_nonneg g])

theorem hsd1_F6 (g a0 : ℝ) (hg : 0 < g) (ha : 0 < a0) :
    g * Real.sqrt (1 + 1 / (g / a0)) ≤ Real.sqrt (a0 * g) + g := by
  have h1 : g ^ 2 + a0 * g = g ^ 2 * (1 + 1 / (g / a0)) := by field_simp
  have h2 : g * Real.sqrt (1 + 1 / (g / a0)) = Real.sqrt (g ^ 2 + a0 * g) := by
    rw [h1, Real.sqrt_mul (sq_nonneg g), Real.sqrt_sq hg.le]
  have hs := Real.sq_sqrt (by positivity : (0:ℝ) ≤ a0 * g)
  have hs0 := Real.sqrt_nonneg (a0 * g)
  rw [h2]
  calc Real.sqrt (g ^ 2 + a0 * g) ≤ Real.sqrt ((Real.sqrt (a0 * g) + g) ^ 2) :=
        Real.sqrt_le_sqrt (by nlinarith)
    _ = Real.sqrt (a0 * g) + g := Real.sqrt_sq (by linarith)

theorem hsd1_F7 (gNg gNd a0 : ℝ) (hg : 0 < gNg) (ha : 0 < a0) :
    gNg + gNd ≤ gNg * Real.sqrt (1 + 1 / (gNg / a0)) + gNd := by
  have h : (0:ℝ) < 1 / (gNg / a0) := one_div_pos.mpr (div_pos hg ha)
  have h1 : 1 ≤ Real.sqrt (1 + 1 / (gNg / a0)) := by
    calc (1:ℝ) = Real.sqrt 1 := Real.sqrt_one.symm
      _ ≤ Real.sqrt (1 + 1 / (gNg / a0)) := Real.sqrt_le_sqrt (by linarith)
  nlinarith

theorem hsd1_F8 (gNg gNd a0 : ℝ) (hg : 0 < gNg) (hd : 0 ≤ gNd) (ha : 0 < a0) :
    gNg + gNd ≤ (gNg + gNd) * Real.sqrt (1 + 1 / ((gNg + gNd) / a0)) := by
  have ht : 0 < gNg + gNd := by linarith
  have h : (0:ℝ) < 1 / ((gNg + gNd) / a0) := one_div_pos.mpr (div_pos ht ha)
  have h1 : 1 ≤ Real.sqrt (1 + 1 / ((gNg + gNd) / a0)) := by
    calc (1:ℝ) = Real.sqrt 1 := Real.sqrt_one.symm
      _ ≤ Real.sqrt (1 + 1 / ((gNg + gNd) / a0)) := Real.sqrt_le_sqrt (by linarith)
  nlinarith

theorem hsd1_F9 (gNg gNd a0 : ℝ) (hg : 0 < gNg) (hd : 0 ≤ gNd) (ha : 0 < a0) :
    gNg ≤ gNg * Real.sqrt (1 + 1 / ((gNg + gNd) / a0)) ∧
      gNg * Real.sqrt (1 + 1 / ((gNg + gNd) / a0)) ≤ gNg * Real.sqrt (1 + 1 / (gNg / a0)) := by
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

theorem hsd1_F10 (g1 g2 a0 : ℝ) (h1 : 0 < g1) (h12 : g1 < g2) (ha : 0 < a0) :
    g1 * Real.sqrt (1 + 1 / (g1 / a0)) < g2 * Real.sqrt (1 + 1 / (g2 / a0)) := by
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

theorem hsd1_G1 (φN φL : ℝ → ℝ) (hL : StrictMono φL) (hle : ∀ x, φN x ≤ φL x) (c xN xL : ℝ)
    (hN : φN xN = c) (hLc : φL xL = c) : xL ≤ xN := by
  by_contra h
  have h1 := hL (not_le.mp h)
  have h2 := hle xN
  linarith

theorem hsd1_G2 (WN WL TN : ℝ) (hWN : 0 < WN) (hle : WN ≤ WL) (hT : 0 ≤ TN) :
    1 ≤ WL / WN ∧ TN ≤ TN * (WL / WN) := by
  have h : 1 ≤ WL / WN := (one_le_div hWN).mpr hle
  exact ⟨h, by nlinarith⟩

/-! ## H  K3 / K4 decision algebra -/

theorem hsd1_H1 (g a0 : ℝ) (ha : 0 < a0) : 1 ≤ g / a0 ↔ a0 ≤ g := one_le_div ha

theorem hsd1_H2 (g a0 a0' : ℝ) (hg : 0 ≤ g) (ha' : 0 < a0') (haa : a0' ≤ a0) : g / a0 ≤ g / a0' :=
  div_le_div_of_nonneg_left hg ha' haa

theorem hsd1_H3 (gNg gNd a0 : ℝ) (hd : 0 ≤ gNd) (ha : 0 < a0) : gNg / a0 ≤ (gNg + gNd) / a0 :=
  div_le_div_of_nonneg_right (by linarith) ha.le

theorem hsd1_H4 {ι : Type*} (s : Finset ι) (ya yb : ι → ℝ) (h : ∀ i, ya i ≤ yb i)
    (hbite : 6 ≤ (s.filter (fun i => 1 ≤ ya i)).card) : 6 ≤ (s.filter (fun i => 1 ≤ yb i)).card := by
  refine le_trans hbite (Finset.card_le_card ?_)
  intro i hi
  simp only [Finset.mem_filter] at hi ⊢
  exact ⟨hi.1, le_trans hi.2 (h i)⟩

theorem hsd1_H5 (r : ℝ) (hr : 0 < r) : |Real.logb 10 r| ≤ Real.logb 10 3 ↔ 1 / 3 ≤ r ∧ r ≤ 3 := by
  have hn : -Real.logb 10 3 = Real.logb 10 (1 / 3) := by
    rw [one_div, Real.logb_inv]
  rw [abs_le, hn, Real.logb_le_logb (by norm_num) (by norm_num) hr,
    Real.logb_le_logb (by norm_num) hr (by norm_num)]

/-! ## I  Collapse time and inflow -/

theorem hsd1_I1 (t G g R ρe : ℝ) (hG : 0 < G) (hg : 0 < g) (hR : 0 < R)
    (he : ρe = 3 * g / (4 * π * G * R)) (ht : t ^ 2 = 3 * π / (32 * G * ρe)) : t ^ 2 = π ^ 2 * R / (8 * g) := by
  rw [ht, he]; field_simp; ring

theorem hsd1_I2 (g G M R : ℝ) (hG : 0 < G) (hR : 0 < R) (hg : g = G * M / R ^ 2) :
    3 * g / (4 * π * G * R) = 3 * M / (4 * π * R ^ 3) := by
  rw [hg]; field_simp

theorem hsd1_I3 (t1 t2 g1 g2 R M : ℝ) (ht1 : 0 < t1) (ht2 : 0 < t2) (hg1 : 0 < g1) (hg : g1 ≤ g2) (hR : 0 < R)
    (hM : 0 ≤ M) (e1 : t1 ^ 2 = π ^ 2 * R / (8 * g1)) (e2 : t2 ^ 2 = π ^ 2 * R / (8 * g2)) :
    t2 ≤ t1 ∧ M / t1 ≤ M / t2 := by
  have hsq : t2 ^ 2 ≤ t1 ^ 2 := by
    rw [e1, e2]
    apply div_le_div_of_nonneg_left (by positivity) (by positivity)
    linarith
  have h : t2 ≤ t1 := by nlinarith
  exact ⟨h, div_le_div_of_nonneg_left hM ht2 h⟩

/-! ## J  AMENDMENT A1-2 free fall -/

theorem hsd1_J1 (b : ℝ) :
    HasDerivAt (fun x => x + Real.sin x * Real.cos x) (2 * Real.cos b ^ 2) b := by
  have h := (hasDerivAt_id' b).add ((Real.hasDerivAt_sin b).mul (Real.hasDerivAt_cos b))
  exact h.congr_deriv (by linear_combination (-1) * Real.sin_sq_add_cos_sq b)

theorem hsd1_J2 (n R b : ℝ) (hb : Real.cos b ≠ 0) :
    n / Real.cos b ^ 6 * (R * Real.cos b ^ 2) ^ 3 = n * R ^ 3 := by
  field_simp

theorem hsd1_J3 (tc : ℝ) :
    tc * (π / 2 + Real.sin (π / 2) * Real.cos (π / 2)) / (π / 2) = tc ∧
      tc * (0 + Real.sin 0 * Real.cos 0) / (π / 2) = 0 := by
  constructor
  · rw [Real.sin_pi_div_two, Real.cos_pi_div_two]
    field_simp
    ring
  · simp

/-! ## K  Eddington growth -/

theorem hsd1_K1 (M0 D tS t : ℝ) :
    HasDerivAt (fun s => M0 * Real.exp (D * s / tS)) (D / tS * (M0 * Real.exp (D * t / tS))) t := by
  have h1 : HasDerivAt (fun s => D * s / tS) (D / tS) t := by
    simpa using ((hasDerivAt_id' t).const_mul D).div_const tS
  have h2 := h1.exp.const_mul M0
  exact h2.congr_deriv (by ring)

theorem hsd1_K2 (M0 D dt tS : ℝ) (hM0 : 0 < M0) :
    Real.logb 10 (M0 * Real.exp (D * dt / tS)) = Real.logb 10 M0 + D * dt / tS / Real.log 10 := by
  rw [Real.logb_mul hM0.ne' (Real.exp_pos _).ne']
  unfold Real.logb
  rw [Real.log_exp]

theorem hsd1_K3 (Mt M0 D dt tS : ℝ) :
    Mt ≤ M0 * Real.exp (D * dt / tS) ↔ Mt * Real.exp (-(D * dt / tS)) ≤ M0 := by
  rw [Real.exp_neg, ← div_eq_mul_inv, div_le_iff₀ (Real.exp_pos _)]

theorem hsd1_K4 (M0 L D tS : ℝ) (hD : 0 < D) (htS : 0 < tS) :
    Real.logb 10 M0 + D * ((L - Real.logb 10 M0) * Real.log 10 * tS / D) / tS / Real.log 10 = L := by
  have hl : 0 < Real.log 10 := Real.log_pos (by norm_num)
  field_simp
  ring

theorem hsd1_K5 (M0 M0' L D tS : ℝ) (hM0 : 0 < M0) (hle : M0 ≤ M0') (hD : 0 < D) (htS : 0 < tS) :
    (L - Real.logb 10 M0') * Real.log 10 * tS / D ≤ (L - Real.logb 10 M0) * Real.log 10 * tS / D := by
  have hl : 0 < Real.log 10 := Real.log_pos (by norm_num)
  have h1 := Real.logb_le_logb_of_le (by norm_num : (1:ℝ) < 10) hM0 hle
  apply div_le_div_of_nonneg_right _ hD.le
  nlinarith [mul_pos hl htS]

theorem hsd1_K6 (a D dt tS l : ℝ) :
    (a + D / 2 * dt / tS / l) - a = ((a + D * dt / tS / l) - a) / 2 := by
  ring

/-! ## L  K1 overproduction and the window -/

theorem hsd1_L1 (ρBH n Ms : ℝ) (hn : 0 < n) (hMs : 0 < Ms) : ρBH / (n * Ms) < 1 ↔ ρBH < n * Ms :=
  div_lt_one (mul_pos hn hMs)

theorem hsd1_L2 (f ρBH n Ms : ℝ) (hn : 0 < n) (hMs : 0 < Ms) : f ≤ ρBH / (n * Ms) ↔ f * (n * Ms) ≤ ρBH :=
  le_div_iff₀ (mul_pos hn hMs)

theorem hsd1_L3 (f nL nlate : ℝ) (hn : 0 < nlate) : nL / nlate ≤ f ↔ nL ≤ f * nlate :=
  div_le_iff₀ hn

theorem hsd1_L4 (fmin fmax : ℝ) : (∃ f : ℝ, fmin ≤ f ∧ f ≤ fmax) ↔ fmin ≤ fmax :=
  ⟨fun ⟨_, h1, h2⟩ => h1.trans h2, fun h => ⟨fmin, le_rfl, h⟩⟩

theorem hsd1_L5 (x lo hi : ℝ) (h : lo ≤ hi) : lo ≤ min (max x lo) hi ∧ min (max x lo) hi ≤ hi :=
  ⟨le_min (le_max_right _ _) h, min_le_right _ _⟩

theorem hsd1_L6 (x : ℝ) : (1500:ℝ) < min (max x 10000) 1000000 :=
  lt_min (lt_of_lt_of_le (by norm_num) (le_max_right _ _)) (by norm_num)

theorem hsd1_L7 (x y lo hi : ℝ) (h : x ≤ y) : min (max x lo) hi ≤ min (max y lo) hi :=
  min_le_min (max_le_max h le_rfl) le_rfl

/-! ## M  NFW dust field -/

theorem hsd1_M1 (G Md m mc r rs ρs x : ℝ) (hmc : 0 < mc) (hr : 0 < r) (hrs : 0 < rs)
    (hρs : ρs = Md / (4 * π * rs ^ 3 * mc)) (hx : x = r / rs) :
    G * (Md * m / mc) / r ^ 2 = 4 * π * G * ρs * rs * (m / x ^ 2) := by
  rw [hρs, hx]; field_simp

theorem hsd1_M2 (G ρs rs x : ℝ) :
    4 * π * G * ρs * rs * (1 / 2 - 2 * x / 3) = (2 * π * G * ρs * rs) * (1 - 4 * x / 3) := by
  ring
