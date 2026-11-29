/-
QSG3 algebra certificate (2026-11-20). This one file covers TWO lanes:
  closure_2026_11_19/QSG3_clock_fold_seed (qsg3_lib.py, qsg3_grade.py, FROZEN_CRITERIA.md sections 2-5) and its blind
  twin closure_2026_11_19/QSG3R_blind_fold_seed (qsg3r_lib.py, s1_fold_bound.py, s1b_dust_ka3.py, s3_growth_kills.py,
  FROZEN_CRITERIA.md sections 2 and 4-6). It certifies QSG3R's algebra as well as QSG3's.
This file certifies ALGEBRA only: the closed forms, identities and inequalities the two lanes' bounds rest on. It does
not certify physics (not that |K P| < a0 holds, not the action, not the shell or shape integrations, not the
Press-Schechter counts), it contains no number of either lane (no footing, a0, mu_K bracket, mass, radius, limit or
redshift; the overdensity enters as a symbol), and it certifies no label (no EXCLUDED / SURVIVES / FAILS / KILLS word).
kappa = 1/2 FITTED; not theory closed.

The flux cap and the Schwarzschild threshold
  T1  flux cap on a closed surface cut into patches: |f_i| <= a0 on each patch of area A_i >= 0 gives
      |sum f_i A_i| / (4 pi G) <= a0 (sum A_i) / (4 pi G)   (the charge is at most a0 x area / (4 pi G))
  T2  for a sphere, a0 (4 pi r^2) / (4 pi G) = a0 r^2 / G
  T3  compactness: m <= a0 r^2 / G gives G m / (r c^2) <= a0 r / c^2
  T4  a capped charge fits inside its own R_S = 2 G M / c^2, M <= a0 R_S^2 / G, if and only if M >= c^4 / (4 G a0)
  T5  the hole criterion: G M / (R c^2) >= 1/2 if and only if R <= 2 G M / c^2
The n = 1 dust (Lane-Emden)
  T6  with K = 4 pi G and p = K n^2 / (2 mu^2) (= 2 pi G n^2 / mu^2), the n = 1 length scale squared
      2 (K / (2 mu^2)) / (4 pi G) equals 1 / mu^2
  T7  theta(x) = sin x / x solves the n = 1 Lane-Emden equation: x^2 theta' = x cos x - sin x and
      d/dx (x cos x - sin x) = -x^2 theta(x)  (x != 0)
  T8  theta > 0 on (0, pi) and theta(pi) = 0: the first zero is pi
  T9  in physical units xi = mu r: sin(mu r) / (mu r) > 0 for 0 < r < pi / mu and sin(mu (pi / mu)) = 0: radius pi / mu
Eddington growth to the QSO1 gate
  T10 exponent identity D ((1 - eps) / eps) dt / t_Edd = D dt / (t_Edd eps / (1 - eps)); the required seed
      M_t / exp(y) grows back to M_t; the gate M_t <= M0 exp(D dt / t_E) holds iff t_E ln(M_t / M0) <= D dt
  T11 the closed form M0 exp(r t) solves dM/dt = r M (the KA5 integrator check)
Seed fractions and the dust ceiling
  T12 a uniform core of radius s R inside a halo M_h = (4 pi / 3) Delta rho R^3 with baryons M_b = (Om_b / Om_m) M_h
      and clock density (Om_d / Om_m) rho holds clock mass with M_clock / M_b = (Om_d / Om_b) s^3 / Delta and
      M_clock / M_h = (Om_d / Om_m) s^3 / Delta  (QSG3's design-time f, QSG3R's population ratio)
  T13 with K = 4 pi G and V = (4 pi / 3) r^3: 2 mu^2 V E / K = (2/3) mu^2 r^3 E / G (QSG3's ceiling equals QSG3R's
      bound), and K M^2 / (2 mu^2 V) = 3 G M^2 / (2 mu^2 r^3)
  T14 Cauchy-Schwarz on cells of volume v_i > 0: the n = 1 energy sum K (m_i / v_i)^2 / (2 mu^2) v_i is at least
      K (sum m_i)^2 / (2 mu^2 sum v_i)
  T15 energy bound: 3 G M^2 / (2 mu^2 r^3) <= U <= U_max gives M <= sqrt((2/3) mu^2 r^3 U_max / G)
  T16 overproduction: f >= f_min and f_min M_host > L give f M_host > L
-/
import Mathlib

open Real

theorem qsg3_T1 {ι : Type*} (s : Finset ι) (f A : ι → ℝ) (a0 G : ℝ) (hG : 0 < G)
    (hf : ∀ i ∈ s, |f i| ≤ a0) (hA : ∀ i ∈ s, 0 ≤ A i) :
    |(∑ i ∈ s, f i * A i) / (4 * π * G)| ≤ a0 * (∑ i ∈ s, A i) / (4 * π * G) := by
  have hden : 0 < 4 * π * G := by positivity
  rw [abs_div, abs_of_pos hden]
  apply div_le_div_of_nonneg_right _ hden.le
  calc |∑ i ∈ s, f i * A i| ≤ ∑ i ∈ s, |f i * A i| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ i ∈ s, a0 * A i := by
        apply Finset.sum_le_sum
        intro i hi
        rw [abs_mul, abs_of_nonneg (hA i hi)]
        exact mul_le_mul_of_nonneg_right (hf i hi) (hA i hi)
    _ = a0 * ∑ i ∈ s, A i := by rw [Finset.mul_sum]

theorem qsg3_T2 (a0 G r : ℝ) (hG : 0 < G) :
    a0 * (4 * π * r ^ 2) / (4 * π * G) = a0 * r ^ 2 / G := by
  have hpi : 0 < π := pi_pos
  rw [div_eq_div_iff (by positivity) hG.ne']
  ring

theorem qsg3_T3 (a0 G r c m : ℝ) (hG : 0 < G) (hr : 0 < r) (hc : 0 < c)
    (hm : m ≤ a0 * r ^ 2 / G) :
    G * m / (r * c ^ 2) ≤ a0 * r / c ^ 2 := by
  have h : m * G ≤ a0 * r ^ 2 := (le_div_iff₀ hG).1 hm
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_right h (sq_nonneg c)]

theorem qsg3_T4 (a0 G c M : ℝ) (ha : 0 < a0) (hG : 0 < G) (hc : 0 < c) (hM : 0 < M) :
    M ≤ a0 * (2 * G * M / c ^ 2) ^ 2 / G ↔ c ^ 4 / (4 * G * a0) ≤ M := by
  have hG' : G ≠ 0 := hG.ne'
  have hc' : c ≠ 0 := hc.ne'
  have e : a0 * (2 * G * M / c ^ 2) ^ 2 / G = 4 * a0 * G * M ^ 2 / c ^ 4 := by
    field_simp
    ring
  rw [e, le_div_iff₀ (by positivity), div_le_iff₀ (by positivity)]
  constructor
  · intro h; nlinarith
  · intro h; nlinarith

theorem qsg3_T5 (G M R c : ℝ) (hR : 0 < R) (hc : 0 < c) :
    1 / 2 ≤ G * M / (R * c ^ 2) ↔ R ≤ 2 * G * M / c ^ 2 := by
  rw [le_div_iff₀ (by positivity), le_div_iff₀ (by positivity)]
  constructor
  · intro h; nlinarith
  · intro h; nlinarith

theorem qsg3_T6 (G mu : ℝ) (hG : 0 < G) (hmu : 0 < mu) :
    2 * ((4 * π * G) / (2 * mu ^ 2)) / (4 * π * G) = 1 / mu ^ 2 ∧
    (4 * π * G) / (2 * mu ^ 2) = 2 * π * G / mu ^ 2 := by
  have hpi : 0 < π := pi_pos
  have hG' : G ≠ 0 := hG.ne'
  have hmu' : mu ≠ 0 := hmu.ne'
  have hpi' : π ≠ 0 := hpi.ne'
  constructor
  · field_simp
  · field_simp
    ring

theorem qsg3_T7 (x : ℝ) (hx : x ≠ 0) :
    HasDerivAt (fun y => sin y / y) ((x * cos x - sin x) / x ^ 2) x ∧
    HasDerivAt (fun y => y * cos y - sin y) (-(x ^ 2) * (sin x / x)) x ∧
    x ^ 2 * ((x * cos x - sin x) / x ^ 2) = x * cos x - sin x := by
  refine ⟨?_, ?_, ?_⟩
  · have h := (hasDerivAt_sin x).div (hasDerivAt_id' x) hx
    exact h.congr_deriv (by ring)
  · have h := ((hasDerivAt_id' x).mul (hasDerivAt_cos x)).sub (hasDerivAt_sin x)
    exact h.congr_deriv (by field_simp; ring)
  · field_simp

theorem qsg3_T8 (x : ℝ) (h0 : 0 < x) (hx : x < π) : 0 < sin x / x ∧ sin π / π = 0 :=
  ⟨div_pos (sin_pos_of_pos_of_lt_pi h0 hx) h0, by rw [sin_pi, zero_div]⟩

theorem qsg3_T9 (mu r : ℝ) (hmu : 0 < mu) (hr : 0 < r) (hrR : r < π / mu) :
    0 < sin (mu * r) / (mu * r) ∧ sin (mu * (π / mu)) = 0 := by
  have h1 : 0 < mu * r := mul_pos hmu hr
  have h2 : mu * r < π := by rw [lt_div_iff₀ hmu, mul_comm] at hrR; exact hrR
  refine ⟨div_pos (sin_pos_of_pos_of_lt_pi h1 h2) h1, ?_⟩
  rw [mul_div_cancel₀ _ hmu.ne', sin_pi]

theorem qsg3_T10 (D eps dt tEdd Mt M0 y : ℝ) (he0 : 0 < eps) (he1 : eps < 1) (htE : 0 < tEdd)
    (hMt : 0 < Mt) (hM0 : 0 < M0) :
    D * ((1 - eps) / eps) * dt / tEdd = D * dt / (tEdd * eps / (1 - eps)) ∧
    Mt / exp y * exp y = Mt ∧
    (Mt ≤ M0 * exp (D * dt / (tEdd * eps / (1 - eps))) ↔
      tEdd * eps / (1 - eps) * log (Mt / M0) ≤ D * dt) := by
  have h1 : 0 < 1 - eps := by linarith
  have h1' : 1 - eps ≠ 0 := h1.ne'
  have he' : eps ≠ 0 := he0.ne'
  have htE' : tEdd ≠ 0 := htE.ne'
  have htg : 0 < tEdd * eps / (1 - eps) := div_pos (mul_pos htE he0) h1
  have hq : 0 < Mt / M0 := div_pos hMt hM0
  refine ⟨?_, div_mul_cancel₀ _ (exp_pos y).ne', ?_⟩
  · field_simp
  · constructor
    · intro h
      have h1 : Mt / M0 ≤ exp (D * dt / (tEdd * eps / (1 - eps))) := by
        rw [div_le_iff₀' hM0]; exact h
      have h2 := (log_le_iff_le_exp hq).2 h1
      rw [le_div_iff₀ htg] at h2
      linarith
    · intro h
      have h2 : log (Mt / M0) ≤ D * dt / (tEdd * eps / (1 - eps)) := by
        rw [le_div_iff₀ htg]; linarith
      have h1 := (log_le_iff_le_exp hq).1 h2
      rwa [div_le_iff₀' hM0] at h1

theorem qsg3_T11 (M0 r t : ℝ) :
    HasDerivAt (fun u => M0 * exp (r * u)) (r * (M0 * exp (r * t))) t := by
  have h := (((hasDerivAt_id' t).const_mul r).exp).const_mul M0
  exact h.congr_deriv (by ring)

theorem qsg3_T12 (rho R s Ob Od Delta Om Mh Mb Mc : ℝ) (hrho : 0 < rho) (hR : 0 < R) (hs : 0 < s)
    (hOb : 0 < Ob) (hOd : 0 < Od) (hD : 0 < Delta)
    (hOm : Om = Ob + Od) (hMh : Mh = (4 * π / 3) * Delta * rho * R ^ 3)
    (hMb : Mb = (Ob / Om) * Mh) (hMc : Mc = (Od / Om) * rho * ((4 * π / 3) * (s * R) ^ 3)) :
    Mc / Mb = (Od / Ob) * s ^ 3 / Delta ∧ Mc / Mh = (Od / Om) * s ^ 3 / Delta := by
  have hpi : 0 < π := pi_pos
  subst hOm hMh hMb hMc
  have hsum : 0 < Ob + Od := by linarith
  have h1 : Ob + Od ≠ 0 := hsum.ne'
  have h2 : Ob ≠ 0 := hOb.ne'
  have h3 : Delta ≠ 0 := hD.ne'
  have h4 : rho ≠ 0 := hrho.ne'
  have h5 : R ≠ 0 := hR.ne'
  have h6 : π ≠ 0 := hpi.ne'
  constructor
  · field_simp
  · field_simp

theorem qsg3_T13 (mu r E G M : ℝ) (hG : 0 < G) (hr : 0 < r) (hmu : 0 < mu) :
    2 * mu ^ 2 * ((4 * π / 3) * r ^ 3) * E / (4 * π * G) = (2 / 3) * mu ^ 2 * r ^ 3 * E / G ∧
    (4 * π * G) * M ^ 2 / (2 * mu ^ 2 * ((4 * π / 3) * r ^ 3)) = 3 * G * M ^ 2 / (2 * mu ^ 2 * r ^ 3) := by
  have hpi : 0 < π := pi_pos
  have hG' : G ≠ 0 := hG.ne'
  have hr' : r ≠ 0 := hr.ne'
  have hmu' : mu ≠ 0 := hmu.ne'
  have hpi' : π ≠ 0 := hpi.ne'
  constructor
  · field_simp
  · field_simp

theorem qsg3_T14 {ι : Type*} (s : Finset ι) (m v : ι → ℝ) (Kc mu : ℝ) (hK : 0 ≤ Kc) (hmu : 0 < mu)
    (hv : ∀ i ∈ s, 0 < v i) (hs : s.Nonempty) :
    Kc * (∑ i ∈ s, m i) ^ 2 / (2 * mu ^ 2 * ∑ i ∈ s, v i) ≤
      ∑ i ∈ s, Kc * (m i / v i) ^ 2 / (2 * mu ^ 2) * v i := by
  have hcs := Finset.sq_sum_div_le_sum_sq_div s m hv
  have hV : 0 < ∑ i ∈ s, v i := Finset.sum_pos hv hs
  have e : ∑ i ∈ s, Kc * (m i / v i) ^ 2 / (2 * mu ^ 2) * v i =
      Kc / (2 * mu ^ 2) * ∑ i ∈ s, m i ^ 2 / v i := by
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro i hi
    have hvi : v i ≠ 0 := (hv i hi).ne'
    have hmu' : mu ≠ 0 := hmu.ne'
    field_simp
  have e2 : Kc * (∑ i ∈ s, m i) ^ 2 / (2 * mu ^ 2 * ∑ i ∈ s, v i) =
      Kc / (2 * mu ^ 2) * ((∑ i ∈ s, m i) ^ 2 / ∑ i ∈ s, v i) := by
    ring
  rw [e, e2]
  exact mul_le_mul_of_nonneg_left hcs (by positivity)

theorem qsg3_T15 (G mu r M U Umax : ℝ) (hG : 0 < G) (hmu : 0 < mu) (hr : 0 < r) (hM : 0 ≤ M)
    (h1 : 3 * G * M ^ 2 / (2 * mu ^ 2 * r ^ 3) ≤ U) (h2 : U ≤ Umax) :
    M ≤ sqrt ((2 / 3) * mu ^ 2 * r ^ 3 * Umax / G) := by
  have hden : 0 < 2 * mu ^ 2 * r ^ 3 := by positivity
  rw [div_le_iff₀ hden] at h1
  have hU0 : 0 ≤ Umax := by nlinarith [sq_nonneg M]
  rw [le_sqrt hM (by positivity), le_div_iff₀ hG]
  nlinarith [mul_le_mul_of_nonneg_right h2 hden.le]

theorem qsg3_T16 (f fmin Mh L : ℝ) (hf : fmin ≤ f) (hM : 0 < Mh) (hk : L < fmin * Mh) :
    L < f * Mh := by
  nlinarith
