import BHS1.H.Covariant

/-!
# BHS1.Variations — addendum A6: the matter variations of action (A), proved as finite-dimensional derivatives

At one point the matter density of (A) is an explicit real function `Ldens` of the jet
(G^ab, d_c G^ab, d_aT, d_a d_bT, P_a, d_b P_a, lambda):

  L_m = sqrt(-g) [ mu^2 (Q-1)^2/(2K) + P.A - W(K|P|) - gam F(Pi) + lambda n.P ]

with sqrt(-g) = 1/sqrt(-det G) (`det4` written out), g_ab = cof(G)_ba/det G (`gl`), d_c g_ab = -g_ad d_cG^de g_eb,
Gamma from g and dg, Q = sqrt(-G^ab T_a T_b), n_a = -T_a/Q, A_m = n^a (d_a n_m - Gamma^c_am n_c),
Pi = G^bc (d_bP_c - Gamma^d_bc P_d) - G^bc P_b A_c, |P| = sqrt(G^ab P_a P_b).

Proved (Mathlib `HasDerivAt` along slot lines; no variational calculus is assumed):
* `det_line` (Jacobi from the written determinant), `Sg_line` (d sqrt(-g) = -(1/2) sqrt(-g) g_nm dG^mn);
* `mu_metric_var`, `mu_clock_var`: the mu_K term's variations at ANY jet;
* at P = 0, dP = 0 (any other jet): `var_G` (metric), `var_dG`, `var_T1`, `var_T2`, `var_P`, `var_dP`, `var_lam`;
* the Euler-Lagrange operators `ELg`, `ELT`, `ELP`, `ELlam` built from those `deriv`s and the chart `pd`
  (E_slot - d_c E_{d_c slot} + d_a d_b E_{d_a d_b slot}); the total derivatives dropped in that integration by parts
  are d_c(E_{d_c slot} delta) and d_a(E_{d_a d_b slot} d_b delta - d_b E_{d_a d_b slot} delta);
* on the Painleve-Gullstrand SdS chart: the metric matter EL is (1/2) sqrt(-g) g_nm (W(0) + gam F(0)) (`ELg_value`);
  clock, P and lambda EL vanish (`ELT_zero`, `ELP_zero`, `ELlam_zero`), the P one through the chart identity
  d_b(sqrt(-g) G^bc) + sqrt(-g) G^ab Gamma^c_ab = 0 (`div_identity`) and free fall A = 0 (`A_j0`);
* `stealth_solves_A_hilbert`: with A5's `sds_einstein`, (A)'s full equations hold under `HilbertVariation` alone.
-/

namespace BHS1H.A6

open Real BHS1H.A5

noncomputable section

abbrev M4 := Fin 4 → Fin 4 → ℝ

/-- the determinant of a 4x4 array, written out (Leibniz). -/
def det4 (G : M4) : ℝ := (G 0 0*G 1 1*G 2 2*G 3 3 - G 0 0*G 1 1*G 2 3*G 3 2 - G 0 0*G 1 2*G 2 1*G 3 3 + G 0 0*G 1 2*G 2 3*G 3 1 + G 0 0*G 1 3*G 2 1*G 3 2 - G 0 0*G 1 3*G 2 2*G 3 1 - G 0 1*G 1 0*G 2 2*G 3 3 + G 0 1*G 1 0*G 2 3*G 3 2 + G 0 1*G 1 2*G 2 0*G 3 3 - G 0 1*G 1 2*G 2 3*G 3 0 - G 0 1*G 1 3*G 2 0*G 3 2 + G 0 1*G 1 3*G 2 2*G 3 0 + G 0 2*G 1 0*G 2 1*G 3 3 - G 0 2*G 1 0*G 2 3*G 3 1 - G 0 2*G 1 1*G 2 0*G 3 3 + G 0 2*G 1 1*G 2 3*G 3 0 + G 0 2*G 1 3*G 2 0*G 3 1 - G 0 2*G 1 3*G 2 1*G 3 0 - G 0 3*G 1 0*G 2 1*G 3 2 + G 0 3*G 1 0*G 2 2*G 3 1 + G 0 3*G 1 1*G 2 0*G 3 2 - G 0 3*G 1 1*G 2 2*G 3 0 - G 0 3*G 1 2*G 2 0*G 3 1 + G 0 3*G 1 2*G 2 1*G 3 0)
/-- cofactors: cof a b = (-1)^(a+b) minor a b, written out. -/
def cof (G : M4) : M4 := ![![(G 1 1*G 2 2*G 3 3 - G 1 1*G 2 3*G 3 2 - G 1 2*G 2 1*G 3 3 + G 1 2*G 2 3*G 3 1 + G 1 3*G 2 1*G 3 2 - G 1 3*G 2 2*G 3 1), (-G 1 0*G 2 2*G 3 3 + G 1 0*G 2 3*G 3 2 + G 1 2*G 2 0*G 3 3 - G 1 2*G 2 3*G 3 0 - G 1 3*G 2 0*G 3 2 + G 1 3*G 2 2*G 3 0), (G 1 0*G 2 1*G 3 3 - G 1 0*G 2 3*G 3 1 - G 1 1*G 2 0*G 3 3 + G 1 1*G 2 3*G 3 0 + G 1 3*G 2 0*G 3 1 - G 1 3*G 2 1*G 3 0), (-G 1 0*G 2 1*G 3 2 + G 1 0*G 2 2*G 3 1 + G 1 1*G 2 0*G 3 2 - G 1 1*G 2 2*G 3 0 - G 1 2*G 2 0*G 3 1 + G 1 2*G 2 1*G 3 0)], ![(-G 0 1*G 2 2*G 3 3 + G 0 1*G 2 3*G 3 2 + G 0 2*G 2 1*G 3 3 - G 0 2*G 2 3*G 3 1 - G 0 3*G 2 1*G 3 2 + G 0 3*G 2 2*G 3 1), (G 0 0*G 2 2*G 3 3 - G 0 0*G 2 3*G 3 2 - G 0 2*G 2 0*G 3 3 + G 0 2*G 2 3*G 3 0 + G 0 3*G 2 0*G 3 2 - G 0 3*G 2 2*G 3 0), (-G 0 0*G 2 1*G 3 3 + G 0 0*G 2 3*G 3 1 + G 0 1*G 2 0*G 3 3 - G 0 1*G 2 3*G 3 0 - G 0 3*G 2 0*G 3 1 + G 0 3*G 2 1*G 3 0), (G 0 0*G 2 1*G 3 2 - G 0 0*G 2 2*G 3 1 - G 0 1*G 2 0*G 3 2 + G 0 1*G 2 2*G 3 0 + G 0 2*G 2 0*G 3 1 - G 0 2*G 2 1*G 3 0)], ![(G 0 1*G 1 2*G 3 3 - G 0 1*G 1 3*G 3 2 - G 0 2*G 1 1*G 3 3 + G 0 2*G 1 3*G 3 1 + G 0 3*G 1 1*G 3 2 - G 0 3*G 1 2*G 3 1), (-G 0 0*G 1 2*G 3 3 + G 0 0*G 1 3*G 3 2 + G 0 2*G 1 0*G 3 3 - G 0 2*G 1 3*G 3 0 - G 0 3*G 1 0*G 3 2 + G 0 3*G 1 2*G 3 0), (G 0 0*G 1 1*G 3 3 - G 0 0*G 1 3*G 3 1 - G 0 1*G 1 0*G 3 3 + G 0 1*G 1 3*G 3 0 + G 0 3*G 1 0*G 3 1 - G 0 3*G 1 1*G 3 0), (-G 0 0*G 1 1*G 3 2 + G 0 0*G 1 2*G 3 1 + G 0 1*G 1 0*G 3 2 - G 0 1*G 1 2*G 3 0 - G 0 2*G 1 0*G 3 1 + G 0 2*G 1 1*G 3 0)], ![(-G 0 1*G 1 2*G 2 3 + G 0 1*G 1 3*G 2 2 + G 0 2*G 1 1*G 2 3 - G 0 2*G 1 3*G 2 1 - G 0 3*G 1 1*G 2 2 + G 0 3*G 1 2*G 2 1), (G 0 0*G 1 2*G 2 3 - G 0 0*G 1 3*G 2 2 - G 0 2*G 1 0*G 2 3 + G 0 2*G 1 3*G 2 0 + G 0 3*G 1 0*G 2 2 - G 0 3*G 1 2*G 2 0), (-G 0 0*G 1 1*G 2 3 + G 0 0*G 1 3*G 2 1 + G 0 1*G 1 0*G 2 3 - G 0 1*G 1 3*G 2 0 - G 0 3*G 1 0*G 2 1 + G 0 3*G 1 1*G 2 0), (G 0 0*G 1 1*G 2 2 - G 0 0*G 1 2*G 2 1 - G 0 1*G 1 0*G 2 2 + G 0 1*G 1 2*G 2 0 + G 0 2*G 1 0*G 2 1 - G 0 2*G 1 1*G 2 0)]]

/-- Laplace: sum_b G a b cof c b = delta_ac det. -/
theorem laplace (G : M4) (a c : Fin 4) : ∑ b, G a b * cof G c b = if a = c then det4 G else 0 := by
  fin_cases a <;> fin_cases c <;> simp [Fin.sum_univ_four, cof, det4, Matrix.cons_val] <;> ring

/-- sqrt(-g) = 1/sqrt(-det G^..) -/
def Sg (G : M4) : ℝ := (Real.sqrt (-det4 G))⁻¹
/-- the metric g_ab = (G^-1)_ab = cof(G)_ba / det G. -/
def gl (G : M4) (a b : Fin 4) : ℝ := cof G b a / det4 G

theorem gl_inverse (G : M4) (hd : det4 G ≠ 0) (a c : Fin 4) : ∑ b, G a b * gl G b c = if a = c then 1 else 0 := by
  have h := laplace G a c
  simp only [gl, mul_div_assoc'] at h ⊢
  rw [← Finset.sum_div, h]; split_ifs <;> simp [hd]

/-- line through G in direction E. -/
def lineM (G E : M4) (ε : ℝ) : M4 := fun a b => G a b + ε * E a b

/-- Jacobi's formula from the written determinant. -/
theorem det_line (G E : M4) :
    HasDerivAt (fun ε => det4 (lineM G E ε)) (∑ a, ∑ b, cof G a b * E a b) 0 := by
  simp only [det4, lineM]
  apply HasDerivAt.congr_deriv
  · repeat' (first | hd_step)
  · simp only [Fin.sum_univ_four, cof, Matrix.cons_val, zero_mul, add_zero]; ring1

/-- d sqrt(-g) = -(1/2) sqrt(-g) g_nm dG^mn. -/
theorem Sg_line (G E : M4) (hd : det4 G < 0) :
    HasDerivAt (fun ε => Sg (lineM G E ε)) (-(1 / 2) * Sg G * ∑ m, ∑ n, gl G n m * E m n) 0 := by
  have h0 : lineM G E 0 = G := by funext a b; simp [lineM]
  have hpos : 0 < -det4 G := by linarith
  have hq : -det4 (lineM G E 0) ≠ 0 := by rw [h0]; exact hpos.ne'
  have hs : Real.sqrt (-det4 G) ≠ 0 := (Real.sqrt_pos.mpr hpos).ne'
  have hn : HasDerivAt (fun ε => -det4 (lineM G E ε)) (-∑ a, ∑ b, cof G a b * E a b) 0 := (det_line G E).neg
  have hs' : HasDerivAt (fun ε => Real.sqrt (-det4 (lineM G E ε)))
      ((-∑ a, ∑ b, cof G a b * E a b) / (2 * Real.sqrt (-det4 (lineM G E 0)))) 0 := hn.sqrt hq
  have h1 : HasDerivAt (fun ε => (Real.sqrt (-det4 (lineM G E ε)))⁻¹)
      (-((-∑ a, ∑ b, cof G a b * E a b) / (2 * Real.sqrt (-det4 (lineM G E 0)))) /
        Real.sqrt (-det4 (lineM G E 0)) ^ 2) 0 := hs'.inv (by rw [h0]; exact hs)
  unfold Sg
  refine h1.congr_deriv ?_
  rw [h0]
  have hsq : Real.sqrt (-det4 G) ^ 2 = -det4 G := Real.sq_sqrt hpos.le
  have hd' : det4 G ≠ 0 := hd.ne
  have key : ∑ m, ∑ n, gl G n m * E m n = (∑ a, ∑ b, cof G a b * E a b) / det4 G := by
    simp only [gl, Finset.sum_div]
    exact Finset.sum_congr rfl fun m _ => Finset.sum_congr rfl fun n _ => by ring
  rw [key]
  set sc := ∑ a, ∑ b, cof G a b * E a b
  set q := Real.sqrt (-det4 G)
  have hdq : det4 G = -q ^ 2 := by rw [hsq]; ring
  rw [hdq]
  have hq0 : q ≠ 0 := hs
  fs_close

/-! ## The mu_K term at any jet -/

/-- Q = sqrt(-G^ab T_a T_b). -/
def Qf (G : M4) (T : Fin 4 → ℝ) : ℝ := Real.sqrt (-∑ a, ∑ b, G a b * T a * T b)
/-- sqrt(-g) mu^2 (Q-1)^2/(2K) = sqrt(-g) 2 mu^2 (Q-1)^2/(4K). -/
def Lmu (mu K : ℝ) (G : M4) (T : Fin 4 → ℝ) : ℝ := Sg G * (mu ^ 2 * (Qf G T - 1) ^ 2 / (2 * K))

lemma quad_lineM (G E : M4) (T : Fin 4 → ℝ) :
    (fun ε => -∑ a, ∑ b, lineM G E ε a b * T a * T b) =
      fun ε => (-∑ a, ∑ b, G a b * T a * T b) + ε * (-∑ a, ∑ b, E a b * T a * T b) := by
  funext ε; simp only [Fin.sum_univ_four, lineM]; ring

/-- the mu_K term's variation in G^mn, at any jet with det G < 0 and Q > 0. -/
theorem mu_metric_var (mu K : ℝ) (G E : M4) (T : Fin 4 → ℝ) (hd : det4 G < 0)
    (hq : 0 < -∑ a, ∑ b, G a b * T a * T b) :
    HasDerivAt (fun ε => Lmu mu K (lineM G E ε) T)
      (Sg G * ∑ m, ∑ n, E m n * (-(mu ^ 2 * (Qf G T - 1) * T m * T n / (2 * K * Qf G T)) -
        (1 / 2) * gl G n m * (mu ^ 2 * (Qf G T - 1) ^ 2 / (2 * K)))) 0 := by
  set q0 := -∑ a, ∑ b, G a b * T a * T b
  set s := -∑ a, ∑ b, E a b * T a * T b
  have hlin : HasDerivAt (fun ε => q0 + ε * s) s 0 := by
    simpa using ((hasDerivAt_id (0:ℝ)).mul_const s).const_add q0
  have hQ : HasDerivAt (fun ε => Qf (lineM G E ε) T) (s / (2 * Real.sqrt q0)) 0 := by
    have h := hlin.sqrt (by simpa using hq.ne')
    simp only [zero_mul, add_zero] at h
    refine h.congr_of_eventuallyEq (Filter.Eventually.of_forall fun ε => ?_)
    simp only [Qf]; rw [show (-∑ a, ∑ b, lineM G E ε a b * T a * T b) = q0 + ε * s from
      congrFun (quad_lineM G E T) ε]
  have hQ0 : Qf (lineM G E 0) T = Real.sqrt q0 := by
    simp only [Qf]; rw [show (-∑ a, ∑ b, lineM G E 0 a b * T a * T b) = q0 + 0 * s from
      congrFun (quad_lineM G E T) 0]; simp
  have hS0 : lineM G E 0 = G := by funext a b; simp [lineM]
  have h2 : HasDerivAt (fun ε => mu ^ 2 * (Qf (lineM G E ε) T - 1) ^ 2 / (2 * K))
      (mu ^ 2 * (2 * (Real.sqrt q0 - 1) ^ 1 * (s / (2 * Real.sqrt q0))) / (2 * K)) 0 := by
    have := (((hQ.sub_const 1).pow 2).const_mul (mu ^ 2)).div_const (2 * K)
    simpa [hQ0] using this
  have h := (Sg_line G E hd).mul h2
  unfold Lmu
  refine h.congr_deriv ?_
  have hQs : Qf G T = Real.sqrt q0 := rfl
  simp only [Pi.mul_apply, hS0, hQ0, hQs]
  have hsq0 : Real.sqrt q0 ≠ 0 := (Real.sqrt_pos.mpr hq).ne'
  simp only [s, Fin.sum_univ_four]
  by_cases hK : K = 0
  · simp [hK]
  field_simp
  ring

/-- line through T in the coordinate direction m. -/
def lineV (T : Fin 4 → ℝ) (m : Fin 4) (ε : ℝ) : Fin 4 → ℝ := fun a => T a + ε * (if a = m then 1 else 0)

lemma quad_lineV (G : M4) (T : Fin 4 → ℝ) (m : Fin 4) :
    (fun ε => -∑ a, ∑ b, G a b * lineV T m ε a * lineV T m ε b) =
      fun ε => (-∑ a, ∑ b, G a b * T a * T b) + ε * (-∑ n, (G m n + G n m) * T n) + ε ^ 2 * (-G m m) := by
  funext ε; fin_cases m <;> simp [Fin.sum_univ_four, lineV] <;> ring

/-- the mu_K term's variation in d_mT, at any jet with Q > 0 (for symmetric G: -sqrt(-g)(mu^2/K)(Q-1)/Q G^mn T_n). -/
theorem mu_clock_var (mu K : ℝ) (G : M4) (T : Fin 4 → ℝ) (m : Fin 4) (hq : 0 < -∑ a, ∑ b, G a b * T a * T b) :
    HasDerivAt (fun ε => Lmu mu K G (lineV T m ε))
      (-(Sg G * (mu ^ 2 / K) * ((Qf G T - 1) / Qf G T) * ∑ n, (G m n + G n m) / 2 * T n)) 0 := by
  set q0 := -∑ a, ∑ b, G a b * T a * T b
  set s1 := -∑ n, (G m n + G n m) * T n
  have hp : HasDerivAt (fun ε => q0 + ε * s1 + ε ^ 2 * (-G m m)) s1 0 := by
    apply HasDerivAt.congr_deriv
    · repeat' (first | hd_step)
    · simp
  have hQ : HasDerivAt (fun ε => Qf G (lineV T m ε)) (s1 / (2 * Real.sqrt q0)) 0 := by
    have h := hp.sqrt (by simpa using hq.ne')
    simp only [zero_mul, add_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow] at h
    refine h.congr_of_eventuallyEq (Filter.Eventually.of_forall fun ε => ?_)
    simp only [Qf]; rw [show (-∑ a, ∑ b, G a b * lineV T m ε a * lineV T m ε b) = q0 + ε * s1 + ε ^ 2 * (-G m m)
      from congrFun (quad_lineV G T m) ε]
  have hQ0 : Qf G (lineV T m 0) = Real.sqrt q0 := by
    have : lineV T m 0 = T := by funext a; simp [lineV]
    rw [this]; rfl
  have h := ((((hQ.sub_const 1).pow 2).const_mul (mu ^ 2)).div_const (2 * K)).const_mul (Sg G)
  unfold Lmu
  refine h.congr_deriv ?_
  rw [hQ0]
  have hQs : Qf G T = Real.sqrt q0 := rfl
  rw [hQs]
  have hsq0 : Real.sqrt q0 ≠ 0 := (Real.sqrt_pos.mpr hq).ne'
  simp only [s1, Fin.sum_univ_four]
  by_cases hK : K = 0
  · simp [hK]
  field_simp
  ring

/-! ## The full matter density of (A) on the jet -/

/-- a first-order jet of (inverse metric, clock, P, lambda) at one point (second derivatives of the clock kept, since
the acceleration A uses them). dG c a b = d_c G^ab, T2 a b = d_a d_b T, dP b c = d_b P_c. -/
structure Jet where
  G : M4
  dG : Fin 4 → M4
  T1 : Fin 4 → ℝ
  T2 : M4
  P : Fin 4 → ℝ
  dP : M4
  lam : ℝ

namespace Jet
/-- d_c g_ab = -g_ad d_cG^de g_eb. -/
def dgl (j : Jet) (c a b : Fin 4) : ℝ := -∑ d, ∑ e, gl j.G a d * j.dG c d e * gl j.G e b
/-- Gamma^a_bc = G^ad (d_b g_dc + d_c g_db - d_d g_bc)/2. -/
def Gm (j : Jet) (a b c : Fin 4) : ℝ := ∑ d, j.G a d * (j.dgl b d c + j.dgl c d b - j.dgl d b c) / 2
def Q (j : Jet) : ℝ := Qf j.G j.T1
def nl (j : Jet) (a : Fin 4) : ℝ := -j.T1 a / j.Q
def nu (j : Jet) (a : Fin 4) : ℝ := ∑ b, j.G a b * j.nl b
/-- d_aQ from the jets. -/
def dQ (j : Jet) (a : Fin 4) : ℝ :=
  -(∑ c, ∑ d, j.dG a c d * j.T1 c * j.T1 d + ∑ c, ∑ d, j.G c d * (j.T2 a c * j.T1 d + j.T1 c * j.T2 a d)) /
    (2 * j.Q)
/-- d_a n_b. -/
def dnl (j : Jet) (a b : Fin 4) : ℝ := -j.T2 a b / j.Q + j.T1 b * j.dQ a / j.Q ^ 2
/-- A_m = n^a (d_a n_m - Gamma^c_am n_c). -/
def A (j : Jet) (m : Fin 4) : ℝ := ∑ a, j.nu a * (j.dnl a m - ∑ c, j.Gm c a m * j.nl c)
/-- Pi = G^bc (d_bP_c - Gamma^d_bc P_d) - G^bc P_b A_c. -/
def Pi (j : Jet) : ℝ :=
  (∑ b, ∑ c, j.G b c * (j.dP b c - ∑ d, j.Gm d b c * j.P d)) - ∑ b, ∑ c, j.G b c * j.P b * j.A c
/-- |P| = sqrt(G^ab P_a P_b). -/
def Pn (j : Jet) : ℝ := Real.sqrt (∑ a, ∑ b, j.G a b * j.P a * j.P b)

lemma A_P (j : Jet) (p : Fin 4 → ℝ) : ({ j with P := p }).A = j.A := rfl
lemma Gm_P (j : Jet) (p : Fin 4 → ℝ) : ({ j with P := p }).Gm = j.Gm := rfl
lemma nu_P (j : Jet) (p : Fin 4 → ℝ) : ({ j with P := p }).nu = j.nu := rfl
lemma A_dP (j : Jet) (q : M4) : ({ j with dP := q }).A = j.A := rfl
lemma Gm_dP (j : Jet) (q : M4) : ({ j with dP := q }).Gm = j.Gm := rfl
lemma nu_dP (j : Jet) (q : M4) : ({ j with dP := q }).nu = j.nu := rfl
end Jet

/-- the matter density of (A): sqrt(-g)[mu^2 (Q-1)^2/(2K) + P.A - W(K|P|) - gam F(Pi) + lambda n.P]. -/
def Ldens (mu gam K : ℝ) (W F : ℝ → ℝ) (j : Jet) : ℝ :=
  Sg j.G * (mu ^ 2 * (j.Q - 1) ^ 2 / (2 * K) + ∑ a, ∑ b, j.G a b * j.P a * j.A b - W (K * j.Pn) -
    gam * F j.Pi + j.lam * ∑ a, j.nu a * j.P a)

lemma Ldens_P0 (mu gam K : ℝ) (W F : ℝ → ℝ) (j : Jet) (hP : j.P = 0) (hdP : j.dP = 0) :
    Ldens mu gam K W F j = Lmu mu K j.G j.T1 + Sg j.G * (-W 0 - gam * F 0) := by
  simp [Ldens, Jet.Pi, Jet.Pn, Lmu, Jet.Q, hP, hdP]; ring

/-- the matter stress coefficient (the metric variation's integrand). -/
def Tm (mu gam K : ℝ) (W F : ℝ → ℝ) (j : Jet) (m n : Fin 4) : ℝ :=
  -(mu ^ 2 * (j.Q - 1) * j.T1 m * j.T1 n / (2 * K * j.Q)) -
    (1 / 2) * gl j.G n m * (mu ^ 2 * (j.Q - 1) ^ 2 / (2 * K) - W 0 - gam * F 0)

section slots
variable (mu gam K : ℝ) (W F : ℝ → ℝ) (j : Jet)

/-- metric slot (G^mn), at P = 0. -/
theorem var_G (hP : j.P = 0) (hdP : j.dP = 0) (hd : det4 j.G < 0)
    (hq : 0 < -∑ a, ∑ b, j.G a b * j.T1 a * j.T1 b) (E : M4) :
    HasDerivAt (fun ε => Ldens mu gam K W F { j with G := lineM j.G E ε })
      (Sg j.G * ∑ m, ∑ n, E m n * Tm mu gam K W F j m n) 0 := by
  have h := (mu_metric_var mu K j.G E j.T1 hd hq).add ((Sg_line j.G E hd).mul_const (-W 0 - gam * F 0))
  refine (h.congr_of_eventuallyEq (Filter.Eventually.of_forall fun ε => ?_)).congr_deriv ?_
  · exact Ldens_P0 mu gam K W F _ hP hdP
  · simp only [Tm, Jet.Q, Fin.sum_univ_four]; ring

/-- d_c G^ab slot: zero at P = 0. -/
theorem var_dG (hP : j.P = 0) (hdP : j.dP = 0) (c : Fin 4) (E : M4) :
    HasDerivAt (fun ε => Ldens mu gam K W F { j with dG := fun c' a b => j.dG c' a b + ε * (if c' = c then E a b else 0) })
      0 0 := by
  refine (hasDerivAt_const (0:ℝ) (Lmu mu K j.G j.T1 + Sg j.G * (-W 0 - gam * F 0))).congr_of_eventuallyEq
    (Filter.Eventually.of_forall fun ε => ?_)
  exact Ldens_P0 mu gam K W F _ hP hdP

/-- clock slot d_mT, at P = 0. -/
theorem var_T1 (hP : j.P = 0) (hdP : j.dP = 0) (hq : 0 < -∑ a, ∑ b, j.G a b * j.T1 a * j.T1 b) (m : Fin 4) :
    HasDerivAt (fun ε => Ldens mu gam K W F { j with T1 := lineV j.T1 m ε })
      (-(Sg j.G * (mu ^ 2 / K) * ((j.Q - 1) / j.Q) * ∑ n, (j.G m n + j.G n m) / 2 * j.T1 n)) 0 := by
  have h := (mu_clock_var mu K j.G j.T1 m hq).add_const (Sg j.G * (-W 0 - gam * F 0))
  refine (h.congr_of_eventuallyEq (Filter.Eventually.of_forall fun ε => ?_)).congr_deriv ?_
  · exact Ldens_P0 mu gam K W F _ hP hdP
  · simp [Jet.Q]

/-- clock second-derivative slot d_a d_bT: zero at P = 0. -/
theorem var_T2 (hP : j.P = 0) (hdP : j.dP = 0) (a b : Fin 4) :
    HasDerivAt (fun ε => Ldens mu gam K W F
      { j with T2 := fun a' b' => j.T2 a' b' + ε * (if a' = a ∧ b' = b then 1 else 0) }) 0 0 := by
  refine (hasDerivAt_const (0:ℝ) (Lmu mu K j.G j.T1 + Sg j.G * (-W 0 - gam * F 0))).congr_of_eventuallyEq
    (Filter.Eventually.of_forall fun ε => ?_)
  exact Ldens_P0 mu gam K W F _ hP hdP

/-- multiplier slot: zero at P = 0. -/
theorem var_lam (hP : j.P = 0) (hdP : j.dP = 0) :
    HasDerivAt (fun ε => Ldens mu gam K W F { j with lam := j.lam + ε }) 0 0 := by
  refine (hasDerivAt_const (0:ℝ) (Lmu mu K j.G j.T1 + Sg j.G * (-W 0 - gam * F 0))).congr_of_eventuallyEq
    (Filter.Eventually.of_forall fun ε => ?_)
  exact Ldens_P0 mu gam K W F _ hP hdP

end slots

/-- W(k|e|) has zero derivative at 0 when W'(0) = 0 (|P| is not differentiable at P = 0). -/
lemma W_abs {W : ℝ → ℝ} (hW : HasDerivAt W 0 0) (k : ℝ) : HasDerivAt (fun ε => W (k * |ε|)) 0 0 := by
  rw [hasDerivAt_iff_isLittleO_nhds_zero] at hW ⊢
  have ht : Filter.Tendsto (fun ε : ℝ => k * |ε|) (nhds 0) (nhds 0) := by
    have : Continuous (fun ε : ℝ => k * |ε|) := by fun_prop
    simpa using this.tendsto 0
  have h1 := hW.comp_tendsto ht
  simp only [zero_add, smul_zero, sub_zero, Function.comp_def] at h1 ⊢
  have hb : (fun ε : ℝ => k * |ε|) =O[nhds 0] (fun ε : ℝ => ε) :=
    Asymptotics.IsBigO.of_bound |k| (Filter.Eventually.of_forall fun ε => by simp [abs_mul, Real.norm_eq_abs])
  simpa using h1.trans_isBigO hb

lemma W_sqrt {W : ℝ → ℝ} (hW : HasDerivAt W 0 0) (K c : ℝ) :
    HasDerivAt (fun ε => W (K * Real.sqrt (ε ^ 2 * c))) 0 0 := by
  refine (W_abs hW (K * Real.sqrt c)).congr_of_eventuallyEq (Filter.Eventually.of_forall fun ε => ?_)
  simp only
  rw [Real.sqrt_mul (sq_nonneg ε), Real.sqrt_sq_eq_abs]; ring_nf

/-- the P_c line and the dP_bc line. -/
def jP (j : Jet) (c : Fin 4) (ε : ℝ) : Jet := { j with P := fun d => ε * (if d = c then 1 else 0) }
def jdP (j : Jet) (b c : Fin 4) (ε : ℝ) : Jet := { j with dP := fun b' c' => ε * (if b' = b ∧ c' = c then 1 else 0) }
/-- dPi/dP_c = -(G^ab Gamma^c_ab) - G^cb A_b. -/
def piC (j : Jet) (c : Fin 4) : ℝ := -(∑ a, ∑ b, j.G a b * j.Gm c a b) - ∑ b, j.G c b * j.A b

lemma Pi_jP (j : Jet) (hdP : j.dP = 0) (c : Fin 4) (ε : ℝ) : (jP j c ε).Pi = ε * piC j c := by
  simp only [jP, Jet.Pi, Jet.Gm_P, Jet.A_P]
  simp only [hdP, Pi.zero_apply]
  fin_cases c <;> simp [Fin.sum_univ_four, piC] <;> ring
lemma Pn_jP (j : Jet) (c : Fin 4) (ε : ℝ) : (jP j c ε).Pn = Real.sqrt (ε ^ 2 * j.G c c) := by
  simp only [jP, Jet.Pn]
  congr 1
  fin_cases c <;> simp [Fin.sum_univ_four] <;> ring
lemma PA_jP (j : Jet) (c : Fin 4) (ε : ℝ) :
    ∑ a, ∑ b, (jP j c ε).G a b * (jP j c ε).P a * (jP j c ε).A b = ε * ∑ b, j.G c b * j.A b := by
  simp only [jP, Jet.A_P]
  fin_cases c <;> simp [Fin.sum_univ_four] <;> ring
lemma nP_jP (j : Jet) (c : Fin 4) (ε : ℝ) : ∑ a, (jP j c ε).nu a * (jP j c ε).P a = ε * j.nu c := by
  simp only [jP, Jet.nu_P]
  fin_cases c <;> simp [Fin.sum_univ_four] <;> ring

/-- P slot, at P = 0: dL/dP_c = sqrt(-g)[G^cb A_b + lambda n^c + gam F'(0) (G^ab Gamma^c_ab + G^cb A_b)]. -/
theorem var_P (mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (hW : HasDerivAt W 0 0) (hF : HasDerivAt F dF0 0)
    (j : Jet) (hP : j.P = 0) (hdP : j.dP = 0) (c : Fin 4) :
    HasDerivAt (fun ε => Ldens mu gam K W F (jP j c ε))
      (Sg j.G * (∑ b, j.G c b * j.A b + j.lam * j.nu c +
        gam * dF0 * ((∑ a, ∑ b, j.G a b * j.Gm c a b) + ∑ b, j.G c b * j.A b))) 0 := by
  have hfun : ∀ ε, Ldens mu gam K W F (jP j c ε) = Sg j.G * (mu ^ 2 * (Qf j.G j.T1 - 1) ^ 2 / (2 * K) +
      ε * (∑ b, j.G c b * j.A b) - W (K * Real.sqrt (ε ^ 2 * j.G c c)) - gam * F (ε * piC j c) +
        j.lam * (ε * j.nu c)) := by
    intro ε
    unfold Ldens
    rw [PA_jP, Pn_jP, Pi_jP j hdP, nP_jP]
    rfl
  have hFc : HasDerivAt (fun ε => F (ε * piC j c)) (dF0 * (1 * piC j c)) 0 :=
    (by simpa using hF : HasDerivAt F dF0 ((0:ℝ) * piC j c)).comp (0:ℝ) ((hasDerivAt_id' 0).mul_const (piC j c))
  have h := (((((hasDerivAt_const (0:ℝ) (mu ^ 2 * (Qf j.G j.T1 - 1) ^ 2 / (2 * K))).add
    ((hasDerivAt_id' 0).mul_const (∑ b, j.G c b * j.A b))).sub (W_sqrt hW K (j.G c c))).sub
      (hFc.const_mul gam)).add (((hasDerivAt_id' 0).mul_const (j.nu c)).const_mul j.lam)).const_mul (Sg j.G)
  refine (h.congr_of_eventuallyEq (Filter.Eventually.of_forall fun ε => hfun ε)).congr_deriv ?_
  simp only [piC]; ring

lemma Pi_jdP (j : Jet) (hP : j.P = 0) (b c : Fin 4) (ε : ℝ) : (jdP j b c ε).Pi = ε * j.G b c := by
  simp only [jdP, Jet.Pi, hP, Pi.zero_apply]
  fin_cases b <;> fin_cases c <;> simp [Fin.sum_univ_four] <;> ring
lemma Pn_jdP (j : Jet) (hP : j.P = 0) (b c : Fin 4) (ε : ℝ) : (jdP j b c ε).Pn = 0 := by
  simp [jdP, Jet.Pn, hP]

/-- dP slot, at P = 0: dL/d(d_bP_c) = -gam sqrt(-g) F'(0) G^bc. -/
theorem var_dP (mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (hF : HasDerivAt F dF0 0)
    (j : Jet) (hP : j.P = 0) (b c : Fin 4) :
    HasDerivAt (fun ε => Ldens mu gam K W F (jdP j b c ε)) (-(gam * Sg j.G * dF0 * j.G b c)) 0 := by
  have hfun : ∀ ε, Ldens mu gam K W F (jdP j b c ε) = Sg j.G * (mu ^ 2 * (Qf j.G j.T1 - 1) ^ 2 / (2 * K) -
      W (K * 0) - gam * F (ε * j.G b c)) := by
    intro ε
    unfold Ldens
    rw [Pn_jdP j hP, Pi_jdP j hP]
    simp [jdP, hP, Jet.Q]
  have hFc : HasDerivAt (fun ε => F (ε * j.G b c)) (dF0 * (1 * j.G b c)) 0 :=
    (by simpa using hF : HasDerivAt F dF0 ((0:ℝ) * j.G b c)).comp (0:ℝ) ((hasDerivAt_id' 0).mul_const (j.G b c))
  have h := (((hasDerivAt_const (0:ℝ) (mu ^ 2 * (Qf j.G j.T1 - 1) ^ 2 / (2 * K) - W (K * 0))).sub
    (hFc.const_mul gam))).const_mul (Sg j.G)
  refine (h.congr_of_eventuallyEq (Filter.Eventually.of_forall fun ε => hfun ε)).congr_deriv ?_
  ring

/-! ## The Painleve-Gullstrand SdS chart: background jet and Euler-Lagrange operators -/

def dgir (v v1 v2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![(0:ℝ), v1 r, (0:ℝ), (0:ℝ)], ![v1 r, ((-2:ℝ) * v r * v1 r), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), ((-2:ℝ) * ((r ^ 3)⁻¹)), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-2:ℝ) * ((Real.sin θ ^ 2)⁻¹) * ((r ^ 3)⁻¹))]]
def dgit (v v1 v2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-2:ℝ) * Real.cos θ * ((Real.sin θ ^ 3)⁻¹) * ((r ^ 2)⁻¹))]]
/-- r^2 sin(theta) G^ab and its r, theta derivatives (sympy; each proved). -/
def sgcf (v v1 v2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![((-1:ℝ) * Real.sin θ * (r ^ 2)), (Real.sin θ * v r * (r ^ 2)), (0:ℝ), (0:ℝ)], ![(Real.sin θ * v r * (r ^ 2)), ((-1:ℝ) * Real.sin θ * (r ^ 2) * ((1:ℝ) + v r) * ((-1:ℝ) + v r)), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), Real.sin θ, (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((Real.sin θ)⁻¹)]]
def sgr (v v1 v2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![((-2:ℝ) * Real.sin θ * r), (Real.sin θ * r * (((2:ℝ) * v r) + (r * v1 r))), (0:ℝ), (0:ℝ)], ![(Real.sin θ * r * (((2:ℝ) * v r) + (r * v1 r))), ((-2:ℝ) * Real.sin θ * r * ((-1:ℝ) + (v r ^ 2) + (r * v r * v1 r))), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), (0:ℝ)]]
def sgt (v v1 v2 : ℝ → ℝ) (r θ : ℝ) : Fin 4 → Fin 4 → ℝ := ![![((-1:ℝ) * Real.cos θ * (r ^ 2)), (Real.cos θ * v r * (r ^ 2)), (0:ℝ), (0:ℝ)], ![(Real.cos θ * v r * (r ^ 2)), ((-1:ℝ) * Real.cos θ * (r ^ 2) * ((1:ℝ) + v r) * ((-1:ℝ) + v r)), (0:ℝ), (0:ℝ)], ![(0:ℝ), (0:ℝ), Real.cos θ, (0:ℝ)], ![(0:ℝ), (0:ℝ), (0:ℝ), ((-1:ℝ) * Real.cos θ * ((Real.sin θ ^ 2)⁻¹))]]

/-- A6 chart domain: radius in U, sin theta > 0. -/
def D6 (U : Set ℝ) : Set X := {y | y 1 ∈ U ∧ 0 < Real.sin (y 2)}

lemma isOpen_D6 {U : Set ℝ} (hU : IsOpen U) : IsOpen (D6 U) :=
  (hU.preimage (continuous_apply 1)).inter (isOpen_lt continuous_const (Real.continuous_sin.comp (continuous_apply 2)))

lemma D6_sub {U : Set ℝ} {y : X} (hy : y ∈ D6 U) : y ∈ D U := ⟨hy.1, hy.2.ne'⟩

lemma gi_eq (v : ℝ → ℝ) (a b : Fin 4) : gi v a b = fun y => (fun r θ => gicf v v v r θ a b) (y 1) (y 2) := rfl

lemma pd_gi1 {v v1 : ℝ → ℝ} {x : X} (hv : HasDerivAt v (v1 (x 1)) (x 1)) (hr : x 1 ≠ 0)
    (hs : Real.sin (x 2) ≠ 0) (v2 : ℝ → ℝ) (a b : Fin 4) :
    pd 1 (gi v a b) x = dgir v v1 v2 (x 1) (x 2) a b := by
  refine (pd1 (fun r θ => gicf v v v r θ a b) x).trans ?_
  have h2 : x 1 ^ 2 ≠ 0 := pow_ne_zero 2 hr
  have h3 : x 1 ^ 2 * Real.sin (x 2) ^ 2 ≠ 0 := mul_ne_zero h2 (pow_ne_zero 2 hs)
  fin_cases a <;> fin_cases b <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, gicf, dgir, Matrix.cons_val] <;>
    first | (simp; done) | hd_close
lemma pd_gi2 {v : ℝ → ℝ} {x : X} (hr : x 1 ≠ 0) (hs : Real.sin (x 2) ≠ 0) (v1 v2 : ℝ → ℝ) (a b : Fin 4) :
    pd 2 (gi v a b) x = dgit v v1 v2 (x 1) (x 2) a b := by
  refine (pd2 (fun r θ => gicf v v v r θ a b) x).trans ?_
  have h2 : x 1 ^ 2 ≠ 0 := pow_ne_zero 2 hr
  have h3 : x 1 ^ 2 * Real.sin (x 2) ^ 2 ≠ 0 := mul_ne_zero h2 (pow_ne_zero 2 hs)
  have h4 : Real.sin (x 2) ^ 2 ≠ 0 := pow_ne_zero 2 hs
  fin_cases a <;> fin_cases b <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, gicf, dgit, Matrix.cons_val] <;>
    first | (simp; done) | hd_close
lemma pd_gi0 (v : ℝ → ℝ) (x : X) (a b : Fin 4) : pd 0 (gi v a b) x = 0 := pd0 (fun r θ => gicf v v v r θ a b) x
lemma pd_gi3 (v : ℝ → ℝ) (x : X) (a b : Fin 4) : pd 3 (gi v a b) x = 0 := pd3 (fun r θ => gicf v v v r θ a b) x

/-- the background jet of the stealth hole at a chart point (P = 0, lambda = 0). -/
def j0 (v : ℝ → ℝ) (x : X) : Jet where
  G := fun a b => gi v a b x
  dG := fun c a b => pd c (gi v a b) x
  T1 := fun a => pd a Tc x
  T2 := fun a b => pd a (fun y => pd b Tc y) x
  P := 0
  dP := 0
  lam := 0

lemma T2_j0 (v : ℝ → ℝ) (x : X) : (j0 v x).T2 = 0 := by
  funext a b
  have : (fun y => pd b Tc y) = fun _ => if b = 0 then (1:ℝ) else 0 := by funext y; exact pdT b y
  simp only [j0, this, pd_const, Pi.zero_apply]

lemma q_j0 (v : ℝ → ℝ) (x : X) : -∑ a, ∑ b, (j0 v x).G a b * (j0 v x).T1 a * (j0 v x).T1 b = 1 := by
  simp [j0, Fin.sum_univ_four, pdT, gi, gicf, Matrix.cons_val]

lemma Q_j0 (v : ℝ → ℝ) (x : X) : (j0 v x).Q = 1 := by
  simp only [Jet.Q, Qf, q_j0, Real.sqrt_one]

lemma det_j0 (v : ℝ → ℝ) (x : X) (hr : x 1 ≠ 0) (hs : Real.sin (x 2) ≠ 0) :
    det4 (j0 v x).G = -((x 1 ^ 2 * Real.sin (x 2))⁻¹) ^ 2 := by
  simp [det4, j0, gi, gicf, Matrix.cons_val]
  field_simp
  ring

lemma Sg_j0 (v : ℝ → ℝ) (x : X) (hr : x 1 ≠ 0) (hs : 0 < Real.sin (x 2)) :
    Sg (j0 v x).G = x 1 ^ 2 * Real.sin (x 2) := by
  have hp : 0 < x 1 ^ 2 * Real.sin (x 2) := mul_pos (by positivity) hs
  rw [Sg, det_j0 v x hr hs.ne', neg_neg, Real.sqrt_sq (inv_nonneg.mpr hp.le), inv_inv]

lemma gl_j0 (v : ℝ → ℝ) (x : X) (hr : x 1 ≠ 0) (hs : Real.sin (x 2) ≠ 0) (a b : Fin 4) :
    gl (j0 v x).G a b = g v a b x := by
  have hd := det_j0 v x hr hs
  simp only [gl, hd]
  fin_cases a <;> fin_cases b <;> simp [cof, j0, gi, gicf, g, gcf, Matrix.cons_val] <;> field_simp <;> ring

lemma dgl_j0 {v v1 : ℝ → ℝ} {x : X} (hv : HasDerivAt v (v1 (x 1)) (x 1)) (hr : x 1 ≠ 0)
    (hs : Real.sin (x 2) ≠ 0) (c a b : Fin 4) : (j0 v x).dgl c a b = pd c (g v a b) x := by
  have hgl := gl_j0 v x hr hs
  simp only [Jet.dgl, hgl]
  simp only [j0]
  fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, pd_gi0, pd_gi3, pd_g0, pd_g3, pd_gi1 hv hr hs v1,
      pd_g1 hv v1, pd_gi2 hr hs v1 v1, pd_g2 v v1 v1] <;>
    fin_cases a <;> fin_cases b <;>
    simp [Fin.sum_univ_four, g, gcf, dgir, dgit, dgr, dgt, Matrix.cons_val] <;> fs_close

lemma Gm_j0 {v v1 : ℝ → ℝ} {x : X} (hv : HasDerivAt v (v1 (x 1)) (x 1)) (hr : x 1 ≠ 0)
    (hs : Real.sin (x 2) ≠ 0) (a b c : Fin 4) : (j0 v x).Gm a b c = Gam v a b c x := by
  simp only [Jet.Gm, Gam, dgl_j0 hv hr hs]
  rfl

lemma nl_j0 (v : ℝ → ℝ) (x : X) (a : Fin 4) : (j0 v x).nl a = if a = 0 then -1 else 0 := by
  simp only [Jet.nl, Q_j0, div_one]; simp only [j0, pdT]; split_ifs <;> simp

lemma dnl_j0 (v : ℝ → ℝ) (x : X) (a b : Fin 4) : (j0 v x).dnl a b = 0 := by
  have hQ := Q_j0 v x
  have h0 : (j0 v x).dG a 0 0 = 0 := by
    simp only [j0]
    fin_cases a
    · exact pd_gi0 v x 0 0
    · exact (pd1 (fun r θ => gicf v v v r θ 0 0) x).trans (by simp [gicf, Matrix.cons_val])
    · exact (pd2 (fun r θ => gicf v v v r θ 0 0) x).trans (by simp [gicf, Matrix.cons_val])
    · exact pd_gi3 v x 0 0
  simp only [Jet.dnl, Jet.dQ, hQ, T2_j0, Pi.zero_apply]
  have hT : (j0 v x).T1 = fun a => if a = 0 then 1 else 0 := by funext a; simp [j0, pdT]
  simp only [hT, Fin.sum_univ_four]
  simp [h0]

/-- the background clock is in free fall (general v). -/
lemma A_j0 {v v1 : ℝ → ℝ} {U : Set ℝ} (hU0 : ∀ r ∈ U, r ≠ 0) (hv : ∀ r ∈ U, HasDerivAt v (v1 r) r)
    {x : X} (hx : x ∈ D U) (m : Fin 4) : (j0 v x).A m = 0 := by
  have GM := Gm_j0 (hv _ hx.1) (hU0 _ hx.1) hx.2
  have GC := Gam_cf (hv _ hx.1) (hU0 _ hx.1) hx.2 v1
  have h3 := hU0 _ hx.1
  have h4 := hx.2
  simp only [Jet.A, Jet.nu, dnl_j0, nl_j0, GM]
  simp only [j0]
  fin_cases m <;> simp [Fin.sum_univ_four, GC, Gcf, gi, gicf, Matrix.cons_val] <;> fs_close

/-- the chart identity d_b(sqrt(-g) G^bc) + sqrt(-g) G^ab Gamma^c_ab = 0. -/
theorem div_identity {v v1 v2 : ℝ → ℝ} {U : Set ℝ} (hU : IsOpen U) (hU0 : ∀ r ∈ U, r ≠ 0)
    (hv : ∀ r ∈ U, HasDerivAt v (v1 r) r) {x : X} (hx : x ∈ D6 U) (c : Fin 4) :
    (∑ b, pd b (fun y => Sg (j0 v y).G * gi v b c y) x) +
      Sg (j0 v x).G * ∑ a, ∑ b, gi v a b x * Gam v c a b x = 0 := by
  have hr := hU0 _ hx.1
  have hs := hx.2
  have hcong : ∀ b, ∀ y ∈ D6 U, Sg (j0 v y).G * gi v b c y = (fun r θ => sgcf v v v r θ b c) (y 1) (y 2) := by
    intro b y hy
    have := hU0 _ hy.1
    have := hy.2.ne'
    rw [Sg_j0 v y (hU0 _ hy.1) hy.2]
    fin_cases b <;> fin_cases c <;> simp [gi, gicf, sgcf, Matrix.cons_val] <;> fs_close
  have P0 : ∀ b, pd 0 (fun y => Sg (j0 v y).G * gi v b c y) x = 0 := fun b => by
    rw [pd_congr (isOpen_D6 hU) (hcong b) hx]; exact pd0 (fun r θ => sgcf v v v r θ b c) x
  have P3 : ∀ b, pd 3 (fun y => Sg (j0 v y).G * gi v b c y) x = 0 := fun b => by
    rw [pd_congr (isOpen_D6 hU) (hcong b) hx]; exact pd3 (fun r θ => sgcf v v v r θ b c) x
  have h1 := hv _ hx.1
  have hs' : Real.sin (x 2) ≠ 0 := hs.ne'
  have h2 : Real.sin (x 2) ^ 2 ≠ 0 := pow_ne_zero 2 hs'
  have P1 : ∀ b, pd 1 (fun y => Sg (j0 v y).G * gi v b c y) x = sgr v v1 v2 (x 1) (x 2) b c := fun b => by
    rw [pd_congr (isOpen_D6 hU) (hcong b) hx]
    refine (pd1 (fun r θ => sgcf v v v r θ b c) x).trans ?_
    fin_cases b <;> fin_cases c <;>
      simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, sgcf, sgr, Matrix.cons_val] <;>
      first | (simp; done) | hd_close
  have P2 : ∀ b, pd 2 (fun y => Sg (j0 v y).G * gi v b c y) x = sgt v v1 v2 (x 1) (x 2) b c := fun b => by
    rw [pd_congr (isOpen_D6 hU) (hcong b) hx]
    refine (pd2 (fun r θ => sgcf v v v r θ b c) x).trans ?_
    fin_cases b <;> fin_cases c <;>
      simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, sgcf, sgt, Matrix.cons_val] <;>
      first | (simp; done) | hd_close
  have GC := Gam_cf h1 hr hs' v2
  rw [Sg_j0 v x hr hs, Fin.sum_univ_four, P0, P1, P2, P3]
  fin_cases c <;> simp [Fin.sum_univ_four, GC, Gcf, gi, gicf, sgr, sgt, Matrix.cons_val] <;> fs_close

/-! ## Euler-Lagrange operators of the matter density, from the slot derivatives

For a jet slot phi with first-derivative slot d_c phi (and, for the clock, second-derivative slot d_a d_b T), the
first variation of int L_m is int [E_phi delta-phi] plus the dropped total derivatives
  d_c (dL/d(d_c phi) delta-phi)                                   (first-derivative slots),
  d_a (dL/d(d_a d_b T) d_b delta-T - d_b(dL/d(d_a d_b T)) delta-T)   (the clock's second-derivative slot),
with E_phi = dL/dphi - d_c dL/d(d_c phi) + d_a d_b dL/d(d_a d_b phi). The operators below are exactly these, with every
dL/d(slot) a Mathlib `deriv` along the slot line of the explicit density. -/

/-- unit direction in the (m, n) entry. -/
def eM (m n : Fin 4) : M4 := fun a b => if a = m ∧ b = n then 1 else 0
/-- slot lines (record updates of the jet). -/
def jG (j : Jet) (E : M4) (ε : ℝ) : Jet := { j with G := lineM j.G E ε }
def jdG (j : Jet) (c : Fin 4) (E : M4) (ε : ℝ) : Jet :=
  { j with dG := fun c' a b => j.dG c' a b + ε * (if c' = c then E a b else 0) }
def jT1 (j : Jet) (m : Fin 4) (ε : ℝ) : Jet := { j with T1 := lineV j.T1 m ε }
def jT2 (j : Jet) (a b : Fin 4) (ε : ℝ) : Jet :=
  { j with T2 := fun a' b' => j.T2 a' b' + ε * (if a' = a ∧ b' = b then 1 else 0) }
def jlam (j : Jet) (ε : ℝ) : Jet := { j with lam := j.lam + ε }

section EL
variable (mu gam K : ℝ) (W F : ℝ → ℝ) (v : ℝ → ℝ)

/-- metric (G^mn) equation of the matter part. -/
def ELg (m n : Fin 4) (x : X) : ℝ :=
  deriv (fun ε => Ldens mu gam K W F (jG (j0 v x) (eM m n) ε)) 0 -
    ∑ c, pd c (fun y => deriv (fun ε => Ldens mu gam K W F (jdG (j0 v y) c (eM m n) ε)) 0) x
/-- clock equation (no undifferentiated T in L_m). -/
def ELT (x : X) : ℝ :=
  -(∑ m, pd m (fun y => deriv (fun ε => Ldens mu gam K W F (jT1 (j0 v y) m ε)) 0) x) +
    ∑ a, ∑ b, pd a (fun z => pd b (fun y => deriv (fun ε => Ldens mu gam K W F (jT2 (j0 v y) a b ε)) 0) z) x
/-- P_c equation. -/
def ELP (c : Fin 4) (x : X) : ℝ :=
  deriv (fun ε => Ldens mu gam K W F (jP (j0 v x) c ε)) 0 -
    ∑ b, pd b (fun y => deriv (fun ε => Ldens mu gam K W F (jdP (j0 v y) b c ε)) 0) x
/-- multiplier equation. -/
def ELlam (x : X) : ℝ := deriv (fun ε => Ldens mu gam K W F (jlam (j0 v x) ε)) 0

end EL

lemma pd_const_mul (k : ℝ) (f : X → ℝ) (i : Fin 4) (x : X) : pd i (fun y => k * f y) x = k * pd i f x := by
  unfold pd; simp only [deriv_const_mul_field']

section sds
variable {s M Lam : ℝ}

lemma det_neg {x : X} (hx : x ∈ D6 (US M Lam)) (v : ℝ → ℝ) : det4 (j0 v x).G < 0 := by
  rw [det_j0 v x (US_ne hx.1) hx.2.ne']
  have : 0 < (x 1 ^ 2 * Real.sin (x 2))⁻¹ := inv_pos.mpr (mul_pos (by have := US_ne hx.1; positivity) hx.2)
  nlinarith [pow_pos this 2]

/-- metric equation of the matter part on the chart: (1/2) sqrt(-g) g_nm (W(0) + gam F(0)). -/
theorem ELg_value (mu gam K : ℝ) (W F : ℝ → ℝ) {x : X} (hx : x ∈ D6 (US M Lam)) (m n : Fin 4) :
    ELg mu gam K W F (vS s M Lam) m n x = (1 / 2) * Sg (j0 (vS s M Lam) x).G * g (vS s M Lam) n m x * (W 0 + gam * F 0) := by
  have hdG : ∀ c, (fun y => deriv (fun ε => Ldens mu gam K W F (jdG (j0 (vS s M Lam) y) c (eM m n) ε)) 0) =
      fun _ => 0 := fun c => by
    funext y; exact (var_dG mu gam K W F (j0 (vS s M Lam) y) rfl rfl c (eM m n)).deriv
  have hq : 0 < -∑ a, ∑ b, (j0 (vS s M Lam) x).G a b * (j0 (vS s M Lam) x).T1 a * (j0 (vS s M Lam) x).T1 b := by
    rw [q_j0]; norm_num
  have h : deriv (fun ε => Ldens mu gam K W F (jG (j0 (vS s M Lam) x) (eM m n) ε)) 0 = _ :=
    (var_G mu gam K W F (j0 (vS s M Lam) x) rfl rfl (det_neg hx _) hq (eM m n)).deriv
  simp only [ELg, h, hdG, pd_const, Finset.sum_const_zero, sub_zero]
  have hgl := gl_j0 (vS s M Lam) x (US_ne hx.1) hx.2.ne'
  fin_cases m <;> fin_cases n <;> simp [Fin.sum_univ_four, eM, Tm, Q_j0, hgl] <;> ring

theorem ELT_zero (mu gam K : ℝ) (W F : ℝ → ℝ) (x : X) : ELT mu gam K W F (vS s M Lam) x = 0 := by
  have h1 : ∀ m, (fun y => deriv (fun ε => Ldens mu gam K W F (jT1 (j0 (vS s M Lam) y) m ε)) 0) = fun _ => 0 :=
    fun m => by
    funext y
    have hq : 0 < -∑ a, ∑ b, (j0 (vS s M Lam) y).G a b * (j0 (vS s M Lam) y).T1 a * (j0 (vS s M Lam) y).T1 b := by
      rw [q_j0]; norm_num
    have := (var_T1 mu gam K W F (j0 (vS s M Lam) y) rfl rfl hq m).deriv
    rw [Q_j0] at this; simpa [jT1] using this
  have h2 : ∀ a b, (fun z => pd b (fun y => deriv (fun ε => Ldens mu gam K W F (jT2 (j0 (vS s M Lam) y) a b ε)) 0) z)
      = fun _ => 0 := fun a b => by
    funext z
    have : (fun y => deriv (fun ε => Ldens mu gam K W F (jT2 (j0 (vS s M Lam) y) a b ε)) 0) = fun _ => 0 := by
      funext y; exact (var_T2 mu gam K W F (j0 (vS s M Lam) y) rfl rfl a b).deriv
    rw [this, pd_const]
  simp only [ELT, h1, h2, pd_const, Finset.sum_const_zero, neg_zero, add_zero]

theorem ELP_zero (mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (hW : HasDerivAt W 0 0) (hF : HasDerivAt F dF0 0)
    (hs : s ^ 2 = 1) {x : X} (hx : x ∈ D6 (US M Lam)) (c : Fin 4) : ELP mu gam K W F (vS s M Lam) c x = 0 := by
  have hdP : ∀ b, (fun y => deriv (fun ε => Ldens mu gam K W F (jdP (j0 (vS s M Lam) y) b c ε)) 0) =
      fun y => -(gam * dF0) * (Sg (j0 (vS s M Lam) y).G * gi (vS s M Lam) b c y) := fun b => by
    funext y; rw [(var_dP mu gam K W F dF0 hF (j0 (vS s M Lam) y) rfl b c).deriv]; simp only [j0]; ring
  have hP := (var_P mu gam K W F dF0 hW hF (j0 (vS s M Lam) x) rfl rfl c).deriv
  have hA := A_j0 (fun r hr => US_ne hr) (fun r hr => v_hasDeriv (s := s) hr) (D6_sub hx)
  have GM := Gm_j0 (v_hasDeriv (s := s) hx.1) (US_ne hx.1) hx.2.ne'
  have hdiv := div_identity (v2 := v2S s M Lam) isOpen_US (fun r hr => US_ne hr) (fun r hr => v_hasDeriv (s := s) hr) hx c
  simp only [ELP, hP, hdP, pd_const_mul, hA, GM]
  simp only [j0, mul_zero, Finset.sum_const_zero, zero_add, add_zero, zero_mul] at hdiv ⊢
  rw [← Finset.mul_sum]
  linear_combination (gam * dF0) * hdiv

theorem ELlam_zero (mu gam K : ℝ) (W F : ℝ → ℝ) (x : X) : ELlam mu gam K W F (vS s M Lam) x = 0 :=
  (var_lam mu gam K W F (j0 (vS s M Lam) x) rfl rfl).deriv

/-- **The one remaining premise: Hilbert's variation (literature).** The metric Euler-Lagrange expression of
sqrt(-g)(R - 2 Lam)/(4K) with respect to G^mn is sqrt(-g)(G_mn + Lam g_mn)/(4K). Locator (BHS1 A8): S. M. Carroll,
arXiv:gr-qc/9712019v1, ch. 4, eqs. (4.66)-(4.67), pp. 114-116 (the Lambda term by (4.65) = `Sg_line`); the integrated
form with the boundary term dropped is `BHS1H.A7.HilbertIntegrated`. `ELgrav` is that expression on the
chart (Lean has no variational calculus for curvature, so it enters only through this statement). -/
def HilbertVariation (s M Lam K : ℝ) (ELgrav : Fin 4 → Fin 4 → X → ℝ) : Prop :=
  ∀ x ∈ D6 (US M Lam), ∀ m n, ELgrav m n x = Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K)

/-- (A)'s Euler-Lagrange equations on the stealth configuration: gravity + matter metric equation, clock, P, lambda. -/
def SolvesA (s M Lam mu gam K : ℝ) (W F : ℝ → ℝ) (ELgrav : Fin 4 → Fin 4 → X → ℝ) : Prop :=
  ∀ x ∈ D6 (US M Lam), (∀ m n, ELgrav m n x + ELg mu gam K W F (vS s M Lam) m n x = 0) ∧
    ELT mu gam K W F (vS s M Lam) x = 0 ∧ (∀ c, ELP mu gam K W F (vS s M Lam) c x = 0) ∧
      ELlam mu gam K W F (vS s M Lam) x = 0

/-- **A6 main theorem.** Under Hilbert's variation alone, the PG Schwarzschild-de Sitter stealth hole (Q = 1, P = 0,
lambda = 0) solves every Euler-Lagrange equation of (A), for every s = +-1, M, Lam, mu, gam (every L*), K, and every
W, F with W(0) = W'(0) = 0, F(0) = 0 (F'(0) arbitrary). -/
theorem stealth_solves_A_hilbert (hs : s ^ 2 = 1) (mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ)
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0)
    (ELgrav : Fin 4 → Fin 4 → X → ℝ) (hH : HilbertVariation s M Lam K ELgrav) :
    SolvesA s M Lam mu gam K W F ELgrav := by
  intro x hx
  refine ⟨fun m n => ?_, ELT_zero mu gam K W F x, fun c => ELP_zero mu gam K W F dF0 hW hF hs hx c,
    ELlam_zero mu gam K W F x⟩
  rw [hH x hx m n, sds_einstein hs (D6_sub hx) m n, ELg_value mu gam K W F hx m n, hW0, hF0]
  ring

end sds
end
end BHS1H.A6
