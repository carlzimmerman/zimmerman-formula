import BHS1.Reduced
/-! BHS1 A4 MUTATE twin: each statement below is FALSE and must fail to compile (exit 1).
(M-a) F 0 = 3/7 != 0 (A3's mutant): the honest script cannot reduce F(Pi) at P = 0, and EL_A = -gam (3/7) r^2 != 0.
(M-b) wrong f: background built with Lambda' = 3 Lambda / 2 (f = 1 - 2M/r - Lambda r^2 / 2) against action Lambda.
(M-c) wrong f in slot B (same mutant). -/
open BHS1.A4

theorem mutA (K Lam M mu gam s : ℝ) (W F : ℝ → ℝ) (hK : K ≠ 0) (hs : s ^ 2 = 1) (hW0 : W 0 = 0)
    (hF0 : F 0 = 3 / 7) (r : ℝ) (hr : Dom M Lam r) :
    EL_A K Lam mu gam W F (A0 M Lam) (B0 M Lam) (H0 M Lam s) P0 r = 0 := by
  unfold EL_A
  simp only [deriv_P0, P0, ell_p0 K Lam mu gam W F hW0 hF0, deriv_const, sub_zero]
  rw [(ell0_da K Lam mu r _ _ _ _ (Q_bg M Lam s r hs hr)).deriv, (B0_hasDeriv M Lam r hr).deriv]

theorem mutB (K Lam M mu gam s : ℝ) (W F : ℝ → ℝ) (hK : K ≠ 0) (hs : s ^ 2 = 1) (hW0 : W 0 = 0)
    (hF0 : F 0 = 0) (r : ℝ) (hr : Dom M (3 * Lam / 2) r) :
    EL_A K Lam mu gam W F (A0 M (3 * Lam / 2)) (B0 M (3 * Lam / 2)) (H0 M (3 * Lam / 2) s) P0 r = 0 := by
  unfold EL_A
  simp only [deriv_P0, P0, ell_p0 K Lam mu gam W F hW0 hF0, deriv_const, sub_zero]
  rw [(ell0_da K Lam mu r _ _ _ _ (Q_bg M _ s r hs hr)).deriv, (B0_hasDeriv M _ r hr).deriv]
  rw [show Real.exp (A0 M (3 * Lam / 2) r + B0 M (3 * Lam / 2) r) = 1 from exp_ab M _ r hr]
  unfold L1
  rw [show Real.exp (A0 M (3 * Lam / 2) r - B0 M (3 * Lam / 2) r) = f M (3 * Lam / 2) r from exp_amb M _ r hr,
    exp_2b M _ r hr]
  have hh := hamiltonian_A4 M (3 * Lam / 2) r hr.1.ne'
  have hf := hr.2.1.ne'
  unfold B1
  field_simp
  linear_combination hh

theorem mutC (K Lam M mu gam s : ℝ) (W F : ℝ → ℝ) (hK : K ≠ 0) (hs : s ^ 2 = 1) (hW0 : W 0 = 0)
    (hF0 : F 0 = 0) (r : ℝ) (hr : Dom M (3 * Lam / 2) r) :
    EL_B K Lam mu gam W F (A0 M (3 * Lam / 2)) (B0 M (3 * Lam / 2)) (H0 M (3 * Lam / 2) s) P0 r = 0 := by
  have := EL_B_stealth K (3 * Lam / 2) M mu gam s W F hK hs hW0 hF0 r hr
  exact this
