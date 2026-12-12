import SRA1_Static

/-!
# SRA1 twin T1: `Ldens_static` written out without `lmat`, coupling term as frozen (control)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
-/

noncomputable section
namespace SRA1
open BHS1.A5 BHS1.A6 HIL1 MeasureTheory
open scoped ContDiff

variable {U : Set ℝ} {N B p : ℝ → ℝ} {lam : X → ℝ}

theorem Ldens_static_T1 (hS : SData U N B) {x : X} (hx : x ∈ D6 U) (mu gam K : ℝ) (W F : ℝ → ℝ) :
    Ldens mu gam K W F (sj N B p lam x) =
      Real.sin (x 2) * (N (x 1) * B (x 1) ^ 3 * x 1 ^ 2 * (mu ^ 2 * (1 / N (x 1) - 1) ^ 2 / (2 * K) +
        p (x 1) * deriv N (x 1) / (N (x 1) * B (x 1) ^ 2) - W (K * |p (x 1)| / B (x 1)) - gam * F (PiS B p (x 1)))) := by
  have hn := hS.N_pos _ hx.1
  have hb := hS.B_pos _ hx.1
  have hr := hS.pos _ hx.1
  have hs := hx.2
  have hN := st_hasDeriv hS.hU hS.N_smooth hx.1
  have hB := st_hasDeriv hS.hU hS.B_smooth hx.1
  have hW : K * (|p (x 1)| / B (x 1)) = K * |p (x 1)| / B (x 1) := (mul_div_assoc _ _ _).symm
  have hn' := hn.ne'
  have hb' := hb.ne'
  unfold Ldens
  rw [st_Sg hn hb hr hs, st_Q hn, st_Pn hb, st_Pi hN hB hn hb hr hs, hW]
  simp only [st_G, st_P, st_A hN hB hn hb hr hs, st_nu hn, st_lam]
  simp [st_g, lmat]
  field_simp

end SRA1
end
