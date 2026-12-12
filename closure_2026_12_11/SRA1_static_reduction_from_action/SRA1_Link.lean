import SRA1_Static
import SRA1_Geom
import SRA1_Legendre
import SRA1_Weak

/-! # SRA1_Link: block D (the total static density, the P* form, the bound, the weak-field link)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
-/

noncomputable section
namespace SRA1
open BHS1.A5 BHS1.A6 HIL1 MeasureTheory
open scoped ContDiff

variable {U : Set ℝ} {N B p : ℝ → ℝ} {lam : X → ℝ}

/-- D1: the total density (Hilbert + matter) on the static configuration = sin theta [Vg'/(4K) + lred], exactly. -/
theorem total_static (hS : SData U N B) {x : X} (hx : x ∈ D6 U) (Lam mu gam K : ℝ) (W F : ℝ → ℝ) :
    LEH Lam K (sGf N B) x + Ldens mu gam K W F (sj N B p lam x) =
      Real.sin (x 2) * (deriv (Vg N B) (x 1) / (4 * K) +
        lred Lam mu gam K W F (x 1) (N (x 1)) (deriv N (x 1)) (B (x 1)) (deriv B (x 1)) (p (x 1)) (PiS B p (x 1))) := by
  rw [LEH_static hS hx, Ldens_static hS hx]
  unfold lred
  ring

/-- D2: with gam = 0, W = Wlaw and p = p* at the point, the total density is sin theta [Vg'/(4K) + lstar]. -/
theorem total_static_star (hS : SData U N B) {x : X} (hx : x ∈ D6 U) {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K)
    (Lam mu : ℝ) (F : ℝ → ℝ) (hp : p (x 1) = pstar a0 K (N (x 1)) (deriv N (x 1)) (B (x 1))) :
    LEH Lam K (sGf N B) x + Ldens mu 0 K (Wlaw a0 K) F (sj N B p lam x) =
      Real.sin (x 2) * (deriv (Vg N B) (x 1) / (4 * K) +
        lstar a0 Lam mu K (x 1) (N (x 1)) (deriv N (x 1)) (B (x 1)) (deriv B (x 1))) := by
  have hN := hS.N_pos _ hx.1
  have hB := hS.B_pos _ hx.1
  rw [total_static hS hx, hp]
  unfold lred lstar
  rw [lmat_pstar ha hK mu F hN hB]

/-- D2': for every p inside W's domain the total density is at most that value (P enters as a maximum). -/
theorem total_static_le (hS : SData U N B) {x : X} (hx : x ∈ D6 U) {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K)
    (Lam mu : ℝ) (F : ℝ → ℝ) (hdom : K * |p (x 1)| / B (x 1) < a0) :
    LEH Lam K (sGf N B) x + Ldens mu 0 K (Wlaw a0 K) F (sj N B p lam x) ≤
      Real.sin (x 2) * (deriv (Vg N B) (x 1) / (4 * K) +
        lstar a0 Lam mu K (x 1) (N (x 1)) (deriv N (x 1)) (B (x 1)) (deriv B (x 1))) := by
  have hN := hS.N_pos _ hx.1
  have hB := hS.B_pos _ hx.1
  rw [total_static hS hx]
  unfold lred lstar
  apply mul_le_mul_of_nonneg_left _ hx.2.le
  have := lmat_le_lmatstar ha hK mu F (r := x 1) (n1 := deriv N (x 1)) (pi := PiS B p (x 1)) hN hB hdom
  linarith

/-- D7 (main of block D): on the static configuration with N = 1 + Phi, B = 1 - Phi on U and p = p* at the point,
the full chart density of (A) (Hilbert + matter, gam = 0, W = Wlaw) is
sin theta [ Vg'/(4K) + r^2 (FPC1A5.Ldens a0 K mu 0 Lam (-Lam/K) Phi Phi' + Rem(Phi, Phi')) ]. -/
theorem static_weak_link (hS : SData U N B) {x : X} (hx : x ∈ D6 U) {Φ : ℝ → ℝ}
    (hN : ∀ r ∈ U, N r = 1 + Φ r) (hB : ∀ r ∈ U, B r = 1 - Φ r) {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K)
    (Lam mu : ℝ) (F : ℝ → ℝ) (hp : p (x 1) = pstar a0 K (N (x 1)) (deriv N (x 1)) (B (x 1))) :
    LEH Lam K (sGf N B) x + Ldens mu 0 K (Wlaw a0 K) F (sj N B p lam x) =
      Real.sin (x 2) * (deriv (Vg N B) (x 1) / (4 * K) +
        x 1 ^ 2 * (FPC1A5.Ldens a0 K mu 0 Lam (-(Lam / K)) (Φ (x 1)) (deriv Φ (x 1))
          + Rem a0 Lam mu K (Φ (x 1)) (deriv Φ (x 1)))) := by
  have hr : x 1 ∈ U := hx.1
  have hNp := hS.N_pos _ hr
  have hBp := hS.B_pos _ hr
  have hev : U ∈ nhds (x 1) := hS.hU.mem_nhds hr
  have hNe : N =ᶠ[nhds (x 1)] fun s => 1 + Φ s := Filter.eventually_of_mem hev (fun s hs => hN s hs)
  have hBe : B =ᶠ[nhds (x 1)] fun s => 1 - Φ s := Filter.eventually_of_mem hev (fun s hs => hB s hs)
  have hdN : deriv N (x 1) = deriv Φ (x 1) := by
    rw [hNe.deriv_eq, deriv_const_add]
  have hdB : deriv B (x 1) = -deriv Φ (x 1) := by
    rw [hBe.deriv_eq, deriv_const_sub]
  have hφ : |Φ (x 1)| < 1 := by
    have h1 := hN _ hr; have h2 := hB _ hr
    rw [abs_lt]; constructor <;> linarith
  rw [total_static_star hS hx ha hK Lam mu F hp, hdN, hdB, hN _ hr, hB _ hr,
    lstar_weak ha hK.ne' Lam mu (x 1) (Φ (x 1)) (deriv Φ (x 1)) hφ]

end SRA1
end
