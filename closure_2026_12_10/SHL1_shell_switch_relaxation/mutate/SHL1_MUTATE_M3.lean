import SHL1

/-! SHL1 MUTATE twin. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. This file must FAIL to compile, on the planted claim (the import succeeds).
The proof below is the true theorem's proof strategy applied to the planted statement. -/

namespace SHL1MUT

open SHL1

/-- M3 (planted): T4(c) with g in place of g_N in the leading factor. -/
theorem M3_stiff_frequency_g_lead {a0 G Mb q re gN g : ℝ} (ha : 0 < a0) (hG : 0 < G) (hMb : 0 < Mb) (hq : 0 < q)
    (hre : 0 < re) (hrest : re ^ 2 = cst a0 G q * (1 + q / Mb))
    (_hgN : gN = G * Mb / re ^ 2) (hg : g = G * (Mb + q) / re ^ 2) :
    HasDerivAt (acc a0 G Mb q) (-(2 * g / re) * (1 + g / a0)) re ∧
      -(2 * g / re) * (1 + g / a0) < 0 := by
  set c := cst a0 G q with hcdef
  have hc0 : 0 < c := by rw [hcdef]; unfold cst; positivity
  have hca : a0 * c = G * q := by rw [hcdef]; unfold cst; field_simp
  have hre2 : re ^ 2 ≠ 0 := by positivity
  have hdd : re ^ 2 - c = c * q / Mb := by rw [hrest]; field_simp; ring
  have hdpos : 0 < re ^ 2 - c := by rw [hdd]; positivity
  have hd : re ^ 2 - c ≠ 0 := hdpos.ne'
  have hden : re ^ 2 * (re ^ 2 - c) ≠ 0 := mul_ne_zero hre2 hd
  -- derivative of the denominator r^2 (r^2 - c)
  have hp : HasDerivAt (fun r : ℝ => r ^ 2) (2 * re) re := by
    simpa using hasDerivAt_pow 2 re
  have hD : HasDerivAt (fun r : ℝ => r ^ 2 * (r ^ 2 - c)) (2 * re * (re ^ 2 - c) + re ^ 2 * (2 * re)) re :=
    hp.mul (hp.sub_const c)
  have h1 := (hasDerivAt_const re (a0 * c ^ 2)).div hD hden
  have h2 := (hasDerivAt_const re (G * Mb)).div hp hre2
  have hfun : acc a0 G Mb q = ((fun _ => a0 * c ^ 2) / fun r : ℝ => r ^ 2 * (r ^ 2 - c))
      - ((fun _ => G * Mb) / fun r : ℝ => r ^ 2) := by
    funext r; simp [acc, hcdef]
  have hfin : HasDerivAt (acc a0 G Mb q)
      ((0 * (re ^ 2 * (re ^ 2 - c)) - a0 * c ^ 2 * (2 * re * (re ^ 2 - c) + re ^ 2 * (2 * re))) /
          (re ^ 2 * (re ^ 2 - c)) ^ 2 - (0 * re ^ 2 - G * Mb * (2 * re)) / (re ^ 2) ^ 2) re := by
    rw [hfun]; exact HasDerivAt.sub h1 h2
  have hA : a0 * c ^ 2 = G * Mb * (re ^ 2 - c) := by
    rw [hdd, mul_div_assoc', eq_div_iff hMb.ne']; linear_combination (c * Mb) * hca
  have hMd : Mb * (re ^ 2 - c) = c * q := by rw [hdd]; field_simp
  have hkey : (re ^ 2 - c) * (a0 * re ^ 2 + G * (Mb + q)) = a0 * re ^ 2 * re ^ 2 := by
    linear_combination G * hMd - re ^ 2 * hca
  have h1g : 1 + G * (Mb + q) / re ^ 2 / a0 = re ^ 2 / (re ^ 2 - c) := by
    rw [eq_div_iff hd]
    field_simp
    linear_combination hkey
  constructor
  · convert hfin using 1
    rw [hg, h1g, hA]
    field_simp
    ring
  · rw [hg]
    have : 0 < 2 * (G * (Mb + q) / re ^ 2) / re * (1 + G * (Mb + q) / re ^ 2 / a0) := by positivity
    linarith

end SHL1MUT
