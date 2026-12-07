/-
SDC1: words from the printed numbers (sdc1.out). Integers only; decide only; no sorry, no axiom. Adopts nothing.
Law column at g_bar = a0 over a0/(2 pi G) is 2 u/(1 - u), u = 1/e. With 36787/100000 < u < 36788/100000
(1/e = 0.367879441...; the criteria's 4-digit bracket was too loose for the stated interval, this one is tighter and true),
2u/(1-u) lies in (1.1637, 1.1641) and exceeds 1: the law's column is not a0/(2 pi G).
Data (units 1e-5 dex): canonical PRIMARY d_law 9665, d_half 16259, SE 4017 -> LAW PREFERRED;
canonical BRACKET |d_law| 44274, |d_half| 37680, SE 7143 -> a0/2piG PREFERRED; so canonical NOT DECIDED (UPSILON).
alt PRIMARY d_law 663, d_half 7256, SE 7290 -> NOT DECIDED (|d_half| < 3 SE).
-/
namespace SDC1
theorem ratio_gt_one : 2 * 36787 > 100000 - 36787 := by decide
theorem ratio_lower : 2 * 36787 * 10000 > 11637 * (100000 - 36787) := by decide
theorem ratio_upper : 2 * 36788 * 10000 < 11641 * (100000 - 36788) := by decide
theorem canon_primary_law : 9665 < 16259 ∧ 16259 > 3 * 4017 := by decide
theorem canon_bracket_half : 37680 < 44274 ∧ 44274 > 3 * 7143 := by decide
theorem alt_primary_not_decided : ¬ (7256 > 3 * 7290) := by decide
end SDC1
