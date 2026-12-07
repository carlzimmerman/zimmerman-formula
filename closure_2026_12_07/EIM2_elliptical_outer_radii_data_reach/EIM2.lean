/- EIM2 (eim2.out): are the 8 Re grading points of the elliptical row inside the X-ray data? decide on printed numbers only.
Radii in 0.01 kpc. FRAME = radius at the plot frame's right edge in Humphrey+2006 Figs 2-3 (a lower bound on the outer bin edge).
D in 1e-4 dex; line 0.15 dex = 1500. Adopts nothing. kappa = 1/2 FITTED. -/
namespace EIM2
-- 8 Re <= FRAME (reading B, graded): six galaxies
theorem ngc720_8re_measured : 2480 ≤ 9850 := by decide
theorem ngc1407_8re_measured : 3520 ≤ 9510 := by decide
theorem ngc4125_8re_measured : 2640 ≤ 4400 := by decide
theorem ngc4261_8re_measured : 2720 ≤ 19080 := by decide
theorem ngc4472_8re_measured : 3200 ≤ 6060 := by decide
theorem ngc6482_8re_measured : 2720 ≤ 8490 := by decide
-- in those six, 8 Re is even inside the inner edge of the last bin
theorem six_inside_last_bin_inner_edge :
    2480 ≤ 6010 ∧ 3520 ≤ 6410 ∧ 2640 ≤ 3160 ∧ 2720 ≤ 12520 ∧ 3200 ≤ 4430 ∧ 2720 ≤ 5070 := by decide
-- NGC 4649: 8 Re beyond FRAME and beyond the Eq. 2 edge plus its read error
theorem ngc4649_8re_beyond_frame : 2560 > 2330 := by decide
theorem ngc4649_8re_beyond_eq2_hi : 2560 > 2550 := by decide
-- row word at 8 Re: 6 of 7 measured, threshold 6
theorem row_word_measured : 6 ≥ 6 := by decide
-- 8 Re means on the six measured galaxies stay above the line (rows G, C; no gas; canonical, alt)
theorem g_8re_measured_above_line : 1960 > 1500 ∧ 1690 > 1500 := by decide
theorem c_8re_measured_above_line : 2510 > 1500 ∧ 2220 > 1500 := by decide
-- with Humphrey's own gas (H-gas)
theorem g_8re_hgas_above_line : 1910 > 1500 ∧ 1630 > 1500 := by decide
theorem c_8re_hgas_above_line : 2450 > 1500 ∧ 2160 > 1500 := by decide
-- D on measured points only: rows G and C below the line, Kroupa above (canonical, alt)
theorem g_dmeas_below_line : 675 ≤ 1500 ∧ 494 ≤ 1500 := by decide
theorem c_dmeas_below_line : 1262 ≤ 1500 ∧ 1071 ≤ 1500 := by decide
theorem k_dmeas_above_line : 1955 > 1500 ∧ 1750 > 1500 := by decide
end EIM2
