/- RAW13b: the word arithmetic of raw13b.json (G13a on raw eRASS1 gas). Certifies the bookkeeping only: a footing reads
'Z <= 2 ON RAW GAS' when some graded f* has Z <= 2 in both h cells. Z in 1e-6, order (f* 0.034: h 0.672, h 0.686;
f* 0.0615: h 0.672, h 0.686). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing. -/
namespace RAW13b

def line : Int := 2000000
def cell (z : Int) : Bool := decide (z ≤ line)
def ok (p : Int × Int × Int × Int) : Bool := (cell p.1 && cell p.2.1) || (cell p.2.2.1 && cell p.2.2.2)
-- word codes: 1 'Z <= 2 ON RAW GAS', -1 'FAILS ON RAW GAS'
def word (p : Int × Int × Int × Int) : Int := if ok p then 1 else -1

def can_PRIMARY : Int × Int × Int × Int := (2069322, 1852027, 1732779, 1534074)
def can_V3_xcop_calibrated : Int × Int × Int × Int := (2525895, 2286820, 2202462, 1978561)
def can_PRIMARY_d_minus_1sig : Int × Int × Int × Int := (2233784, 2008437, 1901932, 1693936)
def can_PRIMARY_d_plus_1sig : Int × Int × Int × Int := (1902482, 1694457, 1562043, 1371934)
def can_PRIMARY_s_minus_1sig : Int × Int × Int × Int := (1624611, 1413815, 1252019, 1055827)
def can_PRIMARY_s_plus_1sig : Int × Int × Int × Int := (2415425, 2192959, 2106984, 1901040)
def can_SW_T_2_keV : Int × Int × Int × Int := (1924586, 1716423, 1586246, 1396202)
def can_SW_T_8_keV : Int × Int × Int × Int := (1893340, 1685815, 1552730, 1363045)
def can_SW_abund_0p2 : Int × Int × Int × Int := (1850019, 1645459, 1509490, 1322375)
def can_SW_abund_0p5 : Int × Int × Int × Int := (2440507, 2206802, 2116476, 1897860)
def can_SW_ARF_x0p9 : Int × Int × Int × Int := (1370386, 1189295, 1020935, 854891)
def can_SW_ARF_x1p1 : Int × Int × Int × Int := (2651143, 2405331, 2330936, 2101841)
def can_SW_N_H_1e20 : Int × Int × Int × Int := (2327894, 2099442, 2000577, 1788139)
def can_SW_N_H_8e20 : Int × Int × Int × Int := (1370386, 1189295, 1020935, 854891)
def can_SW_mask_0 : Int × Int × Int × Int := (2026183, 1811775, 1689378, 1493545)
def can_SW_mask_0p5 : Int × Int × Int × Int := (2038998, 1822064, 1699754, 1501656)
def can_SW_mask_1p5 : Int × Int × Int × Int := (2056172, 1841274, 1721920, 1525452)
def can_SW_mask_DR1 : Int × Int × Int × Int := (2256681, 2028891, 1922850, 1712018)
def can_SW_bkg_3p5m5 : Int × Int × Int × Int := (2038998, 1822064, 1699754, 1501656)
def can_SW_bkg_5m7 : Int × Int × Int × Int := (2128390, 1910277, 1797073, 1597071)
def can_SW_rin_0p10 : Int × Int × Int × Int := (2255940, 2025973, 1918013, 1705138)
def can_SW_rin_0p40 : Int × Int × Int × Int := (1927375, 1721211, 1592424, 1404335)
def can_SW_clump_1p2 : Int × Int × Int × Int := (2240221, 2020780, 1918366, 1715897)
def can_SW_clump_1p5 : Int × Int × Int × Int := (2475943, 2252210, 2172178, 1964849)
def can_SW_own_centroid : Int × Int × Int × Int := (2028042, 1815802, 1694757, 1500816)
def alt_PRIMARY : Int × Int × Int × Int := (2069021, 1850178, 1732528, 1532542)
def alt_V3_xcop_calibrated : Int × Int × Int × Int := (2525529, 2284536, 2202143, 1976586)
def alt_PRIMARY_d_minus_1sig : Int × Int × Int × Int := (2233460, 2006431, 1901656, 1692244)
def alt_PRIMARY_d_plus_1sig : Int × Int × Int × Int := (1902206, 1692764, 1561816, 1370564)
def alt_PRIMARY_s_minus_1sig : Int × Int × Int × Int := (1624375, 1412403, 1251837, 1054773)
def alt_PRIMARY_s_plus_1sig : Int × Int × Int × Int := (2415075, 2190769, 2106678, 1899142)
def alt_SW_T_2_keV : Int × Int × Int × Int := (1924307, 1714709, 1586016, 1394807)
def alt_SW_T_8_keV : Int × Int × Int × Int := (1893065, 1684132, 1552504, 1361684)
def alt_SW_abund_0p2 : Int × Int × Int × Int := (1849750, 1643816, 1509271, 1321055)
def alt_SW_abund_0p5 : Int × Int × Int × Int := (2440153, 2204598, 2116169, 1895965)
def alt_SW_ARF_x0p9 : Int × Int × Int × Int := (1370188, 1188107, 1020787, 854037)
def alt_SW_ARF_x1p1 : Int × Int × Int × Int := (2650759, 2402929, 2330598, 2099742)
def alt_SW_N_H_1e20 : Int × Int × Int × Int := (2327556, 2097346, 2000286, 1786354)
def alt_SW_N_H_8e20 : Int × Int × Int × Int := (1370188, 1188107, 1020787, 854037)
def alt_SW_mask_0 : Int × Int × Int × Int := (2025889, 1809966, 1689133, 1492054)
def alt_SW_mask_0p5 : Int × Int × Int × Int := (2038702, 1820244, 1699507, 1500157)
def alt_SW_mask_1p5 : Int × Int × Int × Int := (2055873, 1839435, 1721670, 1523928)
def alt_SW_mask_DR1 : Int × Int × Int × Int := (2256354, 2026865, 1922571, 1710308)
def alt_SW_bkg_3p5m5 : Int × Int × Int × Int := (2038702, 1820244, 1699507, 1500157)
def alt_SW_bkg_5m7 : Int × Int × Int × Int := (2128081, 1908369, 1796813, 1595476)
def alt_SW_rin_0p10 : Int × Int × Int × Int := (2255613, 2023950, 1917734, 1703435)
def alt_SW_rin_0p40 : Int × Int × Int × Int := (1927095, 1719492, 1592193, 1402933)
def alt_SW_clump_1p2 : Int × Int × Int × Int := (2239896, 2018762, 1918088, 1714183)
def alt_SW_clump_1p5 : Int × Int × Int × Int := (2475584, 2249961, 2171863, 1962887)
def alt_SW_own_centroid : Int × Int × Int × Int := (2027748, 1813989, 1694511, 1499317)

def controls : List Bool := [true, true, true, false, true, true]  -- K0, K1_level010, K1_slope_2000, K1_slope_2777, K2_null, MUTATE

theorem can_primary : word can_PRIMARY = -1 := by decide
theorem alt_primary : word alt_PRIMARY = 1 := by decide
theorem controls_state : controls.all id = false := by decide

end RAW13b
