/- RAW13b: the word arithmetic of raw13b.json (G13a on raw eRASS1 gas). Certifies the bookkeeping only: a footing reads
'Z <= 2 ON RAW GAS' when some graded f* has Z <= 2 in both h cells. Z in 1e-6, order (f* 0.034: h 0.672, h 0.686;
f* 0.0615: h 0.672, h 0.686). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing. -/
namespace RAW13b

def line : Int := 2000000
def cell (z : Int) : Bool := decide (z ≤ line)
def ok (p : Int × Int × Int × Int) : Bool := (cell p.1 && cell p.2.1) || (cell p.2.2.1 && cell p.2.2.2)
-- word codes: 1 'Z <= 2 ON RAW GAS', -1 'FAILS ON RAW GAS'
def word (p : Int × Int × Int × Int) : Int := if ok p then 1 else -1

def can_PRIMARY : Int × Int × Int × Int := (1790761, 1589453, 1449197, 1264693)
def can_V3_xcop_calibrated : Int × Int × Int × Int := (2199722, 1976509, 1867778, 1662219)
def can_PRIMARY_d_minus_1sig : Int × Int × Int × Int := (1960233, 1749468, 1621797, 1429425)
def can_PRIMARY_d_plus_1sig : Int × Int × Int × Int := (1619249, 1427002, 1274676, 1097620)
def can_PRIMARY_s_minus_1sig : Int × Int × Int × Int := (1319056, 1120893, 939143, 758329)
def can_PRIMARY_s_plus_1sig : Int × Int × Int × Int := (2158191, 1949840, 1844715, 1653278)
def can_SW_T_2_keV : Int × Int × Int × Int := (106209, -13594, -275718, -375812)
def can_SW_T_8_keV : Int × Int × Int × Int := (2142151, 1921673, 1808592, 1606314)
def can_SW_f_nf_0p05 : Int × Int × Int × Int := (897129, 737085, 537873, 395236)
def can_SW_f_nf_0p45 : Int × Int × Int × Int := (2937729, 2676833, 2625120, 2381316)
def can_SW_ARF_x0p9 : Int × Int × Int × Int := (1082671, 914535, 728308, 575868)
def can_SW_ARF_x1p1 : Int × Int × Int × Int := (2370504, 2139632, 2043673, 1828311)
def can_SW_N_H_1e20 : Int × Int × Int × Int := (2084308, 1866787, 1749075, 1550046)
def can_SW_N_H_8e20 : Int × Int × Int × Int := (1064188, 896234, 708451, 556320)
def can_SW_mask_0 : Int × Int × Int × Int := (1758277, 1557624, 1414463, 1230129)
def can_SW_mask_0p5 : Int × Int × Int × Int := (1758277, 1557624, 1414463, 1230129)
def can_SW_mask_1p5 : Int × Int × Int × Int := (1790761, 1589453, 1449197, 1264693)
def can_SW_mask_DR1 : Int × Int × Int × Int := (2007802, 1791649, 1666093, 1468746)
def can_SW_bkg_3p5m5 : Int × Int × Int × Int := (1758277, 1557624, 1414463, 1230129)
def can_SW_bkg_5m7 : Int × Int × Int × Int := (1853787, 1651204, 1516655, 1331642)
def can_SW_rin_0p10 : Int × Int × Int × Int := (1976305, 1760282, 1631738, 1434711)
def can_SW_rin_0p40 : Int × Int × Int × Int := (1633867, 1443655, 1293711, 1119170)
def can_SW_clump_1p2 : Int × Int × Int × Int := (1972635, 1767761, 1644402, 1457261)
def can_SW_clump_1p5 : Int × Int × Int × Int := (2239332, 2027441, 1928930, 1734145)
def can_SW_hostile_f_nfT_T_4 : Int × Int × Int × Int := (2041253, 1826591, 1705730, 1509570)
def can_SW_hostile_f_nfT_T_2 : Int × Int × Int × Int := (1187229, 1013850, 834274, 676263)
def can_SW_own_centroid : Int × Int × Int × Int := (1736153, 1539991, 1397000, 1217344)
def alt_PRIMARY : Int × Int × Int × Int := (1790501, 1587866, 1448987, 1263430)
def alt_V3_xcop_calibrated : Int × Int × Int × Int := (2199403, 1974535, 1867507, 1660559)
def alt_PRIMARY_d_minus_1sig : Int × Int × Int × Int := (1959948, 1747721, 1621561, 1427998)
def alt_PRIMARY_d_plus_1sig : Int × Int × Int × Int := (1619014, 1425577, 1274491, 1096524)
def alt_PRIMARY_s_minus_1sig : Int × Int × Int × Int := (1318865, 1119774, 939007, 757572)
def alt_PRIMARY_s_plus_1sig : Int × Int × Int × Int := (2157878, 1947893, 1844447, 1651627)
def alt_SW_T_2_keV : Int × Int × Int × Int := (106194, -13580, -275678, -375437)
def alt_SW_T_8_keV : Int × Int × Int × Int := (2141840, 1919754, 1808330, 1604710)
def alt_SW_f_nf_0p05 : Int × Int × Int × Int := (896998, 736349, 537795, 394841)
def alt_SW_f_nf_0p45 : Int × Int × Int × Int := (2937303, 2674159, 2624739, 2378938)
def alt_SW_ARF_x0p9 : Int × Int × Int × Int := (1082514, 913622, 728203, 575293)
def alt_SW_ARF_x1p1 : Int × Int × Int × Int := (2370160, 2137495, 2043377, 1826485)
def alt_SW_N_H_1e20 : Int × Int × Int × Int := (2084005, 1864923, 1748821, 1548498)
def alt_SW_N_H_8e20 : Int × Int × Int × Int := (1064033, 895339, 708348, 555764)
def alt_SW_mask_0 : Int × Int × Int × Int := (1758022, 1556069, 1414258, 1228900)
def alt_SW_mask_0p5 : Int × Int × Int × Int := (1758022, 1556069, 1414258, 1228900)
def alt_SW_mask_1p5 : Int × Int × Int × Int := (1790501, 1587866, 1448987, 1263430)
def alt_SW_mask_DR1 : Int × Int × Int × Int := (2007511, 1789860, 1665852, 1467279)
def alt_SW_bkg_3p5m5 : Int × Int × Int × Int := (1758022, 1556069, 1414258, 1228900)
def alt_SW_bkg_5m7 : Int × Int × Int × Int := (1853518, 1649555, 1516435, 1330312)
def alt_SW_rin_0p10 : Int × Int × Int × Int := (1976019, 1758524, 1631501, 1433279)
def alt_SW_rin_0p40 : Int × Int × Int × Int := (1633630, 1442213, 1293523, 1118052)
def alt_SW_clump_1p2 : Int × Int × Int × Int := (1972348, 1765995, 1644163, 1455806)
def alt_SW_clump_1p5 : Int × Int × Int × Int := (2239007, 2025416, 1928650, 1732413)
def alt_SW_hostile_f_nfT_T_4 : Int × Int × Int × Int := (2040957, 1824767, 1705482, 1508062)
def alt_SW_hostile_f_nfT_T_2 : Int × Int × Int × Int := (1187056, 1012838, 834153, 675588)
def alt_SW_own_centroid : Int × Int × Int × Int := (1735901, 1538453, 1396797, 1216128)

def controls : List Bool := [true, true, true, false, true, true]  -- K0, K1_level010, K1_slope_2000, K1_slope_2777, K2_null, MUTATE

theorem can_primary : word can_PRIMARY = -1 := by decide
theorem alt_primary : word alt_PRIMARY = 1 := by decide
theorem controls_state : controls.all id = false := by decide

end RAW13b
