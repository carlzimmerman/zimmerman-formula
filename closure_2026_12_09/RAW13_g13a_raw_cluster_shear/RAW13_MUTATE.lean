/- RAW13: the word arithmetic of raw13.json (G13a on raw eRASS1 gas). Certifies the bookkeeping only: a footing reads
'Z <= 2 ON RAW GAS' when some graded f* has Z <= 2 in both h cells. Z in 1e-6, order (f* 0.034: h 0.672, h 0.686;
f* 0.0615: h 0.672, h 0.686). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing. -/
namespace RAW13

def line : Int := 2000000
def cell (z : Int) : Bool := decide (z ≤ line)
def ok (p : Int × Int × Int × Int) : Bool := (cell p.1 && cell p.2.1) || (cell p.2.2.1 && cell p.2.2.2)
-- word codes: 1 'Z <= 2 ON RAW GAS', -1 'FAILS ON RAW GAS'
def word (p : Int × Int × Int × Int) : Int := if ok p then 1 else -1

def can_PRIMARY : Int × Int × Int × Int := (1026856, 845662, 646522, 481827)
def can_V3_xcop_calibrated : Int × Int × Int × Int := (1353517, 1158024, 980976, 801073)
def can_PRIMARY_d_minus_1sig : Int × Int × Int × Int := (1213580, 1024646, 837770, 665616)
def can_PRIMARY_d_plus_1sig : Int × Int × Int × Int := (838029, 665940, 451876, 297917)
def can_PRIMARY_s_minus_1sig : Int × Int × Int × Int := (732820, 555093, 324715, 166173)
def can_PRIMARY_s_plus_1sig : Int × Int × Int × Int := (1278353, 1095280, 918466, 751314)
def can_SW_T_2_keV : Int × Int × Int × Int := (-807733, -895655, -1240363, -1309891)
def can_SW_T_8_keV : Int × Int × Int × Int := (1417740, 1218981, 1046644, 864590)
def can_SW_f_nf_0p05 : Int × Int × Int × Int := (70046, -62882, -339756, -452948)
def can_SW_f_nf_0p45 : Int × Int × Int × Int := (2352382, 2111038, 2005096, 1779764)
def can_SW_ARF_x0p9 : Int × Int × Int × Int := (281210, 136342, -121863, -246209)
def can_SW_ARF_x1p1 : Int × Int × Int × Int := (1717180, 1506494, 1352276, 1155984)
def can_SW_N_H_1e20 : Int × Int × Int × Int := (1353517, 1158024, 980976, 801073)
def can_SW_N_H_8e20 : Int × Int × Int × Int := (211003, 69977, -193396, -314798)
def can_SW_mask_0 : Int × Int × Int × Int := (503173, 342479, 98438, -40736)
def can_SW_mask_0p5 : Int × Int × Int × Int := (893899, 716239, 504903, 345737)
def can_SW_mask_1p5 : Int × Int × Int × Int := (1092819, 908202, 713211, 547118)
def can_SW_bkg_3p5m5 : Int × Int × Int × Int := (982929, 802122, 598393, 435034)
def can_SW_bkg_5m7 : Int × Int × Int × Int := (1090551, 908778, 715884, 550665)
def can_SW_rin_0p10 : Int × Int × Int × Int := (1671148, 1455340, 1294121, 1092460)
def can_SW_rin_0p40 : Int × Int × Int × Int := (784378, 616712, 402102, 253916)
def can_SW_clump_1p2 : Int × Int × Int × Int := (1274121, 1089060, 911504, 742076)
def can_SW_clump_1p5 : Int × Int × Int × Int := (1525171, 1338581, 1180416, 1008689)
def can_SW_hostile_f_nfT_T_4 : Int × Int × Int × Int := (1353517, 1158024, 980976, 801073)
def can_SW_hostile_f_nfT_T_2 : Int × Int × Int × Int := (350962, 202249, -50158, -177272)
def can_SW_own_centroid : Int × Int × Int × Int := (872333, 700334, 490640, 336244)
def alt_PRIMARY : Int × Int × Int × Int := (1026707, 844817, 646429, 481346)
def alt_V3_xcop_calibrated : Int × Int × Int × Int := (1353321, 1156868, 980833, 800273)
def alt_PRIMARY_d_minus_1sig : Int × Int × Int × Int := (1213404, 1023623, 837649, 664951)
def alt_PRIMARY_d_plus_1sig : Int × Int × Int × Int := (837908, 665275, 451810, 297619)
def alt_PRIMARY_s_minus_1sig : Int × Int × Int × Int := (732713, 554539, 324667, 166007)
def alt_PRIMARY_s_plus_1sig : Int × Int × Int × Int := (1278168, 1094186, 918333, 750564)
def alt_SW_T_2_keV : Int × Int × Int × Int := (-807616, -894761, -1240183, -1308583)
def alt_SW_T_8_keV : Int × Int × Int × Int := (1417534, 1217764, 1046492, 863726)
def alt_SW_f_nf_0p05 : Int × Int × Int × Int := (70036, -62819, -339706, -452496)
def alt_SW_f_nf_0p45 : Int × Int × Int × Int := (2352040, 2108930, 2004805, 1777987)
def alt_SW_ARF_x0p9 : Int × Int × Int × Int := (281169, 136206, -121845, -245963)
def alt_SW_ARF_x1p1 : Int × Int × Int × Int := (1716930, 1504989, 1352080, 1154830)
def alt_SW_N_H_1e20 : Int × Int × Int × Int := (1353321, 1156868, 980833, 800273)
def alt_SW_N_H_8e20 : Int × Int × Int × Int := (210973, 69907, -193368, -314484)
def alt_SW_mask_0 : Int × Int × Int × Int := (503100, 342137, 98423, -40695)
def alt_SW_mask_0p5 : Int × Int × Int × Int := (893770, 715523, 504830, 345392)
def alt_SW_mask_1p5 : Int × Int × Int × Int := (1092661, 907295, 713108, 546572)
def alt_SW_bkg_3p5m5 : Int × Int × Int × Int := (982786, 801321, 598306, 434599)
def alt_SW_bkg_5m7 : Int × Int × Int × Int := (1090393, 907871, 715780, 550115)
def alt_SW_rin_0p10 : Int × Int × Int × Int := (1670905, 1453887, 1293933, 1091369)
def alt_SW_rin_0p40 : Int × Int × Int × Int := (784264, 616096, 402044, 253662)
def alt_SW_clump_1p2 : Int × Int × Int × Int := (1273936, 1087972, 911372, 741335)
def alt_SW_clump_1p5 : Int × Int × Int × Int := (1524950, 1337244, 1180245, 1007681)
def alt_SW_hostile_f_nfT_T_4 : Int × Int × Int × Int := (1353321, 1156868, 980833, 800273)
def alt_SW_hostile_f_nfT_T_2 : Int × Int × Int × Int := (350911, 202047, -50151, -177095)
def alt_SW_own_centroid : Int × Int × Int × Int := (872206, 699634, 490569, 335908)

def controls : List Bool := [true, false, false, true, true]  -- K0, K1_plant, K1_plant010, K2_null, MUTATE

theorem can_primary : word can_PRIMARY = -1 := by decide
theorem alt_primary : word alt_PRIMARY = 1 := by decide
theorem controls_state : controls.all id = false := by decide

end RAW13
