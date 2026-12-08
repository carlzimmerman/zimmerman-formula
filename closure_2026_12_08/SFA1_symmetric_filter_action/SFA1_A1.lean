-- SFA1 addendum A1: the Gaussian member of the symmetric filter action on a finer length grid (nine lengths, 6.494 to 7.499 kAU),
-- on the record's unchanged lines. Written by sfa1_a1_make_lean.py from sfa1_a1.json. kappa = 1/2 and 5.41 FITTED.
-- Post hoc grid in a fitted constant; SFA1's own frozen word is NOT EVALUABLE; non-relativistic only. Adopts nothing; changes no gate word.
-- Row = (chi2 e3, Q2/Park e3, Q2/Hees e3, worst planet e3, gamma4 down e6, gamma4 up e6, gamma16 down e6, gamma16 up e6).
abbrev Row := Nat × Nat × Nat × Nat × Nat × Nat × Nat × Nat
def onPark (lo hi : Nat) (r : Row) : Bool := decide (r.1 ≤ 14067) && decide (r.2.1 ≤ 1000) && decide (r.2.2.2.1 ≤ 1000) && decide (lo ≤ r.2.2.2.2.1) && decide (r.2.2.2.2.2.1 ≤ hi) && decide (lo ≤ r.2.2.2.2.2.2.1) && decide (r.2.2.2.2.2.2.2 ≤ hi)
-- [canonical] ell (kAU): 6.494, 6.612, 6.732, 6.854, 6.978, 7.105, 7.234, 7.365, 7.499
def rows_canonical : List Row := [(11732, 325, 188, 846, 1174374, 1174375, 1177968, 1177969), (11855, 308, 178, 801, 1171874, 1171875, 1175624, 1175625), (12031, 292, 169, 759, 1170624, 1170625, 1172343, 1172344), (12221, 277, 160, 719, 1163749, 1163750, 1168593, 1168594), (12404, 263, 152, 682, 1163124, 1163125, 1167031, 1167032), (12594, 249, 144, 646, 1159374, 1159375, 1163281, 1163282), (12759, 236, 137, 612, 1156249, 1156250, 1160468, 1160469), (12972, 224, 130, 580, 1154999, 1155000, 1156874, 1156875), (13197, 212, 123, 549, 1154374, 1154375, 1155468, 1155469)]
theorem lengths_meeting_every_line_canonical : (rows_canonical.filter (onPark 1161400 1181400)).length = 5 := by decide
def common_canonical : Row := (12404, 263, 152, 682, 1163124, 1163125, 1167031, 1167032)
theorem common_length_6978_meets_every_line_canonical : onPark 1161400 1181400 common_canonical = true := by decide
-- [alt] ell (kAU): 6.494, 6.612, 6.732, 6.854, 6.978, 7.105, 7.234, 7.365, 7.499
def rows_alt : List Row := [(12922, 381, 220, 1032, 1236874, 1236875, 0, 0), (12952, 361, 209, 978, 1233124, 1233125, 1212343, 1212344), (13011, 342, 198, 927, 1229999, 1230000, 1208437, 1208438), (13053, 324, 188, 878, 1228749, 1228750, 1206249, 1206250), (13106, 308, 178, 832, 1224999, 1225000, 1202812, 1202813), (13186, 292, 169, 789, 1223124, 1223125, 1201093, 1201094), (13279, 277, 160, 747, 1219374, 1219375, 1197187, 1197188), (13371, 262, 152, 708, 1216249, 1216250, 1192968, 1192969), (13428, 249, 144, 671, 1214999, 1215000, 1191093, 1191094)]
theorem lengths_meeting_every_line_alt : (rows_alt.filter (onPark 1191700 1226700)).length = 4 := by decide
def common_alt : Row := (13106, 308, 178, 832, 1224999, 1225000, 1202812, 1202813)
theorem common_length_6978_meets_every_line_alt : onPark 1191700 1226700 common_alt = true := by decide
