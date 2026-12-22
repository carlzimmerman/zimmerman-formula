import Mathlib.Tactic
/-! GAX1: the frozen word rules on the values read, speeds in thousandths of km/s, 1/h in thousandths per kpc. Certifies the arithmetic of the rules, not the data or the physics.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
set_option maxRecDepth 20000
namespace GAX1
/-- An amplitude (thousandths) inside 0.5 to 1.5 and at least 3 sigma from zero. -/
def fits (a e : Int) : Bool := decide (500 ≤ a) && decide (a ≤ 1500) && decide (a ≥ 3 * e)
/-- A jump below 5 km/s and below 2 sigma, either sign. -/
def gone (j e : Int) : Bool := decide (j < 5000) && decide (-j < 5000) && decide (j < 2 * e) && decide (-j < 2 * e)
def cause (a b : Bool) : Nat := if a && b then 2 else if a || b then 1 else 0
def above (o e : Int) : Bool := decide (o ≥ 2 * e)
/-- An age hides the excess: offset below 2 sigma and at most a third of D. -/
def hides (o e D : Int) : Bool := decide (o < 2 * e) && decide (3 * o ≤ D)
/-- How many ages hide it, and how many of those are older than 100 Myr. -/
def count (l : List (Int × Int × Int)) (D : Int) : Nat × Nat := ((l.filter (fun x => hides x.2.1 x.2.2 D)).length, (l.filter (fun x => hides x.2.1 x.2.2 D && decide (x.1 > 100))).length)
/-- LOOPHOLE OPEN when an age above 100 Myr hides it. -/
def openDoor (n : Nat × Nat) : Bool := decide (n.2 > 0)

/-- T1a: both amplitudes lie in 0.5 to 1.5 and are at least 3 sigma from zero: MATCHES. -/
theorem t1a_matches : fits 536 67 = true ∧ fits 523 115 = true := by decide
/-- T1b: the jump left is below 5 km/s and below 2 sigma: JUMP GONE. -/
theorem t1b_jump_gone : gone 1366 1456 = true := by decide
/-- M1 and M2, both asked for 5 km/s: neither reaches it, so T1b's word does not count. -/
theorem m1_and_m2_miss_their_line : decide ((1072 : Int) ≥ 5000) = false ∧ decide ((4861 : Int) ≥ 5000) = false := by decide
/-- T1 (2 THE CAUSE, 1 PART OF THE CAUSE, 0 NOT THE CAUSE). -/
theorem t1_word : cause (fits 536 67 && fits 523 115) (gone 1366 1456 && decide ((4861 : Int) ≥ 5000)) = 1 := by decide
/-- T2: the total error on 1/h is above 0.10 per kpc: STILL UNCERTAIN. -/
theorem t2_still_uncertain : decide ((135 : Int) ≤ 100) = false := by decide
/-- T2: 0.95 per kpc is within 1 sigma: ALLOWED. That value is NCM1's sign slip; the next two statements use the right one. -/
theorem t2_frozen_value_allowed : decide (950 - (851 : Int) ≤ 135) = true := by decide
/-- After the fact (canonical): the fastest thinning any hiding solution of NCM1 needs, 0.425 per kpc, against T2's result. -/
theorem t2_canonical_needed_rate_is_3_sigma_away : decide ((850 : Int) - 426 ≥ 3 * 136) = true := by decide
/-- After the fact (alt): the fastest thinning any hiding solution of NCM1 needs, 0.438 per kpc, against T2's result. -/
theorem t2_alt_needed_rate_is_3_sigma_away : decide ((850 : Int) - 439 ≥ 3 * 136) = true := by decide
/-- T3 canonical, all kept cells and within 30 degrees: STILL ABOVE, NOT ABOVE. -/
theorem t3_canonical : above 6306 2203 = true ∧ above 6421 3386 = false := by decide
/-- T3 alt, all kept cells and within 30 degrees: STILL ABOVE, NOT ABOVE. -/
theorem t3_alt : above 4814 2220 = true ∧ above 4563 3402 = false := by decide
/-- T4 canonical: of the 100 ages 0 hide the excess, 0 of them older than 100 Myr: NO KICK FOUND. In thousandths of km/s. -/
theorem t4_canonical : count [(10, 12257, 1878), (20, 13441, 1970), (30, 13382, 1841), (40, 12917, 1659), (50, 12344, 1485), (60, 11787, 1343), (70, 11285, 1242), (80, 10839, 1178), (90, 10424, 1153), (100, 10016, 1164), (110, 9600, 1205), (120, 9184, 1261), (130, 8788, 1313), (140, 8436, 1344), (150, 8144, 1346), (160, 7916, 1321), (170, 7748, 1277), (180, 7632, 1226), (190, 7550, 1180), (200, 7475, 1139), (210, 7377, 1100), (220, 7234, 1058), (230, 7043, 1012), (240, 6821, 966), (250, 6596, 928), (260, 6397, 904), (270, 6234, 893), (280, 6106, 893), (290, 6002, 904), (300, 5914, 933), (310, 5832, 989), (320, 5752, 1070), (330, 5669, 1167), (340, 5582, 1272), (350, 5496, 1379), (360, 5421, 1487), (370, 5372, 1594), (380, 5353, 1698), (390, 5362, 1789), (400, 5396, 1857), (410, 5452, 1896), (420, 5534, 1907), (430, 5635, 1899), (440, 5740, 1879), (450, 5829, 1849), (460, 5888, 1809), (470, 5916, 1756), (480, 5923, 1698), (490, 5923, 1643), (500, 5923, 1601), (510, 5926, 1577), (520, 5931, 1566), (530, 5941, 1559), (540, 5962, 1550), (550, 6010, 1531), (560, 6105, 1504), (570, 6264, 1476), (580, 6489, 1462), (590, 6756, 1473), (600, 7027, 1509), (610, 7265, 1561), (620, 7446, 1616), (630, 7561, 1661), (640, 7619, 1690), (650, 7637, 1703), (660, 7634, 1703), (670, 7627, 1692), (680, 7621, 1677), (690, 7612, 1659), (700, 7589, 1640), (710, 7551, 1618), (720, 7506, 1590), (730, 7473, 1558), (740, 7476, 1524), (750, 7530, 1492), (760, 7638, 1468), (770, 7794, 1453), (780, 7985, 1447), (790, 8195, 1448), (800, 8406, 1453), (810, 8600, 1460), (820, 8757, 1467), (830, 8865, 1474), (840, 8921, 1481), (850, 8928, 1489), (860, 8900, 1497), (870, 8853, 1504), (880, 8801, 1508), (890, 8755, 1508), (900, 8717, 1504), (910, 8687, 1498), (920, 8661, 1490), (930, 8639, 1483), (940, 8625, 1477), (950, 8624, 1472), (960, 8641, 1469), (970, 8680, 1466), (980, 8738, 1463), (990, 8810, 1459), (1000, 8889, 1454)] 14358 = (0, 0) := by decide
/-- Lane word canonical: LOOPHOLE CLOSED. -/
theorem lane_canonical : openDoor (0, 0) = false := by decide
/-- T4 alt: of the 100 ages 2 hide the excess, 2 of them older than 100 Myr: A KICK COULD HIDE IT. In thousandths of km/s. -/
theorem t4_alt : count [(10, 12274, 1858), (20, 13105, 1924), (30, 12766, 1783), (40, 12118, 1606), (50, 11433, 1447), (60, 10805, 1325), (70, 10252, 1241), (80, 9761, 1190), (90, 9301, 1173), (100, 8847, 1192), (110, 8390, 1241), (120, 7944, 1302), (130, 7536, 1354), (140, 7192, 1379), (150, 6919, 1371), (160, 6717, 1336), (170, 6577, 1284), (180, 6487, 1230), (190, 6419, 1180), (200, 6344, 1133), (210, 6233, 1084), (220, 6069, 1029), (230, 5861, 972), (240, 5636, 921), (250, 5425, 881), (260, 5244, 856), (270, 5092, 843), (280, 4960, 839), (290, 4834, 849), (300, 4707, 884), (310, 4576, 948), (320, 4439, 1039), (330, 4295, 1148), (340, 4149, 1269), (350, 4016, 1396), (360, 3909, 1527), (370, 3838, 1656), (380, 3801, 1772), (390, 3791, 1865), (400, 3806, 1923), (410, 3850, 1949), (420, 3919, 1949), (430, 4000, 1932), (440, 4075, 1903), (450, 4130, 1861), (460, 4163, 1806), (470, 4182, 1747), (480, 4193, 1695), (490, 4199, 1660), (500, 4197, 1643), (510, 4184, 1636), (520, 4166, 1628), (530, 4159, 1609), (540, 4189, 1576), (550, 4287, 1533), (560, 4472, 1498), (570, 4731, 1487), (580, 5024, 1509), (590, 5301, 1557), (600, 5522, 1614), (610, 5673, 1666), (620, 5757, 1703), (630, 5796, 1724), (640, 5812, 1732), (650, 5820, 1730), (660, 5824, 1722), (670, 5817, 1712), (680, 5787, 1698), (690, 5729, 1679), (700, 5652, 1652), (710, 5582, 1614), (720, 5551, 1572), (730, 5583, 1531), (740, 5684, 1498), (750, 5843, 1475), (760, 6046, 1461), (770, 6274, 1454), (780, 6505, 1452), (790, 6720, 1452), (800, 6897, 1454), (810, 7025, 1458), (820, 7100, 1465), (830, 7127, 1476), (840, 7119, 1489), (850, 7091, 1500), (860, 7055, 1509), (870, 7016, 1512), (880, 6973, 1512), (890, 6924, 1509), (900, 6870, 1506), (910, 6818, 1504), (920, 6779, 1502), (930, 6763, 1501), (940, 6777, 1498), (950, 6821, 1495), (960, 6887, 1489), (970, 6964, 1481), (980, 7043, 1472), (990, 7115, 1463), (1000, 7175, 1456)] 13443 = (2, 2) := by decide
/-- Lane word alt: LOOPHOLE OPEN. -/
theorem lane_alt : openDoor (2, 2) = true := by decide
/-- The sign NCM1's text had backwards: the squared speed grows with x = 1/h, by s R d. A lower reading needs slower thinning. -/
theorem faster_thinning_raises_the_speed (m s R x d : ℤ) : (m - s * (1 - R * (x + d))) - (m - s * (1 - R * x)) = s * R * d := by ring
/-- The same as an inequality. -/
theorem lower_reading_needs_slower_thinning (s R d : ℤ) (hs : 0 < s) (hR : 0 < R) (hd : s * R * d < 0) : d < 0 := by nlinarith [mul_pos hs hR]
end GAX1
#print axioms GAX1.t1_word
#print axioms GAX1.t4_canonical
#print axioms GAX1.t4_alt
#print axioms GAX1.faster_thinning_raises_the_speed
#print axioms GAX1.lower_reading_needs_slower_thinning
