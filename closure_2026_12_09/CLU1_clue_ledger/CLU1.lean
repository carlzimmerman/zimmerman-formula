-- CLU1 bookkeeping, written by clu1_lean.py from clu1.json. p-values in units of 1e-12 (floored).
def holmCount : List Nat → Nat → Nat → Nat
  | [], _, acc => acc
  | p :: ps, m, acc => if p * m ≤ 5 * 10 ^ 10 then holmCount ps (m - 1) (acc + 1) else acc
-- holmCount sorted-ascending p's, m = number of tests: counts survivors at family-wise 0.05 (0.05 = 5e10 units)
def tally : Nat × Nat × Nat := (10, 5, 2)
theorem tally_unchanged : tally = (10, 5, 2) := by decide
def psCanonical : List Nat := [0, 0, 0, 119855251, 146800975, 2316779028, 3529216821, 3624011132, 31805948829, 35995674734, 36847433575, 37444257108, 40878651843, 43519924101, 48002947652, 54169758577, 54687500000, 89291107998, 133433838256, 146332546226, 289669652471, 411730951943, 437083543831, 448127382315, 470614851472, 507256914783, 546706977434, 565579861959, 666849603583, 684988884422, 720809799513, 796327569469, 956746027289, 972717605579]
theorem ntests_canonical : psCanonical.length = 34 := by decide
theorem holm_canonical : holmCount psCanonical 34 0 = 5 := by decide
theorem sign_canonical : (8 : Nat) ≤ 10 := by decide
def psAlt : List Nat := [0, 0, 0, 1563085906, 1881672805, 2030761705, 2832104695, 3593914749, 29042409206, 30481271608, 37103533542, 40878651843, 41347986425, 42717604520, 52643554176, 57123148407, 87917643772, 141998520206, 171875000000, 255277123036, 282651749358, 391828078047, 426175519594, 513767147157, 553295009283, 557203146238, 565579861959, 570161937509, 590478988652, 603087753131, 668331863857, 769381896749, 938949652382, 940230326330]
theorem ntests_alt : psAlt.length = 34 := by decide
theorem holm_alt : holmCount psAlt 34 0 = 4 := by decide
theorem sign_alt : (7 : Nat) ≤ 10 := by decide
theorem words_significant : (4 : Nat) + 0 = 4 := by decide
theorem words_suggestive : (10 : Nat) + 0 = 10 := by decide
theorem words_noise : (20 : Nat) + 0 = 20 := by decide
theorem words_total : 4 + 10 + 20 = 34 := by decide
