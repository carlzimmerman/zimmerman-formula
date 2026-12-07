-- PSR1 MUTATE: a planted false word (LAW PREFERRED on the canonical footing) must fail (exit 1).
def dLine : Int := 4000
def dCan : List Int := [-80765, -85486, -89586, -94268, -64972, -70116, -74573, -79651, -85896, -90948, -95315, -100283, -76831, -82135, -86716, -91920]
theorem law_preferred_can_false : dCan.all (fun d => decide (d ≥ dLine)) = true := by decide
