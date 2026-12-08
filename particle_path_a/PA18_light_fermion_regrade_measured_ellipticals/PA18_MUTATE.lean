-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
-- PA18: the lane's words from its integer tables (written by pa18_make_lean.py from pa18_stage2.json).
-- Masses in meV, ratios x 1000. kappa = 1/2 and 5.41 FITTED. A pass would not be an adoption. Adopts nothing.
-- W1, PA5's one-mass rule on the primary reading: order [canonical K, G, C, alt K, G, C].
def mLow : List Int := [10509, 4518, 4518, 9487, 4403, 4403]
def mHigh : List Int := [8786, 8786, 8786, 8564, 8564, 8564]
def window (i : Nat) : Bool := decide (mLow.getD i 0 ≤ mHigh.getD i 0)
theorem kroupa_control_pulls_apart : (window 0 || window 3) = false := by decide
theorem measured_rows_have_a_window : (window 1 && window 2 && window 4 && window 5) = true := by decide
-- W2 and W3: order [canonical (m_high, xi 1), (m_high, xi_N), (m_low, xi 1), (m_low, xi_N), then alt the same].
-- need = the median over X-COP of M_f / M_b at the outermost point; supply = 5.41 m / m_abund(xi); dNeff = xi^4.
def need : List Int := [3633, 3633, 3633, 3633, 3378, 3378, 3378, 3378]
def supply : List Int := [4225, 1713, 2172, 881, 4118, 1669, 2118, 858]
def dNeff : List Int := [1000, 300, 1000, 300, 1000, 300, 1000, 300]
def radLimit : Int := 300
def supplies (i : Nat) : Bool := decide (need.getD i 0 ≤ supply.getD i 0)
def radOK (i : Nat) : Bool := decide (dNeff.getD i 0 ≤ radLimit)
theorem budget_supplies_only_at_the_top_edge_warm :
    ((List.range 8).map supplies) = [true, false, false, false, true, false, false, false] := by decide
theorem radiation_met_only_cool : ((List.range 8).map radOK) = [false, true, false, true, false, true, false, true] := by decide
-- the stop: no edge and temperature has the budget supplied and the radiation limit met together, on either footing
theorem no_cell_has_budget_and_radiation : (List.range 8).all (fun i => !(supplies i && radOK i)) = true := by decide

-- PLANTED FALSE: the budget supplied at the top edge at the radiation limit's temperature (canonical). Must not compile.
theorem planted_budget_supplies_cool : supplies 1 = true := by decide
