-- CHQ1 certificate, written by chq1_card.py. Lean checks bookkeeping and exact arithmetic, not the physics.
def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length
def neutral (l : List Nat) : List Nat := (List.range 17).filterMap (fun i => if i == 0 || i == 2 || i == 7 || i == 15 then none else l[i]?)
def formB : List Nat := [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2]
def XCanonical : List Nat := [1, 0, 1, 0, 0, 0, 0, 1, 0, 0, 1, 3, 3, 3, 0, 2, 2]
theorem t_canonical : (count 0 XCanonical, count 1 XCanonical, count 2 XCanonical, count 3 XCanonical, count 4 XCanonical) = (8, 4, 2, 3, 0) := by decide
theorem n_canonical : (count 0 (neutral XCanonical), count 1 (neutral XCanonical), count 2 (neutral XCanonical), count 3 (neutral XCanonical), count 4 (neutral XCanonical)) = (8, 1, 1, 3, 0) := by decide
def XAlt : List Nat := [1, 0, 1, 0, 0, 0, 0, 1, 0, 0, 1, 3, 3, 3, 0, 2, 2]
theorem t_alt : (count 0 XAlt, count 1 XAlt, count 2 XAlt, count 3 XAlt, count 4 XAlt) = (8, 4, 2, 3, 0) := by decide
theorem n_alt : (count 0 (neutral XAlt), count 1 (neutral XAlt), count 2 (neutral XAlt), count 3 (neutral XAlt), count 4 (neutral XAlt)) = (8, 1, 1, 3, 0) := by decide
theorem t_formB : (count 0 formB, count 1 formB, count 2 formB) = (10, 5, 2) := by decide
-- SM + X chemical equilibrium, mu in units of mu_Q / 7 (exact integers)
def muQ : Int := 7
def muH : Int := -12
def muL : Int := -21
def muu : Int := muQ + muH
def mud : Int := muQ - muH
def mue : Int := muL - muH
theorem sphaleron : 3 * muQ + muL = 0 := by decide
theorem hypercharge : 3 * muQ + 6 * muu - 3 * mud - 3 * muL - 3 * mue + 2 * muH = 0 := by decide
def threeB : Int := 18 * muQ + 9 * muu + 9 * mud
def nL : Int := 6 * muL + 3 * mue
theorem b_over_bl : 79 * threeB = 28 * (threeB - 3 * nL) := by decide            -- B/(B-L) = 28/79
def nX_OB : Int := 2 * (muu + 2 * mud)
def nX_OL : Int := 2 * (muL + muH)
theorem cOB : 14 * (3 * nX_OB) = 11 * threeB := by decide                      -- n_X/n_B = 11/14 (X <-> udd)
theorem cOL : 14 * (3 * nX_OL) = -11 * threeB := by decide                     -- |n_X/n_B| = 11/14 (X <-> LH)
-- m_X = R m_p: record share 12090/2236 x 0.938272 GeV in [5.0732, 5.0733)
theorem mx_rec_lo : 50732 * 2236 * 1000000 ≤ 12090 * 938272 * 10000 := by decide
theorem mx_rec_hi : 12090 * 938272 * 10000 < 50733 * 2236 * 1000000 := by decide
-- Planck share 12000/2237 x 0.938272 GeV in [5.0331, 5.0332)
theorem mx_P_lo : 50331 * 2237 * 1000000 ≤ 12000 * 938272 * 10000 := by decide
theorem mx_P_hi : 12000 * 938272 * 10000 < 50332 * 2237 * 1000000 := by decide
-- c_T = 11/14 needs m_X = R m_p 14/11: Planck share -> [6.4058, 6.4059)
theorem mx_cOB_lo : 64058 * 2237 * 11 * 1000000 ≤ 12000 * 938272 * 14 * 10000 := by decide
theorem mx_cOB_hi : 12000 * 938272 * 14 * 10000 < 64059 * 2237 * 11 * 1000000 := by decide
