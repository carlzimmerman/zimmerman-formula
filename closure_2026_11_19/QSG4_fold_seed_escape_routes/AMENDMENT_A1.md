# QSG4 AMENDMENT A1 (post hoc; written after the first E2 run, before its corrected numbers and before any E3 number)

**Seen first.** `qsg4_ka.out` (all seven known answers pass), `qsg4_e1.out` (E1 graded as frozen), and a first
`qsg4_e2.out`. In that first E2 run the line "Hole test N_S = 1 (graded): any mu_K: True" and every "hole@1e3RS M<=1e30"
came from masses of 1e23-1e30 Msun, where the polarization cap alone (a0 R^2/G) exceeds M: QSG3's cap-only critical mass
c^4/(4 G a0) = 1.6e23 / 1.3e23 Msun. The code had bounded only the dust part by the gathered share.

**Change.** Criteria section 3, E2, says the delivered mass is "capped by the gathered share". The polarization charge is
clock charge from the same share, so the bound applies to the sum: D(R) = min[a0 R^2/G + m_stab(R; mu_K), M_share], with
M_share = the largest QSG3-grid share (Omega_d/Omega_b) x 1e9 Msun. This is a code correction to match the frozen text,
not a new threshold. The first run's E2 label line (ROUTE CLOSED [EOS], K1 also kills every window hole) did not use the
hole test, and the sinking cells, window holes and K1-K3 lines do not depend on it. The first run's output is kept as
`qsg4_e2_firstrun.out` for the record.

Nothing else changes: thresholds, grids, labels, MUTATE as frozen.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate.
