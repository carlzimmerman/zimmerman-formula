# BFG1 departures from FROZEN_CRITERIA.md (909c2a01cf)

- **D1 (after the frozen run; sensitivity, never the word).** The frozen speed V^2 = 10^D nu g_N R uses g_N = y a0 with
  y = nu_B^-1(nu), as LAW1 rows() builds it. LAW1's own D1 notes that the q_table's nu was not read at R_out's field.
  A sanity check after the run: the frozen HUD speeds are 32 / 58 / 122 km/s (10th / 50th / 90th percentile), against a
  rough W50 / (2 sin i) median of 42 km/s. A second reading uses the table's own g_self at R_out for both V and M_b:
  19.8 / 32.6 / 53.8 km/s. Both readings are reported. The word is read on the frozen one. At N_c = 1 the two readings
  free 0 and 1 of the 105 HUDs, so the G10c word is the same.
- **D2 (MUTATE iii).** The frozen form was "a0 x 10 in g_N must change the N_orb assignment of at least one row". At
  N_c = 1 every row is locked both before and after, so the primary assignment cannot change. The mutant does change
  every N_orb (HUD median 4.3 -> 8.4). It also changes the scan assignment: at N_c = 1.585 the free HUDs go from 1 to 0.
  It is counted as BITES on N_orb and on the scan, not on the primary assignment.
- **D3 (K0 tolerance).** K0 compares the all-locked medians with the record's medians to the 4 decimals the record
  prints: HUD -0.6466 / -0.6862 (NGX1, BIF1 K0c). The code path is the record's own (LAW1 rows() and the G10C five-word
  logic, copied line for line), so no separate harness call was made for a 1e-12 comparison.
- **D4 (G11a scope).** The PAIR and QNL estimators were run at N_c = 1 only. N_c = 0.5, 2 and 3 were run on LIN only
  (information).
