# FXG10 departures from FROZEN_CRITERIA.md (16b59d5bb4 local)

- **D1 (implementation, after the first run; toward the frozen text).** Arm N's first run built the HUD mass from the
  table's g_self at R_out (`r["M"]`), which is BFG1's D1 sensitivity path, not BFG1's frozen path (M_b = g_N R^2 / G with
  g_N = y a0) that section 2 names. First-run numbers, kept here: lambda = 1 HUD median -0.992 / -0.992, C_R 15.07 M_b,
  lambda_req 0.0649. Fixed to the frozen path; K3 then matches BFG1 exactly. The Arm N word is FAILS on both paths.
- **D2 (post hoc, information; the frozen words stand).** The G10c rows (LAW1 `rows()`, the record's q_table) sit at the
  HI radius, 1.2-6.8 (median 3.3) x keydata's 3 r_h. There every HUD has x = R / r_M = 19-21 (log x 1.27-1.33), and no
  SPARC point reaches log x 1.1 (7 points in 4 galaxies have log x >= 1.0; their D median -0.024). So K1, K2, K5 match
  no HUD and read OPEN by lack of partners, and the K1 control (CDT1's replication, built at 3 r_h) cannot run. D2
  re-reads Arm K with each HUD at 3 r_h on the record's own UDP1 R2 / keydata chain (point mass, V = W50 / (2 x 0.866)):
  every key set is EXCLUDED on both footings (pinned 94 / 87 / 95 / 91 / 77 / 56 of 105). The same galaxies cannot obey
  the law at R_HI and sit 0.65-0.72 dex below matched SPARC points at 3 r_h under one key-only s(k) unless s jumps by the
  reported slack (0.23-0.59 dex) inside one tolerance box. Reading at 3 r_h with V = W50 / (2 sin i) is the most
  favourable to the HUDs for a flat or rising curve (a rising curve lowers V at 3 r_h and deepens the deficit).
- **D3 (control K3 reference).** K3 is compared with BFG1's JSON values, not its RESULT's rounding. BFG1's RESULT prints
  the alt OFF-R value -0.65748 as -0.658. Match is exact (difference 0) on both footings for OFF-R, OFF-N and Arm H.
- **D4 (MUTATE path).** On the frozen path K1 already reads OPEN (zero partners), so the Newton mutant cannot flip it.
  The mutant is graded on the D2 path: K1 pinned 94 -> 20 (canonical) and 94 -> 14 (alt), EXCLUDED -> OPEN: BITES.
- **D5 (control K1 by letter).** K1 FAILS by its letter on the frozen path (0 matched, see D2). Under D2 it PASSES: 103
  matched (line 101 +- 10), HUD-minus-partner medians -0.694 (line -0.64 +- 0.10).
