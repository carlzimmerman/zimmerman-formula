# V4K1 DEPARTURES from FROZEN_CRITERIA.md (origin 7464514a74, local ca4827d330)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

- **D1 (numeric MUTATE did not bite on its frozen row).** The frozen numeric twin (q_max x 1e-6 for the own
  parameters) was to flip R2 to PASS. R2 already PASSES for the own parameters unmutated (T(k_hm) 0.72 / 0.81 at
  z 2 / 3), so R2 cannot flip. The twin does flip R7, the row the own parameters fail (T^2 0.478 -> 1.000, both footings,
  `v4k1_num_MUTATE.out`). The bite is read on R7, chosen after the first run (post hoc). The K0 dust control and the K1
  static-eigenvalue control pass as frozen.
- **D2 (grid edge, information only).** The largest held depth among members passing R2 and R7 sat on the frozen grid's
  edge (q_max 1e-2, rho_* 0.0178 rhobar_c0). A post hoc extension (eps 0, q_max 1e-2 to 1, rho_* 1e-5 to 0.1, 153
  members) reports the same maximum, (377 km/s)^2, at c_s today 533 km/s: on that soft ridge the held depth to n_F is
  about c_s(today)^2/2, and R7 caps c_s(today). The extension changes no frozen word.
- **D3 (script word logic corrected before any result was written).** The first full run of `v4k1.py` printed an
  item-1 word from a rule that used R2 and R7 together. That is not the frozen rule, whose clause (b) uses R2 only. The
  script was corrected to the frozen letter and re-run, and its outputs were overwritten. The R2 + R7 reading is kept
  as an information line. It gives the same members and numbers as before, only the word label differs.
