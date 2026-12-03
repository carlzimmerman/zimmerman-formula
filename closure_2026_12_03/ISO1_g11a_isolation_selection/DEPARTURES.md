# ISO1 departures (dated; written by the session from the lane agent's report)

## D1, 2026-12-03: the criteria's premise was half wrong (found before any regrade number)

- **Input (i) was already isolated.** `lr_lenses.npz` (181,477) is the record's implementation of B21's rule, built
  by `lr_esd_remeasure.py` stage lens v4: no pool galaxy above 10 % of the lens's stellar mass within 3 Mpc
  transverse and |dchi| < 10 Mpc, log M* < 11. Rebuilding the bins over the isolated lenses gives the old bins exactly.
- **The f20 / f30 flags are not B21's rule.** They are CFG96's stricter windows. They are reported, information
  only.
- **Only input (ii), the neighbour counts, changed.**
- **The isolated count is 181,477 against B21's stated 259,383.** That matches the record's earlier use (CFG96 C1,
  hostscan KA2, SLS1 prep, KRR1 bins), which the frozen rule accepts.
- **Caveat.** The recount uses SLS1's |dchi| < 230 Mpc window, while the isolation rule removes neighbours only within
  |dchi| < 10 Mpc.
