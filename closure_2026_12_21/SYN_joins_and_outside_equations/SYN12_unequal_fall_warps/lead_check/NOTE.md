# Lead check of SYN12: the size of the bend agrees within a factor 2; the pull itself was not rechecked

2026-12-21. Information only; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

`check12.py` takes SYN12's median pull on lone discs and works out the bend of one typical disc from the balance alone, with its own halo code, for two halo weights:

| | SYN12, median w1 | this check |
|---|---|---|
| no limit on the reach | 6.0e-4 to 7.3e-4 | 2.2e-4 to 9.2e-4 |
| NWT26's reach | 1.0e-4 to 1.3e-4 | 4.4e-5 to 1.8e-4 |

The measured scatter is 1.4e-3, so no single disc could show the bend in either case. `check12.py MUT` exits 1.

**Not rechecked:** the pull (8.4e-13 / 9.3e-13 without a limit), the correlation with the paper's template, and the group-member row. The frozen word is SURVIVES for lone discs, and it should always be quoted with SYN12's own warning: with group members in, the same
theories read 5.9 to 7.4 sigma, somewhere between about 4 and 9.
