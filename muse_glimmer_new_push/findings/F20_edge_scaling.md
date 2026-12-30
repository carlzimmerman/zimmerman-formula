# F20 — The edge radius is a scaling invariant, not a fit

**Claim:** r_e ∝ √M_b (48/44 kpc at 1e10, 155/141 at 1e11) follows from
the law's scaling symmetry, not from D0 alone. ERGO1's exact radii
50.1107/45.5833 and 158.4641/144.1471 kpc differ from the record's
rounded values by +4.40/+3.60% and +2.23/+2.23%.

**Evidence:** FTC2 §7, ERGO1 README.

**Fix candidate:** D15 (conformal invariant), D20 (kappa from edge).

**Script:** `scripts/s15_edge_scaling.py`. **Kill:** threshold term
breaks the scaling.
