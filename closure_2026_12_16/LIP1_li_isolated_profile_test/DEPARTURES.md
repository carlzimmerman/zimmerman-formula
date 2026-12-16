# LIP1 departures

## D1. K4's extra host-term line (written after the run; changes the printed word back to the frozen rule's)

The frozen K4 line tests the lens-term base stack only. It passed: max relative difference 1.9e-15. lip1.py also printed
a host-term comparison that the criteria do not ask for, as a relative difference; the harness host term is exactly 0
at six radii, so 0/0 gave nan and the script counted K4 as failed and printed NOT EVALUABLE. diag_k4_host.py shows the
two host terms are identical (max absolute difference 0.0). Under the frozen controls (K1, K2, K3, K4 base) every control
passes, so the word is the one the script printed as would-be: SPLIT on both footings. lip1.out is kept unchanged; this
file and RESULT.md state the correction.
