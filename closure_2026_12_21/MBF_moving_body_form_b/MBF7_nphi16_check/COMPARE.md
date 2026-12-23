# MBF7 nphi 16 check: comparison (written by compare_nphi16.py)

POST HOC (FROZEN_LINES.md). Wide binary, single-stream reading with the host's charge streaming past, MBF7's solver unchanged, nphi 16 against MBF7's production nphi 8. Information only; adopts nothing; no gate word moves; footings never pooled.

| footing | nphi | stop | hold solve lost at (t_M) | residual at the loss | largest monopole flux / host flux (a0) | last printed t | f_EFE then, 5 / 10 / 20 kAU | runtime (s) |
|---|---|---|---|---|---|---|---|---|
| canonical | 16 | hold solve lost | 0.7917 | 4.50e-06 | 0.789 / 0.655 | 0.750 | 0.6363 / 0.5683 / 0.7286 | 2245 |
| canonical | 8 | hold solve lost | 0.8579 | 3.88e-06 | 0.778 / 0.655 | 0.850 | 0.5793 / 0.4931 / 0.6606 | 1638 |
| alt | 16 | hold solve lost | 0.8301 | 1.51e-06 | 0.813 / 0.611 | 0.800 | 0.6582 / 0.5966 / 0.7302 | 1946 |
| alt | 8 | hold solve lost | 0.9005 | 4.34e-06 | 0.798 / 0.611 | 0.900 | 0.5820 / 0.4979 / 0.6463 | 1241 |

| footing | N1 (passes nphi 8's loss time without a loss) | N2 word (MBF7's rule, if N1 met and 1.5 t_M reached) | outcome (frozen lines) | largest abs(f16 - f8) over shared times, 5 / 10 / 20 kAU | MBF8 stream-on end (0.25 r_M core) |
|---|---|---|---|---|---|
| canonical | MISSED | - | lost more than 0.05 t_M EARLIER than nphi 8 (case not named in the frozen lines) | 0.0013 / 0.0017 / 0.0018 (t 0.00 to 0.75) | 0.301 / 0.168 / 0.163 |
| alt | MISSED | - | lost more than 0.05 t_M EARLIER than nphi 8 (case not named in the frozen lines) | 0.0013 / 0.0018 / 0.0169 (t 0.00 to 0.80) | 0.256 / 0.140 / 0.134 |
