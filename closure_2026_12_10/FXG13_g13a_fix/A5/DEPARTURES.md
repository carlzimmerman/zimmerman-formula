# FXG13 A5 departures (append-only)

## D1. The fluid time step also carries a gravity limit (code only)

Besides the frozen CFL 0.4 on |u| + c and A4's shell step, the shared step is also capped at 0.4 sqrt(dx / |g|) on the
fluid cells. A smaller step only adds accuracy. V2 (the static polytrope) ran with the same cap.

## D2. The span line in the words includes X-COP

The "longest span" printed in the word lines is the maximum over all runs of a footing, X-COP included. The KiDS spans
are 0 Gyr in every run. Only X-COP clusters have a nonzero span (see RESULT).
