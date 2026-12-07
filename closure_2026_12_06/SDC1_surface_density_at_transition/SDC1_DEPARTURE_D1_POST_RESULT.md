# SDC1 departure D1 (POST RESULT; mutation harness only)

The real run finished (sdc1.out). The mutation (V_obs := V_bar) then crashed: after D-pre, Sigma = (g_obs - a0)/(pi G)
is 0 only up to rounding (|Sigma| ~ 1e-13 Msun/pc^2), so some tiny positive values passed the "Sigma > 0" cut and the
Spearman step divided by zero. Change: |Sigma| < 1e-9 Msun/pc^2 is counted as zero (non-positive), the C3 scale.
The real output must stay byte-identical (checked by SHA-256 before and after); the smallest real Sigma is printed.
