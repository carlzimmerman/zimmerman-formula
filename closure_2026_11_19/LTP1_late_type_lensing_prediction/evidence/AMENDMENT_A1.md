# ILC1 AMENDMENT A1 (post freeze, before any lensing statistic was computed)
The frozen law-projection check expected 4 G DeltaSigma X / a0 within 2e-3 of 1 at X = 100. The run gave 1.00644. An
independent second projection (mean Sigma inside R from the Sigma integral) agrees with the first to 1e-13 at X = 0.3 to
1000, and the offset falls as about 0.64 / X (1.00638 at 100, 1.00064 at 1000): the check's expectation was wrong, not the
code. The check is replaced by: the two projections agree to 1e-8 at X = 1, 10, 100. Also numpy.trapezoid -> numpy.trapz
(older numpy). No statistic had been computed (the run stopped at the first check).

A1b (same run, still before any LCDM statistic): KA3's numerical NFW projection used quad's default absolute tolerance on
integrands of order 1e-22 SI and returned ~0; rescaled to r_s units with epsabs 0 (the closed form was unchanged). The law
table is read by log-log interpolation (linear interpolation on the 400-point grid gave 2.5e-4). The KA1 injection had a
row-shape bug (fixed). Seen before this amendment: host-free D/g_bar per bin, the cross null, and the law's canonical
amplitude 1.635 +- 0.070 with chi2 24.66 / 14. No LCDM number had been computed.
