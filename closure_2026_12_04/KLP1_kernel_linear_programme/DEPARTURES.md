# KLP1 departures (append-only)

## D1 -- K2 read per footing (written after the calibration numbers, before any optimum was computed)

Numbers seen when this was written: klp1_calibration.out only (K1, tool checks T1 / T2, K2 map and residuals). No linear
programme had been solved.

FROZEN_CRITERIA section 5 says "If K2 fails, B and C have NO WORD" without saying whether K2 is one test over both footings or
one test per footing. The map is fitted per footing and the words are per footing, and footings are never pooled, so K2 is read
per footing: on a footing where K2 fails, B and C have NO WORD there.

Calibration result that triggers this: canonical K2 PASSES (four TEST kernels within 0.015, rank order kept); alt K2 FAILS on
rank order alone (engine gamma_v nu_RAR 1.2044 > simple 1.1956, a gap of 0.0088 > 0.005; the map puts simple 1.2068 above
nu_RAR 1.2049; every TEST kernel is within 0.015). Under the stricter pooled reading K2 FAILS and B and C have NO WORD on both
footings; RESULT.md prints that reading beside the per-footing one. The alt numbers of B and C are printed as information
with NO WORD.

Also recorded: K1 passes with mu_10 outside 2 % on both footings (+4.5 % / +4.1 %; the sharpest kernel, its y_e within
0.1 % of eta, where 16 nodes per dex under-resolve it); K1 asks for nu_RAR and four of six, which it has (nu_RAR and five).
