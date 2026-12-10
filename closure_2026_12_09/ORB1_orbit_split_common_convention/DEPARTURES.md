# ORB1 departures and errata (written after the run; the frozen criteria are unchanged)

- **D1 (coding error in a control, fixed before the run of record).** K3's analytic Plummer line first used the 3-D
  sigma_r formula G M / (6 sqrt(r^2 + a^2)) where the projected one, (3 pi / 64) G M / sqrt(R^2 + a^2), belongs. The
  first run read numeric/analytic - 1 = 6.0e-2 (FAIL) for that reason alone; with the right formula it reads 3.5e-5.
  The solver itself was not changed. Every other number of the first run is identical to the run of record.
- **D2 (K3's Wolf line fails as frozen; checks added beside, not in place).** The frozen K3 asked Wolf+2010's estimator
  to return M(r_1/2) within 10 % on a self-gravitating Plummer sphere. It returns 0.769. That is a property of the test
  profile, not of the solver: Wolf's estimator is derived for a roughly flat sigma_los profile, and a mass-follows-light
  Plummer sphere has a falling one. Beside it, two checks that do not assume Wolf's regime pass: the virial identity
  <sigma_los^2> = (1/3) <r g> for beta = 0, +0.5, -0.5 (rel. dev. <= 1.6e-4), and Wolf in a flat-curve field (Plummer
  tracer, V = 50 km/s): 1.000. The run of record exits 1 because K3 fails as frozen.
- **D3 (K0's Wolf identity tolerance too tight).** Every K0 family median equals CLU1's to <= 1e-9 on both footings,
  the CSV to its printed 4 decimals, the SPARC-R5 recomputation to 9e-16 and QX18's offsets to 5e-7. The Wolf identity
  (my 3 sigma^2 / r_1/2 and G (M/2) / r_1/2^2 against the Freundlich table's lgobs, lgbar) deviates by up to 0.0163 dex
  (J125937.23+274815.2) against the frozen 0.01: the table prints R_e to 0.1 kpc, sigma to 1 km/s and the logs to 0.01
  dex, which allows ~0.02. The grid uses record residual + delta, so E0 enters only through differences. K0 FAILS as
  frozen on this line only (`pass_excluding_wolf_identity` true on both footings).
- **D4 (K2b threshold set at the nominal rate).** The within-family shuffled null was frozen as pass if <= 10 / 200
  shuffles give a Holm survivor, which is the nominal family-wise rate itself, so it fails about half the time by
  chance. Canonical 10 / 200 (pass), alt 13 / 200 (FAIL as frozen). 1,000 further shuffles (printed beside): 43 / 1000
  and 44 / 1000 against a nominal 50, so the six tests are calibrated.
- **D5 (inputs quoted without fetch).** The Chabrier factor 0.924 (Madau & Dickinson 2014) and the IRAC zero point
  280.9 Jy / M_sun[3.6] = 3.24 were taken from memory, as the criteria said. Bell+2003's g-r constants are the record's
  (DTF1, WRB1, ARM2). The Coma SSP fits' IMF base is not in committed files: M4 brackets it.
- **D6 (not covered).** Coma's cluster external field is not modelled (as in HLD1); it would lower form B's prediction
  for the Coma UDGs and widen the split. Hot gas in the ellipticals is neglected (as QX18; no committed profiles); it
  would lower G10d. TDG molecular gas (Lelli's M_mol) is left out as in HLD1.

The MUTATE run (COMA residual signs flipped) fails K0's COMA median on both footings (bites) and turns S1 to
CONVENTION-DRIVEN (6 / 108 and 21 / 108 cells above 2 sigma). Lean: ORB1.lean exit 0; ORB1_MUTATE.lean (one more S3
cell claimed) exit 1.
