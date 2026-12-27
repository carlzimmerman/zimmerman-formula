# TSC1 result — TVP predicts no galaxy-to-galaxy a0 scatter

2026-12-17. Charter `FROZEN_CRITERIA.md` committed alone (local `dca9bb4c2c`) before the script.
Script `tsc1_tvp_scatter.py`: normal **7/7 PASS** (exit 0); MUTATE (`KAPPA_TSC1_MUTATE=1`, correlation
length 10 kpc) **5/7**, X5/X6 fail as declared (exit 1). Information only; no gate word moves; frozen
v3s kappa = 1/2 FITTED; footings never pooled.

**Verdict: `TVP-PREDICTS-NO-SCATTER` / `BETA-ZERO`.**

## Numbers

| quantity | value |
|---|---|
| thermal length L_T = 2 pi c / H_Lambda | 33.8 Gpc (H_Lambda = 67.4 sqrt(0.685)) |
| correlation length (half-correlation), vector form V | 50.9 Gpc |
| scalar-gradient form S, longitudinal / transverse | 11.5 / 22.8 Gpc |
| correlation time (same point) | 72.9 Gyr |
| SPARC sample (SB2 cut) | 153 galaxies, D 0.98-127.8 Mpc, median R_g 13.0 kpc |
| R-LOC sigma_int, V: median / 95th pct | 2.9e-4 / 8.7e-4 dex |
| R-LOC sigma_int, S: median / 95th pct | 6.8e-4 / 1.8e-3 dex |
| R-LOC beta, abs 95th pct (V / S) | 9e-5 / 1.9e-4 dex/dex |
| R-DRAW decoy: single chi-3 draw / chi-3 squared | 0.210 / 0.420 dex |
| cells per galaxy needed for 0.176 dex | N_req = 1.31 |
| correlation length needed | l_req = 11.9 kpc; L_T / l_req = 2.8e6 |

Measured (SB2, correlated noise): sigma_int = 0.176 dex, beta = +0.120 +- 0.035.

## Reading

- TVP's field is in the de Sitter Gibbs state, so its only length is the thermal length, of order
  the Hubble radius. Every SPARC galaxy (all within 128 Mpc) sits inside one coherent patch: all
  see the same a0 to about 0.001 dex. TVP predicts **no** intrinsic a0 scatter and **no**
  surface-brightness slope, under the ensemble reading (exactly zero) and under the local reading.
- Getting SB2's 0.176 dex would need a field that decorrelates over ~12 kpc, about one independent
  cell per galaxy: 2.8 million times shorter than TVP's thermal length. The MUTATE shows this
  directly (10 kpc gives 0.21 dex). So the 0.18 dex cannot be a TVP signal.
- Consequence: the a0-scatter test **cannot confirm TVP**, and it **does not separate TVP from
  frozen v3s** (both have one a0). If SB2's scatter and its beta = +0.120 +- 0.035 (3.4 sigma) are
  real and not noise-model systematics, they are a problem for every constant-a0 law, the frozen
  law included; that question belongs to the law, not to TVP.
- Side result: the common local a0 is one coherent draw of a Hubble-scale field, so TVP-3's
  ensemble second moment and the locally measured a0 could differ by a cosmic-variance factor
  (a single chi-3 draw has 0.21 dex spread). This is not part of the frozen questions and is not
  graded; it is flagged as a possible tension inside TVP-3's reading.

## Notes on the run

- Two numerical fixes before the first complete run, neither touching a criterion: sympy's limit
  returned the wrong value at r = 0 (now read from the series, checked equal to 1/12 in X0); the
  coth form overflowed for r > 20 L_T in the MUTATE (now coth = 1 there, exact to < 1e-26).
- np.seterr silences spurious macOS Accelerate matmul warnings; finiteness is checked in X2/X4.
- Sky directions are random (SPARC carries no coordinates), 200 realisations, seed 1217.
- MUTATE uses point values (no in-galaxy averaging); the script reports averaging is not a no-op
  there. The mutation's purpose is only to show the verdict flips at a galaxy-scale length.

## Added 27 December 2026: the alt footing

The numbers above use Omega_Lambda = 0.685, that is the canonical footing only; the page gives that number but does not name the footing. `tsc1_alt.py` runs the same program,
unchanged, with Omega_Lambda = 1 (`tsc1_alt.out`, 7/7 PASS; run twice, same output). The verdict is the same: `TVP-PREDICTS-NO-SCATTER` / `BETA-ZERO`.

| quantity | canonical | alt |
|---|---|---|
| thermal length L_T | 33.8 Gpc | 27.9 Gpc |
| R-LOC sigma_int, V: median / 95th pct (dex) | 2.9e-04 / 8.7e-04 | 3.8e-04 / 1.3e-03 |
| R-LOC sigma_int, S: median / 95th pct (dex) | 6.8e-04 / 1.8e-03 | 8.0e-04 / 2.1e-03 |
| R-LOC beta, abs 95th pct, V / S (dex/dex) | 9.2e-05 / 1.9e-04 | 1.7e-04 / 2.3e-04 |

So the bound on the scatter that TVP allows is 1.8e-3 dex on canonical and 2.1e-3 on alt; the 0.176 dex of SB2 stays eighty to a hundred times larger. The flagship paper up to version 1.23 gave the canonical bound for both
footings. Information only; adopts nothing; no gate word moves; frozen v3s kappa = 1/2 FITTED; footings never pooled.
