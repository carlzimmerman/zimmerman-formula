# CRL1 RESULT: a Maxwell curl stiffness on the polarization leaves a thin disc's rotation curve unchanged at both ends of m_P (2026-11-30)

The construct tested carries NEON07's new constant zeta_P. This lane adds no constant to the record's action.

Written by Claude (Opus) as a test lane on NEON07 part C, item C6 ("transverse wrecks discs": the premise was verified,
the size was not).
- Criteria: `FROZEN_CRITERIA.md`, sha256 4d59fa96de06a1b41500ff991b932dce3da5eb7a4e6eee670efa7644b6f48c67. Frozen
  2026-11-30T02:33:27Z and committed alone (520a17cbe0) before any script.
- Amendments: `AMENDMENTS.md`. A1-A4 are numerical fixes made before any graded number was read (refinement, a
  round-off floor, QX4's tolerance, and the stop rule 1e-9 in place of 1e-11). The POST HOC notes PH1-PH3 are kept
  apart and change no word.

Cold dark energy is a gravitating field component, never a particle. Footings: canonical a0 = 9.3603e-11, alt
1.1312e-10 m/s^2, never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing. Nothing here says the data favour the
framework or LCDM.

## 1. Words

| end of m_P | canonical | alt |
|---|---|---|
| escape, m_P = 2965 per Mpc (lambda = 1/m_P = 0.3373 kpc) | **DISC UNCHANGED**: D = 5.2e-4 dex, 0.009 of the SPARC line 0.0560 | **DISC UNCHANGED**: D = 5.1e-4 dex, 0.009 of 0.0558 |
| propagation, m_P = (c 1 Gyr)^-1 (lambda = 306.6 Mpc) | **DISC UNCHANGED**: D = 7.7e-3 dex, 0.138 of 0.0560 | **DISC UNCHANGED**: D = 8.7e-3 dex, 0.156 of 0.0558 |
| KA1 spherical / KA2 zeta_P = 0 = QX4 / KA3 limit = curl-free solver | PASS / PASS / PASS | PASS / PASS / PASS |
| MT1 (sign of zeta_P flipped) / MT2 (QUMOND read as the limit) | BITES / BITES | BITES / BITES |
| Lean `CRL1.lean` (12 theorems) / `CRL1_MUTATE.lean` | exit 0 / exit 1, 12 errors (one per theorem) | |

D is the largest |delta log v| over the three cells and over 30 radii from 1 to 30 kpc, on the graded rung (240, 72).
The check rung (360, 108) gives D = 5.24e-4 / 7.74e-3 (canonical) and 5.14e-4 / 8.73e-3 (alt), the same words. Every
graded and check-rung solve converged.

Frozen priors against the outcome:
- Escape end: UNCHANGED 55 %. Result: UNCHANGED.
- Propagation end: CHANGED 60 %. Result: UNCHANGED, but within a factor 1.3 of the line.

## 2. The physics computed

Static, weak field, gamma_L = 0, mu_K = 0, with Q = K P:

    lap Phi = K rho_b + div Q,    grad Phi = Q/(1 - s) + lambda^2 curl curl Q,    s = |Q|/a0,    lambda^2 = zeta_P/K = 1/m_P^2

- At static order the Maxwell term adds zeta_P curl curl P to the P equation, as the question says.
- With Y = grad Phi - lambda^2 curl curl Q, the law becomes div[mu(|Y|/a0) Y] = K rho_b exactly at every zeta_P
  (Lean `divfree_shift`). The curl term moves the field the law acts on from grad Phi to Y.
- zeta_P = 0 gives the record's disc law, AQUAL with mu = x/(1+x) (KA2).
- zeta_P -> infinity forces P = grad psi, so Phi = Phi_N + psi with div[a0 s^2/(1 - s) n] = K rho_b (Lean
  `curlfree_flux`). This curl-free-P form is a third member of the family: it differs from QUMOND by 2e-3 to 9e-3 dex
  (MT2) and from AQUAL by up to 8.7e-3 dex.
- All three forms agree exactly in spherical symmetry (KA1).
- Q_phi = 0 in axisymmetry.

## 3. delta log v = log10 v(lambda) - log10 v(0), in the plane (dex)

Discs: purely stellar, rho proportional to exp(-R/R_d) exp(-|z|/h_z), with R_d from Shen (as in EFN1) and
h_z = 0.196 R_d^0.633 (as in QX8).

| cell | R_d / h_z (kpc) |
|---|---|
| 9.4 | 1.253 / 0.226 |
| 10.45 | 1.979 / 0.302 |
| 11.5 | 4.199 / 0.486 |

**Escape end (lambda = 0.3373 kpc)**

| footing, log M_b | 1 kpc | 2 | 3 | 5 | 10 | 20 | 30 |
|---|---|---|---|---|---|---|---|
| canonical 9.4 | +3.55e-4 | +3.07e-4 | +1.70e-5 | -9.03e-5 | -4.48e-6 | -3.27e-7 | -2.99e-7 |
| canonical 10.45 | +2.40e-4 | +2.14e-4 | +8.05e-5 | -1.77e-5 | -2.33e-5 | +1.24e-6 | +4.46e-7 |
| canonical 11.5 | +1.61e-4 | +1.23e-4 | +4.41e-5 | +1.04e-5 | -2.49e-6 | -4.10e-6 | -3.99e-7 |
| alt 9.4 | +3.24e-4 | +3.11e-4 | +1.90e-5 | -8.86e-5 | -4.69e-6 | -4.54e-7 | -3.55e-7 |
| alt 10.45 | +1.81e-4 | +2.46e-4 | +9.65e-5 | -1.97e-5 | -2.50e-5 | +1.06e-6 | +3.52e-7 |
| alt 11.5 | +7.32e-5 | +1.51e-4 | +5.92e-5 | +1.43e-5 | -3.34e-6 | -4.85e-6 | -4.58e-7 |

The maximum is +5.2e-4 (canonical) / +5.1e-4 (alt), at 1.26 kpc in the 9.4 cell.

**Propagation end (lambda = 306.6 Mpc, the curl-free limit)**

| footing, log M_b | 1 kpc | 2 | 3 | 5 | 10 | 20 | 30 |
|---|---|---|---|---|---|---|---|
| canonical 9.4 | -9.10e-4 | +1.27e-3 | +5.09e-4 | -4.58e-4 | -1.11e-4 | +7.96e-5 | +6.43e-5 |
| canonical 10.45 | -5.00e-3 | +3.20e-4 | +1.37e-3 | +5.05e-4 | -7.51e-4 | +6.50e-5 | +1.79e-4 |
| canonical 11.5 | -7.74e-3 | -2.97e-3 | -1.07e-3 | +5.52e-4 | +5.60e-4 | -8.56e-4 | -3.67e-4 |
| alt 9.4 | -8.65e-4 | +1.21e-3 | +4.77e-4 | -4.29e-4 | -1.03e-4 | +7.27e-5 | +5.87e-5 |
| alt 10.45 | -5.27e-3 | +3.59e-4 | +1.40e-3 | +4.89e-4 | -7.19e-4 | +6.03e-5 | +1.65e-4 |
| alt 11.5 | -8.72e-3 | -3.35e-3 | -1.20e-3 | +6.16e-4 | +5.76e-4 | -8.50e-4 | -3.46e-4 |

The maximum is -7.74e-3 (canonical) / -8.72e-3 (alt), at 1.00 kpc in the 11.5 cell.

**Ladder (reported, not graded).** max |delta log v| over 1-30 kpc at lambda_esc x 1 / x 10 / x 100 / lambda_prop:
- canonical: 9.4: 5.2e-4 / 1.24e-3 / 1.30e-3 / 1.30e-3; 10.45: 3.4e-4 / 3.95e-3 / 4.99e-3 / 5.00e-3; 11.5: 2.4e-4 / 4.93e-3 / 7.67e-3 / 7.74e-3.
- alt: 9.4: 5.1e-4 / 1.19e-3 / 1.24e-3 / 1.24e-3; 10.45: 3.4e-4 / 4.28e-3 / 5.27e-3 / 5.27e-3; 11.5: 2.3e-4 / 5.76e-3 / 8.66e-3 / 8.72e-3.
- QUMOND against AQUAL, for scale: canonical 6.9e-4 / 3.5e-4 / 2.7e-4; alt 7.6e-4 / 3.8e-4 / 3.8e-4.

## 4. Known answers and twins

- **KA1, spherical Plummer** (log M 10.45, b = 2 kpc, deposited exactly spherically): the curl term changes v by at
  most 7.7e-13 / 8.5e-13 dex (canonical, escape / propagation) and 9.5e-13 / 1.2e-12 dex (alt), against a line of
  1e-7. The lambda = 0 curve meets the algebraic law to 3.3e-4 / 3.2e-4 dex (line 0.005). **PASS.**
- **KA2, zeta_P = 0 recovers the record's disc law**: this solver against QX4's aqual.solve on the same grid and masses
  differs by at most 1.6e-4 / 2.1e-4 / 2.7e-4 dex per cell (canonical) and 1.5e-4 / 2.0e-4 / 2.7e-4 (alt). Line 0.005.
  **PASS.**
- **KA3, huge stiffness = the curl-free-P solution**: the lambda_prop solve against the independent curl-free solver
  differs by at most 7e-12 dex in every cell on both footings. Line 1e-4. **PASS.**
- **MT1, sign of zeta_P flipped** (graded by the trial-mode test): a discrete transverse mode (relative divergence
  9e-16), a bump of width 0.05 kpc at R = 5, z = 0.1 kpc in the 10.45 cell.
  - Its second variation is +4.89e9 with the true sign and -4.89e9 with the flipped one, also with the longitudinal
    1/(1-s)^2.
  - With the flipped sign the energy is unbounded below. **BITES** on both footings.
  - The twin's Picard did not converge in any cell (reported, PH3).
- **MT2, QUMOND read as the huge-stiffness end**: it differs from the lambda_prop solve by 2.0e-3 / 5.3e-3 / 8.0e-3 dex
  (canonical) and 2.0e-3 / 5.6e-3 / 9.1e-3 (alt), so it fails KA3's 1e-4 tolerance. **BITES**: KA3 has teeth.

## 5. Said plainly

- **A Maxwell kinetic term for P does not wreck discs at either end of m_P.**
- The curl stiffness ratio 1/(m_P L)^2 is huge on the propagation side. But what it does is force P to be curl-free,
  and a curl-free P changes a disc's rotation curve by less than 0.009 dex anywhere from 1 to 30 kpc. That is 14-16 %
  of the SPARC rms line.
- On the escape side the change is 5e-4 dex, about 1 % of the line, as a perturbation of order lambda^2/h_z^2 would
  suggest after integration.
- **NEON07 C6's "transverse wrecks discs" is therefore not borne out in size.** Its premise holds: the law's P has
  curl off spherical symmetry, and suppressing it does move the curve. But the move is a few thousandths of a dex,
  concentrated in the inner 1-3 kpc of massive discs. Beyond about 10 kpc it is below 1e-3 dex.
- The huge-stiffness theory is neither AQUAL nor QUMOND, and it differs from both by about as much as they differ from
  each other.
- The margin at the propagation end is thin (PH1): 7.7e-3 / 8.7e-3 against 0.01, rising with mass and with h_z / R.
  The question is answered as frozen. A bulge, gas, a thicker disc, R < 1 kpc or a heavier cell was not tested.

## 6. Limits

- Static, weak field, gamma_L = 0 (the screening stiffness is dropped), mu_K = 0, axisymmetric, plane-symmetric,
  isolated (no external field).
- Purely stellar exponential discs. R_d from Shen et al. 2003 is as quoted from memory in EFN1, so it is PROVISIONAL as
  a literature relation and is used only as a record-like scale. No SPARC galaxies were re-graded: the comparison with
  the 0.0560 / 0.0558 line is of sizes, not a re-fit.
- Graded at 1-30 kpc only. Picard converged to 1e-9 in s on faces at r >= 0.3 kpc (A2, A4). The canonical 9.4 cell's
  graded lambda = 0 part comes from the first launch, converged to 1e-11 (A4).
- The ladder stops at 100 lambda_esc. lambda_prop is solved directly in mixed form and checked against the curl-free
  solver (KA3).
- m_P is the construct's own constant. Neither end is derived.

## 7. Files

- `FROZEN_CRITERIA.md`, `FROZEN_SHA256.txt` (committed alone); `AMENDMENTS.md` (A1-A4; POST HOC PH1-PH3)
- `crl1.py` (solver), `crl1_grade.py` (words); `crl1_grade.out` / `crl1_grade.json`; `parts/*.json` (every solve)
- `run_ka1.log`, `run_disc_canonical.log`, `run_disc_alt.log` and the `*_time.txt` files; `attempt1_floor/` (the
  stalled first-launch parts, not graded); `run_commands.txt`
- `CRL1.lean`, `compile.txt` (exit 0); `CRL1_MUTATE.lean`, `compile_MUTATE.txt` (exit 1, 12 errors)

kappa = 1/2 and 5.41 FITTED. Adopts nothing. Not theory closed.
