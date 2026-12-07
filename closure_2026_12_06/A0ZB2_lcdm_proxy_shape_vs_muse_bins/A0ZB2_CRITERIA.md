# A0ZB2: is the MUSE-DARK rise LCDM-shaped? (criteria, frozen before the outcome)

2026-12-06. Owner: "swing another one". Follows A0ZB1 (origin 3bd929a5aa). The record grades MUSE-DARK III
NON-DIAGNOSTIC because LCDM's apparent a0 also rises (real_research/A0Z_MUSE_DARK_III_CONFRONTATION.md,
2026-06-05). This lane asks whether the SHAPE of the four digitised bins matches the record's own LCDM
effective-a0 proxy, beside the flat law and a0 ~ H(z). Adopts nothing. LCDM has no a0: the proxy is an
emergent halo-structure scale used as if it were a0 (CFG222's own banner).

## Data: A0ZB1's four bins, unchanged (Alcock 2026 Table 1; c68 and c95 readings; sigma = mean bar).

## Shapes (each with ONE free amplitude, 3 dof; only the shape is tested)
- FLAT: constant.
- H: E(z), Planck Omega_m 0.3153 (as A0ZB1's C).
- P (primary): the record's LCDM-native proxy, zcommon.lcdm_native(z, M = 1e12, dlogc = 0)
  (sonnet55_push/puzzle_32pi/agents/Z1_causal_horizon_a0z/zcommon.py, imported unchanged; CFG222 primary).
- P sensitivities: M = 1e11 and 1e13; dlogc = -0.1 and +0.1. Reported, not graded separately.
- MG (provisional): Magneticum as summarised in the record (CFG545 README: 1.12e-10 at z ~ 0.1, rising
  x ~3 to z = 2), read as a power law (1+z)^g with 3 = (3 / 1.1)^g, g = 1.095. A summary-level shape, not
  read from the simulation; reported with the PROVISIONAL label.

## Words: as A0ZB1 (p >= 0.05 CONSISTENT; 0.0027 <= p < 0.05 DISFAVOURED; p < 0.0027 EXCLUDED AT FACE VALUE).
Headline H1: the word for P under c68. If P reads CONSISTENT, the record's NON-DIAGNOSTIC grade is
SUPPORTED by the bins' shape; if DISFAVOURED or EXCLUDED, the grade's stated reason (an LCDM-shaped rise)
is NOT SUPPORTED by the proxy and must rest on the simulation (Magneticum) alone.
Also printed: the shape-only rise each law predicts across the bins, a0(1.276) / a0(0.503), against the
data's 2.710 / 1.990 = 1.362.

## Control (before the real bins): planted bins = P exactly with real sigmas: P reads CONSISTENT and
FLAT reads EXCLUDED or DISFAVOURED under c68 (the proxy's rise must be detectable at all; if FLAT reads
CONSISTENT on planted P, print LOW POWER and read no H1 word).

---

## RESULT (appended after the run; sections above unchanged)

Control PASSED with power: planted proxy reads CONSISTENT (chi2 0); flat on planted proxy reads DISFAVOURED
(13.4 / 3), so the proxy's rise is detectable at these errors.

Shape only, one free amplitude, 3 dof. Data rise across the bins 1.362.

| shape | rise | c68 | c95 | amplitude |
|---|---|---|---|---|
| FLAT | 1.000 | 28.8, EXCLUDED | 110.8, EXCLUDED | 2.28 |
| H(z) (rho_crit branch) | 1.584 | 5.49, p 0.14, CONSISTENT | 21.1, EXCLUDED | 1.39 |
| P, LCDM-native proxy (primary) | 1.250 | **4.04, p 0.26, CONSISTENT** | 15.5, EXCLUDED | 1.94 |
| MG, Magneticum power law (PROVISIONAL) | 1.575 | 5.48, p 0.14, CONSISTENT | 21.1, EXCLUDED | 1.17 |

Proxy sensitivities (c68): M 1e13 1.32 CONSISTENT; dlogc -0.1 3.06 and +0.1 5.11 CONSISTENT; M 1e11 9.91
DISFAVOURED.

H1: P under c68 CONSISTENT -> the record's NON-DIAGNOSTIC grade is SUPPORTED by the bins' shape. The
proxy fits the shape best of the four, but H(z) sits only Delta chi2 1.45 behind it: the four bins do not
separate LCDM's apparent rise from the rho_crit branch. So A0ZB1's "only rho_crit(z) fits the shape" is not
distinctive: an LCDM-shaped rise fits as well or better. Under c95 every shape is excluded (the bins would
then need more structure than any of these laws). Information, not graded: the fitted amplitudes put
a0(z = 0) at 1.94 (proxy), 1.39 (H), 2.28 (flat), against SPARC 1.20 +- 0.26 (sys). Adopts nothing.
