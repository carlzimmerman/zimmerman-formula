# DF3D1 frozen criteria: DF2 and DF4 in 3D, with the external field solved (no sweep)

Frozen 2026-12-05 on the owner's "swing em". Committed alone, before any DF3D1 script. kappa = 1/2 and 5.41 FITTED.
Footings never pooled. Rule 6 and P9 ADOPTED; CQ2 UNDECIDED. Adopts nothing. No line here says the data confirm,
support or rule out a theory.

## Why

RB2's static prediction for DF2 and DF4 (sigma_pred about 20 / 19 km/s) is the dwarf's isolated law cut at its tidal
radius, with no external-field effect. MVG1's swept (Newton) prediction (7.3 / 7.1 km/s) fits them. SKM1 / SKM2 / SKA1
found no sweep key.

At NGC 1052's projected distance, though, the host's law field is several times DF2's internal field. The record's own
field equation (D10's native solver) then lowers the prediction with no sweep at all. Whether that applies depends on
the 3D distance, which the literature leaves open at the Mpc level.

## Inputs (fixed now)

**From RB2, as copied in MVG1's `mvg1_rb2.py`.**
- DFG: DF2 has Ms 2.0e8, Re 2.0 kpc and sigma_obs 8.5 (+2.3 / -3.1); DF4 has Ms 1.5e8, Re 1.6 kpc and 6.3 (+2.5 / -1.6).
- MH_1052 = 1e11 Msun (law mass), with brackets x 0.5 and x 2.
- The projected distances d_proj_kpc as RB2 computes them (MVG1's ON json).

**Distances (Opus look-up, 2026-12-05, primary-text verified unless noted).** Three scenarios, each Gaussian:

| scenario | DF2 | DF4 | NGC 1052 |
|---|---|---|---|
| S-HST | 21.7 +- 1.2 (Shen+2023, 2309.08592) | 20.0 +- 1.6 (Danieli+2020, 1910.07529) | 20.4 +- 1.0 (van Dokkum+2018 group value) |
| S-JWST | 17.6 +- 0.6 (Tang+2026, 2606.05144) | 20.0 +- 1.6 | 17.9 +- 0.5 (PNLF, Jacoby+2024, 2309.11603) |
| S-SBF | 21.7 +- 1.2 | 20.0 +- 1.6 | 21.3 +- 1.7 (Tang+2026 SBF) |

d3 = sqrt(d_proj^2 + (1000 (D_dwarf - D_1052))^2) kpc, with 20,000 draws per scenario (seed 20261205).

## The three states (per footing), the Wolf estimator sigma^2 = r12 g(r12) / 3 with r12 = (4/3) R_e, as RB2

- **N (swept):** Newton on the stars.
- **ISO:** the dwarf's own law, isolated (x_e = 0). This is RB2's iso.
- **EFE (static, no sweep):** D10's native solver (`d10_solver.py`, imported unedited).
  - Plummer a = R_e, y = G Ms / (a^2 a0), Lam = L* / a at the footing's L* floor (21.68 / 22.85 pc).
  - x_e = g_law(d3) / a0, where g_law is the host's isolated law field at d3:
    g_law = (g_N + sqrt(g_N^2 + 4 g_N a0)) / 2, with g_N = G MH_1052 / d3^2.
  - The field g(r12) is the solved monopole.

## Outputs and words (per galaxy, per footing)

- z = 2 ln(sigma_obs / sigma_pred) / (2 e / sigma_obs), with e the lower error if sigma_obs > sigma_pred and the upper
  error otherwise (RB2's rule). A state is consistent if |z| < 2.
- **The curve:** sigma_EFE and z_EFE on a log grid of d3 from 50 to 3000 kpc. d3_max is the largest d3 at which EFE is
  consistent (with the MH brackets).
- **At projection (most favourable):** is EFE consistent at d3 = d_proj?
- **Per scenario:** the median d3 with its 16-84 % range, and P_EFE, the fraction of draws in which EFE is consistent.

**Galaxy word:**
- EFE SUFFICES (NO SWEEP NEEDED) if P_EFE >= 0.5 in all three scenarios;
- EFE FAILS if P_EFE < 0.5 in all three, or if EFE is inconsistent at projection;
- DISTANCE DECIDES otherwise.

**Lane word:** both galaxies EFE SUFFICES -> STATIC FORM B HOSTS DF2 AND DF4; either one EFE FAILS -> STATIC FORM B
DOES NOT; otherwise DISTANCE DECIDES.

## Gates

- K1: ISO and N reproduce RB2's sigma_pred_iso and sigma_pred_N (MVG1's ON json, df block) to 2 %, both galaxies,
  canonical.
- K2: every solve converges (scaled residual < 1e-10).
- K3: at d3 = 3000 kpc, EFE tends to ISO within 5 %; at the strongest field on the grid, EFE lies between N and ISO.
- MUTATE (separate output): x_e multiplied by 0. EFE must equal ISO to 1 %, and P_EFE must drop.

## What this does not do

It does not decide the distances. It does not model tides beyond what RB2 graded (RB2: TIDES CANNOT REACH at
projection), anisotropy, or DF2's globular-cluster tracer population. It adopts nothing.
