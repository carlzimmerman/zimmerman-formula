# FROZEN_CRITERIA — QW7_RAR_EVIDENCE

Committed ALONE, before any script, number, or figure. Never edited after.
Lane: qwen_4_push/AGENTS_2026_12_12/QW7_RAR_EVIDENCE/.
Purpose: an independent, from-scratch replication of the SPARC radial-acceleration
evidence for the framework's law, and a pre-registered statement of what would count as
evidence against it.

## Data

`real_research/data/sparc_data/*_rotmod.dat` — all 175 SPARC galaxies, no further cuts.
Rows used: r > 0, V_obs > 0, eV > 0, V_gas^2 + V_disk^2 + V_bulge^2 > 0.
Baryons: V_bar^2 = V_gas^2 + U_d V_disk^2 + U_b V_bulge^2, U_b = 0.70 fixed, U_d fitted per
galaxy over {0.20, 0.22, ..., 1.20} (the record's convention). Units: KMS2 = 1e6 /
3.0856775814913673e19 converts (km/s)^2/kpc to m/s^2.
Law: g_law(g_bar; a0) = 0.5 g_bar + sqrt(0.25 g_bar^2 + a0 g_bar).
a0 canonical = 9.360324825027975e-11 m/s^2; alt = 1.1312035414413022e-10 m/s^2.
Footings never pooled.

## Statistic

S = rms over rows of log10(g_obs / g_law), after choosing, per galaxy, the U_d on the grid
that minimises that galaxy's S. The same points are used for every arm.

## Checks (PASS/FAIL, fixed now)

- E1 replicate: fixed-a0 S < 0.0660 dex on BOTH footings (the G10a line).
- E2 mass discrepancy: baryon-only S (g_law := g_bar) > 0.15 dex on both footings.
- E3 knee required: chi2(a0 = 0 -> canonical) > 100 (chi2 = N_rows x S^2).
- E4 intrinsic scatter: robust sigma = 1.4826 x median|residual| < 0.08 dex; the fraction
  of rows within +-0.1 dex and +-0.05 dex is reported.
- E5 scale agreement: the data's own best-fit a0* (grid 0.40..2.50e-10, 121 points, U_d
  refit at every a0) satisfies |a0*/a0_can - 1| < 0.35 OR |a0*/a0_alt - 1| < 0.35; the
  chi2 profile and the Delta-chi2 = 1 half-width are reported; the pull of each footing is
  printed, never pooled.
- E6 stability: leave-one-galaxy-out S spread (max - min over 175 samples) < 0.005 dex.

## Words

EVIDENCE if all six PASS. PARTIAL if E1, E2 and E3 PASS but any of E4-E6 fails.
NO-EVIDENCE if E1, E2 or E3 fails. The word never exceeds the arithmetic.

## Twins (must fail on content)

- T1: drop the a0 term (g_law = g_bar) — must fail E1.
- T2: double a0 on both footings — must fail E1.
- T3: zero the gas velocity in V_bar — must fail E1.

## Controls (must reproduce)

- C1: a synthetic sample with g_obs = g_law exactly gives S = 0 within 1e-12.
- C2: two independent code paths for the residual give identical S (<= 1e-12).
- C3: the row count equals the file's row count summed over the 175 files.
- C4: a0 -> 0 reproduces the baryon-only number of E2 (<= 1e-9 dex).

No network. No fabricated number. Termination line on every file.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
