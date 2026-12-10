# CLU1 departures from FROZEN_CRITERIA.md (origin 30601cc146)

Each written before the CLU1 number it touches was read.

- **D0 (wording, no effect).** Criteria section 3, Q1a, carries a stray phrase ("F9 is not used") from an edit that did
  not apply before the commit. The test list it ends with is the one run: 8 family-level tests on F1, F2, F3, F4, F5,
  F6, F8 and youth class.
- **D1 (HUD rows; the count corrected after the run).** The criteria name RAW10's table for the HUD residuals and LAW2's build for their features. RAW10's
  frozen quality rules keep 91 of the 105 HUDs (the "105" in the criteria is the parent sample). CLU1 builds the 91 rows
  from RAW10 as SOC1 does (M_gas = 1.33 x 2.356e5 D^2 S, M_* = M_b - M_gas, inclination from q by LAW2's `incl_q`), with
  r_h from the record's HUD table. K0's HUD reference is SOC1's K0 (-0.5066, printed to 4 decimals / -0.54489...), held
  to the record's printed digits (5e-5).
- **D2 (lensing family point).** Q1 takes one point per family. For G11a the graded row (FBR1 audit, processed B21) is
  that point, from its four radius groups inside 1.1 Mpc; the 1.3-2.7 Mpc group (MODEL-TERM) and RAW11's raw rows are
  shown beside and in a sensitivity line, not in the 34 tests.
- **D3 (G10d features).** The ellipticals' features are computed from QX18's own Humphrey mass models at 4 R_e (Kroupa
  M/L), gas fraction 0 (the record's stars-only reading; EIM2 voided the "gas as read" rows).

Found after the run of record was read (stated as such; they change how the frozen output is read, not the output):

- **E1 (F8 is circular as frozen).** F8 = log(H0 t_dyn) with t_dyn = R / sqrt(g_obs R). g_obs = g_pred x 10^res, so at
  fixed F1 and F6, F8 carries -res/2 by construction. The frozen Q1c F8 test (rho -0.79 / -0.80, "Holm") is an
  identity, not a clue. Post hoc P3 rebuilds F8' from g_pred: pooled rho -0.12 / -0.13 (p 0.045 / 0.032), within
  families +0.06 / +0.05 (p 0.33 / 0.39). Read F8 as NOT A CLUE.
- **E2 (Q1d's G11a sign).** The frozen rule takes G11a's sign from its graded 0.5-1.1 Mpc group (|Z| >= 2: positive).
  The code bootstrapped all ten G11a rows (FBR1 and RAW11, both corners of the sign) and read 0. With the frozen rule:
  canonical 9 of 11 concordant (p 0.033), alt 8 of 11 (p 0.113). The word is unchanged (NOISE: neither run survives
  Holm, and alt is above 0.05).
- **E3 (K2 fails, and why).** K2 shuffled features within each family, as the criteria's "within-footing" shuffle was
  coded. The pooled per-object tests (Q1c) then keep every family's offset, and 200 of 200 shuffles leave a Holm
  survivor (F2, F3, F8 in all 200; F9 in 137). Under a global shuffle the rate is 0 of 200 for every Q1c feature, and
  the single-family Q2 tests alone are calibrated (4 of 200). So Q1c's per-object p-values measure the differences
  between families, counted ~300 times (pseudo-replication). **Q1c's three Holm survivors are therefore not read as
  SIGNIFICANT.** The run of record exits 1 on K2, as the criteria require. Post hoc P2 repeats Q1c inside families
  (each family demeaned): F2 +0.06 / +0.05, F3 +0.11 / +0.11 (p 0.08 / 0.07), F7 +0.15 / +0.14 (p 0.017 / 0.021),
  F9 -0.10 / -0.10. None survives 0.05/34.
