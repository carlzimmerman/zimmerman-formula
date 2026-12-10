# GPB1 frozen criteria (2026-12-10): does the way the HUDs were SELECTED and MEASURED make them look slow?

Committed alone (with `STEP0_LEDGER.md`), before any GPB1 code or number. Any later change is a numbered entry in
`DEPARTURES.md`. Not blind: the author has read RAW10, HIW1, INC2, HCR1, ORI1, TLT1, LAW2 and their numbers.
TEST lane. Information only; adopts nothing; changes no gate word (that is Carl's decision). kappa = 1/2 and 5.41
FITTED. Footings canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2, never pooled. Law nu(y) = 1/2 + sqrt(1/4 + 1/y).
Cold dark energy is a gravitating field component, never a particle. No network, nice, small compute.

## 1. Question

Step 0 found three data assumptions behind the 91 raw HUD rows that no lane has tested and that can be tested on the
data on disk (items 1b, 7c, 10b of `STEP0_LEDGER.md`):
- **1b** the per-galaxy axis-ratio inclination, read on a sample that selection makes richer in face-on discs, with
  ellipticity noise (q is biased low near q = 1) and intrinsic ovalness of face-on discs;
- **10b** detection that depends on the line width, so at fixed flux the slower rotators are kept (the sample sits near
  the limit: RAW10 peak S/N median 5.5);
- **7c** flux Eddington bias near the limit (gas mass read high).

Does a forward model of the selected, measured sample, with every parameter at physically allowed values, move the
HUD offset to the -0.10 line?

## 2. Inputs (read-only)

- `closure_2026_12_09/RAW10_g10c_raw_hi/raw10_table.csv` (91 HUD rows: W50, S, q, sq, D, Mb, R_kpc, Delta_can,
  Delta_alt), `raw10_meas.json` (per-spectrum rms, peak snr), `raw10.json` (stored medians and bootstrap ends),
  RAW10's estimator `delta()` (q0 0.30, central K 0.926, i floor 10 deg), copied verbatim.
- LCDM: `closure_2026_12_09/LAW2_first_principles_search/law2_core.py` (LCU1's machinery, read-only; 8 combinations
  R1-R4 x NFW / DC14, primary R1+NFW), its HUD objects built from the same RAW10 rows.

## 3. Forward model SEL (per object j, per model M)

Reference g_M,j at R_j: the law per footing (point mass, as RAW10), or the LCDM combination's median prediction.
V_M,j = sqrt(g_M,j R_j). A population offset delta (dex in g) is planted. Each candidate draw:
1. V = V_M,j 10^(delta/2 + s e1), e1 ~ N(0,1) (intrinsic scatter s, dex in V).
2. cos i ~ U(0,1); intrinsic disc q_t = sqrt(cos^2 i + 0.09 sin^2 i) (q0 0.30 = RAW10's).
3. Observed q: ellipticity vector (1 - q_t, 0) + face-on ovalness eps_d (fixed amplitude, random angle) + measurement
   noise (sigma_m e2, sigma_m e3); q_obs = clip(1 - |vector|, 0.05, 1).
4. W50 = 2 V sin i / K (K 0.926), times (1 + sigma_W e4).
5. Acceptance (all must hold):
   - detection, one of: none; RAW10's peak rule snr_j (W_j / W) + e5 >= 4; ALFALFA integrated rule
     SN_j sqrt(W_j / W) + e5 >= min(6.5, SN_j), with SN_j = 1000 S_j / W_j sqrt(W_j / 20) / (rms_j sqrt(dv / 10));
   - surface-brightness face-on weight: accept with probability q_t^beta.
6. Flux Eddington (option): the object's gas mass is scaled by max(1 - 2.5 / SN_j^2, 0.5) in BOTH the observed residual
   and the reference (Euclidean counts, N(>S) ~ S^-1.5).
7. Estimator: RAW10's `delta()` on (W50, q_obs), residual against g_M,j.

Statistic: 300 replicas; in each, one accepted draw per object (up to 6000 candidates per object; if fewer than 300
are accepted for any object the corner is flagged and dropped from the word, and the count is printed). E[median] =
mean over replicas of the 91-object median. delta* solves E[median](delta*) = observed median (bisection on
[-1.5, +0.6], tolerance 0.002). The corrected offset is delta*. RAW10's bootstrap ends are mapped through the same
corner to give the corrected interval.

## 4. Allowed values (the corner grid; every corner run per footing)

| parameter | values | why allowed |
|---|---|---|
| s (dex in V) | 0.025, 0.05, 0.10 | BTFR intrinsic scatter ~0.025; 0.10 = 4x |
| eps_d | 0, 0.05, 0.10 | face-on disc ovalness of dwarfs and spirals |
| sigma_m | 0.02 (RAW10 K1 recovery), sq_j (RAW10's isophote half-range per galaxy, upper bracket) | |
| sigma_W | 0, 1/snr_j | width noise |
| detection | none, peak >= 4, ALFALFA | |
| beta | 0, 0.70, 1.12 | HIW1 (0) and HCR1's measured selection margins |
| Eddington | off, on | |

Central corner: s 0.05, eps_d 0.05, sigma_m 0.02, sigma_W 1/snr_j, peak >= 4, beta 0, Eddington on.

## 5. Word per footing (G10c-DATA)

Lift = delta*_best - observed median, where delta*_best is the highest corrected offset over all corners not flagged.
- **CLOSES** if delta*_best >= -0.10;
- **PARTIAL** if delta*_best < -0.10 and lift >= +0.05;
- **DOES NOT MOVE** if lift < +0.05 (including negative);
- **NOT EVALUABLE** if any control in section 6 fails.
Printed beside: the central corner, the least favourable corner, the mapped interval, and (information) the best lift
added to RAW10's post hoc all-favourable -0.358 / -0.396.

LCDM like for like: the same forward model with the LCDM reference, for all 8 combinations, at the central corner and
at the law's best and worst corners (per footing). LCDM word on the same rule (FITS if >= -0.10).

## 6. Controls

- **K0**: RAW10's estimator on RAW10's table reproduces the stored medians -0.5066 / -0.5449 to 0.002; LCU1's own HUD
  table R1+NFW gives -0.6616 (LAW2's K0) to 0.002; LAW2's R1+NFW raw-HUD median -0.5542 to 0.002.
- **K-ident**: with s 0, eps_d 0, sigma_m 0, sigma_W 0, no detection, beta 0, Eddington off, delta* equals the observed
  median to 0.02 on both footings.
- **K-plant**: 20 pseudo-observed samples (one accepted draw per object) planted at delta_true 0.00 and at -0.50 with
  the most selective corner (s 0.10, eps_d 0.10, sigma_m sq_j, sigma_W 1/snr_j, ALFALFA, beta 1.12, Eddington on);
  each recovered with that corner; the mean of delta* - delta_true is within 0.03 for both truths (canonical).
- **MUTATE** (`MUTATE=1`): the generator plants Newton (nu = 1) while the recovery keeps the law; K-plant at
  delta_true 0 must then FAIL (mean recovered far from 0) and the script must exit 1.
- **Lean**: `GPB1.lean` maps each footing's printed delta*_best and lift (x1000, rounded) to its word by `decide`,
  exit 0; `GPB1_MUTATE.lean` flips the canonical word, exit 1.

## 7. By-hand guess (before any code)

DOES NOT MOVE on both footings. 10b: at most -0.75 ln10 s^2 in log V, below 0.04 dex in g even at s 0.10; 7c: about
+0.01; 1b: noise and ovalness make round discs look flatter, so i is overestimated and V underestimated: the correction
lifts, by a few hundredths at sigma_m 0.02 and possibly up to ~0.1 at sigma_m = sq_j with eps_d 0.10 and beta 1.12.
The line is ~0.4 dex away.

## 8. Out of scope, named

Non-circular motions, warps and HI thickness in ring fits (STEP0 items 5, 6) need resolved HI well beyond 3 beams per
radius: VLA 20A-095 B-configuration visibilities of AGC 114905 (~1.04 TB) or higher-resolution MeerKAT / VLA cubes of
the Gault+2021 HUDs. Not on disk; no fetch in this lane.
