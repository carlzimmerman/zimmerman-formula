# XF2 RESULT: a SPARC-mass disc arriving with its own standing clock, moving through its host's clock: NOT DECIDED

2026-12-05. **POST HOC, information only: this lane changes no row word and no gate word, adopts nothing, and the frame
convention stays PROPOSED.** kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 9.3603e-11, alt
1.1312e-10 m/s^2). Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle.

Criteria `FROZEN_CRITERIA.md` (e301144cbb, committed alone first). Departures D1-D9 and compute note C-N1 in
`DEPARTURES.md`, each committed alone before use. Code and known answers 7e37143041; grid outputs, controls, twins
12ae007bd9.

## Answer

**The words are NOT DECIDED (ARTEFACT) on both footings.** The frozen twin rule (section 6) applies: the planted
XF1-regime disc (T2, gpar 0.005) reads LOST on the canonical footing but ran away on the alt footing. Apart from that
rule:
- The two low-gpar cells read **LOST** at every readout. These are M1e+08_w90 (gpar 0.09, both footings) and M1e+09_w150
  (gpar 0.16, canonical). Grids A and B agree, the runs are steady, the controls pass, and the uniform start reaches the
  same end state (ATTRACTOR).
- **Every H run with gpar >= 0.16 except M1e+09_w150 canonical ran away.** That is 12 of 14 such runs: M1e+09_w150 alt,
  M1e+10_w250, M1e+09_w90 and M1e+11_w430 on both grids and footings. Each ran away when the standing-clock front reached
  the body, at t = 145-274 of 300 R_A/w. Lag-free force coupling (D7) did not prevent it. Before the runaway these cells
  showed a clear pattern:
  - **Inside about R_A the charge is retained:** f(1 R_A) = 0.89-1.06, and grids A and B agree to <= 0.16.
  - **It falls off beyond about 3 R_A:** f(10 R_A) = 0.13-0.97, f(5 R_d) = 0.14-0.80, and those values were still
    changing.
  - In the median cell M1e+10_w250 (canonical; it stopped at t = 274, 91 % of the run) f* was 1.06 at 1 R_A, 0.63 at
    3 R_A and 0.13 at 10 R_A, with 0.14 at 5 R_d (9.2 R_A). Grid B gave 0.97 / 0.63 / 0.13 / 0.14.
  - That is "kept inside R_A, lost well beyond it". These numbers are information, not words.
- The uniform start builds <= 0.04 of the static phantom at every readout of every cell (XF1's B3 regime). For every
  cell with gpar >= 0.27 the end state depends on the start: a disc that arrives with a standing clock carries charge a
  uniform start never builds.

## Known answers (`xf2_ka.out`)

| KA | result |
|---|---|
| KA1: XF1's code (copy, output folder only) on DFX1 and Sextans | snapshots bitwise equal to XF1's (max rel diff 0); Gauss swept 0.99977 / 0.99978 (XF1 0.9998): PASS |
| KA2: hold at rest, M_b 1e10 | max \|f - 1\| 1.9e-9 / 3.0e-9: PASS |
| KA3 (a): isolated Plummer and point mass on the law | to 2.4e-4: PASS |
| KA3 (b): nonlinear kernel's linear limit | **D2 version FAILED** (far-shell charge ratio 0.425 / 0.421; a quantity that vanishes at leading order). **D3 version FAILED** (axis ratio 1.096 / 0.855 at 88 R_A, an up / down dipole of the nonlinear core; it swaps exactly when A_h is reversed). D4 version PASS: Jacobian equals XF1's D operator to 5e-16, and a weak mass matches XF1's linear phi_t to 4.5e-4 |
| KA3 (c): isolated disc, V_static / V_law at 5 R_d | 1.0055-1.0070 (line 5 %): PASS |
| KA3 (d): hosted / isolated in-plane static boost at 5 R_d | e.g. M1e+10: 3.46 / 3.60 canonical (law 3.55) |
| KA4: planted ring, forces off | speed 0.9994 w: PASS |
| FCG known answer: f = 0 against fcg2.json's L-ACT D | exact in 180 / 180 cells, both footings |

## Words per cell (word at r = 5 R_d; gpar; grid-A f* at 5 R_d; f* = f_H - f_twin)

| M_b \ w | 90 | 150 | 250 | 430 |
|---|---|---|---|---|
| 1e8 | LOST / LOST (0.09; 0.00 / 0.00) | cut (D6) | out of range | out of range |
| 1e9 | ND-ARTEFACT / ND-ARTEFACT (0.44; 0.80* / 0.50*) | LOST / ND-ARTEFACT (0.16; 0.00 / 0.01*) | cut (D6) | out of range |
| 1e10 | out of range | cut (D6) | ND-ARTEFACT / ND-ARTEFACT (0.27; 0.14* / 0.41*) | cut (D7) |
| 1e11 | out of range | out of range | cut (D6) | ND-ARTEFACT / ND-ARTEFACT (0.44; 0.63* / 0.65*) |

Each entry reads canonical / alt. ND-ARTEFACT is NOT DECIDED (ARTEFACT: C3 runaway); alt M1e+10_w250 and M1e+11_w430 also
fail C4. A * marks a value taken at the runaway, not at t_end. 2e11 was cut (D7). After the T2 rule every word reads NOT
DECIDED (ARTEFACT).

## Controls and twins

- **C1, at rest:** all 8 kept mass / footing pairs hold, max \|f - 1\| <= 2.2e-3 and l = 1 drift <= 7e-6. T1 BITES.
- **C2, unforced twin:** \|f_twin\| <= 8e-4 everywhere.
- **C3, runaways:** listed above. No near-vacuum clip and no flag was triggered before a runaway (they are sudden).
- **C4, kernel:** failed chi solves exceed 1 % only in alt grid B of M1e+10_w250 (4.5 %) and M1e+11_w430 (1.3 %).
- **T2:** canonical LOST at 5 R_d (BITES). Alt ran away at t = 1660 of 4999 while still transient: FAILS.
- **T3:** both wrong-sign runs ran away at once (t <= 0.75), so the word change is not judged.

## The member offset with the computed fractions (information; the fractions come from runaway runs)

Information only (`xf2_fcg.out`). The f table is the grid-A f* per cell: before the runaway where one happened, and it
includes the passing host-charge shell at 30 R_A. In place of total loss beyond R_A it gives:
- **Primary cell:** predicted D = -0.086 (canonical) / -0.090 (alt). Total loss gave -0.140 / -0.161.
- **Against the measurement:** the measured D is +0.0034 +- 0.0182 / +0.0039 +- 0.0186. The prediction is 4.9 / 5.0 sd
  below it: **still separated** on both footings. HE5 HIT.
- **Over all 180 cells:** separated at 2 sd in 69 / 73 cells, against 102 / 120 under total loss.
- **Retained fraction at the moved points:** median 0.19 / 0.23.
- **Core:** the "core removed" bracket changes nothing beyond the fourth decimal.

## Clause (4) of FCG1's PROPOSED convention, and XF1's rows

- **Clause (4):** NOT DECIDED by the action in this regime. No cell with 0.1 <= gpar <= 1 has a word other than NOT
  DECIDED. Before the runaways, the computed pattern is the boost held inside about R_A and mostly gone at a few R_A.
  That pattern is closer to FCG1's L-ACT boundary than to clause (4)'s own region min(R_3, r_J). Even with these partial
  fractions, the predicted member offset stays separated from the measured one at the primary cell. Proposes nothing.
- **XF1's dwarf and UDG rows** (gpar <= 0.009) are outside this regime and unchanged. The two decided cells here
  (gpar 0.09, 0.16) read LOST, the same direction as XF1.

## Hand estimates

- HE1: HIT on the 3 decided cells, not markable on the rest.
- HE2: not markable (no cell with gpar >= 1 after D6).
- HE3: not markable (point-mass runs dropped, D9).
- HE4: HIT.
- HE5: HIT.

## Limits

- **Face-on motion only.** The edge-on case and a perpendicular host field are not axisymmetric (NOT RUN).
- **Graded gpar range 0.09-0.44** (D6 / D7). The movers reach 1.85.
- **The standing-clock start** sweeps the host's background charge inside r_s into a shell that passes the readouts
  (f(30 R_A) up to 2.6). It is reported as f_q.
- **Inertia.** XF1's split is kept: the phantom is a massless tracer, and inertia sits in the background q.
- **Shocks.** The Euler-HLL shock rule is XF1's, not a Hamilton-Jacobi one.

## Compute

- **Process time:** 9.65 process-hours, 56 finished runs, at most 4 processes, `caffeinate -i nice -n 17`.
- **Wall time:** about 10 h. The budget was overrun under a machine load of about 17 on 16 cores, and there was a pause
  for the disk floor (C-N1).
- **Disk:** work/ 209 MB (git-ignored); free disk was 158.2 GB at the end, above the 157 GB floor; no run was started below it.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
