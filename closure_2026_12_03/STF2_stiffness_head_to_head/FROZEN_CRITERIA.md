# STF2 frozen criteria: form B's two stiffness points, P0 against P9, side by side

2026-12-03. Committed alone, before any STF2 script or STF2 number exists. TEST lane, not blind. Every data line below
is on the record, and STF1 (origin 26217ef873) is known. Requested by the coordinating session on the owner's words
"test both", 2026-12-03.

Adopts nothing. Footings canonical / alt, never pooled. kappa = 1/2 and 5.41 FITTED. Rule 6 stays ADOPTED and is in
force at both points. Cold dark energy is a gravitating field component, never a particle. Compute: seconds, own ODEs,
no CLASS or CAMB runs (a heavy shell build is running elsewhere).

## 0. The two points

- **P0** = the current adopted point, v3s mu_K < 0.1 per Mpc. It is graded at mu_K = 0.1, the edge least harmful to
  P0, and at 0.05 (RPS1's reading). P0's word on a row is its word at 0.1. Where a PASS on the record rested on the
  cold part being w = 0 dust, the row is recomputed at P0's stiffness, never carried.
- **P9** = mu_K = 1e9 per Mpc.
- Everything else is as adopted at both points: kappa 1/2, X 5.41, k 3, XJ1 exact junction, L* 25 pc, eta 1,
  f_hot 5.41, n 6, b rho_DE.

## 1. Physics (from the record)

- The K(Q) dust is an n = 1 polytrope.
  - Its FRW behaviour: w(a) = w0 a^-3 with w0 = I0 / (4 mu_K^2) and I0 = 3 (H0/c)^2 Omega_d.
  - Its sound speed: c_s^2 = 2 w c^2 = 4 pi G rho_d / mu_K^2, with physical Jeans wavenumber mu_K (KQ1 section 1;
    KD1 `kd1.py:134-142`).
- Its total energy density is rho_d c^2 (1 + w), because a Gamma = 2 fluid has internal energy u = P = w rho c^2.
- Background per footing is KD1's QX15 theta (as STF1). omega_b is 0.022358 (canonical) / 0.022350 (alt).
- Linear growth, dust plus baryons, physical-Jeans form (both points, same code):
  - delta_d'' + 2 H delta_d' = 4 pi G (rho_d delta_d + rho_b delta_b) - c_s^2 (k/a)^2 delta_d
  - delta_b'' + 2 H delta_b' = 4 pi G (rho_d delta_d + rho_b delta_b)
  - Baryon pressure is neglected (below the baryon Jeans scale it is not needed for the rows here).

## 2. Rows

### Block S: STF1's rows

S1-S7 and A1-A5 as STF1 froze them. A second caustic reading is added, because the record holds two:

| id | row | line (PASSES iff) | source |
|---|---|---|---|
| S7a | caustics form, X14's reading | not (q_K >= 1 and c_s(rho_fold) >= w_fold) | X14 README.md:95-103 (STF1's S7) |
| S7b | caustics form, polytrope reading | not (k_fold = 2 pi / l > mu_K and c_s(rho_fold) >= w_fold), at l 11 and 156 kpc and rho 1.4e-24 to 2.9e-22 kg/m^3 | KQ1 section 1 / QX3 D1-D3: a pressure-supported (Jeans-stable) region does not fold |

The word for S7 is PASSES if both readings pass and FAILS if both fail. If the two disagree it is NOT DECIDED (the
record's readings disagree). Rule 6's R_3 is a caustic of the clock's infall. So every rule-6 row at a point whose S7
is not PASSES carries that caveat.

### Block C: cosmology and structure rows where the stiffness can matter

| id | row | P9 | P0 (recomputed) | line |
|---|---|---|---|---|
| C1 | BAO, DESI DR2 13 numbers (CFG681 table, CSA1 covariance build) | recomputed by the same code; known answer: CSA1's form B chi^2 10.65 / 13 must be reproduced within 1.5 | r_d and distances with the stiff term in H(z); z_drag fixed at the P9 value (generous to P0) | PASSES iff chi^2 <= 22.36 (13 dof, 95 %) |
| C2 | DESI DR1 f sigma8 (CO2 P3) | carried: chi^2 1.95, every pull <= 2, PASS (CO2 co2_rows.json) | f sigma8 = P9's CO2 value x R(z), where R(z) is the P0 / P9 ratio from the growth ODE | every pull <= 2 (CO2's line) |
| C3 | PR4 CMB-lensing amplitude (CO2 P2) | carried: 0.9928 +- 0.0239, PASS | data / prediction = 0.9928 / A_ratio, width 0.0239 / A_ratio. A_ratio is the Limber ratio of C_L^phiphi over L 40-400 (P0 over P9, same P9 spectrum) | within 2 sigma (CO2's line) |
| C4 | S8 against raw KiDS-1000 (CO2 P4) | carried: EXCLUDED AT 3 SIGMA as frozen (TENSION post hoc); sigma8 0.8271 is 5.6 KiDS widths above 0.7358 +- 0.0162 | sigma8_P0 = 0.8271 x the sigma8 ratio; distance from 0.7358 in KiDS widths | PASSES iff within 3 widths (a simplified stand-in for CO2's chi^2 rule, stated as such) |
| C5 | cluster counts / halo mass function | no graded form B row with data on the record: NOT GRADED | Press-Schechter n(> M) ratio P0 / P9 at M = 1e14.5 and 1e15 Msun/h, z = 0, printed as information | none |
| C6 | forest at flux level (XJ1 A5, k = 3) | carried: HOLDS AT FLUX LEVEL, fragile (both footings); matter level 2.87 PASS canonical / 6.37 FAIL alt | the frozen forest line is S3 (c_s at z 2 <= 13 km/s). The cold part's linear power at z 2.5, k = 1 per Mpc, P0 / P9, is printed beside | P0 word = S3's word |
| C7 | high-z lensed rotators (L189Z1) | carried: Delta = 0.00 dex, no retained halo, every target inside R_3 | the same check: does any input of L189Z1 take mu_K? (v*(z) = a0 / (10 (1 + X) H0) and R_3 do not) | same word unless an input takes mu_K; S7's caveat applies |

The growth ODE starts at z_i = 10 at both points with the same dust-limit initial conditions (delta proportional to a,
delta_b = delta_d). This is generous to P0. P0's cold part is not dust before z_i, so the real P0 is suppressed more. A
P0 FAIL from a start generous to P0 is a FAIL. P9 ratios are 1 by construction (check).

The P9 spectrum shape is the Eisenstein-Hu no-wiggle transfer function. It is normalised to sigma8 0.8271
(CO2, Omega_m 0.3154, h 0.674). Only P0 / P9 ratios are used.

### Block D: tonight's Gaia DR4 rows

KZD1, LFL1 (via G12), OCR1 H1, and the wide-binary label (G15) are carried with their words. Every one lies inside the
Milky Way's R_3, where rule 6 makes the cold component the law's halo. The stiffness cannot enter at either point,
except through S7's caveat on R_3 itself.

## 3. Output and words

- A two-column table (P0 | P9) per footing. Each cell has its word and its source or recomputation.
- The rows where P0 and P9 differ are named.
- A point "passes everything" on a footing iff every row in S1-S7, C1-C4, C6 and C7 reads PASSES. Carried fails
  (G0, G2, G8, G10, G11, G13, rows 20, 25, 36, the alt matter-level forest) are listed. They are the same at both
  points and do not decide between them.

## 4. Checks

- **K1:** at P9 the BAO code reproduces CSA1's form B chi^2 10.65 within 1.5. The growth ratio at P9 is 1 within
  1e-6. sigma8 normalisation round-trips.
- **K2, independent second path:** a separate script that imports nothing from the first. It recomputes r_d and the
  BAO chi^2 (another quadrature and variable, in ln a), the growth ratios (a hand-written RK4 in ln a, against the first
  path's scipy integrator), A_ratio, the sigma8 ratio and the PS ratio. Agreement within 2 % on every number (5 % on
  the P0 BAO chi^2, an integrand spanning many decades) and the same words; otherwise NO VERDICT on that row.
- **Twins that bite:**
  - T1: P9 run with mu_K = 1e-3 in the growth code only. The sigma8 ratio must fall below 0.5.
  - T2: the stiff term dropped from H(z) at P0. The BAO chi^2 must fall by more than 100.
  - T3: the checker run against a primary output with A_ratio planted x2 must report a mismatch.

## 5. Out of scope

No Boltzmann run (P0's CMB is graded through STF1's S4 / S5), no N-body, no new data, no Lean (nothing is deposited).
Adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED.
