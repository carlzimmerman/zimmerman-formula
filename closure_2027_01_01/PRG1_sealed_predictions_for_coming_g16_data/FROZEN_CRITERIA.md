# PRG1 frozen criteria: sealed predictions for G16 data still to come, and a minimum-power line for G16-P

Written 2027-01-01 about 12:35 UTC (clock read first) and committed alone, before any fetch, any program of this lane
and any number of it. Canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2, never pooled. kappa = 1/2, 5.41 and
L* FITTED. The action on record (STA1's push with the even clock, OWH14; decision of 26 December) at rest; cold dark
energy, never a particle. **This lane grades nothing. Information only; adopts nothing; no gate word moves.** The
minimum-power line of section 6 is a PROPOSAL; only Carl adopts gate rules.

## 0. What the lane is for

Carl's decision of 2027-01-01 (`closure_2026_12_31/ODF1_off_disc_field/CARLS_DECISION_2027-01-01_G16P_FLATTENED_SHAPE_COUNTS.md`,
with its correction): under G16-P a blind grade of the one shape the action on record fixes for charge at rest (ODF1's
flattened shape) counts. This lane freezes, before any such data are read, what that shape and its rivals predict for
every kind of G16 data that may come: (i) line-of-sight accelerations of binary pulsars not yet used, (ii) vertical-force
profiles K_z(R, |z|) from Gaia DR4 or other dynamics papers. It also freezes how much power a data set must have before
a G16-P grade of it can read PASSES.

## 1. Blinding (strict)

- Never read, for any pulsar predicted here, any measured acceleration, orbital period derivative (PBDOT), spin period
  derivative (P1, Pdot), or their errors; nor any measured K_z, Sigma(<z) or vertical-force result of any paper.
- Pulsar positions and distances come from the ATNF Pulsar Catalogue only, with an explicit column list: JNAME (NAME),
  RAJ, DECJ, GL, GB, PX and its error, DIST, DIST_DM, DIST_A, PB, BINCOMP, TYPE, ASSOC, SURVEY. No other column is
  requested. The spin period P0 is not requested, so "millisecond" cannot be decided from the fetch: every binary
  pulsar (PB present) outside globular clusters is predicted, and BINCOMP is carried as information.
- Fetched files live outside the repository in their own new, empty directory; Python that reads them runs with `-I`.
  A fetch log (URL with its column list, UTC time, sha256, no home paths) is committed. If anything beyond the listed
  columns is seen, a `BLIND_NOTE_<n>.md` says what, and the pulsars concerned are flagged NOT BLIND in every output.
- For the error-size forecast of section 7 only, the ERROR columns of the seen sets' committed open lookups are read
  (PSR1's `psr1_open_lookup.csv`, DPS1's `dps1_open_lookup.csv`; they hold no measured value). Those pulsars are
  excluded from the predictions, so this does not unblind any predicted pulsar.

## 2. Which pulsars are predicted

From the ATNF fetch: every row with PB present, whose ASSOC does not name a globular cluster (ASSOC containing "GC"),
and which is not excluded here. **Excluded (seen or used):** PSR1's 69 rows (29 distinct pulsars, names and aliases as
DPS1 section 2 normalises them: B1259-63 = J1302-6350, B1534+12 = J1537+1155, B1913+16 = J1915+1606, J0737-3039A/B);
every pulsar named in DPS1's open lookup (all of Donlon et al. 2025's catalogue, whether graded or dropped);
J0125-2327; J1741+1351; any row within 0.2 deg of a PSR1 position. **J1125+7819 is included** (correction section of
Carl's decision). The excluded list and the reason for each drop are written to a file.
Memberships of timing arrays (NANOGrav 15-year, EPTA DR2, PPTA DR3, InPTA, MeerKAT MPTA) are flagged from a name list
written here from memory, labelled "memory, unverified"; the flag selects nothing.

## 3. Distances and the predicted band

- **Parallax**, if PX > 0 and PX / PX_ERR >= 3: d50 = 1/PX, d16 = 1/(PX + PX_ERR), d84 = 1/(PX - PX_ERR) (kpc, PX in
  mas); fractional error f_d = PX_ERR / PX.
- else **DIST_A** (an independent distance) if present: d50 = DIST_A, f_d = 0.2, d16 = d50 (1 - f_d), d84 = d50 (1 + f_d).
- else **DIST_DM** (YMW16 in ATNF) if present: d50 = DIST_DM, f_d = 0.3, d16, d84 as above.
- else **DIST** if present: as DIST_DM (f_d = 0.3). Else NO DISTANCE, not predicted.
- Each model is evaluated at d16, d50, d84; the value is the one at d50; the band is [min, max] of the three.

## 4. Models (each footing alone; each baryon row alone)

Frame, sign and projection as ODF1 and PSR1: a_los = [g(X) - g(Sun)] . n, n = (-cos b cos l, cos b sin l, sin b),
X = Sun + d n, Sun = (8.122, 0, 0) kpc, z_Sun = 0; positive = away from the Sun.

- **ODF1 (the fixed flattened shape, the object of G16-P):** ODF1's solver `odf1_solver.py`, imported unchanged,
  eps = 0.003, grid f = 1, on its five frozen baryon rows (McMillan 2017 and the four halo-free census rows). The
  solved potentials are saved in the lane with sha256. Evaluated where R <= 30 kpc and |z| <= 10 kpc.
- **RM-v, RM-phi, the exact field (EF), the predicted halo (H_M085, H_M101, H_M117, H_M138), Newton on baryons (N):**
  the record's tables through a copy of DPS1's `g3`/`dalos` (PSR1's `psr1_fields`, DPS1's `dps1_cold_mass.json`), on
  the four census rows. Covered where R 1 to 16 kpc, |z| <= 5 kpc and 0.55 <= r <= 17.45 kpc; else NOT COVERED.
- **Beside, information:** RM-v on the McMillan row through ODF1's own `RMv` class; the halo and EF on McMillan
  (PSR1's `mcm` tables).
- Census rows are paired by name: ODF1's low / middle1 / middle2 / high = R_Lian_F_Lia / R_Lian_F_Val / R_APO_L_Lia /
  R_APO_L_Val.

## 5. Vertical-force predictions (data kind ii)

On R = 4 to 16 kpc (step 0.5) and |z| = 0.2, 0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 2.0, 2.5, 3.0 kpc, each model, row and
footing: K_z/(2 pi G) = -g_z/(2 pi G) in Msun/pc^2, and the total dynamical surface density within +-z,
Sigma(<z) = K_z/(2 pi G) - (1/(4 pi G)) int_{-z}^{z} (1/R) d(R g_R)/dR dz', by central differences in R (h = 0.05 kpc)
and Simpson's rule in z (201 points). Also the Bovy and Rix style profile K_z(R, 1.1)/(2 pi G) on the same R grid, and
the ratio K_z(R0, 2.0)/K_z(R0, 1.1). Models: ODF1, RM-v, RM-phi, EF, halo (four masses), N; same rows as section 4.
Printed: which quantity separates ODF1 from the round reading and the halo by the largest fraction of ODF1's own row
spread, and the precision needed (the gap of section 6 applied to K_z).

## 6. Minimum-power line for any future G16-P grade (PROPOSAL for Carl's adoption)

Gap of a datum i against a rival X (X = RM-v or the halo): gap_i,X = min over the four census rows r (and, for the halo,
over the four masses) of |ODF1_r(i) - X_r(i)| at the datum's position (d50 for a pulsar).

- **PL1, a datum counts.** A pulsar (or K_z bin) counts toward a G16-P pass against X only if
  sigma_i,tot < gap_i,X, where sigma_i,tot^2 = sigma_i,meas^2 + sigma_i,band^2 and sigma_i,band is half the width of
  ODF1's distance band (largest over its five rows; 0 for a K_z bin). Data that do not count still enter the kill-only
  grade of PRX1 7 as before; PL1 only limits what can give PASSES.
- **PL2, the set has power (computed from predictions and errors only, before unsealing).** On the counted data,
  for every pair (ODF1 row r in its five rows, X row r' in its four rows, and every halo mass), with lambda = sum_i
  ((ODF1_r(i) - X_r'(i))/sigma_i,tot)^2 and k = the number of counted data: the probability that a set drawn from ODF1_r
  gives p < 0.0027 for X_r' (noncentral chi-square with k degrees of freedom and noncentrality lambda) must be >= 0.5
  for the minimum over all pairs. At least 3 counted data. K_z bins use the paper's covariance if it is published;
  else they are treated as independent and the word carries the flag COVARIANCE ASSUMED.
- **PL3, a pass.** G16-P reads PASSES on a footing only if, on the counted data: PL2 holds for X; X is excluded
  (p < 0.0027 on every X row and, for the halo, every mass); and ODF1 is not rejected: p >= 0.05 on at least one of its
  five rows. This also meets the survivor rule of 12-09. The word names X: PASSES AGAINST THE ROUND READING or PASSES
  AGAINST THE HALO. Whether one of these alone, or both, is needed for G16 PASSES is left to Carl; the recommendation
  here is that PASSES needs the round reading excluded (G16-P is about the shape), with the halo word reported beside.
- Otherwise PRX1 7(c) and G16-P stand as adopted.

Why this line: PRX1 named no smallest number of data and no precision, and GNW1's two pulsars showed a set whose error
was twice the widest model gap: any word from such a set is noise. PL1 stops a datum that cannot tell the shapes apart
from diluting or faking a pass; PL2 stops a pass from a lucky draw of a weak set (a 50 % chance that the rival is
excluded if ODF1 is true); p >= 0.05 for ODF1 asks for a fit, not just survival.

## 7. Error forecast (which pulsars could pass PL1 now and in 10 years)

Not a measurement. sigma_tot,forecast^2 = sigma_orb(Pb)^2 + (v_t^2/d50 x f_d)^2 + sigma_band^2, where:
- sigma_orb(Pb): a least-squares line in log sigma against log Pb through the orbital acceleration errors of the seen
  sets' open lookups (PSR1 rows with an orbital error, DPS1 rows with ALOS_PB_ERR), converted to m/s^2; its median
  value at the pulsar's Pb is "now";
- v_t: the median transverse speed (PM x d) of the seen sets' pulsars; v_t^2/d50 x f_d is the proper-motion term's
  error from the distance;
- in 10 years (T0 = 10 years of timing assumed now): sigma_orb x (10/20)^2.5, a parallax's f_d x (10/20)^1.5; DM and
  DIST_A distances unchanged; in 5 years the same with 15 in place of 20.
- A pulsar "could pass PL1" against X if sigma_tot,forecast < gap_i,X. Counts are printed now, in 5 and in 10 years.

## 8. Sealing

One CSV per data kind and footing (pulsars canonical, pulsars alt, K_z canonical, K_z alt), plus the pulsar input list
and the exclusions; sha256 of each in `SEALED_PREDICTIONS.md`. Nothing in them is changed after this lane's result
commit; a later change is a new file and does not count for G16-P.

## 9. Known answers (must hold, else the word is NOT SEALED)

- **KA1:** at DPS1's distance for J0125-2327, my copy of `dalos` gives DPS1's stored `dps1_predictions.csv` values for
  every reading, row and footing to 1e-15 m/s^2.
- **KA2:** my solve of ODF1 reproduces `ODF1_TABLE_{canonical,alt}.csv` at every grid point of all five rows to
  5e-7 relative or 1e-17 m/s^2 (the table's print rounding), and `ODF1_LOS_{...}.csv` likewise.
- **KA3:** a pulsar at d = 1e-6 kpc gives |a_los| < 1e-15 m/s^2 for every model.
- **KA4:** the distance rule on three made-up rows (PX 2 +- 0.1 mas; PX 0.5 +- 0.3 mas with DIST_DM 1.2; only DIST_A
  3.0) gives d50 = 0.5, 1.2, 3.0 kpc and f_d = 0.05, 0.3, 0.2.
- **KA5:** the Sigma(<z) integral on a field with g_R = 0 (a slab) equals K_z/(2 pi G) to 1e-10 relative; on ODF1's
  McMillan row at (R0, 1.1) it is printed beside K_z/(2 pi G).
- **Information (no word):** ODF1's `RMv` class against DPS1's RM-v, and PSR1's EF against ODF1, at the pulsars'
  positions (expected within a few per cent; K5 of ODF1 was 0.5 %).

## 10. Sabotage (each must make a known answer fail)

S1 line of sight reversed in my `dalos` (KA1 must fail); S2 footings swapped (KA1 must fail); S3 a0 doubled in the ODF1
solve (KA2 must fail); S4 parallax distance d = PX in place of 1/PX (KA4 must fail); S5 the Sigma integral's radial term
doubled, tested on ODF1's McMillan row against a second evaluation with h = 0.1 kpc (the two must then differ from the
correct value by more than 1 %; a control). **Planted truth for PL2:** a mock set drawn from ODF1's middle1 row with the
forecast 10-year errors of the counted pulsars must not exclude ODF1 (p >= 0.0027 on that row); the same mock with every
error divided by 100 must exclude RM-v on every row. If not, PL2's machinery is NOT READY.

## 11. Lean

The algebra behind sections 3, 4, 5 and 6 (projection linear and 0 at d = 0, the parallax interval, the slab identity
4 pi G Sigma = 2 K_z, the forecast factors, the monotone gap and noncentrality sum), each with a mutation twin that must
be refused. Lean certifies the algebra only.

## 12. Words (this lane's own; no gate word)

Per footing: **SEALED** if every known answer holds, every sabotage bites and the CSVs are hashed; **NOT SEALED**
otherwise, with the reason. Counts printed: pulsars predicted; of them covered by the rivals; passing PL1 against RM-v
and against the halo now, in 5 and in 10 years (forecast); whether PL2 could be met by the 10-year forecast set.
