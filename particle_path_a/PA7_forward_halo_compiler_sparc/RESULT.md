PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA7 result: forward halo compiler for the dark medium, graded by the record's SPARC grader (half A)

Criteria `CRITERIA.md` (52f831e5d2, committed alone before any halo prediction was graded). Departure D1 (c0de63c4db,
POST HOC, committed alone before use). Script `pa7.py` -> `pa7_A.out` / `pa7_A.json` (stages in `cache/`; 6.5 min first
run, 5 processes, then 1.4 min for D1 and the corrected KA4 (ii)). Lean `PA7.lean` exit 0, `PA7_MUTATE.lean` exit 1.
kappa = 1/2 FITTED. Form B, rule 6 and P9 stay ADOPTED. Adopts nothing. Owner's words (2026-12-06): "can you swing this
now Halo forward-prediction lane (path A): real SPARC galaxies through the record's grader with no per-galaxy fitting."

## Lane words (per class; halo rows use no a0, so they read the same on both footings)

- **D (collisionless cold dark medium, NFW): NO REGISTERED ROW PASSES ON HALF A.** The 8 trusted cells (4 relation combos
  x zero-scatter / Monte Carlo, no baryon response) all FAIL T2.SPARC; no Monte Carlo draw of any of them passes (fraction
  passing 0 of 50). D + AC is NOT TRUSTED as registered (Upsilon-interpolation check 0.030 dex > 0.01); its direct
  recomputation (D1, information only) also reads above the line, with U_median 0.30-0.33 below the 0.50 floor.
- **DS (self-interacting dark medium, Jeans core with the baryon potential): NOT EVALUABLE (grader NOT TRUSTED).** KA3
  missed its 1e-6 tolerance (DS at 1e-8 cm^2/g gives 0.111408 against D's 0.111473: two numerical paths, 400-point radial
  grid plus Upsilon nodes against analytic on 91 values) and the interpolation check read 0.69 dex; DS1 rows also have
  4.5-11 % unconverged Jeans cases (> 2 %, NOT EVALUABLE on that count too). Every DS number (below) is information only;
  none is under the line.
- **DB, F (xi 0.345, 0.2), S (c_L 1e-6, 1e-5 c): NOT EVALUABLE**, reasons in CRITERIA.md section 2 (no baryon-heating
  compiler and a placeholder strength; free-streaming suppression of c(M) not compiled; no solid-medium collapse
  compiler). Information for F: the Pauli ceiling at the innermost data radius is below the D (M-DM) NFW density in 31 of
  89 galaxies at m_f = 274 eV and 1 of 89 at 1406 eV, so at xi 0.345 the ceiling itself would also reshape inner halos.
- **Half B stays unread**: no row passed on half A. No full-sample halo number is reported (CRITERIA section 6).
- A D FAIL here is for these two SHMRs, two c(M) relations, the stated scatters and responses; it is not a statement about
  cold dark media in general. It leaves PA6's T2.SPARC cell for D at FAILS through this compiler (PA6's other D cells
  unchanged); DS stays NOT EVALUABLE in PA6's cascade.

## Gate table, half A (89 galaxies). Line: rms <= 0.0660 and 0.50 <= U <= 0.80

Form B law-only on the same half: **0.050746 / U 0.57 canonical, 0.051658 / U 0.52 alt: PASSES**; subset g_b < 0.1 a0:
0.0769 / 0.0788. Newtonian baryons alone: 0.2418. Combos: M = Moster 2013, B = Behroozi 2013; DM = Dutton & Maccio 2014,
Du = Duffy 2008 (all coefficients PROVISIONAL). Subset columns are information only (canonical / alt subset).

| row | Z rms / U | MC median rms [16, 84 %] / U | word (Z, MC) | subset g_b<0.1a0 | unconverged % |
|---|---|---|---|---|---|
| D M-DM none | 0.1115 / 0.41 | 0.1200 [0.1033, 0.1387] / 0.37 | FAILS, FAILS | 0.1652 / 0.1631 | - |
| D M-Du none | 0.0956 / 0.54 | 0.1039 [0.0921, 0.1157] / 0.53 | FAILS, FAILS | 0.1335 / 0.1303 | - |
| D B-DM none | 0.1180 / 0.39 | 0.1268 [0.1108, 0.1405] / 0.36 | FAILS, FAILS | 0.1639 / 0.1666 | - |
| D B-Du none | 0.1012 / 0.53 | 0.1079 [0.0970, 0.1196] / 0.53 | FAILS, FAILS | 0.1311 / 0.1318 | - |
| D M-DM AC | 0.1141 / 0.30 | 0.1302 [0.1075, 0.1487] / 0.30 | NOT TRUSTED | 0.1885 / 0.1876 | - |
| D M-Du AC | 0.0903 / 0.32 | 0.1023 [0.0821, 0.1190] / 0.32 | NOT TRUSTED | 0.1517 / 0.1499 | - |
| D B-DM AC | 0.1194 / 0.30 | 0.1348 [0.1133, 0.1509] / 0.30 | NOT TRUSTED | 0.1860 / 0.1902 | - |
| D B-Du AC | 0.0938 / 0.33 | 0.1054 [0.0881, 0.1196] / 0.32 | NOT TRUSTED | 0.1480 / 0.1504 | - |
| D1 POST HOC: D + AC direct, 4 combos | 0.1141, 0.0904, 0.1194, 0.0938 (U 0.30-0.33) | 0.1302, 0.1023, 0.1348, 0.1053 | information | as AC | - |
| DS1 (1 cm^2/g) M-DM none / AC | 0.1127 / 0.1165 | 0.1178 / 0.1278 | NOT TRUSTED | 0.165 / 0.187 | 5.9 / 10.7 |
| DS1 M-Du none / AC | 0.0967 / 0.0971 | 0.1014 / 0.1048 | NOT TRUSTED | 0.135 / 0.152 | 4.5 / 9.6 |
| DS1 B-DM none / AC | 0.1135 / 0.1178 | 0.1179 / 0.1289 | NOT TRUSTED | 0.164 / 0.185 | 6.2 / 11.1 |
| DS1 B-Du none / AC | 0.0963 / 0.0980 | 0.1033 / 0.1061 | NOT TRUSTED | 0.132 / 0.149 | 4.6 / 9.9 |
| DS2 (3 cm^2/g, w 200) M-DM none / AC | 0.1118 / 0.1141 | 0.1162 / 0.1281 | NOT TRUSTED | 0.165 / 0.187 | 0.5 / 0.4 |
| DS2 M-Du none / AC | 0.0966 / 0.0911 | 0.1018 / 0.0990 | NOT TRUSTED | 0.137 / 0.152 | 0.4 / 0.3 |
| DS2 B-DM none / AC | 0.1188 / 0.1198 | 0.1233 / 0.1322 | NOT TRUSTED | 0.165 / 0.185 | 2.2 / 1.3 |
| DS2 B-Du none / AC | 0.1025 / 0.0948 | 0.1077 / 0.1016 | NOT TRUSTED | 0.135 / 0.149 | 1.8 / 1.0 |

No MC draw of any row passed. Best halo row anywhere: 0.0903 (D M-Du AC, U 0.32), 0.0243 above the line, and the
lowest 16th percentile of a trusted row is 0.0921.

## Information rows (POST HOC, never a gate word)

- Oracle (M200 from the galaxy's own Vflat through NFW V_max; uses kinematics): c-DM 0.0514 / U 0.42 (U below the floor);
  c-Du 0.0478 / U 0.59 (inside the line).
- Per-galaxy fitted D (log M200 and d log c per galaxy, 1911 grid points each): 0.0249 / U 0.41.
- So the gap is in the population assignment: the same NFW shapes with the halo mass set from the observed Vflat reach
  the line, while M200 from the stellar mass through either SHMR does not.

## Known answers and twins

| check | result |
|---|---|
| KA1 form B law-only full sample | 0.0560465 / 0.0558259 (record 0.056047 / 0.055826): PASS |
| KA2 NFW M(<r200) = M200 and V_max identity | max relative error 1.0e-8: PASS |
| KA3 DS at 1e-8 cm^2/g against D | 0.111408 against 0.111473 (none), 0.114060 against 0.114064 (AC): MISSED 1e-6 -> DS NOT TRUSTED |
| KA4 (i) zero noise, zero scatter mock | rms 0.0, U 0.50: PASS |
| KA4 (ii) injected 0.20 dex recovered | std of fitted d log M200 0.2407 (89 galaxies, none at the grid edge; the drawn values' own spread 0.2318); inside [0.15, 0.25]: PASS. (First run saved the spread of fit - truth, 0.0619, by a code error; corrected per D1.) |
| Upsilon interpolation, D + AC / DS | 0.0297 / 0.69 dex against 0.01: FAIL -> NOT TRUSTED |
| twin: halos shuffled | 0.1770 against 0.1115: bites |
| twin: M200 doubled | 0.1601: bites |
| twin: G off by 1e3 | 2.72: bites |

## Verified and inferred

Verified by computation here: every number above (one run, fixed seeds, through PA5's imported grader). Inferred, not
checked: the SHMR and c(M) coefficients (PROVISIONAL, from the papers as remembered; the two arXiv abstract pages read do
not print them); that the oracle-versus-SHMR gap is the cause of the D FAIL (it is the reading of the information rows,
not a test). Not computed: the reason for DS's 0.69 dex interpolation jump (likely a change of Jeans branch or of
convergence between neighbouring Upsilon values; not diagnosed).

## Open

DS needs a trusted path before it can be graded: compute on all 91 Upsilon values with one radial path shared with D
(KA3 then holds by construction), and settle the Jeans branch choice. F needs a warm c(M). Either is a new lane.

kappa = 1/2 FITTED. Form B, rule 6 and P9 stay ADOPTED. A pass would not be an adoption. Adopts nothing.
