# DR4HIS1, Milky Way rows: every Gaia DR4 Milky Way prediction of the record, classified, and scored as history where today's data allow

Written 2026-12-02 (Gaia DR4 release day) under this folder's `FROZEN_CRITERIA.md` and decision
`prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02g_DR4_TEST_EVERY_PREDICTION.md`. kappa = 1/2 is FITTED; the canonical
and alt footings are never pooled; not theory closed. **Self-built only**: every measured number below rests on SB1,
the record's own Gaia DR4 curve, the only DR4 curve so far and not independent of the theory's author. Every class A
line is HISTORY: scored for the version that sealed it; no weight for the adopted theory. A retired prediction that the
data fit is not a point for the adopted theory, and one they contradict is not a mark against it. Nothing here says
the data favour the framework.

Files: `mw_score.py` (with `mw_rows.py`) writes `mw_score.out` and `mw_rows.json`; `mw_h2_check.py` writes `mw_h2.out`
(check H2) and, with `--twin`, `mw_twin.out`. Inputs, read-only: the registered measurement file
`release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json` (39 bins, 6.25-26.91 kpc, R0 8.178, 3 % common term, 15 %
beyond 22 kpc) and, as information, the post hoc diagnostic `diag_h_fit_lt_34p5/sb1_dr4_mwb1.json`. Seals checked by
hash: CFG553 `f8bea44f...`, S3 `15b7e6ff...`, and the sealed scorer `mwb1_score.py` `661cc415...`, whose functions
(`chi2_min`, `slope`, `label`, `scalar_label`, `dist`) were called unmodified from a byte copy in a temporary directory.

## 1. All 37 rows

Classes: A = scored here as history (2 rows); A-adopted = the adopted theory's rows, scored today by the release-day
chain and listed with their printed labels, not rescored (7); B = compared, no label (2); C = not testable as sealed
with today's data (17); D = not a Gaia DR4 quantity or not a registration (9). Each row's deciding sentence, quoted
with file and line, is in `mw_rows.json` (check H1 confirms every quote is on its cited line).

| id | what | theory | class | deciding sentence (file:line) | result |
|---|---|---|---|---|---|
| M1 | double-map (matrix row 2) | September phantom slab, retired | C | FALSIFIER_MATRIX.md:15 "Gaia DR4 vertical Jeans/Poisson map (Bovy–Rix class)" | needs a vertical analysis |
| M2 | funnel z_c(R) (matrix row 3) | same, retired | C | FALSIFIER_MATRIX.md:16 "Gaia DR4 vertical profiles at R = 4, 8.2, 15 kpc." | needs vertical profiles at 3 radii |
| M3 | dark column < 68.5 Msun/pc^2 (row 26) | deepseek ZD07, retired | C | FALSIFIER_MATRIX.md:41 "DR4 vertical Jeans total column" | needs a vertical analysis |
| M4 | Oort A/B, d ln V_bar/d ln R = -0.41 (row 29) | deepseek ZD10, retired | C | FALSIFIER_MATRIX.md:45 "Gaia DR4 A/B" | needs Oort constants and a baryon model |
| M5 | rho_dark(R0) 0.008 +- 0.002 (row 31) | deepseek ZD13, retired | C | FALSIFIER_MATRIX.md:48 "Gaia DR4 vertical Jeans (Dec 2 2026)" | needs a vertical analysis |
| M6 | CFG553's own readings: RM-phi vs NFW, RM-phi vs PD, RM-v vs PD | round cold-energy rule, retired | **A** | CFG553 FROZEN_CRITERIA.md:82, :90; decision 12-02g:29 "They may now be scored on the record's own DR4 products as well." | P2 vector and both slopes: **NOT DIAGNOSTIC**, every pair, both footings (section 2) |
| M7 | S3 v3 seal (P2; P6 asymmetry) | v3, superseded | **A** | S3 FROZEN_CRITERIA.md:139 "CFG553 §4–§5 adopted verbatim" | P2 vector and both slopes: **NOT DIAGNOSTIC**, primary and every variant, both footings |
| M8 | GD1 route E V_c(R0), V20, slope | route E, retired | B | GD1 README.md:67 "a lane with no frozen criteria" | section 3 |
| M9 | G026 E1-E4 (slab, z_c, box-nu) | September equilibrium identification, retired | C | G026_prediction_ledger.out:59-60 "A DR4 measurement of E1-E4 ... tests the" | needs a vertical profile; no kill line, so B at best |
| MW1 | P2 V_c(R) vector, form B vs NFW fitted to DR3 | form B (adopted) | A-adopted | RESULT_MILKY_WAY_2026-12-02.md:23 | NOT DIAGNOSTIC / NOT DIAGNOSTIC (printed) |
| MW2 | P2 V_c(R0) | form B | A-adopted | same | NOT DIAGNOSTIC / NOT DIAGNOSTIC |
| MW3 | P2 V(20 kpc) | form B | A-adopted | same | NOT DIAGNOSTIC / NOT DIAGNOSTIC |
| MW4 | P2 slope 15-22 | form B | A-adopted | same | NOT DIAGNOSTIC / NOT DIAGNOSTIC |
| MW5 | P2 slope 15-27.5 | form B | A-adopted | same | NOT DIAGNOSTIC / NOT DIAGNOSTIC |
| MW6-MW10 | P5 V_c at 30, 40, 50, 60 kpc and the 30-60 mean | form B | C | decision 11-25:16 "Rows P5 (30-60 kpc) and the vertical rows P1, P3, P4 get no self-built analysis" | no label produced (adopted row) |
| MW11-MW14 | P1, P3, P4 vertical, kill-only bracket | form B | C | same line | no label produced (adopted row) |
| MW15 | SB1, the curve | method | D | decision 11-25:14 | not a prediction; done today |
| MW16 | SB1 DR3 gate | method | D | SB1 FROZEN_CRITERIA.md:51 | not a prediction; GATE PASS |
| MW17 | A2.7 single-candidate variant | information | D | AMENDMENT_A2.md:88 "decides nothing" | run today, no weight |
| MW18 | A2.8 random-only variant | information | D | AMENDMENT_A2.md:118 "It decides nothing." | run today, no weight |
| MW19 | SPM1 readiness | transport | D | SPM1 RESULT.md:7 | not a prediction |
| MW20 | SMF1 readiness | file builder | D | SMF1 RESULT.md:6 | not a prediction |
| MW21 | LFL1 vector, form B vs the halo predicted in advance | form B | A-adopted | RESULT:24 | LEVEL / LEVEL (printed; self-built only) |
| MW22 | LFL1 V_c(R0), V20 | form B | A-adopted | RESULT:24 | LEVEL / LEVEL (printed; self-built only) |
| MW23 | the halo predicted in advance | LambdaCDM rival construction | B | decision 11-28:114 "carries no label and no weight in any label" | section 3 |
| MW24 | escape speed from 30 kpc | form B (table) | C | decision 11-28:42-44 "No DR4 escape-speed measurement is scored ... labelled post hoc" | needs an escape-speed analysis |
| MW25 | clusters and tidal tails | form B | D | decision 11-28:56 "neither reading is a computed prediction" | no prediction |
| MW26 | row 32, d ln M/d ln r at 100-200 kpc | the law | D | ROW32 decision:29 "None exists"; decision 11-28b:73 "not a release-day product" | not a DR4 quantity |
| MW27 | dwarf sigma vs y_eff | modified-inertia reading, retired | C | DWARF forecast:24 "low-power null", :28 "The locked recipe" | needs orbits and the y_eff kernel |
| MW28 | D(R, z) force-direction diagnostic | v3 / screened v3 | D | reviews/GAIA_DR4_DISCRIMINATORS_2026-10-26.md:9 (untracked) "remain to be calculated" | not a registration |

## 2. Class A results (history), in both directions

**Measured, frozen curve (MWB1's own estimator, the analysis's R0 8.178 rescaled to the model frame):** slope over
15-22 kpc **-0.3062 +- 0.0762**; slope over 15-27.5 kpc **-0.3089 +- 0.0722**; the vector has 39 points. Every model
below is consistent with the vector (p = 1.000 to three decimals: chi-squared 6 to 11 over 39 points, because the
registered errors are large), and every slope sits between 1.7 and 2.8 measurement errors from every band, so no rule
reaches 3. Every label is unchanged over R0 = 8.178, 8.122, 8.275 and 8.34 kpc. Parameters: RM-phi, PD, RM-v and v3
have none fitted to any rotation curve (the baryon scale s is minimised inside the census band, as for every model);
the NFW has two (M200, c) fitted to Ou+24's Gaia DR3 curve of the same APOGEE stars and refitted at each baryon value.

**M6, CFG553's retired round-rule readings (CFG553 section 4, both footings; canonical / alt):**
- RM-phi vs the NFW fitted to DR3. Vector chi2 RM-phi 10.06 / 9.57 against NFW 6.06 (both consistent): **NOT
  DIAGNOSTIC**. Slope 15-22: RM-phi band -0.129..-0.110 / -0.117..-0.098, distance 2.33 / 2.49; NFW -0.176..-0.163,
  distance 1.71: **NOT DIAGNOSTIC**. Slope 15-27.5: RM-phi -0.119..-0.101 / -0.107..-0.091, distance 2.64 / 2.79; NFW
  -0.182..-0.163, distance 1.76: **NOT DIAGNOSTIC**.
- RM-phi vs PD. Vector 10.06 / 9.57 against PD 9.92 / 11.27: **NOT DIAGNOSTIC**. Slope 15-22: PD -0.125..-0.104 /
  -0.114..-0.094, distance 2.38 / 2.52: **NOT DIAGNOSTIC**. Slope 15-27.5: PD -0.117..-0.098 / -0.107..-0.089, distance
  2.66 / 2.80: **NOT DIAGNOSTIC**. (CFG553's README says RM-phi and PD share the in-plane speed by construction, so P2
  cannot separate them.)
- RM-v vs PD. Vector RM-v 7.72 / 7.01 against PD 9.92 / 11.27: **NOT DIAGNOSTIC**. Slopes: RM-v distance 1.76 / 1.93
  (15-22) and 2.10 / 2.27 (15-27.5), PD as above: **NOT DIAGNOSTIC** on both.
- Identity check, not a new score: RM-v vs the NFW reproduces the release-day MWB1 numbers exactly (7.72 / 7.01 vs
  6.06; slope distances 2.10 / 2.27 and 1.76; NOT DIAGNOSTIC). That pair is form B's (MW1, MW4, MW5).

**M7, the S3 v3 seal (CFG553's rule with F = the v3 band, R = S3's own NFW refit; canonical / alt):**
- Primary (EFE, anticentre wedge). Vector chi2 v3 8.12 / 9.04 against NFW 6.04: **NOT DIAGNOSTIC**. Slope 15-22: v3
  -0.136..-0.116 / -0.125..-0.105, distance 2.23 / 2.39; NFW distance 1.71: **NOT DIAGNOSTIC**. Slope 15-27.5: v3
  -0.129..-0.111 / -0.118..-0.101, distance 2.50 / 2.65; NFW distance 1.76: **NOT DIAGNOSTIC**.
- Sealed variants, never pooled: azimuthal mean (8.03 / 8.70; slope distances as the primary), gamma-0 exact (8.11 /
  9.08; same distances), isolated v3 (8.33 / 9.34; slope distances 2.27 / 2.42 and 2.56 / 2.72): every one **NOT
  DIAGNOSTIC**.

**Both directions, said plainly.** In the direction of the retired forms: the self-built DR4 curve does not exclude
RM-phi, PD, the RM-v-vs-PD reading or v3 on either footing; their vectors are consistent and no slope reaches 3 errors.
In the other direction: the curve does not support any of them over its rival either; the fitted NFW, with two
parameters fitted to DR3, has the lowest chi-squared on every comparison and is itself not excluded. The measured
slopes are steeper than every sealed band (retired forms at 2.2-2.8 errors, the NFW at 1.7), the same direction as the
DR3 tension on record; at today's 0.072 error none of the sealed rules can decide it. The retired forms' vectors prefer
the top of the census band (best s = 1.105, the band's edge), the curve's amplitude sitting above their in-plane speed.

**Post hoc diagnostic curve (information only; the scale-length fit restricted to bins below 34.5 kpc):** slopes
-0.3101 +- 0.0768 and -0.3110 +- 0.0727; chi2 RM-phi 10.61 / 9.69, PD 10.25 / 11.11, RM-v 8.14 / 7.11, NFW 6.13; v3
8.47 / 8.92, isolated 8.68 / 9.21, S3's NFW 6.11; slope distances move by at most 0.03. **Every history label is the
same**: the script's defect moves numbers, not words, here too.

**Checks.** H1 PASS (37 rows, each once; every deciding quote found on its cited line). H2 PASS: `mw_h2_check.py`, an
independent evaluation written from the seals' text (continuous minimisation over s, `numpy.polyfit` slopes, Cholesky
chi-squared; no MWB1 code), reproduces all 84 class A labels (two curves x two seals x footings x pairs x three rows;
`mw_h2.out`). Twin: with CFG553's vector "excluded" inequality reversed (p < 0.0027 to p >= 0.0027) for RM-phi vs NFW,
the second evaluation reads FRAMEWORK-SUPPORTED where the primary reads NOT DIAGNOSTIC, on both footings and both
curves: 4 of 84 disagree, H2 fails, **the twin bites** (`mw_twin.out`). Because every label is NOT DIAGNOSTIC, H2's
agreement alone would be weak; the twin shows the comparison can see a changed rule.

## 3. Class B comparisons (no label; frozen curve; distance = gap to the band edge in measured errors)

Measured: V_c(R0) 229.1 +- 9.8 km/s, V(20 kpc) 202.5 +- 8.8 km/s, slope 15-27.5 -0.309 +- 0.072 (self-built only).

| prediction | canonical band, distance | alt band, distance |
|---|---|---|
| CFG553 RM-phi V(20) | 186.9-197.6, 0.55 | 193.7-204.7, 0.00 |
| CFG553 RM-phi V_c(R0) | 204.0-219.9, 0.94 | 209.1-225.1, 0.42 |
| CFG553 PD V(20) | 189.9-200.6, 0.22 | 197.1-208.0, 0.00 |
| CFG553 PD V_c(R0) | 204.2-220.0, 0.93 | 209.6-225.4, 0.38 |
| S3 v3 V(20), wedge / isolated | 190.4-201.3, 0.14 / 0.13 | 197.5-208.6, 0.00 / 0.00 |
| GD1 route E OS1, V_last 173: V_c(R0) / V(20) / slope | 192.8-207.6, 2.20 / 189.9-198.5, 0.46 / -0.019..-0.009, 4.02 | 196.1-210.7, 1.89 / 194.6-203.5, 0.00 / -0.022..-0.015, 3.98 |
| GD1 route E OS1, V_last 229: V_c(R0) / V(20) / slope | 200.8-215.0, 1.44 / 200.6-209.9, 0.00 / -0.028..-0.025, 3.89 | 203.3-217.4, 1.20 / 203.6-213.1, 0.12 / -0.032..-0.030, 3.83 |
| MW23, the halo predicted in advance (LFL1's printed numbers) | V_c(R0) 228.7-251.2, 0.00; V(20) 198.6-219.1, 0.00; vector chi2 9.33 / 7.73 / 7.24 / 7.71 for the four masses | same (footing-independent) |

V(20) and V_c(R0) are class B for the retired forms because CFG553's scalar rule (line 82) names the P2 slopes, not
these points; MWB1 scores them for form B only by decision 11-24b. GD1 states no verdict class; its route-E curve is
nearly flat, and the DR4 slope sits about 4 errors steeper. The post hoc diagnostic curve moves these distances by at
most 0.15.

## 4. Class C: what each would need (nothing started; any of it is a new analysis for the owner)

- **Vertical rows** (M1 double-map, M2 funnel, M3 the 68.5 Msun/pc^2 column, M5 local dark density, M9 G026, MW11-MW14,
  and CFG553's and S3's P1/P3/P4 readings): a DR4 vertical Jeans or Poisson analysis of a tracer population with
  positions, DR4 proper motions and radial velocities, its density profile and selection function, the tilt and
  rotation terms, and a baryon model to subtract. ESA's DR4 holds the astrometric and RVS raw material (`gaia_source`,
  with `astrophysical_parameters` for tracer selection). The tracer, the selection function and the Jeans or DF method
  are choices no seal fixes, so choosing them now would be post hoc. Size: of order 10^6-10^7 stars within 2-3 kpc (a
  few GB of query results) and weeks of work. The funnel also needs the profile at R = 4 and 15 kpc. G026 has no kill
  line, so it would be class B at best.
- **Oort constants** (M4): A and B from DR4 proper motions of stars within about 1-2 kpc (`gaia_source`, of order 10^6
  stars, under 1 GB), with fitting and correction choices the row does not fix; days to a week. The row's kill line is a
  statement about baryon decompositions (d ln V_bar/d ln R at R0), not itself a DR4 measurement.
- **Outer points, 30-60 kpc** (MW6-MW10, and the P5 rows of CFG553's retired readings and of S3): the self-built curve
  has **2 bins and 10 stars beyond 27.5 kpc** (5 stars at 30.9 kpc reading 176.3 km/s; 5 stars in one bin spanning
  34.5-82 kpc at 62.0 kpc reading 519.6 km/s, the bin behind the scale-length defect). SMF1 drops both, and decision
  11-25 line 16 gives P5 no self-built analysis; CFG553 calls P5 a "halo-tracer" speed. Needed: a halo-tracer analysis
  (K giants, BHB or RR Lyrae with DR4 proper motions and spectroscopic velocities; an anisotropy choice), of order 10^4
  stars, a small download, weeks to months, or a published DR4 analysis.
- **S3's azimuthal asymmetry P6** (A = 1.8-8.2 % at 15-60 kpc): `sb1_dr4.json` carries no azimuth, only per-bin counts
  in `sb1_dr4.out`: 2,034 stars in 21 bins over 15-27.5 kpc, 66 over 22-27.5 kpc, and 10 beyond 27.5 kpc, so S3's 30, 40,
  50 and 60 kpc radii have no usable sample. Sector counts need the star-level positions (the Ou+24 catalogue with its
  distances, outside the repository, plus `sb1_pm_dr4.csv`); not opened here. In S3's convention the predicted V_max
  (phi 65-110 deg) and V_min (phi 270 deg) at R = 20 kpc lie about 21.6 kpc from the Sun, while an APOGEE-based sample
  sits mainly toward the anticentre (phi near 180 deg), so it very likely cannot span the asymmetry. Even with coverage,
  3 % at 20 kpc is about 6 km/s between sectors against 8-9 km/s per-bin errors under the registered model. S3 fixes no
  per-sector method (post hoc now). A counts-only pass on the star-level file takes minutes but needs a go first.
- **Escape speed** (MW24): a local escape-speed analysis of the high-velocity halo tail (DR4 astrometry with RVS
  velocities, a tail-index prior, an outer-radius convention); of order 10^4-10^5 stars, under 1 GB, weeks. Decision
  11-28 D1 already says any comparison is information labelled post hoc.
- **Dwarf sigma vs y_eff** (MW27): DR4 member proper motions of 24 dwarfs, orbits in a chosen potential, the kernel
  y_eff and spectroscopic dispersions; tens of MB, weeks. Its own text expects a low-power null in December 2026.

## 5. Where two files disagree or read differently (both readings)

1. **Which DR4 products may score the retired seals.** Decision 11-15b Q9 (line 47) scores them "When a published
   Jeans, Oort or K_z analysis exists"; decision 12-02g (line 29) says they "may now be scored on the record's own DR4
   products as well". This lane follows 12-02g; under Q9 alone M6 and M7 would wait.
2. **Self-built P5.** CFG553 itself does not restrict P5 to published analyses (its P5 is a "halo-tracer" speed); the
   inventory says P5 is for published analyses only; decision 11-25 line 16 gives P5 no self-built analysis. The SB1
   file has two bins (10 stars) beyond 27.5 kpc, which SMF1 drops. Both readings lead to class C here.
3. **V(20) and V_c(R0) as scalar rows.** CFG553 line 82 lists P2 slopes, P3, the P5 mean and K_z among its scalar rows;
   MWB1 also scores V20 and V_c(R0) (decision 11-24b line 24, form B only). For the retired forms they are class B here.
4. **GD1's number.** The inventory and map quote V_c(R0) 200-210 km/s (OS1, amendment A1); GD1's first headline (X38,
   q = 0) was 189.5 / 193.1 km/s. A1 supersedes it for the flagship; both are retired.
5. **v3's outer slope on DR3 vs DR4.** S3's README reads it SHAPE EXCLUDED on DR3 (Z -4.37 / -4.62, CFG532/532b's Z
   test on Ou+24 with Jiao+23). CFG553's band rule on the self-built DR4 curve reads NOT DIAGNOSTIC (distance 2.50 /
   2.65). Different rules and error models, not a contradiction.
6. **Two slope errors for the same curve.** `sb1_dr4.json` carries a bootstrap slope -0.339 +- 0.170 (15-27.5); MWB1's
   CFG532 estimator gives -0.309 +- 0.072. The seals' rule uses the latter; with the bootstrap error every distance
   would be smaller still.
7. **S3's NFW and CFG553's NFW** are separate fits of the same recipe (S3 "refitted by my code"): chi2 6.04 against
   6.06 on the same curve; their slope bands differ in the fourth decimal.
8. **M9 (G026)** is not named in Q9 of 11-15b; the map says "as M2". It is class C either way.

**HISTORY SWEEP, Milky Way part: COMPLETE** (H1 pass, H2 pass, twin bites; H3 concerns the wide-binary rows, which
another agent holds). Counts: A 2 (M6, M7, every label NOT DIAGNOSTIC), A-adopted 7 (printed, not rescored), B 2,
C 17, D 9.
