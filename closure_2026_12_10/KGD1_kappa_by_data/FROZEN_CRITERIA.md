# KGD1 FROZEN CRITERIA: what the data say kappa is, and whether they prefer 1/2 or kappa_GHY = sqrt(2/(3 pi))

2026-12-10. Committed alone, before any KGD1 script is committed and before any KGD1 number at kappa_GHY is read.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED.
Footings never pooled. Rule 6 and P9 stay ADOPTED.

**Not blind, stated in advance.** Before freezing, the lane saw (a) the record's numbers already on disk (V4K2 section 5:
G10a law rms 0.0552 at a0_GHY with H0 67.4, Omega_L 0.685; XKP1 RAR fit log a0 -9.9686 +- 0.0305 stat +- 0.1235 sys;
KDR4's kappa scans; FTG1's combined log a0 -10.0159 +- 0.0592; CFG493's rows), and (b) two smoke runs used only to check
that the harnesses accept an overridden a0: the QX8 algebraic G10a grader on a log a0 grid (rms and median Upsilon,
both footings), KDR4's chi2 at kappa 1/2 and 0.460659 on B1_s1 (canonical 7.90 / 9.09, alt 7.07 / 7.09), and one RGD1
run at kappa = 1/2 reproducing RGD1's committed `runs/rgd1_run_ON.json` class statistics exactly. No other KGD1 number
was seen. The words below are frozen on that footing.

## 1. Question and objects

- kappa is FREE; the share X stays at its own fitted value and is **not** tied to kappa (XKP1's tie is not used).
- Footing scale F_f = c sqrt(G rho_Lambda,f), rho_Lambda,f = 3 H0^2 Omega_f / (8 pi G) with the footing's own H0 and
  Omega: canonical H0 = 67.4, Omega_Lambda = 0.6847 (F = 2 x 9.3603e-11); alt H0 = 67.4, Omega = 1 (F = 2 x 1.1312e-10).
  a0 = kappa F_f; so a0 = A0[f] x kappa / 0.5 inside every record harness (A0 = 9.3603e-11 / 1.1312e-10).
- kappa_GHY = kG = sqrt(2/(3 pi)) = 0.4606589 (a0 = c H_f/(2 pi) with H_f = H0 sqrt(Omega_f)): 8.6237e-11 canonical,
  1.04221e-10 alt. (V4K2's 8.6257e-11 used Omega_L 0.685; the footing's own 0.6847 is used here.)

## 2. Step 1, census (no computation)

One table in RESULT.md of every kappa route on record (ELM1, PID1, PAS paper, premise-A lanes, KPE1, KAP32, HZN1/2,
KME1, KDL1, HOLD1, KLN1, FINAL6, BST1, LEAN2, FPC1, ENTROPY1, HORIZON_JOIN, XKP1, V4K2, DRV1 P6/A12) and every prior a0 /
kappa data fit (CFG493, KDR4, FTG1, XKP1 RAR, STANDING rows), with folder, commit and word, so nothing is redone.

## 3. Step 2, per-gate fits (each footing separately; never pooled across footings)

Per row: kappa_hat, the 68 % interval (Delta chi2 <= 1), chi2(1/2) - chi2_min, chi2(kG) - chi2_min, and
**D = chi2(kG) - chi2(1/2)** (positive: 1/2 fits better).

| id | gate | harness (read-only import or exec of the committed text; a0 overridden only) | likelihood |
|---|---|---|---|
| S1 | G10a SPARC | QX8 `load_sparc`, `fit_one`, `pooled` (algebraic law, Upsilon free per galaxy on QX8's grid) | kappa_hat = argmin of QX8's pooled rms over log a0 (step 0.001 dex, golden refinement); sigma_stat = sd of the same over 300 galaxy bootstrap draws (seed 20261210); sigma_sys = half the shift between distances x1.05 and x0.95 (g_obs scaled by 1/d); Gaussian in log a0 with the quadrature sum |
| S1w | G10a gate word | same grader | the kappa window where QX8's own line passes: rms <= 0.0660 (canonical) / 0.0658 (alt) **and** median Upsilon in [0.50, 0.80]. A window, not a likelihood |
| S2 | SPARC RAR, fixed M/L (information) | XKP1 `xkp1_rar.json` as committed | log a0 -9.9686, sigma = 0.0305 (+) 0.1235. Same galaxies as S1: never summed with S1 |
| L1 | KiDS galaxy-galaxy lensing RAR | Brouwer et al. 2021 Fig-4-5-C1 isolated lenses, no bins, `real_research/data/lensing_rar/brouwer2021_rar/` with its covariance; g_obs = 4 G ESD_t/(1+K) as AFS1 `kids_points` reads it; g_bar the file's column 1 | chi2 in g_obs with the full covariance (Hartlap not applied; the file's covariance as given), form B law g = nu(g_bar/a0) g_bar; sigma_sys = half the a0 shift for g_bar x 10^(+-0.17) (CFG493's M* band); Gaussian in log a0 with stat (Delta chi2 = 1) (+) sys |
| L1r | KiDS late z 0.20 (information) | CFG493 report-only route | log a0 -9.8061 +- 0.1054; never summed with L1 |
| M1 | G12 Milky Way, Gaia DR4 curve | KDR4 `kdr4_scan.py` imported (`vc_rmv`, `chi2`, `b1mix`, `load_meas`, its frozen file) | chi2(kappa) profiled over the stellar-mass scale s on 41 points in [1 - 2 DS, 1 + 2 DS] with prior penalty ((s - 1)/DS)^2, DS = 0.57/5.43; kappa on a 0.0025 grid in [0.30, 0.90] plus 0.5 and kG exactly |
| D1-D5 | dwarf rows 35-37 (+ LG field) | RGD1 `rgd1_rb2.py --run ON` text exec'd with only its A0 line scaled by kappa/0.5 and its output folder moved into this lane | per class: the graded statistic r(kappa) (class `prim` median; Coma's main posterior median) on kappa in {0.30, 0.40, kG, 0.50, 0.60, 0.80, 1.20, 2.00}, interpolated linearly in log kappa; chi2 = (r/u)^2 with u the record's uncertainty at 1/2 (95 % width / 3.92; Coma posterior sd). Classes: D1 MW classical, D2 Coma UDGs, D3 MW ultra-faint, D4 bright M31, D5 LG field |
| W1 | wide binaries, REL-WB 250 pc gamma-hat vs the bare law (G15 rows) | FTG1's committed rows | gamma_pred linear in log a0 through the two footing predictions (1.1614 at 9.3603e-11, 1.1917 at 1.1312e-10); datum 1.1375 +- 0.0629 (canonical's sample) / 1.1575 +- 0.0572 (alt's) |
| W2 | DR4CS1 shell (information) | FTG1's rows | same map, (1.1762, 1.2255); 1.0525 +- 0.0365 / 1.0450 +- 0.0405 |
| N | no a0 handle | record | G1 (Cassini Q2 under the L* screen; record max Q2 1.9e-34 vs bound 5.2e-27, a margin of about 1e7, while Q2 scales as a0^(3/2) times a function of g_e/a0, so no kappa in [0.1, 10] can close it; not rerun, 1357 s); G2 (screened, gamma_v - 1 = 8.1e-6, a0-free); G3 (G M / L*^2, a0-free); G14 CMB and growth (a0 enters only through the X-kappa tie, which this lane forbids; with X fixed the CMB sees H0 and Omega, not kappa); GL1 CMB lensing (record: a0 does not enter). Each gets the word NO HANDLE and excludes neither value |

Not refit (heavy, and graded NOT DECIDED or FAILS on precomputed per-footing fields): G16 (QUMOND fields per footing),
G11a's rule-6 layout grader (per-footing precomputed layout), G10c, G13a. Listed as NOT RUN with the reason.

## 4. Step 3, Lean (`KGD1.lean`, standard axioms only, zero sorry; twins in `mutate/` must fail)

L1 a0 = k c H sqrt(3/(8 pi)) from rho = 3 H^2/(8 pi G). L2 kG sqrt(3/(8 pi)) = 1/(2 pi), so a0(kG) = c H/(2 pi).
L3 0.4606 < kG < 0.4607, kG < 1/2. L4 a0(kG)/a0(1/2) = 2 kG in (0.9212, 0.9214). L5 Gaussian D closed form and sign
(midpoint (1/2 + kG)/2). L6 resolving power: for kappa_hat between the two values |D| <= (1/2 - kG)^2/s^2, so a gate
with s > (1/2 - kG)/2 (in (0.01965, 0.01970)) cannot decide. L7 the word map below and its soundness. L8 a fixed a0 read
on two footings gives kappa_2 < kappa_1 when H_1 < H_2. Twins: M1 the GHY product at 1/pi; M2 the width at 0.03.

## 5. Words (per row, per footing)

- **DATA PREFER 1/2** if D >= 4; **DATA PREFER KAPPA_GHY** if D <= -4; else **NOT DECIDED**.
- A row **EXCLUDES** a value if its chi2 - chi2_min >= 9.
- Windows (S1w) and N rows carry no preference; S1w EXCLUDES a value that lies outside its pass window.
- **Overall, per footing:** sum D over the independent likelihood rows S1, L1, M1, D1, D2, W1 (rows whose class is FAILS
  at kappa = 1/2 in the record, D3 and D4, and the information rows S2, L1r, W2, D5 are reported, not summed). The
  overall word is from the sum with the same +-4 thresholds, except **NOT DECIDED (CONFLICT)** if two summed rows carry
  opposite decided words. **Across footings:** the same word on both, else **NOT DECIDED (FOOTING-DEPENDENT)**.
- Overall kappa (information): the inverse-variance combination of the Gaussian-read summed rows, per footing.

## 6. Controls and twin

- K0: S1 at kappa 1/2 reproduces QX8's law rms 0.0541 @ U 0.52 / 0.0537 @ 0.44 (+-6e-4, +-0.011); M1 at s = 1,
  kappa 1/2 reproduces KDR4 chi2 7.90 / 7.07 (+-0.01); each dwarf run at 1/2 reproduces RGD1 `rgd1_run_ON.json` class
  statistics to 1e-9; W1 at the two footing a0 returns FTG1's predictions exactly.
- K1 planted: SPARC g_obs replaced by the law at Upsilon 0.5 with a0 = kG F_canonical and 0.10 dex Gaussian scatter
  (seed 20261210); S1's estimator must return kappa within 2 sigma of kG, and D <= -4 must not be read on the real-data
  sigma unless the planted D is <= -4 too (information).
- MUTATE (`--mutate`): a0 = A0[f] (kappa/0.5)^2. The S1 and M1 kappa_hat must move by more than 0.01 on both footings,
  else the twin did not bite.
- Peak RSS <= 6 GB; no network; no raw data committed; outputs written only inside this folder.

## 7. What the answer is not

It is a fit after the data, not a prediction. A preference word is a data preference between two fitted values, not a
derivation; kappa stays FITTED whatever the word. No gate word, scorecard word or postulate changes.
