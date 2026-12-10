# GPC1 frozen criteria: G11a (KiDS outer lensing), the data and estimator assumptions behind the fail

Written 2026-12-10, before any GPC1 script or number. Carl's decision (2026-12-10): keep going on the honest gaps.
Gap pair C of OCS1 (`closure_2026_12_10/OCS1_outside_charge_class/`): G11a against G11R1's limit. G0b is a NO-GO by
Carl's decision 2026-12-10 (`CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md`), so G11a is an open gap.
**Information only: adopts nothing, changes no gate word.** kappa = 1/2 and 5.41 FITTED. Footings never pooled
(canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2). Cold dark energy is a gravitating field component. No network: no
fetch (no GO line for this lane). Data on disk only.

## 0. The G11a record (step 0, read before this file was written)

| lane | what it graded | word |
|---|---|---|
| KRR1 (11-24) | KiDS large radius, B21 data, truncated halo | STILL FAILS |
| SLS1 (11-19) | second-law search on host-free lenses; its counts feed FBR1's a1 | H4 NO VERDICT |
| FBR1 (12-03) | rule 6 at P9, SLS1 counts (W0); the frozen row | FAILS / FAILS (319.0 / 316.9) |
| ISO1 (12-03) | counts recounted around the 181,477 stacked lenses (W1) | FAILS / FAILS (199.1 / 195.8) |
| CRL1, OSK1, TAE1 (12-03) | correlated component, one number, turnaround edge | FAILS EVEN AT UPPER BOUND; ONE NUMBER CANNOT FIT; FAILS WITH ANY EDGE |
| KSY1 / KSI1 / KSI2 (12-03) | outer systematics; spectroscopic isolation (DESI DR1); where the gap lives | gap closes around host-free lenses (KSY1); NO VERDICT / NO POWER; not one sky part |
| HFG1 (12-04) | host-free, own errors | FAILS AROUND HOST-FREE LENSES |
| EFG1, EHS1, TAS1, JGS1, LFX1 (12-08) | external field; one-edge halo; turnaround shell; joint search; LCDM like for like | no help; NO EDGE FITS; FAILS; NO MEMBER PASSES; SHARED FAIL (LCDM 8954) |
| KLG1 (12-08) | KiDS-Legacy shear, host-free | FAILS, FRAGILE (additive form passes) |
| RAW11 (12-09) | raw DR4.1 and Legacy shear, own estimator, 56 data x 432 model cells | NO VERDICT (control); with a1 on, 0 cells pass |
| GLX1, JLS1, WEB1, EGA1, RVL1, CHQ1, LAW1, MUT1 (12-09) | layouts, phi + psi, nonlinear environment, mass-slope action, rivals | MOVES; no candidate closes G11a; DOES NOT MOVE; NO; FAILS for all rivals |
| G11R1 (12-09) | the three graders reconciled | RECONCILED; ERRATUM CANDIDATE; JOINT PROFILE DOES NOT |
| G11A_GROUPS (deepseek_push, 12-10) | acceleration-keyed charge on the raw row | NO (inside the q budget) |
| OCS1 (12-10) | outside-charge class, pair C | G11a x C8 contradict |
| CHARGE_SYM / KO1 | charge symmetry input; KiDS stack traps | inputs only |

**Assumption ledger (what is tested on record, by whom, largest shift seen at 0.5-1.1 Mpc):**

| assumption | tested? | by | largest shift seen |
|---|---|---|---|
| covariance (B21 analytic vs own jackknife) | partly: jackknife only together with the raw data vector and per-bin levels | RAW11 A10, G11R1 W3->W4 | chi2 127.6 -> 58.8; G1M +0.009 dex. **Never tested: whether B21's covariance omits a signal-dependent term on B21's own data vector; whether the jackknife is calibrated by nulls under the grade it carries; Hartlap's share** |
| isolation criterion | yes | ISO1, KSI1, HFG1, KLG1, RAW11 info (f20 / f30 / HF230) | f20 passes on the raw stack (post hoc, another sample, Carl's decision) |
| stellar-mass level (GAMA scale, IMF) | yes | KRR1 (c), RAW11 C1 | <= 0.02 dex |
| **M* scatter and Eddington bias** | **no** | none (grep: no G11a lane) | - |
| photo-z dilution / Sigma_crit | yes | RAW11 A4, A5, A8 | <= 0.010 |
| two-halo / neighbour term | yes | G11R1 (counts), RAW11 C5, C6, GLX1 | 0.59 dex at 1.3-2.7 Mpc (the counts) |
| hot CGM baryons | on RAW11's raw W0 chain only (f_hot 0 or 1) | RAW11 C3 | -0.037 (shape grade). **Never on the registered chain (B21 data, W1 counts)** |
| boost | yes | RAW11 A6 | +0.027 (off is worse) |
| shear calibration m | yes | RAW11 A2 | 0 in shape; ~2 % in level |
| intrinsic alignments | bounded only | RAW11 dz sweep 0.1-0.3 | <= 0.010 |
| cold gas | yes | RAW11 C2 | <= 0.003 |

## 1. The registered grade (unchanged here)

PRX1 section 6 (`closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md`): `fbr1_g11a.py` /
ISO1's chain graded on B21's ESD with **B21's covariance** (KRR1's grade): every radius group (0.08-0.13, 0.15-0.25,
0.28-0.45, 0.5-1.1, 1.3-2.7 Mpc) has |A - 1| <= 2 sigma **and** chi^2 over 48 points has p >= 0.01 (line 73.68).
PRX1 allows a new ESD, "its covariance" and lens catalogue only from a later survey release produced by the survey
teams (D11a). **So the registered covariance is B21's.** The jackknife on RAW11's own stack is another data vector
(own estimator, own calibration, so per-bin levels are needed), with its own covariance: it is a departure that only
Carl can authorize. GPC1 prints it beside, never in place, and grades it with the full statistic (groups and chi^2),
not chi^2 alone.

Model: ISO1's build (KRR1 harness + rule 6 R6cX + FBR1 A2's counted-once line, W1 counts `iso1_nb_iso.npz`, all
181,477 lenses), CENTRAL corner (d_all 0.095, d_imf 0.15, a1, c_F 0.013). R_3 variants m, p run on every cell that
passes in c (a pass in c only is FRAGILE).

LCDM like for like: LFX1's L0 (Moster13 + Duffy08, NFW cut at R200c) on the same NS, CENTRAL; K0 against LFX1's stored
vector. Every data-side choice (covariance, Eddington) is applied to LCDM the same way. Hot gas is not added to LCDM
(its halo already holds every baryon; adding it would count it twice); that column reads "not applicable".

## 2. Tests

**T1 covariance (the brief's question).**
- (a) Decomposition on the W1 model, both footings, both raw catalogues (K1000 = DR4.1, LEGACY), D7 as published:
  raw data with (i) B21 cov absolute, (ii) B21 cov + levels, (iii) jackknife absolute, (iv) jackknife + levels with
  Hartlap (= G11R1 W4), (v) (iv) without Hartlap. Full statistic for each.
- (b) Null calibration (model-free): on each raw stack, chi^2 of the cross-shear vector and of the rotated-
  ellipticity vector against zero, under (1) the tangential jackknife (Hartlap), (2) B21's covariance scaled by
  kappa_b^-2 (kappa_b = B21 / raw level per bin, from data only: d_raw' C_B21^-1 d_B21 / d_raw' C_B21^-1 d_raw over the
  0.08-0.45 Mpc points, weighted by B21's covariance).
- (c) **C-AUG**, the one covariance variant on the registered data vector: C_AUG = C_B21 + E, with E = kappa_b
  kappa_b' (C_jk,t - C_jk,rot) from the raw K1000 stack (the tangential jackknife's excess over pure shape noise: the
  signal-dependent term an analytic shape-noise covariance would omit), negative eigenvalues of E set to 0. LEGACY's E
  beside (fragility). **C-AUG is ALLOWED only if both hold** (fixed now, answer-blind):
  - J1: B21's sigma matches the raw stack's shape noise on the same lenses: median over the 0.08-0.45 Mpc points of
    kappa_b sigma_rot,raw / sigma_B21 lies in [0.8, 1.25] (B21's covariance is then a shape-noise covariance);
  - J2: the jackknife is calibrated by the nulls: the cross-shear null under (1) has 0.01 <= p <= 0.99 on both
    catalogues.
  If J1 or J2 fails, C-AUG is information only.

**T2 M* scatter and Eddington bias (never tested).** Tweedie's formula: E[x_true | x_obs] = x_obs + sigma^2
d ln p(x_obs) / dx, with p the observed log M* density of the parent pool (KiDS bright, r < 20, 0.1 < z < 0.5, as
ISO1's flag; the same +0.15 scale as lr_lenses), a Gaussian-smoothed histogram (0.05 dex kernel). Selection on
observed M* (bins, the 11.0 cap) is why the pool, not the lens sample, is the prior. sigma, measured on disk, answer-
blind: lenses matched within 1 arcsec to DESI DR1 BGS (spectroscopic z, Z_ASSIGNED_FLAG 0 / -1, LOGMSTAR > 0, KSI1's
match): sigma_K = 1.4826 x MAD(logM_KiDS - LOGMSTAR_DESI) / sqrt(2) (equal errors) is the PRIMARY; the full MAD
spread (all scatter on KiDS) is the upper bracket; uniform 0.1 / 0.2 / 0.3 beside. Lens masses: bins stay keyed to
observed masses (selection), the model reads x_true (and the gas formula at x_true). Neighbours: each MJ grid mass
mapped the same way (pool density). Applied to form B and to LCDM alike.

**T3 hot CGM on the registered chain.** f_hot in {0.5, 1} x M* added to M_b of lenses and neighbours (RAW11 C3's
bracket); 2 beside as information. Hot gas is not measured on disk for these lenses: a pass that needs f_hot > 0 rests
on a record bracket, not on data.

**Combinations.** C-AUG x Eddington PRIMARY x f_hot in {0, 0.5, 1}.

## 3. Words, per footing (never pooled)

Word **G11a-DATA** on the registered data vector (B21), the full statistic:
- **CLOSES**: some combination of ALLOWED, data-justified choices (C-AUG if J1 and J2 hold; Eddington PRIMARY, or the
  upper bracket) passes in R_3 c, m and p; with f_hot = 0.
- **PARTIAL**: no such pass, but (i) a pass needs f_hot > 0 (record bracket, not data), or (ii) some allowed choice
  moves the binding group (G1M, 0.5-1.1 Mpc) toward 0 by >= 0.02 dex or lowers chi^2 by >= 20 %.
- **DOES NOT MOVE**: every allowed choice moves G1M by < 0.02 dex toward 0 and chi^2 by < 20 %.
- **NOT EVALUABLE**: a K0 fails.
Beside, never in place: the jackknife reading (T1a iv-v) as DEPARTURE (Carl only), uniform sigma brackets, f_hot 2,
LEGACY's C-AUG. LCDM's word by the same rule beside.

## 4. Controls

- **K0:** ISO1 CENTRAL chi^2 199.1117588282 / 195.8266541520 (rel <= 1e-9); G11R1 W4 K1000 D7 58.8261340458 /
  63.3682174101 (rel <= 1e-8); LFX1 L0 CENTRAL vector (rel <= 1e-9) and chi^2 8954.142456.
- **K1 planted truth:** data := model x 10^0.1 on the G1M points: every grader (B21 cov, C-AUG, jackknife) returns
  G1M logA 0.100 and the other groups 0 within 1e-6. Tweedie on a planted population (draws from the pool density,
  noise 0.2 dex): the formula's shift matches the drawn E[x_true | x_obs] within 0.02 dex over 9.8-11.1.
- **K2:** sigma = 0 Eddington and E x 0 reproduce the base cell exactly (|d chi^2| <= 1e-9).
- **MUTATE (must bite):** the Tweedie sign flipped moves G1M the opposite way from PRIMARY; E x 4 changes chi^2 by
  more than 1.
- **Lean:** `GPC1.lean` (printed numbers -> words) exit 0; `GPC1_MUTATE.lean` (one flag flipped) exit 1.
- Compute: nice, single thread, no network; stop at 4 GB RSS.

## 5. By-hand guess (before any number)

Eddington lowers the high-mass lenses' true masses, so the model drops and G1M gets worse (DOES NOT HELP). C-AUG
inflates the outer errors; G1M's +0.185 at about 6 sigma will not fall under 2 sigma: PARTIAL at most. The jackknife
reading fails on the group test (G1M 2.9 sigma) though its chi^2 is under the line. Hot gas 1 x M* moves about -0.04.
Guess: **PARTIAL / PARTIAL** (covariance moves chi^2, nothing closes), LCDM still FAILS.
