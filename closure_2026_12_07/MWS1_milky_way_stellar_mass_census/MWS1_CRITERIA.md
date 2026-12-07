# MWS1 FROZEN CRITERIA: the Milky Way rows on a halo-free stellar census

Written 2026-12-07, before any MWS1 grade. Committed alone. Opened on the owner's words "open the milky way star mass
lane". kappa = 1/2 and the share 5.41 FITTED; footings never pooled (canonical a0 9.3603e-11, alt 1.1312e-10); Rule 6 and
P9 stay ADOPTED; no dark-matter particle; LCDM graded prediction against prediction. **Adopts nothing.** A word here changes
no registered label and no gate word; it says only whether the row's committed word HOLDS or FLIPS when McMillan 2017's
stellar mass is replaced by a census that fits no dark halo.

## 0. What exists before this file (no grade)

- `run/mws1_tab.py`: CFG553's sealed prediction script (`cfg553_predict.py`) executed read-only with asserted
  single-occurrence substitutions: the census line (S_LIST), the two output paths, and CFG532's absent-compilation line
  (comparator curve C3 only; the placeholder KAP1 and KZD1 already use). **Smoke-tested at McMillan's census only:**
  `run/tab_mcm.json` equals the sealed `cfg553_predictions.json` in every number of predictions, bands, separations,
  grids and baryon variants (largest relative difference 0); the script's own checks read 7/8, as the sealed run did.
- `run/mws1_inputs.py` / `run/mws1_inputs.json`: the census inputs below, and McMillan's local stellar surface density in
  the record's own density functions: Sigma*(R0 = 8.122) = 47.16 Msun/pc^2, M* on the grid 5.45e10.
- The literature read (section 1). No row of any lane has been re-scored at any census other than McMillan's.

## 1. Literature (full texts read; quotes under 15 words)

**McMillan 2017 (arXiv:1608.00971) is not halo-free, and it carries an LCDM prior.**
- The disc normalisations Sigma0,thin and Sigma0,thick are free parameters fitted jointly with an NFW halo to maser,
  terminal-velocity, Sgr A* and K_z(1.1) data. There is no prior on the local stellar surface density.
- He writes: "We take as a prior the relationship between the total stellar mass" ... "and the virial mass" (Moster,
  Naab & White 2013 abundance matching of Millennium haloes, 0.2 dex). A concentration prior from Boylan-Kolchin is used too.
- Only the scale lengths (Juric 2008 photometry, 2.6 +- 0.52 and 3.6 +- 0.72 kpc) and the bulge (8.9e9 +- 10 %) come from
  outside the halo fit.
- So `closure_2026_12_05/DR4LA1_lcdm_assumptions_in_dr4_papers/RESULT.md:51-52` filing McMillan 2017 as N (LCDM-shaped
  form, parameters free) is **re-examined as L**: an abundance-matching stellar-to-halo prior enters M*. This lane
  records that finding; it does not edit DR4LA1.
- Its best fit implies Sigma*(R0) about 46 Msun/pc^2 (47.2 in the record's density), against star-count values 31.6-35.5.

**Halo-free determinations (the inclusion rule: the number is set by star counts or photometry and a mass function,
with no dark-halo parameter fitted in the same model and no LCDM prior):**

| id | quantity | value | IMF, R0 | halo? |
|---|---|---|---|---|
| Lian+2025, arXiv:2508.13665 | total M* | 2.607 +- 0.353 (syst) +- 0.148 (stoch) e10 (disc 1.935, bulge 0.673) | Kroupa, 8.2 | NO (Gaia + APOGEE selection-corrected profiles; an NFW is fitted only afterwards, for the DM share) |
| Lian+2025 | Sigma*(R0) | 31.56 +- 2.81 Msun/pc^2 | Kroupa | NO |
| McKee, Parravano & Hollenbach 2015, 1509.05334 | Sigma*(R0) | 33.4 +- 3 | counts | NO |
| Flynn+2006, astro-ph/0608193 | Sigma*(R0) | 35.5 (no error) | counts | NO |
| Bovy 2017, 1704.05063 | Sigma*, thin only | 23.0 +- 1.5 | Kroupa | NO (partial component) |
| Licquia & Newman 2016, 1607.05281 | R_d | 2.64 +- 0.13 kpc | photometric | NO |
| Valenti+2016, 1510.07425 | bulge M* | 2.0 +- 0.3 e10 | measured MF | NO |

Excluded by the rule, recorded: Bovy & Rix 2013 (38 +- 4; halo fitted), Licquia & Newman 2015 (6.08 +- 1.14; disc from
Bovy & Rix, INDIRECT), Bland-Hawthorn & Gerhard 2016 (5 +- 1; median of halo-inclusive models), Portail+2017 (M2M with a
fitted halo), Robin+2003 (dynamical self-consistency with a halo), Wegg+2016 (disc normalised to Bovy & Rix), Cautun+2020
(LCDM contracted halo), McMillan 2017 (above).

## 2. The frozen input set (three censuses, each its own row, never pooled)

The record's model keeps McMillan's stellar SHAPE (bulge, thin and thick discs) and scales its normalisation by s
(stars x s + gas; gas unchanged). Each census is five variants s = (M_c + k sigma) / 5.43e10, k = -1, -1/2, 0, 1/2, 1,
labelled B1_s- ... B1_s+ exactly as McMillan's band was. Every scorer then runs its own code with only that list changed.

| census | M_c +- sigma (e10 Msun) | s centre +- | band s- to s+ | construction |
|---|---|---|---|---|
| **N1 Lian+2025 total** | 2.607 +- 0.383 | 0.480 +- 0.070 | 0.410-0.551 | syst and stoch in quadrature |
| **N2 components** | 5.266 +- 0.456 | 0.970 +- 0.084 | 0.886-1.054 | McKee Sigma* 33.4 +- 3 at R0 8.2, single exponential with R_d 2.64 +- 0.13 (disc 3.266 +- 0.343), plus Valenti bulge 2.0 +- 0.3 |
| **N3 local anchor** | 3.845 +- 0.345 | 0.708 +- 0.064 | 0.645-0.772 | s = McKee 33.4 +- 3 / McMillan's 47.16 in the record's density |

Stated plainly, before any grade:
- No normalisation-only census reproduces Lian's galaxy: its inner profile is flat inside 7.5 kpc, so McMillan's shape
  at s = 0.48 puts Sigma*(R0) at 22.6, below Lian's own 31.6. N3 matches the local count; N2 is the single-exponential
  extrapolation Lian argues overestimates the inner disc by about 2.2. The three bracket the halo-free range.
- A row's verdict is reported per census. **The row's MWS1 word is HOLDS if all three hold, FLIPS if all three flip,
  and DEPENDS ON THE CENSUS (naming which flip) otherwise.** No census is the headline over the others.
- Lian's shape itself (flat inner profile) is not graded here; it needs a new density in CFG514's grid (follow-up).

## 3. Rows regraded, with the word each must reproduce at McMillan's census

| row | committed word (source) | MWS1 regrade |
|---|---|---|
| **G12** (GTL1 LEDGER:76-77) | PASSES / PASSES | ARA3 rule: PASSES iff no MWB1 row reads EXCLUDED (FRAMEWORK-EXCLUDED or BOTH EXCLUDED) and LFL1's vector does not read PREDICTED HALO PREFERRED or BOTH EXCLUDED. MWB1 `score_analysis` and LFL1 `score` imported unchanged; the Sealed object and LFL1's Halo built from the census tab. Curve: the release-day `sb1_dr4_mwb1.json`. **The LCDM rival gets the same new baryons**: LFL1's `baryon_profile` reads the census tab's NFW variants, so the predicted halo is contracted on the census baryons (like for like, owner rule 11-28). |
| **KDR4** (KAP1 RESULT) | kappa = 1/2 INSIDE the B1 envelope (68 %), both footings | `kdr4_scan.py` executed with the census S_LIST; same file, covariance, chi2. **Departure, pre-result:** KGRID widened from 0.300-0.800 to 0.200-2.000 at the same 0.0025 step (a low census pushes kappa past 0.8); the control (K3) shows McMillan's numbers unchanged by the wider grid. An interval touching a grid edge is printed "open". |
| **FTG1 (iii)** direct a0 subset | 1/2 within 2 sigma: canonical +0.21, alt -1.14 sigma | FTG1's `kd_meas` and inverse-variance combination with CFG493 (-10.1073 +- 0.0985) recomputed from the new KDR4 rows. Word: \|z_kappa_half\| < 2 per footing. FTG1's tally word (LEVEL) leans on DR4MJ1's block B, which is not re-run: **not regraded** (follow-up). |
| **KZD1** (RESULT) | form B kill-only NO VERDICT on every row; like for like LEVEL on every row; both footings | `kzd1_predict.py` executed with the census S_LIST (output paths substituted), then `kzd1_run.py` on the same raw DR4 rows (`../_external_data/kzd1_dr4`, sha-logged as before) with the census predictions. Every label in `labels[foot]` compared with the committed `kzd1_dr4.json`. |
| **MWR1** (RESULT) | a0 A: DOES NOT SEPARATE THE FOOTINGS; a0 B: same; kernel alt: ALLOWS A t* DEPARTURE; kernel canonical: NO WORD (calibration) | `mwr1_core.py` executed with S_LO, S_HI = the census band ends (43-point grid, uniform prior), `mwr1_run.py` then run unchanged with its output path substituted. Words compared as full strings (a suffix such as "(both footings outside 3 sigma)" is a different word). The calibration file `mwr1_calib.json` is carried, not re-run; so kernel canonical stays NO WORD (calibration) by construction and is **not regraded**. |

Information rows (numbers compared, no code re-run, no word):
- CFG532 README:62: RM-phi needs M* 6.3-7.2e10 (+1.5 to +3.0 sigma above McMillan); placed against N1-N3.
- KESC1 RESULT:32-33: escape speed alone leaves kappa and M* correlated at -0.96; the census moves kappa along it.
- DA1 README:47 listed Eilers, Ou and DiskMass as CANNOT CHECK; MWS1 does not trace those.

## 4. Controls (run first; every row's grade is read only if its control passes)

- **C0** tab_mcm equals the sealed CFG553 JSON (largest relative difference < 1e-9).
- **K1 G12** at McMillan's census: LFL1 chi2 form B 7.72 / 7.01, predicted halo best 7.24 / 7.24, Delta -0.48 / +0.23
  (2 decimals); every MWB1 row label as committed (NOT DIAGNOSTIC).
- **K2 KDR4** at McMillan's census with the widened grid: kappa_best 0.5800 / 0.4825, envelope 0.4675-0.7350 /
  0.3875-0.6075 (exact).
- **K3 FTG1** at McMillan's census: kappa 0.515 +- 0.070 / 0.428 +- 0.058 (3 decimals).
- **K4 KZD1** at McMillan's census: the regenerated predictions equal the committed `kzd1_predictions.json` (relative
  1e-9) and the re-run's labels and K_z(R0, 1.1) = 72.00 equal the committed `kzd1_dr4.json`.
- **K5 MWR1** at McMillan's census: words and a0 medians equal the committed `mwr1_run.json` (relative 1e-6).
- **K6 the census is really used:** for every census tab, the B1_s1 variant's grid stellar mass equals s x McMillan's
  grid stellar mass to 1e-6, and s equals the census centre.

## 5. Mutation twin (separate outputs, `_MUTATE` suffix)

`MWS1_MUTATE=1`: the census substitution is silently skipped (every row runs McMillan's list while labelled with the
census). K6 must FAIL (exit 1). A second twin, `MWS1_MUTATE=2`, flips each row's HOLDS/FLIPS comparison
(committed word negated); the Lean twin carries it and must fail to compile.

## 6. Lean

`MWS1.lean`: one `decide` theorem per row x footing x census on integer-scaled numbers (Delta chi2 x 100 against the
-900 gap; kappa x 10000 against 5000 and the envelope; z x 100 against 200), plus the control equalities. `MWS1_MUTATE.lean`
asserts the opposite of one HOLDS or FLIPS and must exit 1.

## 7. By-hand expectations (stated before any grade, both directions)

- **KDR4:** across McMillan's +-10.5 % band kappa_best ran 0.545-0.630 (canonical): d ln kappa / d ln s about -0.7.
  N1 (ln s -0.73) predicts kappa about 0.95 canonical / 0.80 alt; N3 (ln s -0.35) about 0.74 / 0.62; N2 about 0.59 /
  0.49. So **KDR4 is expected to FLIP on N1 and probably on N3** (1/2 leaves the envelope), and to hold on N2.
- **FTG1 (iii):** a higher KDR4 kappa pulls the combination up; on N1 the alt footing may move from -1.14 sigma toward
  and past zero, the canonical past +2 sigma. Expected FLIP (canonical) on N1, uncertain on N3.
- **G12:** at lower s form B's curve drops and the predicted halo, free in four masses and contracted on the same lighter
  baryons, can rise to meet the data. With 2 % floor and 3 % normalisation the chi2 values sit near 7 for 39 points, so a
  -9 gap needs form B's curve off by several percent across the range. Expected HOLDS on N2; N1 may FLIP to FAILS
  (canonical first, since canonical a0 is the lower).
- **KZD1:** total errors are 14 Msun/pc^2 on K_z(R0, 1.1) against a model shift of order 10-15 % of the stellar part;
  expected HOLDS on all three.
- **MWR1:** the a0 posterior moves up roughly as 1/s at fixed curve; on N1 both footings may fall outside 3 sigma (a
  word change by the full-string rule). Expected HOLDS on N2, possible FLIP on N1 and N3.

## 8. Not changed

Every committed file of CFG553, CFG532, MWB1, LFL1, KAP1/KDR4, FTG1, KZD1, MWR1, DR4LA1 and GTL1; every sealed label;
every gate word. Departures after this file go in dated files labelled PRE- or POST-RESULT.
