# HZR1 RESULT: STILL DATA-GATED (0 clean)

**No new public object passes the pre-registered a0(z) target gate, on either the v1 text or the v2 gate.** The
registered deep-rotator BTFR test stays data-gated. The count of clean deep-MOND rotators at z >= 2 is still 0; the
decision needs 3 at +-0.10 dex or 4 at +-0.20 dex. Nothing was graded with the frozen statistic, because nothing
was admitted.

Carl's decision (2026-12-09): search for new high-z rotator data and grade any that clears the gate. Criteria:
`FROZEN_CRITERIA.md`, committed alone before any search (origin 7e27b8e762). Information only. HZR1 adopts nothing,
changes no gate word (card 10/5/2), and does not touch the pre-registration (DOI 10.5281/zenodo.22563139; v2
10.5281/zenodo.22961490). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold dark energy is a gravitating
field component.

## Closest miss: Az9

Az9 (z = 4.274, cluster-lensed with mu = 7 +- 1, [CII] V/sigma = 5.3) is the nearest miss. It is a real
low-mass rotator: M* 2e9, log M_H2 9.77, so M_b ~ 1.0e10 M_sun. It was published in 2023, and the 21-object ledger
missed it because the ledger was built for z ~ 1.5-3.3. It still fails three gate lines:
- **Gate 1 (deep MOND).** The [CII] disc has r_half = 1.8 kpc. Reaching g_bar = 0.30 a0 needs the kinematics to
  extend to 7.0 kpc (canonical) or 6.4 kpc (alt). Even at an optimistic 3 r_half = 5.4 kpc, g_bar is 0.51 / 0.42
  a0. R_out is not reported.
- **Gate 3 (lens control, v2).** dlog mu = 0.058, against the v2 limit of 0.05. It passes the v1 limit of 0.08.
- **Gate 4 (geometry).** Inclination and beam count are not reported.

So Az9 is a **high-acceleration rotator** of the control kind (like A1689B11), not a flagship.

## Candidate table (inputs as published; `hzr1_candidates.json`, `hzr1.out`)

| object | source | z | gate 1 deep | gate 2 rotation | gate 3 lens (v2) | gate 4 geometry | gate 5 z (v2 >= 2) | v2 | v1 |
|---|---|---|---|---|---|---|---|---|---|
| Az9 | Pope+2023 ApJL 951 L46 (arXiv:2306.10450); CO(4-3) arXiv:2405.04582 | 4.274 | NOT REPORTED (R_out); optimistic 0.51/0.42 a0, FAIL | pass (V/sig 5.3) | FAIL 0.058 | NOT REPORTED | pass | fail | fail |
| CSWA 13 | Rhoades+2025 (arXiv:2503.22039) | 1.87 | NOT REPORTED (no gas) | NOT REPORTED (thick, high-dispersion disc) | NOT REPORTED | NOT REPORTED | FAIL | fail | fail |
| ALPINE-CRISTAL-JWST discs (5 of 18) | Gomez-Espinoza+ (arXiv:2611.07064, 2026-11) | 4-6 | FAIL: stars alone of the lightest disc at 3 kpc = 0.52 a0 | best V/sig ~1.9, most ~1 | pass (unlensed) | NOT REPORTED | pass | fail | fail |
| HZ10 | A&A 715, A118 (2026-11) | 5.65 | NOT REPORTED (massive; DM fraction assumed 30 %) | FAIL (disturbed, V/sig ~2) | pass | NOT REPORTED | pass | fail | fail |
| JADES DR3 stacked curves | arXiv:2609.14071 (2026-09/10) | 1.5-3.5 | NOT REPORTED | no per-object forward model | pass | NOT REPORTED | pass | fail | fail |
| MSA-3D 30 discs | Espejo Salcedo+ (arXiv:2606.27853) | 0.57-1.69 | (already graded by MSA1, NO VERDICT) | | | | FAIL | fail | fail |
| MUSE-DARK II lensed emitters | Jeanneau+2026 A&A 709 A120 (arXiv:2603.28856) | 0.5-1.5 | (in the record: Jeanneau refit, NO VERDICT) | | | | FAIL | fail | fail |
| OLAS M0717-02064 (ledger) | VENUS arXiv:2611.33142 (2026-11): first JWST imaging and a new lens model of M0717, no spectroscopy | 2.07 | FAIL (ledger bracket to 1.29 a0) | FAIL (not forward-modelled) | NOT REPORTED | NOT REPORTED | pass | fail | fail |

Information only, not gate entries:
- **Alcock, MNRAS 551 L (arXiv:2609.38796).** Refits MUSE-DARK III and gets a0 ∝ (1+z)^0.78±0.15. It is already in
  the record (a9bf7e6d57).
- **arXiv:2610.21441.** A review / white paper on resolving disc assembly from the epoch of reionisation to cosmic
  noon. It has no new data.
- **Theory-only preprints.** arXiv:2608.10073, 2608.11575 and an SSRN a0 ∝ E(z) note were not graded.

## Named ledger follow-ups

None found for OLAS M0717-02064, SL2S J021737, Abell 68 C4 / C20b, Cl 0949+5153 or A1689B11. The only new
material is VENUS's JWST imaging of M0717 (no spectroscopy). The 10-27 archive search
(`data_assembly/a0z_lensed_targets_2026-10-27/`) found no NIRSpec IFU cube for any lensed z 1.5-2.6 rotator. HZR1
found no published one since then. MACS2129-1833's [CI] data (2025.1.00360.S) stay proprietary until 2027-01-07.

## MUSE-DARK-type a0(z) measurements against CSA1 (information)

There is no new independent sample measurement in the window. A MUSE-DARK IV was not found. The only new a0(z)
number is Alcock's refit of the same 79-galaxy MUSE-DARK III sample, which the record has already read. CSA1's row
is unchanged:
- MUSE-DARK III slope: 0.4262 +- 0.0806 per unit z.
- Form B's slope under distance-allowed histories: 0.003-0.056.
- Pull: 4.6-6.2.

Form B's own cross-check still FAILS against MUSE-DARK III as published.

## Predictions the grade would have used

These are footing-independent, as Delta = log a0(z)/a0(0) (`hzr1.out`):

| z | flat | form B, Lambda | form B, DESI+Pantheon+ | form B, DESI+DESY5 | form B, DESI+Union3 | a0 ~ H(z) |
|---|---|---|---|---|---|---|
| 2.0 | 0 | 0 | -0.059 | -0.065 | -0.068 | +0.482 |
| 2.5 | 0 | 0 | -0.085 | -0.099 | -0.111 | +0.576 |
| 3.0 | 0 | 0 | -0.111 | -0.133 | -0.151 | +0.660 |

Sign convention (disclosed in the criteria): the pre-registration's Delta_BTFR = log M_b - 4 log V_f - C0, with
"+0.33 for a rising a0", has the opposite algebraic sign to its own definition. HZR1 grades on the v2 form log
a0(z)/a0(0), where a rising a0 is positive.

## Controls (`hzr1.out`: 0 control FAIL)

- **K0.** The 21-object ledger re-scores identically, row by row, on both footings, with 0 flagship passes.
- **INJ.** A planted form-B object (z 2.5, g_bar 0.15 a0, V/sig 3, i 55, 7 beams, dlog mu 0.04) passes every v2
  line and grades Delta -0.0000 against 0.0000 planted. Its a0 ~ H(z) twin grades +0.5760 against +0.5760.
- **MUTATE.** The inverted deep-MOND line rejects the planted object, and a0(0) x 10 moves Delta by -1.0000 dex.
  Both bite.
- **Lean.** `HZR1.lean` exits 0 (8 candidates, 0 v2 passes, word = STILL DATA-GATED). The mutant
  `HZR1_MUTATE.lean`, which claims word 0, exits 1.

## Search log (2026-12-09; web search engine used only to reach arXiv, ADS, journal and archive pages; no logins)

1. JWST NIRSpec IFU lensed low-mass rotation curve z ~ 2.5 (extended). Found MSA-3D, 2609.14071 and the
   lens-galaxy TDCOSMO papers (not sources).
2. NIRSpec MSA-3D follow-ups and GA-NIFS / cosmic-noon low-mass discs (extended). Nothing new at z 2-3.
3. ALMA [CII] / CO lensed rotating low-mass discs z > 2 (extended). Found Az9 and HZ10.
4. KMOS / ERIS lensed kinematics 2026 (extended). Nothing new; KLASS and KLENS are already in the record.
5. MUSE-DARK series and RAR / a0(z) at cosmic noon (extended, plus "MUSE-DARK IV"). Found only MUSE-DARK I-III and
   Alcock; no Paper IV.
6. Named ledger objects (extended). Found VENUS imaging only.
7. JWST Cycle 5 IFU programmes on lensed cosmic-noon dwarfs (standard). Found none, only lens-galaxy and
   time-delay programmes.
8. High-z BTFR / TFR 2026 (extended) and MOND / a0 at high z with JWST (extended). Found ALPINE-CRISTAL-JWST; the
   rest were theory preprints.

Limits: the search engine is not a complete arXiv crawl. A paper with no abstract-level keyword match in
September-December 2026 could be missing. No archive data were downloaded.

## Files

`FROZEN_CRITERIA.md`, `hzr1.py` -> `hzr1.out` / `hzr1.json`, `hzr1_candidates.json`, `HZR1.lean` /
`HZR1_lean.out`, `HZR1_MUTATE.lean` / `HZR1_MUTATE_lean.out`.
