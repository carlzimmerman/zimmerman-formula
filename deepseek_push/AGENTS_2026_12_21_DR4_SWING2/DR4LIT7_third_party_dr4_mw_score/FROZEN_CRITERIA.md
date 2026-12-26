# DR4LIT6: literature scan of 8–20 December 2026 and MWB1 scoring of qualifying published Gaia DR4 analyses

> **Provenance (DR4LIT7).** Inherited from `closure_2026_12_20/DR4LIT6_scan_and_mwb1_score/FROZEN_CRITERIA.md`, committed alone there; re-committed here alone before any fetch or number.

Lane `closure_2026_12_20/DR4LIT6_scan_and_mwb1_score`. This charter is committed alone, before any script, measurement file, scan table or score in this lane. Information only.
- Nothing is adopted.
- The labels are MWB1's frozen labels for rows registered IN FORCE (scored). This lane changes no rule, band or label definition.
- Frozen v3s κ = ½ stays FITTED.
- The canonical footing (a₀ = 9.360324825027975e-11 m s⁻²) and the alt footing (a₀ = 1.1312035414413022e-10 m s⁻²) are scored separately and never pooled.
- No existing or tracked file is edited.

## 0. What is known before this file (disclosed, not blind)

The literature scans DR4LIT1 to DR4LIT5 stopped on 2026-12-08. On 2026-12-20 a provisional web search found two Gaia DR4 papers that are not in the record:
- **Khoperskov, Kordopatis, van de Ven and Steinmetz**, arXiv:2612.26826, submitted 2026-12-16: a joint orbit-based dynamical fit to Gaia DR4.
- **Dillamore, Davies and Hunt**, arXiv:2612.25297, submitted 2026-12-15: bar resonances in Gaia DR4.

Two web-fetch reads gave values. Some table values came only from a model-extracted summary.

Those values were run once through the sealed scorer `closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py`, unedited, in a scratchpad outside the repository. Nothing from that run is committed. The scratch labels were:

| Row | Canonical | Alt |
|---|---|---|
| P3_rho_dark_Msun_pc3 (0.0117 ± 0.0008, statistical only) | EXCLUDED (vertical) | NO VERDICT FOR FORM B |
| P1_Kz11_R0 | NO VERDICT FOR FORM B | NO VERDICT FOR FORM B |
| P2_Vc_R0 | NOT DIAGNOSTIC | NOT DIAGNOSTIC |
| P2_V20 (214.9) | NOT DIAGNOSTIC | NOT DIAGNOSTIC |

The rules below were therefore written after a preliminary label was seen. They are fixed now and are not to be revised toward any label.

## 1. Scan (provisional web look-ups)

- **Window.** arXiv astro-ph (GA, SR, EP, CO, IM) and cross-lists, submission dates 2026-12-08 to 2026-12-20 inclusive.
- **Queries.** Search for "Gaia DR4" with each of the following. Every query string and its date are logged.
  - rotation curve / circular velocity
  - halo / enclosed mass / mass of the Milky Way
  - vertical force / K_z / surface density / local dark matter density
  - velocity dispersion σ_z
  - Oort constants
  - wide binaries / gravity test
  - stellar streams / potential
  - halo flattening / shape
- **Output.** `SCAN.md`, one row per paper found: arXiv id, date, authors, whether released DR4 data are used, which registered rows (MW1–MW14, M1–M8, WB third-party) it could feed, and the qualification result of section 2. No item is graded in the scan.

## 2. Qualification (applied per paper and per row, before any score is printed)

A paper qualifies for a row only if **all** of the following hold:
- (Q1) It uses released Gaia DR4 data. A forecast or a mock does not qualify.
- (Q2) It is a public preprint or a journal paper dated after 2026-12-02.
- (Q3) It is not built by the record. No self-built analysis is allowed (ledger status sentences).
- (Q4) For the vertical rows (P1, P3, P4) it reports the row's quantity as its own result: K_z or Σ at |z| = 1.1 kpc near R₀, the local dark density, or σ_z.
- (Q5) For the in-plane rows (P2) and the halo rows (P5) the value is at a radius the paper's tracers actually reach. A value the paper itself calls an extrapolation, or one beyond its stated sample or apocentre range, does not qualify. It is listed with the reason.
- (Q6) P5 rows additionally require a halo-tracer analysis, as the ledger says.

Known now, and applied without exception:
- **Khoperskov et al.** Their sample reaches about 9.2 kpc from the Sun, so M(<40 kpc) and V_c(20 kpc) are extrapolations. Neither qualifies for P5 or P2_V20.
- **Dillamore et al.** They state that V_c is constrained at R ≈ 15–20 kpc. V_c(20 kpc) therefore qualifies for P2_V20. Nothing beyond 20 kpc qualifies.

## 3. Values (read verbatim before scoring)

- **Source of each value.** Taken from the paper's own PDF or HTML text, abstract or table, with the location recorded in `VALUES.md`. A value known only from a model summary is not scored. It must first be read verbatim, by a second independent fetch or from the downloaded PDF text.
- **Errors.** σ_stat is the paper's quoted error. Asymmetric errors are symmetrised by their mean. σ_sys is the paper's own stated systematic. Where the paper states that its errors exclude systematics, σ_sys = 0, as MWB1 scores, and the paper's statement is quoted beside the label.
- **Several solutions.** Where a paper reports several solutions (for example the slow-bar and fast-bar solutions of Khoperskov et al.), the **primary** value is the paper's headline (abstract) value. Each solution is also scored separately as information. A row's printed label is the primary label. If the solutions' labels differ, this is stated in the same line.
- **Reference radius.** A value quoted at a reference radius (for example R_ref = 8.2 kpc) is used for the R₀ row with the paper's own R₀ in the JSON. MWB1's R₀ robustness applies only to curves; this is stated.
- **K_z.** Where only a range is given for Σ(|z| < 1.1 kpc), its midpoint is the value and its half-width is σ_stat.

## 4. Scoring

- **Scorer.** `mwb1_score.py --score <files>`, unedited, run from its own folder. Stdout is captured to `dr4lit6_score.out`. The scorer's SHA-256 and the sealed-file and decision hashes are printed. `--selftest` is run first and must pass.
- **Inputs.** One JSON measurement file per qualifying paper, in MWB1's schema, committed before the scoring run.
- **Information rule.** Any one-direction in-plane value carries MWB1 amendment A1's external-field dipole statement beside its label.

## 5. Registered caveat (written now, before the formal score)

**Model dependence of the vertical density rows.** Khoperskov et al. fix the dark halo as a spherical Einasto profile (axis ratio q = 1). Under form B, the extra field near the Sun comes from a flattened phantom component (in-plane phantom density about 0.44 ρ_b; DRX1 rank 4). A spherical-halo fit to a flattened source need not return the in-plane phantom density. The P3 row may therefore not be like for like.

This caveat is printed beside every P3 label. **It does not change the label.** The frozen MWB1 rule applies as it stands. Whether a spherical-halo local density is the quantity CFG553 sealed is a question for Carl, put in the result. The shape-independent total column P1_Kz11_R0 is reported in the same line.

## 6. Checks

| Check | Requirement |
|---|---|
| S1 | Scorer self-test passes (C1–C6 and C7b, as amended). |
| S2 | Every scored value carries a verbatim location; no summary-only value is scored. |
| S3 | Qualification table complete: every scan row has Q1–Q6 marked. |
| S4 | Hashes of the scorer, the sealed CFG553 file and the decision equal those printed by MWB1. |

## 7. Mutations (each must bite)

- **M1.** `MWB1_MUTATE=1` (RM-v and NFW swapped) is detected (exit 1).
- **M2.** A planted P3 measurement at the canonical RM-v band centre, σ as read, reads NO VERDICT FOR FORM B.
- **M3.** A planted P3 measurement 10σ below every member band reads EXCLUDED (vertical).

M2 and M3 are run as separate measurement files with separate outputs.

## 8. Lean

Certify, with the read values as explicit hypotheses and no axiom declarations:
- (a) the kill-only rule: if d ≥ 3 from every member band then EXCLUDED, else NO VERDICT;
- (b) for each P3 value scored, the inequality that decides its label on each footing.

A false twin, with one inequality flipped, must fail to build. Build with the record's relative-path command.

## 9. Words

- **DR4LIT6-SCORED.** At least one qualifying analysis was scored. Each row × footing label is printed as MWB1 gives it, with the caveat of section 5 beside every P3 label.
- **DR4LIT6-NO-QUALIFYING-ANALYSIS.** Nothing qualifies after section 2.
- **NOT EVALUABLE.** The scorer cannot run unedited, or no value can be read verbatim.

Whatever the word, the law, a₀ and κ are untouched, and κ = ½ stays FITTED.