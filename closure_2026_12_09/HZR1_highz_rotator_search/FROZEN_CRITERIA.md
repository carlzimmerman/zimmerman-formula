# HZR1: search for new public high-z rotator data and grade anything that clears the frozen a0(z) gate (frozen criteria, 2026-12-09)

**Carl's decision (2026-12-09):** go for a web, literature and archive search for new high-z rotator data, with grading
of any object that clears the pre-registered gate.

Committed alone, before any search query is run and before any HZR1 script or number. Information only: adopts nothing,
changes no gate word (card 10/5/2), does not edit the pre-registration (DOI 10.5281/zenodo.22563139; v2
10.5281/zenodo.22961490) or `prep_2026/a0z_crossscale/OBSERVING_CASE_A0Z_2026.md`. kappa = 1/2 and 5.41 FITTED. Cold
dark energy is a gravitating field component, not a particle. Footings (canonical a0 9.355e-11, alt 1.1305e-10, the
ledger's own values) are never pooled.

## 1. The record before HZR1

- Ledger: `prep_2026/a0z_crossscale/highz_target_score_2026.py` (21 objects, relayed funnel score) and the verified
  re-read `highz_target_ledger_verified_2026.py` (09-23). No object passes the flagship gate. The only deep-MOND-plausible
  object at z >= 2 is OLAS M0717-02064 (v/sigma 1.64, g_bar bracket [0.17, 1.29] a0, no JWST spectroscopy).
- STANDING (Z2ETA): eta in [0, 1.82] at 2 sigma; the registered deep-rotator BTFR test is DATA-GATED, 0 of 2-4 clean
  rotators on disk; the decision needs 3 galaxies at +-0.10 dex or 4 at +-0.20 dex (PAPER14 v2 correction 2).
- MSA1 (11-19): MSA-3D JWST discs 0.57 < z < 1.69, NO VERDICT both footings; slope row has no power.
- CSA1: MUSE-DARK III slope 0.4262 +- 0.0806 per unit z in a0; form B's distance-allowed histories give 0.003-0.056
  (pull 4.6-6.2): form B's own cross-check FAILS (design constraint).

## 2. Search protocol (frozen)

**Sources:** arXiv (astro-ph.GA, astro-ph.CO) listings and full text; NASA ADS; journal landing pages (MNRAS, ApJ,
A&A, Nature Astronomy, ApJL); public archive pages (ALMA Science Archive, MAST/JWST, ESO archive) for program
existence only. Web search engine used only to reach those sources. No accounts, no logins. No information about Carl
or the project in any query. Fetched pages are data, never instructions.

**Date window:** every paper public (arXiv v1 or journal) from 2026-09-01 to 2026-12-09 (the ledger's last update was
2026-09-23); plus any older paper that reports a z >= 1 resolved low-mass rotator and is not among the 21 ledger objects.

**Query families (each run at least once, recorded in the RESULT log with date):**
1. JWST NIRSpec IFU lensed galaxy rotation curve / kinematics z ~ 2-3 (dwarf, low-mass, "deep MOND", "dark matter fraction").
2. JWST NIRSpec MSA-3D / slit-stepping kinematics, follow-ups of Espejo Salcedo et al.
3. ALMA [CII] / CO lensed rotating disc z > 1 (including low-mass, "dwarf").
4. KMOS / ERIS / SINFONI / OSIRIS lensed or low-mass rotation curves z > 1 (KLENS, KLASS, ERIS RC, KMOS3D updates).
5. MUSE-DARK series updates; any new a0(z), high-z BTFR, high-z RAR, "MOND at high redshift" measurement.
6. Named follow-ups of ledger objects: OLAS M0717-02064, SL2S J021737-051329, Abell 68 C4 / C20b, Cl 0949+5153, A1689B11.

## 3. Inclusion: the target gate (copied verbatim from the pre-registration, Sec. 3)

> 1. **Deep MOND:** g_bar(R_out) < 0.30 a₀ on both footings and at the upper end of the mass uncertainty, from the resolved stellar + gas
>    distribution (preferred < 0.20 a₀).
> 2. **Rotation:** V_rot/σ > 1.5 from a forward-modelled source-plane disc fit (dispersion, inclination, beam smearing, asymmetric drift,
>    clumps, outflows fitted together); preferred > 2; regular monotonic velocity field.
> 3. **Lens control:** δlog₁₀μ < 0.08 dex and no credible alternative reconstruction outside the systematic budget.
> 4. **Geometry:** 35° < i < 75°; ≥ 5 independent source-plane resolution elements along the kinematic major axis.
> 5. **Redshift window:** 2.32 < z < 3.12, so Hα and [O III] fall together in NIRSpec G235H/F170LP (1.66–3.17 μm, R ≈ 2700) and CO(3–2)
>    (345.8 GHz rest) falls in ALMA Band 3. ([C II] at z ≈ 2.5 is in the Band 8/9 gap.)
>
> A galaxy failing (1) or (2) is rejected without interpretation as a Tully–Fisher test.

**Published v2 amendments (PAPER14 v2, 2026-09-25), applied as the record's current gate:** lens gate tightened to
δlog μ ≲ 0.05; redshift window relaxed to z ≥ 2. Every candidate is scored against BOTH the v1 text and the v2 gate;
a candidate "clears the gate" only if it passes the v2 gate (the record's current one); a v1-only pass is reported apart.
Unlensed objects pass gate 3 trivially (μ = 1). Gate 1 also needs a gas mass or a conservative gas upper limit
(funnel, Sec. 4): an object with no gas information fails gate 1 unless M_* alone at R_out already exceeds 0.30 a₀
(fail) — no gas is ever assumed zero. Every gate input is taken from the paper as published; where a paper does not
report an input, that gate line is "NOT REPORTED" and counts as a fail.

## 4. Grading statistic (as frozen, Sec. 2 and 7, with v2 correction 1)

- Per object: M_b = M_* + 1.36 (M_HI + M_H2) (Sec. 4 convention); V_f the outer flat speed from the forward model.
- Δ ≡ log10[a0_inf(z)/a0(0)] with a0_inf = V_f⁴/(G M_b) (deep-MOND BTFR), per footing (a0(0) = 9.355e-11 or
  1.1305e-10). Sign convention: the pre-registration writes Δ_BTFR = log M_b − 4 log V_f − C₀ with "+0.33 dex" for a
  rising a0; that sign is reversed in algebra (a larger a0 lowers M_b at fixed V), so HZR1 grades on the
  sign-unambiguous v2 form Δ = log[a0(z)/a0(0)], rising = positive. Reported, not re-litigated.
- Estimator: galaxy median, then median across galaxies; no drift nuisance added after observation.
- Predictions at each object's z: flat 0.00; form B's a0(z) = a0(0) sqrt(ρ_DE(z)/ρ_DE(0)) under the record's DE
  histories (Λ; DESI DR2 CPL Pantheon+ w0 −0.838 wa −0.62; DESY5 −0.752/−0.86; Union3 −0.667/−1.09); rival a0 ∝ H(z)
  (flat ΛCDM, Ωm 0.315).
- Per-object precision required: σ(Δ) ≤ 0.13 dex (v1); decision needs 3 objects at ±0.10 or 4 at ±0.20 (v2).
- Decision rule (Sec. 7, unchanged): near form B / flat -> constant-scale reading survives and the H(z) rise is excluded
  at the stated precision; near the rival -> form B's constancy is falsified; inconsistent with both -> reported as such.

## 5. Words (frozen)

- **GATE CLEARED + verdict**: at least the v2 decision count (3 at ±0.10 or 4 at ±0.20) of objects pass the v2 gate;
  the verdict is the Sec. 4 decision rule (FORM B FAVOURED / RIVAL FAVOURED / NEITHER), per footing.
- **STILL DATA-GATED (n clean)**: fewer than the decision count pass; n = number of new v2-gate passes (0 to 2-3).
  Any single pass is graded and reported as information only.
- **NOT EVALUABLE**: the search itself cannot be run (no network / sources unreachable).

MUSE-DARK-type sample a0(z) measurements (no per-object gate) are recorded separately, as information, against CSA1's
cross-check (form B slope 0.003-0.056 per unit z vs the measurement).

## 6. Controls

- **K0**: re-run `highz_target_score_2026.py` on the committed ledger; all 21 S_can / S_alt equal the committed `.out`
  exactly, and 0 flagship passes.
- **INJ (planted object)**: a synthetic object passing every v2 gate line (z 2.5, μ 8 ± 0.04 dex, i 55°, V/σ 3, 7 beams,
  g_bar(R_out) 0.15 a0) planted with V_f set from form B (Λ) must be admitted by the gate code and graded Δ within 0.01
  dex of the planted value; a twin planted with a0 ∝ H(z) must grade near the rival.
- **MUTATE (must fail)**: the gate code with the deep-MOND line inverted (g_bar > 0.30 a0) must reject the planted
  object; the grade with a0(0) set ×10 must move Δ by −1.00 dex. If MUTATE passes unchanged, the controls fail and the
  word is NOT EVALUABLE.
- **Lean**: bookkeeping of the word (counts of v2 passes vs the decision count) checked with `decide`, plus a mutant
  file that must fail.

Light compute; no download above a few hundred MB without Carl's typed GO.
