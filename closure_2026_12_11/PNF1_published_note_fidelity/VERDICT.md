# PNF1 — VERDICT: do the three published notes say what the Lean says?

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Criteria: `FROZEN_CRITERIA.md` (commit 5b0aca9633, committed alone). Parts: `PNF1_SPN1.md`, `PNF1_FCN1.md`,
`PNF1_BHN1.md` (first reading, every Lean-backed sentence) and `PNF1_SPN1_PASS2.md`, `PNF1_FCN1_PASS2.md`,
`PNF1_BHN1_PASS2.md` (second, independent reading of every entry the first graded FAITHFUL; see Departures).

## Word

**MISMATCHES FOUND: 46** entries beyond the controls, in 268 entries read (SPN1 100, FCN1 98, BHN1 70).
NOT DECIDED: 3 (1.1 %). The controls came out as known.

The 46 entries are repeats of 19 distinct gaps (SPN1 11, FCN1 6, BHN1 2). Two matter most:

1. **BHN1.** One defect, the variation class (analytic level where the note says smooth, so only the zero
   variation), sits under 20 sentences of the note (the two control sentences and 18 more), not only the headline.
   The note's pointwise results are untouched.
2. **SPN1.** Three rows (S9 by its Bianchi route, S13a, S13c) rest on classes that ask a positive scale factor
   and the equations at every real time; no universe with matter and non-negative rho_L is in them, and the note
   does not say so.

No headline claim of SPN1's abstract about the law, the field equation, uniqueness or the first Poisson solve is
affected. FCN1's title and abstract hold as printed.

| note | entries | FAITHFUL | STRONGER IN PROSE (controls) | WEAKER | NOT A LEAN CLAIM | NOT DECIDED |
|---|---|---|---|---|---|---|
| SPN1 | 100 | 63 | 15 (2) | 0 | 20 | 2 |
| FCN1 | 98 | 70 | 13 (0) | 0 | 14 | 1 |
| BHN1 | 70 | 36 | 22 (2) | 1 | 11 | 0 |

(Lead's grades. They differ from the readers' in one place, FCN1 entries 6 and 44; see FCN1 below.)

## SPN1, the spine note (DOI 10.5281/zenodo.25063948)

Headline: the abstract's mathematical claims are true as printed (the law in spherical symmetry; the
Euler-Lagrange equation on bounded open regions with nulls; at most one solution on boxes; the first Poisson solve
on all of space). Two sentences of the abstract are not: "26 steps are PROVED" counts S9, S13a and S13c without
their restriction, and "every open gap is named" does not hold for the gaps below.

Distinct gaps (entries in brackets):

- **All-time classes** [S9 row and lines 183-185; S13a; S13c]. `ELV1.FRW.lambda_const_of_einstein` and
  `DRV1.Background` ask a(t) > 0 and their equations at every real t. With dust and rho_L >= 0 the scale factor
  reaches zero in finite past time, so no such universe is a member (`NVA1.A2.empty_bg_matter_lambda` for
  `Background`; for the Bianchi route the same argument, not a Lean lemma). The note names de Sitter as the
  instance and is silent on the restriction. S13a also holds through `Cosmo.conserved_comoving` alone, which needs
  only a positive scale factor at all times; S13c is the firm case. FCN1 states the restriction and uses an
  interval.
- **S15 printed PROVED** [row S15]: it is the postulated rule 5 plus arithmetic (`Cosmo.counted_once` is a ring
  identity); the spine's own word is "PROVED from the rule".
- **S13b** [row]: algebra on expressions taken from a computer-algebra lane, not derived from the clock action
  (the spine's word: "PROVED (algebra of QX17B)").
- **S13d** [row, second reading]: the cold behaviour (w = 0, sound speed 0, velocity parameter 0) is put in by
  definition (`csClock := 0`, `vClock := 0`); the row reads as if it were derived.
- **S14a "QUMOND well posed"** [row]: the Lean is the scalar inequality (y nu)' > 1.
- **Null no-go** [lines 203-205]: `Solve2.null_no_go` covers the isotropic linear null g_N = -c x, not a general
  null.
- **Uniqueness of stationary points** [lines 188-190, found by the lead's sample]: `ELV2.stationary_unique` also
  asks both fields C^2 with non-zero gradient on the whole closed box.
- **Slab and cylinder** [lines 238-241, second reading]: `slab_exact` and `cylinder_exact` start from the
  QUMOND-form relation; that the action's equation agrees with the rule there is not a Lean statement.
- **Wording** [lines 55-62; line 73 and row S8e; lines 84-85]: the display under "everything downstream of it is
  a theorem" includes the tie a0 = kappa c sqrt(G rho), which is postulated; "nothing fixes kappa" is a reading,
  not a theorem; some premises enter as definitions, not as structure fields or hypotheses.
- NOT DECIDED: rows S12c and S14b (parameter ranges of the Lean statements against the action's own values).

## FCN1, the full-chain note (DOI 10.5281/zenodo.25078451)

Headline: title and abstract true as printed, through `FPC1Full.full_chain` and `full_chain_nonvacuous` (a model
with matter on each footing; NVA1: WITNESSED). The control (the interval background) is FAITHFUL.

Distinct gaps:

- **Jeans carrier** [5 entries, second reading; lead read `FPC1_A6.lean` `LagG` and the header of
  `FPC1_CLOSED.lean`]: the Jeans block's Lean works on A4/A6's weak-field carrier Lagrangian (an auxiliary field
  chi, a quadratic law part), not on the 1+1 Lagrangian the note displays; their identification is a further cited
  step that the note's "three cited reductions" does not name.
- **Jeans subtraction** [2 entries]: every Jeans conjunct assumes rho_b = -N0 (`jeans_derived`, `hsub`); not in
  the note.
- **Screen kernel** [2 entries]: `kernel_lorentzian` is algebra on a given kernel; that the kernel is the action's
  linear response is computer algebra (SKY1), which the note does not list as cited.
- **Independence models** [2 entries]: "a model of every other premise" and "satisfy all the principles" are
  proved for `Core` with a point-mass sphere and a matter-free all-time background (`T7a_kappa_free`,
  `T7b_X_Lstar_free`), not for the note's full premise list.
- **Omega_Lambda** [1 entry, low]: the Lean has rho_L(0)/rho_crit(H0); nothing ties it to the measured value.
- **Hole's chart** [1 entry]: A5's equations are evaluated between the horizons (0 < f < 1), which the sentence
  does not say.
- NOT DECIDED: the abstract's short mention of the Jeans relation (same question as the entries above).
- **Lead's reading differs from the first reader's on entries 6 and 44** ("PROVED, conditional on Einstein's
  equation with the clock's stiff remainder dropped"). The note calls that equation assumed and prints its
  content, so the sentence says what the Lean says: FAITHFUL at the pin. What FEQ1 proved afterwards
  (`FEQ1.premise_link`: the premise is the action's metric equation plus baryon dust minus the stiff remainder,
  so it is not the action's own equation) is a sentence to add, not a mismatch.

## BHN1, the black-hole note (DOI 10.5281/zenodo.25096659)

Headline: the title is true on its pointwise reading (`BHS1.A6.stealth_solves_A_hilbert`). The abstract's sentence
that the action is stationary under every smooth compactly supported variation was not what the Lean at the pin
proved (`HIL1.varOK_trivial`, `NVA1.D.varOKH_trivial`: the class holds only the zero variation). It is true today
on the record at origin, and on a stronger footing than the note claimed: `HIL1.total_action_stationary` and
`FEQ1.hole_total_stationary` (smooth class, no cited premise; Hilbert's variation is `HIL1.hilbert_variation`),
and through the horizon on the wide chart, `BHW1.wide_total_stationary`.

- **Variation class** [18 entries beyond the 2 controls, one of them from the second reading]: every
  sentence on the divergence integral, the derivative-integral interchange, the matter first variation, the
  premise `HilbertIntegrated`, the comparison table's rows on the class and on the meaning of delta S, and the
  S18 words quoted from the spine.
- **Slot derivatives** [2 entries, minor]: "at any jet" where `mu_metric_var`, `var_G`, `var_T1` also ask
  det g < 0 and Q > 0.
- Clean: A5 (`sds_einstein`, `stealth_covariant`), A6's pointwise theorems, A7's `first_var_line` and
  `chart_identity`, the domain and limit sentences.

A corrected version would: drop "Modulo the Hilbert Variation" from the title; state the class as the smooth one
with an erratum on the published class; replace the cited premise by the proved variation; say "action
difference" and "symmetric metric variation"; add the wide-chart result and keep the limits that stand (r = 0, the
axis, the bifurcation sphere; P = 0 sector; no stability claim; fitted constants).

## Checks by the lead

- Every first-reading STRONGER IN PROSE entry of SPN1 and FCN1 read against the note's lines and the Lean
  statements (S9, S13a-c, S14a, S15, `null_no_go`, `T7a`, `T7b`, `jeans_derived`, `kernel_lorentzian`); BHN1's
  class defect read at `BHS1/Stationary.lean` and its two minor entries at `BHS1/Variations.lean`.
- Seeded sample of 20 FAITHFUL entries (seed 20261211) read against the Lean statements: 19 agree; 1 does not
  (SPN1 lines 188-190, `stationary_unique`). Because the sample found a miss, a second reader per note re-read
  every FAITHFUL entry with the instruction to open each declaration and list each hypothesis: 12 more entries
  re-graded (SPN1 4, FCN1 7, BHN1 1), 3 left NOT DECIDED.
- Second-reading entries read by the lead: the Jeans carrier (`LagG`; the scope note in `FPC1_CLOSED.lean`), the
  hole's chart sentence, `csClock`, `vClock`, `slab_exact`, `cylinder_exact`.
- Source hashes (SHA-256, first 16 hex): SPN1 2c05837571a0aaa7, FCN1 5c95b9af66536800, BHN1 4c6aacf87ee40640.
  The Lean files the notes rest on are unchanged between each note's pin and origin (readers' diffs).

## Departures

- D1. A second reading of all FAITHFUL entries was added after the lead's sample found one miss. It is not in
  the frozen method; it only adds entries.
- D2. The lead's grade for FCN1 entries 6 and 44 is FAITHFUL where the first reader wrote STRONGER IN PROSE (low
  confidence); both readings are printed above.
- D3. The count in the word is of entries; the 19 distinct gaps are the lead's grouping.

## Limits

- Sentences against Lean statements only. Numbers, data comparisons and gate words in the notes were not read.
- Two readers and the lead read each Lean-backed sentence once or twice; a third reading could still find an
  unstated hypothesis. The first reading missed 12 of the 50 entries now graded STRONGER IN PROSE (controls included).
- Nothing was edited: no note, kit or Lean file. Whether corrected versions are issued is Carl's decision.

## Correction (2026-12-11, after the version-2 readers)

- The line "Jeans subtraction" above says every Jeans conjunct assumes rho_b = -N0. That is inexact. In
  `FPC1Full.JeansHolds` only the first conjunct (`jeans_derived`) takes rho_b = -N0bg (`hsub`), and it is the only
  conjunct that states the background solves both equations. `rate_half_at_mu` has no rho_b (algebra on the
  dispersion relation). `jeans_locked` quantifies rho_b with no condition and does not state that its background is
  a solution. The gap stands (the published note does not state the subtraction); its wording is corrected here.
  Found by both readers of the version-2 full-chain note; checked by the lead in the declaration. The word, the
  counts and every grade are unchanged.
