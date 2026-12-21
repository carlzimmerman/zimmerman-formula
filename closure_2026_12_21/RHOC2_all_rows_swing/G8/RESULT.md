# RHOC2 lane G8 — health H1 (no ghost), H2 (no gradient instability), H3 (causality)

**G8 — canonical: PASS-AVAILABLE; alt (critical density): PASS-AVAILABLE.**

The reading is criterion B (one global time, no closed signal loops), which is the record's adopted reading. Beside it,
on both footings: under criterion A (the light cone), G8 is a **NO-GO** for the frozen form B / v3s action. The only
other action the record names, CONE1's subluminal window, is closed by Cherenkov radiation unless new physics cuts the
coupling below about 1 TeV. **The PASS is admissible but not clean.** It is a decision row: a choice of criterion plus
two scope decisions and a set of limits, not a measurement. Its price is the same on both footings. Alt sits nearer
the line on every footing-dependent margin, and no margin crosses on either footing.

Card word (unchanged, RHOC1 `RESULT.md:48`): **PASS (decision row) / PASS (same decision)**. Criteria:
`../FROZEN_CRITERIA.md`. Check: `g8_check.py` reports 0 FAIL and exits 0 (`g8_check.out`, 100 checks). With
`G8_MUTATE=1` it exits 1, and each of the four planted errors flips a word (`g8_check_MUTATE.out`).

## Q1. Is the criterion-B PASS admissible?

**The row's own frozen text names neither criterion.** ARA3's G8 is
`closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md:46` "| G8 | health H1, H2, H3 | as ARA2 rows H1-H3 |".
ARA2's H3 is `closure_2026_12_03/ARA2_bare_law_relativistic_action/FROZEN_CRITERIA.md:61` "| H3 | Causality
(instantaneous modes) | PASSES or FAILS only if computed;".
- ARA2 graded its own action by the light cone: `constraint_table.json:90` "strict light-cone causality fails".
- ARA3's table followed ARA2 on 12-02 (`formB_full_gates/TABLE.md:47` "| both | **FAILS** | H3 reads FAILS, H2 NOT
  DECIDED, H1 PASSES |"). It called B a departure: `TABLE.md:50` "That reading departs from ARA2's own grading; it
  would be a dated line in `DEPARTURES.md`".
- So criterion B was **not** written in ARA2's or ARA3's criteria.

**Criterion B was already Carl's dated rule before any number it grades (finding).**
- `qwen_claude_field_theory/closure_2026/CRISPY_FRIED_CHICKEN_RECIPE.md`:
  - line 15: "User decision — 2026-09-26 (the author): the kernel is ν_mono, causality is criterion B, Z corrected."
  - line 44: "**Requirement 7 — causality is criterion B.** The theory must admit a global time function,"
  - line 50: "The metric-cone criterion (A) is dropped because no scalar MOND realisation can meet it"
- It was committed in 9092fc0fd0 (2026-09-26 15:21). The text is present at that commit itself (checked).
- Its stated reason is L318 (347114c3a3, 09-22): `L318_causality_criterion_decides_rung3.py:29` "K4 THE CONSEQUENCE
  TABLE: under (A) every scalar realisation fails (superluminal or instantaneous)".
- The rule entered the covariant push through C8's frozen criteria (f2399aaf5e, 10-22):
  `covariant_push_2026_10_22/C8_instantaneous/FROZEN_CRITERIA.md:15` "criterion B = global time allowed, USER
  DECISIONS 09-26".
- It precedes every causality number of the v3s family. The first is C5 (f3e7d4d661, 10-22): `C5_health/README.md:19-20`
  "Its constraints propagate instantaneously. It passes criterion B" / "(global time) and fails criterion A (v ≤ c)."
  Next comes AC18, which froze both criteria (5ba6bdfd7c) before its numbers (505affaed6, 11-06).
- Carl's adoption of v3s on 11-04 carried the light-cone failure and did not grade it:
  `finish_2026_11_04/FN1_action_call/OWNER_DECISION_2026-11-04_ADOPT_V3S_SCOPED.md:24` "(C5's cone-causality criterion
  fails; carried, not graded)".
- Neither the 12-03 memo nor the 12-04 decision cites the 09-26 rule. The memo calls B "C5's second criterion, written
  before form B existed" (`closure_2026_12_03/FBR1_form_b_rows_at_p9/G8C_DECISION_MEMO.md:25`) and says "Criterion B
  is weaker. Choosing it after the row was graded is a post hoc choice" (`:47`).
- The 12-04 decision says the choice "was made **after the" / "row had been graded** under criterion A"
  (`closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md:39-40`). That is true of the row: 27126ce5b1
  (12-02 18:12) comes before 42a4ac212d (12-04 21:38).

**Verdict on admissibility (frozen §1 QA).**
- Admissible under (i): a dated decision of Carl's, 9092fc0fd0, committed before the data it grades (C5, AC18).
- Admissible under (ii): the record's adopted reading since 12-04. See `closure_2026_12_08/FRZ1_record_freeze/FREEZE.md:70`
  "G8c PASSES by criterion B, **light-cone criterion A FAILS printed beside**". Carl's PRX1 adoption kept it
  (`closure_2026_12_08/CARLS_DECISION_2026-12-09b_PRX1_ADOPTED.md:14`).
- What is post hoc is only the application of B to ARA3's G8 after the criterion-A grade had been printed. The
  criterion itself was not chosen after its number.
- One caveat for the lead. ARA2's H3 text (12-02, c5c38532f1) was written after both v3s grades existed (505affaed6
  came first). So neither reading of H3 is "before the data" by the row's own text. Only the 09-26 rule is.

**Each sub-row checked as hard as a fail.**

| sub-row | rests on | reproduced here | footing |
|---|---|---|---|
| G8a, H1 | Structural: the quadratic action, WKB scope (`TABLE.md:48`, G8a PASSES on both footings, pinned as P06; C5 README:7; V3X W4c(a) PASS on both footings). It needs 𝒦″ > 0 and Q̄ ≥ 1 (C5 README:17). | no number to re-run; carried | no a₀ in the kinetic signs |
| G8b, H2 | H2N2's analytic bound V ≥ G, then H2N3's review "STEP 2 MET STANDS WITH LIMITS" on each footing (`REVIEW.md:11-12`), then H2N4/H2N5 Lean (finite-dimensional / discretised; the continuum step holds under the named hypotheses H-W, H-R, H-T). Also Carl's D2 (`OWNER_DECISION…:41` "**D2, the Jeans branch at P9.** Not graded in G8") and D3 (`:45` "**PASSES, with limits.** The limits are the review's L1 to L5"). | H2N3's check, re-run: the json is identical to the record (runtime excluded); R1-R5 and both twins bite. The Jeans-edge table is identical. | numbers below |
| G8c, H3 | AC18's S1 identities: the σ equation is charge continuity; no time derivative of P; the P equation sits on each leaf; the Euler identity holds. Also SV2's Lean τ-ordering and its 3380-loop boosted sweep, 0 closed (cited). | AC18 re-run from a copy in `rerun_ac18/`: `ac18.out` and `ac18_MUTATE.out` are identical to the record (runtime excluded). Criterion B: PASS, S1 4/4 True. | the S1 identities have no a₀ |

**G8b's limits on the alt footing.** Every a₀-dependent number holds on alt. Alt is nearer the line throughout, and
nothing crosses.

| limit (H2N3) | canonical | alt | line | source |
|---|---|---|---|---|
| L1 floor c_edge, B4 / B5 | 2.7269e-12 / 6.8173e-7 | 5.6908e-13 / 1.4227e-7 (4.8× lower on B4) | > 0 | `REVIEW.md:19`; re-run |
| the action's domain, max \|Y\| on B4 / B5 | 3.16e-6 / 0.9016 | 2.41e-6 / 0.8853 | < 1 | re-run (R1) |
| H2N1's frozen P9 line, full root at \|ξ\| = 10 μ_K at the graded edge 1e4 L* | +0.1158 | **+0.0193** (6× nearer) | > 0 | `H2N1…/FROZEN_CRITERIA.md:51` "and for every \|xi\| >= 10 mu_K at P9"; `REVIEW.md:65` |
| radius where that root turns negative (outside the graded domain [1e-2, 1e4] L*) | 1.38e4 L* | 1.15e4 L* (tabulated: +0.0037 at 1.1e4, −0.0031 at 1.2e4) | — | `REVIEW.md:67`; re-run |
| bounded-lobe flag (SFR1 A5, printed beside, not graded) | ≤ 7.7 e-folds | slow dwarf at 0.1 a₀: **12.0** against A5's 10 | information | `SFR1…/RESULT_A5.md:3` |

The negative root past the graded edge is the Jeans branch. It is bounded below by −K, so it is not a gradient
instability (H2N3 S4/S5). D2 keeps the Jeans branch out of G8.

## Q2. Under criterion A: no admissible pass on either footing; NO-GO for the frozen action

**Criterion A's text.** `action_search_2026_11_05/AC18_constraint_causality/FROZEN_CRITERIA.md:20` "Criterion A
(light-cone causality): no conserved baryonic source changes a gauge-invariant local". The text has no size line.

**The deciding numbers (AC18, reproduced).** 18 of 18 outside-cone rows are nonzero on each footing. For 1000 kg
moving at 1 m/s, with t = 1 s and r = 1e9 m:
- canonical: x = 1.15, |δv| = 3.637e-67 to 9.709e-67 m/s;
- alt: x = 2.6, |δv| = 9.235e-67 to 7.756e-66 m/s, 2.5-8× larger.

The planted hyperbolic-leaf twin reads PASS-AT-THIS-ORDER on both footings, so the test can tell the two cases apart.
SV2 adds that the signal is PHYSICAL and finds NO REPAIR IN CLASS: `closure_2026_11_06/SV2_causality/README.md:16`
"Neither alpha a^2 nor beta K_ij K^ij nor lambda K^2, at any healthy value, removes the instantaneous mode" (Lean, cited).

**Premises of the NO-GO**, each marked by whether it is a decision:
1. **The action is frozen v3s**, the C4-literal form with BS's K(Q) dust, the Π⁶ blend and P9. C5's health condition
   reads `C5_health/README.md:18` "β = 0 and η = 0 **exactly**." **This premise is a decision**: Carl's adoptions of
   11-04, 11-09 and 12-03d, restated at `OWNER_DECISION_2026-12-04_G8_PACKAGE.md:34`. It is the one premise that could
   be revisited.
2. **The P and lapse equations carry no time derivative** (AC18 S1 b, exact sympy). They are constraints on each leaf.
   This is structural, given premise 1.
3. **The background has nonzero cold charge Π and MOND anisotropy x ≠ 0.** AC18's KA1 and KA2 show both are needed.
   This holds in every galaxy, and in the Solar System through the Galactic field. It is physical, not a decision.
4. **Criterion A has no size threshold.** A reading such as "no observable outside-cone signal" is not on record. It
   would need a rule change to ARA2 `FROZEN_CRITERIA.md:61` (H3). It is not proposed here.

**QB under A: no datum can move it.** The row grades a structural property; under premise 4 there is nothing to measure
against.

**What the record names as a way out.** It is a different action, not a reading.
- **CONE1's A33-covariant window** (`closure_2026_12_19/CONE1_subluminal_khronon_window/CONE1_RESULT.md:10` "CONE1 asked
  whether the A33-covariant form (β > 0, η > 0, γ_F = γ_L, μ_K = 0) is healthy,"). It has "**no instantaneous (ω = 0)
  direction**" (`:21`), and every cone is inside the light cone on both footings (`:27`).
- Its price, in three parts:
  - **(a) Carl's decision to replace frozen v3s.** This adds the β and η terms, against premise 1 and C5:18.
  - **(b) The cold component's dust.** CONE1 runs at μ_K = 0. With BS's K(Q) dust, C5 found
    `C5_health/README.md:29` "**(ii) β > 0 with BS's K(Q) dust is UNHEALTHY in an IR band.**" on FRW. CONE1 says
    "(C5's IR band was on FRW with the dust; not re-tested here)" (`:48`). This is unresolved at P9.
    *This lane's arithmetic, information only, not a check:* C5 gives a rough upper edge, β ≲ 1e-9 at μ_K c/H = 4.4e4.
    C5 itself calls it an estimate (README:32-33). Scaled to P9's μ_K = 1e9/Mpc (μ_K c/H₀ = 4.45e12), the edge becomes
    β ≲ 1.2e-25. That is below CONE1's lower edge of 7.4e-19 (canonical) / 1.09e-18 (alt) (`:26`).
  - **(c) Cherenkov radiation.** `closure_2026_12_19/CHER1_gravitational_cherenkov_window/CHER1_RESULT.md:6-7`
    "subluminal choice in CONE1's window is excluded by about ten orders of magnitude." It survives only if the "modes'
    coupling to matter is cut off below ~0.3–1 TeV (100 Mpc paths)". That would be new physics, and none is on record.
- **The superluminal branch** (SPC1/SPC2, fronts ≈ 1.005 c) survives Cherenkov, but it fails A by construction. It is a
  criterion-B theory (`kappa_half_flagship_2026.tex:1193` "and the khronon foliation keeps every cone inside one global
  time.").
- **Lorentz-invariant scalars** (CNG1/CNG2) are superluminal somewhere, so they also fail A. L318 is why Carl dropped A.
- **QC under A, per footing: PROVEN NO-GO for the frozen action.** Premise 1 is a decision. The escape route needs
  NEW DATA in the broad sense: a UV cutoff from new physics. It also needs CARL'S DECISION on the action and a
  re-test on FRW with the dust. No proof in the record covers every action.

## Q3. Is G8's PASS clean, and what does it cost on each footing?

**Not clean.** The QW12 Lean tally says the same: one of the ten passes "(G8) is" the decision word
(`QW12_LEAN_CERT_V4/DEPARTURES.md:67`). The price is identical on both footings:
1. **Criterion B.** It is Carl's 09-26 rule, applied to G8 on 12-04 after the criterion-A grade.
2. **D2.** The P9 Jeans branch, which grows on wavelengths above about 1,300 AU with an e-fold of about 55 Myr (memo
   :59-61), is not graded in G8. It is charged to G0: rule 6 keeps the cold component out of the Solar System.
3. **D3 and its limits L1-L5.** Two of them are readings:
   - L2: the weighted norm was chosen after the numbers, though the word does not need it.
   - L4: Minkowski is degenerate (V = 0) and is read as "never negative" (`REVIEW.md:35`).
   - L5 is linear only. The nonlinear lanes BL2D1 and BL2D2 read NOT DECIDED; their harness is footing-free.
4. **The bounded-lobe flag**, printed beside PASSES (12-09b item 4).

**Scope of the criterion-B pass itself.**
- AC18 graded the weak-field system at μ_K = 0 (`FROZEN_CRITERIA.md:23`). At P9 it rests on C5's structure: constraints
  on leaves, dust evolving forward. No separate run exists.
- It is open whether one global time survives once the single-stream clock folds:
  - `covariant_push_2026_10_22/V3_FULL_PICTURE.md:295` "What that means for the foliation (multi-stream flow, a
    global-time breakdown, or new UV physics) is not" decided.
  - `closure_2026_11_10/PAR1_parent_action_spec/RESULT.md:62` "Caustics are generic, and every completion needs a new
    scale".

**Alt specifically.** The margins are all nearer, and none crosses:
- floors 4.8× lower on B4;
- the P9 cut root +0.0193 against +0.1158;
- the lobe flag 12.0 against 7.7 e-folds;
- the criterion-A signal 2.5-8× larger.

RHOC1's "FOOTING-FREE" is right for the word, not for these margins.

## What would flip this row (footing, price)

- **To FAILS, both footings:**
  - Carl returns to criterion A by a dated decision. This changes `OWNER_DECISION_2026-12-04_G8_PACKAGE.md:37` and the
    recipe's lines 44-50. It is immediate, and no datum can rescue it.
  - A result shows that the khronon foliation has no global time once the clock folds (V3_FULL_PICTURE:295). That
    breaks criterion B.
- **To FAILS in G8b, both footings:**
  - A nonlinear test of the blend finds growth (L5).
  - Carl grades the Jeans branch in G8. Memo :66-67: "G8b at P9 reads FAILS for the action alone, unless rule 6 is
    counted as part of the theory."
  - ARA2's Minkowski clause is read literally, as "positive gradient energy" (ARA2 `FROZEN_CRITERIA.md:60`; L4).
- **Alt first:** H2N1's frozen P9 cut line applied on a graded domain extended past 1.15e4 L* (alt) or 1.38e4 L*
  (canonical). That would be a rule change on the domain, not a finding: the negative root there is the Jeans branch.
- **To a clean PASS under A:** only the CONE1 route above. It needs Carl's decision on the action, a re-test on FRW
  with the dust at P9, and a sub-TeV coupling cutoff from new physics.

## §2 checks (frozen §2, both footings)

1. **Reproduced.** AC18 was re-run from a copy (`rerun_ac18/ac18.py`, 18 s, nice 10). Both outputs are identical to
   the record. H2N3's `h2n3_check.py` and `h2n3_p9_jeans_edge.py` were run in place with `-B`, so no bytecode was
   written into that lane. Their outputs went to `rerun_h2n3/` and are identical to the record (runtime excluded). One
   edit was made: the repository's absolute prefix was stripped from the NumPy warning lines in
   `h2n3_check_rerun.out`.
2. **Frozen lines quoted verbatim.** 55 pins, read from `git show HEAD:<path>` at their line numbers. All hold
   (section 1 of `g8_check.out`).
3. **Admissibility by commit order.** There are 15 "before" checks and 2 "not before" checks, all by
   `git merge-base --is-ancestor`. All hold (section 2 of `g8_check.out`).
4. **Planted mutations.** Each was applied alone (`g8_check_MUTATE.out`):
   - M1, criterion A in place of B: G8 goes PASSES to FAILS on both footings.
   - M2, the alt B4 floor moved to −5.69e-14: alt G8 goes to FAILS.
   - M3, the alt P9 root moved to −1.93e-3: alt G8 goes to FAILS.
   - M4, AC18's no-time-derivative identity set False: G8 goes to FAILS on both footings.

## Not verified here

- The Lean files are cited, not rebuilt. These are SV2_causality / SV2_repair, H2N4 and H2N5. Rule 4 allows skipping
  Lean.
- G8a was not re-derived.
- Criterion B was not run at μ_K > 0.
- CONE1 was not tested on FRW with the dust.
- The P9 scaling of C5's rough β window is this lane's arithmetic on an estimate.
- The QW5_HEALTH_SCREEN (ε, α) map was not read beyond its NO-GO for the record's point.

## Files

- `RESULT.md`
- `g8_check.py`, `g8_check.out`, `g8_check_MUTATE.out`
- `rerun_ac18/`: a copy of AC18's `ac18.py`, with `ac18.out`, `ac18.json`, `ac18_MUTATE.out`, `ac18_MUTATE.json`
- `rerun_h2n3/`: `h2n3_check_rerun.out`, `h2n3_check_rerun.json`, `h2n3_p9_jeans_edge.out`

Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
