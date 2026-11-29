# OWNER DECISION, 2026-11-28b (pre-data): a like-for-like Milky Way test is registered beside the sealed one

**Status: decided by the owner on 2026-11-28, in the words quoted below, before any Gaia DR4 byte exists** (ESA's
release page lists DR4 for 2 December 2026). Committed alone and never edited after commit; any change goes in a new
dated file. It supersedes one sentence of D4 in `OWNER_DECISION_2026-11-28_DR4_LAST_PREDATA_ITEMS.md` (section 2
below) and edits no file: not that decision, not the decisions of 2026-11-24b and 2026-11-25, not CFG553's sealed
files, not MWB1, not SB1 or its amendments. kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here
says the data favour the framework.

## 0. What was put to the owner

After the deposit of 2026-11-28 (10.5281/zenodo.24640777) the owner told the lead that its accounting leaned toward
LambdaCDM and asked it to think harder. The lead re-read the sealed Milky Way test and reported:
- The sealed rival is an NFW halo with M200 and c fitted to the Gaia DR3 curve it is scored on. Form B has nothing
  fitted to that curve.
- At the central baryons the fitted halo has M200 5.71e11, which lies 1.8 to 4.0 sigma below the Milky Way masses the
  seal note cites (1.01 to 1.17e12). Form B's mass inside 200 kpc, 1.37 / 1.51e12, lies 1.0 to 2.1 sigma above them.
- The lead had summarised the DR3 comparison as the fitted halo beating form B, and had recommended keeping the halo
  predicted in advance as unweighted information (D4, option (a)). That left the only prediction-against-prediction
  comparison outside the registered record.

The lead proposed: "Register a like-for-like test before 2 December: your law against the predicted halo on the same
DR4 curves, with frozen inputs and a preference named only at a chi-squared gap of 9 or more. It can go against you as
well as for you." The owner answered: **"Yes, register it"**.

The lane (LFL1) was then frozen and built, and its pre-data checks were reported to the owner before any deposit
(section 3). Asked "Deposit the like-for-like test, knowing it can tie or go against you but not for you?", the owner
answered: **"Yes, deposit it"**.

## 1. What is decided

- **LFL1 is registered.** On every Gaia DR4 Milky Way circular-velocity curve that qualifies for the sealed test, form
  B is also compared with the halo predicted in advance, by
  `closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md` (committed alone as a191b4f001) and its scorer
  `lfl1_score.py` (run committed as 8085f60556). Both footings, never pooled.
- **Its label is its own:** FORM B PREFERRED, PREDICTED HALO PREFERRED, LEVEL or BOTH EXCLUDED. It is printed beside
  the sealed label of the same row and never replaces it.
- **The sealed test is unchanged:** CFG553's predictions and rules, the fitted rival, MWB1, the sealed labels, the
  kill-only vertical rows, the qualifying-analysis rules and SB1's place among them.

## 2. What is superseded in D4

D4 of 2026-11-28 said: "Any scoring of the predicted halo against DR4 is new code written after the data and is
labelled post hoc wherever it is shown." That sentence no longer applies to LFL1's comparison: its rules and code are
fixed before the data, so its label is a registered one. Everything else in D4 stands: the sealed rival is unchanged,
the predicted halo carries no weight in any sealed label, and its inputs (`SBP1_lcdm_inputs.json`) are not changed
after the data. Any other scoring of the predicted halo is still post hoc.

## 3. What the owner was told before the deposit, in both directions

- **The test cannot come out for form B inside 27 kpc.** With the halo free to take the best of its four masses, a
  form B truth reaches a chi-squared gap of only 6.6 (canonical) and 2.6 (alt) as the errors go to zero, against the 9
  the rule needs. The test can read LEVEL or PREDICTED HALO PREFERRED (per-point errors of 0.88 to 7.55 % suffice,
  depending on mass and footing). On this ground form B's best outcome is a tie.
- **What a tie means.** With no halo parameter, form B canonical is matched by the predicted halo of 0.85e12 and form
  B alt by the one of 1.17e12: the low edge and the centre of the measured range of the Milky Way's mass. This is a
  property of the two models; no data enter it.
- **DR3 rehearsal, non-scoring.** With MWB1's errors on Ou+24's curve (37 points): form B 8.29 (canonical) and 7.91
  (alt); the predicted halo 7.89 at its best mass; the NFW with two parameters fitted to that curve 6.62. LEVEL.
- **From 30 to 60 kpc** the predicted halo's band (164.4 to 187.9 km/s at 60 kpc) contains nearly all of form B's. A
  sealed "FRAMEWORK-SUPPORTED vs the NFW fitted to DR3" out there would be a preference over the fitted halo only.

## 4. Wording, as the criteria fix it

"FORM B PREFERRED over the halo predicted in advance", never "confirmed" and never "LambdaCDM excluded".
"PREDICTED HALO PREFERRED" is printed with the same weight and is not softened. LEVEL is a win for neither.

## 5. Not decided here, and not done

- **No rule was retuned after the checks.** Fixing the halo at one mass would make a preference for form B reachable;
  choosing that mass after seeing the table of section 3 would be choosing the answer. It is not adopted.
- The outer enclosed-mass slope between 100 and 200 kpc, where the two models differ (falsifier matrix row 32), is
  unchanged and is not a release-day product.
- The case where the NSS-off rung is not built, and the README's badge: as left on 2026-11-28.

## 6. Sources

`closure_2026_11_28/LFL1_like_for_like_milky_way/` (FROZEN_CRITERIA.md, RESULT.md, lfl1_score.py, lfl1_checks.out,
lfl1_dr3_rehearsal.out); `campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/` (FROZEN_CRITERIA.md sections 1
and 4, cfg553_predictions.json); `closure_2026_11_24/MWB1_milky_way_dr4_scorer/`;
`closure_2026_11_25/SBP1_seal_paper/` (SBP1_lcdm_inputs.json, SBP1_dr3_compare.out);
`closure_2026_11_12/DPR1_distinctive_predictions/dpr1_candidates.out`;
`prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-28_DR4_LAST_PREDATA_ITEMS.md` (section 4).
