# OWNER DECISION, 2026-12-01 (pre-data): if the NSS-off rung is not built on Gaia DR4, the wide-binary word is UNDECIDED

**Status: filed.** Committed alone on 2026-12-01, before any Gaia DR4 byte exists (the archive opens 2026-12-02 06:00
EST). The owner answered in chat on 2026-12-01, "Yes, do both", to the lead's recommendation to settle this case by
the rule of 2026-11-24 (no error budget without the rung; the wide-binary verdict waits). This closes the item left
open in section 7 of `OWNER_DECISION_2026-11-28_DR4_LAST_PREDATA_ITEMS.md` and section 5 of
`OWNER_DECISION_2026-11-28b_DR4_LIKE_FOR_LIKE.md`. It edits no frozen file: not PREREGISTRATION_DR4.md or its 22
amendments, not the D2 note or A1-A3, not the decisions of 2026-11-05, 11-05b, 11-05c, 11-15, 11-15b, 11-24, 11-24b,
11-25, 11-28 or 11-28b, and no scorer, wrapper or runbook. kappa = 1/2 FITTED; footings never pooled; not theory
closed. Nothing here says the data favour the framework.

## 1. The conflict

- `dr4_release_day.sh`, step G11: if DP1's state is not REPRODUCED, the wrapper logs "NOT IMPLEMENTED (D7 N4.1):
  sigma_sys(b) is computed without it, and the report says so", writes `nss_off_status.txt`, and continues; O12 then
  computes sigma_sys from the other two entries.
- `OWNER_DECISION_2026-11-24_DR4_SEED_MEAN_FALLBACK.md`, section 2: sigma_sys(b) is not computed "with the single-seed
  entry, nor with any other substitute, nor with the rung left out", and the D2 rows' word is UNDECIDED.

DP1 reads REPRODUCED on DR3, so the path is not expected. It was left to the owner.

## 2. What is decided

- **The rule of 2026-11-24 governs.** If the NSS-off rung is not built on DR4 (DP1 not REPRODUCED, G11 failing, or
  G11 not run), sigma_sys(b) is not available. The word of the D2 rows for v3s, and so for form B on wide binaries
  (decision 2026-11-15), is **UNDECIDED on each footing**. The frozen pipeline's gamma-hat and sigma_fit on each
  footing are still reported, with no verdict word (Amendment 7(e)).
- **The wrapper is not changed.** Any sigma_sys the wrapper computes without the rung on that path is printed as
  information only, labelled "computed without the NSS-off rung: not sigma_sys(b), no verdict weight (decision
  2026-12-01)". The D2-row word that `dr4_outcome_map.py` prints from it is replaced in the report by UNDECIDED, and
  both are stated in the same sentence.
- **If the rung is built later** with the registered settings (dr4, cones-literal, extract-fallback, then G11S as
  registered), sigma_sys(b) is computed then and the label follows the frozen rows. Finishing late is not a departure.
- **Wording.** UNDECIDED here means the registered error could not be measured. It is not survival, not exclusion and
  not a result for or against the framework.

## 3. What is not decided here

- The R rule (G14) does not use sigma_sys(b); its label is CFG816's own, as decided 2026-11-15b Q3.
- The Milky Way rows, VET1's information rows and any deposit (a public time stamp needs its own go).
- Any archive step. The GO lines on record in `dr4_push_2026_11_05/DP3_release_day/OWNER_APPROVAL_DR4.md` stand.
