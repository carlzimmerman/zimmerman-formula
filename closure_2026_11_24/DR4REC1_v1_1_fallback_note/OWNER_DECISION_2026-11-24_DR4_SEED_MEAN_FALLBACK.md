# OWNER DECISION, 2026-11-24 (pre-data): no fallback if the seed-mean sweep cannot finish on Gaia DR4

**Status: answered in chat, written, NOT committed** (the repository is in the owner's commit freeze until Gaia DR4;
see section 5). The owner answered on 2026-11-24, before any DR4 byte exists (DR4 due 2026-12-02 per ESA), to the
question "If the seed-mean sweep can never finish on DR4, how should the wide-binary result be labelled?":
**"Undecided, no fallback"**. This fills the one item left open by section 4 of
`OWNER_DECISION_2026-11-15b_DR4_OPEN_GAPS.md`. It edits no frozen file: not PREREGISTRATION_DR4.md or its 22
amendments, not the D2 note or A1-A3, not the decisions of 2026-11-05, 11-05b, 11-05c, 11-15 or 11-15b, and no
scorer, wrapper or runbook. kappa = 1/2 FITTED; footings never pooled; not theory closed.

## 1. What was put to the owner

On release day, step G11 builds the NSS-off rung; step G11S then measures the rung's entry of sigma_sys(b) as the
K = 50 paired seed mean filed in decision 11-05c. If G11S cannot run (no `GO G11S`, a failure, DP8's launcher check not
PASS) or its output is not complete, `dr4_release_day.sh` stops with "NEEDS OWNER" (exit 7) at G11S or O12 and never
computes sigma_sys(b) with the old single-seed entry. No rule said what the wide-binary result is then. Two options
were offered: (a) undecided, no fallback; (b) use the single-seed error term. The lead recommended (a): the
single-seed entry is the noisy number decision 11-05c replaced (DR3: single seed +0.075 / +0.0575 against an
8-reseed mean +0.010 / +0.006).

## 2. What is decided

- **No fallback.** If the seed-mean entry of sigma_sys(b) is not available, sigma_sys(b) is not computed with the
  single-seed entry, nor with any other substitute, nor with the rung left out.
- **The label.** While the seed-mean entry is not available, the word of the D2 rows for v3s, and so for form B on
  wide binaries (decision 2026-11-15), is **UNDECIDED** on each footing. The frozen pipeline's gamma-hat and sigma_fit
  on each footing are still reported, with no verdict word (Amendment 7(e)).
- **If the sweep finishes later**, by resuming G11S with the same registered settings (dr4, K 50, cones-literal,
  pipeline fit, extract-fallback), sigma_sys(b) is computed then as registered and the label follows the frozen rows.
  Finishing late changes no setting and is not a departure. Any other change of settings is a departure and is
  recorded as one.
- **Wording.** UNDECIDED here means the registered error could not be measured. It is not survival, not exclusion and
  not a result for or against the framework.

## 3. What is not decided here

- Whether the chain continues past the stop to the once-only R rule (G14), the final scoring step (O15) and the
  report-only step O16 while the seed-mean entry is missing. The wrapper stops at exit 7 as written; no code is
  changed by this note.
- Any archive step. Each still needs its own `GO <step>` on the day.
- Every other release-day question, as left by the decisions of 2026-11-05 to 2026-11-15b.

## 4. Sources

`OWNER_DECISION_2026-11-05c_DR4_SEED_MEAN_NSS_OFF.md`; `OWNER_DECISION_2026-11-15b_DR4_OPEN_GAPS.md` (section 4);
`OWNER_DECISION_2026-11-15_DR4_FORM_B_READING.md`; `dr4_push_2026_11_05/DP3_release_day/dr4_release_day.sh` (steps
G11S and O12) and `RELEASE_DAY_RUNBOOK_DR4.md` (section 5).

## 5. Record

Written 2026-11-24 in the working tree; not committed and not pushed, under the owner's freeze of 2026-11-15 (the
empty folder is the last commit until DR4). Its sha256 as written is kept beside the release-day record. Readiness
on the same day: `dr4_release_day.sh --check` exit 0 (30 pinned files OK, CFG825 DR4 slot absent), and
`--dry-run-dr3` every D step PASS (tracked rehearsal outputs differed in timing lines only and were restored).
