# sources/: what is copied here and how to read a path

`sources/` holds unchanged copies of files from the research repository, taken on 2026-11-29 at commit `2d8652e04d`
of the public repository (the lead session's local id for the same files is `b87641beca`). 1,409 files, 20 MB. Every
copy was checked byte for byte against both commits. Nothing in `sources/` was edited for this handoff.

**In the repository itself `sources/` is not committed**, because every file in it is already in the repository at
the same path. `SOURCES_SHA256.txt` lists the 1,409 paths with their checksums, and `bash neon_push/make_sources.sh`
rebuilds `sources/` from the pinned commit and verifies it. A copy of this folder handed to a model should include
`sources/`.

## Paths

The copies keep the repository's own tree. A path that any document here gives relative to the repository root, for
example `closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md`, is found at `sources/` plus that
path. A citation such as `RESULT.md:17-18` means lines 17 to 18 of that file. The record's files abbreviate the dated
folders: `c20` is `closure_2026_11_20`, `c21` is `closure_2026_11_21`, and so on.

A file the record cites that is not under `sources/` was not copied (see "Not copied" below). The public repository
and the Zenodo deposits have everything.

## What is here

| what | where under `sources/` |
|---|---|
| Every lane's markdown files (criteria, results, amendments, requirement sheets, owner decisions) from 2026-11-09 to 2026-11-29 | `closure_2026_11_09/` to `closure_2026_11_29/` |
| The complete lane folders (scripts, outputs, Lean files, wrong twins) of the fourteen lanes closest to the open puzzle | `closure_2026_11_28/` JCL1, FLH1, AEK1, OUT1, TCM1, CKC1; `closure_2026_11_24/` NOGO1, TDK1, KRR1, MSE1; `closure_2026_11_21/` MBS1, CPF1, ACT2; `closure_2026_11_20/` SLR1 |
| The form with its six rules as adopted on 2026-11-29, and the census of the 45 scorecard rows under it | `closure_2026_11_29/FORM6_form_b_six_rules_adopted/`, `closure_2026_11_29/RSC1_rule_six_row_census/` |
| The two owner decisions on rule 6 | `closure_2026_11_29/OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md`, `closure_2026_11_29/OWNER_DECISION_2026-11-29b_RULE_6_STANDS.md` |
| The no-go note v1.2 (PDF and TeX) | `closure_2026_11_28/deposit_nogo1_v1_2/` |
| The elimination note v1.3, "What Builds the a0 Law's Standing Halo?" | `closure_2026_11_23/deposit_v1_3/` |
| "One Field, One State" (no switch rule with any sink forms the halo) | `closure_2026_11_22/deposit_DLM/` |
| The mutation-search note (23,806 switch keys) | `closure_2026_11_20/NED_deposit/` |
| The closure note on early black holes, the second law and the amount wall | `closure_2026_11_20/deposit/` and `closure_2026_11_20/CLOSURE_NOTE_2026-11-20.md` |
| The papers: PAPER67 (the law and its failure record), PAPER68 (the screened khronon action), PAPER69 (every door a verdict), PAPER70 (the field equations, Eq. A), PAPER72 (form B) | `qwen_claude_field_theory/papers_2026/` |
| The record's own front page and standing file | `README.md`, `STANDING.md` |
| Single files cited by the pages of this folder: owner decisions before 2026-11-09, the kappa closure log, the predictions scorecard, the Gaia DR4 seal decisions | `closure_2026_11_06/` to `closure_2026_11_08/`, `finish_2026_11_04/`, `rebuild_2026_10_22/`, `kappa_closure/`, `predictions_2026/`, `prep_2026/gaia_dr4_prep/`, `campaign_fresh_gravity/`, `horizon_cluster_2026_11_05/` |

## The five files to open first

1. `sources/closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md`: the joint, door by door.
2. `sources/closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md`: the no-go theorem and its twelve hypotheses.
3. `sources/closure_2026_11_21/MBS1_what_the_mechanism_must_be/RESULT.md`: what a mechanism must be, with numbers.
4. `sources/closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md`: the form as adopted, in one page.
5. `sources/qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex`: the action and its field
   equations, certified against direct variation.

## Not copied

- Lanes before 2026-11-09, apart from the single files listed above. Their verdicts are in `02b_RULED_OUT_BEFORE_11_19.md`
  with repository paths, and in PAPER67, PAPER69, PAPER70 and PAPER72.
- Data files, large numerical outputs, supplement archives, and scripts of lanes outside the fourteen listed above.
- One file cited in `04_OTHER_OPEN_PROBLEMS.md` that is not committed to the repository
  (`compatibility_matrix_2026_11_01/LANE_MATRIX.md`).
- Work in progress on 2026-11-29 with no result file yet: a lane on the formation of the adopted third-caustic halo
  (`closure_2026_11_29/TFD1_third_caustic_dynamics/`, uncommitted when this folder was made). Its target overlaps
  this puzzle; check the repository for it before repeating its four approaches.
- Gaia DR4 is due on 2026-12-02. The record's predictions for it are sealed and are scored as frozen. They are not
  part of this puzzle and must not be re-tuned.
