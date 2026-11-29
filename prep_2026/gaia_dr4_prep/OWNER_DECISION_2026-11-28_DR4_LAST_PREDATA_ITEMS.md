# OWNER DECISION, 2026-11-28 (pre-data): the last pre-data items for Gaia DR4

**Status: decided by the owner on 2026-11-28, in the words quoted below, before any Gaia DR4 byte exists** (ESA's
release page lists DR4 for 2 December 2026). Filed to be committed alone, on the owner's go, and never edited after
commit; any change goes in a new dated file. It adds to the decisions of 2026-11-24, 2026-11-24b and 2026-11-25 and
edits no frozen file: not those decisions, not PREREGISTRATION_DR4.md or its 22 amendments, not CFG553's sealed files,
and no scorer, wrapper, runbook or registry. kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here
says the data favour the framework, and nothing here says they do not: no Gaia DR4 number exists yet.

## 0. What was put to the owner

The owner asked on 2026-11-28 for one more review that everything possible for Gaia DR4 is registered, because "we
dont want gaia dr4 to end up with a result we had but never formally registered with doi". The review compared every
Gaia DR4 file in the repository with the three public records (10.5281/zenodo.24517096, 10.5281/zenodo.24540577,
10.5281/zenodo.24548465) and found no form B prediction with a kill line outside a DOI. It found one unwritten step
(how the self-built curve takes its DR4 proper motions; fixed in
`closure_2026_11_25/SB1_self_built_dr4_curve/AMENDMENT_A2.md`, which also records and corrects an error in that lane's
sealed code) and four items with no stated position. Each was put to the owner with two options, the lead recommending
option (a) of each. Asked "Accept option (a) on all four items, D1 to D4?", the owner answered: **"Accept all (a)"**.

Section 6 lists what was corrected between the draft the owner read and this file, after an independent check of the
draft against its sources. Shown this file and the amendment with that list, and asked "Do the corrected amendment and
decision file say what you decided?", the owner answered on 2026-11-28: **"Yes, as written"**. This paragraph's record
of that answer was added afterwards; nothing else in the file changed.

## 1. D1, the Milky Way escape speed: registered as information, not scored

Lane DPR1 (2026-11-12) computed the speed needed to climb out of the Milky Way from 30 kpc, for form B, for an NFW
reference halo (R1, as that lane fitted it) and, crudely, for the bare law (R2). Its table names "Gaia DR4; analysis
has no date" and its class is "NO DATED DATA; depends on the escape convention". Its result states: "Nothing was
sealed." The numbers (canonical / alt):

| from 30 kpc to | form B | R1 (NFW reference halo) | R2 (bare law, crude) |
|---|---|---|---|
| 300 kpc | 376 / 394 km/s | 383 | 376 / 392 |
| 460 kpc | 408 / 427 | 401 | 401 / 416 |
| infinity | 490 / 507 | 451 | 443 / 457 |

The sign of form B minus the reference halo changes with the outer radius (canonical: -7, +7, +39 km/s). No escape
speed at the Sun was computed.

**Decided:** the table is on the record as computed on 2026-11-12. No DR4 escape-speed measurement is scored for form
B, in either direction, because no like-for-like quantity (a local escape speed with a stated outer radius) was
computed before the data. A comparison made after the data is information and is labelled post hoc.

## 2. D2, star clusters and tidal tails: not computed, not scored

Form B has no computed prediction for open clusters, globular clusters or their tidal tails. PAPER72's rule 5 reads
"A halo is made of the charge its region brought. A hot system holds 5.41 times the baryons that fell into it. A body
that brought no charge has no halo." Decision 2026-11-15 says of wide binaries that rule 5 "gives the same Newtonian
number and stays unsealed". Which clause applies to a star cluster has not been worked out: a cluster formed inside a
galaxy's disc would read "no charge, no halo, Newtonian", and a pressure-supported cluster that formed on its own
could be read as a hot system. The screening margin behind the sealed wide-binary prediction (CQ2, CQB1) was computed
for binaries out to 30 kAU only, not at the parsec scale of a cluster.

**Decided:** neither reading is a computed prediction. No DR4 cluster or tidal-tail result is scored for form B, in
either direction: a Newtonian result is not counted as survival, and a non-Newtonian one carries no registered label,
for or against. Any such result is still reported.

## 3. D3, if the release-day chain stops for the owner: labels stop, reports continue

Decision 2026-11-24 ("Undecided, no fallback") says the wide-binary word is UNDECIDED on each footing while the
seed-mean entry of sigma_sys(b) is missing, and lists as not decided "Whether the chain continues past the stop to the
once-only R rule (G14), the final scoring step (O15) and the report-only step O16". As written, the wrapper stops
before all three. The branch naming of the outcome-complete registration needs O16's output, so a stopped chain would
also name no branch.

**Decided,** for as long as the wrapper is stopped at G11S or O12 because the seed-mean entry is missing:
- **O15 is not run.** It needs the missing error term. The word stays UNDECIDED on each footing, as decided on
  2026-11-24, with gamma-hat and sigma_fit reported.
- **These are run by hand, with the wrapper's own command lines and unchanged scripts,** each recorded under Departures
  as "run outside the wrapper, decision 2026-11-28". They read what the chain has made by then: the primary catalogue,
  the stage-A extract, the pipeline log and the NSS-off rung (the stop happens only when the rung exists).
  1. The per-star file and the pair table: the last two commands of the wrapper's step O12 (`dp6_with_a17.py
     --write-per-star`, then `make_pair_table.py` with `--declare-neutral non_single_star`).
  2. G14, the once-only R rule (`cfg816_r.py --dr4` on that pair table): still only with the line `GO G14` on record,
     and only if the once-only slot is free. R uses its own fixed 0.02 and does not read the missing term.
  3. O16, the separation-resolved statistic (`dp8_sepbins.py` on the primary catalogue), only if DP8's code-path check
     state is PASS, as the wrapper requires; and the same script on the NSS-off rung catalogue, as the branch
     registry's README prescribes. Both stay report-only.
  4. The branch naming, by `closure_2026_11_28/DR4LP1_last_predata_items/dr4lp1_name_stopped.py`. No frozen label
     exists while the term is missing, and none is invented. For each footing the script reads gamma-hat and sigma_fit
     from the pipeline log (the scoring step's own pattern), works out every label the registered order could print
     for those two numbers whatever the missing term is, and runs the registry's naming rule, imported unchanged, once
     per such label, with the registry's inputs (both sepbins files; the rung's gamma-hat where the chain has printed
     one). **A branch is named only if every such label gives the same branch.** Otherwise the report reads "not
     nameable while the error term is missing" and lists each label with its result. An input that does not exist is
     named in the report, and the registry's own rule then applies (without the rung's sepbins it names neither BS
     nor BL).
- No marker file of the wrapper is written by hand. Before a later resume the sha256 of the pair table and of both
  sepbins files is recorded; the resumed wrapper rebuilds the pair table and the primary sepbins, and a difference from
  the recorded sha256 is reported as a departure. If the sweep finishes, O15 runs as registered and the registry's
  naming is run with the frozen labels. Both namings are reported; the one made with the frozen labels is the record's.

Stated in both directions: R and the separation profile can count against form B or name another branch, and holding
them back would hide them; and the by-hand naming must not name form B's branch more easily than the registered order
would. The draft's rule (pass the label UNDECIDED) did: in the script's self-test its twin names form B's branch BN
at gamma-hat 1.25 (the guard zone), at 0.80 (sub-Newtonian) and at 1.10 (Newton excluded if the error is small),
where the registered order names none. The rule above names none in those three cases, BN for a Newtonian profile at
gamma-hat 1.000 and BL for a bare-law profile at 1.19.

Checked on 2026-11-28, DR3, non-scoring, code path only (`dr4lp1_name_stopped_selftest.out`): for the DR3 dry-run
numbers the script names BM on canonical and no branch on alt, the same for every label the missing term allows. That
says nothing about DR4.

## 4. D4, the predicted, contracted halo: it stays information

The sealed rival for the Milky Way rows is CFG553's NFW fitted to Gaia DR3 (decision 2026-11-24b section 3). The seal
note's versions 1.1 (10.5281/zenodo.24548133) and 1.2 (10.5281/zenodo.24548465) added a halo predicted in advance
(four masses, 0.85, 1.01, 1.17 and 1.38e12 Msun, contracted), marked "post hoc, informational". On DR3 its chi-squared
runs from 37.4 to 116.2 over the four masses with the central baryon model and the Cautun+20 contraction, and from
32.3 to 309.8 across the three baryon models.

**Decided:** the sealed rival is unchanged, and the predicted halo carries no label and no weight in any label. What
may be shown beside a P2 or P5 score as deposited is the curve of `fig_curves_v1_2_predicted.json` (one mass,
1.17e12 Msun, contracted, 27 radii from 5 to 60 kpc) and the DR3 table of `SBP1_lcdm_predicted.out`. The deposited
script scores the halo against the DR3 curve at that curve's radii; it cannot score a DR4 curve as it stands. Any
scoring of the predicted halo against DR4 is new code written after the data and is labelled post hoc wherever it is
shown. Its inputs (`SBP1_lcdm_inputs.json`) are not changed after the data.

## 5. Options not taken

None of the (b) options is taken: no escape speed at the Sun is sealed (D1), no seal is made for clusters and tails
(D2), the reports are not held back behind the stop (D3), and the predicted halo is not a second sealed rival (D4).
The seals of D1, D2 and D4 could only have been made before the data. None is to be added after the release.

## 6. Corrected between the draft the owner read and this file

An independent check of the draft against its sources (an agent given only the two files and their sources) found the
following; each is corrected above.
- **D3, the naming rule.** The draft passed the label UNDECIDED to the naming tool. That could name form B's branch
  where the registered order names none (section 3). Replaced by the every-label rule and its script.
- **D3, the inputs.** The draft gave the naming tool the primary sepbins only. The registry names BS or BL only with
  the NSS-off rung's sepbins, so the draft could name only BN, BM or nothing. The rung's sepbins are now run and passed.
  The draft also quoted the registry's row BU as it stood before the registry's Amendment A3; the tool is now imported
  and run, not paraphrased.
- **D4, what is shown.** The draft said the predicted halo is printed beside every P2 and P5 score for its three
  masses. There are four masses, the deposited curve holds one of them, and the deposited script cannot score a DR4
  curve. Section 4 now says what exists.
- **D2, rule 5.** The draft quoted one sentence of rule 5 and read it as Newtonian. The rule has a hot-system clause
  too; section 2 now quotes the whole rule and states that neither reading was computed.
- **D1, a name.** The draft called R1 a cold reference halo; DPR1 defines it as an NFW fit.

## 7. Not decided here

- Any deposit: the public time stamp for this file needs its own go.
- The case where the NSS-off rung itself is not built. The wrapper then does not stop: it computes sigma_sys(b)
  without the rung (its "NOT IMPLEMENTED" path, D7 N4.1), while decision 2026-11-24 section 2 says sigma_sys(b) is not
  computed "with the rung left out". The two differ. The rung's state is REPRODUCED on DR3, so this path is not
  expected; it is left to the owner.
- The README, whose Gaia DR4 badge points to 10.5281/zenodo.21702746, the July pre-registration of an earlier theory
  version (the cubic separation law; its later version 10.5281/zenodo.21744811 withdrew the branch), and not to the
  pre-registration in force (10.5281/zenodo.24248715; version 1.1: 10.5281/zenodo.24517096). The repository is held
  still until DR4, so it is not edited now.
- Every archive step, and the fetch of SB1's proper motions: each still needs its own approval on the day.

## 8. Sources

`closure_2026_11_12/DPR1_distinctive_predictions/` (RESULT.md, dpr1_candidates.out);
`qwen_claude_field_theory/papers_2026/PAPER72_law_with_cold_dark_energy_counted_once_2026.tex` (the six rules);
`prep_2026/gaia_dr4_prep/` (the owner decisions of 2026-11-15, 2026-11-24, 2026-11-24b and 2026-11-25);
`dr4_push_2026_11_05/DP3_release_day/` (dr4_release_day.sh, dr4_outcome_map.py);
`campaign_fresh_gravity/CFG816_dr4_r_statistic_scoring/cfg816_r.py`;
`closure_2026_11_25/DR4BR1_outcome_branch_registry/` (FROZEN_CRITERIA.md, AMENDMENT_A2.md, AMENDMENT_A3.md, README.md,
dr4br1_name.py); `closure_2026_11_25/SBP1_seal_paper/` (the version 1.2 note, SBP1_lcdm_inputs.json,
SBP1_lcdm_predicted.py, SBP1_lcdm_predicted.out, fig_curves_v1_2_predicted.json);
`closure_2026_11_28/DR4LP1_last_predata_items/` (DRAFT_NOT_FILED.md, the draft the owner read; dr4lp1_name_stopped.py
and its self-test outputs); `closure_2026_11_25/SB1_self_built_dr4_curve/AMENDMENT_A2.md`; ESA's pages
cosmos.esa.int/web/gaia/dr4 and cosmos.esa.int/web/gaia/release as they stood on 2026-11-28.
