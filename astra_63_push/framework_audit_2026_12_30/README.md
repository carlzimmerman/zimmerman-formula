# Which conclusions about the framework survive a check?

30 December 2026 · Local revision `9ef546842f` · Follow-up to the [26 December audit](../claude_sabotage_events/README.md)

**Two saved parameter sets contradict a recorded search exclusion.** The full grader confirms both. The framework also has a positive result for galaxies in clusters that survives a recount. Neither finding establishes a theory of everything.

I found errors, stale summaries and overly broad conclusions in work credited to Claude. I found no evidence of deliberate interference in the records examined. The same history credits Claude on several corrections. Coauthorship identifies contributions to a commit and cannot establish who made each decision. This review adds evidence without changing the recorded grades.

## 1. Recover the three tests that can pass together

In EVP1, [line 21 of the canonical search](../../closure_2026_12_28/EVP1_every_part_at_once/evp1_search_canonical.out#L21) calls AGC 114905, the Milky Way and the gas-rich dwarfs incompatible. Lines 13–15 give a solution to all three. The [saved parameters and exclusion list](../../closure_2026_12_28/EVP1_every_part_at_once/evp1_search_canonical.json#L87) coexist in one file. A [second search](../../closure_2026_12_28/EVP1_every_part_at_once/evp1_second_look_canonical.json#L32) supplies another example.

I passed both parameter sets through the project's full-resolution grader. Each entry is the statistic divided by its limit. **At most 1 passes.** Both examples use the canonical acceleration scale.

| Candidate | AGC 114905 (4) | Milky Way (8) | Dwarfs (1b) | Cosmic budget (19) | Distant lensing (7) |
|---|---:|---:|---:|---:|---:|
| First search | 0.97853 | 0.93673 | 1.00000 | 0.21405 | **9.65168** |
| Second search | 0.96800 | 0.91229 | 1.00000 | 0.21483 | **9.49585** |

Both meet all the computed rows except 7. Both use all four outliers allowed by [the dwarf rule](../../closure_2026_12_28/EVP1_every_part_at_once/ADDENDUM_A1.md#L7). The worst individual residual exceeds eight quoted errors in each case. These are counterexamples to one exclusion. They were selected on these data, and the motion tests are missing. The [original summary](../../closure_2026_12_28/EVP1_every_part_at_once/RESULT.md#L8) already acknowledged solutions when row 7 is omitted.

**Where the contradiction enters.** In `c7866281c8`, [the subset search](../../closure_2026_12_28/EVP1_every_part_at_once/evp1.py#L62-L73) checks the original random draws and then starts a new local search. It ignores solutions already saved by the previous local searches. A failed restart can therefore label an already solved group excluded. Carry forward every feasible point, regrade it on the full grid, and report remaining misses as “no solution found within this search.”

There is also a measurable ranking error. The [plan](../../closure_2026_12_28/EVP1_every_part_at_once/FROZEN_CRITERIA.md#L61) uses the largest excess. The [code](../../closure_2026_12_28/EVP1_every_part_at_once/evp1.py#L25-L37) minimizes a capped sum, then ranks finalists by number of misses and cost. On rows 1–8 and 19, the smallest worst ratio already in the random sample was **1.550 vs 1.599** for the reported local candidate on canonical, **1.519 vs 1.645** on alt. These are coarse scores. Zero of 20,000 random sets on each scale met row 7. That result leaves both the model and the measurement assumptions open to investigation.

## 2. Apply the same evidence standard to ordinary halos

EVP1 [requires runs with matching rules](../../closure_2026_12_28/EVP1_every_part_at_once/FROZEN_CRITERIA.md#L51-L57). Ordinary halos [T7](../../closure_2026_12_28/EVP1_every_part_at_once/evp1_record.json#L475-L485) and [T8](../../closure_2026_12_28/EVP1_every_part_at_once/evp1_record.json#L555-L565) receive passes for mergers and satellites from unspecified standard simulations. Neither entry supplies a matching run or citation. [T6](../../closure_2026_12_28/EVP1_every_part_at_once/evp1_record.json#L407-L418) gets no credit for these rows.

Holding just those two credits open would take T8 from **15 passes to 13** on alt. T7 would go from 13 to 11. Failure counts stay fixed. This sensitivity check cannot choose a winner.

Two further issues prevent a direct ranking. [T7 and T8 use identical computed parameters](../../closure_2026_12_28/EVP1_every_part_at_once/evp1.py#L41) and identical raw score ratios. Only selected cells import tightened-halo results. [Both receive a Milky Way pass](../../closure_2026_12_28/EVP1_every_part_at_once/evp1.py#L83-L88) from a [separately fitted two-parameter halo](../../closure_2026_12_24/MWF1_milky_way_with_free_ordinary_matter/RESULT.md#L11). That fit establishes what a flexible halo can do. The named fixed prescriptions need their own predictions.

## 3. Keep the cluster result and its limits

The [first test, LTS3](../../closure_2026_12_29/LTS3_a_bit_belongs_to_the_halo_that_holds_it/RESULT.md#L11-L23), left both models undecided. Set J had all 12 mass shifts in range. Two draws exceeded the 400-reset limit.

* **A real implementation error.** [LTS2 rule M2](../../closure_2026_12_28/LTS2_a_halo_joins_only_where_it_is_slow/FROZEN_CRITERIA.md#L30) applies the threshold 100 to [a sum](../../closure_2026_12_28/LTS1_the_last_two_sets_each_as_one/ltsj.py#L3). [The code](../../closure_2026_12_28/LTS2_a_halo_joins_only_where_it_is_slow/lts2.py#L34) in `2a7d82f1d6`, [inherited by LTS3](../../closure_2026_12_29/LTS3_a_bit_belongs_to_the_halo_that_holds_it/lts3.py#L22), tests the terms separately. For a positive definite example the terms are 63.750244 and 50. The sum exceeds 100 and the old code keeps the shape. This misses some resets. Its effect on the simulated trajectories is unknown.
* **The follow-up used the sum.** [LTF1's second program](../../closure_2026_12_29/LTF1_the_final_check/second.py#L205-L206) resolves that particular discrepancy. [The new criteria](../../closure_2026_12_29/LTF1_the_final_check/FROZEN_CRITERIA.md#L31-L36) use orbit means and discarded energy. The first results were known when these criteria were chosen. The [departures](../../closure_2026_12_29/LTF1_the_final_check/DEPARTURES.md#L5-L11) disclose the extra failed check C1e, partial blinding and reuse of eight control runs.
* **Both pass the revised numerical test.** I reconstructed the enclosed masses from their components for 56 voting runs, matching each to its lone galaxy. All six orbit means per model lie in the required interval of −0.035 to +0.045 dex. Overall means are −0.00781 for P and −0.00826 for J. No vote crosses the outer failure limits. The largest discarded energy fraction in any J vote was 0.00000201. Three orbits still have a draw above 400 resets. Both results can be true.
* **Replication is limited.** [K3](../../closure_2026_12_29/LTF1_the_final_check/final_grade.py#L25-L29) uses the same P-only comparison with meetings off for both sets. The [loose cluster profiles differ](../../closure_2026_12_29/LTF1_the_final_check/second.py#L237-L250). J's tightest orbit, the lighter galaxy falling from 1,000 to 150 kpc, averaged −0.02681 dex and was absent from the two doubled-resolution rows. The pass covers two masses, three orbits and one fixed cluster on alt. [Satellites and mergers remain separate tests](../../closure_2026_12_29/LTF1_the_final_check/RESULT.md#L40-L50). The halo joining rule remains a physical assumption.

## 4. Separate the unification question from the galaxy fit

The [idea-screening guide](../../qwen_claude_field_theory/PRIOR_WORK_INDEX.md#L260-L267) in `c08b86951c` and [STANDING](../../STANDING.md#L1308) state that flavour observables are algebraic. The [proof they rely on](../../real_research/reviews/mi_number_field_theorem_2026.py#L92-L109) explicitly makes that a [model assumption](../../real_research/reviews/mi_number_field_theorem_2026.py#L134-L139). It rules out a nonconstant finite rational function of √π with algebraic coefficients equalling an exactly algebraic target. A measurement with uncertainty does not establish that premise. Apply this test only where its hypotheses hold. The old numerical coincidences remain retracted.

The [November TOE matter check](../../toe_2026_11_10/TOE0_gate_battery/toe0.py#L30-L44) in `e747c101dd` scans the wording of one action for coupling terms. The [December action](../../closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md#L39-L62) still takes ordinary matter as an input and chooses the function that reproduces the galaxy law. Holding the gravity terms fixed, two matter actions with different electron Yukawa couplings can both enter through the same metric. Their matter predictions differ. The displayed gravity terms supply no equation selecting one value. This is a concrete missing step even if every galaxy test passes.

One useful result to preserve is [FSP-011](../../fine_structure_puzzle/checkpoints/FSP-011_NAVIGATION_NOTE.md#L3-L7). A [later summary](../../closure_2026_11_05/CLOSURE.md#L59) stops at FSP-010. FSP-011 isolates an unknown common proton and neutron response. Adding the same shift to both leaves their difference unchanged, so that difference alone cannot fix the missing term. Computing it would still leave the mechanism selecting the fine-structure constant open.

## 5. Which instructions and summaries to trust

* [The December 8 decision](../../closure_2026_12_08/OWNER_DECISION_2026-12-08b_CORE_AND_NO_PARTICLE_RULE_REMOVED.md#L25-L36) keeps the acceleration law and scale relation as the core. Proposals may change the other ingredients. A proposed particle needs a checked explanation for non-detection. [PA23](../../particle_path_a/PA23_particle_behind_the_calm_medium/RESULT.md#L7-L18) actually explored one. Its result was fragile and depended on tuning.
* [The disc summary](../../closure_2026_12_21/NWT_new_ways_to_a_theory/SYNTHESIS.md#L6) in `51374cf8a3` still rules out every halo share. [Corrected sizes and uncertainties](../../closure_2026_12_22/RGS1_right_disc_sizes/RESULT.md#L17-L28) in `421bf26a7b` removed that exclusion, while the unlimited-range law alone still failed. The [list of stale pages](../../closure_2026_12_22/RGS1_right_disc_sizes/RESULT.md#L34-L52) identifies where the withdrawn claim survives.
* On December 28, `37b6e9da0f` recorded closure of the entire search. [The withdrawal](../../closure_2026_12_22/CLR1_closing_rule/ADDENDUM_11.md#L3) followed in `cf625573c0` after 3 minutes 38 seconds. The repair ran. On December 29, `fce9ca50f5` recorded the two positive cluster results. A stopping decision limits further work on a version. It cannot demonstrate a physical impossibility.

## Reproduce the audit

From the repository root, the first command uses only tracked files and the Python standard library. The second requires the local research caches and the scientific Python environment in the [manifest](run/manifest.json). Neither command launches simulations.

```sh
python3 -B astra_63_push/framework_audit_2026_12_30/check_record.py
python3 -B astra_63_push/framework_audit_2026_12_30/check_local.py
```

[Recorded checks](run/stdout.txt) · [Full scores and recount](run/results.json) · [Run manifest](run/manifest.json)

The local check reused EVP1's grading library. The LTF1 recount used separate code on 104 second-program histories and 16 first-program controls. It reads K2 from the stored log. The cache digest covers those 120 files and two random-search matrices. Other transitive inputs to the grading library were available locally and are not all pinned. The audit tests consistency of this snapshot and leaves the original papers, data, rules and grades unchanged.
