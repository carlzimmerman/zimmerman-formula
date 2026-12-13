# QW4_S12D_HELD — sources

Every record file read, with its commit pin (`git log -1 --format=%H -- <path>` at read time) and its SHA-256
anchor (the build script re-hashes all eleven before and after: `s12d_anchors.out`, unchanged). Read-only: no record
file was edited. "untracked" marks files present in the worktree but not in git (no commit pin exists; anchored by
content).

| file | commit pin | role |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | (wave brief, in worktree) | the shared wave brief |
| `qwen_4_push/AGENTS_2026_12_11/QW4_S12D_HELD/FROZEN_CRITERIA.md` | `9b86b86e6d` | this lane's frozen criteria (committed alone first, unedited) |
| `closure_2026_12_11/SPINE4_lean_foundations/README.md` | **untracked** | row S12d's remaining obligation, verbatim |
| `closure_2026_12_11/SPINE4_lean_foundations/S12d/RESULT.md` | **untracked** | the frozen stress-free screened-flat model; the two sentences corrected in REPORT §4.4 |
| `closure_2026_12_11/SPINE4_lean_foundations/S12d/MovingSource.lean` | **untracked** | the record's conventions and the sector theorem `held_velocity_compatibility` / `no_postNewtonian_held_solution` / `required_reaction_divergence` |
| `closure_2026_12_10/HCK1_held_clock_p18/RESULT.md` | `de4b1fd98c38af987b6554aa9e155616e69ed925` | P18, P18H, D1/D2, the class-Z route |
| `closure_2026_12_10/HCK1_held_clock_p18/RESULT_A1.md` | `89fec225733fb95b9e0fc7b793dca80fddd85f75` | class Z NO-GO, class S completion (P18M), `N1_no_go`/`N2_no_go_D1` |
| `closure_2026_12_10/HCK1_held_clock_p18/HCK1_A1.lean` | `89fec225733fb95b9e0fc7b793dca80fddd85f75` | `N2_no_go_D1`'s hypothesis `hA : A ≠ 0` (the complement this lane's witness occupies) |
| `closure_2026_12_10/HCK1_held_clock_p18/RESULT_A4.md` | `d3ec8477c936ccedbec9233b7ce94912f20909c6` | `c_s² = 1 − 1/Q`, H3 ILL-POSED on Q < 1 exterior states |
| `closure_2026_12_10/HCK1_held_clock_p18/RESULT_A5.md` | `3c9a137423427c6222bfa7d826ebc5fec3ca31cb` | Q ≥ 1 scoped bound, Q < 1 states exist, **class F NO REPAIR** |
| `closure_2026_12_11/SRA1_static_reduction_from_action/VERDICT.md` | `1897c6f44e71b0046405c615242dbd60004d6d91` | the action's exact static density, P elimination, the law's `h(u) = u − ln(1+u)` (the PN-limit content) |
| `closure_2026_12_10/DRV1_derivation_spine/SPINE.md` | `d1ed594f3e2b130b41889d8676a09033cb5f17db` | row S12d, P18/P18M candidate text, the residual list |
| `astra_63_push/CHAIN.md` | `d8af70267a5587a8c33378d0d777b77626dbfbb3` | the action-to-Lean handoff; S12d named as needing a covariant holding mechanism |
| `closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md` | `05e0721a7101bd9ee59997a15e268a6092da9a5e` | the JCL1 closure sentence quoted in REPORT §6 |
| `closure_2026_12_03/ARA7_mutation_search_two_readings/engine/RESULT_FULL_RUN.md` | `23f492f6abeaf9ef1777c7fc3451991c187d10cb` | 3,712 draws, "SURVIVOR PENDING AUDIT: none" |
| `closure_2026_12_03/ARA7_mutation_search_two_readings/engine/RESULT.md` | (same lane) | "the full grammar (3,712 draws) has been run ... no survivor" |

Read but not quoted as a number source: `closure_2026_12_11/SLP1_radial_slip/build_slp1.py` (the build pattern),
`closure_2026_12_10/HCK1_held_clock_p18/FROZEN_CRITERIA_A4.md`/`A5.md` (scope of the Q < 1 words), and this lane's
prior design script `_scratch/design_check.py` (uncommitted by the wave's rule; rerun captured).

Own files (deliverables): `FROZEN_CRITERIA.md`, `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`, `S12dCov.lean`,
`build_s12d.py`, `s12d_calc.py`, `s12d_calc.out`, `s12d_design_prior_rerun.out`, `s12d_build.out`, `s12d_axioms.out`,
`s12d_twins.out`, `s12d_anchors.out`, `QW4_S12D_HELD_results.json`, `twins/TW1..TW4`, `twins/controls/C1..C4`.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
