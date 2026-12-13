# QW5_HEALTH_SCREEN — SOURCES (every record file read, with commit pin)

Lane QW5_HEALTH_SCREEN, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no
gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. No record file was written; the
column "last commit" is `git log -1 --format=%h -- <path>` at this pass, and the SHA-256 values
below are the ones `qw5hs_anchors.out` records before and after the build (unchanged required,
unchanged obtained, and re-checked against the current files at this pass).

## Read in full or in the cited part

| file | last commit | role in this lane |
|---|---|---|
| qwen_4_push/AGENTS_2026_12_11/BRIEF.md | 393f0a9049 | house style, lane words, commit discipline, deliverable set, termination line |
| qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md | 2b2166dfb9 | the lane's rescued-dossier row and the wave's running list |
| qwen_4_push/AGENTS_2026_12_11/QW4_HEALTH_CONST/REPORT.md | df14a818f8 | the single-point antecedent (its C-D..C-I, section 9 open items, scope of form B) |
| qwen_4_push/AGENTS_2026_12_11/QW4_HEALTH_CONST/QW4HC_HealthConst.lean | f584195264 | C-D (det factorization), C-E (det at eps = 0), C-F (zero mode `kerVec`), C-H (19/23, 1/23) |
| fable_independent_2026/lean_2026/DRV1/Scalar.lean | 87d1a22274 | `km1M`:24-33; the map `lambda = 1 + eps, alpha = r eps`:7; `reduced_scalar` / `scalar_healthy` / `c_s^2`:80-97; `dispersion_is_det`:100-110; `ghost_if_eps_neg`:112-114 |
| fable_independent_2026/lean_2026/DRV1/Rules.lean | 87d1a22274 | the `P14Screen` field list:23-27 and the `P16Joint` field list:57-69, read as text by K13 (Rules is not in the compiled import closure) |
| qwen_4_push/AGENTS_2026_12_12/QW5_HEALTH_SCREEN/FROZEN_CRITERIA.md | 9dc3102b37 | the frozen question, class, verdict space, K1-K14, L1-L23, T1-T4/C1-C4, thresholds |
| qwen_4_push/AGENTS_2026_12_12/QW5_HEALTH_SCREEN/QW5HS_HealthScreen.lean | 1c9fe3ac10 (rescue) | the 41 declared theorems, unchanged by this pass |
| qwen_4_push/AGENTS_2026_12_12/QW5_HEALTH_SCREEN/qw5hs_paths.py | 1c9fe3ac10 (rescue; two descriptive strings corrected here, D4) | K1-K14 exact arithmetic |
| qwen_4_push/AGENTS_2026_12_12/QW5_HEALTH_SCREEN/build_qw5hs.py | 1c9fe3ac10 (rescue) | the frozen build recipe, unchanged |
| qwen_4_push/AGENTS_2026_12_12/QW5_HEALTH_SCREEN/twins/*.lean, twins/controls/*.lean | 1c9fe3ac10 (rescue) | the four twins and four controls, unchanged |

Read for report form only (no content consumed): `qwen_4_push/AGENTS_2026_12_12/QW5_S2B_BUILD/REPORT.md`
(67db71b7c1), `qwen_4_push/AGENTS_2026_12_12/QW5_P_ELIM/DEPARTURES.md` (475a76640d),
`qwen_4_push/AGENTS_2026_12_12/QW5_P_ELIM/SOURCES.md` (475a76640d).

## SHA-256 anchors before = after (qw5hs_anchors.out)

    47977d20e4017c54ee973a579a926a5d9b9cb10fd6e59973bf851ec7e463688f  fable_independent_2026/lean_2026/DRV1/Law.lean
    0e6e909e273e7ee0b645e412c6f6e20b17b521b5c2bde2322d8e974af2fd9634  fable_independent_2026/lean_2026/DRV1/Field.lean
    1f6cc1f7eb05532f35628db0a3ec03ab1cdb579e42f656d378af0ab70f805ca5  fable_independent_2026/lean_2026/DRV1/Scale.lean
    e5aa7b538f0bc75ab09a0f5078450cf8f2a47717bdaba1a7e04ee5d216d498d1  fable_independent_2026/lean_2026/DRV1/Phantom.lean
    fb61507e27a75229e20350e7eddb122a258d728966575abadd8dd7317accb1ea  fable_independent_2026/lean_2026/DRV1/Lensing.lean
    3fc120af8c3894efa5d74c909f20340c07c90df8a246df3d1b720ff2302bc9b8  fable_independent_2026/lean_2026/DRV1/Solar.lean
    709da82910c62327ce0315b857e59257f571da5cd27f99d4c8f75da030210f91  fable_independent_2026/lean_2026/DRV1/Cosmo.lean
    ba25f74e66ef36c72d0fc77d2ad2bb3dd4dcb69c0745ad42a4c1bc511209ad98  fable_independent_2026/lean_2026/DRV1/Spine.lean
    550980dd6d3087360a370890f717c96881180f86687f5e27c89f1b9cb5a71f1f  fable_independent_2026/lean_2026/DRV1/Health.lean
    5a5699159e265e628b37f1e016dd10d83dc8237fe1974f16d46a307aae8564a5  fable_independent_2026/lean_2026/DRV1/PPN.lean
    f62d340e0608c30eafac3fee7a41acb89e5dca1f7befb57b1b295dfb1316f1d4  fable_independent_2026/lean_2026/DRV1/Disc.lean
    e9afd585c0088e04f1f148cb799df9cb48c6080de7171c924d5bac5a74ebfc06  fable_independent_2026/lean_2026/DRV1/Perturb.lean
    c0e732ac6ff6430a802fe7804296e2f731cebb61be5fece8d68015f64fac6a8b  fable_independent_2026/lean_2026/DRV1/PNDerive.lean
    b44fa6ae6eaf4c48073b0b8bfa9166f158fd239bcf42bd7e5404517a5e093ae7  fable_independent_2026/lean_2026/DRV1/Scalar.lean

All fourteen are read-only in this lane: the Lean module imports `DRV1.Scalar` (whose closure is
these fourteen modules), and no record file is touched. `DRV1.Rules` is read as text only, for the
K13 field lists.

## Not read (named, so the boundary is explicit)

- Any other lane's folder beyond the three report-form files named above; the other QW5 lanes'
  results are not used.
- Record files outside the chain above: no other `closure_2026_*` or `astra_63_push` file is
  consumed by any check or theorem here.
- No network source, no external data, no physical constant. No footing value (canonical
  9.3603e-11 or alt 1.1312e-10) enters any expression; the lane prints only exact rationals,
  integer counts and symbolic identities.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
