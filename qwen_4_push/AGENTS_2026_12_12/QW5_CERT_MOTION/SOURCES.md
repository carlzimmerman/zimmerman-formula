# QW5_CERT_MOTION · SOURCES

Every record file read by this lane, with the commit pin resolved at run time (`git log -1`, repo
root, 2026-12-12). Read-only throughout; this lane wrote only inside
`qwen_4_push/AGENTS_2026_12_12/QW5_CERT_MOTION/`.

## The record sentence under attack and the wave framing

| file | pin |
|---|---|
| astra_63_push/WAVE4_CLOSE.md (line 9: "It does not establish that any observed object satisfies the physical premises") | a1c1173e52 |
| qwen_4_push/AGENTS_2026_12_12/CODEX_HINTS_2026_12_12.md (same sentence) | 4517c75aa0 |
| qwen_4_push/AGENTS_2026_12_12/WAVE5.md | 6dfecff195 |
| qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md (open item: "certificate motion premises") | 28a211c376 |
| qwen_4_push/AGENTS_2026_12_11/BRIEF.md | 393f0a9049 |

## The moving equations and the certificate

| file | pin |
|---|---|
| astra_63_push/THEORY.md (the non-held local system, the F[C,Q] split, the moving M1-M4) | fbb4b0d5be |
| astra_63_push/Unheld.lean (the certificate: snapshot/comparison/retention/inward) | fbb4b0d5be |
| astra_63_push/Bridge.lean (`fromRadial`, `frozen`, `spherical`) | a1c1173e52 |
| astra_63_push/Moving.lean (Astra's slice theorem) | d8af70267a |
| astra_63_push/MOVING_CRITERIA.md (the z = D/u formulation) | 1e140e2024 |
| astra_63_push/CLOSURE.md (step 2: velocity, stress, charge current; step 3: G0b) | 6d19b7f2a9 |
| qwen_4_push/AGENTS_2026_12_11/QW4_MOVING_ACTION/REPORT.md (B1-B8; section 7 open items) | ecb6820c07 |
| qwen_4_push/AGENTS_2026_12_11/QW4_MOVING_ACTION/qw4_covariant_lift.py (B1-B8 identities) | f584195264 |
| qwen_4_push/AGENTS_2026_12_11/QW4_MOVING_ACTION/FROZEN_CRITERIA.md (the frozen H1-H6 text) | 6d219c5136 |
| qwen_4_push/AGENTS_2026_12_12/QW5_MOVING_BRIDGE/REPORT.md (premise typology, J condition, section 3.6) | 53986bb702 |
| qwen_4_push/AGENTS_2026_12_12/QW5_MOVING_BRIDGE/QW5_Premises.lean (h3_sform; solution_to_infall) | f19121a4d0 |
| qwen_4_push/AGENTS_2026_12_12/QW5_MOVING_BRIDGE/twins/QW5_TWIN_Flux.lean (the +J twin) | f19121a4d0 |

## The member and its inputs

| file | pin |
|---|---|
| qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/REPORT.md (the annulus member, six cells) | 9db154b619 |
| qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/scripts/qw5nh_solve.py (the BVP, mesh, tolerances) | 68a731632c |
| qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/QW5_CARRIER_NONHELD_results.json (the six published pairs) | 68a731632c |
| astra_63_push/compensated.json (shell table, donor edges 1 and 3.5) | 74fbabafbb |
| astra_63_push/compensated_results.json (the six stored `static` records) | 74fbabafbb |
| closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py (M3, node_params) | 2b49fa87e9 |
| closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz (node machinery) | 2b49fa87e9 |

## Lane commits read

| lane | pin |
|---|---|
| QW5_CARRIER_NONHELD (criteria ffea781f25, result 68a731632c, report 9db154b619) | 68a731632c |
| QW5_MOVING_BRIDGE (criteria 314a6dc89e, result f19121a4d0, report 53986bb702) | f19121a4d0 |
| QW4_MOVING_ACTION (criteria 6d219c5136, result ecb6820c07) | ecb6820c07 |

## Notes on use

- THEORY.md and MOVING_CRITERIA.md are the record's own statements of the moving system; the
  P-elimination provenance of their local equations is QW5_MOVING_BRIDGE's named obligation and is
  inherited unchanged, not re-derived here.
- The six published pairs of QW5_CARRIER_NONHELD are used as the R0 reproduction target; no member
  number was re-picked, refitted or pooled across footings.
- The QW5_MOVING_BRIDGE flux twin (`QW5_TWIN_Flux.lean`) is read as the frozen statement of the J
  condition, not modified.
- All numbers in this lane's outputs are produced by `scripts/qw5cm_member.py` and
  `scripts/qw5cm_symbolic.py` from these inputs; every capture is committed beside its script.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
