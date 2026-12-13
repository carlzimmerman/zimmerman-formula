# QW5_P_ELIM — SOURCES (every record file read, with commit pin)

Lane QW5_P_ELIM, qwen_4_push wave 2026-12-12. Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. No record file was written; the
column "last commit touching the file" is `git log -1 --format=%h -- <path>` at run time, and the
SHA-256 values below are the ones `qw5pe_anchors.out` records before and after the build
(unchanged required, unchanged obtained).

## Read in full or in the cited part

| file | last commit | role in this lane |
|---|---|---|
| qwen_4_push/AGENTS_2026_12_11/BRIEF.md | 393f0a9049 | house style, commit discipline, deliverable set, termination line |
| qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md | 28a211c376 | wave-6 dispatch of P_ELIM; the words of the completed lanes; the open list |
| qwen_4_push/AGENTS_2026_12_12/QW5_MOVING_BRIDGE/REPORT.md | 53986bb702 | the two NAMED-OBLIGATION slices, section 3.4 exact statements, section 7.1 |
| qwen_4_push/AGENTS_2026_12_12/QW5_MOVING_BRIDGE/FROZEN_CRITERIA.md | 314a6dc89e | the frozen H1-H6 and the H2 normalization correction |
| qwen_4_push/AGENTS_2026_12_12/QW5_MOVING_BRIDGE/QW5_Premises.lean | f19121a4d0 | `h3_sform`, `antitone_of_density`, `solution_to_infall`: the exact `hsigned` / `hforce` forms closed here |
| qwen_4_push/AGENTS_2026_12_11/QW4_MOVING_ACTION/QW4_SphAction.lean | f584195264 | `LdensS` (the derived moving density; the P sector transcribed and checked), `lock_iff`, `continuity_source_form` |
| qwen_4_push/AGENTS_2026_12_11/QW4_MOVING_ACTION/qw4_covariant_lift.py | f584195264 | the same density as `L`; B1 (ibp boundary term), B2 (charge current), B3 (lock), B5 (EL_P third order), B9b/B9c (dictionary, unpinned constant) |
| qwen_4_push/AGENTS_2026_12_11/QW4_MOVING_ACTION/REPORT.md | ecb6820c07 | section 7 item 1 (field-level EL open), item 2 (the P-elimination open), B5 |
| astra_63_push/THEORY.md | fbb4b0d5be | "The calculation": T1-T4 verbatim, `p = K P_r/a0`, `S_r = a_c + g = a0 p/(1-|p|) = -(K/mu^2) rho_r`, "no central polarization flux", W(p), F[C,Q] (D5) |
| astra_63_push/MOVING_CRITERIA.md | 1e140e2024 | the fixed-time slice density `u^2[b^2 h S + h^2/2 + b^2 x^2 (pD + x^2 W(p))]`, the P-direction, the golden sign test |
| astra_63_push/Moving.lean | d8af70267a | `w`, `H`, `P`, `L`, `force`, `equations`: the slice forms the bridge consumes (context only) |
| closure_2026_12_11/SRA1_static_reduction_from_action/VERDICT.md | 1897c6f44e | the static P-elimination (Legendre value, the law's function h); W(K|p|/B) |
| qwen_4_push/AGENTS_2026_12_11/QW4_CHART_DENSITY/REPORT.md | 189b35c0c3 | E1_src; the conserved-fluid `p_b`; `dPi/dA' = -p/A^3` (context only; not used in a theorem of this lane) |

## SHA-256 anchors before = after (qw5pe_anchors.out)

    b73251201ad7eae8a66d355ad510eb17b7a1d26f5af5ec9c8d1ec7d11df07ef0  QW4_SphAction.lean
    df31d49d023ba40a69f4107293939cebf93baa6b7250c3eff9cdfe6969a71a30  qw4_covariant_lift.py
    258010d2821ef87fa301a999444dfa98744bc78cee35295e5e336a1e625fb505  QW5_Premises.lean
    c452c1c8a52cf8d548adb5b56753dbb7fe453750feb3b68a0bf512d527a92c9e  THEORY.md
    b861b3395d9cd763eda06bdc8b68f7659bea8690828bffa29719b83d49845245  MOVING_CRITERIA.md

All five are read-only in this lane: the Lean module imports Mathlib only, so no record module is
compiled against and no record file is touched.

## Not read (named, so the boundary is explicit)

- astra_63_push/CLOSURE.md, CHAIN.md, MOVING_CRITERIA's implementation files beyond Moving.lean:
  not needed for the P-elimination and not cited in any theorem here.
- the QW5 lanes of this wave other than QW5_MOVING_BRIDGE: not read (their results are in
  WAVE5_STATUS.md only).
- No network source, no external data, no physical constant: every statement is in K, mu, a0, M,
  R. The two footings are named in the header and never used, never pooled.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
