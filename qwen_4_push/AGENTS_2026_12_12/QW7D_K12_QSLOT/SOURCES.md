# QW7D_K12_QSLOT · SOURCES (every record file read, with its pin)

Lane `qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT`, qwen_4_push wave 2026-12-12.
Information only: this lane adopts nothing and changes no gate word. kappa = 1/2, the share 5.41 and
L* are FITTED; footings are never pooled (canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2).

Every file below is READ-ONLY here. `qw7d_anchors.out` prints the sha256 of each at run time; the two
values quoted in brackets are the sha256 prefixes actually used by the run of record.

## The two-part fix spec (the lane's mandate)

| file | what was taken | pin |
|---|---|---|
| `qwen_4_push/glm_suggestions/06_POST_AUDIT_PATH.md` | §Event 1: the D1-fix (compute the member's own `k1 = 2a + e eta^2/(H_l Q0^2)`, `k2 = sigma_E/(8K)` from the record's constants, commit them as frozen data with residuals, then instantiate `symmetriser_exists_of_pos` at THOSE witnesses; kill if either <= 0) and the D2-fix (the S7 fact, identify `W'(p)`, re-solve with the Q variation enforced, re-run S2/S3a/S7, `MemberBalance` to 1e-9); §"the one novel move" names QW7D_QSLOT | `ad6de2fcbd` |

## The audit that found the two defects

| file | what was taken | pin |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW7_CERT_V2_AUDIT/REPORT.md` | the findings the fix answers: (D1) `k1 = k2 = 1`, `H = I`, record magnitudes in no code (`qw7cva_d1_scan.out`: `H_l` 0, `Q0` 0, `sigma_E` 0 occurrences); (D2) balance residual -1.00 (u = 0.5) to -34.68 (u = 22.0) on `cells[c|canonical].c`, `9 -> 13` premises | `c0fd093326` (QW7CVA_Content.lean), `5a665b3c36` (draft) |
| `qwen_4_push/AGENTS_2026_12_12/QW7_CERT_V2_AUDIT/QW7CVA_Content.lean` | `stationary_pointwise` and `identity3_implies_balance`: identity 3 of `StationaryMember` ⟺ `MemberBalance`, both directions; `balance_not_true` (`MemberBalance` has content). This lane's Lean re-derives the balance algebra from `Bsym`, it does not re-import the audit module | `c0fd093326` |
| `qwen_4_push/AGENTS_2026_12_12/QW7_CERT_V2_AUDIT/balance_check.py` + `qw7cva_balance_check.out` | the balance diagnostic on the member's own coefficients (the grid and the -1.00..-34.68 row); reproduced independently here on the member's own machinery (`qw7d_qslot.out` §"the frozen 1e-9 test") | — |
| `qwen_4_push/AGENTS_2026_12_12/QW7_CERT_V2_AUDIT/MasterGravityCertV2_at2324.lean` | the draft's `Bsym`, `MemberCharge`, `MemberBalance` — restated VERBATIM in `QW7D_QSLOT.lean` (the build script diffs the normalised text: identical) | `5a665b3c36` |
| `qwen_4_push/AGENTS_2026_12_12/QW7_CERT_V2_AUDIT/FROZEN_CRITERIA.md` | the audit protocol (the four gates) read for context only | — |

## The record's master (premises, counts, definitions)

| file | what was taken | pin |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/MasterGravityCert.lean` | `TheoryOfGravity.SymmetriserExists` and `TheoryOfGravity.StationaryMember`, restated VERBATIM (build-script diff: identical); `certified`'s 9 premises (3 fitted + `hLam hkappa hshare hC1Slice hSymmetriser hStationary`); the docstring that names `2a + e eta^2/(H_l Q0^2)` and `sigma_E/(8K)` as the record's magnitudes | `548773ee50` |
| `qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/REPORT.md`, `DEPARTURES.md` | the premise accounting (9) and the control C0 (26 axiom lines, all standard) | — |
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | house style, words, commit discipline, the Lean build pattern | — |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | this wave's termination line and the frozen-criteria-first rule | — |

## The symmetriser algebra and the constants (Part A)

| file | what was taken | pin |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/scripts/QW5_J_Form.lean` | `QW5JF.kinG` (the kinetic symbol `diag(-(2a + e eta^2/(H_l Q0^2)), 0, 0, -sigma_E/(8K))`), `QW5JF.Hred_posDef`, `QW5JF.Hred_mul_Gred`, and the committed numbers `kinG_Sstar = diag(-1,0,0,-1/8)`, `kinG_A4corner = diag(-4,0,0,-1/8)`; COMPILED FROM SOURCE in this lane's build (26.2 s, exit 0, 0 errors, 0 sorry) | `155aee1718` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/qw5jf_form.py` | the constants, PARSED (not imported) as an AST with `F = fractions.Fraction`: `SSTAR` L53 (`a=1/2, Hl=2, Ht=1, gam=2, P0=7/10, A0=0, Q0=4/5`), `A4W` L54 (`a=2, Hl=1/2, gam=1/2, P0=7/10, A0=3/10, Q0=5/4`), `GRID` L56, `ETAS` L63 (`10, 100, 1000, 10000`), and `par()` L73 (`SYM["sE"]: sp.Integer(1)`, `SYM["K"]: sp.Integer(1)`) | `e347bd520a` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/qw5jf_form.json` | the record's own printed `S3` magnitudes: `S*.k1 = "1"`, `A4corner.k1 = "4"`, `k2 = "sigma_E/(8*K)"` — the control the exact rationals reproduce (deviation 0) | `dc545f3237` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/FROZEN_CRITERIA.md` | L171-L173: the frozen repair grid `e in {0, 1.96e-8, 0.05, 0.2}` (0.05 and 0.2 the graded values; `e = 0` the un-repaired action of the printed S3 numbers) | `953d51fa7f` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/REPORT.md` | §1: the class-J repair definition and `e = eps H_l in {0.05, 0.2}`; §4.3 the S* state `(a, H_l, gamma, P0, A0, Q0) = (2, 1/2, 1/2, 7/10, 3/10, 5/4)` read for convention only | — |

## The carrier member (Part B)

| file | what was taken | pin |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY/FROZEN_CRITERIA.md` | L9-L14: `F[C,Q] = Int[(C_u)^2/(2 eta^2 u^2) + u^2 W(p)]du`, `W(p) = -|p| - log(1-|p|)`, `W' = p/(1-|p|)`, `W'' = 1/(1-|p|)^2`; L67-L78: the slots `(V1)-(V8)`, `T = 1+Q`, `a_c/a0 = p/(1-|p|) - T/u^2`; L151-L154: S7 and its gate `max|W'(p)| > 1e-9` | `37529acb1d` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY/QW5CS_RES.out` | S2 (`max|R4|` 1.155e-14 / 9.659e-15 / 9.770e-15 / 9.548e-15), S3a (2.842e-14), S7 (`1.489777e-03`, `1.542352e-03`, `1.434443e-03`, `1.303125e-03`, `1.334638e-03`, `1.272176e-03`) — the B1 reproduction targets, quoted as printed | `63535e9118` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY/QW5_CARRIER_STATIONARY_results.json` | the member's own coefficients `cells[<cell>].c` (degree-7 inner carrier), `eta` (1.812092044242 canonical, 1.648372800 alt), `Q(u_m)`, and the full-precision `S2/S3/S6/S7` values used as controls | `1e11db093e` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY/scripts/qw5cs_common.py` | `build_member`, `Member.C/Cu/Cuu_member/Qin/p/R4/Wp/Wpp` — IMPORTED READ-ONLY to rebuild the six members; no file is written outside this lane; the construction is QW5_INNER_MATCH's frozen algorithm | `c43d490323` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_INNER_MATCH/` | the member's stored values (via `qw5cs_common.STORED`, control only — no number of this lane depends on it) | — |
| `astra_63_push/THEORY.md`, `astra_63_push/compensated_results.json`, `astra_63_push/compensated.json`, `closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/{rgk1_layout_eval.py,rgk1_layout.npz}` | the record's split, `W`, the fixed-`Q` statement, the charge/shell tables and the committed node machinery — used only THROUGH `qw5cs_common.py`, unchanged | — |

## The AG1 structural comparison (Part B, B2)

| file | what was taken | pin |
|---|---|---|
| `argon_push/AG1_g081_mode_adjudication/FROZEN_CRITERIA.md` | L14-L17 and L36: "omits the standard force of the perturbed density in the equilibrium field, `-delta_rho * dPhi0/dr`" — the omitted-term finding the Q-slot is compared to (omission CLASS, not the same term); L76: the MUTATE M2 that deletes it | `699bafcb` |
| `argon_push/AG1_g081_mode_adjudication/ag1_adjudicate.out` | the ADJUDICATION line: G081's `[SELF-CONSISTENT]` mode machinery and V2/V3 verdicts invalid as committed because that term was dropped; the double homology zero mode killed | — |

## What this lane did NOT read or use

No network. No file outside the list above is read; no file is edited outside this lane folder. The
footing values enter only through the record's own a0 per cell (never pooled, never averaged). No
survey data, no fitted score, no gate word.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
