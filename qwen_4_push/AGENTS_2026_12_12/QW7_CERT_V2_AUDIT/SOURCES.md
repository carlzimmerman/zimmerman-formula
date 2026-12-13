# QW7_CERT_V2_AUDIT — SOURCES

Lane `qwen_4_push/AGENTS_2026_12_12/QW7_CERT_V2_AUDIT`, qwen_4_push wave 2026-12-12.
Every source below is read from the repository working tree; no network is used.

---

## 1. The audit object (the draft)

| item | value |
|---|---|
| path | `qwen_4_push/glm_suggestions/QW7B_GLM_CERT_V2/MasterGravityCertV2.lean` |
| sha256 | `9191407acb12674e3bde35f2dda7e8a6d1ad04eb7d120a474799841323446fef` |
| bytes | 10040 |
| mtime | 2026-12-12 23:15 |
| lane copy | `qwen_4_push/AGENTS_2026_12_12/QW7_CERT_V2_AUDIT/MasterGravityCertV2.lean` (byte-identical, `cmp` clean) |

The draft **changed during the audit window**: the version read at 23:12 was 9503 bytes with the
`intro u hu`-before-split proof and `certifiedV2` using `stationaryMember_of_balance`; the version of
23:15 (the audit object of record) is 10040 bytes with `stationaryMember_pointwise` + `And.intro`
projections and `certifiedV2` taking `hStat` as a premise; a third version of 23:24 is 20735 bytes
and is audited as a currency check. The 9503- and 10040-byte versions fail to build; see
`DEPARTURES.md` D1/D13. The audit of record stands on the 10040-byte hash above, which is the file in
the lane as `MasterGravityCertV2.lean`.

| later version | value |
|---|---|
| path | same file, 23:24 |
| sha256 | `5a665b3c3664280d312f115c1a50360d7daab4dd10397dcf63939e270f78e2b5` |
| bytes | 20735 |
| lane copy | `MasterGravityCertV2_at2324.lean` (byte-identical) |
| audit | `currency_check.py` → `qw7cva_currency.out` (build exit 0; 30/30 standard axioms; 13 premises; 27 conjuncts) |

The draft's own shipped capture (input material, not evidence):
`qwen_4_push/glm_suggestions/QW7B_GLM_CERT_V2/qw7bv2_build.out` and
`QW7B_GLM_CERT_V2_results.json` — `ok: false`, `MasterGravityCertV2 exit 1`, and its own
`#print axioms` lines carrying `sorryAx`. Re-derived from source in this lane.

## 2. The baseline (control C0)

| item | value |
|---|---|
| path | `qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/MasterGravityCert.lean` |
| sha256 | `548773ee50601678b66c618a715d7ef1c95fa674475a065197657743cc123541` |
| theorem | `TheoryOfGravity.certified` — 25 conjuncts, 9 premises |
| its build script | `qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/build_qw6mc.py` (the `LEAN_PATH` recipe reused here) |
| its captures | `qw6mc_build.out`, `qw6mc_axioms.out`, `qw6mc_hypotheses.out`, `qw6mc_statements.out`, `qw6mc_fullsource.out` |
| its report | `REPORT.md`, `DEPARTURES.md`, `FROZEN_CRITERIA.md` (house style) |

`MasterGravityCert.lean` is the file the draft imports; its SHA-256 is checked in the lane's
`qw7cva_anchors.out` and its printed hypothesis list is reproduced by control C0.

## 3. The record modules the two discharges rest on

| module | theorem | statement used |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/scripts/QW5_J_Form.lean` | `QW5JF.Hred_posDef` | `0 < k1 → 0 < k2 → x ≠ 0 → 0 < x ⬝ᵥ (diagonal ![1/k1, 1/k2]).mulVec x` over `ℚ` |
| same | `QW5JF.Hred_mul_Gred` | `diagonal ![1/k1,1/k2] * diagonal ![-k1,-k2] = -1` |
| same | `QW5JF.no_definite_symmetriser_functional` | the full 4×4 symbol admits no definite symmetriser |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY/QW5CarrierStationary.lean` | `QW5CarrierStationary.residual_zero` | the member's inner residual is zero under the carrier-first inversion |
| same | `QW5CarrierStationary.inv_lt_one` | `|B/(u²+|B|)| < 1` for every finite `B`, `u ≠ 0` |
| same | `QW5CarrierStationary.inv_ratio` | `u² (B/(u²+|B|))/(1-|B|/(u²+|B|)) = B` |
| same | `QW5CarrierStationary.inv_den` | `1 - |B|/(u²+|B|) = u²/(u²+|B|)` |
| `QW5_CARRIER_STATIONARY/QW5CS_RES.out` | S1–S8 | the numeric member's residuals and thresholds (quoted in `REPORT.md` §4) |
| `QW5_CARRIER_STATIONARY/QW5_CARRIER_STATIONARY_results.json` | `cells['c|canonical'].c` | the member's inner carrier coefficients `c0..c7`, used for the balance test |

The record's charge construction is `QofC` in
`qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY/scripts/qw5cs_common.py:117`:
"the carrier-first inverse: Q = C + u^2 p, p = B/(u^2+|B|), B = (2C_u/u - C_uu)/eta^2" — the same
object as the draft's `MemberCharge`.

Prior lane knowledge, re-derived here rather than relied on: commit `912ff6c7d7`
(`QW7_SYM_PREMISE_AUDIT`) reports the premise `SymmetriserExists` empty with `k1 = k2 = 1`,
`H = identity`; this lane's `QW7CVA.symmetriser_exists_is_unit` proves the same `rfl` fact for the
draft's own term.

## 4. Toolchain

- Lean `4.34.0-rc2` (commit `6a10ac8c22beadecabdbb0919c2b50214762f91d`, arm64-apple-darwin24.6.0).
- Mathlib revision `85e3a25e006c35636f0e53b0e9296caca2685bc0` (`fable_independent_2026/lean_2026/lake-manifest.json`).
- One `LEAN_PATH` outside the repository; the record's own `lean_2026/.lake/build` folder is off it.
- Every module of the closure is compiled from its own source in this lane; no olean is copied in.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
