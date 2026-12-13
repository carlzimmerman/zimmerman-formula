# QW5_CHAIN5 · SOURCES

Lane QW5_CHAIN5, qwen_4_push wave 2026-12-12. Every record file read for this lane, with its
commit pin (`git log -1 --format=%h -- <path>`), and what it was used for. Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

## Dispatch and wave

| file | pin | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | 393f0a9049 | the shared wave brief (house style, commit discipline, Lean rules) |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | 6dfecff195 | the CHAIN5 dispatch line |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | 7afe927836 | the wave-5 status, the CHAIN5 closure front, the standing physics |

## The frozen statement and its provenance

| file | pin | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_CERT_MOTION/REPORT.md` | 73e6cb7388 | section 5: the exact signature of `LocalMovingContinuation`, the nonvacuity sentence, H2a/H2b/H3 residuals, the tau = 0 motion (V = -Q_tau/Q_u, j = NV, dQ/dtau = 4 pi U^2 N Udot for every Udot with J0 = 0, J = 0 exactly) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CERT_MOTION/QW5CertMotion.lean` | c14d29ab66 | the printed `def LocalMovingContinuation` transcribed verbatim into `LocalMovingContinuationPrinted` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CERT_MOTION/FROZEN_CRITERIA.md` | ce8ee48cb2 | the shape of a criteria-first commit this lane copies |

## The moving system and the certificate

| file | pin | used for |
|---|---|---|
| `astra_63_push/THEORY.md` | fbb4b0d5be | M1-M4, the signed law `p = (Q-C)/x^2`, the force law, `C_rr - 2C_r/r = -mu^2 (Q-C)/(1-|p|)`, `K = 4 pi G`, the F[C,Q] action |
| `astra_63_push/CLOSURE.md` | 6d19b7f2a9 | step 5 (the same obligation) |
| `astra_63_push/Bridge.lean` | a1c1173e52 | `Astra63.Bridge.spherical` / `.fromRadial` / `.frozen` — consumed exactly as handed off; its H2 normalisation `p x^2 (1-s)^2 = Q-C` |
| `astra_63_push/Unheld.lean` | fbb4b0d5be | compiled from source for the certificate composition (its axioms audited) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_MOVING_BRIDGE/REPORT.md` | 53986bb702 | the H1-H6 provenance typology (CLASS-REGULARITY / DERIVED-SLICE / NAMED-OBLIGATION / FREE-DATA), the J convention, the `|p|<1` cap |
| `qwen_4_push/AGENTS_2026_12_12/QW5_MOVING_BRIDGE/QW5_Premises.lean` | f19121a4d0 | `h3_sform` (the s-form H3 derivation the lane's A5 mirrors), `h2_exclusive` (the H2 normalisation) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_P_ELIM/REPORT.md` | 475a76640d | the signed law + force law reduction at jet level, `K = a0^2` free normalisation, P-elimination provenance |
| `qwen_4_push/AGENTS_2026_12_12/QW5_P_ELIM/QW5_P_ELIM.lean` | 475a76640d | the signed/force-law signatures consumed as hypotheses (not re-proved) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_NONHELD/REPORT.md` | 9db154b619 | the member: the six cells, the `P != 0` slice, the annulus `[0.12 x_ta, 3.5 x_ta]`, `mu = 198/Mpc` |

## Toolchain

| file | pin | used for |
|---|---|---|
| `fable_independent_2026/lean_2026/lake-manifest.json` | 358768f02a | Mathlib revision 85e3a25e006c35636f0e53b0e9296caca2685bc0, toolchain `v4.34.0-rc2` |

Lean binary: 4.34.0-rc2, commit 6a10ac8c22beadecabdbb0919c2b50214762f91d. Mathlib: 85e3a25e006c
(pinned by the record's manifest, compiled before this lane and used through `lake env`, never
rebuilt). The record's own lake build folder is OFF `LEAN_PATH` in every build of this lane
(`qw5c5_lean.out`).

## What this lane did NOT read

No closure_2026_* file, no DRV1/ELV1 file, no other lane's build output; no network. The member's
numeric tables are cited read-only from QW5_CERT_MOTION's report and are not recomputed here.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
