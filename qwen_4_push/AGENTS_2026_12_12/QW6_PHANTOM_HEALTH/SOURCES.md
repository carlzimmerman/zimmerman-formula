# QW6_PHANTOM_HEALTH — SOURCES

Every record file this lane read, with the commit that last touched it on `main`, and what was taken from it.
Read-only throughout: no record file was edited (the build's 14 anchor SHA-256s are unchanged,
`qw6_anchors.out`). Pins are `git log -1 --format=%h -- <path>` at run time.

## The rule and the background under test

| file | pin | what the lane took |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | the wave's house style, the termination line, the build-from-source discipline, "a negative result is a deliverable", MKV1's `mu = 198/Mpc` benchmark, the footings (never pooled) |
| `qwen_4_push/instructions_from_claude/01_OPEN_QUESTIONS.md` | `a0747f88ae` | §E1 step 1 (the frozen kill gate: "w < -1 means a negative effective sound speed ... show in Lean or closed form what cuts it off at a finite scale ... If nothing cuts it off, stop and report NO-GO for this rule") and the STEER of 2026-12-12 naming the GLM phantom-fossil rule |
| `qwen_4_push/glm_suggestions/02_BREAKTHROUGH_PHANTOM_FOSSIL.md` | **none — untracked** (`git status`: `?? qwen_4_push/glm_suggestions/`) | the rule as written: "for w < -1 the effective sound speed is negative — a scale-free gravitational instability ... the scalar's density POOLS in massive wells"; the growth/fossil epochs; the claim that the amplitude is set by the well-depth history. **No commit pin exists**: the suggestion folder is not committed in the working tree this lane ran on |
| `qwen_4_push/glm_suggestions/01_CLOSURE_STEPS.md` | **none — untracked** | S8 ("the DE field IS the second field"), the second-scalar class the rule lives in |
| `qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/REPORT.md` | `e2cdbab8de` | `w_DE(z)`: `w(0) = -0.95473`, `w(3) = -2.04792`, crossing `z = 0.630542` (A1) / `0.743323` (A2); `rho_DE(z)`; §11 item 5 ("a QCD-DE perturbation sector is absent by construction"); F8 ("the z >~ 1 shape is an ansatz, not a computation") |
| `qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/FROZEN_CRITERIA.md` | `5f9dc38863` | the join's frozen thresholds and arms (not reused as this lane's thresholds; quoted for the arm definitions) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/qcd_de_join.py` | `e2cdbab8de` | **imported read-only as the lane's background engine**: `Model` (`h`, `h_prime`, `w`, `w_A`, `beta`, `rho_de`), `crossing_scan`, the constants `H0_KMS = 67.74`, `C_SI`, `MPC_M`, `H0_SI` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/qcd_de_join_results.json` | `e2cdbab8de` | the committed `w` values and crossings, reproduced by control C3 (`|dev| = 0.0e+00`) |

## The record's perturbation equation and its health conditions

| file | pin | what the lane took |
|---|---|---|
| `fable_independent_2026/lean_2026/DRV1/Scalar.lean` | `87d1a22274` | **the perturbation equation**: `km1M`; `reduced_scalar` (`A = (8+12eps)/eps`, `B = 4(2-alpha)/alpha`, `c_s^2 = B/A`); `scalar_healthy` (the health hypotheses `0 < eps`, `0 < alpha < 2` and the conclusion `0 < c_s^2`); `ghost_if_eps_neg` (`-2/3 < eps < 0` gives `A < 0`); `dispersion_is_det`. Imported by `QW6PhantomHealth.lean`; `record_health_pos_cs2` discharges its conclusion directly |
| `fable_independent_2026/lean_2026/ELV1/Morawetz4.lean` | `bfc559f1e2` | `km1_energy_conserved` — **`A psi_tt = B Laplacian psi`** with energy `(1/2)(A psi_t^2 + B|grad psi|^2)`; `morawetz_neon_bulk` (its `A, B > 0` side conditions are the record's no-growing-mode hypothesis) |
| `fable_independent_2026/lean_2026/ELV1/Wave4.lean` | `bfc559f1e2` | `morawetz_identity`, `energy_identity` — the pointwise identities the above rest on (read, not re-derived) |
| `fable_independent_2026/lean_2026/ELV1/FRW.lean` | `45894e52a1` | **the background convention**: `p = w rho`, `rho' + 3H(rho+p) = 0` as a conclusion of `nabla_mu T^{mu nu} = 0`; `lambda_rho_const` (the `w = -1` case: constant density — the marginal control's fluid statement) |
| `closure_2026_12_10/DRV1_derivation_spine/SPINE.md` | `d1ed594f3e` | the S14b row's own summary ("the Minkowski scalar sector: ... `A omega^2 - B k^2` with `A = (8 + 12 eps)/eps > 0` (no ghost) and `B = 4 (2 - alpha)/alpha > 0` (no gradient instability) ... `c_s^2 = eps(2-alpha)/(alpha(2+3eps)) > 0`") and the G8 row ("health H1-H3") |
| `closure_2026_12_08/FRZ1_record_freeze/FREEZE.md` | `5d43415f65` | G8's word and its deciding lanes (`G8a`, `G8b` with limits L1-L5, `G8c`), so that "S14b/G8 health intact" is the record's own condition and not this lane's invention |
| `qwen_4_push/AGENTS_2026_12_11/QW4_HEALTH_CONST/REPORT.md` | `df14a818f8` | the prior lane on `scalar_healthy` at the action's constants (open question B5): its C-I anchor `A(1,1)=20, B(1)=4, c_s^2=1/5` (reproduced as C4 here) and its statement that the action's own constants sit at `eps = c2 = 0`, `alpha = c14 = 0` — the singular boundary. This lane does **not** re-open that question; it uses the record's health band as frozen |
| `closure_2026_12_10/PNX1_pn_from_action/RESULT.md` | `3ec8c86939` | **the action**, quoted verbatim: `sqrt(-g){ [R - 2 Lambda + 2 mu_K^2 (Q-1)^2]/(4K) + P.A - W(K|P|) - gamma_L F(Pi) + lambda n.P } + L_m` (form (A), QX17 `RESULT.md:21`), and the `Lap U + mu_K^2 U = -4 pi rho` Helmholtz reading that makes `mu_K` the record's own mass scale (used in candidate (a)) |

## Read for context (no number of theirs is used)

| file | pin | use |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE/REPORT.md` | `109eb835dd` | S14b's 3-D form-domain state (O1/O2), so the lane's S14b references are the record's, not a reconstruction |
| `qwen_4_push/AGENTS_2026_12_12/QW5_G8_SHAPE/REPORT.md` | `1f9dcb7b8f` | G8's operational components (`G8a = bkey_kinetic_ok`, `G8b(i) = h' >= 0`, `G8c = switch_ok`, SFR1 stability): context for what "health" means at the galaxy scale. It is **not** the scalar-perturbation health this lane grades; the two senses are kept apart |

## Not read

No data file (SLACS, X-COP, G13a, KiDS, SPARC) was opened: the lane's verdict is a pre-registered hard stop and
grades no data. No network was used. No file outside this lane's folder was written.

---

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
