# QW8_SYNTHESIS — REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW8_SYNTHESIS`, qwen_4_push wave 2026-12-12. Criteria
`FROZEN_CRITERIA.md`, committed ALONE first (`9a444b4ca2`, one file, private `GIT_INDEX_FILE` seeded
from `HEAD`), not edited after the run. Information only: **this lane adopts nothing and changes no
gate word.** kappa = 1/2, the share 5.41 and L* are FITTED. Footings never pooled (canonical
`9.3603e-11`, alt `1.1312e-10`, every footing number printed per footing).

## 1. The word

**SYNTHESIZED (9 breaks)** — 8 BROKEN, 1 POSTULATE. Computed from the frozen break register by
`scripts/qw8syn_assemble.py`, re-derived independently by `scripts/qw8syn_check.py`
(`QW8SYN CHECK OK — WORD: SYNTHESIZED (9 breaks)`).

The eight links assemble: every one has a statement, a symbolic derivation, a provenance file with a
commit pin, a check number and a status. The breaks are named, counted and evidenced; one frozen
candidate (K10, the printed action's shell sign) is shown to be a record-text defect repaired by a
disclosed reading and is **not** counted.

## 2. The links

| link | object | status | checks | breaks |
|---|---|---|---|---|
| L1 | the action and its EL | DERIVED | S1 S2 S3 | K1 |
| L2 | the carrier field equation | DERIVED (1D) | S4 S5 S6 | K2 |
| L3 | the law (rest state) | DERIVED | S7 S8 S9 S9b | K4 |
| L4 | a0: scaling and coefficient | **POSTULATE** | S10 S11 S12 | K3 |
| L5 | the lensing / EFE tensor | DERIVED (scope) | S13a S13b (**S13c FAIL**) | K5 |
| L6 | the empirical map | **BROKEN** | S14a S14b S14c | K6 K7 K8 |
| L7 | the certificate | DERIVED (conditional) | S15 S15b | K9 |
| L8 | the open breaks | REGISTER | — | 9 confirmed of 10 |

## 3. The checks, every number

`python3 -B scripts/qw8syn_chain.py` → **17/18 PASS** (one intended FAIL, S13c);
`python3 -B scripts/qw8syn_empirical.py` → **3/3 PASS**.

| id | assertion | measured | word |
|---|---|---|---|
| S1 | `W′ = p/(1−\|p\|)`, `W″ = 1/(1−\|p\|)²`, both branches | residuals `0 0 0 0` | PASS |
| S2 | EL(C) ⟺ `C_xx − 2C_x/x + η²(Q−C)/(1−\|p\|) = 0`, both branches | residuals `0 0 0` | PASS |
| S3 | `a_c/a0 = W′(p) − (1+Q)/u²` on QW7D's six cells | worst rel dev **3.44e-4** (line 5e-4; D1) | PASS |
| S4 | `B = u²p/(1−\|p\|) ⟹ p = B/(u²+\|B\|)`; any C gives R4 ≡ 0 | residuals `0 0 0` | PASS |
| S5 | second variation `∫[k_u²/(η²u²) + W″k²/u²]`, `W″ ≥ 1` | residuals `0 0` | PASS |
| S6 | U3: lift `= C_ss/(η²s²)`, deficit `−2C_s/(η²s³)`, non-local flux exact | `0`, `−2C_s/(η²s³)`, `0` | PASS |
| S7 | rest-state chain, n = 1 Form B, n = 2 quadratic, n = 2 not canonical | `0 0 0 0 0 0`; defect `1−√2` | PASS |
| S8 | PAPER49 `ν(1e-4 a0) = 100.50125`; `Σ_max = 213.75/106.88` | `100.50124999`; `213.7527/106.8764` | PASS |
| S9 | three distinct laws at y=1; SPARC formula is Form B | `1.618034 / 1.414214 / 0.618034`; `0 0` | PASS |
| S9b | `a2_IL(n) = (n²−5n+5)/4`: `+1/4` at n=1, `−1/4` at n=2, root 1.381966 | exact | PASS |
| S10 | exponent nullspace dim 1, generator (1/2,1/2,1,−1) | dim 1; `Mv = [0,0,0]` | PASS |
| S11 | `κ = qZ/2`; census; count = 1/2; closest; `q_req` | `Z = 5.788810036`; **0** of 5; 7.868 %; `0.172747074736` | PASS |
| S12 | balance: deep limit, `q = 2`, law identity, `μ_du = ν_2` | residuals `0 0 0 0 0 0` | PASS |
| S13a | `L0 = 1/(1+x)`; `A_ij = μ_e(δ_ij + L0 ĝ_iĝ_j)` | `0`; matrix `[[0,0],[0,0]]` | PASS |
| S13b | tensor entries reproduce | `1.526316 / 1.316167`; `1.636057 / 1.388298` (print 1.388296) | PASS |
| **S13c** | the report's composite `γ_v = 1.174696/1.209105` from the record's tensor | closest **2.7e-3 / 3.7e-3**; implied weight 0.5460/0.5350 | **FAIL** |
| S14a | SPARC law arm rerun (175 galaxies, 3391 rows) | `0.0540875198` (diff **+4.6e-8**); `0.0537179494` (diff **−2.3e-8**); `a0* = 1.0475e-10`, `Smin = 0.053464` | PASS |
| S14b | SLACS identity + map/ceiling arithmetic | identity `60.5714 %` (diff 7.1e-4); map `55.2x/27.1x`; ceiling `1.0260/1.0144` | PASS |
| S14c | G13a Z and MW K_z arithmetic | Z `2.204x/2.204x`; K_z `9.25/10.81`; carrier `1.04/1.47` errors | PASS |
| S15 | certificate 25 conjuncts, 9 premises; K12 values | `25/25`, `9/9`, `k1=1 k2=1/8 H=diag(1,8)≠1` | PASS |
| S15b | `p = 0` + MemberBalance ⟹ `C = −1`, `T = 0` | residual `0`; void exact | PASS |

The one failed line is a **deliverable**: the record's headline wide-binary composite is not
reproduced from the record's own tensor, and the lane's committed script prints `gamma_v_inf =
0.00000` and `MIXED`. It is reported with both values (DEPARTURES D2) and it is the evidence for K5.

## 4. The break register (9 confirmed, 1 not a break)

| # | link | type | the break |
|---|---|---|---|
| K1 | L1/L2 | BROKEN | the Q-slot is one-sided (`max\|W′\| = 1.27e-3..1.54e-3` vs a 1e-9 gate) and the balance is unsatisfiable on the class (`C = Q = −1`, `T = 0` the only exact solution) |
| K2 | L2 | BROKEN | no local 3D carrier equation: the deficit is `−2C_s/(η²s³)`, the exact flux is non-local |
| K3 | L4 | **POSTULATE** | `κ = 1/2` is not derivable: the balance gives `q = 2`, `κ = Z = 5.788810036`; 0 of 5 constructions give 1/2; GF1's `n = 2` is OPEN |
| K4 | L3/L4 | BROKEN | the law-form fork: certified n = 1 vs standing/mechanism n = 2, and a2 excludes n = 2 |
| K5 | L5 | BROKEN | the wide-binary window fails V4 at 17.2 %/16.9 %; the composite `γ_v` is report-only |
| K6 | L6 | BROKEN | clusters: `G13a Z = 2.204x`; every cure dead |
| K7 | L6 | BROKEN | MW: `K_z = 9.25/10.81` errors; the carrier breaks G12; `\|p\| ≥ 1` inside 2.267 kpc |
| K8 | L6 | BROKEN | SLACS: the direct map is 55.2x/27.1x short; the ceiling is 0.79/0.44 points below the line |
| K9 | L7 | BROKEN | the certificate's `hStationary` is dead on the class, `hC1Slice` OPEN, and no conjunct is the law/a0/tensor |
| K10 | L1 | NOT-A-BREAK | the printed shell bracket is the energy integrand, not the Lagrangian; repaired by a disclosed reading; the C-slot EL does not involve it |

## 5. Twins and controls

`python3 -B scripts/qw8syn_twins.py T1..T6` — **6/6 twins fail on content** (each exits 1 with the
record's own counter-value): T1 Form B = n=2 (1.618034 vs 1.414214); T2 a census entry = 1/2 (0 of 5);
T3 the balance gives κ = 1/2 (it gives 5.788810036); T4 the carrier equation is local
(`−2C_s/(η²s³) ≠ 0`); T5 the record's member satisfies the balance (residuals `+3.65 .. +3.99`);
T6 `hStationary` has a witness (`1−|p| = 0` at `u = 3.16e-5` under the record's own cap).
`C1..C5` — **5/5 controls pass**: the six-cell table (3.44e-4); PAPER49 (100.50124999; 213.7527/106.8764);
the tensor entries; `Z = 5.788810036466141` and `cH_f/Z = 9.362375e-11` (rel 2.22e-4 to the record);
the certificate parse (25/9).

**No twin passed. No kill fired.** The frozen kill conditions (§7 of the criteria: a passing twin =
the criteria were wrong) did not fire.

## 6. Hypotheses actually used

- The action, `F[C,Q]`, `W`, `W′`, `W″`, the fixed-`Q` Dirichlet statement and the second variation:
  `astra_63_push/THEORY.md` @ `fbb4b0d5be`; read through `QW5_ACTION_TERM/REPORT.md` @ `a889e7715b`
  (the attractive-potential reading, D1 there) and `QW5_J_FORM` @ `84104fe09a`.
- The carrier's exact flux, the inverse, the six members and the residual ladder:
  `QW5_CARRIER_STATIONARY/REPORT.md` @ `29de2a82b8`; U1/U3: `QW7D_G16_SHAPE/REPORT.md` @ `d53cca508a`.
- The rest state and the capacity family: `argon_push/AG4_law_from_action` @ `f111b2d8d6`
  (`ag4_derive.out` G1-G3, Lean T1-T9b 12/12).
- The coefficient census, the dS-Unruh balance and the a2 bracket: `QW8_LAMBDA_A0/REPORT.md` @
  `233d8e5932`; the one-integer bridge: `deepseek_push/GF1_germ_flip` @ `f99dadac6a`; the SIS
  closure: `deepseek_push/GF2_closure_half` @ `5b173a046b`.
- The EFE tensor, V3 and V4: `QW7D_EFE_BINARY/REPORT.md` and `qw7d_efe_binary.out` @ `1c6365a08e`.
- The empirical arms: `QW7_RAR_EVIDENCE` @ `2824c23764`; `QW6_SLACS_SERSIC_IMF` @ `d58edb4018`;
  `QW7_G10C_IMF_CEILING` @ `f67404c5e3`; `QW5_LENS_Q2` @ `254b868860`; `QW5_CLUSTER_U_DYN` @
  `2589cd6c97`; `QW6_CLUSTER_FILAMENT_WHIM` @ `df7c2ea01c`; `QW7_TWOFLUID_BOGOLIUBOV` @ `329390364f`;
  `QW7_HYDROSTATIC_FLUID` @ `1f658eaef7`; `QW6_G16_AXI2D` @ `49108971f7`.
- The certificate: `QW6_MASTER_CERT/MasterGravityCert.lean` @ `86b1dc83d7`; the K12 discharge:
  `QW7D_K12_QSLOT/QW7D_K12.lean` @ `859575a2db`.
- The state page: `FINAL_CLOSURE_2026_12_12.md` §29 @ `92388c6995` (read from the worktree, which has
  uncommitted sibling edits — D6).

## 7. What this lane does not claim

- **It does not claim the chain is one formal implication from the action to the certificate.** L7's
  certificate is a conditional over components that do not include L3's law, L4's coefficient or L5's
  tensor.
- **It does not re-derive the EFE tensor's `√(1+L0)` symbolically.** The exact linearized operator is
  derived [S13a]; the two eigenvalues are the record's own analytic entries, validated by V3 against
  the full nonlinear PDE at 0.46-0.80 %. The word at that link is `DERIVED (scope)`.
- **It does not re-run a single record lane.** It reads committed files, re-implements one convention
  (SPARC/QX8, D9) and reproduces record numbers from record inputs.
- **It does not decide the law-form fork** (K4). Which n the theory carries — and therefore whether κ
  is derived (n = 2, κ = Z) or postulated (n = 1, κ = 1/2) — is the owner's decision, not a proof step.
- **It changes no gate word, adopts nothing, pools no footing, and asserts nothing about nature.**

## 8. Remaining open steps, named (for the next wave)

1. **The law-form decision (K4/K3).** State which law the theory carries (n = 1 with κ = 1/2 inserted,
   or n = 2 with κ = Z derived) and propagate it to the empirical arm. Until then L3 and L4 cannot be
   composed without a fork.
2. **A converged two-body angular solve (K5).** The fine leg needs the frozen `LMAX = 48, MMAX = 8` at
   `Ntheta = 96, Nphi = 32` plus a third leg to demonstrate an order; and the composite `γ_v` needs a
   committed script that produces the number it prints.
3. **The `γ_v` composition itself.** Derive `B_par`, `B_perp` and the `R_avg` weighting from the
   operator instead of citing them; the implied weight 0.535-0.546 is an unexplained number today.
4. **The stationary member (K1).** One of the two must change: the record's `C(0) = 0` Dirichlet class
   or the balance identity. The lane that does it must also say whether the `T = 0` void is a
   physical state.
5. **The 3D carrier (K2, G16).** A 3D action whose spherical reduction is exactly (N5), or a scoped
   no-go for the off-plane continuation.
6. **The mass rows (K6-K8).** A mechanism that moves dark mass inward, not outward; every fluid cure is
   dead, so the next attempt must be a carrier/charge-sector mechanism with the four cluster keys
   holding simultaneously.
7. **The certificate's premises (K9).** Wire `QW7D.symmetriser_record` into `certifiedV2` (9 → 8), and
   either discharge `hC1Slice` or state the class on which `hStationary` has a witness.

## 9. Files and rerun recipe

`FROZEN_CRITERIA.md`, `SYNTHESIS.md`, `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`;
`scripts/qw8syn_chain.py`, `scripts/qw8syn_empirical.py`, `scripts/qw8syn_twins.py`,
`scripts/qw8syn_assemble.py`, `scripts/qw8syn_check.py`;
`qw8syn_chain.out`, `qw8syn_chain_results.json`, `qw8syn_empirical.out`,
`qw8syn_empirical_results.json`, `qw8syn_assemble.out`, `QW8_SYNTHESIS_results.json`;
`twins/run_twins.sh` + `twins/twins.out`. `_scratch/` is untracked and never committed.

    python3 -B scripts/qw8syn_chain.py          # ~2 s, 18 checks
    python3 -B scripts/qw8syn_empirical.py      # ~3 s, 175 galaxies, 3391 rows
    bash twins/run_twins.sh                      # 6 twins (exit 1 each) + 5 controls (exit 0)
    python3 -B scripts/qw8syn_assemble.py        # the links + the register + the word
    python3 -B scripts/qw8syn_check.py           # re-derives the word; QW8SYN CHECK OK

Instruments: Python 3.13.9, sympy 1.13.1, numpy 1.26.4; no network; one process at a time.
Wall times as printed above; Python peak RSS was **not** instrumented in this lane (stated plainly
rather than estimated). No Lean was rebuilt: the certificate claim is a text audit of committed Lean
plus the record's own builds (9 -> 8, 25 conjuncts, 9 premises), cited not re-run.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
