# QW8_SYNTHESIS — SOURCES

Every record file this lane read, with the commit pin that last touched it (`git log -1 --format=%h --
<path>` at the time of reading, HEAD `9a444b4ca2` + sibling commits). Paths are repo-relative. Several
pins are **shared sweep commits** (a wave commit that carried many lanes at once); that is a property
of the record, not of this lane. Read-only throughout: no record file, sibling lane, lakefile or index
was edited.

## 1. The house rules and the state page

| file | pin | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | `393f0a9049` | the shared brief: where the lane writes, the standing physics, the doors closed, the termination line |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5.md` | `6dfecff195` | this wave's rules and termination line |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | `939194d20c` | the 81-lane board: the numbers cited for the cluster, MW, SLACS, K12 and EFE lanes |
| `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md` §29 | `92388c6995` | **the state page**: proved / derived / negative / data; read from the worktree (D6) |
| `qwen_4_push/AGENTS_2026_12_12/SYNTHESIS_MAP_2026_12_13.md` | `cc360d6d86` | the one-page map this lane expands; its L3 slip is corrected in D3 |
| `qwen_4_push/AGENTS_2026_12_12/LANDING_PAPER_2026_12_13.md` | `ba2aaa873c` | where `γ_v = 1.1747/1.2091` propagates (D2) |
| `qwen_4_push/AGENTS_2026_12_12/CARLS_DECISION_PROPOSED_2026_12_13.md` | `ba2aaa873c` | same; also the G2 band decision context (D6: `D` in the index at read time) |
| `qwen_4_push/AGENTS_2026_12_12/IMPOSSIBILITY_SCOPE_2026_12_13.md` | `deba25e7de` | the scope ledger; the `γ_v` citation (D2) |

## 2. L1 — the action and its EL

| file | pin | used for |
|---|---|---|
| `astra_63_push/THEORY.md` | `fbb4b0d5be` | the action `S`, `F[C,Q]`, `W`, `W′`, `W″`, the fixed-`Q` Dirichlet statement, the second variation |
| `qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/REPORT.md` | `a889e7715b` | the five charge channels; **D1**: the printed shell bracket is the energy integrand, not the Lagrangian (K10) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/REPORT.md` | `84104fe09a` | the exact kinetic symbol `G = diag(−(2a+eη²/(H_lQ0²)), 0, 0, −σ_E/(8K))`, the symmetriser, the collapse |
| `qwen_4_push/AGENTS_2026_12_12/QW5_J_FORM/qw5jf_form.py` | `84104fe09a` | the `SSTAR` / `A4W` / `GRID` / `ETAS` constants and `par()` (σ_E = K = 1) |
| `qwen_4_push/AGENTS_2026_12_12/QW5_J_DERIVE/REPORT.md` | `07271facb6` | class J = `det B ≠ 0`; the kinetic degeneracy; the missing symmetrizer |
| `qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/REPORT.md` | `a9445dce7a` | the six-cell `a_c/a0` table; the Q-slot identification; the balance's unsatisfiability; the void |
| `qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/qw7d_qslot.py` | `859575a2db` | the B2 table's generation (the `p`, `W′`, `a_c/a0` columns) |

## 3. L2 — the carrier field equation

| file | pin | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY/REPORT.md` | `29de2a82b8` | V1-V8, the six members, the exact flux, the residual ladder, `λ₁ = 1.000040` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_STATIONARY/FROZEN_CRITERIA.md` | `230edb8584` | the member class (`C(0)=C(U)=0`, `\|p\|<1`), the Q-held statement |
| `qwen_4_push/AGENTS_2026_12_12/QW7D_G16_SHAPE/REPORT.md` | `d53cca508a` | U1 (strict convexity, at most one carrier), U3 (the volumetric lift and its deficit), U2/U4 |

## 4. L3 — the law

| file | pin | used for |
|---|---|---|
| `argon_push/AG4_law_from_action/README.md` | `f111b2d8d6` | the jet EL, branch (a), the canonical law, the capacity family, Lean T1-T9b |
| `argon_push/AG4_law_from_action/ag4_derive.out` | `f111b2d8d6` | G1a-G3d: the rest state, `g² = ḡ(g+a0)`, `ν = 100.50125`, `Σ_max = 213.8/106.9`, the n=2 "different theory" |
| `qwen_4_push/AGENTS_2026_12_12/QW8_LAMBDA_A0/REPORT.md` | `233d8e5932` | B1/B2/B6: `a2_IL(n) = (n²−5n+5)/4`, the bracket, the inconsistency |
| `qwen_4_push/AGENTS_2026_12_12/QW7_RAR_EVIDENCE/REPORT.md` | `2824c23764` | the law in use: `g_law = 0.5 g_bar + √(0.25 g_bar² + a0 g_bar)` (Form B) |

## 5. L4 — a0

| file | pin | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW8_LAMBDA_A0/REPORT.md` | `233d8e5932` | A1 the nullspace, A2 the balance, A3 the census, A4 the numerology guards, A5 the reproductions |
| `qwen_4_push/AGENTS_2026_12_12/QW8_LAMBDA_A0/qw8_p1.py` | `233d8e5932` | the A2 block read line by line (`law_identity`, `n2_member`, `forms_distinct`) |
| `deepseek_push/GF1_germ_flip/README.md` | `f99dadac6a` | `κ = 1/n`, the 32π² content = the integer n = 2, V4 OPEN (the bridge) |
| `deepseek_push/GF2_closure_half/README.md` | `5b173a046b` | `σ² = C/2` in the log configuration (the SIS closure coefficient) |

## 6. L5 — the lensing / EFE tensor

| file | pin | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW7D_EFE_BINARY/REPORT.md` | `1c6365a08e` | V3 (0.62 %/0.46 %, 0.80 %/0.49 %), V4 (17.2 %/16.9 %), the two tables, the deep-asymptote table |
| `qwen_4_push/AGENTS_2026_12_12/QW7D_EFE_BINARY/qw7d_efe_binary.py` | `1c6365a08e` | the V3 prediction block (`B_par = ν_e`, `B_perp = ν_e/√(1+L0)`) and the deep-asymptote block |
| `qwen_4_push/AGENTS_2026_12_12/QW7D_EFE_BINARY/qw7d_efe_binary.out` | `1c6365a08e` | L122/L132: `gamma_v_inf = 0.00000`, word `MIXED` (the D2 evidence) |
| `qwen_4_push/AGENTS_2026_12_12/QW7D_EFE_BINARY/SOURCES.md` | `1c6365a08e` | `aqual_efe_full_solve_2026.py` @ `cfadb658c0`: the operator `μ0[∇² + L0(e·∂)²]` and the band's provenance |

## 7. L6 — the empirical map

| file | pin | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW7_RAR_EVIDENCE/REPORT.md` | `2824c23764` | the six checks E1-E6, the binned medians, the twins and controls |
| `qwen_4_push/AGENTS_2026_12_12/QW7_RAR_EVIDENCE/ADDENDUM_ARM_B.md` | `2824c23764` | `0.05408747413646312` / `0.05371797229149055`, `a0* = 1.0475e-10`, `Smin = 0.053464` |
| `qwen_4_push/AGENTS_2026_12_12/QW7_RAR_EVIDENCE/scripts/rar_qx8_convention.py` | `2824c23764` | the QX8 convention re-implemented in S14a (D9) |
| `real_research/data/sparc_data/*_rotmod.dat` (175 files) | `999f94dfee` | 3391 rows; U_b = 1.4U_d, weights 1/(eV/Vobs)² |
| `qwen_4_push/AGENTS_2026_12_12/QW6_SLACS_SERSIC_IMF/REPORT.md` | `d58edb4018` | the identity `60.5 % = 1−(1−0.310)/1.75`, the extended-baryon ceilings, `c4 < 0` escape |
| `qwen_4_push/AGENTS_2026_12_12/QW7_G10C_IMF_CEILING/REPORT.md` | `f67404c5e3` | the Salpeter ceiling 30.214/30.559 % vs 31.0 % |
| `qwen_4_push/AGENTS_2026_12_12/QW5_LENS_Q2/REPORT.md` | `254b868860` | `f_DM(<R_E)` 1.096 %/1.142 % (q2 = 0 baseline), X-COP |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CLUSTER_U_DYN/REPORT.md` | `2589cd6c97` | `G13a Z`, `alpha_req` vs `alpha_hold`, the seven dead mechanisms |
| `qwen_4_push/AGENTS_2026_12_12/QW6_CLUSTER_FILAMENT_WHIM/REPORT.md` | `df7c2ea01c` | the three non-spherical / open-budget escapes |
| `qwen_4_push/AGENTS_2026_12_12/QW7_TWOFLUID_BOGOLIUBOV/REPORT.md` | `329390364f` | Action B's Landau split dead; `K_z 86.75/90.18` (R5) |
| `qwen_4_push/AGENTS_2026_12_12/QW7_HYDROSTATIC_FLUID/REPORT.md` | `1f658eaef7` | the isothermal minority fluid's failure (427/652 clusters) |
| `qwen_4_push/AGENTS_2026_12_12/QW6_G16_AXI2D/REPORT.md` | `49108971f7` | `K_z 68.68/69.63`, `V_c 196.5/199.1` vs 217.6-234.7, `\|p\| ≥ 1` inside 2.267 kpc |

## 8. L7 — the certificate

| file | pin | used for |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/MasterGravityCert.lean` | `86b1dc83d7` | the 25 conjuncts, the 9 premises, `SymmetriserExists` |
| `qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/REPORT.md` | `599dac6cf8` | the premise ledger, the unconsumed premises, the 151-module full-from-source check |
| `qwen_4_push/AGENTS_2026_12_12/QW6_MASTER_CERT/qw6mc_axioms.out` | `86b1dc83d7` | the axiom sets `[propext, Classical.choice, Quot.sound]` |
| `qwen_4_push/AGENTS_2026_12_12/QW7D_K12_QSLOT/QW7D_K12.lean` | `859575a2db` | `k1Rec = 1`, `k2Rec = 1/8`, `Hrec = diag(1,8) ≠ 1`, `Hrec*Grec = −1` |

## 9. This lane's own files (created here, not record)

`FROZEN_CRITERIA.md` @ `9a444b4ca2`; `SYNTHESIS.md`, `REPORT.md`, `DEPARTURES.md`, `SOURCES.md`,
`scripts/qw8syn_chain.py`, `scripts/qw8syn_empirical.py`, `scripts/qw8syn_twins.py`,
`scripts/qw8syn_assemble.py`, `scripts/qw8syn_check.py`, `qw8syn_chain.out`,
`qw8syn_chain_results.json`, `qw8syn_empirical.out`, `qw8syn_empirical_results.json`,
`qw8syn_assemble.out`, `QW8_SYNTHESIS_results.json`, `twins/run_twins.sh`, `twins/twins.out` —
in the result commit on top of `9a444b4ca2`. `_scratch/` (private git index, intermediate runs) is
untracked and never committed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
