# QW6_EPOCH_BBN_AUDIT — SOURCES

Every record file read by this lane, with its commit pin (branch `main`). Read-only: nothing
outside this lane was edited. Files marked *untracked* have no commit pin (working-tree files);
they are quoted, not adopted. Footings never pooled; `kappa = 1/2`, `5.41` and `L*` FITTED;
adopts nothing; changes no gate word.

| file | pin | what was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | 393f0a9049 | the wave's house style, commit discipline, lane words, deliverable list |
| `qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md` | 3598aa54e3 | the 13/17 ceiling, the closure context, the freeze statement |
| `qwen_4_push/neon_suggestions/04_TWENTY_LANES_FOR_QWEN4.md` | *untracked* | the lane #1 objective, the `6.81e-14` / `6.8e7` claim, `p_min` target |
| `qwen_4_push/neon_suggestions/01_BREAK_THE_14_OF_17_CEILING.md` | *untracked* | the exact claim: `3H_0^2 = Lambda + 2K(B+D) + (KD/mu)^2`, `Omega_stiff,0 = (3/4)Omega_c^2(H0/(c mu))^2`, the `p >= 1` threshold |
| `astra_63_push/gravity/Epoch.lean` | 63a9fb49ef | `load K mu B D = 2K(B+D) + (KD/mu)^2`, `today`, `hubble_iff`, `sameAction`, `noVacuumRefit` |
| `astra_63_push/gravity/Expansion.lean` | 2fe55519c3 | `Model`, `clock`, `conserved`, `stiff = K D^2/(2 mu^2 a^6)`, `background`, `dust_only_excluded` |
| `astra_63_push/gravity/Tensor.lean` | 2fe55519c3 | `nb`, `rho = (B+D)/a^3 + stiff`, `pressure = stiff`, `content`, `divergence` |
| `astra_63_push/gravity/Certificate.lean` | 2fe55519c3 | `cosmologyHolds`, `sameAction`, `noVacuumRefit`, `bothWitnessed` (the `D/B = 5.41` witness) |
| `astra_63_push/gravity/Cosmology.lean` | 2fe55519c3 | `lawStationary`, `witnessed`, `example_expanding` (the action's stationarity context) |
| `closure_2026_12_10/FPC1_first_principles_chain/FPC1_A10.lean` | cdd77b4c0c | `fq = mu^2(q-1)^2/(2K)`, `Lred`, `nF`, `epsF`, `pF` (the reduced action's definitions) |
| `closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json` | 215ea5a09c | `h = 0.6740783101172539`, `omega_b = 0.022356930725653812`, `omega_c = 0.12094167604861616` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/REPORT.md` | 7c6a191bd7 | the `z_rec = 1089.34` anchor, `r_s`, `l_A`, the stated `T_CMB = 2.7255`, `N_eff = 3.046` |
| `qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/qw5_boltz2_recomb.py` | 7c6a191bd7 | the record's committed recombination/background module, run unchanged in control K3 |
| `qwen_4_push/AGENTS_2026_12_12/QW5_BOLTZ2/QW5_BOLTZ2_results.json` | 7c6a191bd7 | `z_rec = 1089.3402189807564`, `eta_rec = 280.21157093`, the anchor compared in K3 |
| `qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/REPORT.md` | e2cdbab8de | the record's `a0(z) = sqrt(rho_DE(z)/rho_DE(0))` reading and the alt-footing `Omega_DE ~ 0.99` fixed-`H_0` finding (context for D4) |
| `fable_independent_2026/L84_STIFF_BBN_BOUND.md` | e692a21ed0 | the BBN/N_eff bound on an `a^-6` stiff term, `T_BBN = 1 MeV`, `a_BBN = 2.35e-10`, `0.07 MeV`, `3.36e-9`, `g_* = 10.75`, the `a^-2` scaling |
| `closure_2026_12_11/MKV1_muk_census_verify/RESULT.md` | 4db2d43d33 | `mu = 198/Mpc` as a conditional constant-stiffness benchmark (MKV1), not a fit |
| `qwen_4_push/AGENTS_2026_12_12/QW5_CARRIER_DYN/REPORT.md` | 9a2f96ec72 | the static `mu = 198/Mpc` benchmark context (`u_max = 2.4797`, the benchmark family) |
| `qwen_4_push/AGENTS_2026_12_12/QW6_EPOCH_BBN_AUDIT/FROZEN_CRITERIA.md` | 51d854b0ca | this lane's frozen criteria (committed alone before any script/number) |

Read-only searches also touched `astra_63_push/THEORY.md`, `particle_path_a/PA1_phonon_sector_triage/`
and `DOORS.md` for the `198/Mpc` provenance; no number in this lane depends on them beyond the
benchmark identification cited above. The CAMB-era radiation constants (`omega_gamma = 2.4697e-5`)
are quoted from the QW5_BOLTZ2 module, pin 7c6a191bd7. No external network source was used.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
